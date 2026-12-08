"""Benchmark engine shared by the ``benchmark`` commands and ``plotbench``.

Every measurement runs in a separate worker process, so that a calculation that takes
too long can be stopped. The worker is started once (outside of any timing) and reused;
it measures each call itself with :func:`time.perf_counter` and sends the time back
through a pipe. A cell of the results is the time in seconds or one of:

* ``TIMEOUT``: the calculation did not finish within ``--max-time`` and was stopped.
* ``SKIPPED``: not run because a smaller case already timed out with that method.
* ``ERROR``: the calculation raised an exception (or the worker died).
"""

from __future__ import annotations

import atexit
import csv
import math
import multiprocessing
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from multiprocessing.connection import wait
from multiprocessing.process import BaseProcess
from pathlib import Path
from typing import Any

TIMEOUT = "TIMEOUT"
SKIPPED = "SKIPPED"
ERROR = "ERROR"

#: Kinds of benchmark, as written in the ``kind`` column of the CSV files.
KINDS = {
    "legendre": "Legendre polynomials",
    "associated-legendre": "associated Legendre functions",
    "spherical-harmonic": "spherical harmonics",
}

#: Seconds allowed for the worker process to start (it imports sympy and numpy).
STARTUP_TIMEOUT = 600.0

#: Longest time in seconds that a single job may be given (``--max-time`` x ``--repeat``).
MAX_JOB_TIME = 1e6


class BenchmarkError(RuntimeError):
    """The benchmark could not be run (e.g. the worker process did not start)."""


@dataclass(frozen=True)
class Method:
    """A benchmarked method: a column of the results."""

    label: str
    target: str  # "module:function" run by the worker


@dataclass
class Outcome:
    status: str  # "ok", TIMEOUT, ERROR or SKIPPED
    seconds: float | None = None
    value: float | complex | None = None
    message: str = ""


class Worker:
    """A persistent worker process that runs benchmark jobs one at a time."""

    def __init__(self) -> None:
        # "spawn" on every platform: the same behaviour everywhere, and no fork() of a
        # parent that runs threads (the progress spinner).
        self._ctx = multiprocessing.get_context("spawn")
        self._process: BaseProcess | None = None
        self._conn: Any = None  # multiprocessing Connection (PipeConnection on Windows)

    def _start(self) -> None:
        from . import _bench_worker

        parent_conn, child_conn = self._ctx.Pipe()
        process = self._ctx.Process(
            target=_bench_worker.worker_main,
            args=(child_conn,),
            name="polyharmonics-benchmark",
            daemon=True,
        )
        process.start()
        child_conn.close()
        self._process, self._conn = process, parent_conn
        try:
            # Wait on the process too: if it dies before taking over its end of the pipe
            # (Windows, spawn), the pipe never reports EOF.
            wait([parent_conn, process.sentinel], STARTUP_TIMEOUT)
            message = parent_conn.recv() if parent_conn.poll(0) else None
        except (EOFError, OSError):
            message = None
        if message is None or message[0] != "ready":
            code = process.exitcode
            self.kill()
            detail = message[1] if message else f"exit code {code}"
            raise BenchmarkError(f"the benchmark worker process did not start ({detail}).")

    def run(
        self, target: str, args: tuple[Any, ...], repeat: int, timeout: float
    ) -> Outcome:
        """Run a job, stopping (and later restarting) the worker if it times out."""
        self.ensure_started()
        assert self._conn is not None and self._process is not None
        try:
            self._conn.send((target, args, repeat))
            wait([self._conn, self._process.sentinel], timeout)
            reply = self._conn.recv() if self._conn.poll(0) else None
        except (EOFError, OSError):
            code = self._process.exitcode
            self.kill()
            return Outcome(ERROR, message=f"the worker process died (exit code {code})")
        if reply is None:
            self.kill()
            return Outcome(TIMEOUT)
        status, payload, value = reply
        if status == "ok":
            return Outcome("ok", seconds=payload, value=value)
        return Outcome(ERROR, message=payload)

    def ensure_started(self) -> None:
        """Start the worker (and wait until it is ready) if it is not running.

        Raises:
            BenchmarkError: if the worker process cannot start.
        """
        if self._process is None or not self._process.is_alive():
            self.kill()
            self._start()

    def kill(self) -> None:
        """Stop the worker immediately."""
        process, conn = self._process, self._conn
        self._process = self._conn = None
        if process is not None:
            if process.is_alive():
                process.terminate()
                process.join(5)
                if process.is_alive():  # pragma: no cover
                    process.kill()
            process.join()
        if conn is not None:
            conn.close()

    def close(self) -> None:
        """Ask the worker to finish and wait for it."""
        if self._process is not None and self._conn is not None:
            try:
                self._conn.send(None)
            except OSError:  # pragma: no cover
                pass
            self._process.join(5)
        self.kill()


_worker: Worker | None = None


def get_worker() -> Worker:
    """The shared worker (started lazily, reused by every benchmark in this process)."""
    global _worker
    if _worker is None:
        _worker = Worker()
        atexit.register(_worker.close)
    return _worker


@dataclass
class BenchResult:
    """Times of every method (columns) for every case (rows)."""

    kind: str  # a key of KINDS
    point: str  # where the functions were evaluated ("" for the symbolic calculation)
    cases: list[tuple[int, ...]]  # (n,) or (n, m)
    methods: list[str]
    cells: list[list[float | str]] = field(default_factory=list)
    values: list[list[float | complex | None]] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)

    @property
    def has_m(self) -> bool:
        return self.kind != "legendre"

    def case_label(self, case: tuple[int, ...]) -> str:
        return ":".join(str(i) for i in case)

    def title(self, name: str = "") -> str:
        """``Evaluation of <kind> <name> at x = <point>`` (or ``Calculation of ...``)."""
        what = f"{KINDS[self.kind]} {name}".rstrip()
        if not self.point:
            return f"Calculation of {what}"
        if self.point == "?":  # CSV written by polyharmonics < 0.9
            return f"Evaluation of {what}"
        variable = "x" if self.kind != "spherical-harmonic" else "(θ, φ)"
        return f"Evaluation of {what} at {variable} = {self.point}"


def _dominates(case: tuple[int, ...], smaller: tuple[int, ...]) -> bool:
    return all(abs(a) >= abs(b) for a, b in zip(case, smaller, strict=True))


def run_benchmark(
    *,
    kind: str,
    point: str,
    cases: Sequence[tuple[int, ...]],
    methods: Sequence[Method],
    make_args: Callable[[tuple[int, ...]], tuple[Any, ...]],
    max_time: float,
    repeat: int = 1,
    on_progress: Callable[[str], None] | None = None,
    worker: Worker | None = None,
) -> BenchResult:
    """Measure every method for every case.

    After a method times out, larger cases (componentwise ``|case| >= |timed out|``) are
    marked SKIPPED for that method instead of being run.
    """
    worker = worker or get_worker()
    result = BenchResult(kind, point, list(cases), [method.label for method in methods])
    timed_out: list[list[tuple[int, ...]]] = [[] for _ in methods]
    for case in cases:
        row: list[float | str] = []
        values: list[float | complex | None] = []
        for j, method in enumerate(methods):
            if any(_dominates(case, smaller) for smaller in timed_out[j]):
                outcome = Outcome(SKIPPED)
            else:
                if on_progress is not None:
                    on_progress(f"{result.case_label(case)} with {method.label}")
                outcome = worker.run(
                    method.target, make_args(case), repeat, max_time * repeat
                )
            if outcome.status == TIMEOUT:
                timed_out[j].append(case)
            elif outcome.status == ERROR:
                label = result.case_label(case)
                result.errors.append(
                    f"{method.label} failed for {label}: {outcome.message}"
                )
            seconds = outcome.seconds
            row.append(
                seconds
                if outcome.status == "ok" and seconds is not None
                else outcome.status
            )
            values.append(outcome.value)
        result.cells.append(row)
        result.values.append(values)
    return result


def format_cell(cell: float | str) -> str:
    return f"{cell:.6f}" if isinstance(cell, float) else cell


def _new_table(result: BenchResult, title: str) -> Any:
    from rich.table import Table

    table = Table(title=title, title_style="bold green")
    table.add_column("N:M" if result.has_m else "N", justify="right", style="bold")
    for method in result.methods:
        table.add_column(method, justify="right")
    return table


def _print_table(table: Any, console: Any) -> None:
    """Print a table; when the output is a file or a pipe it is never wrapped."""
    if console.is_terminal:
        console.print(table)
        return
    # Console.print(width=...) can only make the output narrower.
    previous = console.width
    wide = console.options.update(max_width=1000)
    console.width = max(previous, console.measure(table, options=wide).maximum)
    try:
        console.print(table)
    finally:
        console.width = previous


def render_table(result: BenchResult, console: Any) -> None:
    """Print the results as a table."""
    table = _new_table(result, result.title())
    for case, row in zip(result.cases, result.cells, strict=True):
        cells = [format_cell(cell) for cell in row]
        styled = [f"[red]{c}[/]" if c in (ERROR, TIMEOUT, SKIPPED) else c for c in cells]
        table.add_row(result.case_label(case), *styled)
    _print_table(table, console)


def write_csv(result: BenchResult, path: Path) -> None:
    """Save the results (UTF-8, ASCII-only header with a ``kind`` column)."""
    header = ["kind", "eval", "n"] + (["m"] if result.has_m else []) + result.methods
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        for case, row in zip(result.cases, result.cells, strict=True):
            cells = [repr(c) if isinstance(c, float) else c for c in row]
            writer.writerow([result.kind, result.point, *case, *cells])


class CSVFormatError(ValueError):
    """The file is not a benchmark CSV written by polyharmonics."""


def _cell(text: str) -> float | str:
    text = text.strip()
    try:
        return float(text)
    except ValueError:
        return text.upper() or SKIPPED


_LEGACY_KINDS = {
    "Pₙᵐ": "associated-legendre",
    "Yₙᵐ": "spherical-harmonic",
    "Pₙ": "legendre",
}


def _int(text: str) -> int:
    try:
        return int(text)
    except ValueError:
        raise CSVFormatError(f"{text!r} is not an integer.") from None


def read_csv(path: Path) -> BenchResult:
    """Read a CSV written by :func:`write_csv` (or by polyharmonics < 0.9).

    Raises:
        CSVFormatError: if the file is not a benchmark CSV.
    """
    try:
        with path.open(encoding="utf-8-sig", newline="") as file:
            rows = [row for row in csv.reader(file) if row]
    except UnicodeDecodeError:
        raise CSVFormatError("the file is not UTF-8 text.") from None
    if not rows:
        raise CSVFormatError("the file is empty.")
    header, data = rows[0], rows[1:]
    if not data:
        raise CSVFormatError("the file has no results.")
    if any(len(row) != len(header) for row in data):
        raise CSVFormatError("the rows do not have the same number of columns.")

    if header[0] == "kind":
        kinds = {row[0] for row in data}
        if len(kinds) != 1 or not kinds <= KINDS.keys():
            raise CSVFormatError(f"unknown benchmark kind {sorted(kinds)}.")
        kind = kinds.pop()
        first = 4 if kind != "legendre" else 3
        if header[1:first] != ["eval", "n", "m"][: first - 1] or len(header) <= first:
            raise CSVFormatError("unexpected columns.")
        result = BenchResult(kind, data[0][1], [], header[first:])
        for row in data:
            result.cases.append(tuple(_int(c) for c in row[2:first]))
            result.cells.append([_cell(c) for c in row[first:]])
        return result

    # Format of polyharmonics < 0.9: first column "Pₙ calc", "Pₙᵐ eval", "Yₙᵐ calc"...
    name, _, mode = header[0].partition(" ")
    if name not in _LEGACY_KINDS or mode not in ("calc", "eval") or len(header) < 2:
        raise CSVFormatError("the columns do not correspond to any benchmark.")
    kind = _LEGACY_KINDS[name]
    result = BenchResult(kind, "?" if mode == "eval" else "", [], header[1:])
    for row in data:
        parts = row[0].split(":")
        if len(parts) != (2 if kind != "legendre" else 1):
            raise CSVFormatError(f"{row[0]!r} is not a valid case.")
        result.cases.append(tuple(_int(p) for p in parts))
        result.cells.append([_cell(c) for c in row[1:]])
    return result


# Correctness check against scipy (which includes the Condon-Shortley phase).


def reference_value(kind: str, case: tuple[int, ...], args: tuple[Any, ...]) -> Any:
    """The value of the case according to scipy, in the convention of polyharmonics."""
    from scipy import special

    if kind == "legendre":
        return float(special.eval_legendre(case[0], args[1]))
    n, m = case
    if kind == "associated-legendre":
        ref = float(special.lpmv(m, n, args[2]))
        if not math.isfinite(ref):
            # lpmv gives nan for |m| > n with m < 0 and for large finite values.
            ref = float(special.assoc_legendre_p(n, m, args[2])[0])
        return (-1) ** m * ref
    return complex((-1) ** m * special.sph_harm_y(n, m, args[2], args[3]))


def check_errors(
    result: BenchResult, make_args: Callable[[tuple[int, ...]], tuple[Any, ...]]
) -> list[list[float | None]]:
    """Mixed absolute/relative error ``|v - ref| / max(|ref|, 1)`` of every cell."""
    errors: list[list[float | None]] = []
    for case, values in zip(result.cases, result.values, strict=True):
        ref = reference_value(result.kind, case, make_args(case))
        errors.append(
            [None if v is None else abs(v - ref) / max(abs(ref), 1.0) for v in values]
        )
    return errors


def render_check(
    result: BenchResult, errors: list[list[float | None]], rtol: float, console: Any
) -> int:
    """Print the errors against scipy and return the number of mismatches.

    A calculation that finished without returning a number is also a mismatch.
    """
    table = _new_table(result, f"Error against SciPy (tolerance {rtol:g})")
    mismatches = 0
    for case, row, times in zip(result.cases, errors, result.cells, strict=True):
        cells = []
        for err, time in zip(row, times, strict=True):
            if err is None and isinstance(time, float):
                mismatches += 1
                cells.append("[red]no value[/]")
            elif err is None:
                cells.append("-")
            elif not err <= rtol:  # also catches nan
                mismatches += 1
                cells.append(f"[red]{err:.1e}[/]")
            else:
                cells.append(f"{err:.1e}")
        table.add_row(result.case_label(case), *cells)
    _print_table(table, console)
    return mismatches
