"""Benchmark engine shared by the ``benchmark`` commands and ``plotbench``.

Every measurement runs in a separate worker process, so that a calculation that takes
too long can be stopped. The worker is started once (outside of any timing) and reused;
it measures each call itself with :func:`time.perf_counter` and sends the time back
through a pipe. A cell of the results is the time in seconds or one of:

* ``TIMEOUT``: the calculation did not finish within ``--max-time`` and was stopped.
* ``SKIPPED``: not run because a smaller case already timed out with that method.
* ``ERROR``: the calculation raised an exception (or the worker died).

The numeric benchmark (``benchmark numeric``) compares the numeric functions of the
library with scipy (and optionally the mpmath backend) and also records the accuracy
against mpmath and, with ``--memory``, the peak memory. Its results are saved as a CSV
with a ``schema`` column (plus a ``.env.json`` file with the environment) or as a
single versioned JSON file; the reports (``benchmark report build``) and comparisons
(``benchmark report compare``) read those files and the CSVs of the symbolic
benchmarks.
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
    extra: dict[str, Any] = field(default_factory=dict)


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
        if message is None or message[0] != "ready":  # also for 3-tuples
            code = process.exitcode
            self.kill()
            detail = message[1] if message else f"exit code {code}"
            raise BenchmarkError(f"the benchmark worker process did not start ({detail}).")

    def run(
        self,
        target: str,
        args: tuple[Any, ...],
        repeat: int,
        timeout: float,
        options: dict[str, Any] | None = None,
    ) -> Outcome:
        """Run a job, stopping (and later restarting) the worker if it times out.

        ``options`` selects the kind of job (see :mod:`._bench_worker`): ``prepared``
        for numeric jobs, ``memory`` to measure the memory instead of the time and
        ``size`` to also measure the size of a symbolic result.
        """
        self.ensure_started()
        assert self._conn is not None and self._process is not None
        job = (target, args, repeat) if not options else (target, args, repeat, options)
        try:
            self._conn.send(job)
            wait([self._conn, self._process.sentinel], timeout)
            reply = self._conn.recv() if self._conn.poll(0) else None
        except (EOFError, OSError):
            code = self._process.exitcode
            self.kill()
            return Outcome(ERROR, message=f"the worker process died (exit code {code})")
        if reply is None:
            self.kill()
            return Outcome(TIMEOUT)
        status, payload, value = reply[:3]
        extra = reply[3] if len(reply) > 3 else {}
        if status == "ok":
            return Outcome("ok", seconds=payload, value=value, extra=extra)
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
    #: ``--memory``: peak and retained bytes of every cell (None if not measured).
    peaks: list[list[int | None]] = field(default_factory=list)
    retained: list[list[int | None]] = field(default_factory=list)
    #: ``--sizes``: number of nodes of the resulting expression (None if not symbolic).
    sizes: list[list[int | None]] = field(default_factory=list)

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
    memory: bool = False,
    sizes: bool = False,
) -> BenchResult:
    """Measure every method for every case.

    After a method times out, larger cases (componentwise ``|case| >= |timed out|``) are
    marked SKIPPED for that method instead of being run. With ``memory`` every case that
    finished runs once more (untimed) under tracemalloc; with ``sizes`` the size of the
    resulting expressions is also recorded.
    """
    worker = worker or get_worker()
    result = BenchResult(kind, point, list(cases), [method.label for method in methods])
    timed_out: list[list[tuple[int, ...]]] = [[] for _ in methods]
    for case in cases:
        row: list[float | str] = []
        values: list[float | complex | None] = []
        peaks: list[int | None] = []
        kept: list[int | None] = []
        size_row: list[int | None] = []
        for j, method in enumerate(methods):
            if any(_dominates(case, smaller) for smaller in timed_out[j]):
                outcome = Outcome(SKIPPED)
            else:
                if on_progress is not None:
                    on_progress(f"{result.case_label(case)} with {method.label}")
                outcome = worker.run(
                    method.target,
                    make_args(case),
                    repeat,
                    max_time * repeat,
                    {"size": True} if sizes else None,
                )
            size_row.append(outcome.extra.get("size"))
            peak = retained = None
            if memory and outcome.status == "ok":
                if on_progress is not None:
                    on_progress(f"memory of {result.case_label(case)} with {method.label}")
                measured = worker.run(
                    method.target, make_args(case), 1, memory_timeout(max_time),
                    {"memory": True},
                )  # fmt: skip
                if measured.status == "ok":
                    peak = measured.extra.get("peak")
                    retained = measured.extra.get("retained")
            peaks.append(peak)
            kept.append(retained)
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
        result.peaks.append(peaks)
        result.retained.append(kept)
        result.sizes.append(size_row)
    return result


def memory_timeout(max_time: float) -> float:
    """Time allowed to a memory measurement (tracing slows the allocations down)."""
    return min(4 * max_time + 10, MAX_JOB_TIME)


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


def format_bytes(count: float | None) -> str:
    """``1.5 MiB`` (``-`` when not measured)."""
    if count is None:
        return "-"
    value = float(count)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if abs(value) < 1024 or unit == "GiB":
            return f"{value:.0f} {unit}" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} GiB"  # pragma: no cover


def render_memory(result: BenchResult, console: Any) -> None:
    """Print the peak (and retained) memory of every cell measured with ``--memory``."""
    table = _new_table(
        result, "Peak memory during the calculation (memory kept afterwards, e.g. caches)"
    )
    for case, peaks, kept in zip(result.cases, result.peaks, result.retained, strict=True):
        cells = [
            "-" if p is None else f"{format_bytes(p)} ({format_bytes(k)})"
            for p, k in zip(peaks, kept, strict=True)
        ]
        table.add_row(result.case_label(case), *cells)
    _print_table(table, console)


def render_sizes(result: BenchResult, console: Any) -> None:
    """Print the number of nodes of the expression computed by every method."""
    table = _new_table(result, "Size of the result (nodes of the expression tree)")
    for case, sizes in zip(result.cases, result.sizes, strict=True):
        table.add_row(
            result.case_label(case), *["-" if s is None else str(s) for s in sizes]
        )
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

    if header[0] == "schema":
        raise CSVFormatError(
            "it is the result of 'benchmark numeric' (read it with read_numeric)."
        )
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


# ---------------------------------------------------------------------------------------
# Numeric benchmark: the library against scipy (and the mpmath backend).
# ---------------------------------------------------------------------------------------

#: Functions of the numeric benchmark (``--fun``).
FUNCTIONS = ("legendre", "associated-legendre", "spherical-harmonic")
#: ``single``: one function P_L^M; ``all``: every degree up to L in one call (the
#: ``*_all`` functions); ``loop``: every degree up to L, one call per function.
MODES = ("single", "all", "loop")
#: Implementations that can be measured.
SUBJECTS = ("polyharmonics", "scipy", "mpmath")
#: Normalizations available for the associated Legendre functions (scipy has both).
NORMALIZATIONS = ("orthonormal", "unnormalized")
#: Status of a combination that the subject cannot compute (e.g. mpmath in "all" mode).
NOT_AVAILABLE = "N/A"
#: First column of the numeric CSV files and its value.
NUMERIC_SCHEMA = "polyharmonics-numeric/1"
#: ``schema`` of the JSON result files.
JSON_SCHEMA = "polyharmonics-benchmark/2"
#: ``schema`` of the ``.env.json`` file with the environment of a numeric CSV.
ENV_SCHEMA = "polyharmonics-benchmark-env/1"
#: Start of the message of a measurement whose accuracy could not be measured.
ACCURACY_FAILED = "accuracy not measured"
#: Start of the message of a measurement whose memory could not be measured.
MEMORY_FAILED = "memory not measured"
#: Message of the single-mode cases whose order is larger than the degree.
ORDER_TOO_LARGE = "order larger than the degree"
#: Minimum time allowed to the accuracy measurement (mpmath reference of a few entries).
ACCURACY_TIMEOUT = 600.0

NUMERIC_COLUMNS = [
    "schema", "function", "mode", "subject", "L", "m", "points", "normalization",
    "repeat", "status", "seconds", "ulp_max", "peak_bytes", "message",
]  # fmt: skip

_WORKER_MODULE = "polyharmonics.cli._bench_worker"


@dataclass
class NumericRow:
    """One measurement: a subject computing a function (or all of them up to L)."""

    function: str
    mode: str
    subject: str
    L: int
    m: int | None  # the order in "single" mode (None otherwise and for legendre)
    points: int
    normalization: str  # "-" for the Legendre polynomials
    repeat: int
    status: str = "ok"  # "ok", TIMEOUT, SKIPPED, ERROR or NOT_AVAILABLE
    seconds: float | None = None
    ulp_max: float | None = None
    peak_bytes: int | None = None
    message: str = ""

    def case(self) -> tuple[str, str, int, int | None, int, str]:
        """Everything but the subject and the measurements (rows of the tables)."""
        return (self.function, self.mode, self.L, self.m, self.points, self.normalization)

    def key(self) -> tuple[Any, ...]:
        """Identity of the measurement (used by the comparisons)."""
        return (*self.case(), self.subject)


@dataclass
class NumericResult:
    """Rows of a numeric benchmark with the environment and options of the run."""

    rows: list[NumericRow] = field(default_factory=list)
    environment: dict[str, Any] = field(default_factory=dict)
    options: dict[str, Any] = field(default_factory=dict)

    @property
    def errors(self) -> list[str]:
        """Messages of the measurements that failed."""
        return [
            f"{r.subject} failed for {r.function} ({r.mode}, L={r.L}"
            + ("" if r.m is None else f", M={r.m}")
            + f", {r.points} points): {r.message}"
            for r in self.rows
            if r.status == ERROR
        ]

    @property
    def warnings(self) -> list[str]:
        """Measurements whose accuracy or memory could not be measured."""
        return [
            f"{r.subject}, {r.function} ({r.mode}, L={r.L}"
            + ("" if r.m is None else f", M={r.m}")
            + f", {r.points} points): {r.message}"
            for r in self.rows
            if r.status == "ok" and r.message
        ]


def order_for(rule: str | int, L: int) -> int:
    """Order M of the "single" mode: an integer or ``half`` (L//2), ``max`` or ``zero``."""
    if isinstance(rule, int):
        return rule
    return {"half": L // 2, "max": L, "zero": 0}[rule]


def output_bytes(function: str, mode: str, L: int, points: int) -> int:
    """Size in bytes of the array computed by one job."""
    item = 16 if function == "spherical-harmonic" else 8
    if mode == "single":
        return item * points
    if function == "legendre":
        return item * (L + 1) * points
    return item * (L + 1) * (2 * L + 1) * points


def _available(subject: str, mode: str) -> bool:
    return subject != "mpmath" or mode == "single"


def _check_choices(name: str, given: Sequence[str], allowed: Sequence[str]) -> None:
    for item in given:
        if item not in allowed:
            raise ValueError(f"unknown {name} {item!r} (use one of {', '.join(allowed)})")


def run_numeric_benchmark(
    fun: str | Sequence[str],
    *,
    L: Sequence[int],
    points: Sequence[int],
    mode: str | Sequence[str] = "all",
    subjects: Sequence[str] = ("polyharmonics", "scipy"),
    order: str | int = "half",
    normalization: str = "orthonormal",
    repeat: int = 5,
    accuracy: bool = True,
    memory: bool = False,
    seed: int = 0,
    max_time: float = 60.0,
    max_output: int = 512 * 2**20,
    on_progress: Callable[[str], None] | None = None,
    worker: Worker | None = None,
) -> NumericResult:
    """Run the numeric benchmark: every function, mode, L, number of points and subject.

    Each job runs in the persistent worker: the points are generated (``seed``) and a
    tiny case is evaluated before the timing, and the best of ``repeat`` calls is kept.
    The accuracy (largest error in ulps against an mpmath reference, on a sample of
    entries and points) and the memory (``tracemalloc`` peak) are measured in separate
    calls, never in the timed ones. A subject that times out for some L and number of
    points is SKIPPED for larger cases; cases whose output would exceed ``max_output``
    bytes are SKIPPED without running.

    Returns:
        A :class:`NumericResult` with one row per measurement and the environment.

    Raises:
        ValueError: if a function, mode, subject or normalization is unknown.
        BenchmarkError: if the worker process cannot start.
    """
    functions = [fun] if isinstance(fun, str) else list(fun)
    modes = [mode] if isinstance(mode, str) else list(mode)
    _check_choices("function", functions, FUNCTIONS)
    _check_choices("mode", modes, MODES)
    _check_choices("subject", subjects, SUBJECTS)
    _check_choices("normalization", [normalization], NORMALIZATIONS)
    worker = worker or get_worker()
    result = NumericResult(
        environment=environment_metadata(),
        options={
            "functions": functions, "modes": modes, "L": sorted(L),
            "points": sorted(points), "subjects": list(subjects), "order": order,
            "normalization": normalization, "repeat": repeat, "accuracy": accuracy,
            "memory": memory, "seed": seed, "max_time": max_time,
            "max_output": max_output,
        },
    )  # fmt: skip
    prepare = f"{_WORKER_MODULE}:numeric_prepare"
    timed_out: dict[tuple[str, str, str], list[tuple[int, int]]] = {}

    def progress(text: str) -> None:
        if on_progress is not None:
            on_progress(text)

    for function in functions:
        if function == "legendre":
            norm = "-"
        elif function == "associated-legendre":
            norm = normalization
        else:
            norm = "orthonormal"
        for current in modes:
            for count in sorted(points):
                for degree in sorted(L):
                    m = None
                    if current == "single" and function != "legendre":
                        m = order_for(order, degree)
                    for subject in subjects:
                        row = NumericRow(
                            function, current, subject, degree, m, count, norm, repeat
                        )
                        result.rows.append(row)
                        failed = timed_out.setdefault((function, current, subject), [])
                        if not _available(subject, current):
                            row.status = NOT_AVAILABLE
                            continue
                        if m is not None and abs(m) > degree:
                            row.status = SKIPPED
                            row.message = ORDER_TOO_LARGE
                            continue
                        size = output_bytes(function, current, degree, count)
                        if size > max_output:
                            row.status = SKIPPED
                            row.message = f"output of {format_bytes(size)} > max output"
                            continue
                        if any(degree >= a and count >= b for a, b in failed):
                            row.status = SKIPPED
                            row.message = "a smaller case timed out"
                            continue
                        args = (
                            function, current, subject, degree, m or 0, count,
                            "orthonormal" if norm == "-" else norm, seed,
                        )  # fmt: skip
                        label = f"{function} ({current}) L={degree} N={count}, {subject}"
                        progress(label)
                        outcome = worker.run(
                            prepare,
                            args,
                            repeat,
                            max_time * (repeat + 1),
                            {"prepared": True},
                        )
                        if outcome.status != "ok":
                            row.status = outcome.status
                            row.message = outcome.message
                            if outcome.status == TIMEOUT:
                                failed.append((degree, count))
                            continue
                        row.seconds = outcome.seconds
                        problems = []
                        if accuracy:
                            progress(f"accuracy of {label}")
                            measured = worker.run(
                                f"{_WORKER_MODULE}:numeric_accuracy",
                                args,
                                1,
                                max(ACCURACY_TIMEOUT, max_time),
                            )
                            if measured.status == "ok" and measured.value is not None:
                                row.ulp_max = abs(complex(measured.value))
                            else:
                                detail = measured.message or measured.status
                                problems.append(f"{ACCURACY_FAILED}: {detail}")
                        if memory:
                            progress(f"memory of {label}")
                            measured = worker.run(
                                prepare, args, 1, memory_timeout(max_time),
                                {"prepared": True, "memory": True},
                            )  # fmt: skip
                            if measured.status == "ok":
                                row.peak_bytes = int(measured.extra.get("peak", 0))
                            else:
                                detail = measured.message or measured.status
                                problems.append(f"{MEMORY_FAILED}: {detail}")
                        row.message = "; ".join(problems)
    return result


# Environment metadata.


def _git(folder: Path, *args: str) -> str | None:
    # Only runs git, found on PATH, with fixed arguments (no user input).
    import subprocess  # nosec B404

    try:
        process = subprocess.run(  # nosec B603 B607
            ["git", *args],
            cwd=folder,
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    return process.stdout.strip() if process.returncode == 0 else None


def _git_state() -> tuple[str | None, bool | None]:
    """Commit of the polyharmonics checkout and whether it has uncommitted changes.

    Only for a source checkout: an installed package inside some other repository (e.g.
    a virtual environment in the user's project) gives ``(None, None)``.
    """
    folder = Path(__file__).resolve().parents[2]
    top = _git(folder, "rev-parse", "--show-toplevel")
    if not top or Path(top).resolve() != folder:
        return None, None
    sha = _git(folder, "rev-parse", "HEAD") or None
    status = _git(folder, "status", "--porcelain", "--untracked-files=no")
    return sha, None if status is None else bool(status)


def _version(distribution: str) -> str | None:
    from importlib import metadata

    try:
        return metadata.version(distribution)
    except metadata.PackageNotFoundError:
        return None


def _blas() -> dict[str, Any] | None:
    """Name and version of the BLAS and LAPACK numpy was built with (numpy >= 1.25)."""
    try:
        import contextlib
        import io

        import numpy as np

        with contextlib.redirect_stdout(io.StringIO()):
            config = np.show_config(mode="dicts")
    except Exception:  # noqa: BLE001 - optional information
        return None
    if not isinstance(config, dict):
        return None
    deps = config.get("Build Dependencies", {})
    info: dict[str, Any] = {}
    for name in ("blas", "lapack"):
        entry = deps.get(name) if isinstance(deps, dict) else None
        if isinstance(entry, dict):
            info[name] = {k: entry[k] for k in ("name", "version") if k in entry}
    return info or None


def environment_metadata() -> dict[str, Any]:
    """Versions, platform, CPU, BLAS and git commit, to make the results reproducible."""
    import datetime
    import os
    import platform
    import sys

    sha, dirty = _git_state()
    return {
        "date": datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
        "python": sys.version.split()[0],
        "implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor() or None,
        "cpu_count": os.cpu_count(),
        "polyharmonics": _version("polyharmonics"),
        "numpy": _version("numpy"),
        "scipy": _version("scipy"),
        "sympy": _version("sympy"),
        "mpmath": _version("mpmath"),
        "blas": _blas(),
        "git_sha": sha,
        "git_dirty": dirty,
    }


# Files: CSV (plus an environment sidecar) or a single JSON file.


def sidecar_path(path: Path) -> Path:
    """``results.csv`` -> ``results.env.json`` (environment of a numeric CSV)."""
    return path.with_name(path.stem + ".env.json")


def _text(value: float | int | None) -> str:
    return "" if value is None else repr(value)


def _json_number(value: float | None) -> float | str | None:
    """JSON has no inf or nan: they are written as strings."""
    if value is None or math.isfinite(value):
        return value
    return repr(value)


def _row_dict(row: NumericRow) -> dict[str, Any]:
    return {
        "function": row.function, "mode": row.mode, "subject": row.subject, "L": row.L,
        "m": row.m, "points": row.points, "normalization": row.normalization,
        "repeat": row.repeat, "status": row.status, "seconds": row.seconds,
        "ulp_max": _json_number(row.ulp_max), "peak_bytes": row.peak_bytes,
        "message": row.message,
    }  # fmt: skip


def write_numeric(result: NumericResult, path: Path) -> list[Path]:
    """Save the results: ``.json`` (everything in one file) or CSV plus ``.env.json``.

    Returns:
        The files written.
    """
    import json

    meta = {"environment": result.environment, "options": result.options}
    if path.suffix.lower() == ".json":
        data: dict[str, Any] = {"schema": JSON_SCHEMA, **meta}
        data["rows"] = [_row_dict(row) for row in result.rows]
        with path.open("w", encoding="utf-8") as file:
            json.dump(data, file, indent=2)
            file.write("\n")
        return [path]
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(NUMERIC_COLUMNS)
        for row in result.rows:
            writer.writerow(
                [
                    NUMERIC_SCHEMA, row.function, row.mode, row.subject, row.L,
                    "" if row.m is None else row.m, row.points, row.normalization,
                    row.repeat, row.status, _text(row.seconds), _text(row.ulp_max),
                    _text(row.peak_bytes), row.message,
                ]
            )  # fmt: skip
    env = sidecar_path(path)
    with env.open("w", encoding="utf-8") as file:
        json.dump({"schema": ENV_SCHEMA, **meta}, file, indent=2)
        file.write("\n")
    return [path, env]


def _optional_float(text: Any) -> float | None:
    if text is None or text == "":
        return None
    try:
        return float(text)
    except (TypeError, ValueError):
        raise CSVFormatError(f"{text!r} is not a number.") from None


def _optional_int(text: Any) -> int | None:
    if text is None or text == "":
        return None
    if isinstance(text, int) and not isinstance(text, bool):
        return text
    return _int(str(text))


def _row_from(item: dict[str, Any]) -> NumericRow:
    try:
        row = NumericRow(
            function=str(item["function"]),
            mode=str(item["mode"]),
            subject=str(item["subject"]),
            L=_int(str(item["L"])),
            m=_optional_int(item.get("m")),
            points=_int(str(item["points"])),
            normalization=str(item.get("normalization") or "-"),
            repeat=_optional_int(item.get("repeat")) or 1,
            status=str(item.get("status") or "ok"),
            seconds=_optional_float(item.get("seconds")),
            ulp_max=_optional_float(item.get("ulp_max")),
            peak_bytes=_optional_int(item.get("peak_bytes")),
            message=str(item.get("message") or ""),
        )
    except KeyError as exc:
        raise CSVFormatError(f"missing column {exc.args[0]!r}.") from None
    if row.function not in FUNCTIONS or row.mode not in MODES:
        raise CSVFormatError(f"unknown function or mode ({row.function}, {row.mode}).")
    return row


def is_numeric_file(path: Path) -> bool:
    """Whether a file looks like the result of ``benchmark numeric`` (CSV or JSON)."""
    if path.suffix.lower() == ".json":
        return True
    try:
        with path.open(encoding="utf-8-sig", newline="") as file:
            first = next(csv.reader(file), [])
    except (OSError, UnicodeDecodeError):
        return False
    return bool(first) and first[0] == "schema"


def _is_environment(data: Any) -> bool:
    """Whether loaded JSON is an environment sidecar (also those written before 0.11)."""
    if not isinstance(data, dict):
        return False
    schema = data.get("schema")
    return schema == ENV_SCHEMA or (schema == JSON_SCHEMA and "rows" not in data)


def csv_of_sidecar(path: Path) -> Path | None:
    """``results.env.json`` -> ``results.csv`` if the file is an environment sidecar.

    Returns:
        The CSV the sidecar belongs to (it may not exist), or None if ``path`` is not
        an environment sidecar.
    """
    import json

    name = path.name
    if not name.lower().endswith(".json"):
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None
    if not _is_environment(data):
        return None
    if name.lower().endswith(".env.json"):
        return path.with_name(name[: -len(".env.json")] + ".csv")
    return path.with_name(path.stem + ".csv")


def read_numeric(path: Path) -> NumericResult:
    """Read a file written by :func:`write_numeric` (JSON, or CSV plus ``.env.json``).

    Raises:
        CSVFormatError: if the file is not a numeric benchmark result.
    """
    import json

    if path.suffix.lower() == ".json":
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError) as exc:
            raise CSVFormatError(f"invalid JSON ({exc}).") from None
        if _is_environment(data):
            raise CSVFormatError(
                "it only has the environment of a numeric CSV; read "
                f"{csv_of_sidecar(path) or 'the CSV'} instead."
            )
        if not isinstance(data, dict) or data.get("schema") != JSON_SCHEMA:
            raise CSVFormatError(f"the JSON schema is not {JSON_SCHEMA!r}.")
        items = data.get("rows")
        if not isinstance(items, list) or not items:
            raise CSVFormatError("the file has no results.")
        if not all(isinstance(item, dict) for item in items):
            raise CSVFormatError("invalid rows.")
        return NumericResult(
            [_row_from(item) for item in items],
            dict(data.get("environment") or {}),
            dict(data.get("options") or {}),
        )
    try:
        with path.open(encoding="utf-8-sig", newline="") as file:
            rows = list(csv.DictReader(file))
    except UnicodeDecodeError:
        raise CSVFormatError("the file is not UTF-8 text.") from None
    if not rows:
        raise CSVFormatError("the file has no results.")
    if any(row.get("schema") != NUMERIC_SCHEMA for row in rows):
        raise CSVFormatError(f"the schema column is not {NUMERIC_SCHEMA!r}.")
    result = NumericResult([_row_from(row) for row in rows])
    env = sidecar_path(path)
    if env.is_file():
        try:
            meta = json.loads(env.read_text(encoding="utf-8"))
        except (UnicodeDecodeError, json.JSONDecodeError):
            meta = {}
        if isinstance(meta, dict):
            result.environment = dict(meta.get("environment") or {})
            result.options = dict(meta.get("options") or {})
    return result


def read_results(path: Path) -> BenchResult | NumericResult:
    """Read any benchmark file: numeric (CSV/JSON) or symbolic CSV (also < 0.9).

    Raises:
        CSVFormatError: if the file is not a benchmark result.
    """
    if is_numeric_file(path):
        return read_numeric(path)
    return read_csv(path)


# Tables, scaling and comparisons.


def format_seconds(seconds: float | None) -> str:
    return "-" if seconds is None else f"{seconds:.3e}"


def format_ulp(ulp: float | None) -> str:
    if ulp is None:
        return "-"
    if not math.isfinite(ulp):
        return "inf" if ulp > 0 else "nan"
    return f"{ulp:.1f}" if ulp < 1e4 else f"{ulp:.1e}"


def _cell_text(row: NumericRow | None, what: str) -> str:
    if row is None:
        return "-"
    if row.status != "ok":
        return row.status
    if what == "seconds":
        return format_seconds(row.seconds)
    if what == "ulp":
        if row.ulp_max is None and ACCURACY_FAILED in row.message:
            return "not measured"
        return format_ulp(row.ulp_max)
    if row.peak_bytes is None and MEMORY_FAILED in row.message:
        return "not measured"
    return format_bytes(row.peak_bytes)


def table_title(function: str, mode: str, normalization: str) -> str:
    """``associated legendre, mode all, orthonormal``."""
    title = f"{function.replace('-', ' ')}, mode {mode}"
    return title + (f", {normalization}" if function == "associated-legendre" else "")


def numeric_tables(
    result: NumericResult,
) -> list[tuple[str, list[str], list[list[str]]]]:
    """One table per (function, mode, normalization): ``(title, header, rows)``.

    The rows are the (L, M, points) cases. Every subject has a time column, an accuracy
    column (largest error in ulps against mpmath) if it was measured and a memory
    column if it was measured; the last column is the speedup
    ``t(scipy) / t(polyharmonics)`` when both were timed (above 1: the library is
    faster).
    """
    groups: dict[tuple[str, str, str], dict[tuple[Any, ...], dict[str, NumericRow]]] = {}
    names: dict[tuple[str, str, str], list[str]] = {}
    for row in result.rows:
        group = (row.function, row.mode, row.normalization)
        groups.setdefault(group, {}).setdefault(row.case(), {})[row.subject] = row
        subjects = names.setdefault(group, [])
        if row.subject not in subjects:
            subjects.append(row.subject)
    tables = []
    for group, cases in groups.items():
        subjects = names[group]
        rows = [r for by_subject in cases.values() for r in by_subject.values()]
        has_ulp = any(r.ulp_max is not None or ACCURACY_FAILED in r.message for r in rows)
        has_mem = any(r.peak_bytes is not None or MEMORY_FAILED in r.message for r in rows)
        has_m = any(r.m is not None for r in rows)
        speedup = "polyharmonics" in subjects and "scipy" in subjects
        header = ["L", *(["M"] if has_m else []), "points"]
        for name in subjects:
            header.append(f"{name} time (s)")
            if has_ulp:
                header.append(f"{name} max ulp")
            if has_mem:
                header.append(f"{name} peak memory")
        if speedup:
            header.append("speedup vs scipy")
        body = []
        for case in sorted(cases, key=lambda c: (c[4], c[2], c[3] or 0)):
            by_subject = cases[case]
            line = [str(case[2]), *([str(case[3])] if has_m else []), str(case[4])]
            for name in subjects:
                found = by_subject.get(name)
                line.append(_cell_text(found, "seconds"))
                if has_ulp:
                    line.append(_cell_text(found, "ulp"))
                if has_mem:
                    line.append(_cell_text(found, "memory"))
            if speedup:
                lib, ref = by_subject.get("polyharmonics"), by_subject.get("scipy")
                if lib and ref and lib.seconds and ref.seconds is not None:
                    line.append(f"{ref.seconds / lib.seconds:.2f}x")
                else:
                    line.append("-")
            body.append(line)
        tables.append((table_title(*group), header, body))
    return tables


def scaling_slopes(
    result: NumericResult,
) -> list[tuple[str, str, str, int, float, int]]:
    """Least-squares slope of log(time) against log(L) for every series.

    A series is (function, mode, subject, points) with at least two distinct L >= 1.
    For large L the slope is about :func:`expected_slope`: 1 for a single function (a
    recurrence in n); for the associated functions and the harmonics 2 for every
    function in one call (``all``) and 3 for a loop over the single function
    (``loop``); for the Legendre polynomials, which have no order, 1 for ``all`` and 2
    for ``loop``.

    Returns:
        ``(function, mode, subject, points, slope, number of L values)`` tuples.
    """
    series: dict[tuple[str, str, str, int], list[tuple[float, float]]] = {}
    for row in result.rows:
        if row.status == "ok" and row.seconds and row.seconds > 0 and row.L >= 1:
            key = (row.function, row.mode, row.subject, row.points)
            series.setdefault(key, []).append((math.log(row.L), math.log(row.seconds)))
    slopes = []
    for key, pairs in series.items():
        xs = [p[0] for p in pairs]
        if len(set(xs)) < 2:
            continue
        mean_x = sum(xs) / len(xs)
        mean_y = sum(p[1] for p in pairs) / len(pairs)
        sxx = sum((x - mean_x) ** 2 for x in xs)
        sxy = sum((x - mean_x) * (y - mean_y) for x, y in pairs)
        slopes.append((*key, sxy / sxx, len(set(xs))))
    return slopes


def expected_slope(function: str, mode: str) -> int:
    """Asymptotic slope of log(time) against log(L): the number of loops over L.

    One function is a recurrence in n (1). Every degree and order in one call adds
    the loop over the orders (2), and a loop over the single function one more (3).
    The Legendre polynomials have no order: 1 in one call, 2 in a loop.
    """
    if function == "legendre":
        return {"single": 1, "all": 1, "loop": 2}[mode]
    return {"single": 1, "all": 2, "loop": 3}[mode]


SLOPE_HEADER = ["function", "mode", "subject", "points", "slope", "expected", "L values"]


def slope_rows(result: NumericResult) -> list[list[str]]:
    return [
        [
            f, mode, subject, str(count), f"{slope:.2f}",
            f"~{expected_slope(f, mode)}", str(number),
        ]
        for f, mode, subject, count, slope, number in scaling_slopes(result)
    ]  # fmt: skip


_FAILED = (ERROR, TIMEOUT, SKIPPED, NOT_AVAILABLE)


def _rich_table(title: str, header: list[str], body: list[list[str]], left: int = 0) -> Any:
    from rich.markup import escape
    from rich.table import Table

    table = Table(title=title, title_style="bold green")
    for i, name in enumerate(header):
        table.add_column(name, justify="left" if i < left else "right")
    for line in body:
        table.add_row(*[f"[red]{c}[/]" if c in _FAILED else escape(c) for c in line])
    return table


def render_numeric(result: NumericResult, console: Any) -> None:
    """Print the tables of a numeric benchmark and the fitted scaling slopes."""
    for title, header, body in numeric_tables(result):
        _print_table(_rich_table(title, header, body), console)
    slopes = slope_rows(result)
    if slopes:
        title = "Scaling: slope of log(time) against log(L)"
        _print_table(_rich_table(title, SLOPE_HEADER, slopes, left=3), console)


@dataclass
class Comparison:
    """A measurement present in the base and/or the new results."""

    key: tuple[Any, ...]
    label: str
    base: float | None  # seconds
    new: float | None
    base_ulp: float | None = None
    new_ulp: float | None = None
    flags: list[str] = field(default_factory=list)

    @property
    def speedup(self) -> float | None:
        """``base / new``: above 1 the new results are faster."""
        if self.base is None or not self.new:
            return None
        return self.base / self.new


Record = tuple[str, float | None, float | None]  # (label, seconds, ulp)


def _records(result: BenchResult | NumericResult) -> dict[tuple[Any, ...], Record]:
    """``{key: (label, seconds, ulp)}`` of any kind of result."""
    records: dict[tuple[Any, ...], Record] = {}
    if isinstance(result, NumericResult):
        for row in result.rows:
            if row.status == NOT_AVAILABLE:
                continue
            label = f"{row.function} {row.mode} L={row.L}"
            label += "" if row.m is None else f" M={row.m}"
            label += f" N={row.points} {row.subject}"
            if row.function == "associated-legendre":
                label += f" ({row.normalization})"
            seconds = row.seconds if row.status == "ok" else None
            records[("numeric", *row.key())] = (label, seconds, row.ulp_max)
        return records
    for case, cells in zip(result.cases, result.cells, strict=True):
        for method, cell in zip(result.methods, cells, strict=True):
            label = f"{result.kind} {result.case_label(case)} {method}"
            seconds = cell if isinstance(cell, float) else None
            records[(result.kind, result.point, case, method)] = (label, seconds, None)
    return records


def matched(rows: Sequence[Comparison]) -> int:
    """Number of measurements present in both results."""
    return sum(1 for r in rows if "ONLY BASE" not in r.flags and "ONLY NEW" not in r.flags)


#: Flags that count as a regression for ``--fail-on-regression``.
REGRESSION_FLAGS = ("REGRESSION", "ACCURACY", "FAILED")


def compare_results(
    base: BenchResult | NumericResult,
    new: BenchResult | NumericResult,
    *,
    threshold: float = 1.2,
    ulp_threshold: float = 4.0,
) -> list[Comparison]:
    """Match the measurements of two results and flag the changes.

    Flags: ``REGRESSION`` when ``new / base > threshold`` (slower), ``FASTER`` when
    ``base / new > threshold``, ``ACCURACY`` when the error grows beyond
    ``ulp_threshold * max(base error, 1 ulp)`` (a ``nan`` new error is flagged, a
    ``nan`` base error is not compared), ``FAILED`` when the base has a time and
    the new results do not (timeout, error...), and ``ONLY BASE`` / ``ONLY NEW`` for the
    measurements that are in one file only.
    """
    old_records, new_records = _records(base), _records(new)
    keys = [*old_records, *(k for k in new_records if k not in old_records)]
    rows = []
    for key in keys:
        old, cur = old_records.get(key), new_records.get(key)
        label = old[0] if old is not None else cur[0]  # type: ignore[index]
        item = Comparison(
            key,
            label,
            None if old is None else old[1],
            None if cur is None else cur[1],
            None if old is None else old[2],
            None if cur is None else cur[2],
        )
        if old is None:
            item.flags.append("ONLY NEW")
        elif cur is None:
            item.flags.append("ONLY BASE")
        elif item.base is not None and item.new is None:
            item.flags.append("FAILED")
        elif item.base is not None and item.new is not None:
            if item.base > 0 and item.new / item.base > threshold:
                item.flags.append("REGRESSION")
            elif item.new > 0 and item.base / item.new > threshold:
                item.flags.append("FASTER")
        if (
            item.new_ulp is not None
            and item.base_ulp is not None
            and not math.isnan(item.base_ulp)  # nothing to compare with
        ):
            if not item.new_ulp <= ulp_threshold * max(item.base_ulp, 1.0):
                item.flags.append("ACCURACY")
        rows.append(item)
    return rows


COMPARISON_HEADER = [
    "measurement",
    "base (s)",
    "new (s)",
    "speedup",
    "base ulp",
    "new ulp",
    "flags",
]


def comparison_rows(rows: list[Comparison]) -> list[list[str]]:
    """Text cells of a comparison (for the console and markdown)."""
    body = []
    for item in rows:
        speedup = item.speedup
        body.append(
            [
                item.label,
                format_seconds(item.base),
                format_seconds(item.new),
                "-" if speedup is None else f"{speedup:.2f}x",
                format_ulp(item.base_ulp),
                format_ulp(item.new_ulp),
                ", ".join(item.flags),
            ]
        )
    return body


def render_comparison(rows: list[Comparison], console: Any, title: str) -> None:
    """Print a comparison; regressions in red, clear improvements in green."""
    from rich.markup import escape
    from rich.table import Table

    table = Table(title=title, title_style="bold green")
    for name in COMPARISON_HEADER:
        left = name in ("measurement", "flags")
        table.add_column(name, justify="left" if left else "right")
    for line, item in zip(comparison_rows(rows), rows, strict=True):
        style = ""
        if any(flag in REGRESSION_FLAGS for flag in item.flags):
            style = "red"
        elif "FASTER" in item.flags:
            style = "green"
        table.add_row(*[escape(c) for c in line], style=style or None)
    _print_table(table, console)


def symbolic_table(result: BenchResult) -> tuple[str, list[str], list[list[str]]]:
    """Title, header and rows of the times of a symbolic benchmark."""
    header = ["N:M" if result.has_m else "N", *result.methods]
    body = [
        [result.case_label(case), *[format_cell(c) for c in row]]
        for case, row in zip(result.cases, result.cells, strict=True)
    ]
    return result.title(), header, body


# Reports: a list of blocks rendered to markdown or HTML.


@dataclass
class Block:
    """A piece of a report: ``heading``, ``text``, ``table`` or ``image``."""

    kind: str
    text: str = ""
    level: int = 2
    header: list[str] = field(default_factory=list)
    rows: list[list[str]] = field(default_factory=list)
    image: bytes = b""
    name: str = ""


def _md_cell(text: str) -> str:
    return text.replace("|", "\\|").replace("\n", " ")


def render_markdown(blocks: Sequence[Block], images: dict[str, str] | None = None) -> str:
    """Markdown of a report; ``images`` maps the image names to their relative paths."""
    lines: list[str] = []
    for block in blocks:
        if block.kind == "heading":
            lines += ["#" * block.level + " " + block.text, ""]
        elif block.kind == "text":
            lines += [block.text, ""]
        elif block.kind == "table":
            lines.append("| " + " | ".join(_md_cell(h) for h in block.header) + " |")
            lines.append("|" + "|".join("---" for _ in block.header) + "|")
            for row in block.rows:
                lines.append("| " + " | ".join(_md_cell(c) for c in row) + " |")
            lines.append("")
        elif block.kind == "image" and images and block.name in images:
            lines += [f"![{block.text}]({images[block.name]})", ""]
    return "\n".join(lines).rstrip() + "\n"


def render_html(blocks: Sequence[Block], title: str) -> str:
    """A self-contained HTML page (the images are embedded as base64 PNG)."""
    import base64
    import html

    parts = [
        "<!DOCTYPE html>",
        '<html lang="en">',
        "<head>",
        '<meta charset="utf-8">',
        f"<title>{html.escape(title)}</title>",
        "<style>body{font-family:system-ui,sans-serif;margin:2em;max-width:72em}"
        "table{border-collapse:collapse;margin:1em 0}"
        "th,td{border:1px solid #ccc;padding:.25em .6em;text-align:right}"
        "th{background:#f3f3f3}td:first-child,th:first-child{text-align:left}"
        "img{max-width:100%}</style>",
        "</head>",
        "<body>",
    ]
    for block in blocks:
        if block.kind == "heading":
            parts.append(f"<h{block.level}>{html.escape(block.text)}</h{block.level}>")
        elif block.kind == "text":
            parts.append(f"<p>{html.escape(block.text)}</p>")
        elif block.kind == "table":
            parts.append("<table>")
            cells = "".join(f"<th>{html.escape(h)}</th>" for h in block.header)
            parts.append(f"<tr>{cells}</tr>")
            for row in block.rows:
                cells = "".join(f"<td>{html.escape(c)}</td>" for c in row)
                parts.append(f"<tr>{cells}</tr>")
            parts.append("</table>")
        elif block.kind == "image":
            data = base64.b64encode(block.image).decode("ascii")
            alt = html.escape(block.text, quote=True)
            parts.append(f'<figure><img alt="{alt}" src="data:image/png;base64,{data}">')
            parts.append(f"<figcaption>{html.escape(block.text)}</figcaption></figure>")
    parts += ["</body>", "</html>", ""]
    return "\n".join(parts)


def _describe(value: Any) -> str:
    if value is None:
        return "-"
    if isinstance(value, dict):
        items = []
        for key, item in value.items():
            if isinstance(item, dict):
                text = " ".join(str(item[k]) for k in ("name", "version") if item.get(k))
            else:
                text = str(item)
            items.append(f"{key}: {text}")
        return ", ".join(items)
    return str(value)


def environment_rows(environment: dict[str, Any]) -> list[list[str]]:
    return [[key, _describe(value)] for key, value in environment.items()]


Figures = Callable[[NumericResult], list[tuple[str, str, bytes]]]


def report_blocks(
    results: Sequence[tuple[str, BenchResult | NumericResult]],
    *,
    title: str,
    figures: Figures | None = None,
) -> list[Block]:
    """The blocks of a report of several result files.

    Args:
        results: ``(file name, result)`` pairs.
        title: Title of the report.
        figures: Optional function returning ``(name, caption, PNG bytes)`` figures of a
            numeric result (no plots when None).
    """
    blocks = [Block("heading", title, level=1)]
    for index, (name, result) in enumerate(results, start=1):
        blocks.append(Block("heading", name, level=2))
        if isinstance(result, BenchResult):
            what, header, body = symbolic_table(result)
            blocks.append(Block("text", f"Symbolic benchmark: {what}. Times in seconds."))
            blocks.append(Block("table", header=header, rows=body))
            continue
        if result.environment:
            blocks.append(Block("heading", "Environment", level=3))
            rows = environment_rows(result.environment)
            blocks.append(Block("table", header=["key", "value"], rows=rows))
        options = result.options
        repeat = options.get("repeat", "?")
        seed = options.get("seed", "?")
        blocks.append(
            Block(
                "text",
                f"Times: best of {repeat} calls, in seconds; random points with seed "
                f"{seed}. Accuracy: largest error, in ulps of the local size of the "
                "function, of a sample of entries and points against an mpmath "
                "reference (scipy is compared with its Condon-Shortley phase removed); "
                "inf where an infinite result is wrong, nan if any result is nan "
                "(an infinity where the exact value is beyond the float range is "
                "correct and not counted). "
                "A speedup above 1 means that polyharmonics is faster than scipy.",
            )
        )
        for what, header, body in numeric_tables(result):
            blocks.append(Block("heading", what, level=3))
            blocks.append(Block("table", header=header, rows=body))
        slopes = slope_rows(result)
        if slopes:
            blocks.append(Block("heading", "Scaling", level=3))
            blocks.append(
                Block(
                    "text",
                    "Least-squares slope of log(time) against log(L). For large L it "
                    "approaches the expected value: 1 for one function (single); 2 "
                    "for every degree and order in one call (all) and 3 for a loop "
                    "over them for the associated functions and the harmonics; 1 "
                    "(all) and 2 (loop) for the Legendre polynomials, which have no "
                    "order.",
                )
            )
            blocks.append(Block("table", header=SLOPE_HEADER, rows=slopes))
        if figures is not None:
            stem = f"{index}-{Path(name).stem}"  # unique even for r.csv and r.json
            for fig_name, caption, png in figures(result):
                blocks.append(Block("image", caption, image=png, name=f"{stem}-{fig_name}"))
    return blocks
