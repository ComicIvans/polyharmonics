"""``benchmark`` commands.

* ``benchmark symbolic legendre|associated-legendre|spherical-harmonic``: time the
  symbolic methods that calculate each function (also available, for compatibility,
  as ``benchmark legendre`` etc.).
* ``benchmark numeric``: the numeric functions of the library against scipy (time,
  accuracy against mpmath and, optionally, memory).
* ``benchmark report build|compare``: reports (markdown/HTML) of saved results and
  comparisons between two runs (speedups, regressions).
"""

from __future__ import annotations

import datetime
import importlib.util
import math
import os
from collections.abc import Callable, Sequence
from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any

import typer
from rich.markup import escape

from . import _bench_engine as engine
from ._common import INSTALL_HINT, console, err_console, error, output_path, require
from ._parsing import parse_angle_pairs, parse_degrees, parse_floats, parse_pairs

app = typer.Typer(
    help="Benchmark the functions of this package: the symbolic methods, the numeric "
    "functions against SciPy, and reports of the results.",
    no_args_is_help=True,
)
symbolic_app = typer.Typer(
    help="Time the symbolic methods that calculate each function (and, with --eval, "
    "evaluate it).",
    no_args_is_help=True,
)
report_app = typer.Typer(
    help="Build reports from saved results and compare two runs.",
    no_args_is_help=True,
)
app.add_typer(symbolic_app, name="symbolic")
app.add_typer(report_app, name="report")

_WORKER = "polyharmonics.cli._bench_worker"

LEGENDRE_METHODS = [
    engine.Method("Definition w/ storage", f"{_WORKER}:legendre_def_store"),
    engine.Method("Definition w/o storage", f"{_WORKER}:legendre_def_no_store"),
    engine.Method("Recursion w/ storage", f"{_WORKER}:legendre_rec_store"),
    engine.Method("Recursion w/o storage", f"{_WORKER}:legendre_rec_no_store"),
    engine.Method("Explicit expression", f"{_WORKER}:legendre_expression"),
    engine.Method("legendre()", f"{_WORKER}:legendre_default"),
]
ASSOCIATED_METHODS = [
    engine.Method("Definition w/ storage", f"{_WORKER}:associated_def_store"),
    engine.Method("Definition w/o storage", f"{_WORKER}:associated_def_no_store"),
    engine.Method("Recursion w/ storage", f"{_WORKER}:associated_rec_store"),
    engine.Method("Recursion w/o storage", f"{_WORKER}:associated_rec_no_store"),
    engine.Method("Alternative recursion", f"{_WORKER}:associated_rec_alt"),
    engine.Method("associated_legendre()", f"{_WORKER}:associated_default"),
]
SPHERICAL_METHODS = [
    engine.Method("spherical_harmonic()", f"{_WORKER}:spherical_default"),
]

MaxTimeOption = Annotated[
    float,
    typer.Option(
        "--max-time",
        help="Maximum time in seconds for each calculation; slower ones are stopped "
        "(TIMEOUT) and larger cases are not run with that method (SKIPPED).",
    ),
]
RepeatOption = Annotated[
    int,
    typer.Option(
        "--repeat",
        min=1,
        help="Run every calculation this many times and keep the best time.",
    ),
]
CsvOption = Annotated[
    Path | None,
    typer.Option(
        "--csv",
        help="Also save the results to this CSV file ('.csv' is added if missing).",
        dir_okay=False,
    ),
]
ForceOption = Annotated[
    bool, typer.Option("--force", "-f", help="Overwrite the CSV file if it exists.")
]
PlotOption = Annotated[bool, typer.Option("--plot", help="Plot the results.")]
CheckOption = Annotated[
    bool,
    typer.Option(
        "--check",
        help="Compare the evaluated values with SciPy (needs --eval); exits with code 1 "
        "if any method is off by more than --rtol.",
    ),
]
RtolOption = Annotated[
    float,
    typer.Option(
        "--rtol",
        min=0.0,
        help="Tolerance of --check for the error |value - scipy| / max(|scipy|, 1).",
    ),
]
MemoryOption = Annotated[
    bool,
    typer.Option(
        "--memory",
        help="Also measure the peak memory of every calculation (and the memory it keeps, "
        "e.g. in caches) with tracemalloc, in a separate untimed run.",
    ),
]
SizesOption = Annotated[
    bool,
    typer.Option(
        "--sizes",
        help="Also show the size of every result (nodes of the expression tree).",
    ),
]


def _run(
    *,
    kind: str,
    point: str,
    cases: Sequence[tuple[int, ...]],
    methods: Sequence[engine.Method],
    make_args: Callable[[tuple[int, ...]], tuple[Any, ...]],
    max_time: float,
    repeat: int,
    csv: Path | None,
    force: bool,
    plot: bool,
    check: bool,
    rtol: float,
    memory: bool = False,
    sizes: bool = False,
) -> None:
    limit = engine.MAX_JOB_TIME / repeat
    if not 0 < max_time <= limit:  # also rejects nan
        raise typer.BadParameter(
            f"must be a number of seconds in (0, {limit:g}] (the limit is "
            f"{engine.MAX_JOB_TIME:g} divided by --repeat).",
            param_hint="'--max-time'",
        )
    if math.isnan(rtol):
        raise typer.BadParameter("must be a number.", param_hint="'--rtol'")
    if check and not point:
        raise typer.BadParameter("--check needs --eval.", param_hint="'--check'")
    csv_path = (
        output_path(csv, force=force, option="'--csv'", default_suffix=".csv")
        if csv is not None
        else None
    )
    if check:
        require("scipy.special")

    with err_console.status("Starting the benchmark worker", spinner="dots") as status:
        try:
            engine.get_worker().ensure_started()
            result = engine.run_benchmark(
                kind=kind,
                point=point,
                cases=cases,
                methods=methods,
                make_args=make_args,
                max_time=max_time,
                repeat=repeat,
                on_progress=lambda text: status.update(f"[bold yellow]Benchmarking {text}"),
                memory=memory,
                sizes=sizes,
            )
        except engine.BenchmarkError as exc:
            raise error(str(exc)) from None

    engine.render_table(result, console)
    if memory:
        engine.render_memory(result, console)
    if sizes:
        engine.render_sizes(result, console)
    for message in result.errors:
        err_console.print(f"[bold red]ERROR:[/] {message}", markup=True, soft_wrap=True)

    mismatches = 0
    if check:
        errors = engine.check_errors(result, make_args)
        mismatches = engine.render_check(result, errors, rtol, console)

    if csv_path is not None:
        try:
            engine.write_csv(result, csv_path)
        except OSError as exc:
            raise error(f"cannot write {csv_path}: {exc.strerror or exc}") from None
        err_console.print(f"Results saved to {csv_path}", markup=False, soft_wrap=True)

    if plot:
        from .plot_cmd import plot_benchmark

        plot_benchmark(result, log_scale=False, save=None, show=True)

    if result.errors or mismatches:
        raise typer.Exit(code=1)


def _sorted_unique(cases: Sequence[tuple[int, ...]]) -> list[tuple[int, ...]]:
    return sorted(set(cases), key=lambda c: tuple(abs(i) for i in c) + c)


@symbolic_app.command("legendre")
def legendre_bench_command(
    degrees: Annotated[
        str,
        typer.Argument(
            help="Degree(s) N: every method calculates P₀, ..., P_N. An integer or a "
            "comma-separated list of integers.",
            metavar="DEGREE",
            show_default=False,
        ),
    ],
    evaluate: Annotated[
        float | None,
        typer.Option(
            "--eval", help="Evaluate the polynomials at this number.", metavar="X"
        ),
    ] = None,
    max_time: MaxTimeOption = 60.0,
    repeat: RepeatOption = 1,
    csv: CsvOption = None,
    force: ForceOption = False,
    plot: PlotOption = False,
    check: CheckOption = False,
    rtol: RtolOption = 1e-9,
    memory: MemoryOption = False,
    sizes: SizesOption = False,
) -> None:
    """Benchmark the calculation of the Legendre polynomials P₀, ..., P_N."""
    cases = _sorted_unique([(n,) for n in parse_degrees(degrees)])
    if evaluate is not None:
        parse_floats(str(evaluate), "'--eval'")  # rejects nan and inf
    _run(
        kind="legendre",
        point="" if evaluate is None else repr(evaluate),
        cases=cases,
        methods=LEGENDRE_METHODS,
        make_args=lambda case: (case[0], evaluate),
        max_time=max_time,
        repeat=repeat,
        csv=csv,
        force=force,
        plot=plot,
        check=check,
        rtol=rtol,
        memory=memory,
        sizes=sizes,
    )


@symbolic_app.command("associated-legendre")
def associated_legendre_bench_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="Degree(s) N and order(s) M: a pair N:M or a comma-separated list of "
            "pairs.",
            metavar="N:M",
            show_default=False,
        ),
    ],
    evaluate: Annotated[
        float | None,
        typer.Option(
            "--eval",
            min=-1.0,
            max=1.0,
            help="Evaluate the functions at this number in [-1, 1].",
            metavar="X",
        ),
    ] = None,
    max_time: MaxTimeOption = 60.0,
    repeat: RepeatOption = 1,
    csv: CsvOption = None,
    force: ForceOption = False,
    plot: PlotOption = False,
    check: CheckOption = False,
    rtol: RtolOption = 1e-9,
    memory: MemoryOption = False,
    sizes: SizesOption = False,
) -> None:
    """Benchmark the calculation of associated Legendre functions Pₙᵐ."""
    if evaluate is not None:
        # Older typer versions let nan through min/max.
        parse_floats(str(evaluate), "'--eval'")  # rejects nan and inf
    cases = _sorted_unique(parse_pairs(pairs))
    _run(
        kind="associated-legendre",
        point="" if evaluate is None else repr(evaluate),
        cases=cases,
        methods=ASSOCIATED_METHODS,
        make_args=lambda case: (case[0], case[1], evaluate),
        max_time=max_time,
        repeat=repeat,
        csv=csv,
        force=force,
        plot=plot,
        check=check,
        rtol=rtol,
        memory=memory,
        sizes=sizes,
    )


@symbolic_app.command("spherical-harmonic")
def spherical_harmonic_bench_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="Degree(s) N and order(s) M: a pair N:M or a comma-separated list of "
            "pairs.",
            metavar="N:M",
            show_default=False,
        ),
    ],
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--eval",
            help="Evaluate the harmonics at these angles in radians: a single pair "
            "THETA:PHI.",
            metavar="THETA:PHI",
        ),
    ] = None,
    max_time: MaxTimeOption = 60.0,
    repeat: RepeatOption = 1,
    csv: CsvOption = None,
    force: ForceOption = False,
    plot: PlotOption = False,
    check: CheckOption = False,
    rtol: RtolOption = 1e-9,
    memory: MemoryOption = False,
    sizes: SizesOption = False,
) -> None:
    """Benchmark the calculation of spherical harmonics Yₙᵐ."""
    cases = _sorted_unique(parse_pairs(pairs))
    th: float | None = None
    phi: float | None = None
    if evaluate is not None:
        angles = parse_angle_pairs(evaluate)
        if len(angles) != 1:
            raise typer.BadParameter(
                "expected a single pair THETA:PHI.", param_hint="'--eval'"
            )
        th, phi = angles[0]
    _run(
        kind="spherical-harmonic",
        point="" if evaluate is None else f"{th!r}:{phi!r}",
        cases=cases,
        methods=SPHERICAL_METHODS,
        make_args=lambda case: (case[0], case[1], th, phi),
        max_time=max_time,
        repeat=repeat,
        csv=csv,
        force=force,
        plot=plot,
        check=check,
        rtol=rtol,
        memory=memory,
        sizes=sizes,
    )


# The symbolic benchmarks were "benchmark legendre" etc. before "benchmark symbolic".
app.command("legendre", hidden=True)(legendre_bench_command)
app.command("associated-legendre", hidden=True)(associated_legendre_bench_command)
app.command("spherical-harmonic", hidden=True)(spherical_harmonic_bench_command)


# Numeric benchmark against SciPy.


class Normalization(StrEnum):
    """Values accepted by ``benchmark numeric --normalization``."""

    orthonormal = "orthonormal"
    unnormalized = "unnormalized"


def _choices(value: str, allowed: Sequence[str], hint: str) -> list[str]:
    items = [item.strip().lower() for item in value.split(",")]
    if not value.strip() or any(not item for item in items):
        raise typer.BadParameter(
            "empty value in the comma-separated list.", param_hint=hint
        )
    for item in items:
        if item not in allowed:
            raise typer.BadParameter(
                f"unknown value {item!r} (use {', '.join(allowed)}).", param_hint=hint
            )
    return list(dict.fromkeys(items))


def _positive(value: str, hint: str) -> list[int]:
    numbers = sorted(set(parse_degrees(value, hint)))
    if numbers[0] < 1:
        raise typer.BadParameter("the numbers must be >= 1.", param_hint=hint)
    return numbers


def _order_rule(value: str) -> str | int:
    text = value.strip().lower()
    if text in ("half", "max", "zero"):
        return text
    try:
        return int(text)
    except ValueError:
        raise typer.BadParameter(
            f"{value!r} is not an integer, half, max or zero.", param_hint="'--order'"
        ) from None


def _numeric_output(out: str, force: bool) -> Path:
    """Validate ``--out`` (a CSV or JSON file, or a folder) and return the file.

    A folder is an existing directory or a name that ends with a path separator
    (``results/``); a missing folder is created if its parent exists. A new
    ``numeric-<date>.json`` file is created in it, never overwriting another one.
    """
    if not out.strip():
        raise typer.BadParameter("empty file name.", param_hint="'--out'")
    separators = tuple(sep for sep in ("/", os.sep, os.altsep) if sep)
    path = Path(out).expanduser()
    if out.endswith(separators) or path.is_dir():
        if path.exists() and not path.is_dir():
            raise typer.BadParameter(f"{path} is not a folder.", param_hint="'--out'")
        if not path.exists():
            if not path.resolve().parent.is_dir():
                raise typer.BadParameter(
                    f"the folder {path.resolve().parent} does not exist.",
                    param_hint="'--out'",
                )
            try:
                path.mkdir()
            except OSError as exc:
                raise error(f"cannot create {path}: {exc.strerror or exc}") from None
        stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
        candidate = path / f"numeric-{stamp}.json"
        i = 1
        while candidate.exists():
            candidate = path / f"numeric-{stamp}-{i}.json"
            i += 1
        path = candidate
    path = output_path(
        path,
        force=force,
        option="'--out'",
        default_suffix=".csv",
        suffixes=(".csv", ".json"),
    )
    if path.suffix.lower() == ".csv":
        env = engine.sidecar_path(path)
        if env.exists() and not force:
            raise typer.BadParameter(
                f"{env} already exists (use --force to overwrite it).",
                param_hint="'--out'",
            )
    return path


def _require_scipy() -> None:
    special = require("scipy.special")
    if not hasattr(special, "sph_harm_y_all"):
        raise error(
            "the comparison needs scipy >= 1.15 (sph_harm_y_all, assoc_legendre_p_all). "
            'Upgrade it with: pip install -U "polyharmonics[cli]"'
        )


@app.command("numeric")
def numeric_command(
    functions: Annotated[
        str,
        typer.Option(
            "--fun",
            "-F",
            help="Function(s), comma-separated: legendre, associated-legendre, "
            "spherical-harmonic.",
            metavar="FUN",
        ),
    ] = "legendre,associated-legendre,spherical-harmonic",
    degrees: Annotated[
        str,
        typer.Option(
            "--L",
            "-L",
            "--degrees",
            help="Maximum degree(s) L, comma-separated (the degree of the function in "
            "the single mode).",
            metavar="L",
        ),
    ] = "8,32,128",
    points: Annotated[
        str,
        typer.Option(
            "--points",
            "-N",
            help="Number(s) of random evaluation points, comma-separated.",
            metavar="N",
        ),
    ] = "100",
    modes: Annotated[
        str,
        typer.Option(
            "--mode",
            help="Mode(s), comma-separated: single (one function of degree L), all "
            "(every degree up to L in one call: the *_all functions) or loop (every "
            "degree up to L, one call per function).",
            metavar="MODE",
        ),
    ] = "single,all",
    against: Annotated[
        str,
        typer.Option(
            "--against",
            help="Implementation(s) to compare with, comma-separated: scipy, mpmath "
            "(the library with backend='mpmath', single mode only) or none.",
            metavar="NAMES",
        ),
    ] = "scipy",
    order: Annotated[
        str,
        typer.Option(
            "--order",
            help="Order M of the single mode: an integer, half (L//2), max (L) or zero.",
            metavar="M",
        ),
    ] = "half",
    normalization: Annotated[
        Normalization,
        typer.Option(
            "--normalization",
            help="Normalization of the associated Legendre functions (the spherical "
            "harmonics are orthonormal). Unnormalized values overflow for large L.",
        ),
    ] = Normalization.orthonormal,
    repeat: Annotated[
        int,
        typer.Option("--repeat", min=1, help="Keep the best time of this many calls."),
    ] = 5,
    accuracy: Annotated[
        bool,
        typer.Option(
            "--accuracy/--no-accuracy",
            help="Measure the largest error in ulps against an mpmath reference (on a "
            "sample of the entries and of the points).",
        ),
    ] = True,
    memory: Annotated[
        bool,
        typer.Option(
            "--memory",
            help="Also measure the peak memory of every calculation with tracemalloc "
            "(in a separate, untimed call).",
        ),
    ] = False,
    seed: Annotated[
        int, typer.Option("--seed", help="Seed of the random evaluation points.")
    ] = 0,
    max_time: Annotated[
        float,
        typer.Option(
            "--max-time",
            help="Maximum time in seconds of each call; slower ones are stopped "
            "(TIMEOUT) and larger cases of that implementation are SKIPPED.",
        ),
    ] = 60.0,
    max_output: Annotated[
        float,
        typer.Option(
            "--max-output",
            help="Largest output array in MiB; larger cases are SKIPPED.",
            metavar="MIB",
        ),
    ] = 512.0,
    out: Annotated[
        str | None,
        typer.Option(
            "--out",
            "-o",
            help="Save the results: a .csv file (plus a .env.json file with the "
            "environment), a .json file, or a folder (an existing one, or a name ending "
            "in / that is created): a new numeric-<date>.json file is written in it.",
            metavar="PATH",
        ),
    ] = None,
    force: Annotated[
        bool, typer.Option("--force", "-f", help="Overwrite the --out files.")
    ] = False,
    plot: Annotated[
        bool, typer.Option("--plot", help="Plot the time against L (log-log).")
    ] = False,
) -> None:
    """Compare the numeric functions of the library with SciPy: time, accuracy, memory.

    The times are the best of --repeat calls after an untimed warm-up, in a separate
    worker process. SciPy includes the Condon-Shortley phase (-1)^m: it is removed only
    to compute the accuracy, never in the timed calls.
    """
    function_list = _choices(functions, engine.FUNCTIONS, "'--fun'")
    degree_list = sorted(set(parse_degrees(degrees, "'--L'")))
    point_list = _positive(points, "'--points'")
    mode_list = _choices(modes, engine.MODES, "'--mode'")
    others = _choices(against, ("scipy", "mpmath", "none"), "'--against'")
    if "none" in others and len(others) > 1:
        raise typer.BadParameter("none cannot be combined.", param_hint="'--against'")
    subjects = ["polyharmonics", *(o for o in others if o != "none")]
    rule = _order_rule(order)
    if not 0 < max_time <= engine.MAX_JOB_TIME / (repeat + 1):  # also rejects nan
        raise typer.BadParameter(
            f"must be a number of seconds in (0, {engine.MAX_JOB_TIME / (repeat + 1):g}].",
            param_hint="'--max-time'",
        )
    if not 0 < max_output < math.inf:
        raise typer.BadParameter("must be a positive number.", param_hint="'--max-output'")
    out_path = _numeric_output(out, force) if out is not None else None
    if "scipy" in subjects:
        _require_scipy()

    with err_console.status("Starting the benchmark worker", spinner="dots") as status:
        try:
            engine.get_worker().ensure_started()
            result = engine.run_numeric_benchmark(
                function_list,
                L=degree_list,
                points=point_list,
                mode=mode_list,
                subjects=subjects,
                order=rule,
                normalization=normalization.value,
                repeat=repeat,
                accuracy=accuracy,
                memory=memory,
                seed=seed,
                max_time=max_time,
                max_output=int(max_output * 2**20),
                on_progress=lambda text: status.update(f"[bold yellow]Benchmarking {text}"),
            )
        except engine.BenchmarkError as exc:
            raise error(str(exc)) from None

    engine.render_numeric(result, console)
    for message in result.warnings:
        err_console.print(f"[bold yellow]WARNING:[/] {escape(message)}", soft_wrap=True)
    too_large = sorted({r.L for r in result.rows if r.message == engine.ORDER_TOO_LARGE})
    if too_large:
        err_console.print(
            f"Note: --order {order} is larger than L = "
            f"{', '.join(map(str, too_large))}: those cases were SKIPPED.",
            markup=False,
            soft_wrap=True,
        )
    for message in result.errors:
        err_console.print(f"[bold red]ERROR:[/] {escape(message)}", soft_wrap=True)

    if out_path is not None:
        try:
            written = engine.write_numeric(result, out_path)
        except OSError as exc:
            raise error(f"cannot write {out_path}: {exc.strerror or exc}") from None
        names = " and ".join(str(p) for p in written)
        err_console.print(f"Results saved to {names}", markup=False, soft_wrap=True)

    if plot:
        from .plot_cmd import plot_numeric

        plot_numeric(result, accuracy=False, save=None, show=True)

    if result.errors:
        raise typer.Exit(code=1)


# Reports.


def _read(path: Path, hint: str) -> engine.BenchResult | engine.NumericResult:
    if not path.is_file():
        raise typer.BadParameter(f"file {path} not found.", param_hint=hint)
    try:
        return engine.read_results(path)
    except engine.CSVFormatError as exc:
        raise error(f"{path} is not a polyharmonics benchmark file: {exc}") from None


def _result_files(files: Sequence[Path]) -> list[Path]:
    """The files of ``report build``: an environment sidecar is replaced by its CSV.

    So ``results/*`` and ``results/*.json`` work when the results were saved as CSV.
    Repeated files are read once.
    """
    chosen: list[Path] = []
    seen: set[Path] = set()
    for path in files:
        csv_file = engine.csv_of_sidecar(path) if path.is_file() else None
        if csv_file is not None:
            if not csv_file.is_file():
                raise error(
                    f"{path} only has the environment of {csv_file.name}, which was "
                    "not found."
                )
            if csv_file.resolve() not in seen:
                err_console.print(
                    f"Reading {csv_file} (the results of {path.name}).",
                    markup=False,
                    soft_wrap=True,
                )
            path = csv_file
        key = path.resolve()
        if key not in seen:
            seen.add(key)
            chosen.append(path)
    return chosen


def _report_figures(
    plots: bool, results: Sequence[engine.BenchResult | engine.NumericResult]
) -> engine.Figures | None:
    if not plots or not any(isinstance(r, engine.NumericResult) for r in results):
        return None
    if importlib.util.find_spec("matplotlib") is None:
        err_console.print(
            "matplotlib is not installed: the report has no plots. " + INSTALL_HINT,
            markup=False,
            soft_wrap=True,
        )
        return None
    from .plot_cmd import numeric_figures

    return numeric_figures


def _write_text(path: Path, text: str) -> None:
    try:
        path.write_text(text, encoding="utf-8", newline="\n")
    except OSError as exc:
        raise error(f"cannot write {path}: {exc.strerror or exc}") from None
    err_console.print(f"Report saved to {path}", markup=False, soft_wrap=True)


@report_app.command("build")
def report_build_command(
    files: Annotated[
        list[Path],
        typer.Argument(
            help="Result files: written by 'benchmark numeric --out' (CSV or JSON) or "
            "by the symbolic benchmarks with --csv.",
            metavar="FILES...",
            show_default=False,
        ),
    ],
    md: Annotated[
        Path | None,
        typer.Option(
            "--md",
            help="Write a markdown report; its plots are saved as PNG files in the "
            "folder <name>_files next to it.",
        ),
    ] = None,
    html: Annotated[
        Path | None,
        typer.Option("--html", help="Write a self-contained HTML report (plots embedded)."),
    ] = None,
    title: Annotated[
        str, typer.Option("--title", help="Title of the report.")
    ] = "polyharmonics benchmark report",
    plots: Annotated[
        bool,
        typer.Option("--plots/--no-plots", help="Include plots (needs matplotlib)."),
    ] = True,
    force: Annotated[
        bool, typer.Option("--force", "-f", help="Overwrite existing report files.")
    ] = False,
) -> None:
    """Build a markdown or HTML report (environment, tables, scaling, plots).

    Without --md and --html, the markdown (without plots) is printed.
    """
    md_path = (
        output_path(
            md, force=force, option="'--md'", default_suffix=".md", suffixes=(".md",)
        )
        if md is not None
        else None
    )
    html_path = (
        output_path(
            html,
            force=force,
            option="'--html'",
            default_suffix=".html",
            suffixes=(".html", ".htm"),
        )
        if html is not None
        else None
    )
    results = [(path.name, _read(path, "FILES...")) for path in _result_files(files)]
    if md_path is None and html_path is None:
        blocks = engine.report_blocks(results, title=title)
        text = engine.render_markdown(blocks)
        typer.echo(text, nl=not text.endswith("\n"))  # verbatim: never wrapped
        return
    figures = _report_figures(plots, [r for _, r in results])
    blocks = engine.report_blocks(results, title=title, figures=figures)
    if md_path is not None:
        images: dict[str, str] = {}
        pictures = [b for b in blocks if b.kind == "image"]
        if pictures:
            folder = md_path.with_name(md_path.stem + "_files")
            try:
                folder.mkdir(exist_ok=True)
                for block in pictures:
                    (folder / f"{block.name}.png").write_bytes(block.image)
                    images[block.name] = f"{folder.name}/{block.name}.png"
            except OSError as exc:
                raise error(f"cannot write {folder}: {exc.strerror or exc}") from None
        _write_text(md_path, engine.render_markdown(blocks, images))
    if html_path is not None:
        _write_text(html_path, engine.render_html(blocks, title))


@report_app.command("compare")
def report_compare_command(
    base: Annotated[
        Path,
        typer.Argument(help="Results of the reference run.", show_default=False),
    ],
    new: Annotated[
        Path,
        typer.Argument(help="Results of the new run.", show_default=False),
    ],
    threshold: Annotated[
        float,
        typer.Option(
            "--threshold",
            help="A measurement is a REGRESSION when new / base time > THRESHOLD (and "
            "FASTER when base / new > THRESHOLD).",
        ),
    ] = 1.2,
    ulp_threshold: Annotated[
        float,
        typer.Option(
            "--ulp-threshold",
            help="An ACCURACY regression is an error above ULP_THRESHOLD times the base "
            "error (at least 1 ulp).",
        ),
    ] = 4.0,
    fail_on_regression: Annotated[
        bool,
        typer.Option(
            "--fail-on-regression",
            help="Exit with code 1 if there is any REGRESSION, ACCURACY or FAILED flag "
            "(or if no measurement is in both files).",
        ),
    ] = False,
    md: Annotated[
        Path | None, typer.Option("--md", help="Also write the comparison as markdown.")
    ] = None,
    force: Annotated[
        bool, typer.Option("--force", "-f", help="Overwrite the --md file.")
    ] = False,
) -> None:
    """Compare two saved results: speedups, and regressions flagged."""
    for value, hint in ((threshold, "'--threshold'"), (ulp_threshold, "'--ulp-threshold'")):
        if not 1 <= value < math.inf:  # also rejects nan
            raise typer.BadParameter("must be a number >= 1.", param_hint=hint)
    md_path = (
        output_path(
            md, force=force, option="'--md'", default_suffix=".md", suffixes=(".md",)
        )
        if md is not None
        else None
    )
    old, cur = _read(base, "BASE"), _read(new, "NEW")
    if isinstance(old, engine.NumericResult) != isinstance(cur, engine.NumericResult):
        raise error("cannot compare the results of a numeric and of a symbolic benchmark.")
    rows = engine.compare_results(
        old, cur, threshold=threshold, ulp_threshold=ulp_threshold
    )
    title = f"{new.name} against {base.name}"
    engine.render_comparison(rows, console, title)
    regressions = [r for r in rows if any(f in engine.REGRESSION_FLAGS for f in r.flags)]
    matched = [r.speedup for r in rows if r.speedup is not None and r.speedup > 0]
    summary = f"{len(regressions)} regression(s) in {len(rows)} measurement(s)"
    if matched:
        geometric = math.exp(sum(math.log(s) for s in matched) / len(matched))
        summary += f"; geometric mean speedup {geometric:.2f}x"
    err_console.print(summary, markup=False, soft_wrap=True)
    if md_path is not None:
        blocks = [
            engine.Block("heading", title, level=1),
            engine.Block("text", summary + "."),
            engine.Block(
                "table",
                header=engine.COMPARISON_HEADER,
                rows=engine.comparison_rows(rows),
            ),
        ]
        _write_text(md_path, engine.render_markdown(blocks))
    if not engine.matched(rows):
        err_console.print(
            "[bold red]Error:[/] no measurement is in both files (different functions, "
            "modes, degrees or numbers of points?).",
            soft_wrap=True,
        )
        if fail_on_regression:
            raise typer.Exit(code=1)
    if fail_on_regression and regressions:
        raise typer.Exit(code=1)
