"""``benchmark`` commands: time the different methods that calculate each function."""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Annotated, Any

import typer

from . import _bench_engine as engine
from ._common import console, err_console, error, output_path, require
from ._parsing import parse_angle_pairs, parse_degrees, parse_floats, parse_pairs

app = typer.Typer(
    help="Benchmark the methods that calculate the functions of this package.",
    no_args_is_help=True,
)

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
            )
        except engine.BenchmarkError as exc:
            raise error(str(exc)) from None

    engine.render_table(result, console)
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


@app.command("legendre")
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
    )


@app.command("associated-legendre")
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
    )


@app.command("spherical-harmonic")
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
    )
