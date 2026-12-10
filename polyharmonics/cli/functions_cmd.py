"""Commands that print the functions: legendre, associated-legendre, spherical-harmonic."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from functools import partial
from time import perf_counter
from typing import TYPE_CHECKING, Annotated, Any

import typer

from ._common import (
    Color,
    err_console,
    function_name,
    phi,
    set_quiet,
    status,
    theta,
    usage_error,
)
from ._options import (
    Backend,
    BackendOption,
    BranchCut,
    BranchCutOption,
    CsphaseOption,
    DiffOption,
    DpsOption,
    Normalization,
    PointsOption,
    QMethod,
    Wrt,
    branch_cut_value,
)
from ._output import (
    DigitsOption,
    Entry,
    FormatOption,
    OutputFormat,
    QuietOption,
    emit,
    format_number,
)
from ._parsing import (
    parse_angle_pairs,
    parse_complexes,
    parse_degrees,
    parse_floats,
    parse_pairs,
    parse_sympy_number,
    read_points,
)

if TYPE_CHECKING:
    import numpy as np

LatexOption = Annotated[
    bool,
    typer.Option(
        "--latex", "-l", help="Print the result(s) in LaTeX format (= --format latex)."
    ),
]
ColorOption = Annotated[
    Color | None,
    typer.Option(
        "--color",
        "-c",
        case_sensitive=False,
        help="Color of the output (the terminal's default color if not given).",
    ),
]
TimeOption = Annotated[
    bool,
    typer.Option("--time", "-t", help="Display the time taken by the calculation."),
]
SecondKindOption = Annotated[
    bool,
    typer.Option(
        "--second-kind",
        "-Q",
        help="Legendre functions of the second kind Qₙ (Qₙᵐ) instead of Pₙ (Pₙᵐ).",
    ),
]
QMethodOption = Annotated[
    QMethod,
    typer.Option(
        "--method",
        case_sensitive=False,
        help="Symbolic construction of the functions of the second kind: rec "
        "(recurrence) or exp (explicit formula).",
    ),
]


def _check_latex_eval(print_latex: bool, evaluate: str | None) -> None:
    if print_latex and evaluate is not None:
        raise typer.BadParameter(
            "--latex/-l and --eval cannot be used together.", param_hint="'--latex'"
        )


def _resolve_format(print_latex: bool, fmt: OutputFormat) -> OutputFormat:
    if print_latex:
        if fmt not in (OutputFormat.text, OutputFormat.latex):
            raise typer.BadParameter(
                f"--latex/-l and --format {fmt.value} cannot be used together.",
                param_hint="'--latex'",
            )
        return OutputFormat.latex
    return fmt


def _compute(
    message: str, display_time: bool, fun: Callable[[], list[Any]], hint: str
) -> list[Any]:
    """Run the library calls, turning invalid arguments into usage errors."""
    start = perf_counter()
    try:
        with status(message):
            results = fun()
    except (ValueError, TypeError, OverflowError) as exc:
        raise usage_error(exc, hint) from None
    if display_time:
        elapsed = perf_counter() - start
        err_console.print(
            f"[bold green]Done![/] [bold]Time taken: {elapsed:.6f} seconds[/]"
        )
    return results


def _check_backend(backend: Backend, dps: int | None, at_given: bool) -> None:
    if dps is not None and backend is not Backend.mpmath:
        raise typer.BadParameter("--dps needs --backend mpmath.", param_hint="'--dps'")
    if backend is not Backend.numpy and not at_given:
        raise typer.BadParameter(
            "--backend only applies to numeric evaluation (--at or --points).",
            param_hint="'--backend'",
        )


def _points(
    evaluate: str | None,
    points_file: str | None,
    *,
    columns: int,
    backend: Backend,
    complex_ok: bool = False,
) -> list[Any] | None:
    """The evaluation points of --at/--eval or --points (None if neither is given)."""
    if evaluate is not None and points_file is not None:
        raise typer.BadParameter(
            "--at/--eval and --points cannot be used together.", param_hint="'--points'"
        )
    if points_file is not None:
        array = read_points(points_file, "'--points'", columns=columns)
        if columns == 1:
            return [float(v) for v in array]
        return [tuple(float(v) for v in row) for row in array]
    if evaluate is None:
        return None
    if columns == 2:
        if backend is not Backend.sympy:
            return list(parse_angle_pairs(evaluate))
        pairs = []
        for item in _split(evaluate):
            parts = item.split(":")
            if len(parts) != 2:
                raise typer.BadParameter(
                    f"{item!r} is not a pair of angles THETA:PHI (e.g. pi/3:1).",
                    param_hint="'--at'",
                )
            pair = tuple(parse_sympy_number(part, "'--at'") for part in parts)
            if not all(value.is_real for value in pair):
                raise typer.BadParameter(
                    f"{item!r} is not a pair of real angles.", param_hint="'--at'"
                )
            pairs.append(pair)
        return pairs
    if backend is Backend.sympy:  # exact points: 1/2, 0.5 (= 1/2), sqrt(2)/2
        values = [parse_sympy_number(item, "'--at'") for item in _split(evaluate)]
        for value in values:
            if not value.is_real:
                raise typer.BadParameter(
                    f"{value} is not a real number.", param_hint="'--at'"
                )
        return values
    if complex_ok:
        values = parse_complexes(evaluate, "'--at'")
        return [v.real if v.imag == 0 else v for v in values]
    return list(parse_floats(evaluate))


def _evaluate(fun: Callable[[Any], Any], points: Sequence[Any], vectorize: bool) -> Any:
    """Values at every point: one array call (numpy and mpmath) or one call per point."""
    if not vectorize:
        return [fun(p) for p in points]
    import numpy as np

    result = fun(np.asarray(points))
    if isinstance(result, tuple):
        return [tuple(part[i] for part in result) for i in range(len(points))]
    return [result[i] for i in range(len(points))]


def _evaluate_angles(
    fun: Callable[[Any, Any], Any], points: Sequence[tuple[Any, Any]], vectorize: bool
) -> Any:
    if not vectorize:
        return [fun(t, p) for t, p in points]
    import numpy as np

    array: np.ndarray = np.asarray(points, dtype=float)
    result = fun(array[:, 0], array[:, 1])
    if isinstance(result, tuple):
        return [tuple(part[i] for part in result) for i in range(len(points))]
    return [result[i] for i in range(len(points))]


def _split(value: str) -> list[str]:
    items = [item.strip() for item in value.split(",")]
    if any(not item for item in items):
        raise typer.BadParameter(
            "empty value in the comma-separated list.", param_hint="'--at'"
        )
    return items


def _point_text(point: Any, polar: bool) -> str:
    text = format_number(point)
    if isinstance(point, complex) and text.startswith("("):
        text = text[1:-1]
    return f"cos({text})" if polar else text


def _digits(digits: int | None, backend: Backend, dps: int | None) -> int | None:
    """mpmath values are printed with all their --dps digits unless --digits is given."""
    if digits is None and backend is Backend.mpmath:
        return dps or 15
    return digits


def legendre_command(
    degrees: Annotated[
        str,
        typer.Argument(
            help="The degree(s) of the polynomial(s): an integer, a comma-separated "
            "list of integers or ranges (e.g. 2, 0,1,5 or 0..10).",
            metavar="DEGREE",
            show_default=False,
        ),
    ],
    print_latex: LatexOption = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            "--eval",
            help="Evaluate the polynomial(s) at the given number(s): a number or a "
            "comma-separated list of numbers (angles θ in radians with --polar).",
            metavar="X",
        ),
    ] = None,
    color: ColorOption = None,
    display_time: TimeOption = False,
    polar: Annotated[
        bool,
        typer.Option("--polar", "-p", help="Use polar coordinates: x = cos θ."),
    ] = False,
    points_file: PointsOption = None,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
    backend: BackendOption = Backend.numpy,
    dps: DpsOption = None,
    second_kind: SecondKindOption = False,
    branch_cut: BranchCutOption = BranchCut.two,
    method: QMethodOption = QMethod.rec,
) -> None:
    """Calculate and print Legendre polynomial(s) Pₙ(x), or functions Qₙ(x)."""
    from polyharmonics import legendre
    from polyharmonics.legendre_second_kind import legendre_q

    if quiet:
        set_quiet(True)
    _check_latex_eval(print_latex, evaluate)
    _check_latex_eval(print_latex, points_file)
    fmt = _resolve_format(print_latex, fmt)
    n_values = parse_degrees(degrees, ranges=True)
    cut = branch_cut_value(branch_cut)
    points = _points(evaluate, points_file, columns=1, backend=backend, complex_ok=cut == 3)
    _check_backend(backend, dps, points is not None)
    if second_kind and backend is not Backend.numpy:
        raise typer.BadParameter(
            "--second-kind only supports the numpy backend.", param_hint="'--backend'"
        )
    if not second_kind and (cut != 2 or method is not QMethod.rec):
        raise typer.BadParameter(
            "--branch-cut and --method need --second-kind.", param_hint="'--second-kind'"
        )
    letter = "Q" if second_kind else "P"

    def one(n: int, at: Any = None) -> Any:
        if second_kind:
            return legendre_q(n, polar=polar, at=at, branch_cut=cut, method=method.value)
        return legendre(n, polar=polar, at=at, backend=backend.value, dps=dps)

    plural = "s" if len(n_values) > 1 else ""
    message = (
        f"Calculating Legendre function{plural} of the second kind"
        if second_kind
        else f"Calculating Legendre polynomial{plural}"
    )
    if points is None:
        results = _compute(
            message, display_time, lambda: [one(n) for n in n_values], "DEGREE"
        )
    else:
        pts = points
        vectorize = backend is not Backend.sympy
        results = _compute(
            message,
            display_time,
            lambda: [_evaluate(partial(one, n), pts, vectorize) for n in n_values],
            "'--at'",
        )

    arg = f"cos({theta()})" if polar else "x"
    latex_arg = r"\cos\theta" if polar else "x"
    entries: list[Entry] = []
    for n, result in zip(n_values, results, strict=True):
        name = function_name(letter, n)
        if points is None:
            entries.append(
                Entry(
                    name,
                    f"{letter}_{{{n}}}",
                    arg,
                    latex_arg,
                    {"function": letter, "n": n},
                    result,
                )
            )
            continue
        for p, value in zip(points, result, strict=True):
            fields = {"function": letter, "n": n, "theta" if polar else "x": p}
            text = _point_text(p, polar)
            entries.append(Entry(name, f"{letter}_{{{n}}}", text, text, fields, value))
    emit(
        entries,
        fmt,
        symbolic=points is None,
        color=color,
        digits=_digits(digits, backend, dps),
        quiet=quiet,
    )


def associated_legendre_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="The degree(s) N and order(s) M of the function(s): a pair N:M or a "
            "comma-separated list of pairs (e.g. 2:1 or 2:1,3:-2). Ranges: 0..3:1, "
            "4:-2..2, 3:* (every order) or n=0..3 (every pair up to degree 3).",
            metavar="N:M",
            show_default=False,
        ),
    ],
    print_latex: LatexOption = False,
    polar: Annotated[
        bool,
        typer.Option(
            "--polar", "-p", help="Use polar coordinates: x = cos θ, √(1-x²) = sin θ."
        ),
    ] = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            "--eval",
            help="Evaluate the function(s) at the given number(s): a number in [-1, 1] "
            "or a comma-separated list of numbers (any angles θ in radians with "
            "--polar; complex numbers with --branch-cut 3).",
            metavar="X",
        ),
    ] = None,
    color: ColorOption = None,
    display_time: TimeOption = False,
    points_file: PointsOption = None,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        Normalization,
        typer.Option(
            "--normalization",
            "-n",
            case_sensitive=False,
            help="Normalization of the functions.",
        ),
    ] = Normalization.unnormalized,
    diff_n: DiffOption = 0,
    wrt: Annotated[
        Wrt,
        typer.Option(
            "--wrt",
            case_sensitive=False,
            help="Variable of the derivatives (--diff): θ or x.",
        ),
    ] = Wrt.theta,
    branch_cut: BranchCutOption = BranchCut.two,
    backend: BackendOption = Backend.numpy,
    dps: DpsOption = None,
    second_kind: SecondKindOption = False,
    method: QMethodOption = QMethod.rec,
) -> None:
    """Calculate and print associated Legendre function(s) Pₙᵐ(x) (or Qₙᵐ(x)).

    The functions do not include the Condon-Shortley phase (-1)ᵐ unless --csphase is
    given.
    """
    from polyharmonics import associated_legendre
    from polyharmonics.legendre_second_kind import associated_legendre_q

    if quiet:
        set_quiet(True)
    _check_latex_eval(print_latex, evaluate)
    _check_latex_eval(print_latex, points_file)
    fmt = _resolve_format(print_latex, fmt)
    nm_values = parse_pairs(pairs, ranges=True)
    cut = branch_cut_value(branch_cut)
    points = _points(evaluate, points_file, columns=1, backend=backend, complex_ok=cut == 3)
    _check_backend(backend, dps, points is not None)
    if second_kind:
        if backend is not Backend.numpy:
            raise typer.BadParameter(
                "--second-kind only supports the numpy backend.",
                param_hint="'--backend'",
            )
        if normalization is not Normalization.unnormalized or diff_n:
            raise typer.BadParameter(
                "--second-kind cannot be combined with --normalization or --diff.",
                param_hint="'--second-kind'",
            )
    elif method is not QMethod.rec:
        raise typer.BadParameter("--method needs --second-kind.", param_hint="'--method'")
    letter = "Q" if second_kind else "P"

    def one(n: int, m: int, at: Any = None) -> Any:
        if second_kind:
            return associated_legendre_q(
                n,
                m,
                polar=polar,
                at=at,
                csphase=csphase,
                branch_cut=cut,
                method=method.value,
            )
        return associated_legendre(
            n,
            m,
            polar=polar,
            at=at,
            csphase=csphase,
            normalization=normalization.value,
            diff_n=diff_n,
            wrt=wrt.value,
            branch_cut=cut,
            backend=backend.value,
            dps=dps,
        )

    message = "Calculating associated Legendre function" + (
        "s" if len(nm_values) > 1 else ""
    )
    if points is None:
        results = _compute(
            message,
            display_time,
            lambda: [one(n, m) for n, m in nm_values],
            "N:M",
        )
    else:
        pts = points
        vectorize = backend is not Backend.sympy
        results = _compute(
            message,
            display_time,
            lambda: [_evaluate(partial(one, n, m), pts, vectorize) for n, m in nm_values],
            "'--at'",
        )

    arg = f"cos({theta()})" if polar else "x"
    latex_arg = r"\cos\theta" if polar else "x"
    entries: list[Entry] = []
    for (n, m), result in zip(nm_values, results, strict=True):
        name = function_name(letter, n, m)
        latex_name = f"{letter}_{{{n}}}^{{{m}}}"
        base = {"function": letter, "n": n, "m": m}
        if points is None:
            entries.append(Entry(name, latex_name, arg, latex_arg, base, result))
            continue
        for p, value in zip(points, result, strict=True):
            text = _point_text(p, polar)
            fields = {**base, "theta" if polar else "x": p}
            entries.append(Entry(name, latex_name, text, text, fields, value))
    emit(
        entries,
        fmt,
        symbolic=points is None,
        color=color,
        digits=_digits(digits, backend, dps),
        quiet=quiet,
    )


def spherical_harmonic_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="The degree(s) N and order(s) M of the harmonic(s): a pair N:M or a "
            "comma-separated list of pairs (e.g. 2:1 or 2:1,3:-2). Ranges: 0..3:1, "
            "4:-2..2, 3:* (every order) or n=0..3 (every pair up to degree 3).",
            metavar="N:M",
            show_default=False,
        ),
    ],
    print_latex: LatexOption = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            "--eval",
            help="Evaluate the harmonic(s) at the given angles in radians: a pair "
            "THETA:PHI (polar angle θ, azimuth φ) or a comma-separated list of pairs.",
            metavar="THETA:PHI",
        ),
    ] = None,
    color: ColorOption = None,
    display_time: TimeOption = False,
    points_file: Annotated[
        str | None,
        typer.Option(
            "--points",
            help="Read the angles from a file with two columns θ, φ: .npy, or text/CSV "
            "with one point per line ('-' reads standard input).",
            metavar="FILE",
            show_default=False,
        ),
    ] = None,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
    real: Annotated[
        bool,
        typer.Option(
            "--real",
            "-r",
            help="Real (tesseral) harmonics Sₙᵐ: √2 Re Yₙᵐ (m > 0), Yₙ⁰, "
            "√2 Im Yₙ^|m| (m < 0).",
        ),
    ] = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        Normalization,
        typer.Option(
            "--normalization",
            "-n",
            case_sensitive=False,
            help="Normalization of the harmonics.",
        ),
    ] = Normalization.orthonormal,
    diff_n: Annotated[
        int,
        typer.Option(
            "--diff",
            "-d",
            min=0,
            max=2,
            help="Also print the first (1) or first and second (2) derivatives with "
            "respect to θ.",
        ),
    ] = 0,
    backend: BackendOption = Backend.numpy,
    dps: DpsOption = None,
) -> None:
    """Calculate and print spherical harmonic(s) Yₙᵐ(θ, φ) (orthonormal by default).

    The harmonics do not include the Condon-Shortley phase (-1)ᵐ unless --csphase is
    given.
    """
    from polyharmonics import spherical_harmonic

    if quiet:
        set_quiet(True)
    _check_latex_eval(print_latex, evaluate)
    _check_latex_eval(print_latex, points_file)
    fmt = _resolve_format(print_latex, fmt)
    nm_values = parse_pairs(pairs, ranges=True)
    angles = _points(evaluate, points_file, columns=2, backend=backend)
    _check_backend(backend, dps, angles is not None)

    def one(n: int, m: int, th: Any = None, ph: Any = None) -> Any:
        return spherical_harmonic(
            n,
            m,
            th,
            ph,
            real=real,
            csphase=csphase,
            normalization=normalization.value,
            diff_n=diff_n,
            backend=backend.value,
            dps=dps,
        )

    message = "Calculating spherical harmonic" + ("s" if len(nm_values) > 1 else "")
    if angles is None:
        results = _compute(
            message,
            display_time,
            lambda: [one(n, m) for n, m in nm_values],
            "N:M",
        )
    else:
        pts = angles
        vectorize = backend is not Backend.sympy
        results = _compute(
            message,
            display_time,
            lambda: [
                _evaluate_angles(partial(one, n, m), pts, vectorize) for n, m in nm_values
            ],
            "'--at'",
        )

    letter = "S" if real else "Y"
    entries: list[Entry] = []
    for (n, m), result in zip(nm_values, results, strict=True):
        name = function_name(letter, n, m)
        latex_name = f"{letter}_{{{n}}}^{{{m}}}"
        base = {"function": letter, "n": n, "m": m}
        if angles is None:
            entries.append(
                Entry(
                    name,
                    latex_name,
                    f"{theta()}, {phi()}",
                    r"\theta, \varphi",
                    base,
                    result,
                )
            )
            continue
        for (t, p), value in zip(angles, result, strict=True):
            text = f"{format_number(t)}, {format_number(p)}"
            fields = {**base, "theta": t, "phi": p}
            entries.append(Entry(name, latex_name, text, text, fields, value))
    emit(
        entries,
        fmt,
        symbolic=angles is None,
        color=color,
        digits=_digits(digits, backend, dps),
        quiet=quiet,
    )
