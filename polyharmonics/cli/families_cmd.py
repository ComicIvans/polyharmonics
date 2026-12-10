"""Commands for the other families: Gegenbauer, Jacobi, zonal, spin-weighted,
hyperspherical and solid harmonics, harmonic polynomials and Zernike polynomials.

Every command prints the exact expression, or its values with ``--at``/``--points``,
in the formats of :mod:`polyharmonics.cli._output`.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from difflib import get_close_matches
from enum import StrEnum
from functools import partial
from typing import Annotated, Any

import typer
from typer.core import TyperCommand

from ._common import (
    function_name,
    phi,
    set_quiet,
    status,
    theta,
    unicode_output,
    usage_error,
)
from ._options import CsphaseOption, PointsOption, RealOption
from ._output import (
    DigitsOption,
    Entry,
    FormatOption,
    OutputFormat,
    QuietOption,
    emit,
    format_number,
    latex,
)
from ._parsing import (
    parse_angle_pairs,
    parse_floats,
    parse_fraction,
    parse_sympy,
    read_points,
)

LatexOption = Annotated[
    bool, typer.Option("--latex", "-l", help="Print LaTeX (= --format latex).")
]

#: Commands whose positional arguments may be negative numbers (e.g. ``spin -2 2 1``).
NEGATIVE_ARGS = {"ignore_unknown_options": True}


class NegativeArgsCommand(TyperCommand):
    """A command whose arguments may start with ``-`` (``-1/2``, ``-pi/3``).

    With ``ignore_unknown_options`` click passes an unknown option on as one more
    argument, so a mistyped ``--foo`` would be reported as a wrong number of values.
    Tokens that can only be options (``--name`` or a single letter ``-x``) and are not
    options of the command are rejected here with click's "No such option" error.
    """

    def parse_args(self, ctx: Any, args: list[str]) -> list[str]:
        known = {
            name
            for param in self.get_params(ctx)
            if getattr(param, "param_type_name", "") == "option"
            for name in (*param.opts, *param.secondary_opts)
        }
        for token in args:
            # "--" is the end-of-options marker, not a password.
            if token == "--":  # nosec B105
                break
            name = token.split("=", 1)[0]
            looks_like_option = (name.startswith("--") and len(name) > 2) or (
                len(name) == 2 and name[0] == "-" and name[1].isalpha()
            )
            if looks_like_option and name not in known:
                # ctx.fail raises the UsageError of the click that typer uses
                close = get_close_matches(name, sorted(known))
                if len(close) == 1:
                    ctx.fail(f"No such option: {name} Did you mean {close[0]}?")
                if close:
                    ctx.fail(
                        f"No such option: {name} (Possible options: {', '.join(close)})"
                    )
                ctx.fail(f"No such option: {name}")
        return super().parse_args(ctx, args)


class PolyNormalization(StrEnum):
    standard = "standard"
    orthonormal = "orthonormal"


class SolidNormalization(StrEnum):
    racah = "racah"
    unnormalized = "unnormalized"
    orthonormal = "orthonormal"
    four_pi = "4pi"
    schmidt = "schmidt"


class ZernikeNormalization(StrEnum):
    standard = "standard"
    orthonormal = "orthonormal"
    noll = "noll"


def fmt_of(print_latex: bool, fmt: OutputFormat) -> OutputFormat:
    """``-l`` is a shortcut of ``--format latex``."""
    if print_latex and fmt not in (OutputFormat.text, OutputFormat.latex):
        raise typer.BadParameter(
            f"--latex/-l and --format {fmt.value} cannot be used together.",
            param_hint="'--latex'",
        )
    return OutputFormat.latex if print_latex else fmt


def run(fun: Callable[[], Any], hint: str, message: str = "Calculating") -> Any:
    """Call the library, turning invalid arguments into usage errors (exit code 2)."""
    try:
        with status(message):
            return fun()
    except (ValueError, TypeError, OverflowError, ZeroDivisionError) as exc:
        raise usage_error(exc, hint) from None


def scalar_points(evaluate: str | None, points_file: str | None) -> list[float] | None:
    """Points of ``--at X,...`` or ``--points FILE`` (one column)."""
    if evaluate is not None and points_file is not None:
        raise typer.BadParameter(
            "--at and --points cannot be used together.", param_hint="'--points'"
        )
    if points_file is not None:
        return [float(v) for v in read_points(points_file, "'--points'", columns=1)]
    return parse_floats(evaluate, "'--at'") if evaluate is not None else None


def pair_points(
    evaluate: str | None, points_file: str | None
) -> list[tuple[float, float]] | None:
    """Points of ``--at A:B,...`` or ``--points FILE`` (two columns)."""
    if evaluate is not None and points_file is not None:
        raise typer.BadParameter(
            "--at and --points cannot be used together.", param_hint="'--points'"
        )
    if points_file is not None:
        rows = read_points(points_file, "'--points'", columns=2)
        return [(float(a), float(b)) for a, b in rows]
    return parse_angle_pairs(evaluate, "'--at'") if evaluate is not None else None


def values_at(result: Any, count: int) -> list[Any]:
    """Split an array result into one value per point."""
    import numpy as np

    array = np.asarray(result)
    if array.ndim == 0:
        return [array.item()] * count
    return [array.reshape(-1)[i] for i in range(count)]


def sub(text: str) -> str:
    """``C₂`` style subscripts when the console is Unicode."""
    return function_name("", int(text)) if text.lstrip("-").isdigit() else f"_{text}"


def _value_entries(
    name: str,
    latex_name: str,
    fields: dict[str, Any],
    points: Sequence[Any],
    values: Sequence[Any],
    point_fields: Callable[[Any], dict[str, Any]],
    point_text: Callable[[Any], str],
) -> list[Entry]:
    return [
        Entry(
            name,
            latex_name,
            point_text(p),
            point_text(p),
            {**fields, **point_fields(p)},
            v,
        )
        for p, v in zip(points, values, strict=True)
    ]


def _parameter(text: str, hint: str) -> str:
    """Validate a parameter such as 1/2 or 0.25 and keep it as text (exact)."""
    parse_fraction(text, hint)
    return text.strip()


def gegenbauer_command(
    degree: Annotated[int, typer.Argument(min=0, help="The degree n >= 0.")],
    alpha: Annotated[
        str,
        typer.Argument(
            help="The parameter α > -1/2 (α != 0): an integer, a fraction such as 1/2 "
            "or a decimal number.",
            show_default=False,
        ),
    ],
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at", "--eval", help="Comma-separated points x (angles with --polar)."
        ),
    ] = None,
    points_file: PointsOption = None,
    polar: Annotated[bool, typer.Option("--polar", "-p", help="x = cos θ.")] = False,
    normalization: Annotated[
        PolyNormalization,
        typer.Option("--normalization", "-n", case_sensitive=False),
    ] = PolyNormalization.standard,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Gegenbauer (ultraspherical) polynomial Cₙ^(α)(x)."""
    from polyharmonics.gegenbauer_polynomials import gegenbauer

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    a = _parameter(alpha, "ALPHA")
    points = scalar_points(evaluate, points_file)
    result = run(
        lambda: gegenbauer(
            degree,
            a,
            at=None if points is None else points,
            polar=polar,
            normalization=normalization.value,
        ),
        "'--at'" if points is not None else "ALPHA",
    )
    name = f"C{sub(str(degree))}^({a})"
    latex_name = f"C_{{{degree}}}^{{({latex(parse_sympy(a, 'ALPHA'))})}}"
    fields = {"function": "C", "n": degree, "alpha": a}
    _emit_scalar(name, latex_name, fields, points, result, polar, fmt, digits, quiet)


def jacobi_command(
    degree: Annotated[int, typer.Argument(min=0, help="The degree n >= 0.")],
    alpha: Annotated[str, typer.Argument(help="The parameter α > -1.", show_default=False)],
    beta: Annotated[str, typer.Argument(help="The parameter β > -1.", show_default=False)],
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at", "--eval", help="Comma-separated points x (angles with --polar)."
        ),
    ] = None,
    points_file: PointsOption = None,
    polar: Annotated[bool, typer.Option("--polar", "-p", help="x = cos θ.")] = False,
    normalization: Annotated[
        PolyNormalization,
        typer.Option("--normalization", "-n", case_sensitive=False),
    ] = PolyNormalization.standard,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Jacobi polynomial Pₙ^(α,β)(x). Negative parameters are allowed (e.g. -1/2)."""
    from polyharmonics.jacobi_polynomials import jacobi

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    a = _parameter(alpha, "ALPHA")
    b = _parameter(beta, "BETA")
    points = scalar_points(evaluate, points_file)
    result = run(
        lambda: jacobi(
            degree, a, b, at=points, polar=polar, normalization=normalization.value
        ),
        "'--at'" if points is not None else "ALPHA",
    )
    name = f"P{sub(str(degree))}^({a},{b})"
    la, lb = (latex(parse_sympy(v, "ALPHA")) for v in (a, b))
    latex_name = f"P_{{{degree}}}^{{({la},{lb})}}"
    fields = {"function": "P", "n": degree, "alpha": a, "beta": b}
    _emit_scalar(name, latex_name, fields, points, result, polar, fmt, digits, quiet)


def _emit_scalar(
    name: str,
    latex_name: str,
    fields: dict[str, Any],
    points: list[float] | None,
    result: Any,
    polar: bool,
    fmt: OutputFormat,
    digits: int | None,
    quiet: bool,
    variable: str = "x",
) -> None:
    if points is None:
        arg = f"cos({theta()})" if polar else variable
        latex_arg = r"\cos\theta" if polar else variable
        emit([Entry(name, latex_name, arg, latex_arg, fields, result)], fmt, symbolic=True)
        return

    def text(p: float) -> str:
        return f"cos({format_number(p)})" if polar else format_number(p)

    entries = _value_entries(
        name,
        latex_name,
        fields,
        points,
        values_at(result, len(points)),
        lambda p: {"theta" if polar else variable: p},
        text,
    )
    emit(entries, fmt, symbolic=False, digits=digits, quiet=quiet)


def zonal_command(
    degree: Annotated[int, typer.Argument(min=0, help="The degree n >= 0.")],
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            "--eval",
            help="Comma-separated values of t = cos γ (angles γ with --polar).",
        ),
    ] = None,
    points_file: PointsOption = None,
    polar: Annotated[bool, typer.Option("--polar", "-p", help="t = cos γ.")] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Zonal harmonic Zₙ(t) = (2n+1)/(4π) Pₙ(t), the reproducing kernel of degree n.

    Σₘ Yₙᵐ(u) conj(Yₙᵐ(v)) = Zₙ(u·v) (addition theorem).
    """
    from polyharmonics.zonal import zonal_harmonic

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    points = scalar_points(evaluate, points_file)
    result = run(lambda: zonal_harmonic(degree, polar=polar, at=points), "'--at'")
    _emit_scalar(
        f"Z{sub(str(degree))}",
        f"Z_{{{degree}}}",
        {"function": "Z", "n": degree},
        points,
        result,
        polar,
        fmt,
        digits,
        quiet,
        variable="t",
    )


def _angle_entries(
    name: str,
    latex_name: str,
    fields: dict[str, Any],
    angles: list[tuple[float, float]] | None,
    fun: Callable[[Any, Any], Any],
    hint: str,
) -> tuple[list[Entry], bool]:
    """Entries of a function of (θ, φ): the expression, or its values at ``angles``."""
    if angles is None:
        expr = run(lambda: fun(None, None), hint)
        args = f"{theta()}, {phi()}"
        return [Entry(name, latex_name, args, r"\theta, \varphi", fields, expr)], True
    import numpy as np

    array = np.asarray(angles, dtype=float)
    result = run(lambda: fun(array[:, 0], array[:, 1]), "'--at'")
    values = values_at(result, len(angles))
    entries = [
        Entry(
            name,
            latex_name,
            f"{format_number(t)}, {format_number(p)}",
            f"{format_number(t)}, {format_number(p)}",
            {**fields, "theta": t, "phi": p},
            v,
        )
        for (t, p), v in zip(angles, values, strict=True)
    ]
    return entries, False


def spin_command(
    s: Annotated[int, typer.Argument(help="The spin weight s (|s| <= N).")],
    n: Annotated[int, typer.Argument(help="The degree N >= 0.")],
    m: Annotated[int, typer.Argument(help="The order M (|M| <= N).")],
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            "--eval",
            help="Comma-separated pairs THETA:PHI (radians).",
            metavar="THETA:PHI",
        ),
    ] = None,
    points_file: PointsOption = None,
    csphase: CsphaseOption = False,
    eth: Annotated[
        bool, typer.Option("--eth", help="Print ð(ₛYₙᵐ), a harmonic of spin s + 1.")
    ] = False,
    eth_bar: Annotated[
        bool, typer.Option("--eth-bar", help="Print ð̄(ₛYₙᵐ), of spin s - 1.")
    ] = False,
    simplify: Annotated[
        bool, typer.Option("--simplify", help="Simplify the result of --eth/--eth-bar.")
    ] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Spin-weighted spherical harmonic ₛYₙᵐ(θ, φ).

    Negative numbers are accepted as they are: polyharmonics spin -2 2 1.
    """
    from polyharmonics.spin_harmonics import eth as eth_op
    from polyharmonics.spin_harmonics import eth_bar as eth_bar_op
    from polyharmonics.spin_harmonics import spin_weighted_harmonic

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    if eth and eth_bar:
        raise typer.BadParameter(
            "--eth and --eth-bar cannot be used together.", param_hint="'--eth'"
        )
    if n < 0:
        raise typer.BadParameter(f"the degree must be >= 0, got {n}.", param_hint="N")
    angles = pair_points(evaluate, points_file)
    if (eth or eth_bar) and angles is not None:
        raise typer.BadParameter(
            "--eth/--eth-bar print expressions: they cannot be used with --at.",
            param_hint="'--at'",
        )
    unicode = unicode_output()
    prefix = f"{function_name('', s)}" if unicode else f"{s}"
    name = f"{prefix}Y{sub(str(n))}" + (function_name("", 0, m)[1:] if unicode else f"^{m}")
    latex_name = f"{{}}_{{{s}}}Y_{{{n}}}^{{{m}}}"

    def fun(th: Any, ph: Any) -> Any:
        return spin_weighted_harmonic(s, n, m, th, ph, csphase=csphase)

    entries, symbolic = _angle_entries(
        name, latex_name, {"s": s, "n": n, "m": m}, angles, fun, "S"
    )
    if eth or eth_bar:
        from sympy import simplify as sympy_simplify

        expr = entries[0].value
        result = run(lambda: (eth_op if eth else eth_bar_op)(expr, s), "S")
        if simplify:
            result = sympy_simplify(result)
        op = "ð" if eth else "ð̄"
        if not unicode:
            op = "eth" if eth else "eth_bar"
        entries[0].name = f"{op}[{name}]"
        entries[0].latex_name = (r"\eth" if eth else r"\bar{\eth}") + f" {latex_name}"
        entries[0].value = result
    emit(entries, fmt, symbolic=symbolic, digits=digits, quiet=quiet)


def hyperspherical_command(
    n: Annotated[int, typer.Argument(min=0, help="The degree N >= 0.")],
    d: Annotated[int, typer.Option("--d", "-d", min=3, help="Dimension of the space.")],
    labels: Annotated[
        str | None,
        typer.Option(
            "--labels",
            help="Comma-separated label chain of length d - 2: N >= k₁ >= ... >= |m| "
            "(e.g. 2,-1 for d = 4).",
            show_default=False,
        ),
    ] = None,
    evaluate: Annotated[
        list[str] | None,
        typer.Option(
            "--at",
            help="A point: d - 1 comma-separated angles θ₁, ..., θ_{d-2}, φ "
            "(repeat the option for several points).",
            show_default=False,
        ),
    ] = None,
    real: RealOption = False,
    indices: Annotated[
        bool,
        typer.Option(
            "--indices",
            help="List the label chains of degree N and the dimension of the space of "
            "harmonics.",
        ),
    ] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Hyperspherical harmonic on the sphere S^(d-1) of ℝ^d."""
    from polyharmonics.hyperspherical import (
        dimension_of_harmonics,
        harmonic_indices,
        hyperspherical_harmonic,
    )

    from ._output import dump_csv, dump_json, print_plain

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    if indices:
        chains = run(lambda: harmonic_indices(n, d), "'--d'")
        dimension = dimension_of_harmonics(n, d)
        if fmt is OutputFormat.json:
            print_plain(
                dump_json({"n": n, "d": d, "dimension": dimension, "labels": chains})
            )
        elif fmt is OutputFormat.csv:
            print_plain(dump_csv(["labels"], [[",".join(map(str, c))] for c in chains]))
        else:
            from ._common import print_result

            print_result(f"dimension = {dimension}")
            for chain in chains:
                print_result(",".join(map(str, chain)))
        return
    if labels is None:
        raise typer.BadParameter("give --labels (or --indices).", param_hint="'--labels'")
    try:
        chain = [int(v) for v in labels.split(",")]
    except ValueError:
        raise typer.BadParameter(
            f"{labels!r} is not a comma-separated list of integers.",
            param_hint="'--labels'",
        ) from None
    chain_text = ",".join(map(str, chain))
    name = f"Y{sub(str(n))}[{chain_text}]"
    latex_name = f"Y_{{{n}}}^{{({chain_text})}}"
    fields = {"n": n, "d": d, "labels": chain_text}
    if evaluate is None:
        expr = run(lambda: hyperspherical_harmonic(n, chain, d=d, real=real), "'--labels'")
        emit([Entry(name, latex_name, "", "", fields, expr)], fmt, symbolic=True)
        return
    entries = []
    for point in evaluate:
        angles = parse_floats(point, "'--at'")
        value = run(
            partial(hyperspherical_harmonic, n, chain, angles, d=d, real=real),
            "'--at'",
        )
        text = ", ".join(format_number(a) for a in angles)
        entries.append(
            Entry(name, latex_name, text, text, {**fields, "angles": angles}, value)
        )
    emit(entries, fmt, symbolic=False, digits=digits, quiet=quiet)


def solid_harmonic_command(
    n: Annotated[int, typer.Argument(min=0, help="The degree N >= 0.")],
    m: Annotated[int, typer.Argument(help="The order M (|M| <= N).")],
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            help="Points X:Y:Z separated by commas (e.g. 1:2:3,0:0:1).",
            metavar="X:Y:Z",
        ),
    ] = None,
    irregular: Annotated[
        bool,
        typer.Option("--irregular", help="Irregular harmonic r^(-n-1) Yₙᵐ instead."),
    ] = False,
    real: RealOption = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        SolidNormalization,
        typer.Option(
            "--normalization",
            "-n",
            case_sensitive=False,
            help="racah (Rₙᵐ = √(4π/(2n+1)) rⁿ Yₙᵐ) or the normalization of Yₙᵐ.",
        ),
    ] = SolidNormalization.racah,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Solid harmonic: the harmonic polynomial rⁿ Yₙᵐ in Cartesian X, Y, Z."""
    from polyharmonics.harmonic_polynomials import solid_harmonic

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    letter = "I" if irregular else "R"
    name = function_name(letter, n, m)
    latex_name = f"{letter}_{{{n}}}^{{{m}}}"
    fields = {"n": n, "m": m}
    options: dict[str, Any] = {
        "kind": "irregular" if irregular else "regular",
        "real": real,
        "csphase": csphase,
        "normalization": normalization.value,
    }
    if evaluate is None:
        expr = run(lambda: solid_harmonic(n, m, **options), "M")
        emit(
            [Entry(name, latex_name, "X, Y, Z", "X, Y, Z", fields, expr)],
            fmt,
            symbolic=True,
        )
        return
    points = []
    for item in evaluate.split(","):
        parts = item.split(":")
        if len(parts) != 3:
            raise typer.BadParameter(f"{item!r} is not a point X:Y:Z.", param_hint="'--at'")
        points.append([parse_floats(p, "'--at'")[0] for p in parts])
    result = run(lambda: solid_harmonic(n, m, points, **options), "'--at'")
    entries = []
    for point, value in zip(points, values_at(result, len(points)), strict=True):
        text = ", ".join(format_number(c) for c in point)
        entries.append(
            Entry(
                name,
                latex_name,
                text,
                text,
                {**fields, "x": point[0], "y": point[1], "z": point[2]},
                value,
            )
        )
    emit(entries, fmt, symbolic=False, digits=digits, quiet=quiet)


def harmonic_basis_command(
    n: Annotated[int, typer.Argument(min=0, help="The degree N >= 0.")],
    complex_basis: Annotated[
        bool,
        typer.Option("--complex", help="Complex basis rⁿ Yₙᵐ instead of the real one."),
    ] = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        SolidNormalization,
        typer.Option("--normalization", "-n", case_sensitive=False),
    ] = SolidNormalization.racah,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
) -> None:
    """Basis of the 2N+1 harmonic polynomials of degree N (m = -N..N)."""
    from polyharmonics.harmonic_polynomials import harmonic_polynomial_basis

    fmt = fmt_of(print_latex, fmt)
    basis = run(
        lambda: harmonic_polynomial_basis(
            n,
            real=not complex_basis,
            csphase=csphase,
            normalization=normalization.value,
        ),
        "N",
    )
    letter = "R"
    entries = [
        Entry(
            function_name(letter, n, m),
            f"{letter}_{{{n}}}^{{{m}}}",
            "X, Y, Z",
            "X, Y, Z",
            {"n": n, "m": m},
            expr,
        )
        for m, expr in zip(range(-n, n + 1), basis, strict=True)
    ]
    emit(entries, fmt, symbolic=True)


def harmonic_projection_command(
    expression: Annotated[
        str,
        typer.Argument(help="A polynomial in x, y, z (e.g. 'x**2*y').", show_default=False),
    ],
    degree: Annotated[
        int | None,
        typer.Option(
            "--degree",
            min=0,
            help="Project the part of this degree (the polynomial need not be "
            "homogeneous).",
        ),
    ] = None,
    fischer: Annotated[
        bool,
        typer.Option(
            "--fischer",
            help="Print the whole Fischer decomposition p = Σ |x|^(2k) hₖ instead.",
        ),
    ] = False,
    variables: Annotated[
        str | None,
        typer.Option(
            "--vars",
            help="Comma-separated names of the variables (default x,y,z); their number "
            "is the dimension.",
            show_default=False,
        ),
    ] = None,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
) -> None:
    """Harmonic projection of a polynomial (or its Fischer decomposition)."""
    from sympy import Symbol

    from polyharmonics.harmonic_polynomials import (
        fischer_decomposition,
        project_onto_harmonics,
    )

    fmt = fmt_of(print_latex, fmt)
    vars_: list[Any] | None = None
    if variables is not None:
        names = [v.strip() for v in variables.split(",")]
        if any(not v.isidentifier() for v in names) or len(set(names)) != len(names):
            raise typer.BadParameter(
                f"{variables!r} is not a list of distinct names.", param_hint="'--vars'"
            )
        vars_ = [Symbol(v, real=True) for v in names]
        p: Any = parse_sympy(expression, "EXPRESSION", extra={str(v): v for v in vars_})
    else:
        from polyharmonics.symbols import X, Y, Z

        p = parse_sympy(
            expression,
            "EXPRESSION",
            extra={"x": X, "y": Y, "z": Z, "X": X, "Y": Y, "Z": Z},
        )
    if fischer:
        parts = run(lambda: fischer_decomposition(p, vars=vars_), "EXPRESSION")
        entries = [
            Entry(f"h{sub(str(k))}", f"h_{{{k}}}", "", "", {"k": k}, h)
            for k, h in sorted(parts.items())
        ]
        emit(entries, fmt, symbolic=True)
        return
    h = run(lambda: project_onto_harmonics(p, degree, vars=vars_), "EXPRESSION")
    emit([Entry("H[p]", r"\mathcal{H}[p]", "", "", {}, h)], fmt, symbolic=True)


def zernike_command(
    n: Annotated[
        int | None, typer.Argument(help="The degree N >= 0.", show_default=False)
    ] = None,
    m: Annotated[
        int | None,
        typer.Argument(help="The azimuthal order M (N - |M| even).", show_default=False),
    ] = None,
    noll: Annotated[
        int | None, typer.Option("--noll", min=1, help="Select by Noll index j >= 1.")
    ] = None,
    osa: Annotated[
        int | None, typer.Option("--osa", min=0, help="Select by OSA/ANSI index j >= 0.")
    ] = None,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            help="Comma-separated polar points RHO:PHI (0 <= ρ <= 1).",
            metavar="RHO:PHI",
        ),
    ] = None,
    points_file: PointsOption = None,
    normalization: Annotated[
        ZernikeNormalization,
        typer.Option("--normalization", "-n", case_sensitive=False),
    ] = ZernikeNormalization.standard,
    cartesian: Annotated[
        bool, typer.Option("--cartesian", help="The expression in X, Y instead of ρ, φ.")
    ] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Zernike polynomial Zₙᵐ(ρ, φ) on the unit disk (e.g. zernike 4 -2, --noll 11)."""
    from polyharmonics.zernike_polynomials import noll_to_nm, osa_to_nm, zernike

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    n, m = _zernike_nm(n, m, noll, osa, noll_to_nm, osa_to_nm)
    name = function_name("Z", n, m)
    latex_name = f"Z_{{{n}}}^{{{m}}}"
    fields = {"n": n, "m": m}
    points = pair_points(evaluate, points_file)
    if points is None:
        expr = run(
            lambda: zernike(n, m, normalization=normalization.value, cartesian=cartesian),
            "M",
        )
        rho_name = "ρ" if unicode_output() else "rho"
        args = "X, Y" if cartesian else f"{rho_name}, {phi()}"
        latex_args = "X, Y" if cartesian else r"\rho, \varphi"
        emit([Entry(name, latex_name, args, latex_args, fields, expr)], fmt, symbolic=True)
        return
    if cartesian:
        raise typer.BadParameter(
            "--cartesian only applies to the expression.", param_hint="'--cartesian'"
        )
    import numpy as np

    array = np.asarray(points, dtype=float)
    result = run(
        lambda: zernike(n, m, array[:, 0], array[:, 1], normalization=normalization.value),
        "'--at'",
    )
    entries = [
        Entry(
            name,
            latex_name,
            f"{format_number(r)}, {format_number(p)}",
            f"{format_number(r)}, {format_number(p)}",
            {**fields, "rho": r, "phi": p},
            v,
        )
        for (r, p), v in zip(points, values_at(result, len(points)), strict=True)
    ]
    emit(entries, fmt, symbolic=False, digits=digits, quiet=quiet)


def _zernike_nm(
    n: int | None,
    m: int | None,
    noll: int | None,
    osa: int | None,
    noll_to_nm: Callable[[int], tuple[int, int]],
    osa_to_nm: Callable[[int], tuple[int, int]],
) -> tuple[int, int]:
    given = sum(x is not None for x in (noll, osa)) + (n is not None or m is not None)
    if given != 1:
        raise typer.BadParameter(
            "give either N M, --noll J or --osa J (exactly one).", param_hint="N M"
        )
    if noll is not None:
        return noll_to_nm(noll)
    if osa is not None:
        return osa_to_nm(osa)
    if n is None or m is None:
        raise typer.BadParameter("give both N and M.", param_hint="N M")
    if n < 0 or abs(m) > n or (n - m) % 2:
        raise typer.BadParameter(
            f"Zernike indices need 0 <= |M| <= N and N - M even, got {n} {m}.",
            param_hint="N M",
        )
    return n, m


def zernike_index_command(
    n: Annotated[
        int | None, typer.Argument(help="The degree N.", show_default=False)
    ] = None,
    m: Annotated[
        int | None, typer.Argument(help="The order M.", show_default=False)
    ] = None,
    noll: Annotated[int | None, typer.Option("--noll", min=1, help="Noll index.")] = None,
    osa: Annotated[int | None, typer.Option("--osa", min=0, help="OSA/ANSI index.")] = None,
    fmt: FormatOption = OutputFormat.text,
) -> None:
    """Convert between Zernike indices (N, M), Noll j and OSA/ANSI j."""
    from polyharmonics.zernike_polynomials import (
        nm_to_noll,
        nm_to_osa,
        noll_to_nm,
        osa_to_nm,
    )

    from ._output import dump_csv, dump_json, print_plain

    n, m = _zernike_nm(n, m, noll, osa, noll_to_nm, osa_to_nm)
    record = {"n": n, "m": m, "noll": nm_to_noll(n, m), "osa": nm_to_osa(n, m)}
    if fmt is OutputFormat.json:
        print_plain(dump_json(record))
    elif fmt is OutputFormat.csv:
        print_plain(dump_csv(list(record), [list(record.values())]))
    else:
        from ._common import print_result

        print_result(
            f"n = {n}, m = {m}, Noll j = {record['noll']}, OSA j = {record['osa']}"
        )
