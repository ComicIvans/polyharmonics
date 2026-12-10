"""Analysis on the sphere: quadrature (``quad``), ``expand``, ``series``,
``funk-hecke`` and ``addition-theorem``."""

from __future__ import annotations

from enum import StrEnum
from functools import partial
from pathlib import Path
from typing import Annotated, Any

import typer

from ._common import (
    error,
    note,
    output_path,
    print_result,
    set_quiet,
    show_warnings,
)
from ._options import CsphaseOption, Normalization, RealOption
from ._output import (
    DigitsOption,
    FormatOption,
    OutputFormat,
    QuietOption,
    csv_number,
    dump_csv,
    dump_json,
    format_number,
    json_value,
    latex,
    pretty,
    print_plain,
)
from ._parsing import parse_angle, parse_int_list, parse_sympy, parse_sympy_number
from .families_cmd import LatexOption, fmt_of, run

quad_app = typer.Typer(
    help="Quadrature: Gauss-Legendre nodes, rules on the sphere, orthogonality.",
    no_args_is_help=True,
)


class QuadMethod(StrEnum):
    newton = "newton"
    scipy = "scipy"
    exact = "exact"


class SphereRule(StrEnum):
    gl = "gl"
    dh = "dh"
    equiangular = "equiangular"
    lebedev = "lebedev"
    fibonacci = "fibonacci"
    montecarlo = "montecarlo"


class ExpansionRule(StrEnum):
    gl = "gl"
    dh = "dh"
    equiangular = "equiangular"
    lebedev = "lebedev"


class SeriesMethod(StrEnum):
    exact = "exact"
    quadrature = "quadrature"
    auto = "auto"


class FunkHeckeMethod(StrEnum):
    auto = "auto"
    exact = "exact"
    quad = "quad"


#: ``--rules`` aliases (the roadmap's ``mc``).
_RULE_ALIASES = {"mc": "montecarlo", "gauss": "gl", "fib": "fibonacci"}


def _table(
    header: list[str],
    rows: list[list[Any]],
    fmt: OutputFormat,
    digits: int | None = None,
    title: str | None = None,
) -> None:
    """Print rows as a rich table (text), JSON records, CSV or a LaTeX tabular."""
    if fmt is OutputFormat.json:
        print_plain(
            dump_json(
                [
                    {h: json_value(v, digits) for h, v in zip(header, row, strict=True)}
                    for row in rows
                ]
            )
        )
        return
    if fmt is OutputFormat.csv:
        print_plain(
            dump_csv(header, [[_cell(v, digits, csv=True) for v in row] for row in rows])
        )
        return
    if fmt is OutputFormat.latex:
        lines = [r"\begin{tabular}{" + "r" * len(header) + "}", r"\hline"]
        lines.append(" & ".join(header) + r" \\ \hline")
        for row in rows:
            cells = [latex(v) if _is_expr(v) else _cell(v, digits) for v in row]
            lines.append(" & ".join(cells) + r" \\")
        lines += [r"\hline", r"\end{tabular}"]
        print_plain("\n".join(lines))
        return
    from rich.table import Table

    from ._common import console

    table = Table(title=title, show_edge=False, header_style="bold")
    for h in header:
        table.add_column(h, justify="right", overflow="fold")
    for row in rows:
        table.add_row(*[_cell(v, digits) for v in row])
    console.print(table)


def _is_expr(value: Any) -> bool:
    return type(value).__module__.startswith("sympy")


def _cell(value: Any, digits: int | None, csv: bool = False) -> str:
    if isinstance(value, str):
        return value
    return csv_number(value, digits) if csv else format_number(value, digits)


@quad_app.command("nodes")
def quad_nodes_command(
    n: Annotated[int, typer.Argument(min=1, help="Number of nodes N >= 1.")],
    method: Annotated[
        QuadMethod,
        typer.Option(
            "--method",
            case_sensitive=False,
            help="newton (fast, any N), scipy, or exact (roots of Pₙ as sympy numbers).",
        ),
    ] = QuadMethod.newton,
    exact: Annotated[bool, typer.Option("--exact", help="Same as --method exact.")] = False,
    dps: Annotated[
        int | None,
        typer.Option("--dps", min=1, max=10000, help="mpmath nodes with this many digits."),
    ] = None,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Gauss-Legendre nodes xᵢ and weights wᵢ: ∫₋₁¹ f ≈ Σ wᵢ f(xᵢ), exact to degree 2N-1."""
    from polyharmonics.quadrature import gauss_legendre

    fmt = fmt_of(print_latex, fmt)
    if exact:
        method = QuadMethod.exact
    if dps is not None and method is not QuadMethod.newton:
        raise typer.BadParameter(
            "--dps only applies to the newton method.", param_hint="'--dps'"
        )
    nodes, weights = run(
        lambda: gauss_legendre(n, method=method.value, dps=dps), "N", "Computing nodes"
    )
    if dps is not None and digits is None:
        digits = dps
    rows = [[i, x, w] for i, (x, w) in enumerate(zip(nodes, weights, strict=True))]
    _table(["i", "node", "weight"], rows, fmt, digits, title=f"Gauss-Legendre, N = {n}")


def _rules(value: str) -> tuple[str, ...]:
    rules = []
    for item in value.split(","):
        name = _RULE_ALIASES.get(item.strip().lower(), item.strip().lower())
        if name not in SphereRule.__members__:
            raise typer.BadParameter(
                f"unknown rule {item!r} (use {', '.join(SphereRule.__members__)} or mc).",
                param_hint="'--rules'",
            )
        rules.append(name)
    return tuple(dict.fromkeys(rules))


@quad_app.command("bench")
def quad_bench_command(
    max_degree: Annotated[
        int,
        typer.Option(
            "--max-degree",
            "-L",
            min=0,
            max=200,
            help="Largest degree of the harmonics that are integrated (cost grows fast: "
            "the GL Gram matrix at L = 60 takes seconds).",
        ),
    ] = 20,
    rules: Annotated[
        str,
        typer.Option(
            "--rules",
            "--kinds",
            help="Comma-separated rules: gl, dh, equiangular, lebedev, fibonacci, "
            "montecarlo (alias mc).",
        ),
    ] = "gl,dh,lebedev,fibonacci,montecarlo",
    degrees: Annotated[
        str | None,
        typer.Option(
            "--degrees", help="Comma-separated degrees L of the rules (default: some)."
        ),
    ] = None,
    csv_file: Annotated[
        Path | None,
        typer.Option(
            "--csv", help="Also write the table to this CSV file.", dir_okay=False
        ),
    ] = None,
    force: Annotated[
        bool, typer.Option("--force", "-f", help="Overwrite the CSV file.")
    ] = False,
    fmt: FormatOption = OutputFormat.text,
) -> None:
    """Compare quadrature rules on the sphere: error against number of points."""
    from polyharmonics.quadrature import quadrature_benchmark

    names = _rules(rules)
    levels = parse_int_list(degrees, "'--degrees'", minimum=0) if degrees else None
    path = (
        output_path(csv_file, force=force, option="'--csv'", default_suffix=".csv")
        if csv_file is not None
        else None
    )
    bench = run(
        lambda: quadrature_benchmark(max_degree, names, degrees=levels),  # type: ignore[arg-type]
        "'--rules'",
        "Integrating",
    )
    for rule, reason in bench.skipped.items():
        from ._common import warn

        warn(f"{rule} skipped: {reason}")
    header = ["rule", "L", "degree", "npoints", "max_error"]
    rows = [[d[h] if d[h] is not None else "" for h in header] for d in bench.as_dicts()]
    _table(header, rows, fmt, title="Quadrature rules on the sphere")
    if path is not None:
        try:
            bench.to_csv(path)
        except OSError as exc:
            raise error(f"cannot write {path}: {exc.strerror or exc}") from None
        note(f"Table saved to {path}")


@quad_app.command("orthocheck")
def quad_orthocheck_command(
    degree: Annotated[int, typer.Argument(min=0, help="Largest degree L.")],
    real: RealOption = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        Normalization, typer.Option("--normalization", "-n", case_sensitive=False)
    ] = Normalization.orthonormal,
    rule: Annotated[
        SphereRule, typer.Option("--rule", case_sensitive=False, help="Quadrature rule.")
    ] = SphereRule.gl,
    tol: Annotated[float, typer.Option("--tol", min=0, help="Tolerance.")] = 1e-12,
    fmt: FormatOption = OutputFormat.text,
) -> None:
    """Check numerically that the harmonics up to degree L are orthogonal.

    Exits with code 1 if the Gram matrix differs from the expected diagonal by more
    than --tol.
    """
    from polyharmonics.quadrature import check_orthogonality

    report = run(
        lambda: check_orthogonality(
            degree,
            real=real,
            csphase=csphase,
            normalization=normalization.value,
            rule=rule.value,
            tol=tol,
        ),
        "L",
        "Integrating",
    )
    if fmt is OutputFormat.json:
        print_plain(
            dump_json(
                {
                    "L": degree,
                    "rule": report.rule,
                    "npoints": report.npoints,
                    "max_diagonal_error": json_value(report.max_diagonal_error),
                    "max_offdiagonal": json_value(report.max_offdiagonal),
                    "tol": tol,
                    "passed": report.passed,
                }
            )
        )
    else:
        print_result(str(report))
    if not report.passed:
        raise typer.Exit(code=1)


def _coeff_rows(items: list[tuple[tuple[int, int], Any]]) -> list[list[Any]]:
    return [[n, m, c] for (n, m), c in items]


def expand_command(
    expression: Annotated[
        str,
        typer.Argument(
            help="A function of th (θ) and phi (φ); x means cos θ (e.g. 'cos(th)**2').",
            show_default=False,
        ),
    ],
    degree: Annotated[int, typer.Argument(min=0, help="Largest degree L.")],
    real: RealOption = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        Normalization, typer.Option("--normalization", "-n", case_sensitive=False)
    ] = Normalization.orthonormal,
    symbolic: Annotated[
        bool,
        typer.Option("--symbolic", "-s", help="Exact coefficients (sympy integration)."),
    ] = False,
    rule: Annotated[
        ExpansionRule,
        typer.Option("--rule", case_sensitive=False, help="Quadrature rule."),
    ] = ExpansionRule.gl,
    spectrum: Annotated[
        bool,
        typer.Option(
            "--spectrum", help="Print the power spectrum Sₙ = Σₘ |cₙₘ|² per degree."
        ),
    ] = False,
    show_all: Annotated[
        bool,
        typer.Option("--all", help="Print every coefficient, also the (almost) zero ones."),
    ] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Expand a function on the sphere in spherical harmonics up to degree L."""
    from polyharmonics.expansion import (
        power_spectrum,
        sh_expand,
        sh_expand_symbolic,
    )

    fmt = fmt_of(print_latex, fmt)
    expr = parse_sympy(expression, "EXPRESSION")
    options: dict[str, Any] = {
        "real": real,
        "csphase": csphase,
        "normalization": normalization.value,
    }
    if symbolic:
        if spectrum:
            raise typer.BadParameter(
                "--spectrum is numeric: drop --symbolic.", param_hint="'--spectrum'"
            )
        coeffs = run(
            lambda: sh_expand_symbolic(expr, degree, **options),
            "EXPRESSION",
            "Integrating",
        )
        items = [(k, v) for k, v in sorted(coeffs.items()) if show_all or v != 0]
        _table(["n", "m", "c"], _coeff_rows(items), fmt, digits)
        return
    result = run(
        lambda: sh_expand(expr, degree, rule=rule.value, **options),
        "EXPRESSION",
        "Integrating",
    )
    if spectrum:
        values = power_spectrum(result)
        rows: list[list[Any]] = [[n, float(s)] for n, s in enumerate(values)]
        if fmt is OutputFormat.text:
            rows.append(["total", float(sum(values))])
        _table(["n", "S_n"], rows, fmt, digits)
        return
    items = [
        (k, v) for k, v in sorted(result.to_dict().items()) if show_all or abs(v) > 1e-12
    ]
    _table(["n", "m", "c"], _coeff_rows(items), fmt, digits)


def series_command(
    expression: Annotated[
        str,
        typer.Argument(
            help="The function: of x (Legendre series), or of th and phi with --sphere "
            "(e.g. 'Abs(x)', 'Heaviside(th - pi/3)').",
            show_default=False,
        ),
    ],
    nmax: Annotated[int, typer.Option("--nmax", "-N", min=0, help="Largest degree.")] = 10,
    sphere: Annotated[
        bool, typer.Option("--sphere", help="Laplace series on the sphere (n, m).")
    ] = False,
    real: RealOption = False,
    order: Annotated[
        int | None,
        typer.Option(
            "--m", help="Associated Legendre series of order M.", show_default=False
        ),
    ] = None,
    method: Annotated[
        SeriesMethod,
        typer.Option(
            "--method",
            case_sensitive=False,
            help="exact (sympy integrals), quadrature, or auto (exact, falling back to "
            "quadrature).",
        ),
    ] = SeriesMethod.exact,
    interval: Annotated[
        str | None,
        typer.Option(
            "--interval", help="Interval A,B of the Legendre series (default -1,1)."
        ),
    ] = None,
    timeout: Annotated[
        float | None,
        typer.Option(
            "--timeout", min=0.1, help="Time limit in seconds of each sympy integral."
        ),
    ] = None,
    errors: Annotated[
        bool,
        typer.Option(
            "--errors", help="Print the L² error of every partial sum and the convergence."
        ),
    ] = False,
    plot: Annotated[
        bool, typer.Option("--plot", help="Plot the partial sums (needs matplotlib).")
    ] = False,
    save: Annotated[
        Path | None,
        typer.Option(
            "--save", "-o", help="Save the --plot figure to this file.", dir_okay=False
        ),
    ] = None,
    force: Annotated[bool, typer.Option("--force", "-f", help="Overwrite --save.")] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
    quiet: QuietOption = False,
) -> None:
    """Legendre or Laplace series of a function: coefficients, errors and plots."""
    from polyharmonics.series import (
        associated_legendre_series,
        laplace_series,
        legendre_series,
    )

    if quiet:
        set_quiet(True)
    fmt = fmt_of(print_latex, fmt)
    expr = parse_sympy(expression, "EXPRESSION")
    if timeout is not None and method is SeriesMethod.quadrature:
        raise typer.BadParameter(
            "--timeout only applies to exact integration.", param_hint="'--timeout'"
        )
    if sphere and (order is not None or interval is not None):
        raise typer.BadParameter(
            "--m and --interval do not apply to --sphere.", param_hint="'--sphere'"
        )
    if order is not None and interval is not None:
        raise typer.BadParameter(
            "--interval does not apply to --m.", param_hint="'--interval'"
        )
    save_path = (
        output_path(save, force=force, option="'--save'", default_suffix=".png")
        if save is not None
        else None
    )

    def compute() -> Any:
        with show_warnings():
            if sphere:
                return laplace_series(
                    expr, nmax, real=real, method=method.value, timeout=timeout
                )
            if order is not None:
                return associated_legendre_series(
                    expr, order, nmax, method=method.value, timeout=timeout
                )
            limits = (-1, 1) if interval is None else _interval(interval)
            return legendre_series(
                expr, nmax, method=method.value, interval=limits, timeout=timeout
            )

    try:
        with _status("Integrating"):
            series = compute()
    except (ValueError, TypeError) as exc:
        hint = (
            "" if method is not SeriesMethod.exact else " (try --method auto or quadrature)"
        )
        raise error(f"{exc}{hint}") from None
    if series.method != method.value:
        note(f"Computed by {series.method}.")

    if fmt is OutputFormat.latex and not errors:
        print_result(latex(series.to_expr()) if not sphere else _laplace_latex(series))
    elif sphere:
        items = [(k, v) for k, v in sorted(series.coefficients.items()) if _nonzero(v)]
        _table(["n", "m", "f_nm"], _coeff_rows(items), fmt, digits)
    else:
        rows = [[n, a] for n, a in enumerate(series.coefficients) if n >= abs(series.m)]
        _table(["n", "a_n"], rows, fmt, digits)
    if errors:
        l2 = series.l2_errors()
        _table(
            ["N", "L2_error"],
            [[n, float(e)] for n, e in enumerate(l2)],
            fmt,
            digits,
            title="L² error of the partial sums",
        )
        if not sphere and fmt is OutputFormat.text:
            conv = series.convergence()
            print_result(
                f"algebraic order ≈ {conv.algebraic_order():.3g}, "
                f"geometric rate ≈ {conv.geometric_rate():.3g}"
            )
    if plot:
        _plot_series(series, sphere, save_path)


def _nonzero(value: Any) -> bool:
    try:
        return bool(value != 0) and abs(complex(value)) > 1e-14
    except TypeError:
        return True


def _interval(value: str) -> tuple[Any, Any]:
    """``"0,pi"`` -> exact ends ``(0, pi)`` with ``a < b``."""
    parts = value.split(",")
    if len(parts) != 2:
        raise typer.BadParameter(
            "expected two numbers A,B (e.g. 0,1 or 0,pi).", param_hint="'--interval'"
        )
    a, b = (parse_sympy_number(part, "'--interval'") for part in parts)
    if not bool(a < b):
        raise typer.BadParameter(
            "the interval must be increasing (A < B).", param_hint="'--interval'"
        )
    return a, b


def _laplace_latex(series: Any) -> str:
    from sympy import Add

    return latex(
        Add(
            *[
                c * _ylm(n, m, series.real)
                for (n, m), c in series.coefficients.items()
                if c != 0
            ]
        )
    )


def _ylm(n: int, m: int, real: bool) -> Any:
    from sympy import Symbol

    return Symbol(f"{'S' if real else 'Y'}_{{{n}}}^{{{m}}}")


def _status(message: str) -> Any:
    from ._common import status

    return status(message)


def _plot_series(series: Any, sphere: bool, save: Path | None) -> None:
    import numpy as np

    from .plot_cmd import _finish, _pyplot

    plt = _pyplot()
    if sphere:
        fig, ax = plt.subplots(figsize=(7, 4.5))
        errors = series.l2_errors()
        spectrum = np.sqrt(series.power_spectrum())
        ax.semilogy(
            np.arange(len(errors)), np.maximum(errors, 1e-300), "o-", label="L² error"
        )
        ax.semilogy(
            np.arange(len(spectrum)), np.maximum(spectrum, 1e-300), "s--", label="√Sₙ"
        )
        ax.set_xlabel("degree")
        ax.legend()
    else:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
        a, b = (float(v) for v in series.interval)
        t = np.linspace(a, b, 801)
        sums = np.real(series.partial_sums(t))
        degrees = sorted(
            {series.degree, *range(0, series.degree + 1, max(1, series.degree // 4))}
        )
        for n in degrees:
            ax1.plot(t, sums[n], label=f"N = {n}")
        ax1.set_xlabel("x")
        ax1.legend()
        conv = series.convergence()
        ax2.semilogy(
            conv.degrees,
            np.maximum(conv.coefficients, 1e-300),
            "o",
            label="|aₙ| (normalized)",
        )
        ax2.semilogy(
            np.arange(len(series.l2_errors())),
            np.maximum(series.l2_errors(), 1e-300),
            "-",
            label="L² error",
        )
        ax2.set_xlabel("degree")
        ax2.legend()
    _finish(fig, save, None)


def funk_hecke_command(
    expression: Annotated[
        str,
        typer.Argument(
            help="The kernel f(t), t = ξ·η, written in x (e.g. 'Max(x, 0)' or 'exp(x)').",
            show_default=False,
        ),
    ],
    degree: Annotated[int, typer.Argument(min=0, help="The degree n (or first degree).")],
    to: Annotated[
        int | None,
        typer.Option("--to", min=0, help="Print the eigenvalues of degrees n..TO."),
    ] = None,
    dim: Annotated[
        int,
        typer.Option(
            "--dim",
            "--d",
            "-d",
            min=2,
            help="Dimension d of the space (the sphere S^(d-1); 3 is the usual sphere).",
        ),
    ] = 3,
    method: Annotated[
        FunkHeckeMethod,
        typer.Option("--method", case_sensitive=False, help="auto, exact (sympy) or quad."),
    ] = FunkHeckeMethod.auto,
    quad_order: Annotated[
        int | None, typer.Option("--quad-order", min=1, help="Gauss points of quad.")
    ] = None,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Funk-Hecke eigenvalues λₙ: ∫ f(ξ·η) Yₙ(η) dη = λₙ Yₙ(ξ)."""
    from polyharmonics.symbols import x
    from polyharmonics.zonal import funk_hecke

    fmt = fmt_of(print_latex, fmt)
    last = degree if to is None else to
    if last < degree:
        raise typer.BadParameter("--to must be >= the degree.", param_hint="'--to'")
    kernel = parse_sympy(expression, "EXPRESSION", extra={"t": x})
    rows = []
    for n in range(degree, last + 1):
        with show_warnings():
            value = run(
                partial(
                    funk_hecke,
                    kernel,
                    n,
                    d=dim,
                    method=method.value,
                    quad_order=quad_order,
                    var=x,
                ),
                "EXPRESSION",
            )
        rows.append([n, value])
    if fmt is OutputFormat.text:
        for n, value in rows:
            text = format_number(value, digits)
            if _is_expr(value) and len(text) > 40:
                print_result(f"λ{_sub(n)} =")
                print_result("  " + pretty(value).replace("\n", "\n  "))
            else:
                print_result(f"λ{_sub(n)} = {text}")
        return
    _table(["n", "lambda"], rows, fmt, digits)


def _sub(n: int) -> str:
    from ._common import function_name

    return function_name("", n)


def addition_theorem_command(
    degree: Annotated[int, typer.Argument(min=0, help="The degree n.")],
    th1: Annotated[str, typer.Argument(help="θ₁ (radians, sympy syntax: pi/3).")],
    phi1: Annotated[str, typer.Argument(help="φ₁.")],
    th2: Annotated[str, typer.Argument(help="θ₂.")],
    phi2: Annotated[str, typer.Argument(help="φ₂.")],
    exact: Annotated[
        bool, typer.Option("--exact", help="Exact (sympy) evaluation of both sides.")
    ] = False,
    tol: Annotated[float, typer.Option("--tol", min=0, help="Tolerance.")] = 1e-12,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Check Σₘ Yₙᵐ(u) conj(Yₙᵐ(v)) = (2n+1)/(4π) Pₙ(u·v) at two points.

    Exits with code 1 if the sides differ by more than --tol.
    """
    from polyharmonics.zonal import addition_theorem_check

    angles: list[Any]
    if exact:
        angles = [parse_sympy(a, "ANGLE") for a in (th1, phi1, th2, phi2)]
    else:
        angles = [parse_angle(a, "ANGLE") for a in (th1, phi1, th2, phi2)]
    result = run(lambda: addition_theorem_check(degree, *angles, exact=exact), "ANGLE")
    lhs, rhs = result.lhs, result.rhs
    if exact:
        from sympy import N, simplify

        difference = simplify(lhs - rhs)
        error_value = abs(complex(N(difference)))
    else:
        difference = lhs - rhs
        error_value = abs(complex(difference))
    passed = error_value <= tol
    if fmt is OutputFormat.json:
        print_plain(
            dump_json(
                {
                    "n": degree,
                    "lhs": json_value(lhs, digits),
                    "rhs": json_value(rhs, digits),
                    "error": json_value(error_value),
                    "passed": passed,
                }
            )
        )
    else:
        print_result(f"lhs = {format_number(lhs, digits)}")
        print_result(f"rhs = {format_number(rhs, digits)}")
        if exact:
            print_result(f"lhs - rhs = {difference}")
        print_result(f"|lhs - rhs| = {error_value:.3g} ({'OK' if passed else 'FAIL'})")
    if not passed:
        raise typer.Exit(code=1)
