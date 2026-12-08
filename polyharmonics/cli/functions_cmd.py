"""Commands that print the functions: legendre, associated-legendre, spherical-harmonic."""

from __future__ import annotations

import textwrap
from collections.abc import Callable, Sequence
from time import perf_counter
from typing import Annotated, Any

import typer

from ._common import (
    Color,
    console,
    err_console,
    function_name,
    phi,
    print_result,
    theta,
    unicode_output,
)
from ._parsing import parse_angle_pairs, parse_degrees, parse_floats, parse_pairs

LatexOption = Annotated[
    bool, typer.Option("--latex", "-l", help="Print the result(s) in LaTeX format.")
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


def _check_latex_eval(print_latex: bool, evaluate: str | None) -> None:
    if print_latex and evaluate is not None:
        raise typer.BadParameter(
            "--latex/-l and --eval cannot be used together.", param_hint="'--latex'"
        )


def _compute(
    status: str, display_time: bool, fun: Callable[[], list[Any]], hint: str
) -> list[Any]:
    """Run the library calls, turning invalid arguments into usage errors."""
    start = perf_counter()
    try:
        with err_console.status(status, spinner="dots"):
            results = fun()
    except (ValueError, TypeError) as exc:
        raise typer.BadParameter(str(exc), param_hint=hint) from None
    if display_time:
        elapsed = perf_counter() - start
        err_console.print(
            f"[bold green]Done![/] [bold]Time taken: {elapsed:.6f} seconds[/]"
        )
    return results


def _latex(expr: Any) -> str:
    from sympy import latex

    from polyharmonics.symbols import phi as phi_symbol
    from polyharmonics.symbols import th

    return latex(expr, symbol_names={th: r"\theta", phi_symbol: r"\varphi"})


def _print_symbolic(name: str, expr: Any, color: Color | None) -> None:
    from sympy import pretty

    print_result(f"{name} =", color)
    print_result(textwrap.indent(pretty(expr, use_unicode=unicode_output()), "  "), color)
    console.print()


def _print_values(names: Sequence[str], values: Sequence[Any], color: Color | None) -> None:
    for name, value in zip(names, values, strict=True):
        print_result(f"{name} = {value}", color)


def legendre_command(
    degrees: Annotated[
        str,
        typer.Argument(
            help="The degree(s) of the polynomial(s): an integer or a comma-separated "
            "list of integers (e.g. 2 or 0,1,5).",
            metavar="DEGREE",
            show_default=False,
        ),
    ],
    print_latex: LatexOption = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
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
) -> None:
    """Calculate and print Legendre polynomial(s) Pₙ(x)."""
    from polyharmonics import legendre

    _check_latex_eval(print_latex, evaluate)
    n_values = parse_degrees(degrees)
    points = parse_floats(evaluate) if evaluate is not None else None

    status = "Calculating Legendre polynomial" + ("s" if len(n_values) > 1 else "")
    if points is None:
        results = _compute(
            status,
            display_time,
            lambda: [legendre(n, polar=polar) for n in n_values],
            "DEGREE",
        )
    else:
        results = _compute(
            status,
            display_time,
            lambda: [[legendre(n, polar=polar, eval=p) for p in points] for n in n_values],
            "'--eval'",
        )

    arg = f"cos({theta()})" if polar else "x"
    for n, result in zip(n_values, results, strict=True):
        if points is not None:
            names = [
                f"{function_name('P', n)}({f'cos({p})' if polar else p})" for p in points
            ]
            _print_values(names, result, color)
        elif print_latex:
            latex_arg = r"\cos\theta" if polar else "x"
            print_result(f"P_{{{n}}}({latex_arg}) = {_latex(result)}", color)
        else:
            _print_symbolic(f"{function_name('P', n)}({arg})", result, color)


def associated_legendre_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="The degree(s) N and order(s) M of the function(s): a pair N:M or a "
            "comma-separated list of pairs (e.g. 2:1 or 2:1,3:-2).",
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
            "--eval",
            help="Evaluate the function(s) at the given number(s): a number in [-1, 1] "
            "or a comma-separated list of numbers (any angles θ in radians with "
            "--polar).",
            metavar="X",
        ),
    ] = None,
    color: ColorOption = None,
    display_time: TimeOption = False,
) -> None:
    """Calculate and print associated Legendre function(s) Pₙᵐ(x).

    The functions do not include the Condon-Shortley phase (-1)ᵐ.
    """
    from polyharmonics import associated_legendre

    _check_latex_eval(print_latex, evaluate)
    nm_values = parse_pairs(pairs)
    points = parse_floats(evaluate) if evaluate is not None else None
    if (
        points is not None
        and not polar
        and any(m != 0 for _, m in nm_values)
        and any(abs(p) > 1 for p in points)
    ):
        raise typer.BadParameter(
            "the points must lie in [-1, 1] (use --polar to pass angles).",
            param_hint="'--eval'",
        )

    status = "Calculating associated Legendre function" + (
        "s" if len(nm_values) > 1 else ""
    )
    if points is None:
        results = _compute(
            status,
            display_time,
            lambda: [associated_legendre(n, m, polar=polar) for n, m in nm_values],
            "N:M",
        )
    else:
        results = _compute(
            status,
            display_time,
            lambda: [
                [associated_legendre(n, m, polar=polar, eval=p) for p in points]
                for n, m in nm_values
            ],
            "'--eval'",
        )

    arg = f"cos({theta()})" if polar else "x"
    for (n, m), result in zip(nm_values, results, strict=True):
        name = function_name("P", n, m)
        if points is not None:
            names = [f"{name}({f'cos({p})' if polar else p})" for p in points]
            _print_values(names, result, color)
        elif print_latex:
            latex_arg = r"\cos\theta" if polar else "x"
            print_result(f"P_{{{n}}}^{{{m}}}({latex_arg}) = {_latex(result)}", color)
        else:
            _print_symbolic(f"{name}({arg})", result, color)


def spherical_harmonic_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="The degree(s) N and order(s) M of the harmonic(s): a pair N:M or a "
            "comma-separated list of pairs (e.g. 2:1 or 2:1,3:-2).",
            metavar="N:M",
            show_default=False,
        ),
    ],
    print_latex: LatexOption = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--eval",
            help="Evaluate the harmonic(s) at the given angles in radians: a pair "
            "THETA:PHI (polar angle θ, azimuth φ) or a comma-separated list of pairs.",
            metavar="THETA:PHI",
        ),
    ] = None,
    color: ColorOption = None,
    display_time: TimeOption = False,
) -> None:
    """Calculate and print orthonormal complex spherical harmonic(s) Yₙᵐ(θ, φ).

    The harmonics do not include the Condon-Shortley phase (-1)ᵐ.
    """
    from polyharmonics import spherical_harmonic

    _check_latex_eval(print_latex, evaluate)
    nm_values = parse_pairs(pairs)
    angles = parse_angle_pairs(evaluate) if evaluate is not None else None

    status = "Calculating spherical harmonic" + ("s" if len(nm_values) > 1 else "")
    if angles is None:
        results = _compute(
            status,
            display_time,
            lambda: [spherical_harmonic(n, m) for n, m in nm_values],
            "N:M",
        )
    else:
        results = _compute(
            status,
            display_time,
            lambda: [
                [spherical_harmonic(n, m, th=t, phi=p) for t, p in angles]
                for n, m in nm_values
            ],
            "'--eval'",
        )

    for (n, m), result in zip(nm_values, results, strict=True):
        name = function_name("Y", n, m)
        if angles is not None:
            _print_values([f"{name}({t}, {p})" for t, p in angles], result, color)
        elif print_latex:
            print_result(f"Y_{{{n}}}^{{{m}}}(\\theta, \\varphi) = {_latex(result)}", color)
        else:
            _print_symbolic(f"{name}({theta()}, {phi()})", result, color)
