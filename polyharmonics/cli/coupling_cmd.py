"""Coupling coefficients (3j, 6j, Clebsch-Gordan, Gaunt, products) and rotations.

Half-integer arguments are written as fractions (``1/2``, ``3/2``) and negative
numbers can be passed as they are (``wigner-3j 1 1 0 1 -1 0``).
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
from typing import Annotated, Any

import typer

from ._common import error, function_name, note, output_path, print_result
from ._options import CsphaseOption, Normalization, RealOption
from ._output import (
    DigitsOption,
    FormatOption,
    OutputFormat,
    dump_csv,
    dump_json,
    format_number,
    json_value,
    latex,
    pretty,
    print_plain,
)
from ._parsing import parse_fraction, parse_sympy
from .analysis_cmd import _table
from .families_cmd import LatexOption, fmt_of, run

#: Commands whose arguments are angles in sympy syntax have no one-letter options:
#: with negative arguments allowed, click would read the letters of ``-beta`` or
#: ``-1e-3`` as short options.
LongRealOption = Annotated[bool, typer.Option("--real", help="Real (tesseral) harmonics.")]
FloatOption = Annotated[
    bool,
    typer.Option("--float", help="Print a floating-point value instead of the exact one."),
]


def _spins(values: list[str], names: tuple[str, ...]) -> list[Fraction]:
    return [parse_fraction(v, name) for v, name in zip(values, names, strict=True)]


def _spin_text(value: Fraction) -> str:
    return str(value.numerator) if value.denominator == 1 else str(value)


def _spin_json(value: Fraction) -> int | str:
    return value.numerator if value.denominator == 1 else str(value)


def _print_symbol(
    name: str,
    latex_name: str,
    fields: dict[str, Any],
    value: Any,
    fmt: OutputFormat,
    digits: int | None,
) -> None:
    if fmt is OutputFormat.json:
        print_plain(dump_json({**fields, "value": json_value(value, digits)}))
    elif fmt is OutputFormat.csv:
        print_plain(
            dump_csv(
                [*fields, "value"],
                [[*map(str, fields.values()), format_number(value, digits)]],
            )
        )
    elif fmt is OutputFormat.latex:
        text = (
            latex(value) if not isinstance(value, float) else format_number(value, digits)
        )
        print_result(f"{latex_name} = {text}")
    else:
        print_result(f"{name} = {format_number(value, digits)}")


def _symbol_command(
    kind: str,
    args: list[str],
    names: tuple[str, ...],
    as_float: bool,
    fmt: OutputFormat,
    digits: int | None,
) -> None:
    from polyharmonics.coupling import clebsch_gordan, wigner_3j, wigner_6j

    values = _spins(args, names)
    fun = {"3j": wigner_3j, "6j": wigner_6j, "cg": clebsch_gordan}[kind]
    value = run(lambda: fun(*values, exact=not as_float), names[0])
    texts = [_spin_text(v) for v in values]
    fields = {name.lower(): _spin_json(v) for name, v in zip(names, values, strict=True)}
    if kind == "cg":
        j1, m1, j2, m2, j, m = texts
        name = f"<{j1} {m1}; {j2} {m2} | {j} {m}>"
        latex_name = rf"\langle {j1}\,{m1};\,{j2}\,{m2} \mid {j}\,{m} \rangle"
    else:
        top, bottom = " ".join(texts[:3]), " ".join(texts[3:])
        label = "3j" if kind == "3j" else "6j"
        name = f"{label}({top}; {bottom})"
        env = "pmatrix" if kind == "3j" else "Bmatrix"
        latex_name = (
            rf"\begin{{{env}}} {' & '.join(texts[:3])} \\ {' & '.join(texts[3:])} "
            rf"\end{{{env}}}"
        )
    _print_symbol(name, latex_name, fields, value, fmt, digits)


def _check_count(values: list[str], count: int, metavar: str) -> None:
    if len(values) != count:
        raise typer.BadParameter(
            f"expected {count} values, got {len(values)}.", param_hint=metavar
        )


def wigner_3j_command(
    values: Annotated[
        list[str],
        typer.Argument(
            help="J1 J2 J3 M1 M2 M3 (integers or half-integers such as 1/2).",
            metavar="J1 J2 J3 M1 M2 M3",
            show_default=False,
        ),
    ],
    as_float: FloatOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Wigner 3j symbol (j1 j2 j3; m1 m2 m3), exact by default."""
    _check_count(values, 6, "J1 J2 J3 M1 M2 M3")
    names = ("J1", "J2", "J3", "M1", "M2", "M3")
    _symbol_command("3j", values, names, as_float, fmt_of(print_latex, fmt), digits)


def wigner_6j_command(
    values: Annotated[
        list[str],
        typer.Argument(
            help="J1 J2 J3 J4 J5 J6 (integers or half-integers).",
            metavar="J1 J2 J3 J4 J5 J6",
            show_default=False,
        ),
    ],
    as_float: FloatOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Wigner 6j symbol {j1 j2 j3; j4 j5 j6}, exact by default."""
    _check_count(values, 6, "J1 J2 J3 J4 J5 J6")
    names = ("J1", "J2", "J3", "J4", "J5", "J6")
    _symbol_command("6j", values, names, as_float, fmt_of(print_latex, fmt), digits)


def clebsch_gordan_command(
    values: Annotated[
        list[str],
        typer.Argument(
            help="J1 M1 J2 M2 J M (bra-ket order, integers or half-integers).",
            metavar="J1 M1 J2 M2 J M",
            show_default=False,
        ),
    ],
    as_float: FloatOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Clebsch-Gordan coefficient <j1 m1; j2 m2 | J M>, exact by default."""
    _check_count(values, 6, "J1 M1 J2 M2 J M")
    names = ("J1", "M1", "J2", "M2", "J", "M")
    _symbol_command("cg", values, names, as_float, fmt_of(print_latex, fmt), digits)


def _ints(values: list[str], count: int, metavar: str) -> list[int]:
    _check_count(values, count, metavar)
    try:
        return [int(v) for v in values]
    except ValueError:
        raise typer.BadParameter(
            "the values must be integers.", param_hint=metavar
        ) from None


def gaunt_command(
    values: Annotated[
        list[str],
        typer.Argument(
            help="L1 L2 L3 M1 M2 M3 (integers).",
            metavar="L1 L2 L3 M1 M2 M3",
            show_default=False,
        ),
    ],
    real: RealOption = False,
    csphase: CsphaseOption = False,
    conjugate_third: Annotated[
        bool,
        typer.Option(
            "--conjugate-third", help="Integrate Y₁ Y₂ conj(Y₃) instead of Y₁ Y₂ Y₃."
        ),
    ] = False,
    as_float: FloatOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Gaunt coefficient: the integral of three spherical harmonics over the sphere."""
    from polyharmonics.coupling import gaunt

    metavar = "L1 L2 L3 M1 M2 M3"
    numbers = _ints(values, 6, metavar)
    value = run(
        lambda: gaunt(
            *numbers,
            exact=not as_float,
            csphase=csphase,
            real=real,
            conjugate_third=conjugate_third,
        ),
        metavar,
    )
    l1, l2, l3, m1, m2, m3 = numbers
    letter = "S" if real else "Y"
    third = f"conj({letter}{l3},{m3})" if conjugate_third else f"{letter}{l3},{m3}"
    name = f"∫ {letter}{l1},{m1} {letter}{l2},{m2} {third} dΩ"
    if not _unicode():
        name = f"gaunt({l1}, {l2}, {l3}; {m1}, {m2}, {m3})"
    latex_name = rf"\mathcal{{G}}^{{{l1}\,{l2}\,{l3}}}_{{{m1}\,{m2}\,{m3}}}"
    fields = dict(zip(("l1", "l2", "l3", "m1", "m2", "m3"), numbers, strict=True))
    _print_symbol(name, latex_name, fields, value, fmt_of(print_latex, fmt), digits)


def _unicode() -> bool:
    from ._common import unicode_output

    return unicode_output()


def harmonic_product_command(
    values: Annotated[
        list[str],
        typer.Argument(
            help="N1 M1 N2 M2 (integers).", metavar="N1 M1 N2 M2", show_default=False
        ),
    ],
    real: RealOption = False,
    as_float: FloatOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Expand a product Yₙ₁ᵐ¹ Yₙ₂ᵐ² = Σ c_LM Y_Lᴹ (orthonormal harmonics)."""
    from polyharmonics.coupling import product_expansion

    metavar = "N1 M1 N2 M2"
    n1, m1, n2, m2 = _ints(values, 4, metavar)
    terms = run(
        lambda: product_expansion(n1, m1, n2, m2, real=real, exact=not as_float),
        metavar,
    )
    fmt = fmt_of(print_latex, fmt)
    letter = "S" if real else "Y"
    if fmt is OutputFormat.latex:
        from sympy import Symbol

        total = sum(
            (c * Symbol(f"{letter}_{{{n}}}^{{{m}}}") for (n, m), c in terms.items()),
            start=0,
        )
        head = f"{letter}_{{{n1}}}^{{{m1}}} {letter}_{{{n2}}}^{{{m2}}}"
        print_result(f"{head} = {latex(total)}")
        return
    if fmt is OutputFormat.text:
        print_result(
            f"{function_name(letter, n1, m1)} {function_name(letter, n2, m2)} = Σ c "
            f"{letter}"
        )
    _table(["L", "M", "c"], [[n, m, c] for (n, m), c in terms.items()], fmt, digits)


def legendre_product_command(
    n1: Annotated[int, typer.Argument(min=0, help="Degree N1.")],
    n2: Annotated[int, typer.Argument(min=0, help="Degree N2.")],
    as_float: FloatOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Linearize a product of Legendre polynomials: Pₙ₁ Pₙ₂ = Σ a_L P_L."""
    from polyharmonics.coupling import linearize_legendre

    terms = run(lambda: linearize_legendre(n1, n2, exact=not as_float), "N1")
    fmt = fmt_of(print_latex, fmt)
    if fmt is OutputFormat.latex:
        from sympy import Symbol

        total = sum((a * Symbol(f"P_{{{n}}}") for n, a in terms.items()), start=0)
        print_result(f"P_{{{n1}}} P_{{{n2}}} = {latex(total)}")
        return
    if fmt is OutputFormat.text:
        print_result(f"{function_name('P', n1)} {function_name('P', n2)} = Σ a P")
    _table(["L", "a"], [[n, a] for n, a in terms.items()], fmt, digits)


def _angle_values(texts: list[str], hint: str) -> tuple[list[Any], bool]:
    """Angles in sympy syntax; symbolic (exact) if any of them has a free symbol."""
    from sympy import Symbol

    names = {
        name: Symbol(name, real=True) for name in ("alpha", "beta", "gamma", "a", "b", "c")
    }
    values = [parse_sympy(t, hint, extra=names) for t in texts]
    for value in values:
        if value.free_symbols:
            continue  # a symbolic angle: the matrix is printed exactly
        if value.is_extended_real is False or value.is_finite is False:
            raise typer.BadParameter(
                f"{value} is not a finite real angle.", param_hint=hint
            )
    symbolic = any(v.free_symbols for v in values)
    return values, symbolic


def wigner_d_command(
    j: Annotated[int, typer.Argument(min=0, help="The degree J.")],
    angles: Annotated[
        list[str],
        typer.Argument(
            help="The Euler angles ALPHA BETA GAMMA (z-y-z, radians, sympy syntax such "
            "as pi/2 or a symbol such as beta), or only BETA with --small.",
            metavar="ALPHA BETA GAMMA",
            show_default=False,
        ),
    ],
    small: Annotated[
        bool, typer.Option("--small", help="The small-d matrix dᴶ(β) only.")
    ] = False,
    real: LongRealOption = False,
    csphase: CsphaseOption = False,
    exact: Annotated[
        bool, typer.Option("--exact", help="Exact (sympy) matrix entries.")
    ] = False,
    print_latex: Annotated[
        bool, typer.Option("--latex", help="Print LaTeX (= --format latex).")
    ] = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Wigner D matrix Dᴶ(α, β, γ), rows m' and columns m from -J to J.

    In the library's convention (no Condon-Shortley phase), D = (-1)^(m'-m) D_CS, so
    that rotations act consistently on the library's Yₙᵐ.
    """
    from sympy import Matrix

    from polyharmonics.rotations import wigner_D_matrix, wigner_small_d_matrix

    fmt = fmt_of(print_latex, fmt)
    count = 1 if small else 3
    if len(angles) != count:
        raise typer.BadParameter(
            f"expected {count} angle{'s' if count > 1 else ''}, got {len(angles)}.",
            param_hint="BETA" if small else "ALPHA BETA GAMMA",
        )
    if small and real:
        raise typer.BadParameter("--real does not apply to --small.", param_hint="'--real'")
    values, symbolic = _angle_values(angles, "ANGLES")
    exact = exact or symbolic
    if not exact:
        values = [float(v) for v in values]
    if small:
        matrix = run(
            lambda: wigner_small_d_matrix(j, values[0], csphase=csphase, exact=exact),
            "BETA",
        )
    else:
        matrix = run(
            lambda: wigner_D_matrix(j, *values, real=real, csphase=csphase, exact=exact),
            "ANGLES",
        )
    orders = list(range(-j, j + 1))
    rows = [[matrix[a, b] for b in range(2 * j + 1)] for a in range(2 * j + 1)]
    if fmt is OutputFormat.latex:
        print_result(latex(Matrix(rows)))
    elif fmt is OutputFormat.json:
        print_plain(
            dump_json(
                {
                    "j": j,
                    "orders": orders,
                    "matrix": [[json_value(v, digits) for v in row] for row in rows],
                }
            )
        )
    elif fmt is OutputFormat.csv:
        print_plain(
            dump_csv(
                ["mp", "m", "value"],
                [
                    [orders[a], orders[b], format_number(rows[a][b], digits)]
                    for a in range(len(orders))
                    for b in range(len(orders))
                ],
            )
        )
    elif exact:
        print_result(pretty(Matrix(rows)))
    else:
        from rich.table import Table

        from ._common import console

        table = Table(show_edge=False, header_style="bold")
        table.add_column("m' \\ m", justify="right", overflow="fold")
        for m in orders:
            table.add_column(str(m), justify="right", overflow="fold")
        for mp, row in zip(orders, rows, strict=True):
            table.add_row(str(mp), *[format_number(v, digits) for v in row])
        console.print(table)


def _read_coefficients(path: Path) -> Any:
    import numpy as np

    if not path.is_file():
        raise typer.BadParameter(f"{path} is not a file.", param_hint="COEFFS")
    if path.suffix.lower() == ".npy":
        try:
            return np.load(path, allow_pickle=False).reshape(-1)
        except (OSError, ValueError) as exc:
            raise typer.BadParameter(
                f"cannot read {path}: {exc}", param_hint="COEFFS"
            ) from None
    values: list[complex] = []
    try:
        text = path.read_text(encoding="utf-8-sig")
    except (OSError, UnicodeDecodeError) as exc:
        raise typer.BadParameter(
            f"cannot read {path}: {exc}", param_hint="COEFFS"
        ) from None
    for number, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].replace(",", " ").strip()
        for item in line.split():
            try:
                values.append(complex(item))
            except ValueError:
                raise typer.BadParameter(
                    f"line {number} of {path}: {item!r} is not a number.",
                    param_hint="COEFFS",
                ) from None
    array: Any = np.asarray(values)
    if array.size and not np.any(array.imag):
        array = array.real
    return array


def rotate_command(
    coeffs_file: Annotated[
        Path,
        typer.Argument(
            help="Packed coefficients, c(n, m) at index n*n + n + m (.npy, or text with "
            "one or more "
            "numbers per line; complex numbers like 1+2j).",
            metavar="COEFFS",
            dir_okay=False,
        ),
    ],
    angles: Annotated[
        list[str],
        typer.Argument(
            help="Euler angles ALPHA BETA GAMMA (z-y-z, radians, sympy syntax).",
            metavar="ALPHA BETA GAMMA",
            show_default=False,
        ),
    ],
    real: LongRealOption = False,
    csphase: CsphaseOption = False,
    normalization: Annotated[
        Normalization, typer.Option("--normalization", case_sensitive=False)
    ] = Normalization.orthonormal,
    lmax: Annotated[
        int | None, typer.Option("--lmax", min=0, help="Truncate at this degree.")
    ] = None,
    output: Annotated[
        Path | None,
        typer.Option(
            "--output",
            help="Write the rotated coefficients (.npy or text).",
            dir_okay=False,
        ),
    ] = None,
    force: Annotated[
        bool, typer.Option("--force", help="Overwrite the output file if it exists.")
    ] = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Rotate the coefficients of a spherical harmonic expansion: f ↦ f ∘ R⁻¹."""
    import numpy as np

    from polyharmonics.all_degrees import lm_from_index
    from polyharmonics.rotations import rotate_coefficients

    if len(angles) != 3:
        raise typer.BadParameter(
            f"expected 3 angles, got {len(angles)}.", param_hint="ALPHA BETA GAMMA"
        )
    values, symbolic = _angle_values(angles, "ANGLES")
    if symbolic:
        raise typer.BadParameter("the angles must be numbers.", param_hint="ANGLES")
    coefficients = _read_coefficients(coeffs_file)
    path = (
        output_path(output, force=force, option="'--output'", default_suffix=".txt")
        if output is not None
        else None
    )
    rotated = np.asarray(
        run(
            lambda: rotate_coefficients(
                coefficients,
                *(float(v) for v in values),
                real=real,
                csphase=csphase,
                normalization=normalization.value,
                lmax=lmax,
            ),
            "COEFFS",
        )
    )
    if path is not None:
        try:
            if path.suffix.lower() == ".npy":
                np.save(path, rotated)
            else:
                lines = [
                    format_number(complex(v) if np.iscomplexobj(rotated) else float(v))
                    for v in rotated
                ]
                path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
        except OSError as exc:
            raise error(f"cannot write {path}: {exc.strerror or exc}") from None
        note(f"Coefficients saved to {path}")
        return
    rows = []
    for i, value in enumerate(rotated):
        n, m = lm_from_index(i)
        rows.append([n, m, value.item()])
    _table(["n", "m", "c"], rows, fmt, digits)
