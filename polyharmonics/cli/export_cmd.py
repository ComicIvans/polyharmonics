"""Tables of expressions or values (``table``) and export to LaTeX, MathML or code
(``export``)."""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any

import typer

from ._common import error, note, output_path, set_quiet, show_warnings, unicode_output
from ._options import Backend, BackendOption, DpsOption, ForceOption
from ._output import print_plain
from ._parsing import parse_angle_pairs, parse_degrees, parse_floats, parse_pairs
from .families_cmd import run


class Kind(StrEnum):
    """The functions that ``table`` and ``export`` accept."""

    legendre = "legendre"
    associated_legendre = "associated-legendre"
    spherical_harmonic = "spherical-harmonic"
    real_spherical_harmonic = "real-spherical-harmonic"


class TableFormat(StrEnum):
    markdown = "markdown"
    latex = "latex"
    longtable = "longtable"
    html = "html"
    csv = "csv"
    text = "text"
    json = "json"


class TableStyle(StrEnum):
    text = "text"
    latex = "latex"


class TableNormalization(StrEnum):
    unnormalized = "unnormalized"
    orthonormal = "orthonormal"
    four_pi = "4pi"
    schmidt = "schmidt"


class ExportFormat(StrEnum):
    latex = "latex"
    mathml = "mathml"
    c = "c"
    fortran = "fortran"
    julia = "julia"
    rust = "rust"
    python = "python"


NormalizationOption = Annotated[
    TableNormalization | None,
    typer.Option(
        "--normalization",
        "-n",
        case_sensitive=False,
        help="Normalization (default: unnormalized Pₙᵐ, orthonormal Yₙᵐ).",
        show_default=False,
    ),
]


def table_command(
    function: Annotated[Kind, typer.Argument(case_sensitive=False, help="The functions.")],
    n_max: Annotated[int, typer.Argument(min=0, help="The largest degree.")],
    fmt: Annotated[
        TableFormat | None,
        typer.Option(
            "--format",
            case_sensitive=False,
            help="Table format (default: from the extension of --output, otherwise text).",
            show_default=False,
        ),
    ] = None,
    output: Annotated[
        Path | None,
        typer.Option(
            "--output",
            "-o",
            help="Write the table to this file (UTF-8; the format is inferred from "
            ".md, .tex, .html, .csv, .txt or .json).",
            dir_okay=False,
            show_default=False,
        ),
    ] = None,
    force: ForceOption = False,
    polar: Annotated[
        bool, typer.Option("--polar", "-p", help="Write x = cos θ (Legendre functions).")
    ] = False,
    csphase: Annotated[
        bool, typer.Option("--csphase", help="Include the Condon-Shortley phase.")
    ] = False,
    normalization: NormalizationOption = None,
    no_negative_m: Annotated[
        bool, typer.Option("--no-negative-m", help="Only the orders m >= 0.")
    ] = False,
    simplify: Annotated[
        bool, typer.Option("--simplify", help="Simplify the expressions.")
    ] = False,
    style: Annotated[
        TableStyle | None,
        typer.Option(
            "--style",
            case_sensitive=False,
            help="Cells as plain text or LaTeX math (default: as the format).",
            show_default=False,
        ),
    ] = None,
    ascii_only: Annotated[
        bool, typer.Option("--ascii", help="theta/phi instead of θ/φ.")
    ] = False,
    caption: Annotated[
        str | None, typer.Option("--caption", help="Caption (LaTeX and HTML).")
    ] = None,
    label: Annotated[str | None, typer.Option("--label", help="LaTeX label.")] = None,
    standalone: Annotated[
        bool,
        typer.Option("--standalone", help="A complete LaTeX or HTML document."),
    ] = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            help="A table of values instead: comma-separated points x (angles with "
            "--polar), or pairs THETA:PHI for the spherical harmonics.",
            show_default=False,
        ),
    ] = None,
    backend: BackendOption = Backend.numpy,
    dps: DpsOption = None,
    digits: Annotated[
        int, typer.Option("--digits", min=1, max=1000, help="Significant digits (--at).")
    ] = 10,
    quiet: Annotated[bool, typer.Option("--quiet", "-q", help="No messages.")] = False,
) -> None:
    """Table of the functions up to degree N_MAX (expressions, or values with --at)."""
    from polyharmonics.tables import expression_table, value_table, write_table

    if quiet:
        set_quiet(True)
    angular = function in (Kind.spherical_harmonic, Kind.real_spherical_harmonic)
    at: Any = None
    if evaluate is not None:
        at = (
            parse_angle_pairs(evaluate, "'--at'")
            if angular
            else parse_floats(evaluate, "'--at'")
        )
    elif backend is not Backend.numpy or dps is not None:
        raise typer.BadParameter(
            "--backend and --dps only apply to tables of values (--at).",
            param_hint="'--backend'",
        )
    options: dict[str, Any] = {
        "polar": polar,
        "csphase": csphase,
        "normalization": None if normalization is None else normalization.value,
        "negative_m": not no_negative_m,
        "style": None if style is None else style.value,
        "caption": caption,
        "label": label,
        "standalone": standalone,
    }
    if at is not None:
        options.update(backend=backend.value, dps=dps, digits=digits)
    else:
        options["simplify"] = simplify
    if output is not None:
        path = output_path(output, force=force, option="'--output'", default_suffix=".md")
        options["unicode"] = not ascii_only
        written = run(
            lambda: write_table(
                path,
                function.value,
                n_max,
                at=at,
                format=None if fmt is None else fmt.value,
                **options,
            ),
            "'--format'",
            "Building the table",
        )
        note(f"Table saved to {written}")
        return
    options["unicode"] = not ascii_only and unicode_output()
    chosen: Any = (fmt or TableFormat.text).value
    if at is None:
        text = run(
            lambda: expression_table(function.value, n_max, format=chosen, **options),
            "FUNCTION",
            "Building the table",
        )
    else:
        text = run(
            lambda: value_table(function.value, n_max, at=at, format=chosen, **options),
            "'--at'",
            "Building the table",
        )
    print_plain(text)


def _indices(kind: Kind, spec: str) -> list[Any]:
    if kind is Kind.legendre:
        return list(parse_degrees(spec, "SPEC", ranges=True))
    return list(parse_pairs(spec, "SPEC", ranges=True))


def export_command(
    kind: Annotated[Kind, typer.Argument(case_sensitive=False, help="The functions.")],
    spec: Annotated[
        str,
        typer.Argument(
            help="Degrees (0,1,2 or 0..4) for legendre, pairs N:M (0:0,1:-1 or n=0..2) "
            "for the others.",
            show_default=False,
        ),
    ],
    fmt: Annotated[
        ExportFormat,
        typer.Option(
            "--format",
            case_sensitive=False,
            help="latex, mathml, or source code in c, fortran, julia, rust or python.",
        ),
    ] = ExportFormat.latex,
    document: Annotated[
        bool,
        typer.Option("--document", help="A complete, compilable LaTeX document."),
    ] = False,
    title: Annotated[
        str | None, typer.Option("--title", help="Title of the --document.")
    ] = None,
    polar: Annotated[
        bool, typer.Option("--polar", "-p", help="Write x = cos θ (Legendre functions).")
    ] = False,
    real: Annotated[
        bool,
        typer.Option(
            "--real", "-r", help="Real harmonics (same as real-spherical-harmonic)."
        ),
    ] = False,
    csphase: Annotated[
        bool, typer.Option("--csphase", help="Include the Condon-Shortley phase.")
    ] = False,
    normalization: NormalizationOption = None,
    no_note: Annotated[
        bool, typer.Option("--no-note", help="LaTeX: no note on the conventions.")
    ] = False,
    horner: Annotated[
        bool, typer.Option("--horner", help="Code: Horner form of the polynomials.")
    ] = False,
    no_cse: Annotated[
        bool, typer.Option("--no-cse", help="Code: no common subexpression elimination.")
    ] = False,
    complex_output: Annotated[
        bool | None,
        typer.Option(
            "--complex-output/--real-output",
            help="Code: complex return type for every function (default: complex for "
            "spherical-harmonic).",
            show_default=False,
        ),
    ] = None,
    output: Annotated[
        Path | None,
        typer.Option(
            "--output",
            "-o",
            help="Write to this file (UTF-8).",
            dir_okay=False,
            show_default=False,
        ),
    ] = None,
    force: ForceOption = False,
) -> None:
    """Export functions as LaTeX (or a LaTeX document), MathML or source code."""
    from polyharmonics import export as ex
    from polyharmonics.symbols import phi, th, x

    if real:
        if kind is not Kind.spherical_harmonic and kind is not Kind.real_spherical_harmonic:
            raise typer.BadParameter(
                "--real applies to the spherical harmonics.", param_hint="'--real'"
            )
        kind = Kind.real_spherical_harmonic
    angular = kind in (Kind.spherical_harmonic, Kind.real_spherical_harmonic)
    if polar and angular:
        raise typer.BadParameter(
            "--polar applies to the Legendre functions.", param_hint="'--polar'"
        )
    if document and fmt is not ExportFormat.latex:
        raise typer.BadParameter(
            "--document needs --format latex.", param_hint="'--document'"
        )
    if title is not None and not document:
        raise typer.BadParameter("--title needs --document.", param_hint="'--title'")
    if kind is Kind.legendre and (normalization is not None or csphase):
        raise typer.BadParameter(
            "--normalization and --csphase do not apply to legendre.",
            param_hint="'--normalization'",
        )
    indices = _indices(kind, spec)
    path = (
        output_path(
            output,
            force=force,
            option="'--output'",
            default_suffix=_SUFFIXES[fmt] if not document else ".tex",
        )
        if output is not None
        else None
    )
    norm: Any = None if normalization is None else normalization.value

    def latex_lines() -> list[str]:
        lines = []
        for index in indices:
            if kind is Kind.legendre:
                lines.append(ex.latex_legendre(index, polar=polar))
            elif kind is Kind.associated_legendre:
                n, m = index
                lines.append(
                    ex.latex_associated_legendre(
                        n,
                        m,
                        polar=polar,
                        csphase=csphase,
                        normalization=norm or "unnormalized",
                        note=not no_note,
                    )
                )
            else:
                n, m = index
                lines.append(
                    ex.latex_spherical_harmonic(
                        n,
                        m,
                        real=kind is Kind.real_spherical_harmonic,
                        csphase=csphase,
                        normalization=norm or "orthonormal",
                        note=not no_note,
                    )
                )
        return lines

    def functions() -> dict[str, Any]:
        return ex.harmonic_functions(
            kind.value.replace("-", "_"),  # type: ignore[arg-type]
            indices,
            polar=polar,
            csphase=csphase,
            normalization=norm,
        )

    def produce() -> str:
        if fmt is ExportFormat.latex:
            lines = latex_lines()
            if document:
                return ex.latex_document(lines, title=title)
            return "\n".join(lines) + "\n"
        if fmt is ExportFormat.mathml:
            return (
                "\n".join(
                    f"<!-- {name} -->\n{ex.to_mathml(expr, display='block')}"
                    for name, expr in functions().items()
                )
                + "\n"
            )
        if angular:
            args: tuple[Any, ...] = (th, phi)
        else:
            args = (th,) if polar else (x,)
        complex_flag = complex_output
        if complex_flag is None and kind is Kind.spherical_harmonic:
            complex_flag = True
        return ex.codegen_functions(
            functions(),
            language=fmt.value,  # type: ignore[arg-type]
            args=args,
            horner=horner,
            cse=not no_cse,
            complex_output=complex_flag,
        )

    with show_warnings():
        text = run(produce, "SPEC", "Exporting")
    if path is None:
        print_plain(text)
        return
    try:
        path.write_text(text, encoding="utf-8", newline="\n")
    except OSError as exc:
        raise error(f"cannot write {path}: {exc.strerror or exc}") from None
    note(f"Saved to {path}")


_SUFFIXES = {
    ExportFormat.latex: ".tex",
    ExportFormat.mathml: ".mml",
    ExportFormat.c: ".c",
    ExportFormat.fortran: ".f90",
    ExportFormat.julia: ".jl",
    ExportFormat.rust: ".rs",
    ExportFormat.python: ".py",
}
