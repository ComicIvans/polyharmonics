r"""Tables of Legendre functions and spherical harmonics, symbolic or numeric.

The classic "table of spherical harmonics" (of textbooks and Wikipedia), generated from
the library's own functions, so it always follows the library's conventions (see
:mod:`polyharmonics.conventions`):

* :func:`expression_table` -- the symbolic expressions of ``P_n``, ``P_n^m``, ``Y_n^m``
  or ``S_n^m`` for every ``n <= n_max`` (and every order ``m``).
* :func:`value_table` -- their numeric values at some points.
* :func:`write_table` -- either table written to a file, with the format inferred from
  the extension.
* :func:`expression_dataframe` / :func:`value_dataframe` -- the same data as a
  :class:`pandas.DataFrame` (needs pandas).

Formats (``format=``):

``"markdown"``
    A GitHub-flavored Markdown table. Expressions are code spans (sympy strings)
    or, with ``style="latex"``, inline math (``$\frac{3 x^{2}}{2} - \frac{1}{2}$``).
``"latex"``
    A booktabs ``tabular`` (inside a ``table`` float when ``caption`` or ``label`` is
    given). Needs ``\usepackage{booktabs}`` (and amsmath for some expressions).
``"longtable"``
    A booktabs ``longtable`` that continues across pages, for appendices. Needs
    ``\usepackage{booktabs, longtable}``. ``standalone=True`` (both LaTeX formats)
    returns a complete document that compiles with pdflatex.
``"html"``
    A ``<table>`` element (or, with ``standalone=True``, a complete page). With
    ``style="latex"`` the cells are ``\(...\)`` formulas for MathJax or KaTeX.
``"csv"``
    Comma-separated values; the expression cells are sympy strings that
    :func:`sympy.parse_expr` reads back (with the library's symbols, see the example of
    :func:`expression_table`).
``"text"``
    Aligned plain-text columns.
``"json"``
    A JSON object with the conventions and one record per row (the expression both as
    a sympy string and as LaTeX). It is strict RFC 8259 JSON and pure ASCII: θ and φ
    are written as ``\u`` escapes, and non-finite numbers as the strings ``"nan"``,
    ``"inf"`` and ``"-inf"``.

The symbolic cells use θ and φ (``unicode=False`` writes ``theta`` and ``phi``, for
consoles and files that only accept ASCII, such as a redirected stream on Windows);
the LaTeX cells use ``\theta`` and ``\varphi`` (via
:func:`polyharmonics.export.to_latex`).

Long expressions make wide tables
    The expressions grow with the degree (``Y_8^0`` already has five terms), so a LaTeX
    table of ``n_max >= 6`` usually overflows the page width. Use ``"longtable"`` in
    landscape, a smaller font, or :func:`polyharmonics.export.latex_document`, which
    breaks long formulas across lines.
"""

from __future__ import annotations

import csv
import html
import importlib
import io
import json
import math
import numbers
from collections.abc import Sequence
from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import Any, Literal, SupportsIndex, TypeAlias

import numpy as np
from sympy import Basic, Expr, Symbol, simplify

from ._validation import Backend, as_degree, as_int, check_backend
from .all_degrees import (
    associated_legendre_all,
    legendre_all,
    lm_index,
    spherical_harmonic_all,
)
from .associated_legendre_functions import associated_legendre
from .conventions import Norm, check_csphase, check_normalization, check_polar
from .export import to_latex
from .legendre_polynomials import legendre
from .spherical_harmonics import real_spherical_harmonic, spherical_harmonic
from .symbols import phi, th

__all__ = [
    "TableFormat",
    "TableFunction",
    "TableStyle",
    "expression_dataframe",
    "expression_table",
    "value_dataframe",
    "value_table",
    "write_table",
]

#: The functions a table can list (the hyphenated spellings of the command line are
#: accepted too).
TableFunction: TypeAlias = Literal[
    "legendre",
    "associated_legendre",
    "spherical_harmonic",
    "real_spherical_harmonic",
    "associated-legendre",
    "spherical-harmonic",
    "real-spherical-harmonic",
]
#: The output formats of :func:`expression_table` and :func:`value_table`.
TableFormat: TypeAlias = Literal[
    "markdown", "latex", "longtable", "html", "csv", "text", "json"
]
#: How the cells are written: as plain (sympy) text or as LaTeX math.
TableStyle: TypeAlias = Literal["text", "latex"]

_FUNCTIONS: tuple[str, ...] = (
    "legendre",
    "associated_legendre",
    "spherical_harmonic",
    "real_spherical_harmonic",
)
_FORMATS: tuple[str, ...] = (
    "markdown",
    "latex",
    "longtable",
    "html",
    "csv",
    "text",
    "json",
)
_EXTENSIONS: dict[str, str] = {
    ".md": "markdown",
    ".markdown": "markdown",
    ".tex": "latex",
    ".latex": "latex",
    ".html": "html",
    ".htm": "html",
    ".csv": "csv",
    ".txt": "text",
    ".json": "json",
}
_ASCII_SYMBOLS = {th: Symbol("theta", real=True), phi: Symbol("phi", real=True)}

# ---------------------------------------------------------------------------------------
# Options
# ---------------------------------------------------------------------------------------


@dataclass(frozen=True)
class _Spec:
    """The validated function and conventions of a table."""

    function: str
    polar: bool
    csphase: bool
    normalization: Norm | None  # None for the Legendre polynomials
    negative_m: bool

    @property
    def has_order(self) -> bool:
        return self.function != "legendre"

    @property
    def angular(self) -> bool:
        """The function is evaluated at (θ, φ) pairs."""
        return self.function in ("spherical_harmonic", "real_spherical_harmonic")


def _check_function(function: object) -> str:
    name = function.replace("-", "_") if isinstance(function, str) else function
    if name not in _FUNCTIONS:
        raise ValueError(
            f"function must be one of {', '.join(map(repr, _FUNCTIONS))}, got {function!r}"
        )
    return str(name)


def _check_format(fmt: object) -> str:
    if not isinstance(fmt, str) or fmt not in _FORMATS:
        raise ValueError(
            f"format must be one of {', '.join(map(repr, _FORMATS))}, got {fmt!r}"
        )
    return fmt


def _check_style(style: object, fmt: str) -> str:
    if style is None:
        return "latex" if fmt in ("latex", "longtable") else "text"
    if style not in ("text", "latex"):
        raise ValueError(f"style must be 'text', 'latex' or None, got {style!r}")
    return str(style)


def _check_bool(value: object, name: str) -> bool:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a bool, got {value!r}")
    return bool(value)


def _spec(
    function: object,
    polar: object,
    csphase: object,
    normalization: object,
    negative_m: object,
) -> _Spec:
    name = _check_function(function)
    polar = check_polar(polar)
    csphase = check_csphase(csphase)
    negative_m = _check_bool(negative_m, "negative_m")
    norm: Norm | None
    if name == "legendre":
        if normalization is not None:
            raise ValueError("the Legendre polynomials take no normalization")
        if csphase:
            raise ValueError("the Legendre polynomials take no Condon-Shortley phase")
        norm = None
    elif normalization is None:
        norm = "unnormalized" if name == "associated_legendre" else "orthonormal"
    else:
        norm = check_normalization(normalization)
    if name in ("spherical_harmonic", "real_spherical_harmonic"):
        polar = False  # always functions of (θ, φ)
    return _Spec(name, polar, csphase, norm, negative_m)


def _indices(spec: _Spec, n_max: int) -> list[tuple[int, int]]:
    if not spec.has_order:
        return [(n, 0) for n in range(n_max + 1)]
    return [
        (n, m) for n in range(n_max + 1) for m in range(-n if spec.negative_m else 0, n + 1)
    ]


def _expression(spec: _Spec, n: int, m: int) -> Expr:
    if spec.function == "legendre":
        return legendre(n, polar=spec.polar)
    assert spec.normalization is not None
    if spec.function == "associated_legendre":
        return associated_legendre(
            n, m, polar=spec.polar, csphase=spec.csphase, normalization=spec.normalization
        )
    if spec.function == "spherical_harmonic":
        return spherical_harmonic(
            n, m, csphase=spec.csphase, normalization=spec.normalization
        )
    return real_spherical_harmonic(
        n, m, csphase=spec.csphase, normalization=spec.normalization
    )


def _values(
    spec: _Spec, n: int, m: int, points: list[Any], backend: Backend, dps: int | None
) -> np.ndarray:
    """The values at ``points`` (a list of x/θ, or of (θ, φ) pairs) as a 1-D array."""
    result: Any
    if spec.function == "legendre":
        result = legendre(n, polar=spec.polar, at=points, backend=backend, dps=dps)
    elif spec.function == "associated_legendre":
        assert spec.normalization is not None
        result = associated_legendre(
            n,
            m,
            polar=spec.polar,
            at=points,
            csphase=spec.csphase,
            normalization=spec.normalization,
            backend=backend,
            dps=dps,
        )
    else:
        assert spec.normalization is not None
        evaluate = (
            spherical_harmonic
            if spec.function == "spherical_harmonic"
            else real_spherical_harmonic
        )
        result = evaluate(
            n,
            m,
            [p[0] for p in points],
            [p[1] for p in points],
            csphase=spec.csphase,
            normalization=spec.normalization,
            backend=backend,
            dps=dps,
        )
    return np.asarray(result).reshape(-1)


def _points(spec: _Spec, at: object) -> list[Any]:
    """The evaluation points: a list of x (or θ) values, or of (θ, φ) pairs."""
    if at is None:
        raise TypeError("value_table needs the evaluation points at=...")
    items = np.asarray(at, dtype=object)
    if spec.angular:
        if items.shape == (2,):
            items = items.reshape(1, 2)
        if items.ndim != 2 or items.shape[1] != 2 or items.shape[0] == 0:
            hint = ""
            if items.ndim == 2 and items.shape[0] == 2 and items.shape[1] > 0:
                hint = (
                    " (it looks like two arrays of theta and phi values: pass "
                    "at=list(zip(theta, phi)) instead)"
                )
            # ASCII only: the message may be printed to a console that cannot encode
            # Greek letters.
            raise ValueError(
                "at must be a pair (theta, phi) or a sequence of (theta, phi) pairs "
                f"for the spherical harmonics, got shape {items.shape}{hint}"
            )
        return [(row[0], row[1]) for row in items]
    if items.ndim == 0:
        items = items.reshape(1)
    if items.ndim != 1 or items.size == 0:
        raise ValueError(f"at must be a number or a 1-D sequence of numbers, got {at!r}")
    return list(items)


# ---------------------------------------------------------------------------------------
# Cells
# ---------------------------------------------------------------------------------------


CellKind: TypeAlias = Literal["index", "expr", "number"]


@dataclass(frozen=True)
class _Cell:
    """One cell: its plain text, its LaTeX (math, without ``$``) and its kind.

    ``"index"`` cells (n, m) are plain integers in every format; ``"expr"`` cells are
    written as code or as formulas depending on the style; ``"number"`` cells are plain
    numbers or formulas. A header cell's kind is the kind of its column.
    """

    text: str
    latex: str
    kind: CellKind = "expr"


def _index_cell(value: int | str) -> _Cell:
    return _Cell(str(value), str(value), "index")


def _expr_text(expr: Basic, unicode: bool) -> str:
    return str(expr if unicode else expr.xreplace(_ASCII_SYMBOLS))


def _latex_number(text: str) -> str:
    """LaTeX of a formatted real number: ``1.5e-05`` -> ``1.5 \\times 10^{-5}``."""
    lowered = text.lower()
    if lowered.lstrip("+-") == "nan":
        return r"\mathrm{NaN}"
    if lowered.lstrip("+-") == "inf":
        return ("-" if lowered.startswith("-") else "") + r"\infty"
    if "e" in lowered:
        mantissa, exponent = lowered.split("e", 1)
        return rf"{mantissa} \times 10^{{{int(exponent)}}}"
    return text


def _real_text(value: Any, digits: int) -> str:
    if type(value).__module__.startswith("mpmath"):
        import mpmath

        return "0" if value == 0 else str(mpmath.nstr(value, digits))
    number = float(value)
    return format(number if number != 0 else 0.0, f".{digits}g")  # no "-0"


def _json_float(value: Any) -> float | str:
    """A float for JSON: the strings ``"nan"``, ``"inf"`` and ``"-inf"`` when not finite.

    Strict JSON (RFC 8259) has no NaN or Infinity, which ``json.dumps`` would otherwise
    write and strict parsers (JavaScript's ``JSON.parse``, jq) reject.
    """
    number = float(value)
    if math.isfinite(number):
        return number
    if math.isnan(number):
        return "nan"
    return "inf" if number > 0 else "-inf"


def _dump_json(data: dict[str, Any]) -> str:
    """Strict, ASCII-only JSON (non-ASCII characters are written as escapes)."""
    return json.dumps(data, ensure_ascii=True, allow_nan=False, indent=2)


def _value_cell(value: Any, digits: int) -> tuple[_Cell, Any]:
    """The cell of a computed value and its JSON form."""
    if isinstance(value, Basic):  # backend="sympy"
        return _Cell(str(value), to_latex(value), "number"), str(value)
    kind = type(value).__name__
    if isinstance(value, (complex, np.complexfloating)) or kind == "mpc":
        real = _real_text(value.real, digits)
        imag = _real_text(value.imag, digits)
        sign, magnitude = ("-", imag[1:]) if imag.startswith("-") else ("+", imag)
        cell = _Cell(
            f"{real}{sign}{magnitude}j",
            f"{_latex_number(real)} {sign} {_latex_number(magnitude)} i",
            "number",
        )
        if kind == "mpc":
            return cell, cell.text
        return cell, [_json_float(value.real), _json_float(value.imag)]
    text = _real_text(value, digits)
    cell = _Cell(text, _latex_number(text), "number")
    return cell, (text if kind == "mpf" else _json_float(value))


def _point_parts(value: Any) -> tuple[str, str]:
    """Text and LaTeX of an evaluation point (shortest round-trip repr for floats)."""
    if isinstance(value, Basic):
        return str(value), to_latex(value)
    if isinstance(value, numbers.Real) and not isinstance(value, bool):
        text = repr(float(value))
        return text, _latex_number(text)
    text = str(value)
    return text, text


def _symbols(spec: _Spec) -> tuple[str, str]:
    """Text and LaTeX names of the function (``P_n``, ``Pbar_n^m``, ``Y_n^m``...)."""
    if spec.function == "legendre":
        return "P_n", "P_{n}"
    if spec.function == "associated_legendre":
        if spec.normalization != "unnormalized":
            return "Pbar_n^m", r"\bar{P}_{n}^{m}"
        return "P_n^m", "P_{n}^{m}"
    symbol = "Y" if spec.function == "spherical_harmonic" else "S"
    return f"{symbol}_n^m", symbol + "_{n}^{m}"


def _function_labels(spec: _Spec, unicode: bool) -> tuple[str, str]:
    """Text and LaTeX labels of the function column (``P_n^m(x)``...)."""
    theta, phi_name = ("θ", "φ") if unicode else ("theta", "phi")
    text_symbol, latex_symbol = _symbols(spec)
    if spec.angular:
        return f"{text_symbol}({theta}, {phi_name})", latex_symbol + r"(\theta, \varphi)"
    if spec.polar:
        return f"{text_symbol}(cos {theta})", latex_symbol + r"(\cos\theta)"
    return f"{text_symbol}(x)", latex_symbol + "(x)"


def _metadata(spec: _Spec, n_max: int, caption: str | None) -> dict[str, Any]:
    data: dict[str, Any] = {"function": spec.function, "n_max": n_max}
    if spec.function in ("legendre", "associated_legendre"):
        data["polar"] = spec.polar
    if spec.normalization is not None:
        data["normalization"] = spec.normalization
        data["csphase"] = spec.csphase
    if caption is not None:
        data["caption"] = caption
    return data


# ---------------------------------------------------------------------------------------
# Rendering
# ---------------------------------------------------------------------------------------


def _latex_escape(text: str) -> str:
    replacements = {
        "\\": r"\textbackslash{}",
        "{": r"\{",
        "}": r"\}",
        "_": r"\_",
        "^": r"\^{}",
        "&": r"\&",
        "%": r"\%",
        "$": r"\$",
        "#": r"\#",
        "~": r"\~{}",
    }
    return "".join(replacements.get(char, char) for char in text)


def _markdown_cell(cell: _Cell, style: str, header: bool) -> str:
    if cell.kind == "index":
        body = cell.text
    elif style == "latex":
        body = f"${cell.latex}$"
    elif cell.kind == "expr" and not header:
        body = f"`{cell.text}`"
    else:
        body = cell.text
    return body.replace("|", r"\|")


def _render_markdown(
    headers: Sequence[_Cell],
    rows: Sequence[Sequence[_Cell]],
    style: str,
    caption: str | None,
) -> str:
    def line(cells: Sequence[str]) -> str:
        return "| " + " | ".join(cells) + " |"

    out = [] if caption is None else [caption, ""]
    out.append(line([_markdown_cell(h, style, True) for h in headers]))
    out.append(line([":---" if h.kind == "expr" else "---:" for h in headers]))
    out += [line([_markdown_cell(c, style, False) for c in row]) for row in rows]
    return "\n".join(out)


def _latex_cell(cell: _Cell, style: str, header: bool) -> str:
    if cell.kind == "index":
        return f"${cell.text}$" if header else cell.text
    if header or cell.kind == "number" or style == "latex":
        return f"${cell.latex}$"
    return rf"\texttt{{{_latex_escape(cell.text)}}}"


_LATEX_PREAMBLE = "\n".join(
    [
        r"\documentclass[11pt]{article}",
        r"\usepackage{amsmath}",
        r"\usepackage{amssymb}",
        r"\usepackage{booktabs}",
        r"\usepackage{longtable}",
        r"\usepackage[margin=2cm]{geometry}",
    ]
)


def _render_latex(
    headers: Sequence[_Cell],
    rows: Sequence[Sequence[_Cell]],
    degrees: Sequence[int],
    style: str,
    caption: str | None,
    label: str | None,
    longtable: bool,
    standalone: bool,
) -> str:
    columns = "".join("l" if h.kind == "expr" else "r" for h in headers)
    header = " & ".join(_latex_cell(h, style, True) for h in headers) + r" \\"
    grouped = sum(h.kind == "index" for h in headers) > 1  # an m column
    body: list[str] = []
    for i, row in enumerate(rows):
        if grouped and i > 0 and degrees[i] != degrees[i - 1]:
            body.append(r"\addlinespace")
        body.append(" & ".join(_latex_cell(c, style, False) for c in row) + r" \\")
    title = ""
    if caption is not None:
        title += rf"\caption{{{_latex_escape(caption)}}}"
    if label is not None:
        title += rf"\label{{{label}}}"
    if longtable:
        lines = [rf"\begin{{longtable}}{{{columns}}}"]
        if title:
            lines.append(title + r" \\")
        lines += [r"\toprule", header, r"\midrule", r"\endfirsthead"]
        lines += [r"\toprule", header, r"\midrule", r"\endhead"]
        lines += [r"\bottomrule", r"\endlastfoot"]
        lines += body
        lines.append(r"\end{longtable}")
    else:
        lines = [rf"\begin{{tabular}}{{{columns}}}", r"\toprule", header, r"\midrule"]
        lines += body
        lines += [r"\bottomrule", r"\end{tabular}"]
        if title:
            lines = [r"\begin{table}[htbp]", r"\centering", title, *lines, r"\end{table}"]
    if standalone:
        lines = [_LATEX_PREAMBLE, r"\begin{document}", *lines, r"\end{document}"]
    return "\n".join(lines)


def _html_cell(cell: _Cell, style: str, header: bool) -> str:
    tag, attributes = ("th", ' scope="col"') if header else ("td", "")
    if cell.kind == "index":
        body = html.escape(cell.text)
    elif style == "latex":
        body = html.escape(rf"\({cell.latex}\)")
    elif cell.kind == "expr" and not header:
        body = f"<code>{html.escape(cell.text)}</code>"
    else:
        body = html.escape(cell.text)
    return f"<{tag}{attributes}>{body}</{tag}>"


def _render_html(
    headers: Sequence[_Cell],
    rows: Sequence[Sequence[_Cell]],
    style: str,
    caption: str | None,
    label: str | None,
    standalone: bool,
) -> str:
    identifier = "" if label is None else f' id="{html.escape(label)}"'
    lines = [f'<table class="polyharmonics-table"{identifier}>']
    if caption is not None:
        lines.append(f"<caption>{html.escape(caption)}</caption>")
    lines += [
        "<thead>",
        "<tr>" + "".join(_html_cell(h, style, True) for h in headers) + "</tr>",
        "</thead>",
        "<tbody>",
    ]
    lines += [
        "<tr>" + "".join(_html_cell(c, style, False) for c in row) + "</tr>" for row in rows
    ]
    lines += ["</tbody>", "</table>"]
    if standalone:
        title = html.escape(caption if caption is not None else "polyharmonics table")
        lines = [
            "<!DOCTYPE html>",
            '<html lang="en">',
            "<head>",
            '<meta charset="utf-8">',
            f"<title>{title}</title>",
            "</head>",
            "<body>",
            *lines,
            "</body>",
            "</html>",
        ]
    return "\n".join(lines)


def _plain(cell: _Cell, style: str) -> str:
    return cell.latex if cell.kind != "index" and style == "latex" else cell.text


def _render_csv(
    headers: Sequence[_Cell], rows: Sequence[Sequence[_Cell]], style: str
) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow([_plain(h, style) for h in headers])
    writer.writerows([[_plain(c, style) for c in row] for row in rows])
    return buffer.getvalue().removesuffix("\n")


def _render_text(
    headers: Sequence[_Cell],
    rows: Sequence[Sequence[_Cell]],
    style: str,
    caption: str | None,
) -> str:
    table = [[_plain(h, style) for h in headers]]
    table += [[_plain(c, style) for c in row] for row in rows]
    widths = [max(len(row[j]) for row in table) for j in range(len(headers))]

    def line(cells: Sequence[str]) -> str:
        parts = [
            cell.ljust(width) if header.kind == "expr" else cell.rjust(width)
            for cell, width, header in zip(cells, widths, headers, strict=True)
        ]
        return "  ".join(parts).rstrip()

    out = [] if caption is None else [caption, ""]
    out.append(line(table[0]))
    out.append("  ".join("-" * width for width in widths))
    out += [line(row) for row in table[1:]]
    return "\n".join(out)


def _render(
    fmt: str,
    headers: Sequence[_Cell],
    rows: Sequence[Sequence[_Cell]],
    degrees: Sequence[int],
    style: str,
    caption: str | None,
    label: str | None,
    standalone: bool,
) -> str:
    if fmt == "markdown":
        return _render_markdown(headers, rows, style, caption)
    if fmt in ("latex", "longtable"):
        return _render_latex(
            headers, rows, degrees, style, caption, label, fmt == "longtable", standalone
        )
    if fmt == "html":
        return _render_html(headers, rows, style, caption, label, standalone)
    if fmt == "csv":
        return _render_csv(headers, rows, style)
    return _render_text(headers, rows, style, caption)


def _check_standalone(standalone: object, fmt: str) -> bool:
    standalone = _check_bool(standalone, "standalone")
    if standalone and fmt not in ("latex", "longtable", "html"):
        raise ValueError(
            "standalone only applies to the 'latex', 'longtable' and 'html' formats"
        )
    return standalone


def _caption_label(caption: object, label: object) -> tuple[str | None, str | None]:
    for value, name in ((caption, "caption"), (label, "label")):
        if value is not None and not isinstance(value, str):
            raise TypeError(f"{name} must be a string or None, got {value!r}")
    return caption, label  # type: ignore[return-value]


# ---------------------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------------------


def _expression_rows(
    spec: _Spec, n_max: int, simplify_: bool
) -> list[tuple[int, int, Expr]]:
    rows = []
    for n, m in _indices(spec, n_max):
        expr = _expression(spec, n, m)
        if simplify_:
            expr = simplify(expr)
        rows.append((n, m, expr))
    return rows


def expression_table(
    function: TableFunction,
    /,
    n_max: SupportsIndex,
    *,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm | None = None,
    negative_m: bool = True,
    simplify: bool = False,
    format: TableFormat = "markdown",
    style: TableStyle | None = None,
    unicode: bool = True,
    caption: str | None = None,
    label: str | None = None,
    standalone: bool = False,
) -> str:
    r"""Table of the symbolic expressions of a family of functions up to degree ``n_max``.

    One row per degree ``n = 0, ..., n_max`` for the Legendre polynomials, and one per
    pair ``(n, m)`` with ``-n <= m <= n`` for the other functions. The expressions are
    those returned by :func:`~polyharmonics.legendre`,
    :func:`~polyharmonics.associated_legendre`, :func:`~polyharmonics.spherical_harmonic`
    and :func:`~polyharmonics.real_spherical_harmonic` with the same options (already in
    a compact canonical form).

    Args:
        function: ``"legendre"``, ``"associated_legendre"``, ``"spherical_harmonic"`` or
            ``"real_spherical_harmonic"`` (hyphens are accepted too:
            ``"spherical-harmonic"``).
        n_max: Positional or keyword. The largest degree, ``>= 0``.
        polar: Write the Legendre functions in terms of θ (``x = cos θ``). Ignored for
            the spherical harmonics, which are always functions of ``(θ, φ)``.
        csphase: Include the Condon-Shortley phase ``(-1)^m`` (not for ``"legendre"``).
        normalization: One of :data:`~polyharmonics.conventions.Norm`, or None for the
            default of the function (``"unnormalized"`` for the associated Legendre
            functions, ``"orthonormal"`` for the spherical harmonics). Not for
            ``"legendre"``.
        negative_m: Include the negative orders (default); False lists ``m >= 0`` only.
        simplify: Pass every expression through :func:`sympy.simplify` (slower, and it
            may rewrite powers of sines and cosines as multiple angles).
        format: ``"markdown"`` (default), ``"latex"``, ``"longtable"``, ``"html"``,
            ``"csv"``, ``"text"`` or ``"json"`` (see :mod:`polyharmonics.tables`).
        style: ``"text"`` (sympy strings) or ``"latex"`` (formulas) for the cells; None
            (default) uses LaTeX in the LaTeX formats and text in the others. Ignored by
            ``"json"``, which stores both.
        unicode: Write θ and φ in the text cells and labels (default); False writes
            ``theta`` and ``phi``, so that the table is pure ASCII (JSON is always
            ASCII, with ``\u`` escapes).
        caption: A caption, as plain text in every format (``\caption`` in LaTeX,
            with the special characters such as ``%``, ``_`` and ``&`` escaped;
            ``<caption>`` in HTML, also escaped; a first line in Markdown and text; a
            key in JSON; ignored by CSV).
        label: A LaTeX ``\label`` (or the ``id`` of the HTML table).
        standalone: Return a complete LaTeX document (formats ``"latex"`` and
            ``"longtable"``) or HTML page (``"html"``).

    Returns:
        The table (without a final newline; :func:`write_table` adds one).

    Raises:
        ValueError: For an unknown function, format or style, a negative ``n_max``, or a
            normalization or ``csphase=True`` with ``"legendre"``.

    Examples:
        >>> from polyharmonics.tables import expression_table
        >>> print(expression_table("legendre", 2))
        | n | P_n(x) |
        | ---: | :--- |
        | 0 | `1` |
        | 1 | `x` |
        | 2 | `3*x**2/2 - 1/2` |
        >>> print(expression_table("spherical_harmonic", 1, negative_m=False,
        ...                        format="text"))
        n  m  Y_n^m(θ, φ)
        -  -  ------------------------------------
        0  0  1/(2*sqrt(pi))
        1  0  sqrt(3)*cos(θ)/(2*sqrt(pi))
        1  1  sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
        >>> print(expression_table("associated_legendre", 1, polar=True, format="latex"))
        \begin{tabular}{rrl}
        \toprule
        $n$ & $m$ & $P_{n}^{m}(\cos\theta)$ \\
        \midrule
        0 & 0 & $1$ \\
        \addlinespace
        1 & -1 & $- \frac{1}{2} \sin{\left(\theta \right)}$ \\
        1 & 0 & $\cos{\left(\theta \right)}$ \\
        1 & 1 & $\sin{\left(\theta \right)}$ \\
        \bottomrule
        \end{tabular}

        The CSV cells read back with :func:`sympy.parse_expr` and the library's symbols:

        >>> import csv
        >>> from sympy import parse_expr
        >>> from polyharmonics import spherical_harmonic
        >>> from polyharmonics.symbols import phi, th
        >>> rows = list(csv.reader(expression_table("spherical_harmonic", 2,
        ...                                         format="csv").splitlines()))
        >>> rows[0]
        ['n', 'm', 'Y_n^m(θ, φ)']
        >>> n, m, cell = rows[-1]
        >>> parse_expr(cell, {"θ": th, "φ": phi}) == spherical_harmonic(2, 2)
        True
    """
    spec = _spec(function, polar, csphase, normalization, negative_m)
    degree = as_degree(n_max)
    fmt = _check_format(format)
    cell_style = _check_style(style, fmt)
    unicode = _check_bool(unicode, "unicode")
    caption, label = _caption_label(caption, label)
    standalone = _check_standalone(standalone, fmt)
    entries = _expression_rows(spec, degree, _check_bool(simplify, "simplify"))
    if fmt == "json":
        data = _metadata(spec, degree, caption)
        records = []
        for n, m, expr in entries:
            record: dict[str, Any] = {"n": n}
            if spec.has_order:
                record["m"] = m
            record["expression"] = _expr_text(expr, unicode)
            record["latex"] = to_latex(expr, factor_constant=True)
            records.append(record)
        data["rows"] = records
        return _dump_json(data)
    text_label, latex_label = _function_labels(spec, unicode)
    headers = [_index_cell("n")]
    if spec.has_order:
        headers.append(_index_cell("m"))
    headers.append(_Cell(text_label, latex_label))
    rows = []
    for n, m, expr in entries:
        row = [_index_cell(n)]
        if spec.has_order:
            row.append(_index_cell(m))
        row.append(_Cell(_expr_text(expr, unicode), to_latex(expr, factor_constant=True)))
        rows.append(row)
    degrees = [n for n, _, _ in entries]
    return _render(fmt, headers, rows, degrees, cell_style, caption, label, standalone)


def _point_headers(spec: _Spec, points: list[Any]) -> list[_Cell]:
    """Headers of the value columns: the function at the point, e.g. ``P_n^m(0.5)``."""
    text_symbol, latex_symbol = _symbols(spec)
    cells = []
    for point in points:
        if spec.angular:
            (t_text, t_latex), (p_text, p_latex) = map(_point_parts, point)
            text, latex = f"{t_text}, {p_text}", f"{t_latex}, {p_latex}"
        else:
            text, latex = _point_parts(point)
            if spec.polar:
                text, latex = f"cos({text})", rf"\cos({latex})"
        cells.append(_Cell(f"{text_symbol}({text})", rf"{latex_symbol}({latex})", "number"))
    return cells


def _point_json(point: Any) -> Any:
    """JSON form of an evaluation point: a float (or pair) when possible, else a string."""
    if isinstance(point, tuple):
        return [_point_json(item) for item in point]
    if isinstance(point, numbers.Real) and not isinstance(point, bool):
        return _json_float(point)
    return str(point)


def _value_rows(
    spec: _Spec,
    n_max: int,
    points: list[Any],
    backend: Backend,
    dps: int | None,
) -> list[tuple[int, int, np.ndarray]]:
    indices = _indices(spec, n_max)
    if backend == "numpy":
        table = _all_values(spec, n_max, points)
        if table is not None:
            return [
                (n, m, table[n if not spec.has_order else lm_index(n, m)])
                for n, m in indices
            ]
    return [(n, m, _values(spec, n, m, points, backend, dps)) for n, m in indices]


def _float_points(values: Sequence[Any]) -> np.ndarray | None:
    """The values as a float64 array, or None if some value is not a real number.

    Booleans and strings, which ``float`` converts but the library functions reject,
    give None too, so that the per-(n, m) path raises its usual error.
    """
    if any(isinstance(value, (bool, np.bool_, str, bytes)) for value in values):
        return None
    try:
        return np.array([float(value) for value in values], dtype=np.float64)
    except (TypeError, ValueError):
        return None


def _all_values(spec: _Spec, n_max: int, points: list[Any]) -> np.ndarray | None:
    """Every row of the table in one sweep of the all-degree recurrences (numpy).

    Returns an array whose first axis is ``n`` (Legendre polynomials) or the packed
    index :func:`~polyharmonics.all_degrees.lm_index` ``(n, m)``, followed by the
    points; or None when the input needs the per-(n, m) functions instead (points that
    are not real numbers, a non-finite phi, or ``|x| > 1`` for the associated Legendre
    functions, which the single functions accept for ``m = 0`` and reject with their
    own message).
    """
    if spec.angular:
        theta = _float_points([point[0] for point in points])
        azimuth = _float_points([point[1] for point in points])
        if theta is None or azimuth is None or not np.isfinite(azimuth).all():
            return None  # e.g. S_0^0 is 1 at phi = inf, but the sweep gives NaN
        assert spec.normalization is not None
        return np.asarray(
            spherical_harmonic_all(
                n_max,
                theta,
                azimuth,
                real=spec.function == "real_spherical_harmonic",
                csphase=spec.csphase,
                normalization=spec.normalization,
            )
        )
    values = _float_points(points)
    if values is None:
        return None
    if spec.function == "legendre":
        return np.asarray(legendre_all(n_max, at=values, polar=spec.polar))
    assert spec.normalization is not None
    if not spec.polar and np.any(np.abs(values) > 1):
        return None
    return np.asarray(
        associated_legendre_all(
            n_max,
            at=values,
            polar=spec.polar,
            csphase=spec.csphase,
            normalization=spec.normalization,
        )
    )


def _check_evaluation(backend: object, dps: object) -> tuple[Backend, int | None]:
    checked = check_backend(backend)
    if dps is None:
        return checked, None
    if checked != "mpmath":
        raise ValueError("dps only applies to backend='mpmath'")
    digits = as_int(dps, "dps")
    if digits < 1:
        raise ValueError(f"dps must be a positive integer, got {digits}")
    return checked, digits


def value_table(
    function: TableFunction,
    /,
    n_max: SupportsIndex,
    *,
    at: Any,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm | None = None,
    negative_m: bool = True,
    backend: Backend = "numpy",
    dps: int | None = None,
    digits: int = 10,
    format: TableFormat = "markdown",
    style: TableStyle | None = None,
    unicode: bool = True,
    caption: str | None = None,
    label: str | None = None,
    standalone: bool = False,
) -> str:
    r"""Table of the numeric values of a family of functions at some points.

    The rows are those of :func:`expression_table` and there is one column per point.
    The values come from the numeric path of the library functions (stable recurrences,
    accurate at any degree), not from the expanded expressions. With the numpy backend
    every row comes from a single sweep of :mod:`polyharmonics.all_degrees`, so large
    tables are fast (``n_max = 200`` in well under a second).

    Args:
        function: As in :func:`expression_table`.
        n_max: Positional or keyword. The largest degree, ``>= 0``.
        at: The points. For ``"legendre"`` and ``"associated_legendre"``, a number or a
            1-D sequence of numbers (``x``, or θ in radians with ``polar=True``). For the
            spherical harmonics, a pair ``(θ, φ)`` or a sequence of such pairs (not
            separate θ and φ arrays: use ``list(zip(theta, phi))``; note that
            ``([t1, t2], [p1, p2])`` is read as the two pairs ``(t1, t2)`` and
            ``(p1, p2)``).
        polar, csphase, normalization, negative_m: As in :func:`expression_table`.
        backend: ``"numpy"`` (default), ``"mpmath"`` or ``"sympy"`` (exact values, which
            need exact points such as ``sympy.pi/3``).
        dps: Decimal digits of the ``"mpmath"`` backend.
        digits: Significant digits of the numbers written (``17`` round-trips a
            float).
        format, style, unicode, caption, label, standalone: As in
            :func:`expression_table`. In JSON, numpy values are numbers (complex ones
            ``[re, im]``; NaN and infinities the strings ``"nan"``, ``"inf"`` and
            ``"-inf"``) and mpmath or sympy values strings.

    Returns:
        The table (without a final newline; :func:`write_table` adds one).

    Examples:
        >>> from polyharmonics.tables import value_table
        >>> print(value_table("legendre", 3, at=[0.0, 0.5], format="text"))
        n  P_n(0.0)  P_n(0.5)
        -  --------  --------
        0         1         1
        1         0       0.5
        2      -0.5    -0.125
        3         0   -0.4375
        >>> print(value_table("spherical_harmonic", 1, at=[(0.5, 0.0), (1.0, 0.5)],
        ...                   digits=6, negative_m=False))
        | n | m | Y_n^m(0.5, 0.0) | Y_n^m(1.0, 0.5) |
        | ---: | ---: | ---: | ---: |
        | 0 | 0 | 0.282095+0j | 0.282095+0j |
        | 1 | 0 | 0.428789+0j | 0.263993+0j |
        | 1 | 1 | 0.165639+0j | 0.255134+0.13938j |
    """
    spec = _spec(function, polar, csphase, normalization, negative_m)
    degree = as_degree(n_max)
    points = _points(spec, at)
    checked_backend, checked_dps = _check_evaluation(backend, dps)
    places = as_int(digits, "digits")
    if places < 1:
        raise ValueError(f"digits must be a positive integer, got {places}")
    fmt = _check_format(format)
    cell_style = _check_style(style, fmt)
    unicode = _check_bool(unicode, "unicode")
    caption, label = _caption_label(caption, label)
    standalone = _check_standalone(standalone, fmt)
    entries = _value_rows(spec, degree, points, checked_backend, checked_dps)
    point_cells = _point_headers(spec, points)
    if fmt == "json":
        data = _metadata(spec, degree, caption)
        data["points"] = [_point_json(point) for point in points]
        records = []
        for n, m, values in entries:
            record: dict[str, Any] = {"n": n}
            if spec.has_order:
                record["m"] = m
            record["values"] = [_value_cell(v, places)[1] for v in values]
            records.append(record)
        data["rows"] = records
        return _dump_json(data)
    headers = [_index_cell("n")]
    if spec.has_order:
        headers.append(_index_cell("m"))
    headers += point_cells
    rows = []
    for n, m, values in entries:
        row = [_index_cell(n)]
        if spec.has_order:
            row.append(_index_cell(m))
        row += [_value_cell(v, places)[0] for v in values]
        rows.append(row)
    degrees = [n for n, _, _ in entries]
    return _render(fmt, headers, rows, degrees, cell_style, caption, label, standalone)


def write_table(
    path: str | PathLike[str],
    function: TableFunction,
    /,
    n_max: SupportsIndex,
    *,
    at: Any = None,
    format: TableFormat | None = None,
    **options: Any,
) -> Path:
    """Write a table to ``path`` (UTF-8, ``\n`` line endings).

    Without ``at`` it is the :func:`expression_table`, with ``at`` the
    :func:`value_table`. The format is inferred from the extension of ``path``
    (``.md``/``.markdown``, ``.tex``/``.latex``, ``.html``/``.htm``, ``.csv``, ``.txt``,
    ``.json``) unless ``format`` is given (e.g. ``"longtable"`` for a ``.tex`` file).

    Args:
        path: The file to write (overwritten if it exists).
        function: As in :func:`expression_table`.
        n_max: Positional or keyword. The largest degree.
        at: Evaluation points, as in :func:`value_table`, or None for the expressions.
        format: The format; None infers it from the extension.
        **options: Other keyword arguments of :func:`expression_table` or
            :func:`value_table`.

    Returns:
        The path written.

    Raises:
        ValueError: If ``format`` is None and the extension is not recognized.

    Examples:
        >>> import tempfile, pathlib
        >>> from polyharmonics.tables import write_table
        >>> with tempfile.TemporaryDirectory() as folder:
        ...     path = write_table(pathlib.Path(folder) / "p.csv", "legendre", 1)
        ...     print(path.read_text(encoding="utf-8"), end="")
        n,P_n(x)
        0,1
        1,x
    """
    target = Path(path)
    if format is None:
        suffix = target.suffix.lower()
        if suffix not in _EXTENSIONS:
            raise ValueError(
                f"cannot infer the table format from the extension {suffix!r} of "
                f"{str(target)!r}; pass format=... (one of {', '.join(_FORMATS)})"
            )
        fmt = _EXTENSIONS[suffix]
    else:
        fmt = _check_format(format)
    if at is None:
        text = expression_table(function, n_max, format=fmt, **options)  # type: ignore[arg-type]
    else:
        text = value_table(function, n_max, at=at, format=fmt, **options)  # type: ignore[arg-type]
    target.write_text(text + "\n", encoding="utf-8", newline="\n")
    return target


def _pandas() -> Any:
    try:
        return importlib.import_module("pandas")
    except ImportError:
        raise ImportError(
            'the DataFrame output needs pandas: pip install "polyharmonics[pandas]"'
        ) from None


def expression_dataframe(
    function: TableFunction,
    /,
    n_max: SupportsIndex,
    *,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm | None = None,
    negative_m: bool = True,
    simplify: bool = False,
) -> Any:
    """The rows of :func:`expression_table` as a :class:`pandas.DataFrame` (needs pandas).

    Columns ``n``, ``m`` (not for ``"legendre"``), ``expression`` (the sympy
    expressions) and ``latex`` (their LaTeX).

    Args:
        function, n_max, polar, csphase, normalization, negative_m, simplify: As in
            :func:`expression_table`.

    Examples:
        >>> from polyharmonics.tables import expression_dataframe
        >>> frame = expression_dataframe("associated_legendre", 1)  # doctest: +SKIP
        >>> frame[["n", "m", "expression"]]  # doctest: +SKIP
           n  m          expression
        0  0  0                   1
        1  1 -1  -sqrt(1 - x**2)/2
        2  1  0                   x
        3  1  1      sqrt(1 - x**2)
    """
    pandas = _pandas()
    spec = _spec(function, polar, csphase, normalization, negative_m)
    entries = _expression_rows(spec, as_degree(n_max), _check_bool(simplify, "simplify"))
    columns: dict[str, list[Any]] = {"n": [n for n, _, _ in entries]}
    if spec.has_order:
        columns["m"] = [m for _, m, _ in entries]
    columns["expression"] = [expr for _, _, expr in entries]
    columns["latex"] = [to_latex(expr, factor_constant=True) for _, _, expr in entries]
    frame = pandas.DataFrame(columns)
    frame.attrs.update(_metadata(spec, as_degree(n_max), None))
    return frame


def value_dataframe(
    function: TableFunction,
    /,
    n_max: SupportsIndex,
    *,
    at: Any,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm | None = None,
    negative_m: bool = True,
    backend: Backend = "numpy",
    dps: int | None = None,
) -> Any:
    """The rows of :func:`value_table` as a :class:`pandas.DataFrame` (needs pandas).

    Columns ``n``, ``m`` (not for ``"legendre"``) and one column per point, named like
    the headers of :func:`value_table` (``P_n^m(0.5)``, ``Y_n^m(0.3, 0.5)``...), with
    the values unrounded (floats or complex numbers with the numpy backend).

    Args:
        function, n_max, at, polar, csphase, normalization, negative_m, backend, dps: As
            in :func:`value_table`.

    Examples:
        >>> from polyharmonics.tables import value_dataframe
        >>> value_dataframe("legendre", 2, at=[0.5, 1.0])  # doctest: +SKIP
           n  P_n(0.5)  P_n(1.0)
        0  0     1.000       1.0
        1  1     0.500       1.0
        2  2    -0.125       1.0
    """
    pandas = _pandas()
    spec = _spec(function, polar, csphase, normalization, negative_m)
    degree = as_degree(n_max)
    points = _points(spec, at)
    checked_backend, checked_dps = _check_evaluation(backend, dps)
    entries = _value_rows(spec, degree, points, checked_backend, checked_dps)
    names = ["n"]
    columns: list[Any] = [[n for n, _, _ in entries]]
    if spec.has_order:
        names.append("m")
        columns.append([m for _, m, _ in entries])
    for j, cell in enumerate(_point_headers(spec, points)):
        column = [values[j] for _, _, values in entries]
        names.append(cell.text)
        columns.append(np.asarray(column) if checked_backend == "numpy" else column)
    # Built by position, then named: a repeated point keeps its own column (with the
    # same name, as in value_table) instead of overwriting the previous one.
    frame = pandas.DataFrame(dict(enumerate(columns)))
    frame.columns = names
    frame.attrs.update(_metadata(spec, degree, None))
    return frame
