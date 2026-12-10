"""Output formats shared by the commands: text, JSON, CSV and LaTeX.

* ``text`` (default): pretty-printed expressions, ``name(point) = value`` lines.
* ``json``: an ASCII-only list of records (``ensure_ascii``). Complex numbers are
  objects ``{"re": ..., "im": ...}``; non-finite floats are the strings ``"nan"``,
  ``"inf"`` and ``"-inf"``; mpmath numbers are strings with all their digits.
* ``csv``: one row per record with a header line. Complex numbers are written like
  Python's ``complex`` without parentheses (``0.5-1.25j``), which ``complex()`` and
  ``numpy.loadtxt(dtype=complex)`` read back.
* ``latex``: ``name = expression`` lines with ``\\theta`` and ``\\varphi``.

numpy and sympy are imported inside the functions (the module is imported by the
command line entry point).
"""

from __future__ import annotations

import csv
import io
import json
import math
import textwrap
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from enum import StrEnum
from typing import Annotated, Any

import typer

from ._common import Color, console, print_result, unicode_output


class OutputFormat(StrEnum):
    """Values accepted by ``--format``."""

    text = "text"
    json = "json"
    csv = "csv"
    latex = "latex"


FormatOption = Annotated[
    OutputFormat,
    typer.Option(
        "--format",
        case_sensitive=False,
        help="Output format: text, json (ASCII, complex numbers as {re, im}), csv or "
        "latex.",
    ),
]
DigitsOption = Annotated[
    int | None,
    typer.Option(
        "--digits",
        min=1,
        max=1000,
        help="Significant digits of the printed numbers (default: all the digits of "
        "the result).",
        show_default=False,
    ),
]
QuietOption = Annotated[
    bool,
    typer.Option(
        "--quiet",
        "-q",
        help="Print only the values (text format) and no progress messages.",
    ),
]


# Numbers.


def _is_mpmath(value: Any) -> bool:
    return type(value).__module__.startswith("mpmath")


def _is_sympy(value: Any) -> bool:
    return type(value).__module__.startswith("sympy")


def to_python(value: Any) -> Any:
    """numpy scalars -> int, float or complex (mpmath and sympy numbers are kept)."""
    if isinstance(value, bool | int | float | complex) or _is_mpmath(value):
        return value
    if hasattr(value, "dtype") and getattr(value, "shape", None) == ():
        return value.item()
    return value


def _float_text(value: float, digits: int | None) -> str:
    if digits is None or not math.isfinite(value):
        return str(value)
    return f"{value:.{digits}g}"


def format_number(value: Any, digits: int | None = None) -> str:
    """A number as text: ``repr``-like by default, or with ``digits`` significant digits."""
    value = to_python(value)
    if _is_mpmath(value):
        import mpmath

        if digits is None:
            digits = max(mpmath.mp.dps, 15)
        return str(mpmath.nstr(value, digits))
    if _is_sympy(value):  # exact: printed as is, or evaluated to `digits` digits
        if digits is not None and getattr(value, "is_number", False):
            return str(value.evalf(digits))
        return str(value)
    if isinstance(value, bool | int):
        return str(value)
    if isinstance(value, float):
        return _float_text(value, digits)
    if isinstance(value, complex):
        if digits is None:
            return str(value)
        re = _float_text(value.real, digits)
        im = _float_text(abs(value.imag), digits)
        sign = "-" if math.copysign(1.0, value.imag) < 0 else "+"
        return f"({re}{sign}{im}j)"
    return str(value)


def csv_number(value: Any, digits: int | None = None) -> str:
    text = format_number(value, digits)
    if text.startswith("(") and text.endswith(")"):
        text = text[1:-1]
    return text


def _json_float(value: float, digits: int | None) -> Any:
    if not math.isfinite(value):
        return str(value)  # 'nan', 'inf', '-inf': JSON has no such numbers
    if digits is not None:
        return float(f"{value:.{digits}g}")
    return value


def json_value(value: Any, digits: int | None = None) -> Any:
    """A JSON-compatible form of a number (see the module docstring)."""
    value = to_python(value)
    if _is_mpmath(value):
        import mpmath

        if isinstance(value, mpmath.mpc):
            return {
                "re": format_number(value.real, digits),
                "im": format_number(value.imag, digits),
            }
        return format_number(value, digits)
    if _is_sympy(value):
        return format_number(value, digits)
    if isinstance(value, bool | int):
        return value
    if isinstance(value, float):
        return _json_float(value, digits)
    if isinstance(value, complex):
        return {
            "re": _json_float(value.real, digits),
            "im": _json_float(value.imag, digits),
        }
    if isinstance(value, Mapping):
        return {str(k): json_value(v, digits) for k, v in value.items()}
    if isinstance(value, list | tuple):
        return [json_value(v, digits) for v in value]
    if hasattr(value, "tolist"):
        return json_value(value.tolist(), digits)
    return str(value)


def dump_json(data: Any) -> str:
    return json.dumps(data, ensure_ascii=True, indent=2)


def dump_csv(header: Sequence[str], rows: Iterable[Sequence[Any]]) -> str:
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    for row in rows:
        writer.writerow(row)
    return buffer.getvalue()


def print_plain(text: str) -> None:
    """Print machine-readable output verbatim (no style, no wrapping)."""
    console.print(text, markup=False, highlight=False, soft_wrap=True, end="")
    if not text.endswith("\n"):
        console.print()


# Expressions.


def latex(expr: Any) -> str:
    """``sympy.latex`` with θ and φ written as ``\\theta`` and ``\\varphi``."""
    from sympy import latex as sympy_latex

    from polyharmonics.symbols import phi, th

    return sympy_latex(expr, symbol_names={th: r"\theta", phi: r"\varphi"})


def pretty(expr: Any) -> str:
    from sympy import pretty as sympy_pretty

    return sympy_pretty(expr, use_unicode=unicode_output())


def expr_text(expr: Any) -> str:
    """One-line text of an expression (``str``), used by JSON and CSV."""
    return str(expr)


# Records.


@dataclass
class Entry:
    """One result to print.

    Attributes:
        name: Text name, e.g. ``P₂¹`` (Unicode or ASCII as the console allows).
        latex_name: LaTeX name, e.g. ``P_{2}^{1}``.
        args: Text of the arguments, e.g. ``x`` or ``0.5`` (without parentheses).
        latex_args: LaTeX of the arguments.
        fields: Columns of the JSON and CSV records, e.g. ``{"n": 2, "m": 1}``.
        value: A sympy expression, a number, or a tuple ``(f, f', ...)``.
    """

    name: str
    latex_name: str
    args: str
    latex_args: str
    fields: dict[str, Any] = field(default_factory=dict)
    value: Any = None

    @property
    def label(self) -> str:
        return f"{self.name}({self.args})" if self.args else self.name

    @property
    def latex_label(self) -> str:
        return (
            f"{self.latex_name}({self.latex_args})"
            if self.latex_args
            else (self.latex_name)
        )


def _derivatives(value: Any) -> list[Any]:
    return list(value) if isinstance(value, tuple) else [value]


def _prime(k: int) -> str:
    return "'" * k


def _value_columns(entries: Sequence[Entry]) -> list[str]:
    count = max((len(_derivatives(e.value)) for e in entries), default=1)
    return ["value"] + [f"d{k}" for k in range(1, count)]


def emit(
    entries: Sequence[Entry],
    fmt: OutputFormat,
    *,
    symbolic: bool,
    color: Color | None = None,
    digits: int | None = None,
    quiet: bool = False,
) -> None:
    """Print the entries in the requested format.

    Symbolic entries hold sympy expressions; numeric ones hold numbers. A tuple value
    ``(f, f', f'')`` (``--diff``) prints one line or column per derivative.
    """
    if fmt is OutputFormat.json:
        records = []
        for entry in entries:
            record: dict[str, Any] = {k: json_value(v) for k, v in entry.fields.items()}
            parts = _derivatives(entry.value)
            for column, part in zip(_value_columns([entry]), parts, strict=True):
                key = "expr" if symbolic and column == "value" else column
                if symbolic:
                    record[key] = expr_text(part)
                    record["latex" if column == "value" else f"{column}_latex"] = latex(
                        part
                    )
                else:
                    record[key] = json_value(part, digits)
            records.append(record)
        print_plain(dump_json(records))
        return
    if fmt is OutputFormat.csv:
        keys: list[str] = []
        for entry in entries:
            keys.extend(k for k in entry.fields if k not in keys)
        columns = _value_columns(entries)
        if symbolic:
            columns = ["expr"] + columns[1:]
        rows = []
        for entry in entries:
            parts = _derivatives(entry.value)
            cells = [expr_text(p) if symbolic else csv_number(p, digits) for p in parts]
            cells += [""] * (len(columns) - len(cells))
            rows.append([_csv_cell(entry.fields.get(k, "")) for k in keys] + cells)
        print_plain(dump_csv(keys + columns, rows))
        return
    for entry in entries:
        parts = _derivatives(entry.value)
        for k, part in enumerate(parts):
            if fmt is OutputFormat.latex:
                name = entry.latex_name + _prime(k)
                label = f"{name}({entry.latex_args})" if entry.latex_args else name
                text = latex(part) if symbolic else format_number(part, digits)
                print_result(f"{label} = {text}", color)
                continue
            name = entry.name + _prime(k)
            label = f"{name}({entry.args})" if entry.args else name
            if symbolic:
                print_result(f"{label} =", color)
                print_result(textwrap.indent(pretty(part), "  "), color)
                console.print()
            elif quiet:
                print_result(format_number(part, digits), color)
            else:
                print_result(f"{label} = {format_number(part, digits)}", color)


def _csv_cell(value: Any) -> str:
    if isinstance(value, float | complex) or _is_mpmath(value):
        return csv_number(value)
    return str(value)
