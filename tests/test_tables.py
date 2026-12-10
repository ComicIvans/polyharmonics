"""Tests of polyharmonics.tables (expression and value tables in several formats).

The expression cells are parsed back with sympy and compared with the library
functions and with independent references (closed forms of the low-degree harmonics,
scipy); the value cells are compared with scipy and mpmath. Every format is checked for
well-formedness with the standard parsers (csv, json, html.parser).
"""

from __future__ import annotations

import csv
import json
import math
import re
from html.parser import HTMLParser

import mpmath
import numpy as np
import pytest
from sympy import I, Rational, cos, exp, lambdify, parse_expr, pi, simplify, sin, sqrt

from polyharmonics import (
    associated_legendre,
    legendre,
    real_spherical_harmonic,
    spherical_harmonic,
)
from polyharmonics.export import to_latex
from polyharmonics.symbols import phi, th, x
from polyharmonics.tables import (
    expression_dataframe,
    expression_table,
    value_dataframe,
    value_table,
    write_table,
)

FUNCTIONS = [
    "legendre",
    "associated_legendre",
    "spherical_harmonic",
    "real_spherical_harmonic",
]
FORMATS = ["markdown", "latex", "longtable", "html", "csv", "text", "json"]
LOCALS = {"x": x, "θ": th, "φ": phi, "theta": th, "phi": phi}


def _parse(cell: str):
    return parse_expr(cell, local_dict=dict(LOCALS))


def _library(function: str, n: int, m: int, **options):
    if function == "legendre":
        return legendre(n, polar=options.get("polar", False))
    if function == "associated_legendre":
        return associated_legendre(n, m, **options)
    options.pop("polar", None)
    if function == "spherical_harmonic":
        return spherical_harmonic(n, m, **options)
    return real_spherical_harmonic(n, m, **options)


def _csv_rows(text: str) -> list[list[str]]:
    return list(csv.reader(text.splitlines()))


def _same(a, b) -> bool:
    return simplify(a - b) == 0


# ---------------------------------------------------------------------------------------
# Expression tables: contents
# ---------------------------------------------------------------------------------------


@pytest.mark.parametrize("function", FUNCTIONS)
def test_csv_cells_parse_back_to_the_library_expressions(function):
    rows = _csv_rows(expression_table(function, 3, format="csv"))
    header, body = rows[0], rows[1:]
    has_m = function != "legendre"
    assert header[: 1 + has_m] == (["n", "m"] if has_m else ["n"])
    expected = [(n, m) for n in range(4) for m in (range(-n, n + 1) if has_m else [0])]
    assert len(body) == len(expected)
    for row, (n, m) in zip(body, expected, strict=True):
        assert int(row[0]) == n
        if has_m:
            assert int(row[1]) == m
        assert _same(_parse(row[-1]), _library(function, n, m))


@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("normalization", ["unnormalized", "orthonormal", "4pi", "schmidt"])
def test_conventions_are_passed_to_the_library(csphase, normalization):
    for function in FUNCTIONS[1:]:
        table = expression_table(
            function, 2, csphase=csphase, normalization=normalization, format="csv"
        )
        for row in _csv_rows(table)[1:]:
            n, m = int(row[0]), int(row[1])
            options = {"csphase": csphase, "normalization": normalization}
            assert _same(_parse(row[2]), _library(function, n, m, **options))


def test_polar_legendre_tables():
    rows = _csv_rows(expression_table("legendre", 3, polar=True, format="csv"))
    assert rows[0] == ["n", "P_n(cos θ)"]
    for n, row in enumerate(rows[1:]):
        assert _same(_parse(row[1]), legendre(n, polar=True))
    rows = _csv_rows(expression_table("associated_legendre", 2, polar=True, format="csv"))
    for row in rows[1:]:
        n, m = int(row[0]), int(row[1])
        assert _same(_parse(row[2]), associated_legendre(n, m, polar=True))


def test_independent_closed_forms():
    """Low-degree entries against textbook formulas (no Condon-Shortley phase)."""
    legendre_rows = _csv_rows(expression_table("legendre", 3, format="csv"))[1:]
    assert _same(_parse(legendre_rows[2][1]), (3 * x**2 - 1) / 2)
    assert _same(_parse(legendre_rows[3][1]), (5 * x**3 - 3 * x) / 2)

    assoc = {
        (int(r[0]), int(r[1])): _parse(r[2])
        for r in _csv_rows(expression_table("associated_legendre", 2, format="csv"))[1:]
    }
    assert _same(assoc[2, 1], 3 * x * sqrt(1 - x**2))
    assert _same(assoc[2, 2], 3 * (1 - x**2))
    assert _same(assoc[2, -1], -x * sqrt(1 - x**2) / 2)  # (-1)^m (n-m)!/(n+m)! P_n^m

    ylm = {
        (int(r[0]), int(r[1])): _parse(r[2])
        for r in _csv_rows(expression_table("spherical_harmonic", 2, format="csv"))[1:]
    }
    assert _same(ylm[0, 0], 1 / (2 * sqrt(pi)))
    assert _same(ylm[1, 1], sqrt(Rational(3, 8) / pi) * sin(th) * exp(I * phi))
    assert _same(ylm[1, -1], -sqrt(Rational(3, 8) / pi) * sin(th) * exp(-I * phi))
    assert _same(ylm[2, 2], sqrt(Rational(15, 32) / pi) * sin(th) ** 2 * exp(2 * I * phi))

    real = {
        (int(r[0]), int(r[1])): _parse(r[2])
        for r in _csv_rows(expression_table("real_spherical_harmonic", 1, format="csv"))[1:]
    }
    assert _same(real[1, -1], sqrt(3 / (4 * pi)) * sin(th) * sin(phi))
    assert _same(real[1, 1], sqrt(3 / (4 * pi)) * sin(th) * cos(phi))

    with_phase = _csv_rows(
        expression_table("spherical_harmonic", 1, csphase=True, format="csv")
    )
    assert _same(_parse(with_phase[-1][2]), -ylm[1, 1])


def test_expression_cells_agree_with_scipy():
    special = pytest.importorskip("scipy.special")
    rng = np.random.default_rng(0)
    theta = rng.uniform(0.1, 3.0, 5)
    azimuth = rng.uniform(0.0, 6.2, 5)
    rows = _csv_rows(expression_table("spherical_harmonic", 3, format="csv"))[1:]
    for row in rows:
        n, m = int(row[0]), int(row[1])
        f = lambdify((th, phi), _parse(row[2]), "numpy")
        reference = (-1) ** m * special.sph_harm_y(n, m, theta, azimuth)
        np.testing.assert_allclose(f(theta, azimuth), reference, rtol=1e-12, atol=1e-14)
    xs = rng.uniform(-0.95, 0.95, 5)
    for row in _csv_rows(expression_table("associated_legendre", 3, format="csv"))[1:]:
        n, m = int(row[0]), int(row[1])
        f = lambdify(x, _parse(row[2]), "numpy")
        reference = (-1) ** m * special.lpmv(m, n, xs)
        np.testing.assert_allclose(f(xs), reference, rtol=1e-12, atol=1e-14)


def test_negative_m_and_row_counts():
    for n_max in range(4):
        rows = _csv_rows(expression_table("spherical_harmonic", n_max, format="csv"))
        assert len(rows) - 1 == (n_max + 1) ** 2
        rows = _csv_rows(
            expression_table("spherical_harmonic", n_max, negative_m=False, format="csv")
        )
        assert len(rows) - 1 == (n_max + 1) * (n_max + 2) // 2
        assert all(int(r[1]) >= 0 for r in rows[1:])
        rows = _csv_rows(expression_table("legendre", n_max, format="csv"))
        assert len(rows) - 1 == n_max + 1


def test_hyphenated_function_names():
    assert expression_table("spherical-harmonic", 1) == expression_table(
        "spherical_harmonic", 1
    )


def test_simplify_option_keeps_the_values():
    plain = _csv_rows(expression_table("spherical_harmonic", 2, format="csv"))
    simplified = _csv_rows(
        expression_table("spherical_harmonic", 2, simplify=True, format="csv")
    )
    for a, b in zip(plain[1:], simplified[1:], strict=True):
        assert a[:2] == b[:2]
        assert _same(_parse(a[2]), _parse(b[2]))


def test_ascii_output():
    for fmt in FORMATS:
        text = expression_table("spherical_harmonic", 2, format=fmt, unicode=False)
        assert text.isascii(), fmt
    rows = _csv_rows(expression_table("spherical_harmonic", 2, format="csv", unicode=False))
    assert rows[0][2] == "Y_n^m(theta, phi)"
    for row in rows[1:]:
        assert _same(_parse(row[2]), spherical_harmonic(int(row[0]), int(row[1])))


def test_text_format_parses_back():
    lines = expression_table("associated_legendre", 2, format="text").splitlines()
    assert lines[0].split()[:2] == ["n", "m"]
    assert set(lines[1].replace(" ", "")) == {"-"}
    for line in lines[2:]:
        n, m, cell = line.split(maxsplit=2)
        assert _same(_parse(cell), associated_legendre(int(n), int(m)))


def test_latex_cells_and_labels():
    table = expression_table("spherical_harmonic", 2, format="latex")
    rows = [line for line in table.splitlines() if re.match(r"^-?\d+ & ", line)]
    assert len(rows) == 9
    for line in rows:
        n, m, cell = (part.strip() for part in line.removesuffix(r"\\").split(" & "))
        expected = to_latex(spherical_harmonic(int(n), int(m)), factor_constant=True)
        assert cell == f"${expected}$"
    assert r"$Y_{n}^{m}(\theta, \varphi)$" in table
    assert "θ" not in table and "φ" not in table  # pdflatex-safe
    normalized = expression_table(
        "associated_legendre", 1, normalization="orthonormal", format="latex"
    )
    assert r"\bar{P}_{n}^{m}(x)" in normalized
    assert r"S_{n}^{m}" in expression_table("real_spherical_harmonic", 1, format="latex")
    text_style = expression_table("legendre", 2, format="latex", style="text")
    assert r"\texttt{3*x**2/2 - 1/2}" in text_style


# ---------------------------------------------------------------------------------------
# Well-formedness of every format
# ---------------------------------------------------------------------------------------


def _unescaped_pipes(line: str) -> int:
    return len(re.findall(r"(?<!\\)\|", line))


@pytest.mark.parametrize("style", ["text", "latex"])
@pytest.mark.parametrize("function", FUNCTIONS)
def test_markdown_is_well_formed(function, style):
    table = expression_table(function, 3, format="markdown", style=style)
    lines = table.splitlines()
    columns = 2 if function == "legendre" else 3
    assert all(_unescaped_pipes(line) == columns + 1 for line in lines)
    assert re.fullmatch(r"\|( (---:|:---) \|)+", lines[1])
    assert len(lines) == 2 + (4 if function == "legendre" else 16)
    if style == "text":
        cells = [line.split(" | ")[-1].removesuffix(" |") for line in lines[2:]]
        assert all(c.startswith("`") and c.endswith("`") for c in cells)
        first = lines[-1].split(" | ")
        n, m = int(first[0].strip("| ")), int(first[1]) if columns == 3 else 0
        cell = first[-1].removesuffix(" |").strip("`")
        assert _same(_parse(cell), _library(function, n, m))


def test_markdown_escapes_pipes():
    # Abs(...) is printed with pipes in LaTeX: \left|x\right|.
    from polyharmonics.tables import _Cell, _markdown_cell

    assert _markdown_cell(_Cell("Abs(x)", r"\left|x\right|"), "latex", False) == (
        r"$\left\|x\right\|$"
    )


def _check_latex_balanced(source: str) -> None:
    begins = re.findall(r"\\begin\{(\w+)\}", source)
    ends = re.findall(r"\\end\{(\w+)\}", source)
    assert sorted(begins) == sorted(ends)
    stack = []
    for match in re.finditer(r"\\(begin|end)\{(\w+)\}", source):
        if match.group(1) == "begin":
            stack.append(match.group(2))
        else:
            assert stack.pop() == match.group(2)
    assert not stack
    depth = 0
    for char in re.sub(r"\\[{}]", "", source):
        depth += {"{": 1, "}": -1}.get(char, 0)
        assert depth >= 0
    assert depth == 0


@pytest.mark.parametrize("fmt", ["latex", "longtable"])
@pytest.mark.parametrize("function", FUNCTIONS)
def test_latex_is_well_formed(function, fmt):
    for options in ({}, {"caption": "Table", "label": "tab:x"}, {"standalone": True}):
        source = expression_table(function, 3, format=fmt, **options)
        _check_latex_balanced(source)
        columns = 2 if function == "legendre" else 3
        rows = [line for line in source.splitlines() if line.endswith(r"\\")]
        for line in rows:
            if line.startswith(r"\caption"):
                continue
            assert len(re.findall(r"(?<!\\)&", line)) == columns - 1
        if fmt == "longtable":
            assert r"\endfirsthead" in source and r"\endhead" in source
        if "caption" in options:
            assert r"\caption{Table}\label{tab:x}" in source
        if options.get("standalone"):
            assert source.startswith(r"\documentclass")
            assert r"\usepackage{booktabs}" in source
            assert source.rstrip().endswith(r"\end{document}")


class _TableParser(HTMLParser):
    VOID = {"meta"}

    def __init__(self) -> None:
        super().__init__()
        self.stack: list[str] = []
        self.rows: list[list[str]] = []
        self.cell: list[str] | None = None
        self.code_cells = 0
        self.caption = ""
        self._in_caption = False

    def handle_starttag(self, tag, attrs):
        if tag not in self.VOID:
            self.stack.append(tag)
        if tag == "tr":
            self.rows.append([])
        elif tag in ("td", "th"):
            self.cell = []
        elif tag == "code":
            self.code_cells += 1
        elif tag == "caption":
            self._in_caption = True

    def handle_endtag(self, tag):
        assert self.stack.pop() == tag
        if tag in ("td", "th"):
            assert self.cell is not None
            self.rows[-1].append("".join(self.cell))
            self.cell = None
        elif tag == "caption":
            self._in_caption = False

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)
        elif self._in_caption:
            self.caption += data


@pytest.mark.parametrize("function", FUNCTIONS)
def test_html_is_well_formed(function):
    source = expression_table(
        function, 3, format="html", caption="P & Y <table>", label="t"
    )
    parser = _TableParser()
    parser.feed(source)
    parser.close()
    assert not parser.stack
    assert parser.caption == "P & Y <table>"
    columns = 2 if function == "legendre" else 3
    assert all(len(row) == columns for row in parser.rows)
    assert len(parser.rows) == 1 + (4 if function == "legendre" else 16)
    assert parser.code_cells == len(parser.rows) - 1
    for row in parser.rows[1:]:
        n, m = int(row[0]), (int(row[1]) if columns == 3 else 0)
        assert _same(_parse(row[-1]), _library(function, n, m))
    assert 'id="t"' in source


def test_html_standalone_and_latex_style():
    source = expression_table("spherical_harmonic", 1, format="html", standalone=True)
    assert source.startswith("<!DOCTYPE html>")
    assert '<meta charset="utf-8">' in source
    parser = _TableParser()
    parser.feed(source)
    assert not parser.stack
    math = expression_table("spherical_harmonic", 1, format="html", style="latex")
    parser = _TableParser()
    parser.feed(math)
    cells = [row[-1] for row in parser.rows]
    assert cells[0] == r"\(Y_{n}^{m}(\theta, \varphi)\)"
    assert cells[1] == rf"\({to_latex(spherical_harmonic(0, 0), factor_constant=True)}\)"


@pytest.mark.parametrize("function", FUNCTIONS)
def test_csv_is_rectangular(function):
    rows = _csv_rows(expression_table(function, 3, format="csv", style="latex"))
    assert len({len(row) for row in rows}) == 1
    assert rows[1][-1] == to_latex(_library(function, 0, 0), factor_constant=True)


@pytest.mark.parametrize("function", FUNCTIONS)
def test_json_round_trip(function):
    data = json.loads(expression_table(function, 2, format="json", caption="c"))
    assert data["function"] == function
    assert data["n_max"] == 2
    assert data["caption"] == "c"
    if function != "legendre":
        assert data["csphase"] is False
        assert data["normalization"] in ("unnormalized", "orthonormal")
    for row in data["rows"]:
        expr = _library(function, row["n"], row.get("m", 0))
        assert _same(_parse(row["expression"]), expr)
        assert row["latex"] == to_latex(expr, factor_constant=True)


def test_captions_in_text_formats():
    assert expression_table("legendre", 1, caption="Legendre").startswith("Legendre\n\n|")
    text = expression_table("legendre", 1, format="text", caption="Legendre")
    assert text.splitlines()[0] == "Legendre"


# ---------------------------------------------------------------------------------------
# Value tables
# ---------------------------------------------------------------------------------------


def test_value_table_legendre_against_scipy():
    special = pytest.importorskip("scipy.special")
    points = [-0.9, -0.3, 0.0, 0.25, 0.8]
    rows = _csv_rows(value_table("legendre", 8, at=points, digits=17, format="csv"))
    assert rows[0][1:] == [f"P_n({p!r})" for p in points]
    for row in rows[1:]:
        n = int(row[0])
        np.testing.assert_allclose(
            [float(v) for v in row[1:]],
            special.eval_legendre(n, points),
            rtol=1e-13,
            atol=1e-15,
        )


@pytest.mark.parametrize("normalization", ["unnormalized", "orthonormal"])
def test_value_table_associated_legendre_against_scipy(normalization):
    special = pytest.importorskip("scipy.special")
    points = [-0.7, 0.1, 0.6]
    table = value_table(
        "associated_legendre",
        5,
        at=points,
        digits=17,
        normalization=normalization,
        format="csv",
    )
    for row in _csv_rows(table)[1:]:
        n, m = int(row[0]), int(row[1])
        reference = (-1) ** m * special.lpmv(m, n, points)
        if normalization == "orthonormal":
            reference *= math.sqrt(
                (2 * n + 1) / 2 * math.factorial(n - m) / math.factorial(n + m)
            )
        np.testing.assert_allclose(
            [float(v) for v in row[2:]], reference, rtol=1e-12, atol=1e-15
        )


def test_value_table_polar_points_are_angles():
    special = pytest.importorskip("scipy.special")
    angles = [0.3, 1.2]
    rows = _csv_rows(value_table("legendre", 4, at=angles, polar=True, format="csv"))
    assert rows[0][1:] == ["P_n(cos(0.3))", "P_n(cos(1.2))"]
    for row in rows[1:]:
        np.testing.assert_allclose(
            [float(v) for v in row[1:]],
            special.eval_legendre(int(row[0]), np.cos(angles)),
            rtol=1e-9,
        )


def test_value_table_spherical_harmonics_against_scipy():
    special = pytest.importorskip("scipy.special")
    points = [(0.4, 0.1), (1.3, 2.5), (2.9, 5.0)]
    theta = np.array([p[0] for p in points])
    azimuth = np.array([p[1] for p in points])
    rows = _csv_rows(
        value_table("spherical_harmonic", 4, at=points, digits=17, format="csv")
    )
    assert rows[0][2:] == [f"Y_n^m({t!r}, {p!r})" for t, p in points]
    for row in rows[1:]:
        n, m = int(row[0]), int(row[1])
        values = [complex(v) for v in row[2:]]
        reference = (-1) ** m * special.sph_harm_y(n, m, theta, azimuth)
        np.testing.assert_allclose(values, reference, rtol=1e-12, atol=1e-15)

    rows = _csv_rows(
        value_table("real_spherical_harmonic", 3, at=points, digits=17, format="csv")
    )
    for row in rows[1:]:
        n, m = int(row[0]), int(row[1])
        y = (-1) ** abs(m) * special.sph_harm_y(n, abs(m), theta, azimuth)
        reference = (
            math.sqrt(2) * y.real if m > 0 else y.real if m == 0 else math.sqrt(2) * y.imag
        )
        np.testing.assert_allclose(
            [float(v) for v in row[2:]], reference, rtol=1e-12, atol=1e-15
        )


def test_value_table_single_angular_point_and_csphase():
    special = pytest.importorskip("scipy.special")
    rows = _csv_rows(
        value_table(
            "spherical_harmonic", 2, at=(0.7, 0.2), csphase=True, digits=17, format="csv"
        )
    )
    assert len(rows[0]) == 3
    for row in rows[1:]:
        n, m = int(row[0]), int(row[1])
        assert complex(row[2]) == pytest.approx(
            special.sph_harm_y(n, m, 0.7, 0.2), rel=1e-12, abs=1e-15
        )


def test_value_table_mpmath_backend():
    rows = _csv_rows(
        value_table(
            "legendre", 6, at=["0.3"], backend="mpmath", dps=40, digits=30, format="csv"
        )
    )
    with mpmath.workdps(40):
        for row in rows[1:]:
            reference = mpmath.legendre(int(row[0]), mpmath.mpf("0.3"))
            assert abs(mpmath.mpf(row[1]) - reference) < mpmath.mpf(10) ** -28


def test_value_table_sympy_backend():
    rows = _csv_rows(
        value_table(
            "spherical_harmonic", 1, at=(pi / 3, pi / 4), backend="sympy", format="csv"
        )
    )
    assert rows[0][2] == "Y_n^m(pi/3, pi/4)"
    values = {(int(r[0]), int(r[1])): _parse(r[2]) for r in rows[1:]}
    expected = sqrt(Rational(3, 8) / pi) * sin(pi / 3) * exp(I * pi / 4)
    assert _same(values[1, 1], expected)


def test_value_table_formats_are_well_formed():
    points = [(0.5, 0.25), (1.0, 1e-7)]
    for fmt in FORMATS:
        table = value_table("spherical_harmonic", 2, at=points, format=fmt)
        if fmt in ("latex", "longtable"):
            _check_latex_balanced(table)
            assert r"\times 10^{" in table  # small values in scientific notation
        elif fmt == "markdown":
            assert {_unescaped_pipes(line) for line in table.splitlines()} == {5}
        elif fmt == "html":
            parser = _TableParser()
            parser.feed(table)
            assert not parser.stack and len(parser.rows) == 10
            assert parser.code_cells == 0  # numbers are not code
        elif fmt == "csv":
            assert {len(row) for row in _csv_rows(table)} == {4}
        elif fmt == "json":
            data = json.loads(table)
            assert data["points"] == [[0.5, 0.25], [1.0, 1e-7]]
            assert len(data["rows"]) == 9
            y11 = data["rows"][-1]["values"][0]
            expected = spherical_harmonic(2, 2, 0.5, 0.25)
            assert complex(*y11) == pytest.approx(expected, rel=1e-15)
        else:
            assert len(table.splitlines()) == 11


def test_value_table_number_formatting():
    rows = _csv_rows(value_table("legendre", 3, at=0.0, format="csv"))
    assert [row[1] for row in rows[1:]] == ["1", "0", "-0.5", "0"]  # no "-0"
    rows = _csv_rows(value_table("legendre", 2, at=1 / 3, digits=4, format="csv"))
    assert rows[2][1] == "0.3333"


# ---------------------------------------------------------------------------------------
# write_table
# ---------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("suffix", "fmt"),
    [
        (".md", "markdown"),
        (".markdown", "markdown"),
        (".tex", "latex"),
        (".html", "html"),
        (".htm", "html"),
        (".csv", "csv"),
        (".txt", "text"),
        (".json", "json"),
    ],
)
def test_write_table_infers_the_format(tmp_path, suffix, fmt):
    path = write_table(tmp_path / f"table{suffix}", "spherical_harmonic", 2)
    assert path == tmp_path / f"table{suffix}"
    content = path.read_bytes().decode("utf-8")
    assert content == expression_table("spherical_harmonic", 2, format=fmt) + "\n"
    assert "\r" not in content


def test_write_table_values_and_explicit_format(tmp_path):
    path = write_table(
        tmp_path / "values.csv", "legendre", 3, at=[0.5], digits=6, caption=None
    )
    rows = _csv_rows(path.read_text(encoding="utf-8"))
    assert rows[-1] == ["3", "-0.4375"]
    path = write_table(
        tmp_path / "ylm.tex", "spherical_harmonic", 2, format="longtable", standalone=True
    )
    source = path.read_text(encoding="utf-8")
    assert r"\begin{longtable}" in source and source.startswith(r"\documentclass")
    path = write_table(str(tmp_path / "no_extension"), "legendre", 1, format="text")
    assert path.read_text(encoding="utf-8").startswith("n")


def test_write_table_rejects_unknown_extensions(tmp_path):
    with pytest.raises(ValueError, match="extension"):
        write_table(tmp_path / "table.xlsx", "legendre", 2)
    assert not (tmp_path / "table.xlsx").exists()


# ---------------------------------------------------------------------------------------
# pandas
# ---------------------------------------------------------------------------------------


def test_expression_dataframe():
    pytest.importorskip("pandas")
    frame = expression_dataframe("associated_legendre", 2, csphase=True)
    assert list(frame.columns) == ["n", "m", "expression", "latex"]
    assert len(frame) == 9
    for n, m, expr, latex in frame.itertuples(index=False):
        assert expr == associated_legendre(n, m, csphase=True)
        assert latex == to_latex(expr, factor_constant=True)
    assert frame.attrs["csphase"] is True
    frame = expression_dataframe("legendre", 3)
    assert list(frame.columns) == ["n", "expression", "latex"]


def test_value_dataframe_against_scipy():
    pytest.importorskip("pandas")
    special = pytest.importorskip("scipy.special")
    points = [(0.4, 0.1), (2.0, 3.0)]
    frame = value_dataframe("spherical_harmonic", 3, at=points)
    assert list(frame.columns) == ["n", "m", "Y_n^m(0.4, 0.1)", "Y_n^m(2.0, 3.0)"]
    for record in frame.itertuples(index=False):
        n, m, *values = record
        reference = (-1) ** m * special.sph_harm_y(n, m, *zip(*points, strict=True))
        np.testing.assert_allclose(values, reference, rtol=1e-12, atol=1e-15)


def test_dataframe_without_pandas(monkeypatch):
    import importlib

    real_import = importlib.import_module

    def fake_import(name, *args, **kwargs):
        if name == "pandas":
            raise ImportError("no pandas")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(importlib, "import_module", fake_import)
    with pytest.raises(ImportError, match=re.escape('pip install "polyharmonics[pandas]"')):
        expression_dataframe("legendre", 1)


# ---------------------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------------------


def test_invalid_arguments():
    with pytest.raises(ValueError, match="function"):
        expression_table("hermite", 2)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="format"):
        expression_table("legendre", 2, format="xlsx")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="style"):
        expression_table("legendre", 2, style="pretty")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="n must be"):
        expression_table("legendre", -1)
    with pytest.raises(TypeError):
        expression_table("legendre", 2.0)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="normalization"):
        expression_table("legendre", 2, normalization="orthonormal")
    with pytest.raises(ValueError, match="Condon-Shortley"):
        expression_table("legendre", 2, csphase=True)
    with pytest.raises(ValueError, match="normalization"):
        expression_table("spherical_harmonic", 2, normalization="bad")  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="csphase"):
        expression_table("spherical_harmonic", 2, csphase=1)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="standalone"):
        expression_table("legendre", 2, format="csv", standalone=True)
    with pytest.raises(ValueError, match="standalone"):
        value_table("legendre", 2, at=0.5, format="json", standalone=True)
    with pytest.raises(TypeError, match="caption"):
        expression_table("legendre", 2, caption=3)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="at="):
        value_table("legendre", 2, at=None)
    with pytest.raises(ValueError, match="pair"):
        value_table("spherical_harmonic", 2, at=[0.1, 0.2, 0.3])
    with pytest.raises(ValueError, match="1-D"):
        value_table("legendre", 2, at=[[0.1, 0.2]])
    with pytest.raises(ValueError, match="1-D"):
        value_table("legendre", 2, at=[])
    with pytest.raises(ValueError, match="dps"):
        value_table("legendre", 2, at=0.5, dps=30)
    with pytest.raises(ValueError, match="digits"):
        value_table("legendre", 2, at=0.5, digits=0)
    with pytest.raises(ValueError, match="backend"):
        value_table("legendre", 2, at=0.5, backend="torch")  # type: ignore[arg-type]


# ---------------------------------------------------------------------------------------
# Regressions (verifier findings)
# ---------------------------------------------------------------------------------------


def test_value_dataframe_keeps_repeated_points():
    pytest.importorskip("pandas")
    points = [(0.5, 0.0), (0.5, 0.0), (1.0, 2.0)]
    frame = value_dataframe("spherical_harmonic", 1, at=points)
    assert list(frame.columns) == [
        "n",
        "m",
        "Y_n^m(0.5, 0.0)",
        "Y_n^m(0.5, 0.0)",
        "Y_n^m(1.0, 2.0)",
    ]
    np.testing.assert_array_equal(frame.iloc[:, 2], frame.iloc[:, 3])
    assert frame["n"].dtype.kind == "i" and frame.iloc[:, 4].dtype.kind == "c"
    header = _csv_rows(value_table("spherical_harmonic", 1, at=points, format="csv"))[0]
    assert header == list(frame.columns)


def _strict_json(text: str):
    def reject(token: str):
        raise ValueError(f"non-standard JSON constant {token}")

    return json.loads(text, parse_constant=reject)


@pytest.mark.filterwarnings("ignore::RuntimeWarning")
def test_json_is_strict_for_non_finite_values():
    inf, nan = float("inf"), float("nan")
    data = _strict_json(value_table("legendre", 1, at=[inf, -inf, nan], format="json"))
    assert data["points"] == ["inf", "-inf", "nan"]
    assert data["rows"][0]["values"] == [1.0, 1.0, 1.0]
    # P_1(x) = x, but the stable recurrence gives NaN at infinity: either way strict JSON
    for value in data["rows"][1]["values"]:
        assert value in ("inf", "-inf", "nan")
    data = _strict_json(
        value_table("spherical_harmonic", 1, at=[(nan, 0.0), (0.5, inf)], format="json")
    )
    assert data["points"] == [["nan", 0.0], [0.5, "inf"]]
    assert data["rows"][1]["values"][0] == ["nan", "nan"]  # complex [re, im]
    data = _strict_json(
        value_table("real_spherical_harmonic", 1, at=(nan, 0.0), format="json")
    )
    assert [row["values"] for row in data["rows"][1:]] == [["nan"]] * 3


def test_json_is_always_ascii():
    for fmt_call in (
        lambda: expression_table("spherical_harmonic", 1, format="json"),
        lambda: value_table("spherical_harmonic", 1, at=(0.1, 0.2), format="json"),
    ):
        text = fmt_call()
        assert text.isascii()
    data = json.loads(expression_table("spherical_harmonic", 1, format="json"))
    assert "θ" in data["rows"][1]["expression"]  # the escapes read back as θ


def test_error_messages_are_ascii():
    for at in ([], [0.1, 0.2, 0.3], ([0.1, 0.2, 0.3], [0.4, 0.5, 0.6])):
        with pytest.raises(ValueError) as info:
            value_table("spherical_harmonic", 1, at=at)
        assert str(info.value).isascii()
    with pytest.raises(ValueError, match=re.escape("list(zip(theta, phi))")):
        value_table("spherical_harmonic", 1, at=([0.1, 0.2, 0.3], [0.4, 0.5, 0.6]))


def test_latex_caption_is_escaped():
    for fmt in ("latex", "longtable"):
        source = expression_table("legendre", 0, format=fmt, caption="50% of P_n & #1")
        assert r"\caption{50\% of P\_n \& \#1}" in source
        # Drop the escaped characters, then the TeX comments: the braces still balance.
        plain = re.sub(r"\\[%{}&#_$]", "", source)
        plain = re.sub(r"%.*", "", plain)
        assert plain.count("{") == plain.count("}")


def test_hyphenated_names_match_underscored_names():
    for name in ("associated-legendre", "spherical-harmonic", "real-spherical-harmonic"):
        assert expression_table(name, 1) == expression_table(name.replace("-", "_"), 1)
        assert value_table(name, 1, at=(0.3, 0.2) if "harmonic" in name else 0.3) == (
            value_table(
                name.replace("-", "_"), 1, at=(0.3, 0.2) if "harmonic" in name else 0.3
            )
        )


def test_value_table_high_degree_against_scipy():
    special = pytest.importorskip("scipy.special")
    points = [(0.3, 0.7), (2.2, -1.1)]
    theta = np.array([p[0] for p in points])
    azimuth = np.array([p[1] for p in points])
    rows = _csv_rows(
        value_table("spherical_harmonic", 40, at=points, digits=17, format="csv")
    )
    assert len(rows) == 1 + 41**2
    for row in rows[1:]:
        n, m = int(row[0]), int(row[1])
        reference = (-1) ** m * special.sph_harm_y(n, m, theta, azimuth)
        np.testing.assert_allclose(
            [complex(v) for v in row[2:]], reference, rtol=1e-10, atol=1e-13
        )
    xs = [-0.6, 0.25]
    rows = _csv_rows(value_table("associated_legendre", 30, at=xs, digits=17, format="csv"))
    for row in rows[1:]:
        n, m = int(row[0]), int(row[1])
        reference = (-1) ** m * np.reshape(special.assoc_legendre_p(n, m, xs), -1)
        np.testing.assert_allclose(
            [float(v) for v in row[2:]], reference, rtol=1e-10, atol=1e-300
        )


def test_large_value_table_is_fast():
    special = pytest.importorskip("scipy.special")
    import time

    start = time.perf_counter()
    text = value_table(
        "associated_legendre",
        200,
        at=[0.3],
        normalization="orthonormal",
        negative_m=False,
        digits=17,
        format="csv",
    )
    assert time.perf_counter() - start < 10  # about 46 s with one call per (n, m)
    rows = _csv_rows(text)
    assert len(rows) == 1 + 201 * 202 // 2
    for row in rows[1:][-201:]:  # n = 200, m = 0..200
        n, m = int(row[0]), int(row[1])
        # Both have unit L2 norm on [-1, 1] (scipy with norm=True).
        reference = (-1) ** m * np.reshape(
            special.assoc_legendre_p(n, m, 0.3, norm=True), -1
        )
        assert float(row[2]) == pytest.approx(float(reference[0]), rel=1e-9, abs=1e-300)


def test_numpy_points_out_of_the_fast_path():
    # |x| > 1: the single functions accept m = 0 (n_max = 0) and reject m != 0
    assert value_table("associated_legendre", 0, at=1.5, format="csv") == (
        "n,m,P_n^m(1.5)\n0,0,1"
    )
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        value_table("associated_legendre", 2, at=1.5)
    # S_0^0 does not depend on phi, also at phi = inf
    rows = _csv_rows(
        value_table("real_spherical_harmonic", 0, at=(0.3, float("inf")), format="csv")
    )
    assert float(rows[1][2]) == pytest.approx(0.5 / math.sqrt(math.pi))
    with pytest.raises(TypeError):
        value_table("legendre", 2, at=[True])
    with pytest.raises(TypeError):
        value_table("legendre", 2, at=["0.5"])
