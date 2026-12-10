"""Tests for ``polyharmonics.export``: LaTeX, MathML, numeric functions and codegen.

The references are independent of the library: hand-derived LaTeX strings of known
functions (e.g. ``P_2^1(x) = 3x sqrt(1-x^2)`` without the Condon-Shortley phase),
``numpy.polynomial.legendre``, ``scipy.special`` (with the ``(-1)^m`` phase correction),
mpmath, an XML parser and, when available on PATH, pdflatex/tectonic, gcc (through
ctypes) and gfortran.
"""

import ctypes
import math
import re
import shutil
import subprocess
import sys
import warnings
import xml.etree.ElementTree as ET

import mpmath
import numpy as np
import pytest
from numpy.polynomial import legendre as npleg
from sympy import Eq, Matrix, Rational, Symbol, exp, pi, sin, sqrt

from polyharmonics import associated_legendre, legendre, spherical_harmonic
from polyharmonics.export import (
    DEFAULT_PREAMBLE,
    codegen,
    codegen_functions,
    harmonic_functions,
    latex_associated_legendre,
    latex_document,
    latex_legendre,
    latex_spherical_harmonic,
    to_function,
    to_latex,
    to_mathml,
    write_latex_document,
)
from polyharmonics.symbols import phi, th, x
from polyharmonics.warnings import PrecisionWarning

RNG = np.random.default_rng(20261209)
MATHML_NS = "{http://www.w3.org/1998/Math/MathML}"


def scipy_y(n, m, theta, azimuth):
    """Orthonormal Y_n^m of the library from scipy (which includes the CS phase)."""
    sp = pytest.importorskip("scipy.special")
    return (-1) ** m * sp.sph_harm_y(n, m, theta, azimuth)


def scipy_p(n, m, t):
    """Unnormalized P_n^m of the library (no CS phase) from scipy.special.lpmv."""
    sp = pytest.importorskip("scipy.special")
    return (-1) ** m * sp.lpmv(m, n, t)


# ---------------------------------------------------------------------------------------
# LaTeX
# ---------------------------------------------------------------------------------------


class TestToLatex:
    def test_legendre_label(self):
        assert to_latex(legendre(2), label="P_{2}(x)") == (
            r"P_{2}(x) = \frac{3 x^{2}}{2} - \frac{1}{2}"
        )

    def test_theta_phi_are_latex_commands(self):
        assert to_latex(spherical_harmonic(1, 1)) == (
            r"\frac{\sqrt{6} e^{i \varphi} \sin{\left(\theta \right)}}{4 \sqrt{\pi}}"
        )

    @pytest.mark.parametrize(
        "expr",
        [
            spherical_harmonic(3, -2),
            spherical_harmonic(4, 3, real=True),
            associated_legendre(5, 2, polar=True),
            legendre(6, polar=True),
        ],
    )
    def test_output_is_ascii(self, expr):
        text = to_latex(expr)
        assert text.isascii()
        assert "θ" not in text and "φ" not in text

    def test_modes(self):
        assert to_latex(x, mode="inline") == "$x$"
        assert to_latex(x, mode="equation") == "\\begin{equation}\nx\n\\end{equation}"
        assert to_latex(x, mode="plain", label="f") == "f = x"
        with pytest.raises(ValueError, match="mode"):
            to_latex(x, mode="display")

    def test_factor_constant(self):
        assert to_latex(spherical_harmonic(1, 1), factor_constant=True) == (
            r"\frac{\sqrt{6}}{4 \sqrt{\pi}} e^{i \varphi} \sin{\left(\theta \right)}"
        )
        # negative constant: the sign goes first
        assert to_latex(associated_legendre(2, -1), factor_constant=True) == (
            r"- \frac{1}{2} x \sqrt{1 - x^{2}}"
        )
        # a sum keeps its parentheses
        assert to_latex(sqrt(2) * (x + 1) * sin(th), factor_constant=True) == (
            r"\sqrt{2} \left(x + 1\right) \sin{\left(\theta \right)}"
        )

    def test_non_real_symbols_with_the_same_name(self):
        theta_plain, phi_plain = Symbol("θ"), Symbol("φ")
        assert to_latex(sin(theta_plain) * exp(phi_plain)) == (
            r"e^{\varphi} \sin{\left(\theta \right)}"
        )

    def test_other_greek_letters(self):
        assert to_latex(Symbol("α") + Symbol("Ω")) == r"\Omega + \alpha"
        # capitals without a LaTeX command are their upright Latin look-alikes
        assert to_latex(Symbol("Α")) == r"\mathrm{A}"
        assert to_latex(Symbol("Ρ") * Symbol("Χ")) == r"\mathrm{P} \mathrm{X}"

    def test_every_greek_letter_is_ascii(self):
        capitals = [chr(c) for c in range(0x391, 0x3AA) if c != 0x3A2]  # no final sigma
        smalls = [chr(c) for c in range(0x3B1, 0x3CA) if c != 0x3C2]
        assert len(capitals) == len(smalls) == 24
        for letter in capitals + smalls:
            assert to_latex(Symbol(letter) + 1).isascii(), letter

    def test_user_symbol_names_merge_over_defaults(self):
        text = to_latex(sin(th) * exp(phi), symbol_names={th: r"\vartheta"})
        assert text == r"e^{\varphi} \sin{\left(\vartheta \right)}"
        assert to_latex(sin(th), symbol_names={phi: r"\phi"}) == (
            r"\sin{\left(\theta \right)}"
        )

    def test_sympy_settings_pass_through(self):
        assert to_latex(x / 2, fold_short_frac=True) == "x / 2"


class TestLatexHelpers:
    def test_legendre(self):
        assert latex_legendre(3) == r"P_{3}(x) = \frac{5 x^{3}}{2} - \frac{3 x}{2}"
        assert latex_legendre(0) == "P_{0}(x) = 1"
        assert latex_legendre(1, polar=True) == (
            r"P_{1}(\cos\theta) = \cos{\left(\theta \right)}"
        )
        assert latex_legendre(1, mode="inline") == "$P_{1}(x) = x$"

    def test_polar_label_with_renamed_theta(self):
        # a plain-letter name needs a space after \cos (\cost is undefined)
        assert latex_legendre(1, polar=True, symbol_names={th: "t"}) == (
            r"P_{1}(\cos t) = \cos{\left(t \right)}"
        )
        assert latex_associated_legendre(
            1, 1, polar=True, symbol_names={th: "t"}, note=False
        ).startswith(r"P_{1}^{1}(\cos t) = ")
        assert latex_legendre(1, polar=True, symbol_names={th: r"\vartheta"}).startswith(
            r"P_{1}(\cos\vartheta) = "
        )

    def test_associated_legendre(self):
        # Ferrers function without the Condon-Shortley phase
        assert latex_associated_legendre(2, 1, note=False) == (
            r"P_{2}^{1}(x) = 3 x \sqrt{1 - x^{2}}"
        )
        assert latex_associated_legendre(2, 1, csphase=True) == (
            r"P_{2}^{1}(x) = - 3 x \sqrt{1 - x^{2}} "
            r"\qquad\text{(unnormalized, with Condon--Shortley phase)}"
        )
        # P_1^1(cos θ) = sin θ
        assert latex_associated_legendre(1, 1, polar=True, note=False) == (
            r"P_{1}^{1}(\cos\theta) = \sin{\left(\theta \right)}"
        )

    def test_multi_digit_and_negative_indices_are_braced(self):
        text = latex_associated_legendre(10, -3, note=False)
        assert text.startswith("P_{10}^{-3}(x) = ")
        assert latex_spherical_harmonic(12, -11, note=False).startswith(
            r"Y_{12}^{-11}(\theta, \varphi) = "
        )

    def test_normalized_symbol_and_note(self):
        # orthonormal on [-1, 1]: P_1^0 = sqrt(3/2) x
        assert latex_associated_legendre(1, 0, normalization="orthonormal") == (
            r"\bar{P}_{1}^{0}(x) = \frac{\sqrt{6}}{2} x "
            r"\qquad\text{(orthonormal, without Condon--Shortley phase)}"
        )
        text = latex_associated_legendre(1, 0, normalization="4pi", symbol="Q")
        assert text.startswith("Q_{1}^{0}(x)")
        assert r"\text{($4\pi$-normalized, without Condon--Shortley phase)}" in text

    def test_spherical_harmonic(self):
        assert latex_spherical_harmonic(1, 1, note=False) == (
            r"Y_{1}^{1}(\theta, \varphi) = \frac{\sqrt{6}}{4 \sqrt{\pi}} e^{i \varphi} "
            r"\sin{\left(\theta \right)}"
        )
        assert latex_spherical_harmonic(0, 0) == (
            r"Y_{0}^{0}(\theta, \varphi) = \frac{1}{2 \sqrt{\pi}} "
            r"\qquad\text{(orthonormal, without Condon--Shortley phase)}"
        )
        # Y_1^0 = sqrt(3/(4 pi)) cos θ
        assert latex_spherical_harmonic(1, 0, note=False, mode="equation") == (
            "\\begin{equation}\n"
            r"Y_{1}^{0}(\theta, \varphi) = \frac{\sqrt{3}}{2 \sqrt{\pi}} "
            r"\cos{\left(\theta \right)}"
            "\n\\end{equation}"
        )

    def test_real_spherical_harmonic(self):
        # S_1^1 = sqrt(2) Re Y_1^1 = sqrt(3/(4 pi)) sin θ cos φ
        assert latex_spherical_harmonic(1, 1, real=True) == (
            r"S_{1}^{1}(\theta, \varphi) = \frac{\sqrt{3}}{2 \sqrt{\pi}} "
            r"\sin{\left(\theta \right)} \cos{\left(\varphi \right)} "
            r"\qquad\text{(real, orthonormal, without Condon--Shortley phase)}"
        )

    def test_invalid_indices(self):
        with pytest.raises(ValueError):
            latex_legendre(-1)
        with pytest.raises(TypeError):
            latex_spherical_harmonic(2.0, 1)


# --- documents ----------------------------------------------------------------------------


def _check_structure(document):
    """Balanced environments and braces; every line of a formula balances its
    ``\\left``/``\\right`` (a line break inside such a pair does not compile)."""
    assert document.isascii()
    stack = []
    for kind, name in re.findall(r"\\(begin|end)\{([^}]*)\}", document):
        if kind == "begin":
            stack.append(name)
        else:
            assert stack and stack.pop() == name
    assert not stack
    depth = 0
    for i, char in enumerate(document):
        if char == "{" and document[i - 1] != "\\":
            depth += 1
        elif char == "}" and document[i - 1] != "\\":
            depth -= 1
        assert depth >= 0
    assert depth == 0
    for line in document.splitlines():
        lefts = len(re.findall(r"\\left(?![a-zA-Z])", line))
        rights = len(re.findall(r"\\right(?![a-zA-Z])", line))
        assert lefts == rights, line


def _compile(document, tmp_path):
    """Compile with pdflatex or tectonic if one of them is on PATH, else skip."""
    source = tmp_path / "doc.tex"
    source.write_text(document, encoding="utf-8", newline="\n")
    if shutil.which("tectonic"):
        command = ["tectonic", "--keep-logs", str(source)]
    elif shutil.which("pdflatex"):
        command = ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", source.name]
    else:
        pytest.skip("neither pdflatex nor tectonic is on PATH")
    result = subprocess.run(  # noqa: S603
        command, cwd=tmp_path, capture_output=True, text=True, timeout=300, check=False
    )
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
    assert (tmp_path / "doc.pdf").exists()


class TestLatexDocument:
    ENTRIES = (
        latex_legendre(14),
        latex_associated_legendre(9, 4, polar=True),
        latex_spherical_harmonic(12, -3),
        ("g(\\theta, \\varphi)", spherical_harmonic(10, -3, real=True)),
        spherical_harmonic(1, 1),
        ("h", r"\cos\theta"),
    )

    def test_structure(self):
        document = latex_document(self.ENTRIES, title="Spherical harmonics")
        _check_structure(document)
        assert document.startswith(r"\documentclass[11pt]{article}")
        assert r"\usepackage{amsmath}" in document
        assert r"\title{Spherical harmonics}" in document
        assert document.rstrip().endswith(r"\end{document}")
        assert document.count(r"\begin{align}") >= 3  # the long ones are broken
        assert r"\begin{equation}" in document
        assert "h = \\cos\\theta" in document

    def test_long_formulas_are_broken_with_one_number(self):
        document = latex_document([latex_legendre(20)], line_width=80)
        body = document[document.index(r"\begin{align}") : document.index(r"\end{align}")]
        rows = body.split("\\\\\n")
        assert len(rows) > 2
        assert body.count(r"\notag") == len(rows) - 1  # numbered on the last line only
        assert rows[0].startswith("\\begin{align}\nP_{20}(x) &= ")
        assert all(row.startswith(r"&\quad ") for row in rows[1:])
        for row in rows:
            assert len(row.replace(r" \notag", "")) <= 80 + len(
                r"\begin{align} P_{20}(x) &="
            )

    def test_long_parenthesized_factor_is_opened(self):
        document = latex_document([latex_spherical_harmonic(20, 3, note=False)])
        _check_structure(document)
        assert r"\Bigl(" in document and r"\Bigr)" in document

    def test_unnumbered(self):
        document = latex_document([latex_legendre(2), latex_legendre(20)], numbered=False)
        _check_structure(document)
        assert r"\begin{equation*}" in document and r"\begin{align*}" in document
        assert r"\notag" not in document

    def test_entries_without_label_and_short_lines(self):
        document = latex_document([legendre(30)], line_width=60)
        _check_structure(document)
        assert "\n& " in document  # unlabeled first row

    def test_custom_preamble_and_class(self):
        document = latex_document(
            [x],
            preamble=DEFAULT_PREAMBLE + "\n\\usepackage{breqn}",
            document_class=r"\documentclass{report}",
        )
        assert document.startswith("\\documentclass{report}\n")
        assert "\\usepackage{breqn}\n\\begin{document}" in document

    def test_invalid_entries(self):
        with pytest.raises(ValueError, match="tuple"):
            latex_document([("a", x, "b")])
        with pytest.raises(ValueError, match="line_width"):
            latex_document([x], line_width=0)

    def test_huge_formula_warns(self):
        big = ("h", " + ".join(f"x^{{{k}}}" for k in range(4000)))
        with pytest.warns(UserWarning, match="characters"):
            latex_document([big])

    def test_write(self, tmp_path):
        path = write_latex_document(tmp_path / "out.tex", self.ENTRIES, title="T")
        data = path.read_bytes()
        assert b"\r\n" not in data
        assert data.decode("utf-8") == latex_document(self.ENTRIES, title="T")

    def test_compiles(self, tmp_path):
        _compile(latex_document(self.ENTRIES, title="Spherical harmonics"), tmp_path)


# ---------------------------------------------------------------------------------------
# MathML
# ---------------------------------------------------------------------------------------


def test_string_entries_from_factor_constant_are_broken():
    # the documented way to pass a long formula as a string
    formula = to_latex(spherical_harmonic(15, 3), factor_constant=True)
    document = latex_document([formula], line_width=100)
    assert max(len(line) for line in document.splitlines()) < 160


class TestMathML:
    @pytest.mark.parametrize("presentation", [True, False])
    @pytest.mark.parametrize(
        "expr",
        [
            legendre(5),
            associated_legendre(3, 1),
            spherical_harmonic(2, -1),
            spherical_harmonic(3, 2, real=True),
            Rational(1, 3),
        ],
    )
    def test_parses_as_xml(self, expr, presentation):
        root = ET.fromstring(to_mathml(expr, presentation=presentation))
        assert root.tag == MATHML_NS + "math"
        assert root.get("display") == "inline"
        assert len(root) >= 1

    def test_presentation_content(self):
        text = to_mathml(spherical_harmonic(1, 1), display="block")
        root = ET.fromstring(text)
        assert root.get("display") == "block"
        identifiers = [e.text for e in root.iter(MATHML_NS + "mi")]
        assert "θ" in identifiers and "φ" in identifiers
        assert "\N{GREEK SMALL LETTER PI}" in identifiers
        assert root.find(f".//{MATHML_NS}msqrt") is not None
        assert text.isascii()  # safe to print on any console
        assert "&InvisibleTimes;" not in text and "&#x2062;" in text

    def test_content_mathml(self):
        root = ET.fromstring(to_mathml(legendre(2), presentation=False))
        assert root.find(f".//{MATHML_NS}apply") is not None

    def test_invalid_display(self):
        with pytest.raises(ValueError, match="display"):
            to_mathml(x, display="center")

    @pytest.mark.parametrize("presentation", [True, False])
    def test_unescaped_sympy_text_is_escaped(self, presentation):
        relational = to_mathml(x < 1, presentation=presentation)
        ET.fromstring(relational)
        if presentation:
            assert "<mo>&lt;</mo>" in relational
        name = to_mathml(Symbol("a&b<c"), presentation=presentation)
        root = ET.fromstring(name)
        assert [e.text for e in root.iter() if e.text] == ["a&b<c"]
        assert name.isascii()

    def test_content_mathml_without_prefixes(self):
        # sympy writes subscripted names in content MathML as mml:msub
        text = to_mathml(Symbol("x_1"), presentation=False)
        assert "mml:" not in text
        root = ET.fromstring(text)
        assert root.find(f"./{MATHML_NS}ci/{MATHML_NS}msub") is not None


# ---------------------------------------------------------------------------------------
# to_function
# ---------------------------------------------------------------------------------------


class TestToFunction:
    def test_legendre_matches_numpy(self):
        points = RNG.uniform(-1, 1, size=(3, 5))
        for n in range(8):
            coefficients = np.zeros(n + 1)
            coefficients[n] = 1
            f = to_function(legendre(n))
            values = f(points)
            assert values.shape == points.shape and values.dtype == np.float64
            np.testing.assert_allclose(
                values, npleg.legval(points, coefficients), atol=1e-14
            )
            assert isinstance(f(0.3), float)

    def test_associated_legendre_polar_matches_scipy(self):
        theta = RNG.uniform(0, np.pi, size=20)
        f = to_function(associated_legendre(5, 2, polar=True))
        assert f.args == (th,)
        np.testing.assert_allclose(f(theta), scipy_p(5, 2, np.cos(theta)), rtol=1e-12)

    @pytest.mark.parametrize(("n", "m"), [(1, 1), (2, -1), (3, 2), (4, -4), (5, 0)])
    def test_spherical_harmonic_matches_scipy(self, n, m):
        theta = RNG.uniform(0, np.pi, size=(4, 1))
        azimuth = RNG.uniform(0, 2 * np.pi, size=(1, 6))
        f = to_function(spherical_harmonic(n, m), args=(th, phi))
        values = f(theta, azimuth)
        assert values.shape == (4, 6)
        np.testing.assert_allclose(values, scipy_y(n, m, theta, azimuth), atol=1e-13)
        scalar = f(0.4, 1.1)
        assert isinstance(scalar, complex if m else float)  # Y_n^0 is real
        assert scalar == pytest.approx(complex(scipy_y(n, m, 0.4, 1.1)), abs=1e-13)

    def test_real_harmonic(self):
        f = to_function(spherical_harmonic(3, -2, real=True))
        assert f.args == (th, phi)
        theta, azimuth = 0.7, 2.3
        expected = math.sqrt(2) * scipy_y(3, 2, theta, azimuth).imag
        assert f(theta, azimuth) == pytest.approx(expected, abs=1e-14)
        assert isinstance(f(theta, azimuth), float)

    def test_constant_broadcasts(self):
        y00 = 1 / (2 * math.sqrt(math.pi))
        f = to_function(spherical_harmonic(0, 0), args=(th, phi))
        values = f(np.zeros((2, 1)), np.zeros(3))
        assert values.shape == (2, 3)
        np.testing.assert_allclose(values, y00)
        g = to_function(spherical_harmonic(0, 0))
        assert g.args == ()
        assert g() == pytest.approx(y00)
        assert g(np.zeros(4)).shape == (4,)
        assert g(np.zeros((2, 1)), np.zeros(5)).shape == (2, 5)
        assert isinstance(g(0.1, 0.2), float)
        assert to_function(legendre(0))(np.zeros(3)).tolist() == [1.0, 1.0, 1.0]

    def test_complex_constant(self):
        f = to_function(Rational(1, 2) + 2j * pi / pi)
        assert f() == 0.5 + 2j

    def test_default_args(self):
        assert to_function(legendre(3)).args == (x,)
        assert to_function(spherical_harmonic(2, 1)).args == (th, phi)
        assert to_function(spherical_harmonic(2, 0)).args == (th,)
        a, b = Symbol("a"), Symbol("b")
        assert to_function(b * x + a).args == (x, a, b)

    def test_argument_errors(self):
        with pytest.raises(ValueError, match="mixes"):
            to_function(x + th)
        with pytest.raises(ValueError, match="not in args"):
            to_function(spherical_harmonic(1, 1), args=(th,))
        with pytest.raises(TypeError, match="Symbol"):
            to_function(x, args=("x",))
        with pytest.raises(ValueError, match="repeated"):
            to_function(x, args=(x, x))
        with pytest.raises(TypeError, match="expected 2"):
            to_function(spherical_harmonic(1, 1))(0.5)

    def test_precision_warning_above_degree_25(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            to_function(legendre(20))
            to_function(spherical_harmonic(20, 3))
        with pytest.warns(PrecisionWarning, match="degree"):
            to_function(legendre(30))
        with pytest.warns(PrecisionWarning):
            to_function(spherical_harmonic(26, 1))

    def test_containers_are_rejected(self):
        derivatives = associated_legendre(2, 1, diff_n=1)  # a tuple
        with pytest.raises(TypeError, match="separately"):
            to_function(derivatives)
        with pytest.raises(TypeError, match="scalar"):
            to_function(Matrix([x, x**2]))
        with pytest.raises(TypeError, match="scalar"):
            to_function(x < 1, modules="mpmath")

    def test_other_modules(self):
        f = to_function(legendre(5), modules="mpmath")
        with mpmath.workdps(40):
            value = f(mpmath.mpf("0.3"))
            assert isinstance(value, mpmath.mpf)
            assert (
                abs(value - mpmath.legendre(5, mpmath.mpf("0.3"))) < mpmath.mpf(10) ** -35
            )


# ---------------------------------------------------------------------------------------
# codegen
# ---------------------------------------------------------------------------------------


def _load_python(code):
    namespace = {}
    exec(compile(code, "<codegen>", "exec"), namespace)  # noqa: S102
    return namespace


class TestCodegenPython:
    def test_legendre_matches_numpy(self):
        functions = _load_python(
            codegen_functions(harmonic_functions("legendre", range(9)), language="python")
        )
        for n in range(9):
            coefficients = np.zeros(n + 1)
            coefficients[n] = 1
            for t in (-0.9, -0.2, 0.35, 1.0):
                value = functions[f"ph_P_{n}"](t)
                assert isinstance(value, float)
                assert value == pytest.approx(npleg.legval(t, coefficients), abs=1e-14)

    def test_spherical_harmonics_match_scipy(self):
        pairs = [(n, m) for n in range(5) for m in range(-n, n + 1)]
        code = codegen_functions(
            harmonic_functions("spherical_harmonic", pairs),
            language="python",
            complex_output=True,  # Y_n^0 also returns a complex
        )
        assert code.isascii()
        functions = _load_python(code)
        for n, m in pairs:
            for theta, azimuth in ((0.3, 1.2), (2.5, 5.9)):
                value = functions[f"ph_Y_{n}_{'m' + str(-m) if m < 0 else m}"](
                    theta, azimuth
                )
                assert isinstance(value, complex)
                expected = complex(scipy_y(n, m, theta, azimuth))
                assert value == pytest.approx(expected, abs=1e-14)

    def test_real_harmonics_match_scipy(self):
        functions = _load_python(
            codegen_functions(
                harmonic_functions("real_spherical_harmonic", [(2, 1), (2, 0), (2, -2)]),
                language="python",
            )
        )
        theta, azimuth = 1.1, 0.4
        sqrt2 = math.sqrt(2)
        assert functions["ph_S_2_1"](theta, azimuth) == pytest.approx(
            sqrt2 * scipy_y(2, 1, theta, azimuth).real, abs=1e-14
        )
        assert functions["ph_S_2_0"](theta, azimuth) == pytest.approx(
            scipy_y(2, 0, theta, azimuth).real, abs=1e-14
        )
        assert functions["ph_S_2_m2"](theta, azimuth) == pytest.approx(
            sqrt2 * scipy_y(2, 2, theta, azimuth).imag, abs=1e-14
        )

    def test_associated_legendre_with_horner(self):
        expr = associated_legendre(6, 2, polar=True)
        plain = codegen(expr, language="python", name="g")
        fast = codegen(expr, language="python", name="g", horner=True)
        assert plain != fast
        g = _load_python(fast)["g"]
        for theta in (0.2, 1.3, 2.9):
            assert g(theta) == pytest.approx(scipy_p(6, 2, math.cos(theta)), rel=1e-12)

    def test_horner_form(self):
        assert codegen(legendre(3), language="python", horner=True, header=False) == (
            "def f(x):\n    return float(x*((5/2)*x**2 - 3/2))\n"
        )
        f = _load_python(codegen(legendre(9), language="python", horner=True))["f"]
        assert f(0.7) == pytest.approx(npleg.legval(0.7, [0] * 9 + [1]), abs=1e-14)

    def test_cse(self):
        expr = spherical_harmonic(3, 2)
        assert "tmp0 =" in codegen(expr, language="python")
        assert "tmp" not in codegen(expr, language="python", cse=False)
        f = _load_python(codegen(expr, language="python", cse=False))["f"]
        assert f(0.5, 0.25) == pytest.approx(complex(scipy_y(3, 2, 0.5, 0.25)), abs=1e-14)

    def test_shared_arguments(self):
        code = codegen_functions(
            harmonic_functions("spherical_harmonic", [(0, 0), (1, 0), (1, 1)]),
            language="python",
        )
        assert "def ph_Y_0_0(theta, phi):" in code
        assert "def ph_Y_1_0(theta, phi):" in code
        y10 = _load_python(code)["ph_Y_1_0"]
        assert y10(0.6, 0.0) == pytest.approx(complex(scipy_y(1, 0, 0.6, 0.0)), abs=1e-15)

    def test_greek_argument_names(self):
        alpha = Symbol("α", real=True)
        code = codegen(alpha**2 + 1, language="python")
        assert "def f(alpha):" in code
        assert _load_python(code)["f"](3.0) == 10.0


class TestCodegenText:
    @pytest.mark.parametrize("language", ["c", "fortran", "julia", "rust", "python"])
    def test_ascii_identifiers(self, language):
        code = codegen_functions(
            harmonic_functions("spherical_harmonic", [(2, -1), (3, 0)]), language=language
        )
        assert code.isascii()
        assert "theta" in code and "phi" in code

    def test_c(self):
        code = codegen(legendre(2), name="p2")
        assert code == (
            "/* Generated by polyharmonics.export.codegen */\n"
            "#include <math.h>\n\n"
            "double p2(double x) {\n"
            "    return (3.0/2.0)*pow(x, 2) - 1.0/2.0;\n"
            "}\n"
        )
        complex_code = codegen(spherical_harmonic(1, 1), name="y11")
        assert "#define M_PI 3.14159265358979323846" in complex_code
        assert (
            "void y11(double theta, double phi, double *out_re, double *out_im)"
            in complex_code
        )
        assert "double f(void)" in codegen(Rational(1, 3))
        forced = codegen(spherical_harmonic(1, 0), name="y10", complex_output=True)
        assert "void y10(double theta, double *out_re, double *out_im)" in forced
        assert "*out_im = 0;" in forced
        rust = codegen(legendre(1), language="rust", complex_output=True)
        assert "(x, 0.0)" in rust

    def test_fortran(self):
        code = codegen(spherical_harmonic(2, 1), language="fortran", name="y21")
        assert "pure function y21(theta, phi) result(res)" in code
        assert "real(8), intent(in) :: theta, phi" in code
        assert "complex(8) :: res" in code
        assert "real(8), parameter :: pi = 3.1415926535897932d0" in code
        assert "res = cmplx(res_re, res_im, kind=8)" in code
        assert code.rstrip().endswith("end function y21")

    def test_rust_keeps_full_precision(self):
        code = codegen(sqrt(15) * x, language="rust")
        assert "15_f64.sqrt()" in code
        assert "3.87298334620742" not in code
        assert "pub fn f(x: f64) -> f64 {" in code
        assert "    1.0\n" in codegen(legendre(0), language="rust")
        complex_code = codegen(spherical_harmonic(1, 1), language="rust")
        assert "use std::f64::consts::PI;" in complex_code
        assert "-> (f64, f64)" in complex_code

    def test_rust_temporaries_are_floats(self):
        # 1 - tmp would be an integer/float mismatch in Rust
        code = codegen(associated_legendre(5, 3), language="rust")
        assert re.search(r"\b1 -", code) is None

    def test_rust_integer_factors_are_floats(self):
        # {integer} * f64 does not compile in Rust (E0277). The order of the terms of
        # 1 - x² depends on the sympy version: (-x.powi(2) + 1.0) or (1.0 - x.powi(2)).
        one_minus = r"\((?:-x\.powi\(2\) \+ 1\.0|1\.0 - x\.powi\(2\))\)"
        p33 = codegen(associated_legendre(3, 3), language="rust", header=False)
        assert re.search(rf"\n    15\.0\*{one_minus}\.powf\(3_f64/2\.0\)\n", p33)
        p55 = codegen(associated_legendre(5, 5), language="rust", horner=True)
        assert "945.0*" in p55
        code = codegen(2 * sqrt(1 - x**2), language="rust")
        assert re.search(rf"(?<!-)2\.0\*{one_minus}\.sqrt\(\)", code)
        code = codegen(-2 * sqrt(1 - x**2), language="rust")
        assert re.search(rf"-2\.0\*{one_minus}\.sqrt\(\)", code)
        code = codegen(1 + sqrt(1 - x**2), language="rust")
        assert re.search(rf"{one_minus}\.sqrt\(\) \+ 1\.0|1\.0 \+ {one_minus}\.sqrt", code)
        assert "221643095476699771875.0*" in codegen(
            associated_legendre(18, 18), language="rust"
        )

    def test_rust_has_no_integer_literals_but_powi_exponents(self):
        bare_integer = re.compile(r"(?<![\w.])\d+(?![\w.])")
        for n in range(7):
            for m in range(-n, n + 1):
                for expr in (
                    associated_legendre(n, m),
                    associated_legendre(n, m, polar=True),
                    spherical_harmonic(n, m),
                    spherical_harmonic(n, m, real=True),
                ):
                    for horner in (False, True):
                        code = codegen(expr, language="rust", header=False, horner=horner)
                        assert ".powi(2.0)" not in code
                        body = re.sub(r"\.powi\(-?\d+\)", "", code)
                        assert bare_integer.search(body) is None, code

    @pytest.mark.parametrize(
        ("language", "n", "suffix"),
        [
            ("fortran", 11, ".0d0"),
            ("fortran", 12, ".0d0"),
            ("c", 18, ".0"),
            ("julia", 18, ".0"),
        ],
    )
    def test_big_integer_coefficients_are_floating_point(self, language, n, suffix):
        # (2n-1)!! exceeds a default Fortran integer from n = 11 and 2**64 from n = 18
        code = codegen(associated_legendre(n, n), language=language)
        coefficient = str(math.prod(range(1, 2 * n, 2)))
        assert coefficient + suffix in code
        for match in re.finditer(r"(?<![\w.])(\d{10,})(\.?)", code):
            assert int(match.group(1)) < 2**31 or match.group(2) == ".", code
        # small integers (exponents, coefficients) keep their integer form
        assert "1 - " in code

    @pytest.mark.parametrize("language", ["c", "fortran", "julia"])
    def test_big_integers_under_roots(self, language):
        # orthonormal factors put large square-free integers under a root
        for expr in (
            sqrt(2**31 + 11) * x,
            spherical_harmonic(20, 20),
            associated_legendre(20, 20, normalization="orthonormal"),
        ):
            code = codegen(expr, language=language)
            assert ".0d0.0d0" not in code
            for match in re.finditer(r"(?<![\w.])(\d{10,})(\.?)", code):
                assert int(match.group(1)) < 2**31 or match.group(2) == ".", code
        fortran = codegen(sqrt(2**31 + 11) * x, language="fortran")
        assert "res = sqrt(2147483659.0d0)*x" in fortran

    def test_julia(self):
        code = codegen(spherical_harmonic(1, 1), language="julia")
        assert "function f(theta, phi)" in code
        assert "return complex(" in code
        assert code.rstrip().endswith("end")

    def test_precision_warning(self):
        with pytest.warns(PrecisionWarning):
            codegen(legendre(30))

    def test_errors(self):
        with pytest.raises(ValueError, match="language"):
            codegen(x, language="cobol")
        with pytest.raises(ValueError, match="identifier"):
            codegen(x, name="1f")
        with pytest.raises(ValueError, match="reserved"):
            codegen(x, name="double")
        with pytest.raises(ValueError, match="reserved"):
            codegen(x, name="def", language="python")
        with pytest.raises(ValueError, match="repeated"):
            codegen_functions({"F": x, "f": x}, language="fortran")
        with pytest.raises(ValueError, match="argument name"):
            codegen_functions({"x": x})
        with pytest.raises(ValueError, match="complex_output"):
            codegen(spherical_harmonic(1, 1), complex_output=False)
        with pytest.raises(ValueError, match="ASCII"):
            codegen(Symbol("x²"))

    @pytest.mark.parametrize(
        ("language", "name"),
        [
            ("python", "float"),  # would call itself in its return statement
            ("python", "complex"),
            ("python", "abs"),
            ("c", "sqrt"),  # redefines a function of <math.h>
            ("c", "pow"),
            ("c", "M_PI"),
            ("c", "y1"),  # a Bessel function of POSIX <math.h>
            ("julia", "float"),
            ("julia", "sqrt"),
            ("julia", "quote"),
            ("fortran", "SQRT"),
            ("rust", "dyn"),
        ],
    )
    def test_names_used_by_the_generated_code_are_reserved(self, language, name):
        with pytest.raises(ValueError, match="reserved"):
            codegen(legendre(2), language=language, name=name)
        with pytest.raises(ValueError, match="reserved"):
            codegen(Symbol(name) ** 2, language=language)

    def test_temporaries_avoid_function_names(self):
        code = codegen(spherical_harmonic(3, 2), language="fortran", name="tmp0")
        assert "pure function tmp0(theta, phi)" in code
        assert "real(8) :: ctmp0" in code
        assert re.search(r"\btmp0 =", code) is None

    def test_containers_are_rejected(self):
        derivatives = associated_legendre(2, 1, diff_n=1)  # a tuple
        with pytest.raises(TypeError, match="separately"):
            codegen(derivatives)
        with pytest.raises(TypeError, match="scalar"):
            codegen_functions({"d": derivatives}, language="python")
        with pytest.raises(TypeError, match="scalar"):
            codegen(Matrix([x, x**2]), language="julia")
        with pytest.raises(TypeError, match="scalar"):
            codegen(Eq(x, 1))
        # the components work
        code = codegen_functions(
            {"d0": derivatives[0], "d1": derivatives[1]}, language="python"
        )
        namespace = _load_python(code)
        assert namespace["d1"](0.5) == pytest.approx(6 * 0.25 - 3)

    def test_harmonic_functions(self):
        names = list(harmonic_functions("associated_legendre", [(2, -2), (10, 3)]))
        assert names == ["ph_P_2_m2", "ph_P_10_3"]
        functions = harmonic_functions(
            "spherical_harmonic", [(1, 1)], prefix="", csphase=True, normalization="4pi"
        )
        expected = -sqrt(6) * exp(1j * phi) * sin(th) / 2  # sqrt(4 pi) Y_1^1 with CS phase
        diff = (functions["Y_1_1"] - expected).subs({th: 0.7, phi: 0.3}).evalf()
        assert abs(complex(diff)) < 1e-14
        with pytest.raises(ValueError, match="pairs"):
            harmonic_functions("spherical_harmonic", [2])
        with pytest.raises(ValueError, match="kind"):
            harmonic_functions("wigner", [(1, 1)])
        with pytest.raises(ValueError, match="legendre"):
            harmonic_functions("legendre", [2], csphase=True)


# --- compiled code (skipped without a compiler) -------------------------------------------


class TestCodegenCompiled:
    def test_c_with_ctypes(self, tmp_path):
        compiler = shutil.which("gcc") or shutil.which("cc") or shutil.which("clang")
        if compiler is None:
            pytest.skip("no C compiler on PATH")
        # the functions do not share their arguments: generate them separately
        code = (
            codegen(legendre(5), name="p5")
            + codegen(associated_legendre(3, 2), name="p32")
            + codegen(spherical_harmonic(2, 1), name="y21")  # M_PI: needs the header
        )
        source = tmp_path / "gen.c"
        source.write_text(code, encoding="utf-8", newline="\n")
        suffix = ".dll" if sys.platform == "win32" else ".so"
        library_path = tmp_path / f"gen{suffix}"
        result = subprocess.run(  # noqa: S603
            [compiler, "-std=c99", "-O2", "-shared", "-fPIC", "-o", str(library_path),
             str(source), "-lm"],
            capture_output=True, text=True, check=False,
        )  # fmt: skip
        assert result.returncode == 0, result.stderr
        library = ctypes.CDLL(str(library_path))
        for name in ("p5", "p32"):
            getattr(library, name).restype = ctypes.c_double
            getattr(library, name).argtypes = [ctypes.c_double]
        library.y21.restype = None
        library.y21.argtypes = [ctypes.c_double] * 2 + [ctypes.POINTER(ctypes.c_double)] * 2
        for t in (-0.7, 0.1, 0.95):
            assert library.p5(t) == pytest.approx(npleg.legval(t, [0] * 5 + [1]), abs=1e-14)
            assert library.p32(t) == pytest.approx(scipy_p(3, 2, t), abs=1e-13)
        re_part, im_part = ctypes.c_double(), ctypes.c_double()
        library.y21(0.8, 2.2, ctypes.byref(re_part), ctypes.byref(im_part))
        expected = complex(scipy_y(2, 1, 0.8, 2.2))
        assert complex(re_part.value, im_part.value) == pytest.approx(expected, abs=1e-14)

    def test_fortran(self, tmp_path):
        compiler = shutil.which("gfortran")
        if compiler is None:
            pytest.skip("gfortran is not on PATH")
        functions = harmonic_functions("spherical_harmonic", [(0, 0), (2, -1), (3, 2)])
        code = codegen_functions(functions, language="fortran")
        program = "\n".join(
            [
                "module gen",
                "implicit none",
                "contains",
                code,
                "end module gen",
                "program main",
                "use gen",
                "implicit none",
                "print '(2ES26.17)', ph_Y_0_0(0.8d0, 2.2d0)",
                "print '(2ES26.17)', ph_Y_2_m1(0.8d0, 2.2d0)",
                "print '(2ES26.17)', ph_Y_3_2(0.8d0, 2.2d0)",
                "end program main",
            ]
        )
        source = tmp_path / "gen.f90"
        source.write_text(program, encoding="utf-8", newline="\n")
        executable = tmp_path / ("gen.exe" if sys.platform == "win32" else "gen")
        result = subprocess.run(  # noqa: S603
            [compiler, "-o", str(executable), str(source)],
            capture_output=True, text=True, check=False,
        )  # fmt: skip
        assert result.returncode == 0, result.stderr
        output = subprocess.run(  # noqa: S603
            [str(executable)], capture_output=True, text=True, check=True
        ).stdout.split("\n")
        y00 = float(output[0].split()[0])
        assert y00 == pytest.approx(scipy_y(0, 0, 0.8, 2.2).real, abs=1e-15)
        for line, (n, m) in zip(output[1:3], [(2, -1), (3, 2)], strict=True):
            re_part, im_part = (float(v) for v in line.split())
            expected = complex(scipy_y(n, m, 0.8, 2.2))
            assert complex(re_part, im_part) == pytest.approx(expected, abs=1e-14)
