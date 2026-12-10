"""Tests for ``polyharmonics.objects``: the object-oriented interface.

The objects are thin wrappers of the functional API, so their values are checked
against it, and also against independent references: ``numpy.polynomial.legendre``,
``scipy.special.lpmv`` and ``scipy.special.sph_harm_y`` (with the ``(-1)^m`` phase
correction of the library), mpmath, central finite differences and exact identities
(``conj(Y_n^m) = (-1)^m Y_n^{-m}``).
"""

import copy
import dataclasses
import math
import pickle
import warnings
import xml.etree.ElementTree as ET
from typing import Any, cast

import mpmath
import numpy as np
import pytest
from numpy.polynomial import legendre as npleg
from sympy import I, Rational, cos, exp, pi, simplify, sin, sqrt

from polyharmonics import associated_legendre, legendre, spherical_harmonic
from polyharmonics.expansion import SHCoeffs
from polyharmonics.objects import (
    REPR_MAX_DEGREE,
    AssociatedLegendreP,
    LegendreP,
    SphericalHarmonic,
)
from polyharmonics.symbols import phi, th, x

NORMS = ("unnormalized", "orthonormal", "4pi", "schmidt")
RNG = np.random.default_rng(20261210)
THETA = RNG.uniform(0.05, math.pi - 0.05, 7)
PHI = RNG.uniform(-math.pi, math.pi, 7)
XS = np.cos(THETA)


# --- independent references --------------------------------------------------------------


def _norm_factor(n, m, normalization):
    """Factor of the harmonic of a normalization relative to ``P_n^m(cos θ) e^{imφ}``."""
    if normalization == "unnormalized":
        return 1.0
    ortho = math.sqrt(
        (2 * n + 1) / (4 * math.pi) * math.factorial(n - m) / math.factorial(n + m)
    )
    return (
        ortho
        * {
            "orthonormal": 1.0,
            "4pi": math.sqrt(4 * math.pi),
            "schmidt": math.sqrt(4 * math.pi / (2 * n + 1)),
        }[normalization]
    )


def ref_complex(n, m, t, p, *, csphase=False, normalization="orthonormal"):
    """``Y_n^m`` of the library from scipy's ``lpmv`` (no phase: times (-1)^m)."""
    special = pytest.importorskip("scipy.special")
    a = abs(m)
    legendre_part = (-1) ** a * special.lpmv(a, n, np.cos(t))  # P_n^|m| without phase
    if m < 0:
        legendre_part = (
            (-1) ** a * math.factorial(n - a) / math.factorial(n + a) * legendre_part
        )
    value = _norm_factor(n, m, normalization) * legendre_part * np.exp(1j * m * p)
    return value * ((-1) ** m if csphase else 1)


def ref_sph_harm_y(n, m, t, p):
    """The orthonormal ``Y_n^m`` of the library from ``scipy.special.sph_harm_y``."""
    special = pytest.importorskip("scipy.special")
    return (-1) ** m * special.sph_harm_y(n, m, t, p)


def ref_real(n, m, t, p):
    """Orthonormal real harmonic from scipy: sqrt2 Re Y, Y_n^0, sqrt2 Im Y^{|m|}."""
    y = ref_sph_harm_y(n, abs(m), t, p)
    if m > 0:
        return math.sqrt(2) * y.real
    if m < 0:
        return math.sqrt(2) * y.imag
    return y.real


# --- construction, equality, hashing -----------------------------------------------------


def test_constructor_normalizes_integer_types():
    assert SphericalHarmonic(np.int64(3), np.int32(-2)) == SphericalHarmonic(3, -2)
    assert hash(SphericalHarmonic(np.int64(3), -2)) == hash(SphericalHarmonic(3, -2))
    assert type(SphericalHarmonic(np.int64(3), 1).n) is int
    assert LegendreP(np.uint8(4)) == LegendreP(4)
    assert AssociatedLegendreP(np.int16(2), 1) == AssociatedLegendreP(2, 1)
    assert SphericalHarmonic(1, 1, csphase=np.bool_(True)).csphase is True


def test_equality_is_structural():
    assert SphericalHarmonic(2, 1) == SphericalHarmonic(2, 1, normalization="orthonormal")
    assert SphericalHarmonic(2, 1) != SphericalHarmonic(2, 1, csphase=True)
    assert SphericalHarmonic(2, 1) != SphericalHarmonic(2, 1, real=True)
    assert SphericalHarmonic(2, 1) != SphericalHarmonic(2, -1)
    assert AssociatedLegendreP(2, 0) != LegendreP(2)
    assert SphericalHarmonic(2, 1) != AssociatedLegendreP(2, 1)
    assert SphericalHarmonic(2, 1) != "Y21"


def test_hash_set_and_dict():
    objects = [
        LegendreP(3),
        LegendreP(np.int64(3)),
        AssociatedLegendreP(3, 1),
        AssociatedLegendreP(3, 1, normalization="4pi"),
        SphericalHarmonic(3, 1),
        SphericalHarmonic(3, np.int64(1)),
        SphericalHarmonic(3, 1, real=True),
    ]
    assert len(set(objects)) == 5
    table = {SphericalHarmonic(2, 0): "zonal"}
    assert table[SphericalHarmonic(np.int64(2), 0)] == "zonal"


def test_hash_unchanged_by_cached_expression():
    Y = SphericalHarmonic(2, -1)
    before = hash(Y)
    _ = Y.expr
    assert "expr" in Y.__dict__
    assert hash(Y) == before
    assert Y == SphericalHarmonic(2, -1)


def test_frozen():
    Y = SphericalHarmonic(1, 0)
    with pytest.raises(dataclasses.FrozenInstanceError):
        Y.n = 2  # type: ignore[misc]
    with pytest.raises(dataclasses.FrozenInstanceError):
        LegendreP(1).n = 3  # type: ignore[misc]


def test_positional_only_and_validation():
    with pytest.raises(TypeError):
        SphericalHarmonic(n=1, m=0)  # type: ignore[call-arg]
    with pytest.raises(ValueError):
        LegendreP(-1)
    with pytest.raises(TypeError):
        LegendreP(2.0)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        AssociatedLegendreP(2, 1.5)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        SphericalHarmonic(2, 1, normalization="ortho")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        SphericalHarmonic(2, 1, csphase=1)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        SphericalHarmonic(2, 1, real="yes")  # type: ignore[arg-type]


def test_repr_is_evaluable_and_lazy():
    objects = [
        LegendreP(3),
        AssociatedLegendreP(4, -2, csphase=True, normalization="schmidt"),
        SphericalHarmonic(5, 3, real=True, normalization="4pi"),
    ]
    namespace = {
        "LegendreP": LegendreP,
        "AssociatedLegendreP": AssociatedLegendreP,
        "SphericalHarmonic": SphericalHarmonic,
    }
    for obj in objects:
        text = repr(obj)
        assert "expr" not in obj.__dict__ and "polar" not in obj.__dict__
        assert eval(text, namespace) == obj


def test_replace_and_pickle():
    Y = SphericalHarmonic(3, 2, normalization="schmidt")
    assert Y.replace(m=-2) == SphericalHarmonic(3, -2, normalization="schmidt")
    assert Y.replace(n=4, real=True) == SphericalHarmonic(
        4, 2, real=True, normalization="schmidt"
    )
    if hasattr(copy, "replace"):  # Python 3.13+
        assert copy.replace(Y, csphase=True) == SphericalHarmonic(
            3, 2, csphase=True, normalization="schmidt"
        )
    assert LegendreP(2).replace(n=5) == LegendreP(5)
    assert AssociatedLegendreP(2, 1).replace(m=0) == AssociatedLegendreP(2, 0)
    with pytest.raises(TypeError, match="unknown"):
        Y.replace(order=1)
    with pytest.raises(ValueError):
        Y.replace(normalization="bad")
    _ = Y.expr
    for obj in (Y, LegendreP(4), AssociatedLegendreP(3, -1)):
        clone = pickle.loads(pickle.dumps(obj))
        assert clone == obj and hash(clone) == hash(obj)


# --- symbolic expressions ----------------------------------------------------------------


def test_expressions_match_functional_api_and_are_cached():
    P = LegendreP(4)
    assert P.expr == legendre(4)
    assert P.polar == legendre(4, polar=True)
    assert P.expr is P.expr
    for norm in NORMS:
        Q = AssociatedLegendreP(3, -2, csphase=True, normalization=norm)
        assert Q.expr == associated_legendre(3, -2, csphase=True, normalization=norm)
        assert Q.polar == associated_legendre(
            3, -2, polar=True, csphase=True, normalization=norm
        )
        for real in (False, True):
            Y = SphericalHarmonic(3, -2, real=real, normalization=norm)
            assert Y.expr == spherical_harmonic(3, -2, real=real, normalization=norm)
            assert Y.polar is Y.expr
            assert Y.expr is Y.expr


def test_known_closed_forms():
    # Independent closed forms (no Condon-Shortley phase).
    assert simplify(LegendreP(3).expr - (5 * x**3 - 3 * x) / 2) == 0
    assert simplify(AssociatedLegendreP(2, 2).expr - 3 * (1 - x**2)) == 0
    expected = sqrt(6) / (4 * sqrt(pi)) * sin(th) * exp(I * phi)
    assert simplify(SphericalHarmonic(1, 1).expr - expected) == 0
    expected_real = sqrt(15) / (4 * sqrt(pi)) * sin(th) ** 2 * sin(2 * phi)
    assert simplify(SphericalHarmonic(2, -2, real=True).expr - expected_real) == 0
    assert simplify(SphericalHarmonic(1, 0).expr - sqrt(3) / (2 * sqrt(pi)) * cos(th)) == 0


# --- numeric evaluation ------------------------------------------------------------------


def test_legendre_values():
    for n in (0, 1, 5, 12):
        P = LegendreP(n)
        reference = npleg.legval(XS, [0] * n + [1])
        np.testing.assert_allclose(P(XS), reference, rtol=1e-12, atol=1e-14)
        np.testing.assert_allclose(P(THETA, polar=True), reference, rtol=1e-12, atol=1e-14)
        np.testing.assert_array_equal(P(XS), legendre(n, at=XS))
        assert isinstance(P(0.3), float)
    assert LegendreP(3)("1/3", backend="sympy") == Rational(-11, 27)
    value = LegendreP(3)("0.1", backend="mpmath", dps=30)
    with mpmath.workdps(40):
        assert abs(value - mpmath.legendre(3, mpmath.mpf("0.1"))) < mpmath.mpf(10) ** -28


def test_associated_legendre_values():
    special = pytest.importorskip("scipy.special")
    for n, m in [(0, 0), (3, 1), (4, -2), (6, 6), (5, -5)]:
        for norm in NORMS:
            for cs in (False, True):
                P = AssociatedLegendreP(n, m, csphase=cs, normalization=norm)
                np.testing.assert_array_equal(
                    P(XS),
                    associated_legendre(n, m, at=XS, csphase=cs, normalization=norm),
                )
        a = abs(m)
        reference = (-1) ** a * special.lpmv(a, n, XS)
        if m < 0:
            reference = (
                (-1) ** a * math.factorial(n - a) / math.factorial(n + a) * reference
            )
        P = AssociatedLegendreP(n, m)
        np.testing.assert_allclose(P(XS), reference, rtol=1e-11, atol=1e-13)
        np.testing.assert_allclose(P(THETA, polar=True), reference, rtol=1e-11, atol=1e-13)
        cs = AssociatedLegendreP(n, m, csphase=True)
        np.testing.assert_allclose(cs(XS), (-1) ** m * reference, rtol=1e-11, atol=1e-13)
    assert AssociatedLegendreP(2, 3)(0.4) == 0.0


def test_associated_legendre_options_pass_through():
    P = AssociatedLegendreP(4, 2, normalization="orthonormal")
    values = P(XS, diff_n=2, wrt="x")
    expected = associated_legendre(
        4, 2, at=XS, diff_n=2, wrt="x", normalization="orthonormal"
    )
    for got, want in zip(values, expected, strict=True):
        np.testing.assert_array_equal(got, want)
    # Hobson functions off the cut against mpmath (type 3, no phase).
    z = 1.7 + 0.4j
    got = AssociatedLegendreP(3, 2)(z, branch_cut=3)
    assert abs(got - complex(mpmath.legenp(3, 2, z, type=3))) < 1e-12 * abs(got)
    exact = AssociatedLegendreP(2, 1)(Rational(1, 2), backend="sympy")
    assert simplify(exact - 3 * Rational(1, 2) * sqrt(3) / 2) == 0


def test_spherical_harmonic_values_against_scipy():
    for n, m in [(0, 0), (1, 1), (2, -1), (4, 3), (5, -5), (7, 0)]:
        reference = ref_sph_harm_y(n, m, THETA, PHI)
        Y = SphericalHarmonic(n, m)
        np.testing.assert_allclose(Y(THETA, PHI), reference, rtol=1e-11, atol=1e-13)
        np.testing.assert_allclose(
            Y(theta=THETA, phi=PHI), reference, rtol=1e-11, atol=1e-13
        )
        cs = SphericalHarmonic(n, m, csphase=True)
        np.testing.assert_allclose(
            cs(THETA, PHI), (-1) ** m * reference, rtol=1e-11, atol=1e-13
        )
        S = SphericalHarmonic(n, m, real=True)
        np.testing.assert_allclose(S(THETA, PHI), ref_real(n, m, THETA, PHI), atol=1e-13)
        for norm in NORMS:
            for real in (False, True):
                obj = SphericalHarmonic(n, m, real=real, normalization=norm)
                np.testing.assert_array_equal(
                    obj(THETA, PHI),
                    spherical_harmonic(n, m, THETA, PHI, real=real, normalization=norm),
                )
            np.testing.assert_allclose(
                SphericalHarmonic(n, m, normalization=norm)(THETA, PHI),
                ref_complex(n, m, THETA, PHI, normalization=norm),
                rtol=1e-11,
                atol=1e-13,
            )
    assert isinstance(SphericalHarmonic(2, 1)(0.3, 0.2), complex)
    assert isinstance(SphericalHarmonic(2, 1, real=True)(0.3, 0.2), float)


def test_spherical_harmonic_call_options():
    Y = SphericalHarmonic(3, 2)
    values = Y(THETA, PHI, diff_n=1)
    expected = spherical_harmonic(3, 2, THETA, PHI, diff_n=1)
    np.testing.assert_array_equal(values[0], expected[0])
    np.testing.assert_array_equal(values[1], expected[1])
    value = Y("0.3", "0.2", backend="mpmath", dps=30)
    # m = 2 is even, so the Condon-Shortley phase of mpmath does not matter.
    with mpmath.workdps(40):
        reference = mpmath.spherharm(3, 2, mpmath.mpf("0.3"), mpmath.mpf("0.2"))
        assert abs(value - reference) < mpmath.mpf(10) ** -27
    with pytest.raises(TypeError, match="aliases"):
        Y(0.1, 0.2, theta=0.1)
    with pytest.raises(TypeError, match=r"\.expr"):
        Y()
    with pytest.raises(ValueError):
        Y(0.1)
    with pytest.raises(TypeError, match=r"\.expr"):
        LegendreP(2)(None)
    with pytest.raises(TypeError, match=r"\.expr"):
        AssociatedLegendreP(2, 1)(None)


def test_gradient_against_finite_differences():
    Y = SphericalHarmonic(3, 2)
    t, p, h = 0.7, 0.4, 1e-6
    d_theta, d_phi = Y.gradient(t, p)
    fd_theta = (Y(t + h, p) - Y(t - h, p)) / (2 * h)
    fd_phi = (Y(t, p + h) - Y(t, p - h)) / (2 * h) / math.sin(t)
    assert abs(d_theta - fd_theta) < 1e-8
    assert abs(d_phi - fd_phi) < 1e-8
    symbolic = Y.gradient()
    assert simplify(symbolic[0] - Y.diff(wrt="theta")) == 0


# --- derivatives -------------------------------------------------------------------------


def test_diff_matches_functional_api_and_finite_differences():
    P = AssociatedLegendreP(4, 1)
    for wrt in ("theta", "x"):
        for polar in (False, True):
            expected = associated_legendre(4, 1, polar=polar, diff_n=2, wrt=wrt)
            assert simplify(P.diff(1, wrt=wrt, polar=polar) - expected[1]) == 0
            assert simplify(P.diff(2, wrt=wrt, polar=polar) - expected[2]) == 0
    assert P.diff(0) == P.expr
    # Third derivative in x against numpy (P_4^1 = sqrt(1-x^2) P_4').
    Q = LegendreP(6)
    d3 = Q.diff(3)
    coefficients = npleg.legder([0] * 6 + [1], 3)
    for value in (-0.6, 0.1, 0.8):
        assert abs(float(d3.subs(x, value)) - npleg.legval(value, coefficients)) < 1e-12
    # dP/dθ of LegendreP equals -sin θ P'(cos θ).
    t = 0.9
    dtheta = float(Q.diff(wrt="theta", polar=True).subs(th, t))
    assert (
        abs(
            dtheta - (-math.sin(t) * npleg.legval(math.cos(t), npleg.legder([0] * 6 + [1])))
        )
        < 1e-12
    )
    with pytest.raises(ValueError):
        Q.diff(-1)
    with pytest.raises(ValueError):
        Q.diff(wrt="phi")  # type: ignore[arg-type]


def test_spherical_harmonic_diff():
    Y = SphericalHarmonic(3, -2)
    assert simplify(Y.diff(wrt="phi") - (-2) * I * Y.expr) == 0
    assert simplify(Y.diff(2, wrt="phi") + 4 * Y.expr) == 0
    S = SphericalHarmonic(3, 2, real=True)
    S_minus = SphericalHarmonic(3, -2, real=True)
    assert simplify(S.diff(wrt="phi") + 2 * S_minus.expr) == 0
    t, p, h = 0.8, 1.1, 1e-5
    d2 = complex(Y.diff(2).subs({th: t, phi: p}).evalf())
    fd = (Y(t + h, p) - 2 * Y(t, p) + Y(t - h, p)) / h**2
    assert abs(d2 - fd) < 1e-5
    with pytest.raises(ValueError):
        Y.diff(wrt="x")  # type: ignore[arg-type]


# --- arithmetic --------------------------------------------------------------------------


def test_linear_combination_pointwise():
    A = SphericalHarmonic(2, 1)
    B = SphericalHarmonic(3, -2)
    combo = 2 * A - 0.5j * B + A / 4
    assert isinstance(combo, SHCoeffs)
    expected = 2.25 * ref_sph_harm_y(2, 1, THETA, PHI) - 0.5j * ref_sph_harm_y(
        3, -2, THETA, PHI
    )
    np.testing.assert_allclose(combo(THETA, PHI), expected, rtol=1e-11, atol=1e-13)
    np.testing.assert_allclose(
        (-A)(THETA, PHI), -ref_sph_harm_y(2, 1, THETA, PHI), atol=1e-13
    )
    np.testing.assert_allclose(
        (+A)(THETA, PHI), ref_sph_harm_y(2, 1, THETA, PHI), atol=1e-13
    )
    np.testing.assert_allclose(
        (np.float64(3) * A)(THETA, PHI), 3 * ref_sph_harm_y(2, 1, THETA, PHI), atol=1e-12
    )
    np.testing.assert_allclose(
        (A * sqrt(2))(THETA, PHI),
        math.sqrt(2) * ref_sph_harm_y(2, 1, THETA, PHI),
        atol=1e-12,
    )
    # sympy scalars on the left (sympy's Expr.__mul__ must defer to __rmul__).
    np.testing.assert_allclose(
        (sqrt(2) * A)(THETA, PHI),
        math.sqrt(2) * ref_sph_harm_y(2, 1, THETA, PHI),
        atol=1e-12,
    )
    np.testing.assert_allclose(
        (Rational(1, 2) * A + I * B)(THETA, PHI),
        0.5 * ref_sph_harm_y(2, 1, THETA, PHI) + 1j * ref_sph_harm_y(3, -2, THETA, PHI),
        atol=1e-12,
    )


def test_sum_and_mixed_conventions():
    terms = [
        SphericalHarmonic(1, 1),
        SphericalHarmonic(2, -1, real=True),
        SphericalHarmonic(2, 2, csphase=True, normalization="4pi"),
        SphericalHarmonic(3, 0, normalization="unnormalized"),
    ]
    total = sum(terms)
    assert isinstance(total, SHCoeffs)
    assert total.real is False and total.normalization == "orthonormal"
    expected = (
        ref_sph_harm_y(1, 1, THETA, PHI)
        + ref_real(2, -1, THETA, PHI)
        + ref_complex(2, 2, THETA, PHI, csphase=True, normalization="4pi")
        + ref_complex(3, 0, THETA, PHI, normalization="unnormalized")
    )
    np.testing.assert_allclose(total(THETA, PHI), expected, rtol=1e-11, atol=1e-12)
    # Real harmonics first: the result is in the real basis.
    real_first = terms[1] + terms[0]
    assert real_first.real is True
    np.testing.assert_allclose(
        real_first(THETA, PHI),
        ref_real(2, -1, THETA, PHI) + ref_sph_harm_y(1, 1, THETA, PHI),
        atol=1e-12,
    )
    # With SHCoeffs on either side, and subtraction in both orders.
    c = SHCoeffs({(0, 0): 1.0})
    y00 = 1 / math.sqrt(4 * math.pi)
    np.testing.assert_allclose(
        (c + terms[0])(THETA, PHI), y00 + ref_sph_harm_y(1, 1, THETA, PHI), atol=1e-13
    )
    np.testing.assert_allclose(
        (terms[0] - c)(THETA, PHI), ref_sph_harm_y(1, 1, THETA, PHI) - y00, atol=1e-13
    )
    np.testing.assert_allclose(
        (c - terms[0])(THETA, PHI), y00 - ref_sph_harm_y(1, 1, THETA, PHI), atol=1e-13
    )
    np.testing.assert_allclose(
        (0 - terms[0])(THETA, PHI), -ref_sph_harm_y(1, 1, THETA, PHI), atol=1e-13
    )


def test_combinations_cancel_and_zero_harmonic():
    Y = SphericalHarmonic(2, 1)
    assert (Y - Y).allclose(SHCoeffs.zeros(2))
    zero = SphericalHarmonic(1, 3)
    assert zero(0.3, 0.2) == 0
    assert zero.to_shcoeffs() == SHCoeffs.zeros(1)
    np.testing.assert_allclose((zero + Y)(THETA, PHI), Y(THETA, PHI), atol=1e-14)
    assert Y.to_shcoeffs(L=4).L == 4


def test_unsupported_arithmetic():
    Y = SphericalHarmonic(1, 0)
    with pytest.raises(TypeError):
        Y * Y
    with pytest.raises(TypeError):
        Y * Y.to_shcoeffs()
    with pytest.raises(TypeError):
        np.ones(3) + Y
    with pytest.raises(TypeError):
        Y + np.ones(3)
    with pytest.raises(TypeError):
        Y + 1
    with pytest.raises(TypeError):
        Y * "2"
    with pytest.raises(TypeError):
        LegendreP(1) + LegendreP(2)
    with pytest.raises(TypeError):
        AssociatedLegendreP(1, 1) * 2


def test_conjugate_pointwise():
    for n, m in [(2, 1), (3, -2), (4, 3), (3, 0), (5, -5)]:
        for norm in NORMS:
            for cs in (False, True):
                Y = SphericalHarmonic(n, m, csphase=cs, normalization=norm)
                c = Y.conjugate()
                assert isinstance(c, SHCoeffs)
                assert (c.normalization, c.csphase, c.real) == (norm, cs, False)
                np.testing.assert_allclose(
                    c(THETA, PHI), np.conj(Y(THETA, PHI)), rtol=1e-11, atol=1e-13
                )
    # The exact identity conj(Y_n^m) = (-1)^m Y_n^{-m} (orthonormal).
    assert SphericalHarmonic(3, 1).conjugate().to_dict(nonzero=True) == {(3, -1): -1}
    # Unnormalized: (-1)^m (n+m)!/(n-m)! Y_n^{-m}.
    coefficient = SphericalHarmonic(3, 2, normalization="unnormalized").conjugate()[3, -2]
    assert abs(coefficient - 120) < 1e-12
    S = SphericalHarmonic(2, -1, real=True)
    assert S.conjugate() is S
    assert LegendreP(3).conjugate() == LegendreP(3)
    assert AssociatedLegendreP(3, 1).conjugate() == AssociatedLegendreP(3, 1)


# --- display -----------------------------------------------------------------------------


def test_latex():
    assert LegendreP(2).latex() == r"P_{2}(x) = \frac{3 x^{2}}{2} - \frac{1}{2}"
    assert (
        AssociatedLegendreP(2, 1).latex(note=False)
        == r"P_{2}^{1}(x) = 3 x \sqrt{1 - x^{2}}"
    )
    text = SphericalHarmonic(1, 1).latex(note=False)
    assert text.startswith(r"Y_{1}^{1}(\theta, \varphi) = ")
    assert r"e^{i \varphi}" in text
    assert SphericalHarmonic(1, -1, real=True).latex().startswith(r"S_{1}^{-1}")
    assert "Condon--Shortley" in SphericalHarmonic(1, 1, csphase=True).latex()
    assert (
        LegendreP(1).latex(polar=True) == r"P_{1}(\cos\theta) = \cos{\left(\theta \right)}"
    )


def test_repr_latex():
    text = SphericalHarmonic(2, 1)._repr_latex_()
    assert text.startswith("$") and text.endswith("$")
    assert r"Y_{2}^{1}(\theta, \varphi) = " in text and "orthonormal" in text
    assert LegendreP(3)._repr_latex_() == (
        r"$\displaystyle P_{3}(x) = \frac{5 x^{3}}{2} - \frac{3 x}{2}$"
    )
    assert (
        r"\bar{P}_{2}^{-1}(x)"
        in AssociatedLegendreP(2, -1, normalization="4pi")._repr_latex_()
    )


def test_reprs_skip_symbolic_work_for_high_degrees():
    n = REPR_MAX_DEGREE + 60
    for obj in (
        LegendreP(n),
        AssociatedLegendreP(n, 7, normalization="schmidt"),
        SphericalHarmonic(n, -9, real=True),
    ):
        latex = obj._repr_latex_()
        html = obj._repr_html_()
        repr(obj)
        assert "expr" not in obj.__dict__
        assert "=" not in latex.replace("=False", "")
        assert f"{{{n}}}" in latex
        ET.fromstring(html)
    assert "Schmidt" in AssociatedLegendreP(n, 7, normalization="schmidt")._repr_latex_()


@pytest.mark.parametrize(
    "obj",
    [
        LegendreP(0),
        LegendreP(4),
        AssociatedLegendreP(3, -2, csphase=True, normalization="4pi"),
        SphericalHarmonic(2, 1),
        SphericalHarmonic(3, -2, real=True, normalization="schmidt"),
    ],
)
def test_repr_html_is_ascii_xml_with_mathml(obj):
    html = obj._repr_html_()
    html.encode("ascii")
    root = ET.fromstring(html)
    assert root.tag == "div"
    maths = root.findall(".//{http://www.w3.org/1998/Math/MathML}math")
    assert len(maths) == 1
    assert maths[0].find(".//{http://www.w3.org/1998/Math/MathML}mo").text is not None
    assert "&lt;" not in html or "code" in html
    assert repr(obj).replace("'", "&#x27;") in html
    if not isinstance(obj, LegendreP):
        assert "Condon&#8211;Shortley" in html


# --- export ------------------------------------------------------------------------------


def test_to_function():
    f = LegendreP(3).to_function()
    np.testing.assert_allclose(f(XS), npleg.legval(XS, [0, 0, 0, 1]), atol=1e-14)
    g = AssociatedLegendreP(3, 2).to_function(polar=True)
    np.testing.assert_allclose(
        g(THETA), AssociatedLegendreP(3, 2)(THETA, polar=True), atol=1e-12
    )
    # m = 0 still takes (θ, φ).
    y = SphericalHarmonic(2, 0).to_function()
    np.testing.assert_allclose(
        y(THETA, PHI), ref_sph_harm_y(2, 0, THETA, PHI).real, rtol=1e-12, atol=1e-14
    )
    z = SphericalHarmonic(2, -1).to_function()
    np.testing.assert_allclose(z(THETA, PHI), ref_sph_harm_y(2, -1, THETA, PHI), atol=1e-13)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        LegendreP(5).to_function()


def test_codegen_python_runs():
    namespace: dict = {}
    exec(SphericalHarmonic(2, -1).codegen("python"), namespace)
    value = namespace["ph_Y_2_m1"](0.7, 0.3)
    assert abs(value - complex(ref_sph_harm_y(2, -1, 0.7, 0.3))) < 1e-13
    namespace = {}
    exec(SphericalHarmonic(1, 0, real=True).codegen("python", name="s10"), namespace)
    assert abs(namespace["s10"](0.4, 9.0) - ref_real(1, 0, 0.4, 9.0)) < 1e-14
    namespace = {}
    exec(LegendreP(0).codegen("python"), namespace)
    assert namespace["ph_P_0"](0.3) == 1.0
    namespace = {}
    exec(AssociatedLegendreP(3, -1).codegen("python", polar=True), namespace)
    assert (
        abs(namespace["ph_P_3_m1"](0.5) - AssociatedLegendreP(3, -1)(0.5, polar=True))
        < 1e-14
    )
    c_code = SphericalHarmonic(1, 1).codegen()
    assert "void ph_Y_1_1(double theta, double phi" in c_code
    assert "double ph_P_2(double x)" in LegendreP(2).codegen("c")
    assert "theta" in LegendreP(2).codegen("julia", polar=True)


def test_to_numpy():
    series = LegendreP(4).to_numpy()
    np.testing.assert_allclose(series(XS), LegendreP(4)(XS), atol=1e-14)
    combo = 2 * LegendreP(1).to_numpy() + LegendreP(3).to_numpy()
    np.testing.assert_allclose(combo(XS), 2 * XS + (5 * XS**3 - 3 * XS) / 2, atol=1e-14)


# --- plotting ----------------------------------------------------------------------------


def test_plot():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    try:
        fig = LegendreP(3).plot(resolution=50)
        line = fig.axes[0].get_lines()[0]
        np.testing.assert_allclose(
            line.get_ydata(), npleg.legval(line.get_xdata(), [0, 0, 0, 1]), atol=1e-12
        )
        fig = AssociatedLegendreP(3, 1, normalization="orthonormal").plot(polar=True)
        assert len(fig.axes[0].get_lines()) == 1
        fig = SphericalHarmonic(2, -1, real=True).plot(geometry="map", resolution=12)
        assert fig.axes[0].name == "mollweide"
        fig = SphericalHarmonic(2, 1).plot(part="abs", resolution=10)
        assert fig.axes
    finally:
        plt.close("all")


# --- regressions from the review ---------------------------------------------------------


def test_at_by_keyword():
    # Independent closed forms: P_2(x) = (3x² - 1)/2, P_2^1(x) = 3x sqrt(1 - x²).
    P = LegendreP(2)
    assert P(at=0.5) == pytest.approx(-0.125, rel=1e-15)
    assert P(at=0.5) == P(0.5)
    assert P(at=math.pi / 3, polar=True) == pytest.approx(-0.125, rel=1e-14)
    A = AssociatedLegendreP(2, 1)
    assert A(at=0.5) == pytest.approx(1.5 * math.sqrt(0.75), rel=1e-15)
    assert A(at=0.5) == A(0.5)
    values, derivative = A(at=0.5, diff_n=1, wrt="x")
    # d/dx [3x sqrt(1 - x²)] = 3 (1 - 2x²) / sqrt(1 - x²)
    assert derivative == pytest.approx(3 * 0.5 / math.sqrt(0.75), rel=1e-14)
    np.testing.assert_allclose(P(at=XS), npleg.legval(XS, [0, 0, 1]), rtol=1e-14)
    for obj in (P, A):
        call: Any = obj  # the overloads reject a missing point statically too
        with pytest.raises(TypeError):
            call()
        with pytest.raises(TypeError):
            call(at=None)


def _as_shcoeffs(value: object) -> SHCoeffs:
    assert isinstance(value, SHCoeffs)
    return value


def test_conj_alias():
    Y = SphericalHarmonic(2, 1)
    c = Y.conj()
    assert isinstance(c, SHCoeffs)
    assert c.allclose(_as_shcoeffs(Y.conjugate()))
    S = SphericalHarmonic(2, -1, real=True)
    assert S.conj() is S
    assert LegendreP(2).conj() == LegendreP(2)
    assert AssociatedLegendreP(2, 1).conj() == AssociatedLegendreP(2, 1)
    # numpy ufuncs are not supported (so that numpy scalars defer to the operators).
    with pytest.raises(TypeError):
        np.conj(Y)
    c = np.float64(2) * Y
    assert isinstance(c, SHCoeffs)
    np.testing.assert_allclose(
        c(THETA, PHI), 2 * ref_sph_harm_y(2, 1, THETA, PHI), rtol=1e-12, atol=1e-14
    )


def test_conjugate_helper_is_an_involution():
    # The helper behind SphericalHarmonic.conjugate (meant to become
    # SHCoeffs.conjugate): conjugating twice gives back the coefficients, and the
    # values are the conjugates of the values, in every convention.
    from polyharmonics.objects import _conjugate_shcoeffs

    a = RNG.normal(size=16) + 1j * RNG.normal(size=16)
    for real in (False, True):
        for norm in NORMS:
            for cs in (False, True):
                array = a.real if real else a
                c = SHCoeffs(array, real=real, csphase=cs, normalization=cast(Any, norm))
                once = _conjugate_shcoeffs(c)
                assert (once.real, once.csphase, once.normalization) == (real, cs, norm)
                assert _conjugate_shcoeffs(once).allclose(c)
                np.testing.assert_allclose(
                    once(THETA, PHI), np.conj(c(THETA, PHI)), rtol=1e-11, atol=1e-12
                )


def test_division_by_zero():
    sympy = pytest.importorskip("sympy")
    Y = SphericalHarmonic(2, 1)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for zero in (0, 0.0, 0j, np.float64(0), np.int64(0), sympy.S(0), sympy.S(0.0)):
            with pytest.raises(ZeroDivisionError):
                Y / zero
        c = Y / sympy.Rational(1, 2)
    np.testing.assert_allclose(
        c(THETA, PHI), 2 * ref_sph_harm_y(2, 1, THETA, PHI), rtol=1e-12, atol=1e-14
    )


def test_plot_zero_harmonic_raises_clearly():
    # Raised before importing the plotting module: no matplotlib needed.
    with pytest.raises(ValueError, match="identically zero"):
        SphericalHarmonic(1, 3).plot()
    with pytest.raises(ValueError, match="identically zero"):
        SphericalHarmonic(2, -3, real=True).plot(geometry="map")
