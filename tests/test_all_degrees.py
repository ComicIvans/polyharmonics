"""Tests for the all-degrees functions (``polyharmonics.all_degrees``, A4 and B5).

The references are independent of the all-degrees kernel: the single-(n, m) functions
(a different recurrence code path), ``scipy.special`` (``assoc_legendre_p_all`` and
``sph_harm_y_all``, which include the Condon-Shortley phase), mpmath at high precision
(``legenp`` also includes the phase), exact sympy expressions and Gauss-Legendre
quadrature for the orthonormality.
"""

import math
import warnings
from functools import cache
from itertools import product

import mpmath
import numpy as np
import pytest
import scipy
import scipy.special as sp
import sympy

from polyharmonics import (
    associated_legendre,
    associated_legendre_all,
    legendre,
    legendre_all,
    lm_from_index,
    lm_index,
    real_spherical_harmonic,
    spherical_harmonic,
    spherical_harmonic_all,
    synthesize,
)
from polyharmonics.conventions import NORMALIZATIONS
from polyharmonics.symbols import x as sympy_x

RNG = np.random.default_rng(20261209)
X_IN = np.concatenate([[-1.0, -0.5, 0.0, 0.3, 1.0], RNG.uniform(-1, 1, 6)])
TH_IN = np.concatenate([[0.0, 0.4, np.pi / 2, 2.5, np.pi, -0.8], RNG.uniform(0, np.pi, 5)])
PHI_IN = RNG.uniform(0, 2 * np.pi, TH_IN.size)
CONVENTIONS = list(product(NORMALIZATIONS, (False, True)))
L_SMALL = 12


SCIPY_VERSION = tuple(int(part) for part in scipy.__version__.split(".")[:2])


def scipy_phase(L):
    """``(-1)^m`` on the scipy layout ``(L+1, 2L+1)`` (negative m wrapped)."""
    ms = np.arange(2 * L + 1)
    ms = np.where(ms > L, ms - (2 * L + 1), ms)
    return np.where(ms % 2 == 1, -1.0, 1.0)


# --- index helpers ----------------------------------------------------------------------


def test_lm_index_round_trip():
    i = 0
    for n in range(31):
        for m in range(-n, n + 1):
            assert lm_index(n, m) == i
            assert lm_from_index(i) == (n, m)
            i += 1
    assert lm_index(np.int64(3), np.int32(-2)) == 10


@pytest.mark.parametrize(
    ("call", "error"),
    [
        (lambda: lm_index(2, 3), ValueError),
        (lambda: lm_index(-1, 0), ValueError),
        (lambda: lm_index(2.0, 1), TypeError),
        (lambda: lm_from_index(-1), ValueError),
        (lambda: lm_from_index(1.5), TypeError),
    ],
)
def test_lm_index_errors(call, error):
    with pytest.raises(error):
        call()


# --- legendre_all -----------------------------------------------------------------------


@pytest.mark.parametrize("polar", [False, True])
def test_legendre_all_matches_legendre(polar):
    points = TH_IN if polar else np.concatenate([X_IN, [1.5, -2.0]])
    values = legendre_all(40, at=points, polar=polar)
    assert values.shape == (41, points.size)
    for n in range(41):
        np.testing.assert_allclose(
            values[n], legendre(n, at=points, polar=polar), rtol=1e-13, atol=1e-14
        )
    assert legendre_all(3, at=0.25).shape == (4,)


@pytest.mark.parametrize("polar", [False, True])
def test_legendre_all_symbolic(polar):
    pols = legendre_all(10, polar=polar)
    assert len(pols) == 11
    for n, pol in enumerate(pols):
        assert pol == legendre(n, polar=polar)


# --- associated_legendre_all ------------------------------------------------------------


@pytest.mark.parametrize(("normalization", "csphase"), CONVENTIONS)
@pytest.mark.parametrize("polar", [False, True])
def test_associated_all_matches_single(normalization, csphase, polar):
    points = TH_IN if polar else X_IN
    values = associated_legendre_all(
        L_SMALL, at=points, polar=polar, csphase=csphase, normalization=normalization
    )
    assert values.shape == ((L_SMALL + 1) ** 2, points.size)
    for n in range(L_SMALL + 1):
        for m in range(-n, n + 1):
            ref = associated_legendre(
                n, m, at=points, polar=polar, csphase=csphase, normalization=normalization
            )
            scale = max(1.0, float(np.max(np.abs(ref))))
            np.testing.assert_allclose(
                values[lm_index(n, m)], ref, rtol=1e-12, atol=1e-13 * scale
            )


def test_associated_all_matches_scipy():
    L = 20
    x = X_IN
    ref = sp.assoc_legendre_p_all(L, L, x)[0]
    ours = associated_legendre_all(L, at=x, layout="scipy", csphase=True)
    assert ours.shape == ref.shape
    np.testing.assert_allclose(ours, ref, rtol=1e-11, atol=1e-11 * np.max(np.abs(ref)))
    # Without the phase: (-1)^m times scipy; normalized: scipy's norm=True.
    ours = associated_legendre_all(L, at=x, layout="scipy", normalization="orthonormal")
    ref = sp.assoc_legendre_p_all(L, L, x, norm=True)[0] * scipy_phase(L)[:, None]
    if SCIPY_VERSION < (1, 18):
        # SciPy 1.15-1.17 return unnormalized values at x = ±1 with norm=True; the
        # exact ones are 0 for m != 0 and (±1)^n sqrt((2n+1)/2) for m = 0.
        ends = np.abs(x) == 1
        ref[:, :, ends] = 0.0
        n = np.arange(L + 1)[:, None]
        ref[:, 0, ends] = np.sqrt((2 * n + 1) / 2) * np.sign(x[ends]) ** n
    np.testing.assert_allclose(ours, ref, rtol=1e-12, atol=1e-13)


def test_layouts_are_consistent():
    L = 7
    kwargs = dict(at=X_IN, normalization="schmidt", csphase=True)
    packed = associated_legendre_all(L, **kwargs)
    square = associated_legendre_all(L, layout="square", **kwargs)
    wrapped = associated_legendre_all(L, layout="scipy", **kwargs)
    assert square.shape == wrapped.shape == (L + 1, 2 * L + 1, X_IN.size)
    for n in range(L + 1):
        for m in range(-L, L + 1):
            if abs(m) <= n:
                np.testing.assert_array_equal(square[n, m + L], packed[lm_index(n, m)])
                np.testing.assert_array_equal(wrapped[n, m], packed[lm_index(n, m)])
            else:
                assert not np.any(square[n, m + L])
                assert not np.any(wrapped[n, m])


def test_out_argument():
    L = 5
    out = np.full(((L + 1) ** 2, X_IN.size), np.nan)
    result = associated_legendre_all(L, at=X_IN, out=out)
    assert result is out
    np.testing.assert_array_equal(out, associated_legendre_all(L, at=X_IN))
    square = np.full((L + 1, 2 * L + 1, X_IN.size), np.nan)
    associated_legendre_all(L, at=X_IN, out=square, layout="square")
    np.testing.assert_array_equal(
        square, associated_legendre_all(L, at=X_IN, layout="square")
    )
    with pytest.raises(ValueError, match="out"):
        associated_legendre_all(L, at=X_IN, out=np.zeros(3))
    with pytest.raises(ValueError, match="out"):
        associated_legendre_all(L, at=X_IN, out=out.astype(np.float32))
    with pytest.raises(TypeError, match="out"):
        associated_legendre_all(L, out=out)


@pytest.mark.parametrize(("normalization", "csphase"), CONVENTIONS)
@pytest.mark.parametrize("polar", [False, True])
def test_associated_all_symbolic(normalization, csphase, polar):
    L = 6
    exprs = associated_legendre_all(
        L, polar=polar, csphase=csphase, normalization=normalization
    )
    assert set(exprs) == {(n, m) for n in range(L + 1) for m in range(-n, n + 1)}
    for (n, m), expr in exprs.items():
        ref = associated_legendre(
            n, m, polar=polar, csphase=csphase, normalization=normalization
        )
        assert expr == ref or sympy.expand(expr - ref) == 0, (n, m)


# --- spherical_harmonic_all -------------------------------------------------------------


@pytest.mark.parametrize(("normalization", "csphase"), CONVENTIONS)
@pytest.mark.parametrize("real", [False, True])
def test_spherical_all_matches_single(normalization, csphase, real):
    values = spherical_harmonic_all(
        L_SMALL, TH_IN, PHI_IN, real=real, csphase=csphase, normalization=normalization
    )
    assert values.dtype == (np.float64 if real else np.complex128)
    for n in range(L_SMALL + 1):
        for m in range(-n, n + 1):
            ref = spherical_harmonic(
                n, m, TH_IN, PHI_IN, real=real, csphase=csphase, normalization=normalization
            )
            scale = max(1.0, float(np.max(np.abs(ref))))
            np.testing.assert_allclose(
                values[lm_index(n, m)], ref, rtol=1e-12, atol=1e-13 * scale
            )


def test_spherical_all_matches_scipy():
    L = 25
    th, phi = TH_IN[TH_IN >= 0], PHI_IN[TH_IN >= 0]
    ref = sp.sph_harm_y_all(L, L, th, phi)
    ours = spherical_harmonic_all(L, th, phi, layout="scipy", csphase=True)
    np.testing.assert_allclose(ours, ref, rtol=1e-11, atol=1e-12)
    ours = spherical_harmonic_all(L, th, phi, layout="scipy")
    np.testing.assert_allclose(ours, ref * scipy_phase(L)[:, None], rtol=1e-11, atol=1e-12)


def test_spherical_all_broadcasting_and_theta_alias():
    th = np.array([[0.1], [0.7], [2.0]])
    phi = np.array([[0.0, 1.0, 2.0, 3.0]])
    values = spherical_harmonic_all(3, theta=th, phi=phi, layout="square")
    assert values.shape == (4, 7, 3, 4)
    np.testing.assert_allclose(values[3, 3 + 2], spherical_harmonic(3, 2, th, phi))
    with pytest.raises(TypeError):
        spherical_harmonic_all(3, th, phi, theta=th)
    with pytest.raises(ValueError):
        spherical_harmonic_all(3, th)
    with pytest.raises(ValueError, match="broadcastable"):
        spherical_harmonic_all(3, np.zeros(3), np.zeros(4))
    scalar = spherical_harmonic_all(2, 0.3, 1.0)
    assert scalar.shape == (9,)


@pytest.mark.parametrize("real", [False, True])
def test_spherical_all_symbolic(real):
    exprs = spherical_harmonic_all(4, real=real, normalization="4pi", csphase=True)
    for (n, m), expr in exprs.items():
        ref = spherical_harmonic(n, m, real=real, normalization="4pi", csphase=True)
        assert expr == ref or sympy.expand(expr - ref) == 0, (n, m)


def test_orthonormality_by_quadrature():
    """``∫ Y_i conj(Y_j) dΩ = δ_ij`` (complex) and the same for the real harmonics."""
    L = 10
    nodes, weights = np.polynomial.legendre.leggauss(L + 2)
    th = np.arccos(nodes)
    phi = 2 * np.pi * np.arange(2 * L + 2) / (2 * L + 2)
    tt, pp = np.meshgrid(th, phi, indexing="ij")
    w = (weights[:, None] * np.full(phi.size, 2 * np.pi / phi.size)).ravel()
    for real in (False, True):
        y = spherical_harmonic_all(L, tt.ravel(), pp.ravel(), real=real)
        gram = (y * w) @ y.conj().T
        np.testing.assert_allclose(gram, np.eye((L + 1) ** 2), atol=1e-12)


# --- large degree and extended exponent (B5) --------------------------------------------


def _mp_unnormalized(n, m, th):
    """``P_n^m(cos θ)`` (no CS phase, ``0 <= m <= n``) in mpmath arithmetic.

    Unnormalized three-term recurrence ``(l-m+1) P_{l+1}^m = (2l+1) x P_l^m -
    (l+m) P_{l-1}^m`` from ``P_m^m = (2m-1)!! sin^m θ``: a different formula from the
    normalized kernel of the library, with 50 digits and an unbounded exponent.
    """
    x, s = mpmath.cos(th), mpmath.sin(th)
    p_prev = mpmath.fac2(2 * m - 1) * s**m
    if n == m:
        return p_prev
    p = (2 * m + 1) * x * p_prev
    for ell in range(m + 1, n):
        p_prev, p = p, ((2 * ell + 1) * x * p - (ell + m) * p_prev) / (ell - m + 1)
    return p


def _mp_normalized(n, m, theta_deg, normalization):
    """Reference ``P_n^m(cos θ)`` (no CS phase) in a normalization, with mpmath."""
    with mpmath.workdps(50):
        value = _mp_unnormalized(n, m, mpmath.radians(theta_deg))
        ratio = mpmath.factorial(n - m) / mpmath.factorial(n + m)
        delta = 1 if m == 0 else 2
        factor = {
            "orthonormal": mpmath.sqrt((2 * n + 1) * ratio / 2),
            "4pi": mpmath.sqrt(delta * (2 * n + 1) * ratio),
            "schmidt": mpmath.sqrt(delta * ratio),
        }[normalization]
        return float(factor * value)


def test_mpmath_reference_agrees_with_legenp():
    """The recurrence reference against mpmath's hypergeometric ``legenp``."""
    with mpmath.workdps(50):
        for n, m, theta in [(40, 7, 0.3), (300, 120, 1.1), (3000, 500, 11.5)]:
            th = mpmath.radians(theta) if theta > 2 else mpmath.mpf(theta)
            ref = (-1) ** m * mpmath.legenp(n, m, mpmath.cos(th))
            assert abs(_mp_unnormalized(n, m, th) / ref - 1) < mpmath.mpf(10) ** -30


def test_extended_exponent_high_degree():
    """P̄_3000^500 at θ = 11.5°: the seed sin^500 θ ≈ 1e-350 underflows a plain float."""
    p = associated_legendre_all(
        3000, at=np.radians(11.5), polar=True, normalization="orthonormal"
    )
    assert np.all(np.isfinite(p))
    value = p[lm_index(3000, 500)]
    assert value != 0.0
    assert value == pytest.approx(_mp_normalized(3000, 500, 11.5, "orthonormal"), rel=1e-11)
    for n, m in [(3000, 0), (3000, 1), (3000, 2999), (2500, 1200), (1777, 333)]:
        assert p[lm_index(n, m)] == pytest.approx(
            _mp_normalized(n, m, 11.5, "orthonormal"), rel=1e-10, abs=1e-14
        ), (n, m)


@pytest.mark.parametrize("normalization", ["4pi", "schmidt"])
def test_extended_exponent_other_normalizations(normalization):
    p = associated_legendre_all(
        2000, at=np.radians([1.0, 30.0]), polar=True, normalization=normalization
    )
    assert np.all(np.isfinite(p))
    for (n, m), k in product([(2000, 600), (2000, 15), (1500, 1499)], range(2)):
        theta = [1.0, 30.0][k]
        assert p[lm_index(n, m), k] == pytest.approx(
            _mp_normalized(n, m, theta, normalization), rel=1e-10, abs=1e-300
        ), (n, m, theta)


def test_spherical_all_large_degree_finite():
    th = np.array([0.0, 0.3, np.pi / 2])
    y = spherical_harmonic_all(2000, th, np.array([0.1, 1.0, 2.0]))
    assert y.shape == (2001**2, 3)
    assert np.all(np.isfinite(y))
    # Spot checks against the single-(n, m) function.
    for n, m in [(2000, 0), (2000, -700), (1999, 1999), (1234, 56)]:
        np.testing.assert_allclose(
            y[lm_index(n, m)],
            spherical_harmonic(n, m, th, np.array([0.1, 1.0, 2.0])),
            rtol=1e-10,
            atol=1e-14,
        )
    # Addition theorem: Σ_m |Y_n^m|^2 = (2n+1)/(4π) for every point.
    for n in (0, 1, 500, 2000):
        block = y[n * n : (n + 1) ** 2]
        np.testing.assert_allclose(
            np.sum(np.abs(block) ** 2, axis=0), (2 * n + 1) / (4 * math.pi), rtol=1e-10
        )


def test_unnormalized_overflow_is_inf_not_nan():
    p = associated_legendre_all(200, at=np.array([0.3]))
    assert not np.any(np.isnan(p))
    assert np.isinf(p[lm_index(200, 200)]).all()
    assert np.isfinite(p[lm_index(200, 0)]).all()


# --- synthesize -------------------------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
def test_synthesize_matches_explicit_sum(real):
    L = 9
    coeffs = RNG.normal(size=(L + 1) ** 2) + (0 if real else 1j) * RNG.normal(
        size=(L + 1) ** 2
    )
    y = spherical_harmonic_all(L, TH_IN, PHI_IN, real=real, normalization="schmidt")
    ref = coeffs @ y
    values = synthesize(coeffs, TH_IN, PHI_IN, real=real, normalization="schmidt")
    np.testing.assert_allclose(values, ref, rtol=1e-12, atol=1e-12)
    if real:
        assert values.dtype == np.float64


def test_synthesize_dict_and_scalars():
    c = {(2, 1): 1.5, (0, 0): sympy.Rational(1, 2), (3, -3): 2.0}
    th, phi = 0.7, 1.9
    ref = sum(float(v) * spherical_harmonic(n, m, th, phi) for (n, m), v in c.items())
    value = synthesize(c, th, phi)
    assert isinstance(value, complex)
    assert value == pytest.approx(ref, rel=1e-13)
    ref_real = sum(
        float(v) * real_spherical_harmonic(n, m, th, phi) for (n, m), v in c.items()
    )
    value = synthesize(c, theta=th, phi=phi, real=True)
    assert isinstance(value, float)
    assert value == pytest.approx(ref_real, rel=1e-13)


@pytest.mark.parametrize(
    ("coeffs", "error"),
    [
        ([1.0, 2.0], ValueError),
        (np.zeros((4, 2)), ValueError),
        ({}, ValueError),
        ({(1, 2): 1.0}, ValueError),
        ({1: 1.0}, TypeError),
        (["a"] * 4, TypeError),
    ],
)
def test_synthesize_errors(coeffs, error):
    with pytest.raises(error):
        synthesize(coeffs, 0.1, 0.2)


def test_synthesize_needs_angles():
    # A missing angle is a ValueError, as in spherical_harmonic and the other functions.
    for call in (
        lambda: synthesize([1.0], 0.1),
        lambda: synthesize([1.0], theta=0.1),
        lambda: synthesize([1.0], phi=0.2),
        lambda: synthesize([1.0]),
    ):
        with pytest.raises(ValueError, match=r"th \(or theta\) and phi"):
            call()


def test_synthesize_unnormalized_beyond_the_float_range():
    # The unnormalized harmonics of high degree overflow to inf: zero coefficients must
    # not turn them into NaN (0 * inf).
    L = 200
    coeffs = np.zeros((L + 1) ** 2)
    coeffs[:4] = [1.0, 0.5, -0.25, 2.0]
    th_values, phi_values = np.array([0.0, 1.0, 2.0]), np.array([0.0, 0.3, 2.0])
    for real in (False, True):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            got = synthesize(
                coeffs, th_values, phi_values, real=real, normalization="unnormalized"
            )
        ref = synthesize(
            coeffs[:4], th_values, phi_values, real=real, normalization="unnormalized"
        )
        np.testing.assert_allclose(got, ref, rtol=1e-14)


@pytest.mark.parametrize("real", [False, True])
def test_unnormalized_harmonics_all_beyond_the_float_range(real):
    # Values that overflow to inf times an exact zero of the phase (sin 0) are 0, not
    # NaN, and the complex ones at φ = 0 have an exactly zero imaginary part.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        values = spherical_harmonic_all(
            200, [1.0, 0.5], [0.0, 0.0], real=real, normalization="unnormalized"
        )
    assert not np.any(np.isnan(values)) and np.any(np.isinf(values))
    if real:
        for n in range(201):
            np.testing.assert_array_equal(values[n * n : n * n + n], 0.0)  # m < 0
    else:
        np.testing.assert_array_equal(values.imag, 0.0)


@cache
def _legendre_derivative_coefficients(n, a):
    """Exact coefficients ``(p, q)`` of ``d^a P_n/dx^a`` from sympy's polynomial."""
    derivative = sympy.Poly(sympy.diff(sympy.legendre(n, sympy_x), sympy_x, a), sympy_x)
    return [(int(c.p), int(c.q)) for c in derivative.all_coeffs()]


@pytest.mark.parametrize("k", [6, 9, 12, 14])
def test_all_degrees_accurate_near_the_poles(k):
    # sqrt(1 - x^2) is computed without cancellation near x = ±1.
    points = np.array([1 - 10.0**-k, -(1 - 10.0**-k)])
    values = associated_legendre_all(60, at=points, normalization="orthonormal")
    for n, m in [(1, 1), (5, 3), (50, 49), (60, -7)]:
        # P_n^m = (1 - x^2)^(m/2) d^m P_n/dx^m from sympy's exact polynomial, at 80 digits.
        a = abs(m)
        coefficients = _legendre_derivative_coefficients(n, a)
        with mpmath.workdps(80):
            factor = mpmath.sqrt(
                mpmath.mpf(2 * n + 1)
                / 2
                * mpmath.factorial(n - a)
                / mpmath.factorial(n + a)
            )
            sign = (-1) ** a if m < 0 else 1
            for j, xv in enumerate(points):
                point = mpmath.mpf(xv)
                q = mpmath.polyval([mpmath.mpf(p) / d for p, d in coefficients], point)
                ref = sign * factor * ((1 - point) * (1 + point)) ** (mpmath.mpf(a) / 2) * q
                got = values[lm_index(n, m), j]
                assert abs(got - ref) <= 1e-14 * abs(ref) + 1e-300, (n, m, xv)


@pytest.mark.parametrize(
    "call",
    [
        lambda: legendre_all(2, at=0.1, xp="numpy"),
        lambda: legendre_all(2, xp="numpy"),
        lambda: associated_legendre_all(2, at=0.1, xp=1),
        lambda: associated_legendre_all(2, xp=object()),
        lambda: spherical_harmonic_all(2, 0.1, 0.2, xp="numpy"),
        lambda: spherical_harmonic_all(2, xp="numpy"),
    ],
)
def test_xp_must_be_a_namespace(call):
    with pytest.raises(TypeError, match="xp must be"):
        call()


# --- validation -------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("call", "error"),
    [
        (lambda: associated_legendre_all(-1, at=0.1), ValueError),
        (lambda: associated_legendre_all(2.0, at=0.1), TypeError),
        (lambda: associated_legendre_all(2, at=1.5), ValueError),
        (lambda: associated_legendre_all(2, at=0.1, layout="dense"), ValueError),
        (lambda: associated_legendre_all(2, at=0.1, normalization="ortho"), ValueError),
        (lambda: associated_legendre_all(2, at=0.1, polar=1), TypeError),
        (lambda: associated_legendre_all(2, at="0.1"), TypeError),
        (lambda: spherical_harmonic_all(2, 0.1, 0.2, real=1), TypeError),
        (lambda: legendre_all(-3, at=0.1), ValueError),
        (lambda: legendre_all(3, at=0.1, polar=None), TypeError),
    ],
)
def test_validation(call, error):
    with pytest.raises(error):
        call()


def test_degree_zero_outside_interval():
    # Only P_0^0 = 1: any x is valid.
    np.testing.assert_array_equal(associated_legendre_all(0, at=[2.0, -3.0]), [[1.0, 1.0]])
