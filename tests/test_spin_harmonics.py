"""Tests of polyharmonics.spin_harmonics against independent references.

The references are an mpmath implementation of Goldberg's explicit sum (Goldberg et
al. 1967, in the form of Wikipedia's "Spin-weighted spherical harmonics", with exact
integer combinatorics), scipy's ``sph_harm_y`` for ``s = 0``, published closed forms of
``₋₂Y_2^m``, Gauss-Legendre quadrature (numpy) for the orthonormality, and the
differential definition of ð and ð̄.
"""

from __future__ import annotations

import inspect
import math
import random
import tracemalloc

import mpmath
import numpy as np
import pytest
from sympy import I, Integer, cos, exp, lambdify, pi, simplify, sin, sqrt

from polyharmonics.spherical_harmonics import spherical_harmonic
from polyharmonics.spin_harmonics import eth, eth_bar, spin_weighted_harmonic
from polyharmonics.symbols import phi as PHI
from polyharmonics.symbols import th as TH

# Most of the time of lambdify goes into writing the expression into the docstring of
# the function it returns: skip it where sympy allows (docstring_limit, sympy >= 1.13).
_NO_DOCSTRING = (
    {"docstring_limit": 0}
    if "docstring_limit" in inspect.signature(lambdify).parameters
    else {}
)

# --- independent reference --------------------------------------------------------------


def goldberg(s: int, n: int, m: int, theta: float, phi: float, dps: int = 40) -> complex:
    """Goldberg's ``ₛY_n^m`` (Condon-Shortley convention) evaluated in mpmath.

    ``(-1)^m sqrt((n+m)!(n-m)!(2n+1) / (4π (n+s)!(n-s)!)) sin^{2n}(θ/2)
    Σ_r C(n-s, r) C(n+s, r+s-m) (-1)^{n-r-s} e^{imφ} cot^{2r+s-m}(θ/2)``, with
    ``sin^{2n} cot^k = sin^{2n-k} cos^k`` so that the poles are not special.
    """
    if abs(s) > n or abs(m) > n:
        return 0j
    with mpmath.workdps(dps):
        t = mpmath.mpf(theta) / 2
        c, sn = mpmath.cos(t), mpmath.sin(t)
        total = mpmath.mpf(0)
        for r in range(0, n - s + 1):
            k = r + s - m
            if k < 0 or k > n + s:
                continue
            power = 2 * r + s - m
            total += (
                math.comb(n - s, r)
                * math.comb(n + s, k)
                * (-1) ** (n - r - s)
                * c**power
                * sn ** (2 * n - power)
            )
        prefactor = (-1) ** m * mpmath.sqrt(
            mpmath.mpf(math.factorial(n + m) * math.factorial(n - m) * (2 * n + 1))
            / (4 * mpmath.pi * math.factorial(n + s) * math.factorial(n - s))
        )
        value = prefactor * total * mpmath.expj(m * mpmath.mpf(phi))
        return complex(value)


def library_reference(
    s: int, n: int, m: int, theta: float, phi: float, dps: int = 40
) -> complex:
    """The convention of the library: ``(-1)^m`` times Goldberg's harmonic."""
    return (-1) ** m * goldberg(s, n, m, theta, phi, dps)


POINTS = [
    (0.0, 0.0),
    (0.3, 1.1),
    (1.2, -2.0),
    (math.pi / 2, 0.7),
    (2.9, 4.0),
    (math.pi, 2.5),
]


# --- s = 0 ------------------------------------------------------------------------------


@pytest.mark.parametrize("n", range(5))
def test_spin_zero_is_spherical_harmonic_symbolic(n):
    for m in range(-n, n + 1):
        assert spin_weighted_harmonic(0, n, m) == spherical_harmonic(n, m)
        assert spin_weighted_harmonic(0, n, m, csphase=True) == spherical_harmonic(
            n, m, csphase=True
        )


def test_spin_zero_matches_scipy():
    special = pytest.importorskip("scipy.special")
    rng = np.random.default_rng(1)
    th = rng.uniform(0, np.pi, 20)
    ph = rng.uniform(0, 2 * np.pi, 20)
    for n in range(5):
        for m in range(-n, n + 1):
            expected = (-1) ** m * special.sph_harm_y(n, m, th, ph)
            got = spin_weighted_harmonic(0, n, m, th, ph)
            np.testing.assert_allclose(got, expected, rtol=0, atol=1e-13)
            got_cs = spin_weighted_harmonic(0, n, m, th, ph, csphase=True)
            np.testing.assert_allclose(
                got_cs, special.sph_harm_y(n, m, th, ph), rtol=0, atol=1e-13
            )


# --- comparison with Goldberg's sum -----------------------------------------------------


@pytest.mark.parametrize("n", range(7))
def test_numeric_matches_goldberg(n):
    th = np.array([p[0] for p in POINTS])
    ph = np.array([p[1] for p in POINTS])
    for s in range(-n, n + 1):
        for m in range(-n, n + 1):
            expected = np.array(
                [library_reference(s, n, m, t, p) for t, p in POINTS], dtype=complex
            )
            np.testing.assert_allclose(
                spin_weighted_harmonic(s, n, m, th, ph), expected, rtol=0, atol=1e-13
            )
            np.testing.assert_allclose(
                spin_weighted_harmonic(s, n, m, th, ph, csphase=True),
                (-1) ** m * expected,
                rtol=0,
                atol=1e-13,
            )


@pytest.mark.parametrize("n", range(6))
def test_symbolic_matches_goldberg(n):
    for s in range(-n, n + 1):
        for m in range(-n, n + 1):
            expr = spin_weighted_harmonic(s, n, m)
            assert expr.free_symbols <= {TH, PHI}
            # The expression evaluated in 30-digit mpmath (as in _residual_is_zero):
            # the same values as evalf(30, subs=...), at a fraction of the cost.
            function = lambdify((TH, PHI), expr, modules="mpmath", **_NO_DOCSTRING)
            for t, p in POINTS[1:5]:
                with mpmath.workdps(30):
                    value = complex(function(mpmath.mpf(t), mpmath.mpf(p)))
                assert abs(value - library_reference(s, n, m, t, p)) < 1e-14


def test_high_degree_matches_goldberg():
    n = 40
    for s, m in [(-2, 3), (1, -17), (2, 40), (-3, 0), (5, -5)]:
        for t, p in [(0.2, 0.4), (1.3, 2.2), (2.8, -1.0)]:
            got = spin_weighted_harmonic(s, n, m, t, p)
            expected = library_reference(s, n, m, t, p)
            assert abs(got - expected) < 1e-12


@pytest.mark.parametrize(
    ("s", "n", "m", "theta"),
    [
        (1, 300, -299, 0.2),  # 4e-208: was 1e-16 noise with the eigen-decomposition
        (-2, 120, 120, 2.5),  # 1.9e-28
        (3, 300, -100, 0.05),  # 1e-46, evanescent region near the north pole
        (-3, 100, -82, 3.1336125519713622),  # 1e-153, near the south pole
        (2, 250, 30, 1.0),  # O(1), oscillatory region
    ],
)
def test_relative_accuracy_of_small_values(s, n, m, theta):
    # Regression: values that are tiny because of the prefactor sin^a cos^b of d or of
    # the evanescent region come with relative (not absolute) precision.
    expected = library_reference(s, n, m, theta, 0.4, dps=n + 80)
    got = spin_weighted_harmonic(s, n, m, theta, 0.4)
    assert abs(got - expected) <= 1e-13 * abs(expected)
    # The same in an array with points of the oscillatory region.
    arr = spin_weighted_harmonic(s, n, m, np.array([theta, 1.3, 2.0]), 0.4)
    assert abs(arr[0] - expected) <= 1e-13 * abs(expected)
    assert abs(arr[1] - library_reference(s, n, m, 1.3, 0.4, dps=n + 80)) < 1e-13


def test_exact_zeros_at_the_poles():
    # ₛY_n^m(0, φ) vanishes unless m = -s, and ₛY_n^m(π, φ) unless m = s.
    n = 3
    for s in range(-n, n + 1):
        for m in range(-n, n + 1):
            north = spin_weighted_harmonic(s, n, m, 0.0, 0.7)
            south = spin_weighted_harmonic(s, n, m, math.pi, 0.7)
            if m != -s:
                assert north == 0
            else:
                assert abs(north - library_reference(s, n, m, 0.0, 0.7)) < 1e-14
            # cos(math.pi / 2) is 6e-17, not 0: the values for m != s are tiny but not
            # zero, and must still match in relative terms.
            expected = library_reference(s, n, m, math.pi, 0.7)
            assert abs(south - expected) <= 1e-14 * abs(expected)
            assert m == s or abs(south) < 1e-15
    assert spin_weighted_harmonic(1, 2, 1, 0.0, 0.0) == 0


def test_non_finite_angles_give_nan():
    values = spin_weighted_harmonic(1, 3, 2, np.array([0.4, np.nan, np.inf]), 0.0)
    assert np.isfinite(values[0])
    assert np.isnan(values[1]) and np.isnan(values[2])


def test_memory_is_linear_in_the_points():
    # Regression: the eigen-decomposition of rotations builds a (points x (2n+1))
    # intermediate, about 100 MB here; the evaluation now works in chunks.
    n, size = 100, 30_000
    th = np.linspace(0.0, np.pi, size)
    ph = np.zeros(size)
    tracemalloc.start()
    try:
        spin_weighted_harmonic(-2, n, 3, th, ph)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 25e6


def test_csphase_symbolic_is_goldberg():
    for s, n, m in [(1, 2, 1), (-2, 3, -1), (2, 2, 2), (-1, 3, 3)]:
        expr = spin_weighted_harmonic(s, n, m, csphase=True)
        value = complex(expr.evalf(30, subs={TH: 0.8, PHI: 0.3}))
        assert abs(value - goldberg(s, n, m, 0.8, 0.3)) < 1e-14


# --- published closed forms ------------------------------------------------------------


def test_published_spin_minus_two_quadrupole():
    # Gravitational-wave literature (e.g. LALSuite): with m even there is no phase
    # ambiguity between conventions.
    c = cos(TH)
    expected = {
        2: sqrt(5 / (64 * pi)) * (1 + c) ** 2 * exp(2 * I * PHI),
        0: sqrt(15 / (32 * pi)) * sin(TH) ** 2,
        -2: sqrt(5 / (64 * pi)) * (1 - c) ** 2 * exp(-2 * I * PHI),
    }
    for m, reference in expected.items():
        diff = spin_weighted_harmonic(-2, 2, m) - reference
        for t, p in [(0.4, 0.9), (2.1, -1.3)]:
            assert abs(complex(diff.evalf(30, subs={TH: t, PHI: p}))) < 1e-14
    assert simplify(spin_weighted_harmonic(-2, 2, 2) - expected[2]) == 0
    # Odd m: the tables (Goldberg's sign) are reproduced with csphase=True, and the
    # default of the library has the opposite sign.
    odd = {
        1: sqrt(5 / (16 * pi)) * sin(TH) * (1 + c) * exp(I * PHI),
        -1: sqrt(5 / (16 * pi)) * sin(TH) * (1 - c) * exp(-I * PHI),
    }
    for m, reference in odd.items():
        assert simplify(spin_weighted_harmonic(-2, 2, m, csphase=True) - reference) == 0
        assert simplify(spin_weighted_harmonic(-2, 2, m) + reference) == 0


def test_simple_exact_forms():
    # 1Y_1^0 = -1Y_1^0 up to sign: sqrt(3/(8π)) sin θ (from Goldberg's sum, m = 0).
    assert simplify(spin_weighted_harmonic(1, 1, 0) - sqrt(3 / (8 * pi)) * sin(TH)) == 0
    assert simplify(spin_weighted_harmonic(-1, 1, 0) + sqrt(3 / (8 * pi)) * sin(TH)) == 0


# --- orthonormality ---------------------------------------------------------------------


@pytest.mark.parametrize("s", [-2, -1, 1, 2])
def test_orthonormality_by_quadrature(s):
    n_max = 7
    # Exact for the products: polynomial of degree <= 2 n_max in cos θ when m = m',
    # and a trigonometric polynomial of degree < N in φ.
    x, w = np.polynomial.legendre.leggauss(n_max + 2)
    n_phi = 2 * n_max + 2
    ph = 2 * np.pi * np.arange(n_phi) / n_phi
    th_grid, ph_grid = np.meshgrid(np.arccos(x), ph, indexing="ij")
    weights = np.outer(w, np.full(n_phi, 2 * np.pi / n_phi))
    indices = [(n, m) for n in range(abs(s), n_max + 1) for m in range(-n, n + 1)]
    values = np.array(
        [spin_weighted_harmonic(s, n, m, th_grid, ph_grid) for n, m in indices]
    )
    gram = np.einsum("aij,bij,ij->ab", values.conj(), values, weights)
    np.testing.assert_allclose(gram, np.eye(len(indices)), rtol=0, atol=1e-13)


# --- symmetries -------------------------------------------------------------------------


def test_conjugation_symmetry():
    rng = np.random.default_rng(2)
    th = rng.uniform(0, np.pi, 20)
    ph = rng.uniform(0, 2 * np.pi, 20)
    for n in range(5):
        for s in range(-n, n + 1):
            for m in range(-n, n + 1):
                lhs = np.conj(spin_weighted_harmonic(s, n, m, th, ph))
                rhs = (-1) ** (m + s) * spin_weighted_harmonic(-s, n, -m, th, ph)
                np.testing.assert_allclose(lhs, rhs, rtol=0, atol=1e-14)


# --- spin operators ---------------------------------------------------------------------


def _residual_is_zero(expr, points=3, seed=0):
    """Check that a symbolic residual vanishes at random points, in 30-digit mpmath."""
    function = lambdify((TH, PHI), expr, modules="mpmath", **_NO_DOCSTRING)
    rng = random.Random(seed)
    with mpmath.workdps(30):
        for _ in range(points):
            t, p = rng.uniform(0.1, 3.0), rng.uniform(-3.0, 3.0)
            assert abs(function(mpmath.mpf(t), mpmath.mpf(p))) < 1e-25


# All (s, m) up to n = 2, and a few at n = 3 (the symbolic work grows quickly).
ETH_CASES = [
    (s, n, m) for n in range(3) for s in range(-n, n + 1) for m in range(-n, n + 1)
]
ETH_CASES += [(-3, 3, 1), (-1, 3, -2), (0, 3, 3), (2, 3, 0)]


@pytest.mark.parametrize(("s", "n", "m"), ETH_CASES)
def test_eth_raises_spin(s, n, m):
    y = spin_weighted_harmonic(s, n, m)
    up = spin_weighted_harmonic(s + 1, n, m)
    down = spin_weighted_harmonic(s - 1, n, m)
    _residual_is_zero(eth(y, s) - sqrt((n - s) * (n + s + 1)) * up)
    _residual_is_zero(eth_bar(y, s) + sqrt((n + s) * (n - s + 1)) * down)
    # ð̄ð is (minus) the spin-weighted Laplacian.
    _residual_is_zero(eth_bar(eth(y, s), s + 1) + (n - s) * (n + s + 1) * y)


def test_eth_exact_simplification():
    for s, n, m in [(0, 1, 0), (0, 2, 1), (1, 2, -1), (-1, 2, 2), (-2, 2, 1)]:
        y = spin_weighted_harmonic(s, n, m)
        up = spin_weighted_harmonic(s + 1, n, m)
        assert simplify(eth(y, s) - sqrt((n - s) * (n + s + 1)) * up) == 0


def test_eth_builds_from_spherical_harmonic():
    # ₛY_n^m = ð^s Y_n^m / sqrt((n+s)!/(n-s)!) for s >= 0 (Goldberg et al.).
    n, m = 3, -2
    expr = spherical_harmonic(n, m)
    for s in range(0, n + 1):
        norm = sqrt(Integer(math.factorial(n + s)) / math.factorial(n - s))
        _residual_is_zero(expr / norm - spin_weighted_harmonic(s, n, m))
        expr = eth(expr, s)
    _residual_is_zero(expr)  # ð of ₙY_n^m vanishes


def test_spin_operators_validation():
    with pytest.raises(TypeError):
        eth(spin_weighted_harmonic(0, 1, 0), 1.0)
    with pytest.raises(TypeError):
        eth_bar(spin_weighted_harmonic(0, 1, 0), "1")
    assert eth(Integer(1), 0) == 0
    assert eth_bar(Integer(1), 0) == 0


# --- vanishing indices, evaluation modes and validation --------------------------------


def test_out_of_range_indices_vanish():
    assert spin_weighted_harmonic(3, 2, 0) == 0
    assert spin_weighted_harmonic(-3, 2, 0) == 0
    assert spin_weighted_harmonic(1, 2, 3) == 0
    assert spin_weighted_harmonic(3, 2, 0, 0.5, 0.2) == 0j
    values = spin_weighted_harmonic(1, 0, 0, np.zeros((2, 3)), 0.0)
    assert values.shape == (2, 3) and values.dtype == complex and not values.any()


def test_scalar_array_and_broadcast():
    value = spin_weighted_harmonic(1, 2, 1, 0.5, 0.25)
    assert isinstance(value, complex)
    arr = spin_weighted_harmonic(1, 2, 1, np.array([0.5, 1.0]), np.array([[0.25], [0.5]]))
    assert arr.shape == (2, 2)
    assert arr[0, 0] == pytest.approx(value, abs=1e-15)
    assert spin_weighted_harmonic(1, 2, 1, theta=0.5, phi=0.25) == value
    listed = spin_weighted_harmonic(-1, 3, 2, [0.1, 0.2], [0.3, 0.4])
    assert isinstance(listed, np.ndarray) and listed.shape == (2,)


def test_exact_angles():
    value = spin_weighted_harmonic(1, 1, 0, pi / 2, 0)
    assert value == sqrt(6) / (4 * sqrt(pi))
    exact = spin_weighted_harmonic(-2, 3, 1, pi / 3, pi / 4)
    numeric = spin_weighted_harmonic(-2, 3, 1, math.pi / 3, math.pi / 4)
    assert abs(complex(exact.evalf(30)) - numeric) < 1e-14
    assert spin_weighted_harmonic(0, 2, 1, pi / 3, 0) == spherical_harmonic(2, 1).subs(
        {TH: pi / 3, PHI: 0}
    )


def test_validation():
    with pytest.raises(TypeError):
        spin_weighted_harmonic(1, 2, 0, 0.1, 0.2, theta=0.1)
    with pytest.raises(ValueError):
        spin_weighted_harmonic(1, 2, 0, 0.1)
    with pytest.raises(ValueError):
        spin_weighted_harmonic(1, 2, 0, theta=0.1)
    with pytest.raises(ValueError):
        spin_weighted_harmonic(0, -1, 0)
    with pytest.raises(TypeError):
        spin_weighted_harmonic(1.0, 2, 0)
    with pytest.raises(TypeError):
        spin_weighted_harmonic(1, 2, 0.5)
    with pytest.raises(TypeError):
        spin_weighted_harmonic(1, 2, 0, csphase=1)
    with pytest.raises(ValueError):
        spin_weighted_harmonic(1, 2, 0, np.zeros(2), np.zeros(3))
    with pytest.raises(TypeError):
        spin_weighted_harmonic(1, 2, 0, "a", 0.1)
