"""Hyperspherical harmonics, addition theorem and Funk-Hecke in dimension d.

The references are independent of the construction: the library's (and scipy's)
spherical harmonics for ``d = 3``, product quadrature rules built here from numpy's
Gauss-Legendre nodes, Monte Carlo on ``S³``, the closed form of the zonal harmonics of
``S³`` (Chebyshev ``U_n``), finite-difference Laplacians in ``R^d``, mpmath (Gegenbauer
polynomials, Bessel functions, Gamma) and direct integration over the sphere.
"""

from __future__ import annotations

import math

import mpmath
import numpy as np
import pytest
from sympy import Max, Symbol, expand, lambdify, pi, simplify, sqrt

from polyharmonics import real_spherical_harmonic, spherical_harmonic
from polyharmonics.hyperspherical import (
    addition_theorem_check_d,
    cartesian_to_hyperspherical,
    dimension_of_harmonics,
    funk_hecke_d,
    harmonic_indices,
    hyperspherical_angles,
    hyperspherical_harmonic,
    hyperspherical_to_cartesian,
    surface_area,
    zonal_harmonic_d,
)
from polyharmonics.symbols import phi as PHI
from polyharmonics.symbols import th as TH
from polyharmonics.symbols import x
from polyharmonics.zonal import funk_hecke, zonal_harmonic

RNG = np.random.default_rng(20261209)


# --- helpers ----------------------------------------------------------------------------


def product_rule(d: int, nodes: int, azimuths: int) -> tuple[list[np.ndarray], np.ndarray]:
    """Product quadrature on ``S^(d-1)``: Gauss-Legendre in each ``θ_j`` on ``[0, π]``
    with the factor ``sin^(d-1-j) θ_j``, uniform trapezoid in ``φ``.

    Exact to rounding for the trigonometric polynomials of moderate degree used here
    (the θ integrands are smooth, so Gauss-Legendre converges spectrally).
    """
    u, w = np.polynomial.legendre.leggauss(nodes)
    theta = np.pi * (u + 1) / 2
    grids = []
    weights = []
    for j in range(1, d - 1):
        grids.append(theta)
        weights.append(np.pi / 2 * w * np.sin(theta) ** (d - 1 - j))
    grids.append(2 * np.pi * np.arange(azimuths) / azimuths)
    weights.append(np.full(azimuths, 2 * np.pi / azimuths))
    mesh = np.meshgrid(*grids, indexing="ij")
    total = weights[0]
    for weight in weights[1:]:
        total = np.multiply.outer(total, weight)
    return [m.ravel() for m in mesh], total.ravel()


def random_angles(d: int, size: int) -> list[np.ndarray]:
    vectors = RNG.standard_normal((size, d))
    return list(cartesian_to_hyperspherical(vectors))


def gegenbauer_sum(n, lam, t):
    """``C_n^λ(t)`` from its explicit sum (DLMF 18.5.10) in mpmath."""
    return mpmath.fsum(
        (-1) ** k
        * mpmath.rf(lam, n - k)
        / (mpmath.factorial(k) * mpmath.factorial(n - 2 * k))
        * (2 * t) ** (n - 2 * k)
        for k in range(n // 2 + 1)
    )


def closed_form_dimension(n: int, d: int) -> int:
    if n == 0:
        return 1
    return (
        (2 * n + d - 2)
        * math.factorial(n + d - 3)
        // (math.factorial(n) * math.factorial(d - 2))
    )


# --- coordinates ------------------------------------------------------------------------


def test_cartesian_map_d3_is_the_usual_one():
    th, ph = 0.7, 2.1
    expected = [np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)]
    np.testing.assert_allclose(hyperspherical_to_cartesian([th, ph]), expected, atol=1e-16)


@pytest.mark.parametrize("d", [2, 3, 4, 5, 7])
def test_cartesian_roundtrip(d):
    vectors = RNG.standard_normal((50, d))
    vectors /= np.linalg.norm(vectors, axis=-1, keepdims=True)
    angles = cartesian_to_hyperspherical(vectors)
    assert len(angles) == d - 1
    for theta in angles[:-1]:
        assert np.all((theta >= 0) & (theta <= np.pi))
    assert np.all((angles[-1] >= 0) & (angles[-1] < 2 * np.pi))
    back = hyperspherical_to_cartesian(list(angles))
    np.testing.assert_allclose(back, vectors, atol=1e-14)
    np.testing.assert_allclose(np.linalg.norm(back, axis=-1), 1.0, atol=1e-15)


def test_angle_symbols():
    assert hyperspherical_angles(3) == (TH, PHI)
    angles = hyperspherical_angles(5)
    assert len(angles) == 4 and angles[-1] == PHI
    assert all(a.is_real for a in angles)
    assert len(set(angles)) == 4


# --- counting and area ------------------------------------------------------------------


@pytest.mark.parametrize("d", [3, 4, 5, 6, 7])
def test_dimension_matches_label_count_and_closed_form(d):
    for n in range(7):
        labels = harmonic_indices(n, d)
        assert len(labels) == len(set(labels))
        assert len(labels) == dimension_of_harmonics(n, d) == closed_form_dimension(n, d)
        for label in labels:
            chain = (n, *label[:-1], abs(label[-1]))
            assert all(a >= b for a, b in zip(chain, chain[1:], strict=False))


def test_dimension_small_cases():
    assert [dimension_of_harmonics(n, 2) for n in range(4)] == [1, 2, 2, 2]
    assert [dimension_of_harmonics(n, 4) for n in range(5)] == [1, 4, 9, 16, 25]
    assert harmonic_indices(2, 3) == [(m,) for m in range(-2, 3)]


def test_surface_area():
    known = {1: 2, 2: 2 * pi, 3: 4 * pi, 4: 2 * pi**2}
    for d, value in known.items():
        assert simplify(surface_area(d) - value) == 0
    for d in range(1, 12):
        reference = 2 * mpmath.pi ** (mpmath.mpf(d) / 2) / mpmath.gamma(mpmath.mpf(d) / 2)
        assert float(surface_area(d)) == pytest.approx(float(reference), rel=1e-15)
        # |S^(d+1)| = 2π/d |S^(d-1)|
        assert simplify(surface_area(d + 2) - 2 * pi / d * surface_area(d)) == 0


# --- d = 3 is the library's Y_n^m -------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
def test_d3_matches_spherical_harmonic_numerically(real):
    th = RNG.uniform(0, np.pi, 40)
    ph = RNG.uniform(0, 2 * np.pi, 40)
    reference = real_spherical_harmonic if real else spherical_harmonic
    for n in range(9):
        for m in range(-n, n + 1):
            ours = hyperspherical_harmonic(n, (m,), [th, ph], d=3, real=real)
            np.testing.assert_allclose(ours, reference(n, m, th, ph), rtol=0, atol=1e-14)


def test_d3_matches_scipy_with_phase():
    special = pytest.importorskip("scipy.special")
    th = RNG.uniform(0, np.pi, 30)
    ph = RNG.uniform(0, 2 * np.pi, 30)
    for n in range(6):
        for m in range(-n, n + 1):
            reference = (-1) ** m * special.sph_harm_y(n, m, th, ph)
            ours = hyperspherical_harmonic(n, (m,), [th, ph], d=3)
            np.testing.assert_allclose(ours, reference, rtol=0, atol=1e-14)


@pytest.mark.parametrize("real", [False, True])
def test_d3_matches_spherical_harmonic_symbolically(real):
    reference = real_spherical_harmonic if real else spherical_harmonic
    for n in range(4):
        for m in range(-n, n + 1):
            ours = hyperspherical_harmonic(n, (m,), d=3, real=real)
            assert simplify(expand(ours - reference(n, m))) == 0, (n, m)


@pytest.mark.parametrize(
    ("n", "m", "th"), [(3000, 1500, 0.5), (2000, 1200, 0.7), (1000, 999, 1.0)]
)
def test_d3_extended_range(n, m, th):
    # sin^m θ underflows in plain floating point, the harmonic does not
    ours = hyperspherical_harmonic(n, (m,), [th, 0.3], d=3)
    reference = spherical_harmonic(n, m, th, 0.3)
    assert ours != 0
    assert abs(ours - reference) <= 1e-11 * abs(reference)


# --- orthonormality ---------------------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
def test_gram_matrix_s3_product_rule(real):
    d, L = 4, 4
    points, weights = product_rule(d, 20, 2 * L + 2)
    rows = [
        hyperspherical_harmonic(n, labels, points, d=d, real=real)
        for n in range(L + 1)
        for labels in harmonic_indices(n, d)
    ]
    values = np.array(rows)
    gram = (values * weights) @ values.conj().T
    np.testing.assert_allclose(gram, np.eye(len(rows)), atol=1e-13)


def test_gram_matrix_s4_product_rule():
    d, L = 5, 3
    points, weights = product_rule(d, 20, 2 * L + 2)
    values = np.array(
        [
            hyperspherical_harmonic(n, labels, points, d=d)
            for n in range(L + 1)
            for labels in harmonic_indices(n, d)
        ]
    )
    gram = (values * weights) @ values.conj().T
    np.testing.assert_allclose(gram, np.eye(len(values)), atol=1e-13)


def test_orthonormality_s3_monte_carlo():
    d, size = 4, 100_000
    angles = random_angles(d, size)
    values = np.array(
        [
            hyperspherical_harmonic(n, labels, angles, d=d)
            for n in range(3)
            for labels in harmonic_indices(n, d)
        ]
    )
    area = 2 * np.pi**2
    gram = area * (values @ values.conj().T) / size
    np.testing.assert_allclose(gram, np.eye(len(values)), atol=0.06)


# --- closed forms and harmonicity -------------------------------------------------------


def test_zonal_harmonics_of_s3_are_chebyshev_u():
    # Y_{n,0,0} on S³ = U_n(cos χ) / (sqrt(2) π) = sin((n+1)χ) / (sqrt(2) π sin χ)
    chi = RNG.uniform(0.01, np.pi - 0.01, 20)
    others = [RNG.uniform(0, np.pi, 20), RNG.uniform(0, 2 * np.pi, 20)]
    for n in range(8):
        expected = np.sin((n + 1) * chi) / (np.sqrt(2) * np.pi * np.sin(chi))
        ours = hyperspherical_harmonic(n, (0, 0), [chi, *others], d=4)
        np.testing.assert_allclose(ours, expected, rtol=1e-13, atol=1e-14)


@pytest.mark.parametrize("d", [4, 5])
def test_homogeneous_extension_is_harmonic(d):
    """``r^n Y(x/r)`` has zero Laplacian in ``R^d`` (central finite differences)."""
    h = 1e-3
    base = RNG.standard_normal((5, d))
    base /= np.linalg.norm(base, axis=-1, keepdims=True)

    def extension(n, labels, points):
        r = np.linalg.norm(points, axis=-1)
        angles = list(cartesian_to_hyperspherical(points))
        return r**n * hyperspherical_harmonic(n, labels, angles, d=d, real=True)

    for n in (2, 3):
        for labels in harmonic_indices(n, d)[:: max(1, len(harmonic_indices(n, d)) // 6)]:
            center = extension(n, labels, base)
            laplacian = np.zeros(len(base))
            for axis in range(d):
                step = np.zeros(d)
                step[axis] = h
                laplacian += (
                    extension(n, labels, base + step)
                    + extension(n, labels, base - step)
                    - 2 * center
                ) / h**2
            assert np.max(np.abs(laplacian)) < 1e-5, (n, labels)


def test_symbolic_matches_numeric_higher_d():
    for d, n, labels in [(4, 3, (2, -1)), (5, 3, (2, 1, 0)), (6, 2, (2, 1, 1, -1))]:
        angles = random_angles(d, 6)
        for real in (False, True):
            expr = hyperspherical_harmonic(n, labels, d=d, real=real)
            function = lambdify(hyperspherical_angles(d), expr, "numpy")
            expected = np.asarray(function(*angles)) * np.ones(6)
            ours = hyperspherical_harmonic(n, labels, angles, d=d, real=real)
            np.testing.assert_allclose(ours, expected, rtol=1e-13, atol=1e-15)


def test_real_harmonics_from_complex():
    d = 4
    angles = random_angles(d, 10)
    for k, m in [(2, 1), (2, 2), (3, 1)]:
        y = hyperspherical_harmonic(3, (k, m), angles, d=d)
        y_neg = hyperspherical_harmonic(3, (k, -m), angles, d=d)
        np.testing.assert_allclose(y_neg, (-1) ** m * np.conj(y), atol=1e-15)
        real_pos = hyperspherical_harmonic(3, (k, m), angles, d=d, real=True)
        real_neg = hyperspherical_harmonic(3, (k, -m), angles, d=d, real=True)
        np.testing.assert_allclose(real_pos, np.sqrt(2) * y.real, atol=1e-15)
        np.testing.assert_allclose(real_neg, np.sqrt(2) * y.imag, atol=1e-15)
    y0 = hyperspherical_harmonic(3, (2, 0), angles, d=d)
    np.testing.assert_allclose(
        hyperspherical_harmonic(3, (2, 0), angles, d=d, real=True), y0.real, atol=0
    )
    assert np.all(y0.imag == 0)


def test_scalar_and_broadcast_results():
    value = hyperspherical_harmonic(2, (1, 1), [0.3, 0.4, 0.5], d=4)
    assert isinstance(value, complex)
    real_value = hyperspherical_harmonic(2, (1, 1), [0.3, 0.4, 0.5], d=4, real=True)
    assert isinstance(real_value, float)
    grid = hyperspherical_harmonic(2, (1, 1), [np.ones((3, 1)), np.ones(4), 0.5], d=4)
    assert grid.shape == (3, 4)
    with pytest.raises(ValueError, match="broadcastable"):
        hyperspherical_harmonic(2, (1, 1), [np.ones(3), np.ones(4), 0.5], d=4)


# --- addition theorem and zonal harmonic ------------------------------------------------


@pytest.mark.parametrize("d", [4, 5])
def test_addition_theorem(d):
    lam = (d - 2) / 2
    for n in range(5):
        u = RNG.standard_normal((20, d))
        v = RNG.standard_normal((20, d))
        lhs, rhs = addition_theorem_check_d(n, u, v, d=d)
        np.testing.assert_allclose(lhs.real, rhs, atol=1e-13)
        np.testing.assert_allclose(lhs.imag, 0, atol=1e-13)
        # independent right side: dim / area · C_n^λ(t) / C_n^λ(1) with mpmath
        t = np.sum(u * v, axis=-1) / (
            np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1)
        )
        area = float(2 * mpmath.pi ** (mpmath.mpf(d) / 2) / mpmath.gamma(mpmath.mpf(d) / 2))
        ratio = [
            float(mpmath.gegenbauer(n, lam, ti) / mpmath.gegenbauer(n, lam, 1)) for ti in t
        ]
        expected = closed_form_dimension(n, d) / area * np.array(ratio)
        np.testing.assert_allclose(rhs, expected, rtol=1e-12, atol=1e-14)


def test_addition_theorem_points_as_angles():
    d = 5
    u = RNG.standard_normal(d)
    v = RNG.standard_normal(d)
    au = np.array(cartesian_to_hyperspherical(u))
    av = np.array(cartesian_to_hyperspherical(v))
    from_vectors = addition_theorem_check_d(3, u, v, d=d)
    from_angles = addition_theorem_check_d(3, au, av, d=d)
    assert isinstance(from_vectors.lhs, complex) and isinstance(from_vectors.rhs, float)
    assert from_angles.lhs == pytest.approx(from_vectors.lhs, abs=1e-14)
    assert from_angles.rhs == pytest.approx(from_vectors.rhs, abs=1e-14)
    # same point: Unsöld, dim / area
    same = addition_theorem_check_d(3, u, u, d=d)
    assert same.lhs.real == pytest.approx(30 / float(surface_area(5)), rel=1e-13)


def test_zonal_harmonic_d3_and_d2():
    t = np.linspace(-1, 1, 11)
    for n in range(6):
        np.testing.assert_allclose(
            zonal_harmonic_d(n, 3, at=t), zonal_harmonic(n, at=t), rtol=1e-14
        )
        assert simplify(zonal_harmonic_d(n, 3) - zonal_harmonic(n)) == 0
        expected = np.cos(n * np.arccos(t)) / np.pi if n else np.full(11, 1 / (2 * np.pi))
        np.testing.assert_allclose(zonal_harmonic_d(n, 2, at=t), expected, atol=1e-14)
    assert zonal_harmonic_d(2, 4, at=1.0) == pytest.approx(9 / (2 * np.pi**2), rel=1e-15)


def test_zonal_harmonic_symbolic_and_polar():
    for d in (2, 4, 6):
        expr = zonal_harmonic_d(3, d)
        values = lambdify(x, expr, "numpy")(np.array([0.1, 0.5, -0.7]))
        np.testing.assert_allclose(
            values, zonal_harmonic_d(3, d, at=[0.1, 0.5, -0.7]), rtol=1e-14, atol=1e-15
        )
        polar = zonal_harmonic_d(3, d, polar=True)
        assert polar.free_symbols <= {TH}
        assert zonal_harmonic_d(3, d, at=0.4, polar=True) == pytest.approx(
            zonal_harmonic_d(3, d, at=math.cos(0.4)), rel=1e-14
        )


# --- Funk-Hecke -------------------------------------------------------------------------


@pytest.mark.filterwarnings("ignore::polyharmonics.warnings.PrecisionWarning")
def test_funk_hecke_d4_against_direct_integration():
    """``∫_{S³} f(ξ·η) Y(η) dσ(η) = λ_n Y(ξ)`` with a product rule on ``S³``."""
    d = 4
    points, weights = product_rule(d, 48, 48)
    eta = hyperspherical_to_cartesian(points)
    xi_angles = [0.7, 1.9, 2.5]
    xi = hyperspherical_to_cartesian(xi_angles)
    for f in (lambda t: np.exp(1.5 * t), lambda t: t**3 - t):
        t = eta @ xi
        for n, labels in [(0, (0, 0)), (1, (1, 1)), (2, (1, -1)), (3, (3, 2))]:
            y_eta = hyperspherical_harmonic(n, labels, points, d=d)
            integral = np.sum(weights * f(t) * y_eta)
            eigenvalue = funk_hecke_d(f, n, d)
            expected = eigenvalue * hyperspherical_harmonic(n, labels, xi_angles, d=d)
            assert abs(integral - expected) < 1e-12, (n, labels)


@pytest.mark.parametrize("d", [3, 4, 5, 6])
def test_funk_hecke_exponential_kernel_bessel(d):
    # λ_n = (2π)^(d/2) κ^(1-d/2) I_{n+d/2-1}(κ)
    kappa = 2.5
    for n in range(6):
        expected = (
            (2 * mpmath.pi) ** (mpmath.mpf(d) / 2)
            * mpmath.mpf(kappa) ** (1 - mpmath.mpf(d) / 2)
            * mpmath.besseli(n + mpmath.mpf(d) / 2 - 1, kappa)
        )
        value = funk_hecke_d(lambda t: np.exp(kappa * t), n, d)
        assert value == pytest.approx(float(expected), rel=1e-13)


def test_funk_hecke_d3_matches_zonal():
    for n in range(5):
        assert simplify(funk_hecke_d(x**2 + x**3, n, 3) - funk_hecke(x**2 + x**3, n)) == 0
        assert simplify(funk_hecke_d(Max(x, 0), n, 3) - funk_hecke(Max(x, 0), n)) == 0


@pytest.mark.filterwarnings("ignore::polyharmonics.warnings.PrecisionWarning")
@pytest.mark.parametrize("d", [4, 5, 7])
def test_funk_hecke_exact_polynomials(d):
    kernel = x**4 - 2 * x**3 + x
    for n in range(6):
        exact = funk_hecke_d(kernel, n, d)
        quad = funk_hecke_d(kernel, n, d, method="quad")
        lam = mpmath.mpf(d - 2) / 2
        at_one = mpmath.rf(2 * lam, n) / mpmath.factorial(n)

        def integrand(t, n=n, lam=lam, at_one=at_one):
            ratio = gegenbauer_sum(n, lam, t) / at_one
            return (t**4 - 2 * t**3 + t) * ratio * (1 - t**2) ** ((lam - 1) + 0.5)

        reference = float(surface_area(d - 1)) * mpmath.quad(integrand, [-1, 1])
        assert float(exact) == pytest.approx(float(reference), abs=1e-13)
        assert quad == pytest.approx(float(reference), abs=1e-13)
    # ∫ (ξ·η)² dσ(η) = |S^(d-1)| / d
    assert simplify(funk_hecke_d(x**2, 0, d) - surface_area(d) / d) == 0


def test_funk_hecke_d2_is_a_fourier_coefficient():
    # ∫_0^{2π} f(cos(α - β)) e^{inβ} dβ = λ_n e^{inα}, λ_n = 2 ∫_0^π f(cos θ) cos(nθ) dθ
    beta = 2 * np.pi * np.arange(256) / 256
    for n in range(5):
        direct = 2 * np.pi * np.mean(np.exp(np.cos(beta)) * np.cos(n * beta))
        assert funk_hecke_d(np.exp, n, 2) == pytest.approx(direct, rel=1e-14)


def test_funk_hecke_parameters_and_callables():
    a = Symbol("a")
    value = funk_hecke_d(a * x**2, 0, 4)
    assert simplify(value - a * pi**2 / 2) == 0
    assert funk_hecke_d(lambda t: t**2, 2, 4, method="exact") == pi**2 / 6
    assert funk_hecke_d(3, 0, 5) == 3 * surface_area(5)
    assert funk_hecke_d(3, 1, 5) == 0
    assert funk_hecke_d(x**4, 2, 7, method="quad", quad_order=6) == pytest.approx(
        float(funk_hecke_d(x**4, 2, 7)), rel=1e-14
    )
    # not a polynomial, even d: 'auto' uses the quadrature
    value = funk_hecke_d(sqrt(1 + x), 1, 4)
    reference = (
        4
        * mpmath.pi
        * mpmath.quad(lambda t: mpmath.sqrt(1 + t) * t * mpmath.sqrt(1 - t**2), [-1, 0, 1])
    )
    assert isinstance(value, float)
    assert value == pytest.approx(float(reference), rel=1e-13)


# --- validation -------------------------------------------------------------------------


def test_non_admissible_labels_give_zero():
    assert hyperspherical_harmonic(2, (3,), d=3) == 0
    assert hyperspherical_harmonic(2, (1, 2), d=4) == 0
    assert hyperspherical_harmonic(3, (1, 2, 0), d=5) == 0
    values = hyperspherical_harmonic(2, (1, -2), [np.ones(3), 0.2, 0.1], d=4)
    assert values.shape == (3,) and np.all(values == 0)


def test_errors():
    with pytest.raises(ValueError, match="d must be"):
        hyperspherical_harmonic(1, (), d=2)
    with pytest.raises(TypeError):
        hyperspherical_harmonic(1, (0,), d=True)
    with pytest.raises(ValueError, match="entries"):
        hyperspherical_harmonic(1, (0,), d=4)
    with pytest.raises(TypeError):
        hyperspherical_harmonic(1, (0.5, 0), d=4)
    with pytest.raises(TypeError):
        hyperspherical_harmonic(1, 0, d=3)
    with pytest.raises(ValueError, match="labels"):
        hyperspherical_harmonic(1, (-1, 0), d=4)
    with pytest.raises(ValueError, match="entries"):
        hyperspherical_harmonic(1, (0,), [0.1, 0.2, 0.3], d=3)
    with pytest.raises(TypeError):
        hyperspherical_harmonic(1, (0,), [0.1, "a"], d=3)
    with pytest.raises(TypeError):
        hyperspherical_harmonic(1, (0,), [0.1, 0.2], d=3, real=1)
    with pytest.raises(ValueError):
        hyperspherical_harmonic(-1, (0,), d=3)
    with pytest.raises(ValueError, match="method"):
        funk_hecke_d(x, 1, 4, method="foo")
    with pytest.raises(ValueError, match="d must be"):
        funk_hecke_d(x, 1, 1)
    with pytest.raises(ValueError, match="last axis"):
        addition_theorem_check_d(1, [1.0, 0.0], [0.0, 1.0], d=4)
    with pytest.raises(ValueError, match="zero"):
        addition_theorem_check_d(1, [0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 1.0], d=4)
    with pytest.raises(ValueError):
        surface_area(0)
    with pytest.raises(ValueError):
        harmonic_indices(2, 2)
    with pytest.raises(TypeError, match="sequence of angles"):
        hyperspherical_to_cartesian(np.float64(0.5))


# --- regressions ------------------------------------------------------------------------


def test_angles_as_2d_array_and_real_as_bool_variable():
    # a (d - 1, N) array is accepted as the angles (first axis = the angles)
    angles = np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]])
    values = hyperspherical_harmonic(2, (1, 0), angles, d=4)
    expected = [hyperspherical_harmonic(2, (1, 0), list(col), d=4) for col in angles.T]
    assert values.shape == (2,)
    np.testing.assert_allclose(values, expected, rtol=1e-14)
    points = hyperspherical_to_cartesian(angles)
    assert points.shape == (2, 4)
    np.testing.assert_allclose(np.linalg.norm(points, axis=-1), 1.0, rtol=1e-14)
    # entries of different (broadcastable) shapes
    for mixed, shape in (
        ([np.ones(3), 0.5], (3, 3)),
        ([np.ones((4, 1)), np.ones(5), 0.2], (4, 5, 4)),
    ):
        points = hyperspherical_to_cartesian(mixed)
        assert points.shape == shape
        np.testing.assert_allclose(np.linalg.norm(points, axis=-1), 1.0, rtol=1e-14)
    for flag in (False, True):
        value = hyperspherical_harmonic(2, (1,), [0.3, 0.5], d=3, real=flag)
        reference = (real_spherical_harmonic if flag else spherical_harmonic)(
            2, 1, 0.3, 0.5
        )
        assert value == pytest.approx(reference, rel=1e-14)


TYPING_SNIPPET = """
from typing import assert_type

import numpy as np
from numpy.typing import NDArray

from polyharmonics.hyperspherical import (
    hyperspherical_harmonic,
    hyperspherical_to_cartesian,
)


def forwarded(flag: bool) -> None:
    assert_type(
        hyperspherical_harmonic(2, (1,), [0.1, 0.2], d=3, real=flag),
        complex | float | NDArray[np.complex128] | NDArray[np.float64],
    )


assert_type(
    hyperspherical_harmonic(2, (1,), np.zeros((2, 5)), d=3),
    complex | NDArray[np.complex128],
)
assert_type(
    hyperspherical_harmonic(2, (1,), np.zeros((2, 5)), d=3, real=True),
    float | NDArray[np.float64],
)
assert_type(
    hyperspherical_harmonic(2, (1,), [0.1, 0.2], d=3),
    complex | NDArray[np.complex128],
)
assert_type(hyperspherical_to_cartesian(np.zeros((2, 5))), NDArray[np.float64])
assert_type(hyperspherical_to_cartesian([0.1, 0.2]), NDArray[np.float64])
"""


def test_overloads_accept_bool_flags_and_arrays(tmp_path, mypy_cache_dir):
    mypy_api = pytest.importorskip("mypy.api")
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    source = tmp_path / "typed_hyperspherical.py"
    source.write_text(TYPING_SNIPPET, encoding="utf-8")
    stdout, stderr, _ = mypy_api.run(
        [
            "--config-file",
            str(root / "pyproject.toml"),
            "--cache-dir",
            str(mypy_cache_dir),
            "--no-error-summary",
            "--hide-error-context",
            str(source),
        ]
    )
    # only the snippet is checked here (errors in other modules are not this test's)
    errors = [line for line in stdout.splitlines() if source.name in line]
    assert not errors, stdout + stderr


@pytest.mark.parametrize(("n", "d"), [(6, 5), (4, 6), (7, 4), (5, 3), (0, 4), (0, 3)])
def test_addition_sum_matches_label_by_label_sum(n, d):
    # independent left side: the plain sum of Y(u) conj(Y(v)) over every label
    u = RNG.standard_normal((7, d))
    v = RNG.standard_normal((7, d))
    au = cartesian_to_hyperspherical(u)
    av = cartesian_to_hyperspherical(v)
    direct = sum(
        hyperspherical_harmonic(n, labels, list(au), d=d)
        * np.conj(hyperspherical_harmonic(n, labels, list(av), d=d))
        for labels in harmonic_indices(n, d)
    )
    lhs, rhs = addition_theorem_check_d(n, u, v, d=d)
    np.testing.assert_allclose(lhs, direct, rtol=1e-12, atol=1e-13)
    np.testing.assert_allclose(lhs.real, rhs, rtol=1e-12, atol=1e-13)


def test_addition_theorem_high_degree_against_mpmath():
    # dim H_20(R^5) = 3311 labels; the nested sum keeps this fast
    d, n, lam = 5, 20, 1.5
    u = RNG.standard_normal((50, d))
    v = RNG.standard_normal((50, d))
    lhs, rhs = addition_theorem_check_d(n, u, v, d=d)
    t = np.sum(u * v, axis=-1) / (np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1))
    area = float(2 * mpmath.pi ** (mpmath.mpf(d) / 2) / mpmath.gamma(mpmath.mpf(d) / 2))
    with mpmath.workdps(30):
        ratio = [
            float(mpmath.gegenbauer(n, lam, ti) / mpmath.gegenbauer(n, lam, 1)) for ti in t
        ]
    expected = closed_form_dimension(n, d) / area * np.array(ratio)
    scale = closed_form_dimension(n, d) / area
    np.testing.assert_allclose(lhs.real, expected, atol=1e-12 * scale)
    np.testing.assert_allclose(lhs.imag, 0, atol=1e-12 * scale)
    np.testing.assert_allclose(rhs, expected, atol=1e-12 * scale)


def test_signature_conventions_of_the_dimension():
    # at is keyword-only, as in zonal_harmonic; d follows the degree positionally
    with pytest.raises(TypeError):
        zonal_harmonic_d(2, 4, 0.3)  # type: ignore[misc]
    assert zonal_harmonic_d(2, 4, at=0.3) == pytest.approx(
        float(zonal_harmonic_d(2, 4).subs(x, 0.3)), rel=1e-14
    )
    with pytest.raises(TypeError):
        dimension_of_harmonics(3, d=4)  # type: ignore[call-arg]
    from polyharmonics.harmonic_polynomials import dim_harmonic

    with pytest.raises(TypeError):
        dim_harmonic(n=3, d=4)  # type: ignore[call-arg]
    assert dim_harmonic(3, 4) == dimension_of_harmonics(3, 4) == 16
