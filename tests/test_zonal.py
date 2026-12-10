"""Zonal harmonics, reproducing kernel, addition theorem, Unsöld and Funk-Hecke.

The references are independent of the implementation: mpmath (Legendre polynomials,
spherical harmonics with their own phase, Bessel functions), scipy when installed,
sympy's own ``legendre``, closed forms (generating functions, plane-wave and Rayleigh
expansions, Ramamoorthi-Hanrahan) and direct quadrature on the sphere.
"""

from __future__ import annotations

import math

import mpmath
import numpy as np
import pytest
from sympy import (
    Heaviside,
    I,
    Integer,
    Max,
    Rational,
    Symbol,
    cos,
    exp,
    expand,
    factorial,
    integrate,
    pi,
    simplify,
    sin,
    sqrt,
    symbols,
)
from sympy import gegenbauer as sympy_gegenbauer
from sympy import legendre as sympy_legendre

from polyharmonics import real_spherical_harmonic, spherical_harmonic, synthesize
from polyharmonics.symbols import th as TH
from polyharmonics.symbols import x
from polyharmonics.warnings import PrecisionWarning
from polyharmonics.zonal import (
    AdditionTheorem,
    addition_theorem_check,
    apply_funk_hecke,
    funk_hecke,
    heat_kernel,
    poisson_kernel,
    reproducing_kernel,
    unsold,
    zonal_harmonic,
)

RNG = np.random.default_rng(20261209)


def _random_angles(size):
    # uniform on the sphere
    th = np.arccos(RNG.uniform(-1, 1, size))
    phi = RNG.uniform(0, 2 * np.pi, size)
    return th, phi


def _unit(th, phi):
    return np.stack(
        [np.sin(th) * np.cos(phi), np.sin(th) * np.sin(phi), np.cos(th)], axis=-1
    )


def _sphere_grid(n_theta, n_phi):
    """Product rule: Gauss-Legendre in cos θ times the trapezoid rule in φ."""
    nodes, weights = np.polynomial.legendre.leggauss(n_theta)
    th = np.arccos(nodes)
    phi = 2 * np.pi * np.arange(n_phi) / n_phi
    TH_, PHI_ = np.meshgrid(th, phi, indexing="ij")
    W = np.repeat(weights[:, None], n_phi, axis=1) * (2 * np.pi / n_phi)
    return TH_.ravel(), PHI_.ravel(), W.ravel()


def _mp_legendre(n, t):
    return float(mpmath.legendre(n, t))


def _mp_zonal(n, t):
    with mpmath.workdps(30):
        return float((2 * n + 1) / (4 * mpmath.pi) * mpmath.legendre(n, t))


# --- zonal_harmonic ---------------------------------------------------------------------


@pytest.mark.parametrize("n", range(7))
def test_zonal_symbolic_matches_sympy_legendre(n):
    expected = Rational(2 * n + 1, 4) / pi * sympy_legendre(n, x)
    assert expand(zonal_harmonic(n) - expected) == 0


def test_zonal_symbolic_polar():
    assert expand(zonal_harmonic(2, polar=True) - zonal_harmonic(2).subs(x, cos(TH))) == 0


@pytest.mark.parametrize("n", [0, 1, 2, 5, 17, 40])
def test_zonal_numeric_vs_mpmath(n):
    t = RNG.uniform(-1, 1, 25)
    values = zonal_harmonic(n, at=t)
    reference = np.array([_mp_zonal(n, v) for v in t])
    np.testing.assert_allclose(values, reference, rtol=1e-12, atol=1e-14)
    assert isinstance(zonal_harmonic(n, at=0.3), float)
    assert zonal_harmonic(n, at=1.0) == pytest.approx((2 * n + 1) / (4 * math.pi))


def test_zonal_polar_is_scaled_y_n0():
    # Z_n(cos θ) = sqrt((2n+1)/(4π)) Y_n^0 (m = 0: no phase difference with mpmath)
    th = RNG.uniform(0, np.pi, 10)
    for n in range(6):
        values = zonal_harmonic(n, polar=True, at=th)
        reference = [
            math.sqrt((2 * n + 1) / (4 * math.pi))
            * float(mpmath.spherharm(n, 0, t, 0).real)
            for t in th
        ]
        np.testing.assert_allclose(values, reference, rtol=1e-12, atol=1e-14)


def test_zonal_backends():
    assert zonal_harmonic(3, at="1/3", backend="sympy") == Rational(7, 4) / pi * Rational(
        -11, 27
    )
    value = zonal_harmonic(3, at="0.1", backend="mpmath", dps=40)
    with mpmath.workdps(40):
        reference = 7 / (4 * mpmath.pi) * mpmath.legendre(3, mpmath.mpf("0.1"))
        assert abs(value - reference) < mpmath.mpf(10) ** -38
    arr = zonal_harmonic(2, at=["1/2", 1], backend="sympy")
    assert list(arr) == [-Rational(5, 32) / pi, Rational(5, 4) / pi]
    with pytest.raises(ValueError):
        zonal_harmonic(2, backend="mpmath")
    with pytest.raises(ValueError):
        zonal_harmonic(-1)
    with pytest.raises(TypeError):
        zonal_harmonic(2.0)


# --- reproducing kernel -----------------------------------------------------------------


def _mp_kernel(n, u, v):
    """Σ_m Y(u) conj(Y(v)) with mpmath's harmonics (Condon-Shortley; cancels)."""
    total = mpmath.mpc(0)
    for m in range(-n, n + 1):
        total += mpmath.spherharm(n, m, u[0], u[1]) * mpmath.conj(
            mpmath.spherharm(n, m, v[0], v[1])
        )
    return complex(total)


@pytest.mark.parametrize("n", [0, 1, 3, 8])
def test_reproducing_kernel_vs_mpmath_sum(n):
    th1, phi1 = _random_angles(6)
    th2, phi2 = _random_angles(6)
    values = reproducing_kernel(n, np.stack([th1, phi1], -1), np.stack([th2, phi2], -1))
    reference = [
        _mp_kernel(n, (a, b), (c, d))
        for a, b, c, d in zip(th1, phi1, th2, phi2, strict=True)
    ]
    np.testing.assert_allclose(values, np.real(reference), atol=1e-13)
    np.testing.assert_allclose(np.imag(reference), 0, atol=1e-13)


def test_reproducing_kernel_inputs():
    th1, phi1 = _random_angles(5)
    th2, phi2 = _random_angles(4)
    pairs1 = np.stack([th1, phi1], -1)[:, None, :]
    vectors2 = 3.0 * _unit(th2, phi2)[None, :, :]  # not unit: normalized
    values = reproducing_kernel(4, pairs1, vectors2)
    assert values.shape == (5, 4)
    cos_gamma = _unit(th1, phi1) @ _unit(th2, phi2).T
    reference = [[_mp_zonal(4, c) for c in row] for row in cos_gamma]
    np.testing.assert_allclose(values, reference, atol=1e-13)
    scalar = reproducing_kernel(4, [0.0, 0.0, 2.0], (0.0, 1.0))
    assert isinstance(scalar, float)
    assert scalar == pytest.approx(9 / (4 * math.pi))
    with pytest.raises(ValueError):
        reproducing_kernel(1, [1.0, 2.0, 3.0, 4.0], [0.0, 0.0, 1.0])
    with pytest.raises(ValueError):
        reproducing_kernel(1, [0.0, 0.0, 0.0], [0.0, 0.0, 1.0])
    with pytest.raises(ValueError):
        reproducing_kernel(1, np.zeros((3, 2)), np.ones((4, 2)))


@pytest.mark.parametrize("n", [1, 2, 5])
def test_reproducing_property_by_quadrature(n):
    # ∫ K_n(u, v) Y(v) dσ(v) = Y(u) for complex and real harmonics of degree n; the
    # integrand has degree 2n, integrated exactly by the product grid.
    th, phi, w = _sphere_grid(n + 1, 2 * n + 1)
    grid = np.stack([th, phi], -1)
    u_th, u_phi = _random_angles(3)
    kernel = reproducing_kernel(
        n, np.stack([u_th, u_phi], -1)[:, None, :], grid[None, :, :]
    )
    for m in range(-n, n + 1):
        y = spherical_harmonic(n, m, th, phi)
        np.testing.assert_allclose(
            kernel @ (w * y), spherical_harmonic(n, m, u_th, u_phi), atol=1e-13
        )
        s = real_spherical_harmonic(n, m, th, phi)
        np.testing.assert_allclose(
            kernel @ (w * s), real_spherical_harmonic(n, m, u_th, u_phi), atol=1e-13
        )
    # and it annihilates the other degrees
    other = spherical_harmonic(n + 1, 1, th, phi)
    np.testing.assert_allclose(kernel @ (w * other), 0, atol=1e-13)


# --- addition theorem and Unsöld --------------------------------------------------------


@pytest.mark.parametrize("n", [0, 1, 2, 7, 30])
def test_addition_theorem_random_points(n):
    th1, phi1 = _random_angles(200)
    th2, phi2 = _random_angles(200)
    check = addition_theorem_check(n, th1, phi1, th2, phi2)
    assert isinstance(check, AdditionTheorem)
    assert check.lhs.shape == check.rhs.shape == (200,)
    np.testing.assert_allclose(check.lhs.real, check.rhs, atol=1e-12)
    np.testing.assert_allclose(check.lhs.imag, 0, atol=1e-12)
    cos_gamma = np.sum(_unit(th1, phi1) * _unit(th2, phi2), axis=-1)
    reference = [_mp_zonal(n, c) for c in cos_gamma[:20]]
    np.testing.assert_allclose(check.rhs[:20], reference, atol=1e-13)


def test_addition_theorem_lhs_vs_scipy():
    special = pytest.importorskip("scipy.special")
    th1, phi1 = _random_angles(30)
    th2, phi2 = _random_angles(30)
    n = 6
    check = addition_theorem_check(n, th1, phi1, th2, phi2)
    reference = sum(
        special.sph_harm_y(n, m, th1, phi1) * np.conj(special.sph_harm_y(n, m, th2, phi2))
        for m in range(-n, n + 1)
    )
    np.testing.assert_allclose(check.lhs, reference, atol=1e-13)
    rhs = (
        (2 * n + 1)
        / (4 * np.pi)
        * special.eval_legendre(n, np.sum(_unit(th1, phi1) * _unit(th2, phi2), axis=-1))
    )
    np.testing.assert_allclose(check.rhs, rhs, atol=1e-13)


def test_addition_theorem_broadcast_and_scalar():
    th1, phi1 = _random_angles(4)
    th2, phi2 = _random_angles(3)
    check = addition_theorem_check(3, th1[:, None], phi1[:, None], th2, phi2)
    assert check.lhs.shape == check.rhs.shape == (4, 3)
    np.testing.assert_allclose(check.lhs, check.rhs, atol=1e-13)
    lhs, rhs = addition_theorem_check(2, 0.3, 0.1, 0.3, 0.1)
    assert isinstance(lhs, complex) and isinstance(rhs, float)
    assert rhs == pytest.approx(5 / (4 * math.pi))
    with pytest.raises(ValueError):
        addition_theorem_check(1, np.zeros(3), np.zeros(3), np.zeros(4), np.zeros(4))
    with pytest.raises(TypeError):
        addition_theorem_check(1, 0, 0, 0, 0, exact="yes")


@pytest.mark.parametrize("n", [1, 2])
def test_addition_theorem_exact_symbols(n):
    a, b, c, d = symbols("a b c d", real=True)
    check = addition_theorem_check(n, a, b, c, d, exact=True)
    assert simplify(check.lhs - check.rhs) == 0


def test_addition_theorem_exact_numbers():
    check = addition_theorem_check(3, pi / 4, pi / 3, pi / 2, pi / 6, exact=True)
    assert simplify(check.lhs - check.rhs) == 0
    cos_gamma = sqrt(6) / 4  # cos(π/4)·0 + sin(π/4)·1·cos(π/6)
    assert simplify(check.rhs - Rational(7, 4) / pi * sympy_legendre(3, cos_gamma)) == 0


@pytest.mark.parametrize("n", [0, 1, 4, 13, 60])
def test_unsold_numeric(n):
    th, phi = _random_angles(50)
    values = unsold(n, th, phi)
    np.testing.assert_allclose(values, (2 * n + 1) / (4 * np.pi), rtol=1e-12)
    assert unsold(n, theta=0.4, phi=1.0) == pytest.approx((2 * n + 1) / (4 * np.pi))
    assert isinstance(unsold(n, 0.4, 1.0), float)


@pytest.mark.parametrize("n", range(6))
def test_unsold_symbolic(n):
    assert unsold(n) == Rational(2 * n + 1, 4) / pi


def test_unsold_errors():
    with pytest.raises(ValueError):
        unsold(2, 0.3)
    with pytest.raises(TypeError):
        unsold(2, 0.3, 0.1, theta=0.3)


# --- Funk-Hecke: exact ------------------------------------------------------------------


def _monomial_eigenvalue(k, n):
    """2π ∫ t^k P_n(t) dt (Gradshteyn & Ryzhik 7.126.1)."""
    if k < n or (k - n) % 2:
        return Integer(0)
    return (
        2
        * pi
        * 2 ** (n + 1)
        * factorial(k)
        * factorial((k + n) // 2)
        / (factorial((k - n) // 2) * factorial(k + n + 1))
    )


@pytest.mark.parametrize("k", range(7))
def test_funk_hecke_monomials_exact(k):
    for n in range(7):
        assert funk_hecke(x**k, n) == _monomial_eigenvalue(k, n)


def test_funk_hecke_other_variable_and_callable_exact():
    t = Symbol("t")
    assert funk_hecke(t**3, 1) == _monomial_eigenvalue(3, 1)
    assert funk_hecke(lambda s: s**4, 2, method="exact") == _monomial_eigenvalue(4, 2)
    assert funk_hecke(1, 0) == 4 * pi
    assert funk_hecke(Integer(1), 3) == 0
    s = Symbol("s")
    assert simplify(funk_hecke(s * t**2, 0, var=t) - 4 * pi * s / 3) == 0
    # several symbols, x among them: x is the variable
    a = Symbol("a")
    assert simplify(funk_hecke(a * x, 1) - 4 * pi * a / 3) == 0


@pytest.mark.parametrize("n", range(4))
def test_funk_hecke_poisson_exact(n):
    r = Rational(1, 2)
    kernel = (1 - r**2) / (1 - 2 * r * x + r**2) ** Rational(3, 2)
    assert funk_hecke(kernel, n) == 4 * pi * r**n
    assert funk_hecke(poisson_kernel(Rational(1, 3)), n) == Rational(1, 3) ** n


def test_funk_hecke_lambertian_and_hemisphere():
    # Ramamoorthi & Hanrahan (2001): Â_0 = π, Â_1 = 2π/3, Â_2 = π/4, Â_3 = 0, Â_4 = -π/24
    expected = [pi, 2 * pi / 3, pi / 4, 0, -pi / 24]
    assert [funk_hecke(Max(x, 0), n) for n in range(5)] == expected
    # hemisphere indicator: 2π ∫_0^1 P_n = 2π (P_{n-1}(0) - P_{n+1}(0)) / (2n+1)
    for n in range(5):
        reference = (
            2 * pi
            if n == 0
            else 2
            * pi
            * (sympy_legendre(n - 1, 0) - sympy_legendre(n + 1, 0))
            / (2 * n + 1)
        )
        assert simplify(funk_hecke(Heaviside(x), n) - reference) == 0


# --- Funk-Hecke: numeric ----------------------------------------------------------------


def _mp_sph_in(n, z):
    """Modified spherical Bessel i_n(z) = sqrt(π/(2z)) I_{n+1/2}(z)."""
    return float(mpmath.sqrt(mpmath.pi / (2 * z)) * mpmath.besseli(n + 0.5, z))


def _mp_sph_jn(n, z):
    return float(mpmath.sqrt(mpmath.pi / (2 * z)) * mpmath.besselj(n + 0.5, z))


# tiny eigenvalues warn (only absolute accuracy): checked separately
@pytest.mark.filterwarnings("ignore::polyharmonics.warnings.PrecisionWarning")
@pytest.mark.parametrize("kappa", [0.5, 3.0, 10.0])
def test_funk_hecke_exponential_kernel(kappa):
    # e^{κt} = Σ (2n+1) i_n(κ) P_n(t)  =>  λ_n = 4π i_n(κ)
    for n in (0, 1, 2, 5, 12):
        value = funk_hecke(lambda t, k=kappa: np.exp(k * t), n)
        assert isinstance(value, float)
        # the integrand is of size e^κ: cancellation limits the absolute accuracy
        reference = 4 * math.pi * _mp_sph_in(n, kappa)
        scale = 4 * math.pi * math.exp(kappa)
        assert value == pytest.approx(reference, rel=1e-12, abs=1e-14 * scale)
        sympy_value = funk_hecke(exp(kappa * x), n, method="quad")
        assert sympy_value == pytest.approx(value, rel=1e-13)


def test_funk_hecke_plane_wave_complex():
    # e^{iκt} = Σ (2n+1) i^n j_n(κ) P_n(t)  =>  λ_n = 4π i^n j_n(κ)
    kappa = 2.5
    for n in range(6):
        value = funk_hecke(lambda t: np.exp(1j * kappa * t), n)
        assert isinstance(value, complex)
        expected = 4 * math.pi * (1j**n) * _mp_sph_jn(n, kappa)
        assert value == pytest.approx(expected, abs=1e-13)


# tiny eigenvalues warn (only absolute accuracy): checked separately
@pytest.mark.filterwarnings("ignore::polyharmonics.warnings.PrecisionWarning")
def test_funk_hecke_poisson_and_heat_numeric():
    for r in (0.3, 0.6):
        values = [funk_hecke(poisson_kernel(r), n) for n in range(15)]
        np.testing.assert_allclose(
            values, [r**n for n in range(15)], rtol=1e-12, atol=1e-14
        )
    for tau in (0.05, 0.5):
        heat = heat_kernel(tau)
        values = [funk_hecke(heat, n) for n in range(10)]
        np.testing.assert_allclose(
            values,
            [math.exp(-n * (n + 1) * tau) for n in range(10)],
            rtol=1e-12,
            atol=1e-14,
        )


def test_funk_hecke_auto_falls_back_to_quadrature():
    f = sin(exp(x))  # no closed form for sympy
    numeric = funk_hecke(f, 1, method="quad")
    reference = float(
        2 * mpmath.pi * mpmath.quad(lambda t: mpmath.sin(mpmath.exp(t)) * t, [-1, 1])
    )
    assert numeric == pytest.approx(reference, rel=1e-13)
    assert funk_hecke(f, 1) == pytest.approx(reference, rel=1e-13)
    with pytest.raises(ValueError, match="exactly"):
        funk_hecke(f, 1, method="exact")


def test_funk_hecke_not_vectorized_callable():
    value = funk_hecke(lambda t: math.exp(t), 2)
    assert value == pytest.approx(4 * math.pi * _mp_sph_in(2, 1.0), rel=1e-12)
    assert funk_hecke(lambda t: 2.0, 0) == pytest.approx(8 * math.pi)


@pytest.mark.parametrize("n", [0, 2, 3])
def test_funk_hecke_vs_direct_sphere_quadrature(n):
    # ∫ f(u·v) Y_n^m(v) dσ(v) = λ_n Y_n^m(u), with an independent product grid.
    kappa = 1.7

    def f(t):
        return np.exp(kappa * t) + 0.3 * t**3

    th, phi, w = _sphere_grid(40, 81)
    grid = _unit(th, phi)
    u_th, u_phi = _random_angles(4)
    u = _unit(u_th, u_phi)
    kernel = f(u @ grid.T)
    eigenvalue = funk_hecke(f, n)
    for m in range(-n, n + 1):
        integral = kernel @ (w * spherical_harmonic(n, m, th, phi))
        np.testing.assert_allclose(
            integral, eigenvalue * spherical_harmonic(n, m, u_th, u_phi), atol=1e-12
        )


def test_funk_hecke_other_dimensions_delegate_to_funk_hecke_d():
    # On S^(d-1): λ_n = |S^(d-2)| ∫ f(t) C_n^λ(t)/C_n^λ(1) (1-t²)^((d-3)/2) dt with
    # λ = (d-2)/2; for d = 4, |S²| = 4π, λ = 1 and the weight is sqrt(1 - t²).
    t = symbols("t")
    ratio = sympy_gegenbauer(2, 1, t) / sympy_gegenbauer(2, 1, 1)
    expected = 4 * pi * integrate(t**2 * ratio * sqrt(1 - t**2), (t, -1, 1))
    assert simplify(funk_hecke(x**2, 2, d=4) - expected) == 0
    assert funk_hecke(x**2, 2, d=3) == funk_hecke(x**2, 2)
    with pytest.raises(TypeError):
        funk_hecke(x, 1, dim=4)  # type: ignore[call-overload]
    with pytest.raises(ValueError):
        funk_hecke(x, 1, d=1)


def test_funk_hecke_errors():
    with pytest.raises(ValueError):
        funk_hecke(x, 1, method="numeric")
    a, b = symbols("a b")
    with pytest.raises(ValueError, match="var="):
        funk_hecke(a * b, 1)
    with pytest.raises(ValueError, match="free parameters"):
        funk_hecke(a * x, 1, method="quad")
    with pytest.raises(TypeError):
        funk_hecke("x**2", 1)
    with pytest.raises(TypeError):
        funk_hecke(lambda t: 1.0, 1, method="exact")
    with pytest.raises(ValueError):
        funk_hecke(x, 1, quad_order=0)
    with pytest.raises(TypeError):
        funk_hecke(x, 1, var="x")


# tiny eigenvalues warn (only absolute accuracy): checked separately
@pytest.mark.filterwarnings("ignore::polyharmonics.warnings.PrecisionWarning")
def test_funk_hecke_quad_order_exact_for_polynomials():
    # n + k < 2 * order: Gauss-Legendre is exact
    for k in range(6):
        value = funk_hecke(lambda t, k=k: t**k, 3, quad_order=5)
        assert value == pytest.approx(float(_monomial_eigenvalue(k, 3)), abs=1e-14)


# --- apply_funk_hecke -------------------------------------------------------------------


def test_apply_funk_hecke_array_and_mapping():
    L = 4
    coeffs = RNG.normal(size=(L + 1) ** 2) + 1j * RNG.normal(size=(L + 1) ** 2)
    r = 0.4
    result = apply_funk_hecke(poisson_kernel(r), coeffs)
    degrees = np.repeat(np.arange(L + 1), 2 * np.arange(L + 1) + 1)
    np.testing.assert_allclose(result, coeffs * r**degrees, rtol=1e-12)
    # several fields along a trailing axis
    stacked = np.stack([coeffs.real, coeffs.imag], axis=-1)
    out = apply_funk_hecke(poisson_kernel(r), stacked)
    assert out.shape == stacked.shape
    np.testing.assert_allclose(out[:, 1], coeffs.imag * r**degrees, rtol=1e-12)
    exact = apply_funk_hecke(x**2, {(0, 0): 1, (2, -1): Rational(1, 2), (1, 1): 3})
    assert exact == {(0, 0): 4 * pi / 3, (2, -1): 4 * pi / 15, (1, 1): 0}
    numeric_map = apply_funk_hecke(poisson_kernel(0.5), {(3, 2): 2.0})
    assert numeric_map[(3, 2)] == pytest.approx(0.25)
    with pytest.raises(ValueError):
        apply_funk_hecke(x, np.ones(5))
    with pytest.raises(ValueError):
        apply_funk_hecke(x, {})
    with pytest.raises(TypeError):
        apply_funk_hecke(x, {1: 2.0})
    with pytest.raises(TypeError):
        apply_funk_hecke(Symbol("a") * x, np.ones(4))


def test_apply_funk_hecke_matches_sphere_convolution():
    # Synthesize g, convolve with f by direct quadrature and compare with the
    # synthesis of the transformed coefficients.
    L = 3
    coeffs = RNG.normal(size=(L + 1) ** 2)

    def f(t):
        return np.exp(2 * t)

    th, phi, w = _sphere_grid(40, 81)
    g = synthesize(coeffs, th, phi, real=True)
    u_th, u_phi = _random_angles(5)
    convolved = f(_unit(u_th, u_phi) @ _unit(th, phi).T) @ (w * g)
    transformed = apply_funk_hecke(f, coeffs)
    np.testing.assert_allclose(
        synthesize(transformed, u_th, u_phi, real=True), convolved, atol=1e-12
    )


# --- kernels ----------------------------------------------------------------------------


def test_poisson_kernel_values():
    r = 0.5
    t = np.linspace(-1, 1, 7)
    # generating function: Σ (2n+1)/(4π) r^n P_n(t)
    series = sum(
        (2 * n + 1) / (4 * math.pi) * r**n * np.array([_mp_legendre(n, v) for v in t])
        for n in range(80)
    )
    np.testing.assert_allclose(poisson_kernel(r, at=t), series, rtol=1e-12)
    np.testing.assert_allclose(poisson_kernel(r)(t), series, rtol=1e-12)
    assert poisson_kernel(Rational(1, 2), at=0.2) == pytest.approx(
        float(poisson_kernel(0.5, at=0.2))
    )
    s = Symbol("r")
    assert poisson_kernel(s).free_symbols == {s, x}
    with pytest.raises(ValueError):
        poisson_kernel(1.0)
    with pytest.raises(ValueError):
        poisson_kernel(-0.1)


def test_heat_kernel_values():
    tau = Symbol("tau", positive=True)
    expr = heat_kernel(tau, nmax=2)
    assert (
        simplify(
            expr
            - sum(
                Rational(2 * k + 1, 4) / pi * exp(-k * (k + 1) * tau) * sympy_legendre(k, x)
                for k in range(3)
            )
        )
        == 0
    )
    with pytest.raises(ValueError):
        heat_kernel(tau)
    with pytest.raises(ValueError):
        heat_kernel(0.0)
    values = heat_kernel(0.3, at=[0.1, 0.9])
    reference = [
        sum(
            (2 * k + 1) / (4 * math.pi) * math.exp(-k * (k + 1) * 0.3) * _mp_legendre(k, v)
            for k in range(40)
        )
        for v in (0.1, 0.9)
    ]
    np.testing.assert_allclose(values, reference, rtol=1e-13)
    # truncation: λ_n = 0 beyond nmax
    with pytest.warns(PrecisionWarning, match="few or no correct digits"):
        truncated = funk_hecke(heat_kernel(0.3, nmax=2), 3)
    assert truncated == pytest.approx(0, abs=1e-14)


# --- adaptive quadrature ----------------------------------------------------------------


def test_funk_hecke_peaked_kernels_adaptive():
    # The default quadrature refines until convergence: the Poisson kernel near r = 1
    # and the heat kernel at small τ (hundreds of terms) need thousands of nodes.
    for r in (0.95, 0.99):
        values = [funk_hecke(poisson_kernel(r), n) for n in range(8)]
        np.testing.assert_allclose(values, [r**n for n in range(8)], atol=1e-11)
    tau = 0.002
    values = [funk_hecke(heat_kernel(tau), n) for n in range(8)]
    np.testing.assert_allclose(
        values, [math.exp(-n * (n + 1) * tau) for n in range(8)], atol=1e-12
    )


def test_funk_hecke_warns_when_not_converged():
    from polyharmonics.warnings import PrecisionWarning

    with pytest.warns(PrecisionWarning, match="did not converge"):
        funk_hecke(poisson_kernel(0.999), 2)


def test_gauss_legendre_newton_nodes():
    from polyharmonics.zonal import _gauss_legendre

    for order in (200, 1000):
        nodes, weights = _gauss_legendre(order)
        assert np.all(np.diff(nodes) > 0)
        # exact for polynomials of degree < 2 * order
        for k in (0, 2, 50, 2 * order - 2):
            assert np.sum(weights * nodes**k) == pytest.approx(2 / (k + 1), rel=1e-12)
        assert np.sum(weights * np.exp(nodes)) == pytest.approx(
            math.e - 1 / math.e, rel=1e-14
        )
    # first nodes (the hardest, near -1) against mpmath at 40 digits
    order = 300
    nodes, weights = _gauss_legendre(order)
    with mpmath.workdps(40):
        for i in (0, 1, 7):
            root = mpmath.findroot(lambda t: mpmath.legendre(order, t), nodes[i])
            slope = mpmath.diff(lambda t: mpmath.legendre(order, t), root)
            assert abs(nodes[i] - root) < 1e-16
            weight = 2 / ((1 - root**2) * slope**2)
            assert abs(weights[i] / weight - 1) < 5e-12


def test_zonal_verify_smoke():
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        angles = np.linspace(0, np.pi, 9)
        values = zonal_harmonic(7, at=np.cos(angles), verify=1e-12)
        polar = zonal_harmonic(7, polar=True, at=angles, verify=1e-12)
    np.testing.assert_allclose(values, polar, atol=1e-15)


# --- regression tests (verifier findings) -----------------------------------------------


def test_funk_hecke_warns_for_eigenvalues_below_the_rounding_level():
    from polyharmonics.warnings import PrecisionWarning

    # e^{40t}: λ_60 = 4π sqrt(π/80) I_{60.5}(40) ≈ 0.098 while 2π∫|f| ≈ 3.7e16, so the
    # quadrature cancellation leaves no correct digit: it must warn.
    with pytest.warns(PrecisionWarning, match="few or no correct digits"):
        funk_hecke(lambda t: np.exp(40 * t), 60)
    with pytest.warns(PrecisionWarning, match="few or no correct digits"):
        funk_hecke(poisson_kernel(0.9), 300)  # 0.9**300 ≈ 1.9e-14, 2π∫|f| = 1
    # ordinary eigenvalues do not warn, and agree with independent references
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error", PrecisionWarning)
        for n in range(4):
            assert funk_hecke(poisson_kernel(0.5), n) == pytest.approx(0.5**n, rel=1e-14)
        # λ_20 ≈ 3e-4 against 2π∫|f| ≈ 1.4e4: within the documented 1e-14 · 2π∫|f|
        scale = 2 * math.pi * (math.exp(10) - math.exp(-10)) / 10
        assert funk_hecke(lambda t: np.exp(10 * t), 20) == pytest.approx(
            4 * math.pi * _mp_sph_in(20, 10.0), abs=1e-14 * scale
        )
        assert funk_hecke(heat_kernel(0.1), 2) == pytest.approx(math.exp(-0.6), rel=1e-13)


def test_gauss_legendre_exact_for_all_orders():
    # Newton nodes for every order (numpy's leggauss loses ~1e-14 at 128 nodes):
    # Σ w P_k(x_i) = 2 δ_k0 for k < 2N, with P_k from numpy's independent legvander.
    from numpy.polynomial import legendre as npleg

    from polyharmonics.zonal import _gauss_legendre

    for order in (1, 2, 5, 33, 64, 128, 129):
        nodes, weights = _gauss_legendre(order)
        moments = weights @ npleg.legvander(nodes, 2 * order - 1)
        moments[0] -= 2
        assert np.max(np.abs(moments)) < 2e-15, order
    with pytest.warns(PrecisionWarning):  # λ_2 = 0 exactly: absolute accuracy only
        value = funk_hecke(lambda t: 1.0, 2)
    assert abs(value) < 1e-14


def test_funk_hecke_auto_cost_controls(monkeypatch):
    import polyharmonics.zonal as zonal

    calls = []
    original = zonal._exact_eigenvalue

    def spy(expr, var, n):
        calls.append(n)
        return original(expr, var, n)

    monkeypatch.setattr(zonal, "_exact_eigenvalue", spy)
    # kernels outside the simple classes go straight to the quadrature
    f = exp(sin(x))
    reference = float(
        2
        * mpmath.pi
        * mpmath.quad(lambda t: mpmath.exp(mpmath.sin(t)) * mpmath.legendre(5, t), [-1, 1])
    )
    assert funk_hecke(f, 5) == pytest.approx(reference, rel=1e-12, abs=1e-14)
    assert calls == []
    # after the first sympy failure the remaining degrees use one quadrature sweep
    monkeypatch.setattr(zonal, "_exact_eigenvalue", lambda expr, var, n: calls.append(n))
    result = apply_funk_hecke(x**2, np.ones(16))
    assert calls == [0]
    degrees = np.repeat(np.arange(4), 2 * np.arange(4) + 1)
    expected = np.array([float(_monomial_eigenvalue(2, n)) for n in range(4)])
    np.testing.assert_allclose(result, expected[degrees], atol=1e-14)
    # a slow exact degree also switches the rest of the sweep to the quadrature
    calls.clear()
    monkeypatch.setattr(zonal, "_exact_eigenvalue", spy)
    monkeypatch.setattr(zonal, "_EXACT_TIME_BUDGET", -1.0)
    mixed = apply_funk_hecke(x**2, {(0, 0): 1, (2, 0): 1})
    assert calls == [0]
    assert mixed[(0, 0)] == 4 * pi / 3
    assert mixed[(2, 0)] == pytest.approx(float(8 * pi / 15), rel=1e-14)
    # ... but never for a single degree (exact zero: no warning, no quadrature) nor
    # for kernels with free parameters (no quadrature possible)
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert funk_hecke(x**3, 2) == 0
        a = Symbol("a")
        assert simplify(funk_hecke(a * x, 1) - 4 * pi * a / 3) == 0
        swept = apply_funk_hecke(a * x, {(0, 0): 1, (1, 0): 1})
    assert swept[(0, 0)] == 0
    assert simplify(swept[(1, 0)] - 4 * pi * a / 3) == 0


def test_simple_kernel_classes():
    from polyharmonics.zonal import _try_exact

    r = Rational(1, 2)
    simple = [
        x**3 + 1,
        Max(x, 0),
        Heaviside(x),
        (1 - r**2) / (1 - 2 * r * x + r**2) ** Rational(3, 2),
        exp(2 * x) * x**2,
        x / (2 - x),
        exp(3 * I * x),  # plane wave
        Symbol("a") * exp(sin(x)),  # free parameter: sympy is the only option
    ]
    hard = [
        exp(sin(x)),
        exp(x) * cos(3 * x),
        x**3 * exp(-1 / (1 - x**2)),
        cos(x) ** 2,
        sin(3 * x),  # minutes at n = 20
        sqrt(1 - x**2),
        exp(2.5 * x),  # floating point: sympy's formula cancels catastrophically
    ]
    assert all(_try_exact(e, x) for e in simple)
    assert not any(_try_exact(e, x) for e in hard)


def test_heat_kernel_rejects_infinite_tau():
    for tau in (float("inf"), 1e308 * 10):
        with pytest.raises(ValueError, match="finite"):
            heat_kernel(tau, at=0.5)
    assert heat_kernel(1e300, at=0.5) == pytest.approx(1 / (4 * math.pi), rel=1e-15)


def test_symbolic_parameter_with_numeric_at():
    with pytest.raises(TypeError, match="numeric r"):
        poisson_kernel(Symbol("r", positive=True), at=0.3)
    with pytest.raises(TypeError, match="numeric tau"):
        heat_kernel(Symbol("tau", positive=True), nmax=2, at=0.3)


def test_funk_hecke_powers_of_linear_functions_fast_and_exact():
    # u = a + b t substitution: the Poisson kernel at high degree is instantaneous
    # (sympy's integrate needs minutes at n = 20) and exactly r^n.
    import time

    r = Rational(1, 2)
    kernel = (1 - r**2) / (1 - 2 * r * x + r**2) ** Rational(3, 2)
    start = time.perf_counter()
    for n in (20, 40):
        assert funk_hecke(kernel, n) == 4 * pi * r**n
    assert time.perf_counter() - start < 10
    # other powers and the logarithmic case (exponent -1), against mpmath; the
    # logarithms are collected, not combined into log(3**k) with a huge k
    a = Symbol("a", positive=True)
    for f, n in ((x / (2 - x), 30), (x**2 * sqrt(3 + x), 5), (1 / (2 - x), 12)):
        value = funk_hecke(f, n)
        assert len(str(value)) < 300
        g = lambdify_mp(f)
        reference = (
            2
            * mpmath.pi
            * mpmath.quad(lambda t, g=g, n=n: g(t) * mpmath.legendre(n, t), [-1, 1])
        )
        assert complex(value.evalf(30)) == pytest.approx(complex(reference), abs=1e-14)
    # symbolic parameter whose sign is known
    value = funk_hecke((a + 2 + x) ** Rational(1, 2), 0)
    assert value.subs(a, 1).evalf(20) == pytest.approx(
        float(2 * mpmath.pi * mpmath.quad(lambda t: mpmath.sqrt(3 + t), [-1, 1]))
    )


def lambdify_mp(f):
    from sympy import lambdify

    return lambdify(x, f, modules="mpmath")
