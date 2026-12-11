"""Tests of polyharmonics.series (Legendre, associated Legendre and Laplace series).

The references are independent of the implementation: sympy's own ``legendre`` and
``integrate``, published closed forms (|x|, sign(x), generating function, Rayleigh's
plane-wave expansion), mpmath (modified Bessel functions, adaptive quadrature) and
scipy (spherical Bessel functions, ``lpmv`` and ``sph_harm_y`` with the phase
``(-1)^m`` of this package).
"""

from __future__ import annotations

import math

import mpmath
import numpy as np
import pytest
import sympy
from sympy import (
    Abs,
    I,
    Rational,
    Symbol,
    cos,
    exp,
    factorial,
    jn,
    lambdify,
    sign,
    sin,
    sqrt,
)

from polyharmonics.series import (
    LaplaceSeries,
    LegendreSeries,
    associated_legendre_series,
    laplace_series,
    legendre_series,
)
from polyharmonics.symbols import phi, th, x

# --- references ---------------------------------------------------------------------------


def sympy_legendre_coefficient(f, n):
    """``(2n+1)/2 ∫ f P_n`` with sympy's own Legendre polynomials."""
    return Rational(2 * n + 1, 2) * sympy.integrate(f * sympy.legendre(n, x), (x, -1, 1))


def abs_coefficient(n):
    """Closed form of the Legendre coefficients of |x|."""
    if n == 0:
        return Rational(1, 2)
    if n % 2:
        return sympy.Integer(0)
    k = n // 2
    return (
        (-1) ** (k + 1)
        * (4 * k + 1)
        * factorial(2 * k - 2)
        / (2 ** (2 * k) * factorial(k - 1) * factorial(k + 1))
    )


def sign_coefficient(n):
    """Closed form of the Legendre coefficients of sign(x)."""
    if n % 2 == 0:
        return sympy.Integer(0)
    k = (n - 1) // 2
    return (
        (-1) ** k
        * (4 * k + 3)
        * factorial(2 * k)
        / (2 ** (2 * k + 1) * factorial(k) * factorial(k + 1))
    )


def lib_lpmv(m, n, v):
    """``P_n^m`` of this package (no Condon-Shortley phase) from scipy's ``lpmv``."""
    special = pytest.importorskip("scipy.special")
    return (-1) ** m * special.lpmv(m, n, v)


def lib_sph_harm(n, m, theta, azimuth):
    """``Y_n^m`` of this package from scipy's ``sph_harm_y``."""
    special = pytest.importorskip("scipy.special")
    return (-1) ** m * special.sph_harm_y(n, m, theta, azimuth)


def lib_real_sph_harm(n, m, theta, azimuth):
    """``S_n^m`` of this package from the complex harmonics."""
    if m > 0:
        return math.sqrt(2) * lib_sph_harm(n, m, theta, azimuth).real
    if m < 0:
        return math.sqrt(2) * lib_sph_harm(n, -m, theta, azimuth).imag
    return lib_sph_harm(n, 0, theta, azimuth).real


def scipy_sphere_coefficients(function, L, n_theta=40):
    """``∫ f conj(Y_n^m) dΩ`` on a Gauss-Legendre × equispaced grid (numpy + scipy)."""
    nodes, weights = np.polynomial.legendre.leggauss(n_theta)
    theta = np.arccos(nodes)[:, None]
    n_phi = 2 * n_theta
    azimuth = (2 * np.pi * np.arange(n_phi) / n_phi)[None, :]
    values = function(theta, azimuth)
    w = weights[:, None] * (2 * np.pi / n_phi)
    return {
        (n, m): complex(np.sum(w * values * np.conj(lib_sph_harm(n, m, theta, azimuth))))
        for n in range(L + 1)
        for m in range(-n, n + 1)
    }


# --- Legendre series: exact coefficients ------------------------------------------------


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_polynomials_are_reproduced_exactly(seed):
    rng = np.random.default_rng(seed)
    degree = int(rng.integers(2, 8))
    p = sum(
        Rational(int(rng.integers(-9, 10)), int(rng.integers(1, 7))) * x**k
        for k in range(degree + 1)
    )
    s = legendre_series(p, degree + 2)
    assert sympy.expand(s.to_expr() - p) == 0
    assert all(c == 0 for c in s.coefficients[degree + 1 :])
    for n in range(degree + 1):
        assert s.coefficients[n] == sympy_legendre_coefficient(p, n)
    errors = s.l2_errors()
    assert errors[degree] == 0 and errors[-1] == 0
    # a truncated polynomial series is the L² projection: compare with sympy
    t = legendre_series(p, degree - 1)
    residual = sympy.integrate((p - t.to_expr()) ** 2, (x, -1, 1))
    assert t.l2_error() == pytest.approx(math.sqrt(residual), rel=1e-12)


def test_abs_closed_form():
    s = legendre_series(Abs(x), 20)
    assert s.coefficients == tuple(abs_coefficient(n) for n in range(21))
    assert s.coefficients[:5] == (Rational(1, 2), 0, Rational(5, 8), 0, Rational(-3, 16))


def test_sign_closed_form():
    s = legendre_series(sign(x), 21)
    assert s.coefficients == tuple(sign_coefficient(n) for n in range(22))
    assert s.coefficients[:4] == (0, Rational(3, 2), 0, Rational(-7, 8))


def test_heaviside_and_piecewise_agree_with_sympy():
    f = sympy.Heaviside(x - Rational(1, 3))
    s = legendre_series(f, 5)
    for n in range(6):
        ref = Rational(2 * n + 1, 2) * sympy.integrate(
            sympy.legendre(n, x), (x, Rational(1, 3), 1)
        )
        assert sympy.simplify(s.coefficients[n] - ref) == 0
    g = sympy.Piecewise((x**2, x < 0), (x, True))
    s = legendre_series(g, 4)
    for n in range(5):
        ref = Rational(2 * n + 1, 2) * (
            sympy.integrate(x**2 * sympy.legendre(n, x), (x, -1, 0))
            + sympy.integrate(x * sympy.legendre(n, x), (x, 0, 1))
        )
        assert s.coefficients[n] == ref


@pytest.mark.parametrize("t", [Rational(1, 2), Rational(1, 3), Rational(-2, 5)])
def test_generating_function(t):
    s = legendre_series(1 / sqrt(1 - 2 * x * t + t**2), 8)
    assert s.coefficients == tuple(t**n for n in range(9))


def test_exponential_matches_modified_bessel():
    s = legendre_series(exp(x), 20)
    ref = [
        float((2 * n + 1) * mpmath.sqrt(mpmath.pi / 2) * mpmath.besseli(n + 0.5, 1))
        for n in range(21)
    ]
    np.testing.assert_allclose(s.numeric_coefficients(), ref, rtol=1e-14, atol=0)
    assert s.coefficients[1] == 3 * exp(-1)


def test_plane_wave_numeric_k():
    special = pytest.importorskip("scipy.special")
    k = 2.5  # a float: rationalized to 5/2 before the exact integration
    s = legendre_series(exp(I * k * x), 15)
    ref = [1j**n * (2 * n + 1) * special.spherical_jn(n, k) for n in range(16)]
    np.testing.assert_allclose(s.numeric_coefficients(), ref, rtol=1e-12, atol=1e-15)


def test_plane_wave_symbolic_k_is_rayleigh():
    k = Symbol("k", positive=True)
    s = legendre_series(exp(I * k * x), 3)
    for n in range(4):
        ref = sympy.expand_func(I**n * (2 * n + 1) * jn(n, k))
        assert sympy.simplify(s.coefficients[n] - ref) == 0
    numeric = s.subs(k, 2)
    points = np.linspace(-1, 1, 7)
    exact = legendre_series(exp(2 * I * x), 3)
    np.testing.assert_allclose(numeric(points), exact(points), rtol=1e-13)


def test_subs_with_a_float_keeps_the_coefficients_exact():
    special = pytest.importorskip("scipy.special")
    k = Symbol("k", positive=True)
    wave = legendre_series(exp(I * k * x), 15)
    ref = [1j**n * (2 * n + 1) * special.spherical_jn(n, 2.5) for n in range(16)]
    for numeric in (wave.subs(k, 2.5), wave.subs({k: 2.5}), wave.subs([(k, 2.5)])):
        np.testing.assert_allclose(
            numeric.numeric_coefficients(), ref, rtol=1e-12, atol=1e-15
        )


def test_norm_fallback_without_closed_form():
    # |sqrt(2 + x)|² keeps a conjugate: the norm comes from mpmath.quad
    f = sqrt(2 + x)
    s = legendre_series(f, 6)
    partial = lambdify(x, s.to_expr(3), "mpmath")
    with mpmath.workdps(30):
        ref = mpmath.sqrt(
            mpmath.quad(lambda v: (mpmath.sqrt(2 + v) - partial(v)) ** 2, [-1, 1])
        )
    assert s.l2_errors()[3] == pytest.approx(float(ref), rel=1e-10)
    lap = laplace_series(sqrt(2 + cos(th)), 4)
    np.testing.assert_allclose(
        lap.l2_errors(), math.sqrt(2 * math.pi) * s.l2_errors()[:5], rtol=1e-9
    )


def test_polar_input_is_rewritten_in_x():
    s = legendre_series(cos(th) ** 2, 2)
    assert s.coefficients == (Rational(1, 3), 0, Rational(2, 3))
    assert sympy.simplify(s.to_expr(polar=True) - cos(th) ** 2) == 0


def test_interval_mapping():
    s = legendre_series(x**2, 2, interval=(0, 2))
    assert s.coefficients == (Rational(4, 3), 2, Rational(2, 3))
    assert sympy.expand(s.to_expr() - x**2) == 0
    assert s(1.5) == pytest.approx(2.25, abs=1e-14)
    q = legendre_series(lambda v: np.exp(v), 12, method="quadrature", interval=(1, 3))
    points = np.linspace(1, 3, 9)
    np.testing.assert_allclose(q(points), np.exp(points), rtol=1e-11)


# --- evaluation and partial sums --------------------------------------------------------


def test_evaluation_matches_sympy_partial_sums():
    s = legendre_series(Abs(x), 10)
    points = np.linspace(-1, 1, 11)
    sums = s.partial_sums(points)
    assert sums.shape == (11, 11)
    for n in (0, 3, 6, 10):
        ref = sum(abs_coefficient(k) * sympy.legendre(k, x) for k in range(n + 1))
        ref_values = lambdify(x, ref, "numpy")(points) * np.ones_like(points)
        np.testing.assert_allclose(sums[n], ref_values, rtol=1e-13, atol=1e-14)
        np.testing.assert_allclose(s.partial_sum(n)(points), ref_values, atol=1e-14)
    assert isinstance(s(0.3), float)
    assert s(np.zeros((2, 3))).shape == (2, 3)
    assert s(0.4, polar=True) == pytest.approx(s(math.cos(0.4)), abs=1e-15)


def test_partial_sum_and_to_expr_truncation():
    s = legendre_series(exp(x), 6)
    assert s.partial_sum(2).degree == 2
    assert s.partial_sum(2).coefficients == s.coefficients[:3]
    assert s.to_expr(2) == s.partial_sum(2).to_expr()
    with pytest.raises(ValueError):
        s.partial_sum(7)
    with pytest.raises(ValueError):
        s.to_expr(7)


# --- errors and convergence -------------------------------------------------------------


def test_l2_errors_of_abs_are_exact():
    errors = legendre_series(Abs(x), 4).l2_errors()
    np.testing.assert_allclose(
        errors**2, [1 / 6, 1 / 6, 1 / 96, 1 / 96, 1 / 384], rtol=1e-14
    )


def test_l2_errors_match_mpmath_residual():
    s = legendre_series(exp(x), 6)
    errors = s.l2_errors()
    for n in (1, 3, 5):
        partial = lambdify(x, s.to_expr(n), "mpmath")
        with mpmath.workdps(30):
            ref = mpmath.sqrt(
                mpmath.quad(lambda v, p=partial: (mpmath.exp(v) - p(v)) ** 2, [-1, 1])
            )
        assert errors[n] == pytest.approx(float(ref), rel=1e-10)
    # tiny errors survive thanks to the 40-digit Parseval sum (no cancellation)
    deep = legendre_series(exp(x), 16).l2_errors()
    assert 0 < deep[15] < 1e-15
    assert np.all(np.diff(deep) <= 0)


def test_l2_norm_without_closed_square():
    # conj(sqrt(1 - x²)) does not simplify: the norm is computed with mpmath
    s = associated_legendre_series(x * sqrt(1 - x**2), -1, 4)
    assert s.coefficients == (0, 0, -2, 0, 0)
    errors = s.l2_errors()
    assert errors[0] == pytest.approx(math.sqrt(4 / 15), rel=1e-14)
    assert errors[2] < 1e-18


def test_max_error():
    assert legendre_series(exp(x), 12).max_error() < 1e-12
    assert legendre_series(Abs(x), 10).max_error() == pytest.approx(
        abs(legendre_series(Abs(x), 10)(0.0)), rel=1e-9
    )


def test_convergence_rates():
    abs_data = legendre_series(Abs(x), 60).convergence()
    assert abs_data.algebraic_order() == pytest.approx(1.5, abs=0.1)
    sign_data = legendre_series(sign(x), 40).convergence()
    assert sign_data.algebraic_order() == pytest.approx(0.5, abs=0.1)
    exp_data = legendre_series(exp(x), 14).convergence()
    assert exp_data.geometric_rate() < 0.1
    assert exp_data.degrees.tolist() == list(range(15))
    # sizes of the terms: |a_n| ||P_n||
    assert exp_data.coefficients[2] == pytest.approx(
        float(abs(legendre_series(exp(x), 2).coefficients[2])) * math.sqrt(2 / 5)
    )


# --- quadrature -------------------------------------------------------------------------


def test_quadrature_matches_exact_smooth():
    exact = legendre_series(exp(x), 15)
    quad = legendre_series(lambda v: np.exp(v), 15, method="quadrature")
    np.testing.assert_allclose(
        quad.coefficients, exact.numeric_coefficients(), rtol=1e-12, atol=1e-14
    )
    from_expr = legendre_series(exp(x), 15, method="quadrature")
    np.testing.assert_allclose(from_expr.coefficients, quad.coefficients, atol=1e-16)
    np.testing.assert_allclose(quad.l2_errors()[:8], exact.l2_errors()[:8], rtol=1e-6)


@pytest.mark.parametrize(
    ("f", "reference"), [(Abs(x), abs_coefficient), (sign(x), sign_coefficient)]
)
def test_quadrature_with_breakpoints_is_exact_for_piecewise_polynomials(f, reference):
    numeric = lambdify(x, f, "numpy")
    q = legendre_series(numeric, 12, method="quadrature", breakpoints=[0])
    ref = [float(reference(n)) for n in range(13)]
    np.testing.assert_allclose(q.coefficients, ref, atol=1e-14)
    # without the breakpoint the kink limits the accuracy
    plain = legendre_series(numeric, 12, method="quadrature")
    assert np.max(np.abs(plain.coefficients - ref)) > 1e-8


def test_quadrature_complex_function():
    special = pytest.importorskip("scipy.special")
    q = legendre_series(lambda v: np.exp(3j * v), 12, method="quadrature")
    ref = [1j**n * (2 * n + 1) * special.spherical_jn(n, 3.0) for n in range(13)]
    np.testing.assert_allclose(q.coefficients, ref, atol=1e-14)
    assert np.iscomplexobj(q(0.2))


# --- associated Legendre series ---------------------------------------------------------


def test_associated_quadrature_recovers_basis_function():
    for m, n in ((1, 3), (2, 4), (3, 5)):
        q = associated_legendre_series(
            lambda v, m=m, n=n: lib_lpmv(m, n, v), m, 7, method="quadrature"
        )
        expected = np.zeros(8)
        expected[n] = 1.0
        np.testing.assert_allclose(q.coefficients, expected, atol=1e-13)


def test_associated_negative_order():
    # P_2^1 = 3x sqrt(1 - x²) (no Condon-Shortley phase) and P_2^{-1} = -P_2^1/6
    s = associated_legendre_series(x * sqrt(1 - x**2), 1, 4)
    assert s.coefficients == (0, 0, Rational(1, 3), 0, 0)
    s = associated_legendre_series(x * sqrt(1 - x**2), -1, 4, method="quadrature")
    np.testing.assert_allclose(s.coefficients, [0, 0, -2, 0, 0], atol=1e-13)


def test_associated_exact_matches_scipy_quadrature():
    integrate = pytest.importorskip("scipy.integrate")
    f = exp(x) * sqrt(1 - x**2)
    s = associated_legendre_series(f, 1, 6)
    numeric = lambdify(x, f, "numpy")
    for n in range(1, 7):
        integral = integrate.quad(lambda v, n=n: numeric(v) * lib_lpmv(1, n, v), -1, 1)[0]
        ref = (2 * n + 1) / 2 * math.factorial(n - 1) / math.factorial(n + 1) * integral
        assert float(s.coefficients[n]) == pytest.approx(ref, rel=1e-10, abs=1e-14)
    points = np.linspace(-1, 1, 9)
    by_scipy = sum(float(s.coefficients[n]) * lib_lpmv(1, n, points) for n in range(1, 7))
    np.testing.assert_allclose(s(points), by_scipy, atol=1e-13)
    expr_values = lambdify(x, s.to_expr(), "numpy")(points)
    np.testing.assert_allclose(expr_values, by_scipy, atol=1e-13)
    q = associated_legendre_series(f, 1, 6, method="quadrature")
    np.testing.assert_allclose(q.coefficients, s.numeric_coefficients(), atol=1e-6)


def test_associated_even_order_exact():
    # P_n^2 = (1 - x²) P_n'' (no Condon-Shortley phase); |x| P_n^2 is odd for odd n
    s = associated_legendre_series(Abs(x), 2, 6)
    for n in range(2, 7):
        p_n2 = (1 - x**2) * sympy.diff(sympy.legendre(n, x), x, 2)
        integral = 2 * sympy.integrate(x * p_n2, (x, 0, 1)) if n % 2 == 0 else 0
        ref = Rational(2 * n + 1, 2) * factorial(n - 2) / factorial(n + 2) * integral
        assert s.coefficients[n] == ref
    assert s.coefficients[:2] == (0, 0)
    with pytest.raises(ValueError):
        s(1.5)


# --- Laplace series ---------------------------------------------------------------------


def test_laplace_exact_simple():
    s = laplace_series(cos(th), 2)
    assert s.coefficients[(1, 0)] == 2 * sqrt(sympy.pi) / sqrt(3)
    assert all(v == 0 for k, v in s.coefficients.items() if k != (1, 0))
    r = laplace_series(sin(th) * cos(phi), 1, real=True)
    assert r.coefficients[(1, 1)] == 2 * sqrt(sympy.pi) / sqrt(3)
    assert r.coefficients[(1, -1)] == 0


def test_laplace_band_limited_exact():
    f = cos(th) ** 3 + sin(th) ** 2 * cos(2 * phi) + sin(th) * cos(th) * sin(phi)
    s = laplace_series(f, 4)
    numeric = lambdify((th, phi), f, "numpy")
    ref = scipy_sphere_coefficients(numeric, 4)
    for key, value in ref.items():
        assert complex(sympy.N(s.coefficients[key])) == pytest.approx(value, abs=1e-13)
    errors = s.l2_errors()
    assert errors[3] < 1e-15 and errors[4] < 1e-15  # 40-digit Parseval sum
    rng = np.random.default_rng(3)
    theta, azimuth = rng.uniform(0, np.pi, 6), rng.uniform(0, 2 * np.pi, 6)
    expr_values = lambdify((th, phi), s.to_expr(), "numpy")(theta, azimuth)
    np.testing.assert_allclose(expr_values, numeric(theta, azimuth), atol=1e-13)
    np.testing.assert_allclose(s(theta, azimuth), numeric(theta, azimuth), atol=1e-13)
    real = laplace_series(f, 4, real=True)
    assert all(sympy.im(sympy.N(v)) == 0 for v in real.coefficients.values())
    real_values = lambdify((th, phi), real.to_expr(), "numpy")(theta, azimuth)
    np.testing.assert_allclose(real_values, numeric(theta, azimuth), atol=1e-13)
    np.testing.assert_allclose(real(theta, azimuth), numeric(theta, azimuth), atol=1e-13)
    q = laplace_series(numeric, 4, method="quadrature")
    for key, value in s.coefficients.items():
        assert q.coefficients[key] == pytest.approx(complex(sympy.N(value)), abs=1e-13)


def test_laplace_quadrature_recovers_random_coefficients():
    rng = np.random.default_rng(0)
    L = 5
    coefficients = {
        (n, m): complex(rng.normal(), rng.normal())
        for n in range(L + 1)
        for m in range(-n, n + 1)
    }

    def f(theta, azimuth):
        return sum(
            c * lib_sph_harm(n, m, theta, azimuth) for (n, m), c in coefficients.items()
        )

    s = laplace_series(f, L, method="quadrature")
    for key, value in coefficients.items():
        assert s.coefficients[key] == pytest.approx(value, abs=1e-13)
    assert s.l2_errors()[-1] < 1e-12
    np.testing.assert_allclose(
        s.packed()[[0, 1, 2, 3]],
        [coefficients[k] for k in [(0, 0), (1, -1), (1, 0), (1, 1)]],
    )


def test_laplace_quadrature_real_basis():
    rng = np.random.default_rng(1)
    L = 4
    coefficients = {(n, m): rng.normal() for n in range(L + 1) for m in range(-n, n + 1)}

    def f(theta, azimuth):
        return sum(
            c * lib_real_sph_harm(n, m, theta, azimuth)
            for (n, m), c in coefficients.items()
        )

    s = laplace_series(f, L, real=True, method="quadrature")
    for key, value in coefficients.items():
        assert isinstance(s.coefficients[key], float)
        assert s.coefficients[key] == pytest.approx(value, abs=1e-13)


def test_laplace_zonal_matches_legendre_series():
    # f(θ) = g(cos θ): f_n0 = sqrt(4π/(2n+1)) a_n and errors scale by sqrt(2π)
    lap = laplace_series(Abs(cos(th)), 6)
    leg = legendre_series(Abs(x), 6)
    for n in range(7):
        ref = sqrt(4 * sympy.pi / (2 * n + 1)) * leg.coefficients[n]
        assert sympy.simplify(lap.coefficients[(n, 0)] - ref) == 0
    np.testing.assert_allclose(
        lap.l2_errors(), math.sqrt(2 * math.pi) * leg.l2_errors(), rtol=1e-13
    )
    data = lap.convergence()
    np.testing.assert_allclose(data.coefficients**2, lap.power_spectrum())


def test_laplace_partial_sum_and_subs():
    a = Symbol("a", positive=True)
    s = laplace_series(a * cos(th) + sin(th) * sin(phi), 2)
    assert s.partial_sum(1).degree == 1
    numeric = s.subs(a, 3)
    theta, azimuth = 0.7, 1.9
    assert numeric(theta, azimuth) == pytest.approx(
        3 * math.cos(theta) + math.sin(theta) * math.sin(azimuth), abs=1e-13
    )
    assert numeric.l2_errors()[-1] < 1e-15


# --- validation -------------------------------------------------------------------------


def test_invalid_arguments():
    with pytest.raises(ValueError):
        legendre_series(x, 3, method="simpson")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        legendre_series(lambda v: v, 3)
    with pytest.raises(TypeError):
        laplace_series(lambda t, p: t, 3)
    with pytest.raises(ValueError):
        legendre_series(x, -1)
    with pytest.raises(ValueError):
        associated_legendre_series(x, 3, 2)
    with pytest.raises(ValueError):
        legendre_series(x, 3, interval=(1, 0))
    with pytest.raises(ValueError):
        legendre_series(x, 3, breakpoints=[0])
    with pytest.raises(ValueError):
        legendre_series(lambda v: v, 3, method="quadrature", breakpoints=[2])
    with pytest.raises(ValueError):
        laplace_series(cos(th), 3, method="quadrature", quad_degree=2)
    with pytest.raises(TypeError):
        legendre_series("x", 3)  # type: ignore[arg-type]


def test_free_parameters_need_values_for_numerics():
    k = Symbol("k", positive=True)
    s = legendre_series(exp(k * x), 2)
    with pytest.raises(ValueError, match="free parameters"):
        s(0.5)
    with pytest.raises(ValueError, match="free parameters"):
        legendre_series(exp(k * x), 2, method="quadrature")


def test_repr_and_types():
    s = legendre_series(x, 2)
    assert isinstance(s, LegendreSeries) and s.is_exact and len(s) == 3
    assert "Legendre series of degree 2" in repr(s)
    q = laplace_series(cos(th), 1)
    assert isinstance(q, LaplaceSeries) and q.is_exact
    assert "Laplace series" in repr(q)
    quad = legendre_series(x, 2, method="quadrature")
    assert not quad.is_exact
    with pytest.raises(ValueError):
        quad.coefficients[0] = 1.0  # read-only
    with pytest.raises(TypeError):
        quad.subs(x, 1)


# --- regressions ------------------------------------------------------------------------


def exp_coefficient(n):
    """``a_n = (2n+1) sqrt(π/2) I_{n+1/2}(1)`` of e^x (mpmath, 50 digits)."""
    with mpmath.workdps(50):
        return (2 * n + 1) * mpmath.sqrt(mpmath.pi / 2) * mpmath.besseli(n + 0.5, 1)


def test_high_degree_coefficients_do_not_lose_digits():
    # closed forms of e^x cancel catastrophically: from a_43 on, 40 correct digits need
    # more than the 100 working digits _evalf starts with (it raises the precision)
    N = 46
    s = legendre_series(exp(x), N)
    with pytest.raises(sympy.core.evalf.PrecisionExhausted):
        sympy.N(s.coefficients[N], 40, maxn=100, strict=True)
    ref = [float(exp_coefficient(n)) for n in range(N + 1)]
    np.testing.assert_allclose(s.numeric_coefficients(), ref, rtol=1e-14, atol=0)
    # e^{ix}: a_n = i^n (2n+1) j_n(1), j_n(1) = sqrt(π/2) J_{n+1/2}(1)
    wave = legendre_series(exp(I * x), N)
    with pytest.raises(sympy.core.evalf.PrecisionExhausted):
        sympy.N(wave.coefficients[N], 40, maxn=100, strict=True)
    with mpmath.workdps(50):
        ref_wave = [
            complex(
                1j**n
                * (2 * n + 1)
                * mpmath.sqrt(mpmath.pi / 2)
                * mpmath.besselj(n + 0.5, 1)
            )
            for n in range(N + 1)
        ]
    np.testing.assert_allclose(wave.numeric_coefficients(), ref_wave, rtol=1e-14, atol=0)
    # Laplace series of exp(cos θ): f_n0 = sqrt((2n+1)π) ∫ e^x P_n dx
    lap = laplace_series(exp(cos(th)), N)
    with pytest.raises(sympy.core.evalf.PrecisionExhausted):
        sympy.N(lap.coefficients[(N, 0)], 40, maxn=100, strict=True)
    for n in (20, 43, N):
        with mpmath.workdps(50):
            integral = 2 * exp_coefficient(n) / (2 * n + 1)
            ref_n = float(mpmath.sqrt((2 * n + 1) * mpmath.pi) * integral)
        assert lap.packed()[n * n + n] == pytest.approx(ref_n, rel=1e-14)


def test_parseval_errors_have_no_precision_floor():
    s = legendre_series(exp(x), 40)
    errors = s.l2_errors()
    # independent: ||f - S_n||² = Σ_{k>n} a_k² 2/(2k+1), with the Bessel closed form
    with mpmath.workdps(60):
        for n in (20, 30, 40):
            tail = mpmath.fsum(
                exp_coefficient(k) ** 2 * 2 / (2 * k + 1) for k in range(n + 1, n + 40)
            )
            assert errors[n] == pytest.approx(float(mpmath.sqrt(tail)), rel=1e-12)
    assert np.all(np.diff(errors) < 0)
    assert s.convergence().geometric_rate() < 0.1  # superexponential decay
    lap = laplace_series(exp(cos(th)), 30).l2_errors()
    np.testing.assert_allclose(lap, math.sqrt(2 * math.pi) * errors[:31], rtol=1e-12)


def test_sphere_norm_of_a_discontinuous_function():
    # ||f||² = 2π ∫_0^1 (1 + x) dx = 3π; |f|² keeps a conjugate (no closed form)
    f = sqrt(1 + cos(th)) * sympy.Heaviside(cos(th))
    s = laplace_series(f, 8)
    squares = s.l2_errors() ** 2 + np.cumsum(s.power_spectrum())
    np.testing.assert_allclose(squares, 3 * math.pi, rtol=1e-12)
    # f_00 = 2π/sqrt(4π) ∫_0^1 sqrt(1 + x) dx
    ref = math.sqrt(math.pi) * 2 / 3 * (2**1.5 - 1)
    assert complex(s.packed()[0]).real == pytest.approx(ref, rel=1e-14)


def test_large_orders_do_not_overflow():
    # (1 - x²)^100 is proportional to P_200^200: a_200 underflows a float
    for method in ("exact", "quadrature"):
        f = (1 - x**2) ** 100 if method == "exact" else (lambda v: (1 - v**2) ** 100)
        s = associated_legendre_series(f, 200, 200, method=method)
        assert s(0.0) == pytest.approx(1.0, rel=1e-13)
        assert s(0.5) == pytest.approx(0.75**100, rel=1e-12)
        assert s.l2_errors()[-1] < 1e-12
    # m = -160: a_160 = 6.9e332 overflows a float
    for method in ("exact", "quadrature"):
        f = (1 - x**2) ** 80 if method == "exact" else (lambda v: (1 - v**2) ** 80)
        s = associated_legendre_series(f, -160, 160, method=method)
        assert s(0.0) == pytest.approx(1.0, rel=1e-13)
        errors = s.l2_errors()
        assert np.all(np.isfinite(errors)) and errors[-1] < 1e-12
        # ||f||² = ∫ (1 - x²)^160 dx = sqrt(π) Γ(161)/Γ(161.5)
        norm = math.exp(0.5 * math.log(math.pi) + math.lgamma(161) - math.lgamma(161.5))
        assert errors[0] == pytest.approx(math.sqrt(norm), rel=1e-12)
        assert s.convergence().coefficients[160] == pytest.approx(math.sqrt(norm))


@pytest.mark.parametrize(
    "f",
    [
        sympy.Heaviside(x - sympy.pi / 4),
        Abs(x - sqrt(2) / 2),
        sign(x - 1 / sqrt(3)),
    ],
)
def test_irrational_breakpoints(f):
    s = legendre_series(f, 3)
    for n in range(4):
        ref = sympy_legendre_coefficient(f.rewrite(sympy.Piecewise), n)
        assert float(s.coefficients[n]) == pytest.approx(float(ref), rel=1e-13, abs=1e-15)


def test_subs_at_a_removable_singularity():
    k = Symbol("k", positive=True)
    wave = legendre_series(exp(I * k * x), 3)
    flat = wave.subs(k, 0)
    assert flat.coefficients == (1, 0, 0, 0)
    assert flat(0.3) == pytest.approx(1.0)
    a = Symbol("a", real=True)
    assert legendre_series(exp(a * x), 2).subs(a, 0).coefficients == (1, 0, 0)
    lap = laplace_series(exp(a * cos(th)), 2).subs(a, 0)
    assert lap.coefficients[(0, 0)] == 2 * sqrt(sympy.pi)
    assert all(v == 0 for key, v in lap.coefficients.items() if key != (0, 0))


def test_polar_cap_conditions_on_theta():
    s = laplace_series(sympy.Heaviside(th - sympy.pi / 3), 3)
    for n in range(4):
        integral = sympy.integrate(sympy.legendre(n, x), (x, -1, Rational(1, 2)))
        ref = sqrt((2 * n + 1) * sympy.pi) * integral
        assert sympy.simplify(s.coefficients[(n, 0)] - ref) == 0
    leg = legendre_series(sympy.Heaviside(th - sympy.pi / 3), 3)
    assert (
        leg.coefficients
        == legendre_series(sympy.Heaviside(Rational(1, 2) - x), 3).coefficients
    )
    # an irrational cap θ < 1 (x > cos 1), against scipy
    integrate = pytest.importorskip("scipy.integrate")
    cap = laplace_series(sympy.Heaviside(1 - th), 2)
    for n in range(3):
        ref = (
            math.sqrt((2 * n + 1) * math.pi)
            * integrate.quad(lambda v, n=n: float(sympy.legendre(n, v)), math.cos(1), 1)[0]
        )
        assert float(cap.coefficients[(n, 0)]) == pytest.approx(ref, rel=1e-12)


def test_numeric_coefficients_are_read_only():
    s = legendre_series(Abs(x), 4)
    values = s.numeric_coefficients()
    with pytest.raises(ValueError):
        values[0] = 100.0
    assert s(0.0) == pytest.approx(0.1171875)


def test_auto_method_falls_back_to_quadrature():
    integrate = pytest.importorskip("scipy.integrate")
    special = pytest.importorskip("scipy.special")
    # no closed form for sympy (e^{e^x} goes to sympy.integrate, which gives up sooner
    # than for e^{sin x}; t e^{e^t} has no antiderivative in any case)
    f = exp(exp(x)) * sympy.Heaviside(x - sympy.pi / 4)
    with pytest.raises(ValueError, match="quadrature"):
        legendre_series(f, 2)
    with pytest.warns(UserWarning, match="quadrature"):
        s = legendre_series(f, 4, method="auto")
    assert s.method == "quadrature"
    for n in range(5):
        integral = integrate.quad(
            lambda v, n=n: math.exp(math.exp(v)) * special.eval_legendre(n, v),
            math.pi / 4,
            1,
        )[0]
        # the breakpoint pi/4 was found: the composite rule is accurate (without it the
        # jump leaves relative errors of 1e-3 to 1e-1)
        assert s.coefficients[n] == pytest.approx((2 * n + 1) / 2 * integral, rel=1e-12)
    exact = legendre_series(Abs(x), 4, method="auto")  # closed form: stays exact
    assert exact.is_exact and exact.coefficients[2] == Rational(5, 8)


def test_timeout():
    f = exp(sin(x))
    with pytest.raises(ValueError, match="time limit"):
        legendre_series(f, 2, timeout=1e-3)  # starting the process alone takes longer
    with pytest.warns(UserWarning, match="time limit"):
        s = legendre_series(f, 14, method="auto", timeout=1e-3)
    assert s.method == "quadrature"
    assert s(0.2) == pytest.approx(math.exp(math.sin(0.2)), rel=1e-8)
    with pytest.warns(UserWarning):
        lap = laplace_series(exp(sin(th) * cos(phi)), 2, method="auto", timeout=1e-3)
    assert lap.method == "quadrature"
    # closed forms never start the process
    assert legendre_series(Abs(x), 2, timeout=1e-3).coefficients == (
        Rational(1, 2),
        0,
        Rational(5, 8),
    )
    with pytest.raises(ValueError):
        legendre_series(f, 2, method="quadrature", timeout=1.0)
    with pytest.raises(ValueError):
        legendre_series(f, 2, timeout=0)
    with pytest.raises(TypeError):
        legendre_series(f, 2, timeout="1")  # type: ignore[arg-type]


def test_nonlinear_conditions_on_theta():
    # |sin θ| = sqrt(1 - x²): f_20 = sqrt(5π) ∫ sqrt(1 - x²) P_2 dx (sympy)
    s = laplace_series(Abs(sin(th)), 2)
    ref = sqrt(5 * sympy.pi) * sympy.integrate(
        sqrt(1 - x**2) * sympy.legendre(2, x), (x, -1, 1)
    )
    assert sympy.simplify(s.coefficients[(2, 0)] - ref) == 0
    assert legendre_series(sign(sin(th)), 3).coefficients == (1, 0, 0, 0)
    # Abs(cos θ) = |x| still splits at x = 0
    assert legendre_series(Abs(cos(th)), 2).coefficients == (
        Rational(1, 2),
        0,
        Rational(5, 8),
    )


def test_sphere_norm_two_dimensional_fallback():
    from polyharmonics.series import _sphere_norm2

    # not a trigonometric polynomial in φ and no closed square: 2D quadrature
    value = _sphere_norm2(sqrt(2 + cos(phi)))
    assert float(value) == pytest.approx(8 * math.pi, rel=1e-15)


# --- odd orders by quadrature (factor sqrt(1 - x²)) ---------------------------------------


@pytest.mark.parametrize("m, N", [(1, 4), (-1, 5), (3, 6), (5, 9)])
def test_odd_order_quadrature_is_exact_for_polynomials(m, N):
    # f P_n^m is sqrt(1 - x²) times a polynomial: Gauss-Legendre in x converged only
    # algebraically (2e-3 at quad_order 10); in θ it converges spectrally.
    f = x**2 + 3 * x - 1
    exact = np.array(associated_legendre_series(f, m, N).coefficients, dtype=float)
    for order in (N + 2 + 12, None):
        quad = associated_legendre_series(
            f, m, N, method="quadrature", quad_order=order
        ).coefficients
        np.testing.assert_allclose(quad, exact, rtol=0, atol=1e-14)


def _mpmath_order_one_integral(n):
    """``∫ e^x P_n^1 dx`` with ``P_n^1 = sqrt(1 - x²) P_n'``, integrated in θ."""

    def integrand(t):
        derivative = mpmath.diff(lambda u: mpmath.legendre(n, u), mpmath.cos(t))
        return mpmath.exp(mpmath.cos(t)) * mpmath.sin(t) ** 2 * derivative

    return mpmath.quad(integrand, [0, mpmath.pi])


def test_odd_order_quadrature_against_mpmath():
    # a_n = (2n+1)/2 (n-1)!/(n+1)! ∫ e^x P_n^1 dx (no Condon-Shortley phase)
    with mpmath.workdps(30):
        reference = [0.0]
        for n in range(1, 7):
            integral = _mpmath_order_one_integral(n)
            reference.append(float((2 * n + 1) * integral / (2 * n * (n + 1))))
    s = associated_legendre_series(exp(x), 1, 6, method="quadrature")
    np.testing.assert_allclose(s.coefficients, reference, rtol=0, atol=1e-15)
    # with breakpoints the nodes are Gauss-Legendre panels in θ
    s = associated_legendre_series(exp(x), 1, 6, method="quadrature", breakpoints=[0.2])
    np.testing.assert_allclose(s.coefficients, reference, rtol=0, atol=1e-14)


@pytest.mark.parametrize("f", [exp(x), cos(3 * x)])
def test_odd_order_l2_errors_against_mpmath(f):
    s = associated_legendre_series(f, 1, 8, method="quadrature")
    g = lambdify(x, f, "mpmath")

    def squared_residual(t):
        return (g(t) - complex(s(float(t))).real) ** 2

    reference = math.sqrt(mpmath.quad(squared_residual, [-1, 0, 1]))
    assert s.l2_error() == pytest.approx(reference, rel=1e-8)
    # the error of S_0 = 0 (m = 1) is the norm of f
    norm = math.sqrt(mpmath.quad(lambda t: g(t) ** 2, [-1, 1]))
    assert s.l2_errors()[0] == pytest.approx(norm, rel=1e-13)


def test_polar_flag_must_be_a_bool():
    s = legendre_series(x**2, 2)
    for call in (
        lambda: s(0.3, polar="no"),
        lambda: s.partial_sums([0.3], polar="no"),
        lambda: s.to_expr(polar="no"),
    ):
        with pytest.raises(TypeError, match="polar must be a bool"):
            call()
    assert s(0.3, polar=False) == pytest.approx(0.09)


def test_laplace_series_call_accepts_theta():
    s = laplace_series(cos(th), 1)
    value = s(0.5, 0.2)
    assert complex(value).real == pytest.approx(math.cos(0.5), abs=1e-15)
    assert s(theta=0.5, phi=0.2) == value
    assert s(th=0.5, phi=0.2) == value
    with pytest.raises(TypeError, match="aliases"):
        s(0.5, 0.2, theta=0.5)
    with pytest.raises(TypeError, match="phi"):
        s(0.5)
