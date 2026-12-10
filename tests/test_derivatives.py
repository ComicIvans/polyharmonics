"""Tests for the derivatives (M1): ``diff_n``/``wrt`` and ``surface_gradient``.

The sign of the derivative identities without the Condon-Shortley phase is the main
trap, so every path is checked against independent references: ``sympy.diff`` of the
exact expressions (also at the poles), mpmath's numerical differentiation of
``legenp`` (which has the phase, corrected here), central finite differences,
``scipy.special.assoc_legendre_p(..., diff_n=2)`` (x-derivatives, with the phase) and
``scipy.special.sph_harm_y(..., diff_n=2)``, and the surface Laplacian identity.
"""

import math

import mpmath
import numpy as np
import pytest
import scipy.special as sp
import sympy

from polyharmonics import (
    associated_legendre,
    associated_legendre_all,
    lm_index,
    real_spherical_harmonic,
    spherical_harmonic,
    spherical_harmonic_all,
    surface_gradient,
)
from polyharmonics.conventions import NORMALIZATIONS
from polyharmonics.symbols import phi as PHI
from polyharmonics.symbols import th as TH
from polyharmonics.symbols import x as X

RNG = np.random.default_rng(1209)
TH_IN = np.concatenate([[0.05, 0.4, 1.3, 2.2, 3.0, -0.9, 4.0], RNG.uniform(0.1, 3.0, 5)])
X_IN = np.concatenate([[-0.95, -0.3, 0.0, 0.45, 0.9], RNG.uniform(-0.99, 0.99, 5)])
PHI_IN = RNG.uniform(0, 2 * np.pi, TH_IN.size)
SMALL = [(n, m) for n in range(6) for m in range(-n - 1, n + 2)]


def lambdified(expr, var):
    f = sympy.lambdify(var, expr, modules="numpy")
    return lambda v: np.broadcast_to(np.asarray(f(v), dtype=float), np.shape(v))


# --- associated_legendre: symbolic ------------------------------------------------------


@pytest.mark.parametrize(("n", "m"), SMALL)
def test_symbolic_derivatives_all_variable_combinations(n, m):
    p_x = associated_legendre(n, m)
    p_th = associated_legendre(n, m, polar=True)
    s = sympy.sqrt(1 - X**2)
    # polar + theta, Cartesian + x: plain sympy.diff.
    _, d1, d2 = associated_legendre(n, m, polar=True, diff_n=2)
    assert sympy.simplify(d1 - sympy.diff(p_th, TH)) == 0
    assert sympy.simplify(d2 - sympy.diff(p_th, TH, 2)) == 0
    _, d1, d2 = associated_legendre(n, m, diff_n=2, wrt="x")
    assert sympy.simplify(d1 - sympy.diff(p_x, X)) == 0
    assert sympy.simplify(d2 - sympy.diff(p_x, X, 2)) == 0
    # Cartesian + theta: dP/dθ = -sqrt(1-x^2) dP/dx (expressed in x).
    _, d1, d2 = associated_legendre(n, m, diff_n=2)
    assert sympy.simplify(d1 + s * sympy.diff(p_x, X)) == 0
    assert sympy.simplify(d2 + s * sympy.diff(-s * sympy.diff(p_x, X), X)) == 0
    # polar + x: compare numerically with the Cartesian x-derivatives at x = cos θ.
    _, d1, d2 = associated_legendre(n, m, polar=True, diff_n=2, wrt="x")
    th = np.array([0.4, 1.3, 2.2])
    for got, ref in [(d1, sympy.diff(p_x, X)), (d2, sympy.diff(p_x, X, 2))]:
        np.testing.assert_allclose(
            lambdified(got, TH)(th), lambdified(ref, X)(np.cos(th)), atol=1e-11
        )


def test_symbolic_derivative_returns_tuple_and_zero_orders():
    assert associated_legendre(2, 3, diff_n=1) == (0, 0)
    result = associated_legendre(3, 1, polar=True, diff_n=1)
    assert isinstance(result, tuple) and len(result) == 2


# --- associated_legendre: numeric -------------------------------------------------------


def _mp_value(n, m, normalization, csphase):
    """mpmath function of θ for ``P_n^m(cos θ)`` in a convention.

    Built from the unnormalized recurrence in n (no derivative identity involved),
    then differentiated numerically by ``mpmath.diff`` at high precision.
    """
    a = abs(m)
    r = mpmath.factorial(n - m) / mpmath.factorial(n + m)
    delta = 1 if m == 0 else 2
    c = {
        "unnormalized": None,
        "orthonormal": mpmath.mpf(2 * n + 1) / 2,
        "4pi": mpmath.mpf(delta * (2 * n + 1)),
        "schmidt": mpmath.mpf(delta),
    }[normalization]
    factor = mpmath.mpf(1) if c is None else mpmath.sqrt(c * r)
    if m < 0:  # P_n^{-a} = (-1)^a (n-a)!/(n+a)! P_n^a
        factor *= (-1) ** a * mpmath.factorial(n - a) / mpmath.factorial(n + a)
    if csphase:
        factor *= (-1) ** m

    def f(t):
        x, s = mpmath.cos(t), mpmath.sin(t)
        p_prev = mpmath.fac2(2 * a - 1) * s**a
        if n == a:
            return factor * p_prev
        p = (2 * a + 1) * x * p_prev
        for ell in range(a + 1, n):
            p_prev, p = p, ((2 * ell + 1) * x * p - (ell + a) * p_prev) / (ell - a + 1)
        return factor * p

    return f


@pytest.mark.parametrize("normalization", NORMALIZATIONS)
@pytest.mark.parametrize("csphase", [False, True])
def test_theta_derivatives_against_mpmath(normalization, csphase):
    th = [0.3, 1.2, 2.5]
    with mpmath.workdps(30):
        for n in range(0, 7):
            for m in range(-n, n + 1):
                f = _mp_value(n, m, normalization, csphase)
                ref1 = [float(mpmath.diff(f, mpmath.mpf(t), 1)) for t in th]
                ref2 = [float(mpmath.diff(f, mpmath.mpf(t), 2)) for t in th]
                _, d1, d2 = associated_legendre(
                    n,
                    m,
                    polar=True,
                    at=th,
                    diff_n=2,
                    csphase=csphase,
                    normalization=normalization,
                )
                np.testing.assert_allclose(d1, ref1, rtol=1e-12, atol=1e-12)
                np.testing.assert_allclose(d2, ref2, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize(("n", "m"), [(40, 0), (40, 13), (40, -40), (150, 75), (300, 3)])
def test_theta_derivatives_finite_differences(n, m):
    h = 1e-5
    th = np.array([0.2, 0.9, 1.7, 2.8])
    kwargs = dict(polar=True, normalization="orthonormal")

    def p(t):
        return associated_legendre(n, m, at=t, **kwargs)

    _, d1, d2 = associated_legendre(n, m, at=th, diff_n=2, **kwargs)
    fd1 = (p(th + h) - p(th - h)) / (2 * h)
    fd2 = (p(th + h) - 2 * p(th) + p(th - h)) / h**2
    scale = np.max(np.abs(p(th))) + 1
    # Truncation errors of the central differences, with d^k/dθ^k of order n^k.
    np.testing.assert_allclose(d1, fd1, atol=(h**2 * n**3 + 1e-9 * n) * scale)
    np.testing.assert_allclose(d2, fd2, atol=(h**2 * n**4 + 1e-5 * n) * scale)


@pytest.mark.parametrize("norm", [False, True])
def test_x_derivatives_against_scipy(norm):
    normalization = "orthonormal" if norm else "unnormalized"
    for n in range(0, 9):
        for m in range(-n, n + 1):
            ref = sp.assoc_legendre_p(n, m, X_IN, diff_n=2, norm=norm) * (-1) ** m
            got = associated_legendre(
                n, m, at=X_IN, diff_n=2, wrt="x", normalization=normalization
            )
            scale = np.max(np.abs(ref), axis=1) + 1
            for k in range(3):
                np.testing.assert_allclose(got[k], ref[k], atol=1e-11 * scale[k])


@pytest.mark.parametrize(("n", "m"), [(n, m) for n in range(7) for m in range(-n, n + 1)])
def test_values_at_the_poles(n, m):
    """θ-derivatives at θ = 0, π and x-derivatives (limits) at x = ±1 against sympy."""
    p_th = associated_legendre(n, m, polar=True, normalization="schmidt", csphase=True)
    th_derivatives = [sympy.diff(p_th, TH), sympy.diff(p_th, TH, 2)]
    for t in (0, sympy.pi):
        _, d1, d2 = associated_legendre(
            n,
            m,
            polar=True,
            at=float(t),
            diff_n=2,
            normalization="schmidt",
            csphase=True,
        )
        assert d1 == pytest.approx(float(th_derivatives[0].subs(TH, t)), abs=1e-12)
        assert d2 == pytest.approx(float(th_derivatives[1].subs(TH, t)), abs=1e-11)
    p_x = associated_legendre(n, m, normalization="schmidt", csphase=True)
    x_derivatives = {1: sympy.diff(p_x, X)}
    x_derivatives[2] = sympy.diff(x_derivatives[1], X)
    for xv in (1, -1):
        got = associated_legendre(
            n, m, at=float(xv), diff_n=2, wrt="x", normalization="schmidt", csphase=True
        )
        # Also with polar=True at θ = 0, π (cos θ is exactly ±1 there).
        got_polar = associated_legendre(
            n,
            m,
            polar=True,
            at=0.0 if xv == 1 else math.pi,
            diff_n=2,
            wrt="x",
            normalization="schmidt",
            csphase=True,
        )
        for k in (1, 2):
            derivative = x_derivatives[k]
            ref = derivative.subs(X, xv)
            if not ref.is_finite:
                # Only the odd orders, through 1/sqrt(1 - x^2): a true singularity,
                # whose sign is read 1e-30 inside the interval (exact arithmetic).
                near = derivative.subs(X, xv - sympy.sign(xv) * sympy.Rational(1, 10**30))
                near = near.evalf(40)
                assert abs(near) > 1e10
                ref = sympy.oo * sympy.sign(near)
            for value in (got[k], got_polar[k]):
                if ref.is_infinite:
                    assert math.isinf(value) and (value > 0) == (ref > 0), (k, xv)
                else:
                    assert value == pytest.approx(float(ref), rel=1e-12, abs=1e-12)


def test_wrt_x_is_minus_one_over_sin_d_theta():
    for n, m in [(5, 2), (12, -7), (30, 1)]:
        _, dth = associated_legendre(n, m, polar=True, at=TH_IN, diff_n=1)
        _, dx = associated_legendre(n, m, polar=True, at=TH_IN, diff_n=1, wrt="x")
        np.testing.assert_allclose(dx, -dth / np.sin(TH_IN), rtol=1e-12, atol=1e-12)
        _, dth_cart = associated_legendre(n, m, at=X_IN, diff_n=1)
        _, dx_cart = associated_legendre(n, m, at=X_IN, diff_n=1, wrt="x")
        np.testing.assert_allclose(dth_cart, -np.sqrt(1 - X_IN**2) * dx_cart, rtol=1e-12)


def test_numeric_derivative_types_and_validation():
    result = associated_legendre(3, 1, at=0.2, diff_n=2)
    assert isinstance(result, tuple) and all(isinstance(v, float) for v in result)
    arrays = associated_legendre(3, 1, at=[0.1, 0.2], diff_n=1)
    assert all(isinstance(v, np.ndarray) and v.shape == (2,) for v in arrays)
    assert associated_legendre(2, 5, at=[0.1, 0.2], diff_n=1)[1].tolist() == [0.0, 0.0]
    assert associated_legendre(3, 0, at=0.3, diff_n=0) == associated_legendre(3, 0, at=0.3)
    with pytest.raises(ValueError, match="diff_n"):
        associated_legendre(3, 1, at=0.2, diff_n=3)
    with pytest.raises(TypeError, match="diff_n"):
        associated_legendre(3, 1, at=0.2, diff_n=True)
    with pytest.raises(TypeError, match="diff_n"):
        associated_legendre(3, 1, at=0.2, diff_n=1.0)
    with pytest.raises(ValueError, match="wrt"):
        associated_legendre(3, 1, at=0.2, diff_n=1, wrt="phi")
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        associated_legendre(3, 0, at=1.5, diff_n=1)


# --- spherical harmonics ----------------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("normalization", NORMALIZATIONS)
def test_spherical_harmonic_derivatives_match_symbolic(real, normalization):
    for n in range(5):
        for m in range(-n, n + 1):
            exprs = spherical_harmonic(
                n, m, diff_n=2, real=real, normalization=normalization, csphase=True
            )
            values = spherical_harmonic(
                n,
                m,
                TH_IN,
                PHI_IN,
                diff_n=2,
                real=real,
                normalization=normalization,
                csphase=True,
            )
            for expr, value in zip(exprs, values, strict=True):
                f = sympy.lambdify((TH, PHI), expr, modules="numpy")
                ref = np.broadcast_to(f(TH_IN, PHI_IN), TH_IN.shape)
                np.testing.assert_allclose(value, ref, rtol=1e-11, atol=1e-12)


def test_spherical_harmonic_derivatives_against_scipy():
    th, phi = TH_IN[(TH_IN > 0) & (TH_IN < np.pi)], PHI_IN[(TH_IN > 0) & (TH_IN < np.pi)]
    for n in range(0, 12):
        for m in range(-n, n + 1):
            y, grad, hess = sp.sph_harm_y(n, m, th, phi, diff_n=2)
            ours = spherical_harmonic(n, m, th, phi, diff_n=2)
            sign = (-1) ** m
            np.testing.assert_allclose(ours[0], sign * y, atol=1e-12)
            np.testing.assert_allclose(ours[1], sign * grad[..., 0], atol=1e-11)
            np.testing.assert_allclose(ours[2], sign * hess[..., 0, 0], atol=1e-10)


def test_real_spherical_harmonic_diff_n():
    values = real_spherical_harmonic(3, -2, TH_IN, PHI_IN, diff_n=1)
    ref = spherical_harmonic(3, -2, TH_IN, PHI_IN, real=True, diff_n=1)
    for a, b in zip(values, ref, strict=True):
        np.testing.assert_array_equal(a, b)
    assert isinstance(real_spherical_harmonic(3, 1, 0.2, 0.3, diff_n=2)[2], float)
    assert isinstance(spherical_harmonic(3, 1, 0.2, 0.3, diff_n=1)[1], complex)


@pytest.mark.parametrize("real", [False, True])
def test_surface_laplacian(real):
    """``Δ_S Y = Y_θθ + cot θ Y_θ + (1/sin² θ) Y_φφ = -n(n+1) Y`` (interior points)."""
    th, phi = TH_IN, PHI_IN
    for n in range(0, 25, 3):
        for m in range(-n, n + 1, max(1, n // 4)):
            y, y_t, y_tt = spherical_harmonic(n, m, th, phi, diff_n=2, real=real)
            y_pp = -(m**2) * y  # ∂²/∂φ² of e^{imφ}, cos(mφ) and sin(|m|φ)
            lap = y_tt + y_t / np.tan(th) + y_pp / np.sin(th) ** 2
            np.testing.assert_allclose(lap, -n * (n + 1) * y, atol=1e-9 * (n + 1) ** 2)


# --- surface_gradient -------------------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize(
    ("normalization", "csphase"), [("orthonormal", False), ("4pi", True)]
)
def test_surface_gradient_matches_symbolic(real, normalization, csphase):
    for n in range(5):
        for m in range(-n, n + 1):
            exprs = surface_gradient(
                n, m, real=real, normalization=normalization, csphase=csphase
            )
            values = surface_gradient(
                n, m, TH_IN, PHI_IN, real=real, normalization=normalization, csphase=csphase
            )
            for expr, value in zip(exprs, values, strict=True):
                f = sympy.lambdify((TH, PHI), expr, modules="numpy")
                ref = np.broadcast_to(f(TH_IN, PHI_IN), TH_IN.shape)
                np.testing.assert_allclose(value, ref, rtol=1e-11, atol=1e-12)


@pytest.mark.parametrize("real", [False, True])
def test_surface_gradient_finite_differences_and_poles(real):
    h = 1e-6
    for n, m in [(1, 1), (2, -1), (7, 3), (20, -11), (40, 1)]:
        d_th, d_phi = surface_gradient(n, m, TH_IN, PHI_IN, real=real)

        def y(t, p, n=n, m=m):
            return spherical_harmonic(n, m, t, p, real=real)

        fd_th = (y(TH_IN + h, PHI_IN) - y(TH_IN - h, PHI_IN)) / (2 * h)
        fd_phi = (y(TH_IN, PHI_IN + h) - y(TH_IN, PHI_IN - h)) / (2 * h) / np.sin(TH_IN)
        np.testing.assert_allclose(d_th, fd_th, atol=1e-7 * n * n)
        np.testing.assert_allclose(d_phi, fd_phi, atol=1e-7 * n * n)
        # The poles: finite and the limit of nearby points (the φ component is continuous
        # along a meridian).
        for pole in (0.0, math.pi):
            at_pole = surface_gradient(n, m, pole, 0.7, real=real)
            near = surface_gradient(n, m, abs(pole - 1e-7), 0.7, real=real)
            for a, b in zip(at_pole, near, strict=True):
                assert np.isfinite(a)
                assert abs(a - b) < 1e-5 * n * n


def test_surface_gradient_energy_by_quadrature():
    """``∫ |∇_S Y_n^m|² dΩ = n(n+1)`` for the orthonormal harmonics."""
    L = 8
    nodes, weights = np.polynomial.legendre.leggauss(L + 2)
    th = np.arccos(nodes)
    phi = 2 * np.pi * np.arange(2 * L + 2) / (2 * L + 2)
    tt, pp = np.meshgrid(th, phi, indexing="ij")
    w = weights[:, None] * (2 * np.pi / phi.size)
    for real in (False, True):
        for n in range(L + 1):
            for m in range(-n, n + 1):
                g_th, g_phi = surface_gradient(n, m, tt, pp, real=real)
                energy = np.sum(w * (np.abs(g_th) ** 2 + np.abs(g_phi) ** 2))
                assert energy == pytest.approx(n * (n + 1), abs=1e-10)


def test_surface_gradient_validation_and_zero():
    assert surface_gradient(2, 3, 0.4, 0.2) == (0j, 0j)
    assert surface_gradient(2, 3, 0.4, 0.2, real=True) == (0.0, 0.0)
    assert surface_gradient(2, 0, 0.4, 0.2, real=True)[1] == 0.0
    with pytest.raises(ValueError):
        surface_gradient(2, 1, 0.4)
    with pytest.raises(TypeError):
        surface_gradient(2, 1, 0.4, 0.2, theta=0.4)
    with pytest.raises(ValueError, match="broadcastable"):
        surface_gradient(2, 1, np.zeros(2), np.zeros(3))


# --- all-degrees derivatives ------------------------------------------------------------


@pytest.mark.parametrize("wrt", ["theta", "x"])
@pytest.mark.parametrize("normalization", ["unnormalized", "orthonormal", "schmidt"])
def test_associated_all_derivatives_match_single(wrt, normalization):
    L = 10
    points = np.concatenate([X_IN, [1.0, -1.0]])
    values = associated_legendre_all(
        L, at=points, diff_n=2, wrt=wrt, normalization=normalization, csphase=True
    )
    assert values.shape == (3, (L + 1) ** 2, points.size)
    for n in range(L + 1):
        for m in range(-n, n + 1):
            ref = associated_legendre(
                n,
                m,
                at=points,
                diff_n=2,
                wrt=wrt,
                normalization=normalization,
                csphase=True,
            )
            for k in range(3):
                got = values[k, lm_index(n, m)]
                finite = np.isfinite(ref[k])
                np.testing.assert_array_equal(np.isfinite(got), finite)
                np.testing.assert_array_equal(got[~finite], ref[k][~finite])
                scale = np.max(np.abs(ref[k][finite]), initial=1.0)
                np.testing.assert_allclose(
                    got[finite], ref[k][finite], rtol=1e-11, atol=1e-12 * scale
                )


def test_associated_all_x_derivatives_match_scipy_all():
    L = 15
    ref = sp.assoc_legendre_p_all(L, L, X_IN, diff_n=2)
    ours = associated_legendre_all(
        L, at=X_IN, diff_n=2, wrt="x", layout="scipy", csphase=True
    )
    assert ours.shape == ref.shape
    for k in range(3):
        scale = np.max(np.abs(ref[k])) + 1
        np.testing.assert_allclose(ours[k], ref[k], atol=1e-11 * scale)


def test_spherical_all_derivatives_match_scipy_all():
    L = 15
    th, phi = TH_IN[(TH_IN > 0) & (TH_IN < np.pi)], PHI_IN[(TH_IN > 0) & (TH_IN < np.pi)]
    y, grad, hess = sp.sph_harm_y_all(L, L, th, phi, diff_n=2)
    ours = spherical_harmonic_all(L, th, phi, diff_n=2, layout="scipy", csphase=True)
    np.testing.assert_allclose(ours[0], y, atol=1e-12)
    np.testing.assert_allclose(ours[1], grad[..., 0], atol=1e-11)
    np.testing.assert_allclose(ours[2], hess[..., 0, 0], atol=1e-10)


@pytest.mark.parametrize("real", [False, True])
def test_spherical_all_derivatives_match_single(real):
    L = 9
    values = spherical_harmonic_all(L, TH_IN, PHI_IN, diff_n=2, real=real)
    for n in range(L + 1):
        for m in range(-n, n + 1):
            ref = spherical_harmonic(n, m, TH_IN, PHI_IN, diff_n=2, real=real)
            for k in range(3):
                np.testing.assert_allclose(
                    values[k, lm_index(n, m)], ref[k], rtol=1e-11, atol=1e-12
                )


def test_all_degrees_symbolic_derivatives():
    exprs = associated_legendre_all(3, polar=True, diff_n=1)
    for (n, m), (value, d1) in exprs.items():
        assert value == associated_legendre(n, m, polar=True)
        assert sympy.simplify(d1 - sympy.diff(value, TH)) == 0
    exprs = spherical_harmonic_all(2, diff_n=2)
    for (n, m), value in exprs.items():
        assert len(value) == 3
        assert sympy.simplify(value[2] - sympy.diff(spherical_harmonic(n, m), TH, 2)) == 0


def test_large_degree_derivatives_finite():
    th = np.array([0.0, 1e-3, 0.5, np.pi / 2, np.pi])
    d = associated_legendre_all(
        1000, at=th, polar=True, diff_n=2, normalization="orthonormal"
    )
    assert np.all(np.isfinite(d))
    for n, m in [(1000, 0), (1000, 1), (1000, -999), (777, 300)]:
        ref = associated_legendre(
            n, m, at=th, polar=True, diff_n=2, normalization="orthonormal"
        )
        for k in range(3):
            np.testing.assert_allclose(
                d[k, lm_index(n, m)], ref[k], rtol=1e-9, atol=1e-9 * n**k
            )
