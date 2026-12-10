"""Tests for the real (tesseral) spherical harmonics ``S_n^m(θ, φ)``.

Convention under test (orthonormal, no Condon-Shortley phase):
``S_n^m = sqrt(2) Re Y_n^m`` (m > 0), ``S_n^0 = Y_n^0`` and ``S_n^m = sqrt(2) Im Y_n^{|m|}``
(m < 0), with the package's ``Y`` (no extra ``(-1)^m``). With scipy's ``sph_harm_y``,
which includes the Condon-Shortley phase, ``S_n^m = (-1)^m sqrt(2) Re sph_harm_y(n, m)``.

sympy's ``Znm`` uses yet another sign: ``Znm = (-1)^m S_n^m`` for ``m >= 0`` and
``Znm = -S_n^m`` for every ``m < 0`` (checked below for n <= 4).

References are independent of the library: scipy, the Cartesian tables of computer
graphics (Sloan, "Stupid Spherical Harmonics Tricks"; Wikipedia, "Table of spherical
harmonics", real form), sympy ``Znm``, mpmath and Gauss-Legendre quadrature.
"""

import math
from functools import cache

import mpmath
import numpy as np
import pytest
import scipy.special as sp
import sympy
from sympy import I, cos, pi, sin, sqrt

from polyharmonics import real_spherical_harmonic, spherical_harmonic
from polyharmonics.conventions import NORMALIZATIONS
from polyharmonics.symbols import phi, th

RNG = np.random.default_rng(1209)
TH_IN = np.concatenate([np.linspace(0, np.pi, 31), RNG.uniform(0, np.pi, 15)])
PHI_IN = RNG.uniform(-1, 2 * np.pi + 1, TH_IN.size)
SMALL_NM = [(n, m) for n in range(7) for m in range(-n, n + 1)]


def ref_real(n, m, theta, azimuth):
    """Orthonormal real harmonic from scipy (Condon-Shortley phase removed)."""
    a = abs(m)
    y = (-1) ** a * sp.sph_harm_y(n, a, theta, np.mod(azimuth, 2 * np.pi))
    if m > 0:
        return math.sqrt(2) * y.real
    if m < 0:
        return math.sqrt(2) * y.imag
    return y.real


def assert_close_scaled(got, ref, rtol, msg=""):
    scale = float(np.max(np.abs(ref), initial=0.0))
    np.testing.assert_allclose(got, ref, rtol=rtol, atol=rtol * scale, err_msg=msg)


@pytest.mark.parametrize("n", [0, 1, 2, 5, 10, 25])
def test_against_scipy(n):
    for m in range(-n, n + 1):
        got = real_spherical_harmonic(n, m, TH_IN, PHI_IN)
        assert got.dtype == np.float64
        assert_close_scaled(got, ref_real(n, m, TH_IN, PHI_IN), 1e-12, f"m={m}")


def test_definition_from_complex_harmonics():
    for n, m in SMALL_NM:
        y = spherical_harmonic(n, abs(m), TH_IN, PHI_IN)
        expected = {1: math.sqrt(2) * y.real, 0: y.real, -1: math.sqrt(2) * y.imag}
        got = real_spherical_harmonic(n, m, TH_IN, PHI_IN)
        assert_close_scaled(got, expected[int(np.sign(m))], 1e-14, f"n={n} m={m}")


def cartesian(theta, azimuth):
    st = np.sin(theta)
    return st * np.cos(azimuth), st * np.sin(azimuth), np.cos(theta)


def test_degree_one_points_along_the_axes():
    """S_1^1 ∝ +x, S_1^-1 ∝ +y and S_1^0 ∝ +z, with the constant sqrt(3/(4π))."""
    c = math.sqrt(3 / (4 * math.pi))
    xs, ys, zs = cartesian(TH_IN, PHI_IN)
    np.testing.assert_allclose(
        real_spherical_harmonic(1, 1, TH_IN, PHI_IN), c * xs, atol=1e-15
    )
    np.testing.assert_allclose(
        real_spherical_harmonic(1, -1, TH_IN, PHI_IN), c * ys, atol=1e-15
    )
    np.testing.assert_allclose(
        real_spherical_harmonic(1, 0, TH_IN, PHI_IN), c * zs, atol=1e-15
    )


def test_degree_two_graphics_table():
    """The real harmonics of degree 2 as tabulated in computer graphics."""
    xs, ys, zs = cartesian(TH_IN, PHI_IN)
    k = math.sqrt(15 / math.pi)
    table = {
        -2: 0.5 * k * xs * ys,
        -1: 0.5 * k * ys * zs,
        0: 0.25 * math.sqrt(5 / math.pi) * (3 * zs**2 - 1),
        1: 0.5 * k * xs * zs,
        2: 0.25 * k * (xs**2 - ys**2),
    }
    for m, ref in table.items():
        got = real_spherical_harmonic(2, m, TH_IN, PHI_IN)
        np.testing.assert_allclose(got, ref, atol=1e-15, err_msg=f"m={m}")


def test_symbolic_has_no_imaginary_unit():
    for n, m in SMALL_NM:
        expr = real_spherical_harmonic(n, m)
        assert not expr.has(I)
        assert expr.is_real
        trig = cos(m * phi) if m > 0 else sin(abs(m) * phi)
        if m != 0:
            assert expr.has(trig)
        # sqrt(2) Re / Im of the symbolic complex harmonic (real symbols simplify).
        y = spherical_harmonic(n, abs(m))
        part = {1: sqrt(2) * sympy.re(y), 0: y, -1: sqrt(2) * sympy.im(y)}
        assert sympy.simplify(expr - part[int(np.sign(m))]) == 0


def test_symbolic_examples():
    assert real_spherical_harmonic(0, 0) == 1 / (2 * sqrt(pi))
    assert (
        sympy.simplify(
            real_spherical_harmonic(2, 2)
            - sqrt(15) / (4 * sqrt(pi)) * sin(th) ** 2 * cos(2 * phi)
        )
        == 0
    )


@cache
def lambdified(n, m, csphase, norm):
    expr = real_spherical_harmonic(n, m, csphase=csphase, normalization=norm)
    return sympy.lambdify((th, phi), expr, "numpy")


@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_symbolic_matches_numeric(norm, csphase):
    for n, m in SMALL_NM:
        ref = np.broadcast_to(lambdified(n, m, csphase, norm)(TH_IN, PHI_IN), TH_IN.shape)
        got = real_spherical_harmonic(
            n, m, TH_IN, PHI_IN, csphase=csphase, normalization=norm
        )
        assert_close_scaled(got, ref, 1e-13, f"n={n} m={m}")


@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_csphase_and_real_flag(norm):
    for n, m in SMALL_NM:
        base = real_spherical_harmonic(n, m, TH_IN, PHI_IN, normalization=norm)
        cs = real_spherical_harmonic(
            n, m, theta=TH_IN, phi=PHI_IN, csphase=True, normalization=norm
        )
        np.testing.assert_array_equal(cs, (-1) ** m * base)
        flag = spherical_harmonic(n, m, TH_IN, PHI_IN, normalization=norm, real=True)
        np.testing.assert_array_equal(flag, base)
        assert real_spherical_harmonic(n, m, normalization=norm) == spherical_harmonic(
            n, m, normalization=norm, real=True
        )


@pytest.mark.parametrize("norm", ["4pi", "schmidt"])
def test_geodesy_normalizations(norm):
    """4π and Schmidt real harmonics from their factorial definition (mpmath)."""
    mpmath.mp.dps = 30
    theta, azimuth = 0.83, 2.2
    for n, m in SMALL_NM:
        a = abs(m)
        delta = 2 if m != 0 else 1
        factor = delta * mpmath.factorial(n - a) / mpmath.factorial(n + a)
        if norm == "4pi":
            factor *= 2 * n + 1
        # mpmath's legenp includes the Condon-Shortley phase.
        p = (-1) ** a * mpmath.legenp(n, a, mpmath.cos(theta), type=2)
        trig = mpmath.cos(m * azimuth) if m >= 0 else mpmath.sin(a * azimuth)
        ref = float(mpmath.sqrt(factor) * p * trig)
        got = real_spherical_harmonic(n, m, theta, azimuth, normalization=norm)
        assert math.isclose(got, ref, rel_tol=1e-13, abs_tol=1e-15), (n, m)
        ortho = real_spherical_harmonic(n, m, theta, azimuth)
        scale = (
            math.sqrt(4 * math.pi)
            if norm == "4pi"
            else math.sqrt(4 * math.pi / (2 * n + 1))
        )
        assert math.isclose(got, scale * ortho, rel_tol=1e-14, abs_tol=1e-15)


def test_unnormalized_has_no_sqrt2():
    for n, m in SMALL_NM:
        a = abs(m)
        p = (-1) ** a * sp.lpmv(a, n, np.cos(TH_IN))
        trig = np.cos(m * PHI_IN) if m >= 0 else np.sin(a * PHI_IN)
        got = real_spherical_harmonic(n, m, TH_IN, PHI_IN, normalization="unnormalized")
        assert_close_scaled(got, p * trig, 1e-13, f"n={n} m={m}")


def sphere_quadrature(L):
    """Gauss-Legendre in cos θ times a uniform grid in φ: exact for degree <= 2L."""
    xs, wx = np.polynomial.legendre.leggauss(L + 1)
    n_phi = 2 * L + 2
    phis = 2 * np.pi * np.arange(n_phi) / n_phi
    theta, azimuth = np.meshgrid(np.arccos(xs), phis, indexing="ij")
    weights = np.outer(wx, np.full(n_phi, 2 * np.pi / n_phi))
    return theta.ravel(), azimuth.ravel(), weights.ravel()


@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_gram_matrix(norm):
    L = 8
    theta, azimuth, weights = sphere_quadrature(L)
    nm = [(n, m) for n in range(L + 1) for m in range(-n, n + 1)]
    basis = np.array(
        [real_spherical_harmonic(n, m, theta, azimuth, normalization=norm) for n, m in nm]
    )
    gram = (basis * weights) @ basis.T
    expected = []
    for n, m in nm:
        a = abs(m)
        delta = 2 if m != 0 else 1
        expected.append(
            {
                "orthonormal": 1.0,
                "4pi": 4 * math.pi,
                "schmidt": 4 * math.pi / (2 * n + 1),
                "unnormalized": 4
                * math.pi
                / (delta * (2 * n + 1))
                * math.factorial(n + a)
                / math.factorial(n - a),
            }[norm]
        )
    assert_close_scaled(gram, np.diag(expected), 1e-12)


def test_sympy_znm_convention():
    """sympy's Znm: (-1)^m S_n^m for m >= 0 and -S_n^m for m < 0."""
    theta, azimuth = 0.7, 1.9
    for n in range(5):
        for m in range(-n, n + 1):
            znm = sympy.Znm(n, m, th, phi).expand(func=True)
            z = complex(znm.subs({th: theta, phi: azimuth}).evalf(20))
            s = real_spherical_harmonic(n, m, theta, azimuth)
            sign = (-1) ** m if m >= 0 else -1
            assert abs(z.imag) < 1e-15
            assert math.isclose(z.real, sign * s, rel_tol=1e-13, abs_tol=1e-15), (n, m)


@pytest.mark.parametrize("n,m", [(300, 0), (500, 250), (500, -499), (1200, -7)])
def test_high_degree(n, m):
    """High degrees do not overflow and agree with sqrt(2) Re / Im of the complex Y."""
    th_values = np.array([0.01, 0.4, 1.3, 2.5, 3.1])
    phi_values = np.array([0.3, 1.1, 2.0, 4.0, 5.5])
    got = real_spherical_harmonic(n, m, th_values, phi_values)
    assert np.all(np.isfinite(got))
    y = spherical_harmonic(n, abs(m), th_values, phi_values)
    ref = math.sqrt(2) * (y.real if m > 0 else y.imag) if m else y.real
    assert_close_scaled(got, ref, 1e-13)


def test_scalar_and_shapes():
    value = real_spherical_harmonic(3, -2, 0.4, 1.1)
    assert type(value) is float
    assert type(spherical_harmonic(3, -2, 0.4, 1.1, real=True)) is float
    grid = real_spherical_harmonic(3, 1, np.zeros((2, 1)), np.zeros((1, 4)))
    assert grid.shape == (2, 4) and grid.dtype == np.float64
    assert real_spherical_harmonic(2, 3) == 0
    np.testing.assert_array_equal(real_spherical_harmonic(2, -3, TH_IN, PHI_IN), 0.0)
    with pytest.raises(TypeError, match="alias"):
        real_spherical_harmonic(1, 1, 0.1, 0.2, theta=0.1)  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="both"):
        real_spherical_harmonic(1, 1, 0.1)  # type: ignore[call-overload]
