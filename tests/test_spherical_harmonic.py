"""Tests for the complex spherical harmonics ``Y_n^m(θ, φ)``.

Convention under test (no Condon-Shortley phase, orthonormal):
``Y_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m(cos θ) e^{imφ}`` with the package's
``P_n^m``. This equals ``(-1)^m scipy.special.sph_harm_y(n, m, θ, φ)`` and
``(-1)^m mpmath.spherharm(n, m, θ, φ)`` for every m.

References are independent of the library: hand-written closed forms, scipy, mpmath
and numerical quadrature on the sphere.
"""

import math
from functools import cache

import mpmath
import numpy as np
import pytest
import scipy.special as sp
import sympy
from sympy import I, Integer, cos, exp, pi, sin, sqrt

from polyharmonics import spherical_harmonic
from polyharmonics.symbols import phi, th

RNG = np.random.default_rng(20261207)
# θ in [0, π] (scipy's domain), poles included.
TH_IN = np.concatenate([np.linspace(0, np.pi, 61), RNG.uniform(0, np.pi, 20)])
# Non-real e^{imφ}: a wrong azimuthal phase or sign of m is detected.
PHI_VALUES = np.array([0.37, 1.9, 3.3, 5.1])
# Polar angles outside [0, π] and azimuths outside [0, 2π].
TH_ANY = np.concatenate([np.linspace(-2 * np.pi, 3 * np.pi, 41), [-0.4, 3.6, 7.0]])
PHI_ANY = np.array([-4.0, -0.37, 0.37, 1.9, 7.5])


def ref_y(n, m, theta, azimuth):
    """Reference ``Y_n^m`` from scipy (Condon-Shortley phase removed)."""
    theta = np.asarray(theta, dtype=float)
    azimuth = np.mod(np.asarray(azimuth, dtype=float), 2 * np.pi)
    return (-1) ** m * sp.sph_harm_y(n, m, theta, azimuth)


def assert_close_scaled(got, ref, rtol, msg=""):
    """Compare with a relative tolerance and an absolute one relative to max |ref|."""
    scale = float(np.max(np.abs(ref), initial=0.0))
    np.testing.assert_allclose(got, ref, rtol=rtol, atol=rtol * scale, err_msg=msg)


@cache
def symbolic(n, m):
    return spherical_harmonic(n, m)


def eval_symbolic(n, m, theta, azimuth):
    f = sympy.lambdify((th, phi), symbolic(n, m), "numpy")
    theta, azimuth = np.broadcast_arrays(
        np.asarray(theta, float), np.asarray(azimuth, float)
    )
    return np.broadcast_to(np.asarray(f(theta, azimuth), dtype=complex), theta.shape)


# --------------------------------------------------------------------------------------
# Symbolic expressions
# --------------------------------------------------------------------------------------

CLOSED_FORMS = [
    (0, 0, 1 / (2 * sqrt(pi))),
    (1, 0, sqrt(3 / (4 * pi)) * cos(th)),
    (1, 1, sqrt(3 / (8 * pi)) * sin(th) * exp(I * phi)),
    (1, -1, -sqrt(3 / (8 * pi)) * sin(th) * exp(-I * phi)),
    (2, 0, sqrt(5 / (16 * pi)) * (3 * cos(th) ** 2 - 1)),
    (2, 1, sqrt(15 / (8 * pi)) * sin(th) * cos(th) * exp(I * phi)),
    (2, -1, -sqrt(15 / (8 * pi)) * sin(th) * cos(th) * exp(-I * phi)),
    (2, 2, sqrt(15 / (32 * pi)) * sin(th) ** 2 * exp(2 * I * phi)),
    (2, -2, sqrt(15 / (32 * pi)) * sin(th) ** 2 * exp(-2 * I * phi)),
    (3, 2, sqrt(105 / (32 * pi)) * cos(th) * sin(th) ** 2 * exp(2 * I * phi)),
    (3, 3, sqrt(35 / (64 * pi)) * sin(th) ** 3 * exp(3 * I * phi)),
    (3, -3, -sqrt(35 / (64 * pi)) * sin(th) ** 3 * exp(-3 * I * phi)),
]


@pytest.mark.parametrize(
    ("n", "m", "expected"), [pytest.param(*c, id=f"n{c[0]}m{c[1]}") for c in CLOSED_FORMS]
)
def test_closed_form(n, m, expected):
    got = spherical_harmonic(n, m)
    assert got.free_symbols <= {th, phi}
    assert sympy.simplify(got - expected) == 0
    # Also numerically, for angles inside and outside [0, π] x [0, 2π].
    f_got = sympy.lambdify((th, phi), got, "numpy")
    f_exp = sympy.lambdify((th, phi), expected, "numpy")
    t, p = np.meshgrid(TH_ANY, PHI_ANY)
    np.testing.assert_allclose(f_got(t, p) + 0j * t, f_exp(t, p) + 0j * t, atol=1e-14)


@pytest.mark.parametrize(
    ("n", "m"), [(0, 1), (0, -1), (2, 3), (2, -3), (5, 40), (5, -6)], ids=str
)
def test_order_beyond_degree_is_zero(n, m):
    assert spherical_harmonic(n, m) == Integer(0)
    got = spherical_harmonic(n, m, th=[[0.1], [0.2]], phi=[0.3, 0.4, 0.5])
    assert isinstance(got, np.ndarray)
    assert got.shape == (2, 3) and got.dtype == np.complex128
    np.testing.assert_array_equal(got, 0)
    scalar = spherical_harmonic(n, m, th=0.3, phi=0.4)
    assert type(scalar) is complex and scalar == 0


@pytest.mark.parametrize("n", range(0, 6), ids=lambda n: f"n{n}")
def test_symbolic_matches_numeric_any_angle(n):
    """The symbolic expression and the numeric evaluation agree for every real angle."""
    t, p = np.meshgrid(TH_ANY, PHI_ANY, indexing="ij")
    for m in range(-n, n + 1):
        num = spherical_harmonic(n, m, th=t, phi=p)
        assert_close_scaled(num, eval_symbolic(n, m, t, p), rtol=1e-12, msg=f"m={m}")


# --------------------------------------------------------------------------------------
# Numeric evaluation against scipy and mpmath
# --------------------------------------------------------------------------------------

SCIPY_DEGREES = [*range(0, 11), 15, 20, 31, 45, 60]


@pytest.mark.parametrize("n", SCIPY_DEGREES, ids=lambda n: f"n{n}")
def test_numeric_matches_scipy(n):
    t, p = np.meshgrid(TH_IN, PHI_VALUES, indexing="ij")
    for m in range(-n, n + 1):
        got = spherical_harmonic(n, m, th=t, phi=p)
        assert got.shape == t.shape and got.dtype == np.complex128
        assert_close_scaled(got, ref_y(n, m, t, p), rtol=1e-11, msg=f"m={m}")


@pytest.mark.parametrize("n", [3, 8, 25], ids=lambda n: f"n{n}")
def test_numeric_matches_scipy_any_azimuth(n):
    """Azimuths outside [0, 2π] are periodic: compared with scipy at φ mod 2π."""
    t, p = np.meshgrid(TH_IN[::4], PHI_ANY, indexing="ij")
    for m in range(-n, n + 1):
        got = spherical_harmonic(n, m, th=t, phi=p)
        assert_close_scaled(got, ref_y(n, m, t, p), rtol=1e-11, msg=f"m={m}")


@pytest.mark.parametrize(
    ("n", "m", "theta", "azimuth"),
    [
        (150, 120, 0.9, 1.9),
        (150, -120, 2.2, 0.37),
        (171, 0, 0.6, 0.37),
        (100, -90, 1.3, 1.9),
        (100, 90, 1.3, -2.5),
        (200, 7, 2.9, 4.4),
        (250, 250, 1.5, 0.37),
        (60, -1, 0.05, 1.9),
    ],
    ids=str,
)
def test_high_degree_matches_mpmath(n, m, theta, azimuth):
    got = spherical_harmonic(n, m, th=theta, phi=azimuth)
    with mpmath.workdps(40):
        ref = complex((-1) ** m * mpmath.spherharm(n, m, theta, azimuth))
    assert math.isfinite(abs(ref)) and ref != 0
    assert type(got) is complex
    assert got == pytest.approx(ref, rel=1e-11)


@pytest.mark.parametrize("n", [500, 2000], ids=lambda n: f"n{n}")
def test_very_high_degree_is_finite(n):
    t = np.linspace(0, np.pi, 50)
    for m in (0, 1, n // 2, -n // 2, n, -n):
        got = spherical_harmonic(n, m, th=t, phi=0.37)
        assert np.all(np.isfinite(got)), f"m={m}"
        # |Y_n^m| <= sqrt((2n+1)/(4π)) for every m (Unsöld's theorem).
        assert np.all(np.abs(got) <= math.sqrt((2 * n + 1) / (4 * math.pi)) * (1 + 1e-12))


# --------------------------------------------------------------------------------------
# Identities
# --------------------------------------------------------------------------------------


def test_orthonormality():
    """``∫ Y_n^m conj(Y_n'^m') dΩ = δ_nn' δ_mm'`` for every n, n' <= 6.

    Gauss-Legendre quadrature in cos θ (16 nodes) and the trapezoidal rule in φ
    (32 nodes) integrate these band-limited products exactly.
    """
    nodes, weights = np.polynomial.legendre.leggauss(16)
    n_phi = 32
    azimuths = 2 * np.pi * np.arange(n_phi) / n_phi
    t, p = np.meshgrid(np.arccos(nodes), azimuths, indexing="ij")
    w = (weights[:, None] * np.full(n_phi, 2 * np.pi / n_phi)[None, :]).ravel()

    pairs = [(n, m) for n in range(7) for m in range(-n, n + 1)]
    ys = np.array([spherical_harmonic(n, m, th=t, phi=p).ravel() for n, m in pairs])
    gram = (ys * w) @ ys.conj().T
    np.testing.assert_allclose(gram, np.eye(len(pairs)), rtol=0, atol=1e-13)


@pytest.mark.parametrize("n", [1, 2, 3, 7, 20, 90], ids=lambda n: f"n{n}")
def test_negative_order_is_conjugate(n):
    """``Y_n^{-m} = (-1)^m conj(Y_n^m)`` under the package's convention."""
    t, p = np.meshgrid(TH_ANY, PHI_ANY, indexing="ij")
    for m in range(1, n + 1):
        pos = spherical_harmonic(n, m, th=t, phi=p)
        neg = spherical_harmonic(n, -m, th=t, phi=p)
        assert_close_scaled(neg, (-1) ** m * np.conj(pos), rtol=1e-13, msg=f"m={m}")


@pytest.mark.parametrize("n", range(1, 5), ids=lambda n: f"n{n}")
def test_negative_order_is_conjugate_symbolic(n):
    tr, pr = sympy.symbols("t p", real=True)
    for m in range(1, n + 1):
        pos = symbolic(n, m).subs({th: tr, phi: pr})
        neg = symbolic(n, -m).subs({th: tr, phi: pr})
        assert sympy.simplify(neg - (-1) ** m * sympy.conjugate(pos)) == 0, m


def _sphere_integral(expr):
    """Exact integral of ``expr`` over the unit sphere (φ first, then θ)."""
    over_phi = sympy.integrate(sympy.expand(expr), (phi, 0, 2 * pi))
    return sympy.simplify(sympy.integrate(over_phi * sin(th), (th, 0, pi)))


@pytest.mark.parametrize(
    ("n", "m"),
    [(0, 0), (1, 0), (1, 1), (1, -1), (2, 1), (2, -2), (3, 2)],
    ids=lambda v: str(v),
)
def test_symbolic_unit_norm_exact(n, m):
    """With real symbols, ``∫ Y conj(Y) dΩ = 1`` exactly (sympy integration)."""
    y = symbolic(n, m)
    assert _sphere_integral(y * sympy.conjugate(y)) == 1


@pytest.mark.parametrize(
    ("first", "second"),
    [((1, 1), (2, 1)), ((1, 0), (2, 0)), ((2, 1), (2, -1)), ((2, 2), (3, 2))],
    ids=str,
)
def test_symbolic_orthogonality_exact(first, second):
    y1, y2 = symbolic(*first), symbolic(*second)
    assert _sphere_integral(y1 * sympy.conjugate(y2)) == 0


def test_symbolic_real_part_closed_form():
    """``Re Y_1^1 = sqrt(6) sin θ cos φ / (4 sqrt(π))`` (no Condon-Shortley phase)."""
    expected = sqrt(6) * sin(th) * cos(phi) / (4 * sqrt(pi))
    assert sympy.simplify(sympy.re(symbolic(1, 1))) == expected
    # Re Y_2^1, with P_2^1 = 3 sin θ cos θ.
    assert (
        sympy.simplify(
            sympy.re(symbolic(2, 1))
            - sqrt(Integer(5) / (24 * pi)) * 3 * sin(th) * cos(th) * cos(phi)
        )
        == 0
    )
    # Y_2^{-2} = sqrt(5/(4π) 4!) P_2^{-2} e^{-2iφ} with P_2^{-2} = sin²θ / 8.
    assert (
        sympy.simplify(
            sympy.im(symbolic(2, -2)) + sqrt(30 / pi) * sin(th) ** 2 * sin(2 * phi) / 8
        )
        == 0
    )


@pytest.mark.parametrize("n", range(0, 6), ids=lambda n: f"n{n}")
def test_theta_alias_symbolic_and_numeric(n):
    t = np.linspace(-1.0, 4.0, 7)
    for m in range(-n, n + 1):
        np.testing.assert_array_equal(
            spherical_harmonic(n, m, theta=t, phi=0.3),
            spherical_harmonic(n, m, th=t, phi=0.3),
        )


def test_azimuthal_dependence():
    """``Y_n^m(θ, φ) = Y_n^m(θ, 0) e^{imφ}``: the azimuthal phase has the sign of m."""
    t = TH_IN[1:-1:7]
    for n in range(0, 9):
        for m in range(-n, n + 1):
            base = spherical_harmonic(n, m, th=t, phi=0.0)
            np.testing.assert_allclose(base.imag, 0, atol=1e-15)
            for az in PHI_ANY:
                got = spherical_harmonic(n, m, th=t, phi=az)
                assert_close_scaled(got, base * np.exp(1j * m * az), rtol=1e-13)


# --------------------------------------------------------------------------------------
# Return types and broadcasting
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("theta", "azimuth"),
    [
        (0.7, 0.37),
        (1, 2),
        (np.float32(0.7), np.int64(2)),
        (np.array(0.7), np.array(0.37)),
    ],
    ids=["floats", "ints", "numpy-scalars", "0-d"],
)
def test_scalar_returns_python_complex(theta, azimuth):
    got = spherical_harmonic(3, 2, th=theta, phi=azimuth)
    assert type(got) is complex
    ref = complex(ref_y(3, 2, float(theta), float(azimuth)))
    assert got == pytest.approx(ref, rel=1e-13)


@pytest.mark.parametrize(
    ("theta", "azimuth", "shape"),
    [
        ([0.1, 0.2, 0.3], 0.37, (3,)),
        (0.7, [0.1, 0.2], (2,)),
        (np.linspace(0, 3, 6).reshape(3, 2), 1.9, (3, 2)),
        (np.linspace(0, 3, 3)[:, None], np.linspace(0, 6, 4), (3, 4)),
        (np.linspace(0, 3, 4), np.linspace(0, 6, 4), (4,)),
        (np.zeros((2, 1, 3)), np.zeros((4, 1)), (2, 4, 3)),
        (np.zeros(0), 0.5, (0,)),
        ([[0.4]], [0.3], (1, 1)),
    ],
    ids=["th-array", "phi-array", "2d-scalar", "outer", "same", "3d", "empty", "1x1"],
)
def test_broadcasting(theta, azimuth, shape):
    got = spherical_harmonic(4, -3, th=theta, phi=azimuth)
    assert isinstance(got, np.ndarray)
    assert got.dtype == np.complex128 and got.shape == shape
    t, p = np.broadcast_arrays(np.asarray(theta, float), np.asarray(azimuth, float))
    assert_close_scaled(got, ref_y(4, -3, t, p), rtol=1e-12)


@pytest.mark.parametrize(
    ("theta", "azimuth"),
    [
        ([0.1, 0.2], [0.1, 0.2, 0.3]),
        (np.zeros((2, 3)), np.zeros((3, 2))),
        (np.zeros(4), np.zeros((4, 3))),
    ],
    ids=["2-vs-3", "2x3-vs-3x2", "4-vs-4x3"],
)
def test_shape_mismatch_raises(theta, azimuth):
    with pytest.raises(ValueError, match="broadcastable"):
        spherical_harmonic(2, 1, th=theta, phi=azimuth)


def test_does_not_modify_input():
    theta = np.array([0.1, 0.2, 0.3])
    azimuth = np.array([1.0, 2.0, 3.0])
    copies = theta.copy(), azimuth.copy()
    spherical_harmonic(3, -2, th=theta, phi=azimuth)
    np.testing.assert_array_equal(theta, copies[0])
    np.testing.assert_array_equal(azimuth, copies[1])


# --- Regressions found by the final adversarial review -------------------------------


def _normalized_reference(n: int, m: int, theta: float) -> float:
    """Normalized P̄_n^m(cos θ) by the same recurrence, in 40-digit mpmath."""
    import mpmath

    with mpmath.workdps(40):
        x, s = mpmath.cos(theta), mpmath.sin(theta)
        pmm = 1 / mpmath.sqrt(4 * mpmath.pi)
        for k in range(1, m + 1):
            pmm *= mpmath.sqrt(mpmath.mpf(2 * k + 1) / (2 * k)) * s
        if n == m:
            return float(pmm)
        pm1 = mpmath.sqrt(2 * m + 3) * x * pmm
        for ell in range(m + 2, n + 1):
            a = mpmath.sqrt(mpmath.mpf(4 * ell * ell - 1) / (ell * ell - m * m))
            b = mpmath.sqrt(mpmath.mpf((ell - 1) ** 2 - m * m) / (4 * (ell - 1) ** 2 - 1))
            pmm, pm1 = pm1, a * (x * pm1 - b * pmm)
        return float(pm1)


@pytest.mark.parametrize(
    ("n", "m", "theta"),
    [(3000, 1200, 0.5), (5000, 1000, 0.2), (6000, 4500, 1.0), (2500, 1000, 0.5)],
)
def test_very_high_order_seed_does_not_underflow(n, m, theta):
    """The seed ``∝ sin^m θ`` underflows in float64; the result must still be right."""
    value = spherical_harmonic(n, m, theta, 0.0)
    assert value.real == pytest.approx(_normalized_reference(n, m, theta), rel=1e-9)
    assert abs(value) <= np.sqrt((2 * n + 1) / (4 * np.pi))


def test_unnormalized_overflow_gives_no_nan():
    # P_170^170(cos 1) is beyond the float range (inf). The phase must be applied part by
    # part: inf * e^{i 0} is inf + 0j (not inf + nan j), and inf * sin(0) is 0.
    import warnings

    from polyharmonics import real_spherical_harmonic, surface_gradient

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        y = spherical_harmonic(170, 170, 1.0, 0.0, normalization="unnormalized")
        assert y.real == math.inf and y.imag == 0
        y = spherical_harmonic(170, -170, 1.0, 0.0, normalization="unnormalized")
        assert y.imag == 0 and np.isfinite(y.real)  # (n-m)!/(n+m)! keeps it finite
        s = real_spherical_harmonic(170, -170, 1.0, 0.0, normalization="unnormalized")
        assert s == 0.0
        s = real_spherical_harmonic(170, 170, 1.0, 0.0, normalization="unnormalized")
        assert s == math.inf
        for value in spherical_harmonic(
            170, 170, [1.0, 2.0], [0.0, 0.0], normalization="unnormalized", diff_n=2
        ):
            assert not np.any(np.isnan(value)) and np.all(value.imag == 0)
        for value in real_spherical_harmonic(
            170, -170, [1.0, 2.0], 0.0, normalization="unnormalized", diff_n=2
        ):
            np.testing.assert_array_equal(value, 0.0)
        for real in (False, True):
            for m in (170, -170):
                gradient = surface_gradient(
                    170, m, 1.0, 0.0, real=real, normalization="unnormalized"
                )
                assert not np.any(np.isnan(gradient))
        # e_φ component of Y_170^170 at φ = 0: i m P / sin θ, purely imaginary.
        _, d_phi = surface_gradient(170, 170, 1.0, 0.0, normalization="unnormalized")
        assert d_phi.real == 0 and d_phi.imag == math.inf
