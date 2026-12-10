"""Tests of polyharmonics.expansion against independent references.

References: scipy.special.sph_harm_y and assoc_legendre_p (with the phase correction
lib = (-1)^m scipy), sympy.Ynm (Condon-Shortley, lib = (-1)^m Ynm), numpy's leggauss for
an independent dense quadrature, rotation matrices built by hand, and exact identities
(cos θ = sqrt(4π/3) Y_1^0, Parseval).
"""

from __future__ import annotations

import math

import numpy as np
import pytest
import sympy as sp

from polyharmonics.expansion import (
    SHCoeffs,
    cross_spectrum,
    expansion_grid,
    power_spectrum,
    sh_expand,
    sh_expand_symbolic,
    sh_synthesize,
)
from polyharmonics.quadrature import SphereQuadrature
from polyharmonics.symbols import phi as PHI
from polyharmonics.symbols import th as TH
from polyharmonics.symbols import x as X

special = pytest.importorskip("scipy.special")

RNG = np.random.default_rng(20261209)
NORMS = ("orthonormal", "4pi", "schmidt", "unnormalized")
RULES = ("gl", "dh", "equiangular", "lebedev")


# --- independent references (scipy) -----------------------------------------------------


def ref_harmonic(n, m, t, p, *, real=False, csphase=False, normalization="orthonormal"):
    """The library harmonic built from scipy, with the conventions typed by hand."""
    t, p = np.broadcast_arrays(np.asarray(t, float), np.asarray(p, float))
    cs = (-1.0) ** m if csphase else 1.0
    a = abs(m)
    if normalization == "unnormalized":
        if not real:
            # lib P_n^m = (-1)^m scipy (every m, negative ones included)
            leg = (-1.0) ** m * special.assoc_legendre_p(n, m, np.cos(t))[0]
            return cs * leg * np.exp(1j * m * p)
        leg = (-1.0) ** a * special.assoc_legendre_p(n, a, np.cos(t))[0]
        trig = 1.0 if m == 0 else (np.cos(m * p) if m > 0 else np.sin(a * p))
        return cs * leg * trig
    y = lambda k: (-1.0) ** k * special.sph_harm_y(n, k, t, p)  # noqa: E731
    if not real:
        base = y(m)
    elif m > 0:
        base = math.sqrt(2.0) * y(m).real
    elif m < 0:
        base = math.sqrt(2.0) * y(a).imag
    else:
        base = y(0).real
    factor = {
        "orthonormal": 1.0,
        "4pi": math.sqrt(4 * math.pi),
        "schmidt": math.sqrt(4 * math.pi / (2 * n + 1)),
    }[normalization]
    return cs * factor * base


def ref_synth(coeffs, t, p, *, real=False, csphase=False, normalization="orthonormal"):
    coeffs = np.asarray(coeffs)
    L = math.isqrt(coeffs.size) - 1
    total = 0.0
    for n in range(L + 1):
        for m in range(-n, n + 1):
            c = coeffs[n * n + n + m]
            if c != 0:
                total = total + c * ref_harmonic(
                    n, m, t, p, real=real, csphase=csphase, normalization=normalization
                )
    return np.broadcast_to(total, np.broadcast(np.asarray(t), np.asarray(p)).shape)


def dense_integral(values_fn, n_theta=48, n_phi=96):
    """∫ g dΩ with numpy's Gauss-Legendre in cos θ and the trapezoidal rule in φ."""
    x, w = np.polynomial.legendre.leggauss(n_theta)
    t = np.arccos(x)[:, None]
    p = (2 * np.pi * np.arange(n_phi) / n_phi)[None, :]
    return np.sum(values_fn(t, p) * w[:, None]) * 2 * np.pi / n_phi


def random_coeffs(L, *, complex_=True, scale_unnormalized=None):
    size = (L + 1) ** 2
    c = RNG.normal(size=size)
    if complex_:
        c = c + 1j * RNG.normal(size=size)
    return c


def scaled_for(normalization, c, real):
    """Keep unnormalized coefficients of a moderate size (factorials)."""
    if normalization != "unnormalized":
        return c
    c = c.copy()
    L = math.isqrt(c.size) - 1
    for n in range(L + 1):
        for m in range(-n, n + 1):
            a = abs(m) if real else m
            c[n * n + n + m] *= math.sqrt(math.factorial(n - a) / math.factorial(n + a))
    return c


def grid_points(L, rule):
    g = expansion_grid(L, rule=rule)
    return g.theta, g.phi


# --- known expansions -------------------------------------------------------------------


@pytest.mark.parametrize("rule", RULES)
@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize(
    ("normalization", "expected"),
    [
        ("orthonormal", math.sqrt(4 * math.pi / 3)),
        ("4pi", 1 / math.sqrt(3)),
        ("schmidt", 1.0),
        ("unnormalized", 1.0),
    ],
)
def test_cos_theta(rule, real, normalization, expected):
    c = sh_expand(
        lambda t, p: np.cos(t), 3, rule=rule, real=real, normalization=normalization
    )
    values = c.to_array()
    assert values[2] == pytest.approx(expected, rel=1e-13)
    others = np.delete(values, 2)
    np.testing.assert_allclose(others, 0.0, atol=1e-14)
    assert values.dtype == (np.float64 if real else np.complex128)


def test_sin_theta_cos_phi():
    # sin θ cos φ = sqrt(2π/3) (Y_1^1 - Y_1^-1) without the Condon-Shortley phase:
    # Y_1^{±1} = ±sqrt(3/(8π)) sin θ e^{±iφ} (scipy has the opposite signs).
    c = sh_expand(lambda t, p: np.sin(t) * np.cos(p), 2)
    k = math.sqrt(2 * math.pi / 3)
    assert c[1, 1] == pytest.approx(k, rel=1e-13)
    assert c[1, -1] == pytest.approx(-k, rel=1e-13)
    # with the phase, both change sign
    cs = sh_expand(lambda t, p: np.sin(t) * np.cos(p), 2, csphase=True)
    assert cs[1, 1] == pytest.approx(-k, rel=1e-13)
    assert cs[1, -1] == pytest.approx(k, rel=1e-13)
    # real orthonormal S_1^1 = sqrt(3/(4π)) x, and nothing else
    r = sh_expand(lambda t, p: np.sin(t) * np.cos(p), 2, real=True)
    expected = np.zeros(9)
    expected[3] = math.sqrt(4 * math.pi / 3)
    np.testing.assert_allclose(r.to_array(), expected, atol=1e-14)


def test_constant_callable_and_sympy_input():
    c = sh_expand(lambda t, p: 2.0, 2, real=True)
    assert c[0, 0] == pytest.approx(2 * math.sqrt(4 * math.pi), rel=1e-14)
    np.testing.assert_allclose(c.to_array()[1:], 0.0, atol=1e-13)
    d = sh_expand(sp.cos(TH) ** 2 + X, 2, real=True, normalization="4pi")
    # cos² θ = 1/3 + (2/3) P_2(cos θ), and P_2 = Y_2^0 (4pi) / sqrt(5)
    assert d[0, 0] == pytest.approx(1 / 3, rel=1e-13)
    assert d[1, 0] == pytest.approx(1 / math.sqrt(3), rel=1e-13)
    assert d[2, 0] == pytest.approx(2 / (3 * math.sqrt(5)), rel=1e-13)


# --- round trips against scipy ----------------------------------------------------------


@pytest.mark.parametrize("rule", RULES)
@pytest.mark.parametrize("normalization", NORMS)
@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("real", [False, True])
def test_expand_scipy_samples(rule, normalization, csphase, real):
    L = 5
    c = scaled_for(normalization, random_coeffs(L, complex_=not real), real)
    t, p = grid_points(L, rule)
    samples = ref_synth(c, t, p, real=real, csphase=csphase, normalization=normalization)
    out = sh_expand(
        samples, L, rule=rule, real=real, csphase=csphase, normalization=normalization
    )
    assert (out.L, out.real, out.csphase, out.normalization) == (
        L,
        real,
        csphase,
        normalization,
    )
    np.testing.assert_allclose(out.to_array(), c, rtol=1e-11, atol=1e-12)
    if real:
        assert out.dtype == np.float64


@pytest.mark.parametrize("rule", ["gl", "dh", "lebedev"])
@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("normalization", ["orthonormal", "schmidt"])
def test_synthesize_matches_scipy_and_round_trips(rule, real, normalization):
    L = 6
    c = SHCoeffs(
        random_coeffs(L, complex_=not real), real=real, normalization=normalization
    )
    values = sh_synthesize(c, rule=rule)
    t, p = grid_points(L, rule)
    np.testing.assert_allclose(
        values,
        ref_synth(c.array, t, p, real=real, normalization=normalization),
        rtol=1e-11,
        atol=1e-12,
    )
    back = sh_expand(values, L, rule=rule, real=real, normalization=normalization)
    assert back.allclose(c, rtol=1e-11, atol=1e-12)


def test_round_trip_high_degree():
    L = 48
    c = SHCoeffs(random_coeffs(L), normalization="4pi")
    back = sh_expand(sh_synthesize(c), L, normalization="4pi")
    np.testing.assert_allclose(back.to_array(), c.array, atol=1e-11)


@pytest.mark.parametrize("rule", ["dh", "equiangular"])
@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("normalization", ["4pi", "unnormalized"])
def test_synthesize_fft_path_conventions(rule, real, normalization):
    # The inverse-FFT path on product grids, with the phase and an oversampled grid.
    L = 5
    coeffs = scaled_for(normalization, random_coeffs(L, complex_=not real), real)
    c = SHCoeffs(coeffs, real=real, csphase=True, normalization=normalization)
    values = sh_synthesize(c, rule=rule, L=L + 2)
    t, p = grid_points(L + 2, rule)
    expected = ref_synth(coeffs, t, p, real=real, csphase=True, normalization=normalization)
    assert values.dtype == (np.float64 if real else np.complex128)
    scale = np.max(np.abs(expected))
    np.testing.assert_allclose(values, expected, rtol=0, atol=1e-13 * scale)


def test_synthesize_product_rule_with_aliased_azimuths():
    # A product SphereQuadrature with fewer azimuths than 2L + 1: the orders that
    # alias onto the same FFT column are still evaluated exactly at the nodes.
    L = 5
    coeffs = random_coeffs(L)
    grid = expansion_grid(2)  # 3 x 5 grid
    values = sh_synthesize(coeffs, rule=grid)
    np.testing.assert_allclose(
        values, ref_synth(coeffs, grid.theta, grid.phi), rtol=1e-12, atol=1e-12
    )


def test_synthesize_high_degree_is_fast_and_accurate():
    # Pointwise synthesis is O(L^4) (minutes at this degree); the FFT path is O(L^3).
    L = 200
    c = SHCoeffs(RNG.normal(size=(L + 1) ** 2), real=True)
    values = sh_synthesize(c)
    assert values.shape == (L + 1, 2 * L + 1)
    assert values.dtype == np.float64
    # Independent check at a few nodes with scipy (complex basis, lib = (-1)^m scipy).
    a = c.convert(real=False).array
    n = np.concatenate([np.full(2 * k + 1, k) for k in range(L + 1)])
    m = np.concatenate([np.arange(-k, k + 1) for k in range(L + 1)])
    rows = np.array([0, 37, 100, 163, 200])
    cols = np.array([0, 51, 200, 333, 400])
    t, p = grid_points(L, "gl")
    harmonics = (-1.0) ** m[:, None] * special.sph_harm_y(
        n[:, None], m[:, None], t[rows, cols][None, :], p[rows, cols][None, :]
    )
    expected = (a[:, None] * harmonics).sum(axis=0)
    np.testing.assert_allclose(values[rows, cols], expected.real, rtol=0, atol=1e-10)
    np.testing.assert_allclose(expected.imag, 0.0, atol=1e-10)
    back = sh_expand(values, L, real=True)
    np.testing.assert_allclose(back.array, c.array, atol=1e-11)


def test_oversampled_grid_and_aliasing():
    # degree 4 function expanded to L = 2
    c = random_coeffs(4)
    c_sh = SHCoeffs(c)
    fine = expansion_grid(4)
    samples = sh_synthesize(c_sh)  # on the L=4 grid
    low = sh_expand(samples, 2, rule=fine)  # exact for n <= 2
    np.testing.assert_allclose(low.to_array(), c[:9], atol=1e-12)
    # truncating the full expansion is the same
    assert sh_expand(samples, 4).truncate(2).allclose(low)
    # sampling on the coarse grid aliases the higher degrees
    coarse = sh_expand(lambda t, p: c_sh.evaluate(t, p), 2)
    assert not np.allclose(coarse.to_array(), c[:9], atol=1e-6)


def test_custom_and_underresolved_rules():
    L = 3
    c = SHCoeffs(random_coeffs(L))
    # flat (scattered) version of the GL grid: same coefficients by direct summation
    flat = expansion_grid(L).ravel()
    out = sh_expand(lambda t, p: c.evaluate(t, p), L, rule=flat)
    assert out.allclose(c)
    # a product grid whose rows are permuted is still a product grid
    g = expansion_grid(L)
    perm = SphereQuadrature(g.theta[::-1], g.phi[::-1], g.weights[::-1], g.degree, "gl")
    assert sh_expand(lambda t, p: c.evaluate(t, p), L, rule=perm).allclose(c)
    with pytest.warns(UserWarning, match="aliasing"):
        sh_expand(lambda t, p: np.cos(t), L, rule=expansion_grid(1))


# --- complex <-> real -------------------------------------------------------------------


@pytest.mark.parametrize("normalization", NORMS)
@pytest.mark.parametrize("csphase", [False, True])
def test_complex_real_conversion_preserves_values(normalization, csphase):
    L = 4
    t = RNG.uniform(0, np.pi, 30)
    p = RNG.uniform(0, 2 * np.pi, 30)
    c = SHCoeffs(
        scaled_for(normalization, random_coeffs(L), False),
        csphase=csphase,
        normalization=normalization,
    )
    r = c.convert(real=True)
    assert r.real and r.dtype == np.complex128  # complex function
    expected = ref_synth(c.array, t, p, csphase=csphase, normalization=normalization)
    got = ref_synth(r.array, t, p, real=True, csphase=csphase, normalization=normalization)
    np.testing.assert_allclose(got, expected, rtol=1e-11, atol=1e-12)
    back = r.convert(real=False)
    np.testing.assert_allclose(back.array, c.array, rtol=1e-12, atol=1e-13)
    # to another convention at the same time
    other = c.convert(real=True, normalization="schmidt", csphase=not csphase)
    got = ref_synth(
        other.array, t, p, real=True, csphase=not csphase, normalization="schmidt"
    )
    np.testing.assert_allclose(got, expected, rtol=1e-11, atol=1e-12)


def test_real_function_has_real_coefficients_in_real_basis():
    L = 5
    b = RNG.normal(size=(L + 1) ** 2)
    real_coeffs = SHCoeffs(b, real=True)
    complex_coeffs = real_coeffs.convert(real=False)
    a = complex_coeffs.array
    # Hermitian symmetry a_{-m} = (-1)^m conj(a_m)
    for n in range(L + 1):
        for m in range(1, n + 1):
            assert a[n * n + n - m] == pytest.approx((-1) ** m * np.conj(a[n * n + n + m]))
    again = complex_coeffs.convert(real=True)
    assert again.dtype == np.float64
    np.testing.assert_allclose(again.array, b, atol=1e-14)


# --- spectra ----------------------------------------------------------------------------


@pytest.mark.parametrize("normalization", NORMS)
@pytest.mark.parametrize("real", [False, True])
def test_parseval(normalization, real):
    L = 5
    coeffs = scaled_for(normalization, random_coeffs(L, complex_=not real), real)
    c = SHCoeffs(coeffs, real=real, normalization=normalization)
    energy = dense_integral(
        lambda t, p: (
            np.abs(ref_synth(coeffs, t, p, real=real, normalization=normalization)) ** 2
        )
    )
    spectrum = power_spectrum(c)
    assert spectrum.sum() == pytest.approx(energy, rel=1e-12)
    if normalization == "orthonormal":
        assert spectrum.sum() == pytest.approx(np.sum(np.abs(coeffs) ** 2), rel=1e-13)
    # per degree: ∫ |f_n|² dΩ
    n = 3
    block = np.zeros_like(coeffs)
    block[n * n : (n + 1) ** 2] = coeffs[n * n : (n + 1) ** 2]
    energy_n = dense_integral(
        lambda t, p: (
            np.abs(ref_synth(block, t, p, real=real, normalization=normalization)) ** 2
        )
    )
    assert spectrum[n] == pytest.approx(energy_n, rel=1e-12)
    # convention independent
    np.testing.assert_allclose(
        c.convert(normalization="4pi", real=not real, csphase=True).power_spectrum(),
        spectrum,
        rtol=1e-12,
    )


def test_power_spectrum_variants():
    c = SHCoeffs({(1, 0): 1.0}, normalization="4pi")  # f = sqrt(3) cos θ
    assert power_spectrum(c)[1] == pytest.approx(4 * math.pi, rel=1e-14)
    assert power_spectrum(c, mean=True)[1] == pytest.approx(1.0, rel=1e-14)
    assert power_spectrum(c, per="lm", mean=True)[1] == pytest.approx(1 / 3, rel=1e-14)
    cos_theta = sh_expand(lambda t, p: np.cos(t), 2)
    assert cos_theta.power_spectrum()[1] == pytest.approx(4 * math.pi / 3, rel=1e-13)
    order = power_spectrum({(1, -1): 1.0, (2, -1): 2.0, (2, 2): 3.0}, per="order")
    np.testing.assert_allclose(order, [0.0, 5.0, 0.0, 0.0, 9.0])
    with pytest.raises(TypeError, match="own convention"):
        power_spectrum(c, normalization="4pi")
    with pytest.raises(ValueError, match="per"):
        power_spectrum(c, per="m")


def test_cross_spectrum():
    L = 4
    a = random_coeffs(L)
    b = random_coeffs(L)
    ca = SHCoeffs(a)
    cb = SHCoeffs(b).convert(real=True, normalization="schmidt")
    expected = dense_integral(lambda t, p: ref_synth(a, t, p) * np.conj(ref_synth(b, t, p)))
    got = cross_spectrum(ca, cb)
    assert got.sum() == pytest.approx(expected, rel=1e-12)
    np.testing.assert_allclose(cross_spectrum(ca, ca).real, power_spectrum(ca), rtol=1e-13)
    real_cross = cross_spectrum([1.0, 0.0, 2.0, 0.0], [3.0, 0.0, 1.0, 0.0])
    assert real_cross.dtype == np.float64
    np.testing.assert_allclose(real_cross, [3.0, 2.0])


def test_cross_spectrum_keeps_small_imaginary_degrees():
    # A degree with a purely imaginary cross power next to a huge one.
    f = SHCoeffs({(0, 0): 1e10, (1, 0): 1.0})
    g = SHCoeffs({(0, 0): 1e10, (1, 0): 1e-3j})
    got = cross_spectrum(f, g)
    assert got.dtype == np.complex128
    np.testing.assert_allclose(got, [1e20, -1e-3j], rtol=1e-14, atol=0)
    # Two real-valued functions in the complex basis: the spectrum is real.
    a = SHCoeffs(RNG.normal(size=16), real=True).convert(real=False, csphase=True)
    b = SHCoeffs(RNG.normal(size=16), real=True).convert(real=False)
    real_valued = cross_spectrum(a, b)
    assert real_valued.dtype == np.float64
    expected = dense_integral(
        lambda t, p: (
            ref_synth(a.array, t, p, csphase=True) * np.conj(ref_synth(b.array, t, p))
        )
    )
    assert real_valued.sum() == pytest.approx(expected.real, rel=1e-12)


# --- rotation ---------------------------------------------------------------------------


def _rz(t):
    c, s = math.cos(t), math.sin(t)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def _ry(t):
    c, s = math.cos(t), math.sin(t)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


@pytest.mark.parametrize("real", [False, True])
def test_rotate(real):
    L = 4
    alpha, beta, gamma = 0.4, 1.1, -0.7
    c = SHCoeffs(random_coeffs(L, complex_=not real), real=real, normalization="4pi")
    rotated = c.rotate(alpha, beta, gamma)
    np.testing.assert_allclose(rotated.power_spectrum(), c.power_spectrum(), rtol=1e-12)
    v = RNG.normal(size=(20, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    R = _rz(alpha) @ _ry(beta) @ _rz(gamma)
    w = v @ R  # rows R^T v = R^{-1} v
    t, p = np.arccos(v[:, 2]), np.arctan2(v[:, 1], v[:, 0])
    tw, pw = np.arccos(np.clip(w[:, 2], -1, 1)), np.arctan2(w[:, 1], w[:, 0])
    expected = ref_synth(c.array, tw, pw, real=real, normalization="4pi")
    got = ref_synth(rotated.array, t, p, real=real, normalization="4pi")
    np.testing.assert_allclose(got, expected, rtol=1e-10, atol=1e-11)


# --- least squares ----------------------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
def test_lstsq_scattered(real):
    L = 4
    c = random_coeffs(L, complex_=not real)
    t = np.arccos(RNG.uniform(-1, 1, 120))
    p = RNG.uniform(0, 2 * np.pi, 120)
    samples = ref_synth(c, t, p, real=real, normalization="schmidt")
    out = sh_expand(samples, L, th=t, phi=p, real=real, normalization="schmidt")
    np.testing.assert_allclose(out.to_array(), c, rtol=1e-10, atol=1e-11)
    # callable at the points, theta alias
    out2 = sh_expand(
        lambda tt, pp: ref_synth(c, tt, pp, real=real, normalization="schmidt"),
        L,
        theta=t,
        phi=p,
        real=real,
        normalization="schmidt",
    )
    assert out2.allclose(out)
    # Tikhonov regularization shrinks the (orthonormal) coefficients
    shrunk = sh_expand(samples, L, th=t, phi=p, real=real, reg=10.0)
    plain = sh_expand(samples, L, th=t, phi=p, real=real)
    assert power_spectrum(shrunk).sum() < power_spectrum(plain).sum()


def test_lstsq_complex_samples_real_basis():
    L = 2
    c = random_coeffs(L)
    t = np.arccos(RNG.uniform(-1, 1, 40))
    p = RNG.uniform(0, 2 * np.pi, 40)
    samples = ref_synth(c, t, p, real=True)
    out = sh_expand(samples, L, th=t, phi=p, real=True)
    np.testing.assert_allclose(out.to_array(), c, atol=1e-11)


# --- symbolic ---------------------------------------------------------------------------


def _ynm_lib(n, m):
    return (-1) ** m * sp.Ynm(n, m, TH, PHI).expand(func=True)


def test_symbolic_known():
    c = sh_expand_symbolic(sp.cos(TH), 2)
    assert c[(1, 0)] == 2 * sp.sqrt(sp.pi) / sp.sqrt(3)
    assert all(v == 0 for k, v in c.items() if k != (1, 0))
    assert len(c) == 9
    c4 = sh_expand_symbolic(X, 1, normalization="unnormalized")
    assert c4[(1, 0)] == 1
    s = sh_expand_symbolic(sp.sin(TH) * sp.cos(PHI), 1, csphase=True)
    k = sp.sqrt(2 * sp.pi / 3)
    assert sp.simplify(s[(1, 1)] + k) == 0
    assert sp.simplify(s[(1, -1)] - k) == 0


@pytest.mark.parametrize(
    "expr",
    [
        sp.cos(TH) ** 2 + sp.sin(TH) * sp.cos(TH) * sp.exp(sp.I * PHI),
        sp.sin(TH) ** 2 * sp.sin(2 * PHI) - 3 * sp.cos(TH) ** 3 + 1,
        sp.sin(TH) * sp.cos(TH) * sp.sin(PHI) + sp.sin(TH) ** 3 * sp.cos(3 * PHI),
    ],
)
def test_symbolic_reconstruction(expr):
    c = sh_expand_symbolic(expr, 3)
    series = sum(v * _ynm_lib(n, m) for (n, m), v in c.items() if v != 0)
    difference = sp.expand(sp.expand_complex(series - expr).rewrite(sp.cos))
    assert sp.simplify(sp.trigsimp(difference)) == 0


@pytest.mark.parametrize("normalization", NORMS)
@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("csphase", [False, True])
def test_symbolic_matches_numeric(normalization, real, csphase):
    expr = (
        sp.cos(TH) ** 4
        + sp.sin(TH) ** 2 * sp.cos(TH) * sp.cos(2 * PHI)
        + sp.sin(TH) * sp.sin(PHI)
    )
    exact = sh_expand_symbolic(
        expr, 2, real=real, csphase=csphase, normalization=normalization
    )
    numeric = sh_expand(expr, 4, real=real, csphase=csphase, normalization=normalization)
    for (n, m), v in exact.items():
        assert complex(v) == pytest.approx(numeric[n, m], abs=1e-12)


def test_symbolic_fallback_integration():
    c = sh_expand_symbolic(sp.Abs(sp.cos(TH)), 0)
    assert sp.simplify(c[(0, 0)] - sp.sqrt(sp.pi)) == 0
    p = sh_expand_symbolic(sp.Symbol("a") * sp.cos(TH), 1)
    assert sp.simplify(p[(1, 0)] - sp.Symbol("a") * 2 * sp.sqrt(sp.pi / 3)) == 0


# --- the container ----------------------------------------------------------------------


def test_shcoeffs_basics():
    c = SHCoeffs({(1, 0): 2.0, (2, -1): 1j}, L=3)
    assert c.L == 3 and c.size == 16 and c.dtype == np.complex128
    assert c[1, 0] == 2.0 and c[2, -1] == 1j and c[3, 3] == 0
    np.testing.assert_array_equal(c[1], [0, 2, 0])
    with pytest.raises(IndexError):
        c[4, 0]
    with pytest.raises(IndexError):
        c[4]
    with pytest.raises(ValueError, match=r"\|m\| <= n"):
        c[1, 2]
    with pytest.raises(ValueError):
        c.array[0] = 1.0
    d = SHCoeffs.from_dict(c.to_dict())
    assert d == c and d is not c
    assert SHCoeffs.from_dict(c.to_dict(nonzero=True), L=3) == c
    assert c.truncate(1).L == 1 and c.truncate(5).L == 5
    assert c.truncate(5).truncate(3) == c
    assert repr(c).startswith("SHCoeffs(L=3, real=False")
    np.testing.assert_array_equal(np.asarray(c), c.array)
    assert SHCoeffs(np.array([1, 2, 3, 4])).dtype == np.float64
    assert SHCoeffs.from_dict({(1, 1): sp.sqrt(2)})[1, 1] == pytest.approx(math.sqrt(2))
    with pytest.raises(ValueError, match="length"):
        SHCoeffs([1.0, 2.0])
    with pytest.raises(TypeError):
        SHCoeffs({(1, 0): "a"})
    with pytest.raises(TypeError):
        SHCoeffs(c)
    with pytest.raises(ValueError):
        SHCoeffs([1.0], normalization="ortho")  # type: ignore[arg-type]


def test_shcoeffs_arithmetic_and_evaluate():
    a = SHCoeffs(random_coeffs(2))
    b = SHCoeffs(random_coeffs(3)).convert(normalization="4pi", real=True)
    t = RNG.uniform(0, np.pi, 10)
    p = RNG.uniform(0, 2 * np.pi, 10)
    total = a + b
    assert total.L == 3 and total.normalization == "orthonormal" and not total.real
    np.testing.assert_allclose(total(t, p), a(t, p) + b(t, p), rtol=1e-12, atol=1e-13)
    np.testing.assert_allclose((a - b).evaluate(t, p), a(t, p) - b(t, p), atol=1e-12)
    np.testing.assert_allclose((2j * a).array, 2j * a.array)
    np.testing.assert_allclose((a * 3).array, 3 * a.array)
    np.testing.assert_allclose((a / 2).array, a.array / 2)
    np.testing.assert_allclose((-a).array, -a.array)
    # evaluate agrees with scipy
    np.testing.assert_allclose(a.evaluate(t, p), ref_synth(a.array, t, p), atol=1e-13)
    assert isinstance(a.evaluate(0.3, 0.2), complex)
    assert isinstance(SHCoeffs([1.0], real=True).evaluate(0.3, 0.2), float)
    with pytest.raises(TypeError):
        a + 1.0  # noqa: B018
    with pytest.raises(TypeError):
        a * a  # noqa: B018
    assert (a == 1) is False
    assert a.convert() is a
    with pytest.raises(TypeError):
        hash(a)


def test_errors():
    with pytest.raises(ValueError, match="shape"):
        sh_expand(np.zeros((3, 3)), 2)
    with pytest.raises(ValueError, match="lstsq"):
        sh_expand(lambda t, p: t, 2, reg=1.0)
    with pytest.raises(ValueError, match="lstsq"):
        sh_expand(np.zeros(4), 2, th=np.zeros(4), phi=np.zeros(4), method="quadrature")
    with pytest.raises(TypeError, match="not both"):
        sh_expand(np.zeros(4), 2, th=np.zeros(4), theta=np.zeros(4), phi=np.zeros(4))
    with pytest.raises(TypeError):
        sh_expand(np.zeros(4), 2, th=np.zeros(4))
    with pytest.raises(ValueError):
        sh_expand(lambda t, p: t, 2, rule="fibonacci")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        sh_expand(lambda t, p: t, -1)
    with pytest.raises(TypeError):
        sh_expand(lambda t, p: t, 2.0)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="reg"):
        sh_expand(np.zeros(4), 1, th=np.zeros(4), phi=np.zeros(4), reg=-1.0)
    with pytest.raises(ValueError, match="th and phi"):
        sh_expand(sp.cos(TH) * sp.Symbol("b"), 1)
    with pytest.raises(TypeError, match="own convention"):
        sh_synthesize(SHCoeffs([1.0]), real=True)
    with pytest.raises(TypeError):
        sh_synthesize([1.0], rule=expansion_grid(1), L=1)


def test_sh_synthesize_plain_arrays_and_oversampling():
    c = [0.0, 0.0, 1.0, 0.0]  # Y_1^0
    values = sh_synthesize(c, L=3, rule="dh")
    t, p = grid_points(3, "dh")
    np.testing.assert_allclose(values, math.sqrt(3 / (4 * math.pi)) * np.cos(t), atol=1e-14)
    unnorm = sh_synthesize(c, normalization="unnormalized")
    t, _ = grid_points(1, "gl")
    np.testing.assert_allclose(unnorm, np.cos(t) + 0j * t, atol=1e-15)


def test_plot():
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    c = SHCoeffs({(2, 1): 1.0 + 1.0j})
    fig = c.plot(part="abs", resolution=8)
    assert fig.axes[0].name == "mollweide"
    fig2 = c.plot(projection=None, resolution=6, colorbar=False, title="t")
    assert fig2.axes[0].get_title() == "t"
    with pytest.raises(ValueError):
        c.plot(part="phase")  # type: ignore[arg-type]
    plt.close("all")


# --- regressions ------------------------------------------------------------------------


@pytest.mark.parametrize(
    "scalar", [np.float64(2.0), np.int64(3), np.complex128(1j), np.pi, 2]
)
def test_numpy_scalars_on_the_left_keep_the_container(scalar):
    c = SHCoeffs({(1, 0): 2.0}, real=True, csphase=True, normalization="schmidt")
    for result in (scalar * c, c * scalar):
        assert isinstance(result, SHCoeffs)
        assert (result.real, result.csphase, result.normalization) == (
            True,
            True,
            "schmidt",
        )
        np.testing.assert_allclose(result.array, complex(scalar) * c.array)


def test_numpy_arrays_do_not_absorb_shcoeffs():
    c = SHCoeffs({(1, 0): 2.0})
    with pytest.raises(TypeError):
        np.array([1.0, 2.0, 3.0, 4.0]) + c
    with pytest.raises(TypeError):
        c + np.array([1.0, 2.0, 3.0, 4.0])
    with pytest.raises(TypeError):
        np.ones(4) * c
    # Explicit conversion still works.
    np.testing.assert_array_equal(np.asarray(c), [0.0, 0.0, 2.0, 0.0])


def test_convert_to_real_keeps_small_imaginary_parts():
    # A complex-valued function with a huge coefficient elsewhere.
    d = SHCoeffs({(0, 0): 1e20, (1, 0): 1e3j})
    r = d.convert(real=True)
    assert r.dtype == np.complex128
    assert r[1, 0] == 1e3j
    assert r.convert(real=False)[1, 0] == pytest.approx(1e3j, rel=1e-14)
    t, p = np.array([0.3, 1.2]), np.array([0.5, 4.0])
    np.testing.assert_allclose(
        ref_synth(r.array, t, p, real=True) - ref_synth(d.array, t, p),
        0.0,
        atol=1e-14 * 1e20,
    )
    # A real-valued function with very different magnitudes gives real coefficients.
    e = SHCoeffs({(0, 0): 1e20, (1, 1): 1e-3, (1, -1): -1e-3})
    s = e.convert(real=True)
    assert s.dtype == np.float64
    assert s[1, 1] == pytest.approx(math.sqrt(2) * 1e-3, rel=1e-14)
    # Rounding from other conventions does not make a real function complex.
    f = SHCoeffs(RNG.normal(size=49), real=True)
    g = f.convert(real=False, csphase=True, normalization="schmidt").convert(
        real=True, csphase=False, normalization="orthonormal"
    )
    assert g.dtype == np.float64
    assert g.allclose(f, rtol=1e-13, atol=1e-14)
