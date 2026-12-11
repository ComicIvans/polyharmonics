"""Tests of polyharmonics.rotations against independent references.

References: sympy.physics.quantum.spin.Rotation (standard Condon-Shortley d and D),
Wigner's explicit sum in mpmath, scipy.special.sph_harm_y, scipy.spatial.transform,
and the transformation law checked with the library's harmonics at random points
(rotation matrices built by hand in this file).
"""

from __future__ import annotations

import functools
import math
from unittest import mock

import mpmath
import numpy as np
import pytest
import sympy as sp
import sympy.physics.quantum.spin as sympy_spin
from sympy.physics.quantum.spin import Rotation

from polyharmonics.all_degrees import synthesize
from polyharmonics.rotations import (
    rotate_coefficients,
    rotation_matrix,
    wigner_D,
    wigner_D_matrix,
    wigner_small_d,
    wigner_small_d_matrix,
)
from polyharmonics.spherical_harmonics import real_spherical_harmonic, spherical_harmonic

RNG = np.random.default_rng(20261209)


# --- independent helpers ----------------------------------------------------------------


def rz(t: float) -> np.ndarray:
    c, s = math.cos(t), math.sin(t)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def ry(t: float) -> np.ndarray:
    c, s = math.cos(t), math.sin(t)
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def euler(a: float, b: float, g: float) -> np.ndarray:
    return rz(a) @ ry(b) @ rz(g)


def random_points(count: int) -> np.ndarray:
    v = RNG.normal(size=(count, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def angles_of(v: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return np.arccos(np.clip(v[..., 2], -1.0, 1.0)), np.arctan2(v[..., 1], v[..., 0])


_BETA = sp.Symbol("beta", real=True)
_ALPHA, _GAMMA = sp.symbols("alpha gamma", real=True)


def _sympy_doit(rotation: sp.Expr) -> sp.Expr:
    """``rotation.doit()`` with ``expand`` in place of sympy's final ``simplify``.

    For a symbolic β, WignerD computes the whole sum and only then calls
    ``simplify(r)``, which leaves the value unchanged and takes almost all of the time
    (seconds per entry at j = 3). ``expand`` is also exact and much cheaper, and it
    cancels the imaginary parts of the sum term by term.
    """
    with mock.patch.object(sympy_spin, "simplify", sp.expand):
        return rotation.doit()


@functools.lru_cache(maxsize=None)
def _sympy_d_expr(j: int, mp: int, m: int) -> sp.Expr:
    return _sympy_doit(Rotation.d(j, mp, m, _BETA))


@functools.lru_cache(maxsize=None)
def _sympy_d_function(j: int, mp: int, m: int):  # noqa: ANN202
    return sp.lambdify(_BETA, _sympy_d_expr(j, mp, m), "mpmath")


@functools.lru_cache(maxsize=None)
def _sympy_D_expr(j: int, mp: int, m: int) -> sp.Expr:
    return _sympy_doit(Rotation.D(j, mp, m, _ALPHA, _BETA, _GAMMA))


@functools.lru_cache(maxsize=None)
def _sympy_D_function(j: int, mp: int, m: int):  # noqa: ANN202
    return sp.lambdify((_ALPHA, _BETA, _GAMMA), _sympy_D_expr(j, mp, m), "mpmath")


def sympy_d(j: int, mp: int, m: int, beta: float) -> float:
    """Standard (Condon-Shortley) d from sympy's Rotation.d."""
    with mpmath.workdps(30):
        value = mpmath.mpc(_sympy_d_function(j, mp, m)(mpmath.mpf(beta)))
    assert abs(value.imag) < 1e-25
    return float(value.real)


def sympy_D(j: int, mp: int, m: int, a: float, b: float, g: float) -> complex:
    """Standard (Condon-Shortley) D from sympy's Rotation.D."""
    with mpmath.workdps(30):
        return complex(
            _sympy_D_function(j, mp, m)(mpmath.mpf(a), mpmath.mpf(b), mpmath.mpf(g))
        )


def assert_same_function(lhs: sp.Expr, rhs: sp.Expr, *symbols: sp.Symbol) -> None:
    """Compare two expressions at several random points with 40 digits."""
    for _ in range(4):
        values = {s: sp.Float(RNG.uniform(-3.0, 3.0), 40) for s in symbols}
        difference = complex((lhs - rhs).subs(values).evalf(40))
        assert abs(difference) < 1e-30


def mp_wigner_d_cs(j: int, mp: int, m: int, beta: float, dps: int) -> mpmath.mpf:
    """Wigner's explicit sum (Condon-Shortley convention) in mpmath."""
    with mpmath.workdps(dps):
        b = mpmath.mpf(beta)
        c, s = mpmath.cos(b / 2), mpmath.sin(b / 2)
        f = mpmath.factorial
        root = mpmath.sqrt(f(j + mp) * f(j - mp) * f(j + m) * f(j - m))
        total = mpmath.mpf(0)
        for k in range(max(0, m - mp), min(j + m, j - mp) + 1):
            term = root / (f(j + m - k) * f(k) * f(mp - m + k) * f(j - mp - k))
            term *= c ** (2 * j + m - mp - 2 * k) * s ** (mp - m + 2 * k)
            total += -term if (mp - m + k) % 2 else term
        return +total


def lib_sign(mp: int, m: int) -> int:
    return -1 if (mp - m) % 2 else 1


ANGLES = [(0.7, 1.1, -0.4), (-2.3, 2.9, 1.7), (0.0, 0.0, 0.0), (3.0, math.pi, -1.0)]


# --- small d ----------------------------------------------------------------------------


@pytest.mark.parametrize("j", range(4))
def test_small_d_numeric_matches_sympy(j: int) -> None:
    for beta in (0.0, 0.83, 2.2, math.pi, -1.3):
        ref = np.array(
            [[sympy_d(j, mp, m, beta) for m in range(-j, j + 1)] for mp in range(-j, j + 1)]
        )
        signs = np.array(
            [[lib_sign(mp, m) for m in range(-j, j + 1)] for mp in range(-j, j + 1)]
        )
        np.testing.assert_allclose(wigner_small_d_matrix(j, beta), signs * ref, atol=1e-14)
        np.testing.assert_allclose(
            wigner_small_d_matrix(j, beta, csphase=True), ref, atol=1e-14
        )
        for mp in range(-j, j + 1):
            for m in range(-j, j + 1):
                value = wigner_small_d(j, mp, m, beta)
                assert isinstance(value, float)
                assert value == pytest.approx(
                    lib_sign(mp, m) * ref[mp + j, m + j], abs=1e-14
                )


@pytest.mark.parametrize("j", range(4))
def test_small_d_exact_matches_sympy(j: int) -> None:
    b = _BETA
    for mp in range(-j, j + 1):
        for m in range(-j, j + 1):
            ours = wigner_small_d(j, mp, m, b)
            ref = _sympy_d_expr(j, mp, m)
            assert_same_function(ours, lib_sign(mp, m) * ref, b)
            assert_same_function(wigner_small_d(j, mp, m, b, csphase=True), ref, b)


def test_small_d_exact_numeric_angles() -> None:
    for j in range(4):
        for beta in (sp.pi / 3, sp.pi / 2, 2 * sp.pi / 3, sp.Integer(0), sp.pi):
            exact = wigner_small_d_matrix(j, beta, exact=True)
            assert all(not e.free_symbols for e in exact)
            numeric = wigner_small_d_matrix(j, float(beta))
            np.testing.assert_allclose(
                np.array(exact.evalf(30), dtype=float), numeric, atol=1e-14
            )
    # Exact radicals at pi/2.
    assert wigner_small_d(1, 1, 0, sp.pi / 2, exact=True) == sp.sqrt(2) / 2
    assert wigner_small_d(1, 1, 0, sp.pi / 2, exact=True, csphase=True) == -sp.sqrt(2) / 2


def test_small_d_symmetries() -> None:
    """d_lib(β) = d_CS(-β) = d_CS(β)^T, and d(β₁) d(β₂) = d(β₁ + β₂)."""
    for j in (1, 4, 17):
        for beta in (0.3, 1.9, -2.6):
            lib = wigner_small_d_matrix(j, beta)
            np.testing.assert_allclose(
                lib, wigner_small_d_matrix(j, -beta, csphase=True), atol=1e-13
            )
            np.testing.assert_allclose(
                lib, wigner_small_d_matrix(j, beta, csphase=True).T, atol=1e-13
            )
        np.testing.assert_allclose(
            wigner_small_d_matrix(j, 0.4) @ wigner_small_d_matrix(j, 1.1),
            wigner_small_d_matrix(j, 1.5),
            atol=1e-13,
        )
        np.testing.assert_allclose(
            wigner_small_d_matrix(j, 0.0), np.eye(2 * j + 1), atol=1e-14
        )


def test_small_d_array_angles() -> None:
    betas = np.array([[0.1, 0.5], [1.5, 3.0]])
    values = wigner_small_d(3, 2, -1, betas)
    assert isinstance(values, np.ndarray) and values.shape == (2, 2)
    for idx in np.ndindex(betas.shape):
        assert values[idx] == pytest.approx(wigner_small_d(3, 2, -1, float(betas[idx])))
    matrices = wigner_small_d_matrix(3, betas)
    assert matrices.shape == (2, 2, 7, 7)
    np.testing.assert_allclose(matrices[1, 0], wigner_small_d_matrix(3, 1.5))


@pytest.mark.parametrize("j", [100, 200])
def test_small_d_high_degree_against_mpmath(j: int) -> None:
    beta = 1.234
    d = wigner_small_d_matrix(j, beta)
    np.testing.assert_allclose(d @ d.T, np.eye(2 * j + 1), atol=5e-13)
    for mp, m in [(0, 0), (j, j), (j, -j), (3, -7), (-150 % j, 40), (j - 1, 2), (-j, 5)]:
        ref = float(mp_wigner_d_cs(j, mp, m, beta, 600)) * lib_sign(mp, m)
        assert abs(d[mp + j, m + j] - ref) < 1e-12
        assert abs(wigner_small_d(j, mp, m, beta) - ref) < 1e-12


@pytest.mark.parametrize("j", [4, 7, 12])
def test_small_d_mid_degree_against_mpmath(j: int) -> None:
    for beta in RNG.uniform(-math.pi, math.pi, size=3):
        d = wigner_small_d_matrix(j, float(beta))
        ref = np.array(
            [
                [
                    float(mp_wigner_d_cs(j, mp, m, float(beta), 40)) * lib_sign(mp, m)
                    for m in range(-j, j + 1)
                ]
                for mp in range(-j, j + 1)
            ]
        )
        np.testing.assert_allclose(d, ref, atol=1e-14)
        if j > 7:
            continue
        exact = wigner_small_d_matrix(j, sp.Float(beta, 40), exact=True)
        np.testing.assert_allclose(np.array(exact.evalf(30), dtype=float), ref, atol=1e-14)


def test_small_d_m0_column_against_scipy() -> None:
    """d_CS^j_{m'0}(β) = sqrt(4π/(2j+1)) Y_CS^{m'}(β, 0)."""
    special = pytest.importorskip("scipy.special")
    for j in (2, 7, 200):
        for beta in (0.2, 1.3, 2.8):
            m = np.arange(-j, j + 1)
            ref = math.sqrt(4 * math.pi / (2 * j + 1)) * special.sph_harm_y(j, m, beta, 0.0)
            np.testing.assert_allclose(
                wigner_small_d_matrix(j, beta, csphase=True)[:, j], ref.real, atol=2e-13
            )
            signs = np.where(m % 2 == 0, 1.0, -1.0)
            np.testing.assert_allclose(
                wigner_small_d_matrix(j, beta)[:, j], signs * ref.real, atol=2e-13
            )


# --- big D ------------------------------------------------------------------------------


@pytest.mark.parametrize("j", range(3))
def test_D_matches_sympy(j: int) -> None:
    for a, b, g in ANGLES[:2]:
        ref = np.array(
            [
                [sympy_D(j, mp, m, a, b, g) for m in range(-j, j + 1)]
                for mp in range(-j, j + 1)
            ]
        )
        signs = np.array(
            [[lib_sign(mp, m) for m in range(-j, j + 1)] for mp in range(-j, j + 1)]
        )
        np.testing.assert_allclose(wigner_D_matrix(j, a, b, g), signs * ref, atol=1e-14)
        np.testing.assert_allclose(
            wigner_D_matrix(j, a, b, g, csphase=True), ref, atol=1e-14
        )
        for mp in range(-j, j + 1):
            for m in range(-j, j + 1):
                value = wigner_D(j, mp, m, a, b, g)
                assert isinstance(value, complex)
                assert abs(value - signs[mp + j, m + j] * ref[mp + j, m + j]) < 1e-14


def test_D_exact() -> None:
    a, b, g = _ALPHA, _BETA, _GAMMA
    for j in range(3):
        for mp in range(-j, j + 1):
            for m in range(-j, j + 1):
                ref = _sympy_D_expr(j, mp, m)
                ours = wigner_D(j, mp, m, a, b, g)
                assert_same_function(ours, lib_sign(mp, m) * ref, a, b, g)
    exact = wigner_D_matrix(2, sp.pi / 3, sp.pi / 4, -sp.pi / 6, exact=True)
    assert isinstance(exact, sp.Matrix) and all(not e.free_symbols for e in exact)
    np.testing.assert_allclose(
        np.array(exact.evalf(30), dtype=complex),
        wigner_D_matrix(2, math.pi / 3, math.pi / 4, -math.pi / 6),
        atol=1e-14,
    )


def test_real_D_exact() -> None:
    a, b, g = sp.symbols("a b g", real=True)
    for j in (1, 2):
        exact = wigner_D_matrix(j, a, b, g, real=True)
        assert not any(e.has(sp.I) for e in exact)
        values = exact.subs({a: 0.3, b: 1.2, g: -0.8}).evalf(30)
        np.testing.assert_allclose(
            np.array(values, dtype=float),
            wigner_D_matrix(j, 0.3, 1.2, -0.8, real=True),
            atol=1e-14,
        )


@pytest.mark.parametrize("j", [0, 1, 2, 5, 12, 60])
def test_D_unitary_and_real_orthogonal(j: int) -> None:
    a, b, g = 0.37, 2.1, -1.4
    D = wigner_D_matrix(j, a, b, g)
    np.testing.assert_allclose(D @ D.conj().T, np.eye(2 * j + 1), atol=1e-13)
    R = wigner_D_matrix(j, a, b, g, real=True)
    assert R.dtype == np.float64
    np.testing.assert_allclose(R @ R.T, np.eye(2 * j + 1), atol=1e-13)
    np.testing.assert_allclose(abs(np.linalg.det(R)), 1.0, atol=1e-12)
    # Inverse rotation.
    np.testing.assert_allclose(wigner_D_matrix(j, -g, -b, -a), D.conj().T, atol=1e-13)


def test_D_high_degree_unitary() -> None:
    D = wigner_D_matrix(200, 0.4, 1.7, 2.2)
    np.testing.assert_allclose(D @ D.conj().T, np.eye(401), atol=1e-12)
    assert np.all(np.isfinite(D))


def test_representation_property() -> None:
    """D(R1) D(R2) = D(R1 R2), with the Euler angles of R1 R2 from scipy."""
    transform = pytest.importorskip("scipy.spatial.transform")
    r1, r2 = (0.4, 1.0, -0.7), (2.0, 0.6, 1.1)
    product = euler(*r1) @ euler(*r2)
    rotation = transform.Rotation.from_matrix(product)
    angles = rotation.as_euler("ZYZ")  # intrinsic z-y'-z'' = Rz(a) Ry(b) Rz(g)
    np.testing.assert_allclose(euler(*angles), product, atol=1e-14)
    for j in (1, 3, 8):
        for real in (False, True):
            for csphase in (False, True):
                left = wigner_D_matrix(
                    j, *r1, real=real, csphase=csphase
                ) @ wigner_D_matrix(j, *r2, real=real, csphase=csphase)
                right = wigner_D_matrix(j, *angles, real=real, csphase=csphase)
                np.testing.assert_allclose(left, right, atol=1e-13)


def test_rotation_matrix() -> None:
    for a, b, g in ANGLES:
        np.testing.assert_allclose(rotation_matrix(a, b, g), euler(a, b, g), atol=1e-15)
    transform = pytest.importorskip("scipy.spatial.transform")
    expected = transform.Rotation.from_euler("ZYZ", [0.3, 1.2, -2.0]).as_matrix()
    np.testing.assert_allclose(rotation_matrix(0.3, 1.2, -2.0), expected, atol=1e-15)
    batch = rotation_matrix(np.array([0.1, 0.2]), 0.5, np.array([[1.0], [2.0]]))
    assert batch.shape == (2, 2, 3, 3)
    np.testing.assert_allclose(batch[1, 0], euler(0.1, 0.5, 2.0), atol=1e-15)
    a, b, g = sp.symbols("a b g", real=True)
    symbolic = rotation_matrix(a, b, g)
    assert isinstance(symbolic, sp.Matrix)
    values = np.array(symbolic.subs({a: 0.3, b: 1.2, g: -2.0}).evalf(), dtype=float)
    np.testing.assert_allclose(values, euler(0.3, 1.2, -2.0), atol=1e-14)


# --- transformation law with the library's harmonics ------------------------------------


@pytest.mark.parametrize("a, b, g", ANGLES[:2])
def test_transformation_law_complex(a: float, b: float, g: float) -> None:
    """Y_n^m(R⁻¹ r) = Σ_{m'} Y_n^{m'}(r) D^n_{m'm}."""
    points = random_points(12)
    R = euler(a, b, g)
    th, ph = angles_of(points)
    th2, ph2 = angles_of(points @ R)  # rows of R⁻¹ r = Rᵀ r
    for csphase in (False, True):
        for n in range(7):
            D = wigner_D_matrix(n, a, b, g, csphase=csphase)
            basis = np.array(
                [
                    spherical_harmonic(n, k, th, ph, csphase=csphase)
                    for k in range(-n, n + 1)
                ]
            )
            for m in range(-n, n + 1):
                lhs = spherical_harmonic(n, m, th2, ph2, csphase=csphase)
                rhs = D[:, m + n] @ basis
                np.testing.assert_allclose(lhs, rhs, atol=1e-13)


def test_transformation_law_scipy() -> None:
    """With csphase=True, D is the matrix of scipy's harmonics."""
    special = pytest.importorskip("scipy.special")
    a, b, g = 1.3, 0.9, -2.2
    points = random_points(10)
    th, ph = angles_of(points)
    th2, ph2 = angles_of(points @ euler(a, b, g))
    for n in range(6):
        D = wigner_D_matrix(n, a, b, g, csphase=True)
        basis = np.array([special.sph_harm_y(n, k, th, ph) for k in range(-n, n + 1)])
        for m in range(-n, n + 1):
            np.testing.assert_allclose(
                special.sph_harm_y(n, m, th2, ph2), D[:, m + n] @ basis, atol=1e-13
            )


@pytest.mark.parametrize("a, b, g", ANGLES[:2])
def test_transformation_law_real(a: float, b: float, g: float) -> None:
    points = random_points(12)
    th, ph = angles_of(points)
    th2, ph2 = angles_of(points @ euler(a, b, g))
    for csphase in (False, True):
        for n in range(7):
            D = wigner_D_matrix(n, a, b, g, real=True, csphase=csphase)
            basis = np.array(
                [
                    real_spherical_harmonic(n, k, th, ph, csphase=csphase)
                    for k in range(-n, n + 1)
                ]
            )
            for m in range(-n, n + 1):
                lhs = real_spherical_harmonic(n, m, th2, ph2, csphase=csphase)
                np.testing.assert_allclose(lhs, D[:, m + n] @ basis, atol=1e-13)


# --- rotation of coefficients -----------------------------------------------------------


def _random_coefficients(L: int, real: bool) -> np.ndarray:
    size = (L + 1) ** 2
    if real:
        return RNG.normal(size=size)
    return RNG.normal(size=size) + 1j * RNG.normal(size=size)


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("normalization", ["orthonormal", "4pi", "schmidt", "unnormalized"])
def test_rotate_coefficients_values(real: bool, csphase: bool, normalization: str) -> None:
    L = 10 if normalization != "unnormalized" else 6
    a, b, g = 0.8, 2.3, -1.2
    c = _random_coefficients(L, real)
    rotated = rotate_coefficients(
        c, a, b, g, real=real, csphase=csphase, normalization=normalization
    )
    assert rotated.shape == c.shape
    assert rotated.dtype == (np.float64 if real else np.complex128)
    points = random_points(20)
    th, ph = angles_of(points)
    th2, ph2 = angles_of(points @ euler(a, b, g))
    kwargs = {"real": real, "csphase": csphase, "normalization": normalization}
    expected = synthesize(c, th2, ph2, **kwargs)
    actual = synthesize(rotated, th, ph, **kwargs)
    scale = np.max(np.abs(expected))
    np.testing.assert_allclose(actual, expected, atol=1e-12 * scale)


def test_rotate_coefficients_round_trip_and_norm() -> None:
    L = 15
    a, b, g = 1.1, 0.7, 2.5
    for real in (False, True):
        c = _random_coefficients(L, real)
        rotated = rotate_coefficients(c, a, b, g, real=real)
        back = rotate_coefficients(rotated, -g, -b, -a, real=real)
        np.testing.assert_allclose(back, c, atol=1e-12)
        # Rotations preserve the power of every degree.
        for n in range(L + 1):
            block = slice(n * n, (n + 1) ** 2)
            assert np.linalg.norm(rotated[block]) == pytest.approx(np.linalg.norm(c[block]))


def test_rotate_coefficients_complex_input_real_basis() -> None:
    c = _random_coefficients(4, False)
    rotated = rotate_coefficients(c, 0.3, 0.4, 0.5, real=True)
    assert rotated.dtype == np.complex128
    expected = rotate_coefficients(c.real, 0.3, 0.4, 0.5, real=True) + 1j * (
        rotate_coefficients(c.imag, 0.3, 0.4, 0.5, real=True)
    )
    np.testing.assert_allclose(rotated, expected, atol=1e-14)


def test_rotate_coefficients_dict_and_lmax() -> None:
    coeffs = {(2, 1): 1.0, (0, 0): 2.0, (3, -3): 0.5j}
    rotated = rotate_coefficients(coeffs, 0.2, 1.0, -0.3)
    assert set(rotated) == {(n, m) for n in (0, 2, 3) for m in range(-n, n + 1)}
    packed = np.zeros(16, dtype=complex)
    for (n, m), v in coeffs.items():
        packed[n * n + n + m] = v
    reference = rotate_coefficients(packed, 0.2, 1.0, -0.3)
    for (n, m), v in rotated.items():
        assert isinstance(v, complex)
        assert v == pytest.approx(reference[n * n + n + m], abs=1e-15)
    assert rotated[(0, 0)] == pytest.approx(2.0)

    real_rotated = rotate_coefficients({(1, 0): 1.0}, 0.0, 0.5, 0.0, real=True)
    assert all(isinstance(v, float) for v in real_rotated.values())

    truncated = rotate_coefficients(coeffs, 0.2, 1.0, -0.3, lmax=2)
    assert set(truncated) == {(n, m) for n in (0, 2) for m in range(-n, n + 1)}

    padded = rotate_coefficients(packed, 0.2, 1.0, -0.3, lmax=5)
    assert padded.shape == (36,)
    np.testing.assert_allclose(padded[:16], reference)
    assert not np.any(padded[16:])
    np.testing.assert_allclose(
        rotate_coefficients(packed, 0.2, 1.0, -0.3, lmax=1), reference[:4]
    )


def test_rotate_coefficients_trailing_axes() -> None:
    c = _random_coefficients(5, True).reshape(-1, 1) * np.array([1.0, -2.0, 3.0])
    rotated = rotate_coefficients(c, 0.5, 0.6, 0.7, real=True)
    assert rotated.shape == (36, 3)
    single = rotate_coefficients(c[:, 0], 0.5, 0.6, 0.7, real=True)
    np.testing.assert_allclose(rotated, single[:, None] * np.array([1.0, -2.0, 3.0]))


def test_rotate_coefficients_z_rotation() -> None:
    """A rotation about z multiplies c_nm by exp(-i m α) (exact reference)."""
    L = 6
    c = _random_coefficients(L, False)
    alpha = 0.9
    m = np.array([k for n in range(L + 1) for k in range(-n, n + 1)])
    np.testing.assert_allclose(
        rotate_coefficients(c, alpha, 0.0, 0.0), c * np.exp(-1j * m * alpha), atol=1e-14
    )
    np.testing.assert_allclose(
        rotate_coefficients(c, 0.4, 0.0, alpha - 0.4),
        c * np.exp(-1j * m * alpha),
        atol=1e-14,
    )


# --- validation -------------------------------------------------------------------------


def test_validation() -> None:
    with pytest.raises(ValueError):
        wigner_small_d(1, 2, 0, 0.1)
    with pytest.raises(ValueError):
        wigner_D(2, 0, -3, 0.1, 0.2, 0.3)
    with pytest.raises(ValueError):
        wigner_small_d_matrix(-1, 0.1)
    with pytest.raises(TypeError):
        wigner_small_d(1.0, 0, 0, 0.1)
    with pytest.raises(TypeError):
        wigner_small_d(1, 0, 0, 0.1, exact=1)
    with pytest.raises(TypeError):
        wigner_small_d(1, 0, 0, 1j)
    with pytest.raises(TypeError):
        wigner_D_matrix(1, 0.1, 0.2, 0.3, real="yes")
    with pytest.raises(TypeError):
        wigner_small_d_matrix(1, [0.1, 0.2], exact=True)
    with pytest.raises(ValueError):
        wigner_D(1, 0, 0, [0.1, 0.2], [0.1, 0.2, 0.3], 0.0)
    with pytest.raises(ValueError):
        rotate_coefficients([1.0, 2.0], 0.1, 0.2, 0.3)
    with pytest.raises(TypeError):
        rotate_coefficients([1.0, 0.0, 0.0, 0.0], [0.1, 0.2], 0.2, 0.3)
    with pytest.raises(TypeError):
        rotate_coefficients({(1, 0): "x"}, 0.1, 0.2, 0.3)
    with pytest.raises(ValueError):
        rotate_coefficients({(1, 2): 1.0}, 0.1, 0.2, 0.3)
    with pytest.raises(ValueError):
        rotate_coefficients({}, 0.1, 0.2, 0.3)
    with pytest.raises(ValueError):
        rotate_coefficients([1.0], 0.1, 0.2, 0.3, normalization="bad")
    with pytest.raises(ValueError):
        rotate_coefficients([1.0], 0.1, 0.2, 0.3, lmax=-1)


def test_D_matrix_array_angles() -> None:
    alphas = np.array([0.1, -1.2, 2.5])
    gammas = np.array([[0.3], [-0.7]])
    for real in (False, True):
        for csphase in (False, True):
            batch = wigner_D_matrix(3, alphas, 0.9, gammas, real=real, csphase=csphase)
            assert batch.shape == (2, 3, 7, 7)
            for i, j in np.ndindex(2, 3):
                single = wigner_D_matrix(
                    3, alphas[j], 0.9, gammas[i, 0], real=real, csphase=csphase
                )
                np.testing.assert_allclose(batch[i, j], single, atol=1e-15)
    values = wigner_D(2, 1, -2, alphas, 0.9, gammas)
    assert values.shape == (2, 3)
    assert values[1, 2] == pytest.approx(wigner_D(2, 1, -2, 2.5, 0.9, -0.7))


# --- regressions: eigensystem cache and static types -----------------------------------


def test_large_degree_eigensystem_cache(monkeypatch: pytest.MonkeyPatch) -> None:
    from polyharmonics import rotations

    rotations._jx_eigensystem_large.cache_clear()
    # Repeated single entries at a degree above 100 reuse one eigen-decomposition.
    first = rotations._jx_eigensystem(150)
    assert rotations._jx_eigensystem(150) is first
    assert not first[1].flags.writeable
    column = [wigner_small_d(150, m, 0, 0.3) for m in range(-150, 151)]
    assert rotations._jx_eigensystem_large.cache_info().currsize == 1
    # Independent references: the standard d_CS^j_{k0}(β) = sqrt((j-k)!/(j+k)!)
    # P_j^k(cos β) with mpmath's Ferrers function (which has the Condon-Shortley
    # phase) and d_CS_{-k,0} = (-1)^k d_CS_{k,0}; the library's d is (-1)^m d_CS.
    # Also d^j_{jj}(β) = cos^{2j}(β/2) in both conventions.
    with mpmath.workdps(30):
        for m in (-60, -37, 0, 5, 60):
            k = abs(m)
            d_cs = mpmath.sqrt(mpmath.factorial(150 - k) / mpmath.factorial(150 + k))
            d_cs *= mpmath.legenp(150, k, mpmath.cos(mpmath.mpf("0.3")), type=2)
            if m < 0:
                d_cs *= (-1) ** k
            ref = (-1) ** k * d_cs
            assert column[m + 150] == pytest.approx(float(ref), abs=1e-13)
    assert wigner_small_d(150, 150, 150, 0.3) == pytest.approx(math.cos(0.15) ** 300)
    # The large-degree cache stays bounded.
    for j in (101, 102, 103, 150):
        rotations._jx_eigensystem(j)
    info = rotations._jx_eigensystem_large.cache_info()
    assert info.currsize <= rotations._LARGE_CACHE_SIZE == info.maxsize
    # Degrees above the bound are not cached at all. The bound is read at call time, so
    # a lower one takes the same uncached branch without the eigen-decomposition at
    # degree 1001 (seconds) that the real bound would need.
    monkeypatch.setattr(rotations, "_LARGE_CACHE_MAX_DEGREE", 150)
    big = rotations._LARGE_CACHE_MAX_DEGREE + 1
    assert big > rotations._CACHE_MAX_DEGREE
    before = rotations._jx_eigensystem_large.cache_info()
    before_small = rotations._jx_eigensystem_cached.cache_info()
    assert wigner_small_d(big, big, big, 0.01) == pytest.approx(
        math.cos(0.005) ** (2 * big), rel=1e-12
    )
    after = rotations._jx_eigensystem_large.cache_info()
    after_small = rotations._jx_eigensystem_cached.cache_info()
    assert (after.misses, after.hits, after.currsize) == (
        before.misses,
        before.hits,
        before.currsize,
    )
    assert after_small == before_small


TYPING_SNIPPET = """
from typing import Any, assert_type

import numpy as np
from numpy.typing import NDArray
from sympy import Expr, Symbol

from polyharmonics.rotations import wigner_D_matrix, wigner_small_d_matrix

e: Expr = Symbol("b")
assert_type(wigner_small_d_matrix(1, e), Any)
assert_type(wigner_D_matrix(1, e, e, e), Any)
assert_type(wigner_D_matrix(1, e, 0, 0, real=True), Any)
m = wigner_small_d_matrix(1, e)
m.subs({e: 1})
assert_type(wigner_small_d_matrix(1, 0.3), NDArray[np.float64])
assert_type(wigner_small_d_matrix(1, [0.3, 0.4]), NDArray[np.float64])
assert_type(wigner_D_matrix(1, 0.1, 0.2, 0.3), NDArray[np.complex128])
assert_type(wigner_D_matrix(1, 0.1, 0.2, 0.3, real=True), NDArray[np.float64])
assert_type(wigner_D_matrix(1, [0.1], 0.2, 0.3), NDArray[np.complex128])
assert_type(wigner_D_matrix(1, [0.1], 0.2, 0.3, real=True), NDArray[np.float64])
"""


def test_matrix_overloads_give_any_for_sympy_angles(tmp_path, mypy_cache_dir) -> None:
    mypy_api = pytest.importorskip("mypy.api")
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    source = tmp_path / "typed_rotations.py"
    source.write_text(TYPING_SNIPPET, encoding="utf-8")
    stdout, stderr, status = mypy_api.run(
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
    assert status == 0, stdout + stderr
