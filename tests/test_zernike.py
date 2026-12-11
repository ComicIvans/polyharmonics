"""Tests of the Zernike polynomials (polyharmonics.zernike_polynomials).

References: the published tables of Noll (1976, JOSA 66, 207) and of the OSA/ANSI
Z80.28 standard, the explicit factorial sum evaluated in mpmath with exact integer
coefficients and enough digits, scipy's Jacobi polynomials, and Gauss-Legendre
quadrature on the unit disk.
"""

from __future__ import annotations

import functools
import math

import mpmath as mp
import numpy as np
import pytest
from sympy import Integer, cos, expand, lambdify, pi, simplify, sin, sqrt

from polyharmonics.symbols import phi
from polyharmonics.zernike_polynomials import (
    X,
    Y,
    nm_to_noll,
    nm_to_osa,
    noll_to_nm,
    osa_to_nm,
    rho,
    zernike,
    zernike_basis,
    zernike_fit,
    zernike_indices,
    zernike_radial,
    zernike_series,
)

r = rho

# Radial polynomials typed out from the published tables (Born & Wolf, Table 9.1;
# Lakshminarayanan & Fleck 2011, Table 1).
RADIAL_TABLE = {
    (0, 0): Integer(1),
    (1, 1): r,
    (2, 0): 2 * r**2 - 1,
    (2, 2): r**2,
    (3, 1): 3 * r**3 - 2 * r,
    (3, 3): r**3,
    (4, 0): 6 * r**4 - 6 * r**2 + 1,
    (4, 2): 4 * r**4 - 3 * r**2,
    (4, 4): r**4,
    (5, 1): 10 * r**5 - 12 * r**3 + 3 * r,
    (5, 3): 5 * r**5 - 4 * r**3,
    (5, 5): r**5,
    (6, 0): 20 * r**6 - 30 * r**4 + 12 * r**2 - 1,
    (6, 2): 15 * r**6 - 20 * r**4 + 6 * r**2,
    (6, 4): 6 * r**6 - 5 * r**4,
}

# Noll (1976), Table 1: Z_1 .. Z_15 with his normalization.
NOLL_TABLE = {
    1: ((0, 0), Integer(1)),
    2: ((1, 1), 2 * r * cos(phi)),
    3: ((1, -1), 2 * r * sin(phi)),
    4: ((2, 0), sqrt(3) * (2 * r**2 - 1)),
    5: ((2, -2), sqrt(6) * r**2 * sin(2 * phi)),
    6: ((2, 2), sqrt(6) * r**2 * cos(2 * phi)),
    7: ((3, -1), sqrt(8) * (3 * r**3 - 2 * r) * sin(phi)),
    8: ((3, 1), sqrt(8) * (3 * r**3 - 2 * r) * cos(phi)),
    9: ((3, -3), sqrt(8) * r**3 * sin(3 * phi)),
    10: ((3, 3), sqrt(8) * r**3 * cos(3 * phi)),
    11: ((4, 0), sqrt(5) * (6 * r**4 - 6 * r**2 + 1)),
    12: ((4, 2), sqrt(10) * (4 * r**4 - 3 * r**2) * cos(2 * phi)),
    13: ((4, -2), sqrt(10) * (4 * r**4 - 3 * r**2) * sin(2 * phi)),
    14: ((4, 4), sqrt(10) * r**4 * cos(4 * phi)),
    15: ((4, -4), sqrt(10) * r**4 * sin(4 * phi)),
}

# OSA/ANSI Z80.28 single index j = 0 .. 14.
OSA_TABLE = [
    (0, 0),
    (1, -1),
    (1, 1),
    (2, -2),
    (2, 0),
    (2, 2),
    (3, -3),
    (3, -1),
    (3, 1),
    (3, 3),
    (4, -4),
    (4, -2),
    (4, 0),
    (4, 2),
    (4, 4),
]


@functools.cache
def radial_coefficients(n: int, m: int) -> tuple[int, ...]:
    """Exact integers ``(-1)^s (n-s)! / (s! ((n+m)/2-s)! ((n-m)/2-s)!)``, s = 0..k.

    Written as ``C(n-s, s) C(n-2s, k-s)`` (the same integer, since
    ``(n+m)/2 - s + k - s = n - 2s``), and cached: computed once per ``(n, m)`` instead
    of once per point.
    """
    k = (n - m) // 2
    return tuple(
        (-1) ** s * math.comb(n - s, s) * math.comb(n - 2 * s, k - s) for s in range(k + 1)
    )


def mp_radial(n: int, m: int, x: float) -> float:
    """``R_n^m(x)`` from the factorial sum in mpmath (exact coefficients)."""
    m = abs(m)
    if m > n or (n - m) % 2:
        return 0.0
    with mp.workdps(30 + int(0.45 * n)):  # sum |terms| ~ (1+sqrt2)^n
        xm = mp.mpf(x)
        total = mp.mpf(0)
        for s, c in enumerate(radial_coefficients(n, m)):
            total += c * xm ** (n - 2 * s)
        return float(total)


# ---------------------------------------------------------------------------------------
# Radial polynomial.


@pytest.mark.parametrize("nm", sorted(RADIAL_TABLE))
@pytest.mark.parametrize("method", ["jacobi", "exp"])
def test_radial_table(nm, method):
    n, m = nm
    assert expand(zernike_radial(n, m, method=method) - RADIAL_TABLE[nm]) == 0
    assert expand(zernike_radial(n, -m, method=method) - RADIAL_TABLE[nm]) == 0


@pytest.mark.parametrize("n,m", [(3, 0), (4, 1), (2, 3), (5, -2), (0, 1)])
def test_radial_zero(n, m):
    assert zernike_radial(n, m) == 0
    assert zernike_radial(n, m, 0.3) == 0.0
    np.testing.assert_array_equal(zernike_radial(n, m, [0.1, 0.9]), [0.0, 0.0])
    assert zernike(n, m) == 0
    assert zernike(n, m, 0.3, 0.2) == 0.0


def test_radial_symbolic_methods_agree():
    for n in range(0, 21):
        for m in range(n % 2, n + 1, 2):
            assert expand(zernike_radial(n, m) - zernike_radial(n, m, method="exp")) == 0


def test_radial_numeric_vs_symbolic():
    pts = np.linspace(-1.2, 1.2, 41)
    for n in range(0, 16):
        for m in range(n % 2, n + 1, 2):
            f = lambdify(rho, zernike_radial(n, m, method="exp"), "numpy")
            expected = np.broadcast_to(f(pts), pts.shape)
            for method in ("jacobi", "exp"):
                values = zernike_radial(n, m, pts, method=method)
                np.testing.assert_allclose(values, expected, rtol=1e-12, atol=1e-11)


def test_radial_scipy_jacobi():
    special = pytest.importorskip("scipy.special")
    pts = np.linspace(0, 1, 101)
    for n, m in [(10, 0), (25, 3), (60, 20), (101, 1), (200, 50)]:
        k = (n - m) // 2
        expected = (-1) ** k * pts**m * special.eval_jacobi(k, m, 0, 1 - 2 * pts**2)
        np.testing.assert_allclose(zernike_radial(n, m, pts), expected, atol=1e-10)


def test_radial_value_at_one_and_diagonal():
    for n in range(0, 60):
        for m in range(n % 2, n + 1, 2):
            assert zernike_radial(n, m, 1.0) == pytest.approx(1.0, rel=1e-12, abs=0)
    pts = np.linspace(-1.5, 1.5, 31)
    for n in (0, 1, 2, 7, 30, 100):
        np.testing.assert_allclose(zernike_radial(n, n, pts), pts**n, rtol=1e-13)
        assert expand(zernike_radial(n, n) - rho**n) == 0


def test_radial_parity_and_outside():
    pts = np.array([0.2, 0.6, 1.0, 1.3, 2.0])
    for n, m in [(4, 0), (5, 1), (6, 2), (7, 3)]:
        pos = zernike_radial(n, m, pts)
        neg = zernike_radial(n, m, -pts)
        np.testing.assert_allclose(neg, (-1) ** m * pos, rtol=1e-13)
        expected = [mp_radial(n, m, v) for v in pts]
        np.testing.assert_allclose(pos, expected, rtol=1e-12)


def test_radial_scalar_and_shape():
    assert isinstance(zernike_radial(4, 2, 0.5), float)
    assert zernike_radial(4, 2, 0.5) == pytest.approx(4 / 16 - 3 / 4)
    assert zernike_radial(4, 2, np.zeros((2, 3))).shape == (2, 3)
    assert zernike_radial(0, 0, 0.0) == 1.0
    assert zernike_radial(2, 0, 0.0) == -1.0


@pytest.mark.parametrize("n,m", [(500, 0), (500, 100), (1000, 2), (1001, 999), (2000, 600)])
def test_radial_large_degree(n, m):
    pts = np.array([0.0, 1e-3, 0.1, 0.5, 0.7071, 0.9, 0.99, 0.999, 1.0])
    values = zernike_radial(n, m, pts)
    expected = np.array([mp_radial(n, m, v) for v in pts])
    # Conditioning: |ρ R'(ρ)| eps grows like n^2 eps near ρ = 1.
    np.testing.assert_allclose(values, expected, rtol=0, atol=n * n * 1e-16 + 1e-14)
    assert values[-1] == pytest.approx(1.0, rel=1e-12)
    dense = zernike_radial(n, m, np.linspace(0, 1, 2001))
    assert np.all(np.isfinite(dense)) and np.max(np.abs(dense)) <= 1 + 1e-12


def test_radial_power_underflow():
    # ρ^m underflows float64 while R_n^m(ρ) does not.
    n, m = 3000, 1100
    pts = np.array([0.5, 0.6, 0.8])
    assert 0.5**m == 0.0
    values = zernike_radial(n, m, pts)
    expected = np.array([mp_radial(n, m, v) for v in pts])
    assert np.all(np.abs(expected) > 1e-6)
    np.testing.assert_allclose(values, expected, rtol=1e-9)


def mp_radial_hyp(n: int, m: int, x: float) -> float:
    """``R_n^m(x) = (-1)^k x^m C(k+m, k) 2F1(-k, k+m+1; m+1; x^2)`` (DLMF 18.5.7) in mpmath.

    The argument ``x^2`` is formed exactly from the float ``x``.
    """
    k = (n - m) // 2
    with mp.workdps(60):
        xm = mp.mpf(x)
        value = mp.hyp2f1(-k, k + m + 1, m + 1, xm**2)
        return float((-1) ** k * xm**m * math.comb(k + m, k) * value)


@pytest.mark.parametrize("n,m", [(5000, 0), (5001, 3), (20000, 0)])
def test_radial_large_degree_near_center(n, m):
    # Regression: forming 1 - 2ρ^2 in float64 cost absolute errors ~ n^2 eps / 8 near
    # ρ = 0, although R is well conditioned there (R ≈ ±(1 - k(k+m+1)ρ^2) ρ^m).
    pts = np.array([1e-8, 1e-5, 1e-3, 0.1, 0.3, 0.49, np.nextafter(0.5, 0), 0.5, 0.51])
    values = zernike_radial(n, m, pts)
    expected = np.array([mp_radial_hyp(n, m, v) for v in pts])
    np.testing.assert_allclose(values, expected, rtol=0, atol=1e-13)
    # Negative radii (R_n^m(-ρ) = (-1)^m R_n^m(ρ)) and a scalar take the same path.
    np.testing.assert_allclose(
        zernike_radial(n, m, -pts[:3]), (-1) ** m * expected[:3], rtol=0, atol=1e-13
    )
    assert zernike_radial(n, m, 1e-8) == pytest.approx(expected[0], abs=1e-13)


def test_exp_method_overflow():
    with pytest.raises(ValueError, match="method='jacobi'"):
        zernike_radial(1200, 0, 0.5, method="exp")


# ---------------------------------------------------------------------------------------
# Zernike polynomials.


@pytest.mark.parametrize("j", sorted(NOLL_TABLE))
def test_noll_table(j):
    (n, m), expr = NOLL_TABLE[j]
    assert noll_to_nm(j) == (n, m)
    assert nm_to_noll(n, m) == j
    assert simplify(zernike(n, m, normalization="noll") - expr) == 0
    assert simplify(zernike(n, m, normalization="orthonormal") - expr / sqrt(pi)) == 0
    standard = zernike(n, m)
    trig = Integer(1) if m == 0 else (cos(m * phi) if m > 0 else sin(-m * phi))
    assert simplify(standard - RADIAL_TABLE[n, abs(m)] * trig) == 0


def test_numeric_vs_symbolic():
    rng = np.random.default_rng(1)
    rr = rng.uniform(0, 1, 50)
    pp = rng.uniform(-np.pi, np.pi, 50)
    for n in range(0, 9):
        for m in range(-n, n + 1, 2):
            for norm in ("standard", "noll", "orthonormal"):
                f = lambdify((rho, phi), zernike(n, m, normalization=norm), "numpy")
                expected = np.broadcast_to(f(rr, pp), rr.shape)
                values = zernike(n, m, rr, pp, normalization=norm)
                np.testing.assert_allclose(values, expected, rtol=1e-12, atol=1e-14)


def _disk_quadrature(order: int, n_phi: int):
    """Gauss-Legendre in t = ρ^2 (ρ dρ = dt/2) times uniform φ: exact for polynomials."""
    t, w = np.polynomial.legendre.leggauss(order)
    t, w = (t + 1) / 2, w / 2
    ph = 2 * np.pi * np.arange(n_phi) / n_phi
    rr, pp = np.meshgrid(np.sqrt(t), ph, indexing="ij")
    weights = np.outer(w / 2, np.full(n_phi, 2 * np.pi / n_phi))
    return rr, pp, weights


@pytest.mark.parametrize("norm,area", [("orthonormal", 1.0), ("noll", np.pi)])
def test_orthogonality(norm, area):
    n_max = 12
    rr, pp, weights = _disk_quadrature(n_max + 2, 2 * n_max + 3)
    pairs = zernike_indices(n_max)
    values = np.stack([zernike(n, m, rr, pp, normalization=norm) for n, m in pairs])
    gram = np.einsum("iab,jab,ab->ij", values, values, weights) / area
    np.testing.assert_allclose(gram, np.eye(len(pairs)), atol=1e-12)


def test_standard_norm_squared():
    # ∫ Z_n^m^2 dA = (1 + δ_m0) π / (2 (n + 1)) for the standard normalization.
    rr, pp, weights = _disk_quadrature(12, 23)
    for n, m in zernike_indices(10):
        value = np.sum(zernike(n, m, rr, pp) ** 2 * weights)
        expected = (1 + (m == 0)) * np.pi / (2 * (n + 1))
        assert value == pytest.approx(expected, rel=1e-12)


def test_zernike_broadcast_and_scalar():
    assert isinstance(zernike(2, 2, 1.0, 0.0), float)
    assert zernike(2, 2, 1.0, 0.0) == 1.0
    assert zernike(2, -2, 1.0, np.pi / 4) == pytest.approx(1.0)
    out = zernike(3, 1, np.linspace(0, 1, 4)[:, None], np.linspace(0, 1, 5))
    assert out.shape == (4, 5)
    expected = 3 * np.linspace(0, 1, 4)[:, None] ** 3 - 2 * np.linspace(0, 1, 4)[:, None]
    np.testing.assert_allclose(out, expected * np.cos(np.linspace(0, 1, 5)), atol=1e-15)


def test_zernike_errors():
    with pytest.raises(TypeError):
        zernike(2, 0, 0.5)
    with pytest.raises(TypeError):
        zernike(2, 0, phi=0.5)
    with pytest.raises(ValueError):
        zernike(2, 0, normalization="ansi")
    with pytest.raises(ValueError):
        zernike_radial(2, 0, method="q")
    with pytest.raises(TypeError):
        zernike(2.0, 0)
    with pytest.raises(TypeError):
        zernike_radial(2, True)
    with pytest.raises(ValueError):
        zernike_radial(-1, 0)
    with pytest.raises(TypeError):
        zernike_radial(2, 0, "0.5")


# ---------------------------------------------------------------------------------------
# Single indices.


def _noll_enumeration(n_max: int) -> list[tuple[int, int]]:
    """Noll's rule written as a loop: by degree, |m| ascending, j even <-> cosine."""
    out: list[tuple[int, int]] = []
    for n in range(n_max + 1):
        for a in range(n % 2, n + 1, 2):
            if a == 0:
                out.append((n, 0))
                continue
            for _ in range(2):
                j = len(out) + 1
                out.append((n, a if j % 2 == 0 else -a))
    return out


def test_noll_round_trip():
    table = _noll_enumeration(140)  # ~10^4 indices
    for j, nm in enumerate(table, start=1):
        assert noll_to_nm(j) == nm
        assert nm_to_noll(*nm) == j
    assert zernike_indices(140, index="noll") == table


def test_osa_table_and_round_trip():
    assert [osa_to_nm(j) for j in range(15)] == OSA_TABLE
    assert [nm_to_osa(n, m) for n, m in OSA_TABLE] == list(range(15))
    j = 0
    for n in range(150):
        for m in range(-n, n + 1, 2):
            assert nm_to_osa(n, m) == j
            assert osa_to_nm(j) == (n, m)
            j += 1
    assert zernike_indices(4) == OSA_TABLE
    big = 10**30
    assert nm_to_osa(*osa_to_nm(big)) == big
    assert nm_to_noll(*noll_to_nm(big)) == big


def test_index_errors():
    with pytest.raises(ValueError):
        noll_to_nm(0)
    with pytest.raises(ValueError):
        osa_to_nm(-1)
    with pytest.raises(TypeError):
        noll_to_nm(2.0)
    with pytest.raises(TypeError):
        osa_to_nm(True)
    with pytest.raises(ValueError):
        nm_to_noll(3, 0)
    with pytest.raises(ValueError):
        nm_to_osa(2, 4)
    with pytest.raises(ValueError):
        zernike_indices(-1)
    with pytest.raises(ValueError):
        zernike_indices(3, index="fringe")


# ---------------------------------------------------------------------------------------
# Basis, series and fit.


@pytest.mark.parametrize("index", ["osa", "noll"])
@pytest.mark.parametrize("norm", ["standard", "noll", "orthonormal"])
def test_fit_recovers_coefficients(index, norm):
    rng = np.random.default_rng(7)
    n_max = 6
    count = (n_max + 1) * (n_max + 2) // 2
    coefficients = rng.normal(size=count)
    rr = np.sqrt(rng.uniform(0, 1, 400))
    pp = rng.uniform(0, 2 * np.pi, 400)
    values = zernike_series(coefficients, rr, pp, normalization=norm, index=index)
    # Independent synthesis term by term.
    pairs = zernike_indices(n_max, index=index)
    direct = sum(
        c * zernike(n, m, rr, pp, normalization=norm)
        for c, (n, m) in zip(coefficients, pairs, strict=True)
    )
    np.testing.assert_allclose(values, direct, atol=1e-12)
    values[:20] = np.nan  # masked samples are ignored
    fitted = zernike_fit(values, rr, pp, n_max, normalization=norm, index=index)
    np.testing.assert_allclose(fitted, coefficients, atol=1e-10)


def test_basis_shape_and_values():
    rr = np.linspace(0, 1, 6).reshape(2, 3)
    basis = zernike_basis(3, rr, 0.4, index="noll")
    assert basis.shape == (2, 3, 10)
    for i, (n, m) in enumerate(zernike_indices(3, index="noll")):
        np.testing.assert_allclose(basis[..., i], zernike(n, m, rr, 0.4), atol=1e-15)
    assert isinstance(zernike_series([1.0], 0.3, 0.1), float)


def test_series_and_fit_errors():
    with pytest.raises(ValueError):
        zernike_series([1.0, 2.0], 0.5, 0.0)
    # Regression: an empty array reported "n_max ... got -1".
    with pytest.raises(ValueError, match="number of coefficients"):
        zernike_series([], 0.5, 0.0)
    with pytest.raises(ValueError):
        zernike_series([[1.0]], 0.5, 0.0)
    with pytest.raises(ValueError):
        zernike_fit([np.nan], [0.5], [0.0], 1)
    with pytest.raises(ValueError):
        zernike_fit([1.0], [0.5], [0.0], -1)


# ---------------------------------------------------------------------------------------
# Cartesian form.

# Typed out from the published Cartesian tables (Lakshminarayanan & Fleck 2011, Table 2;
# Wyant & Creath 1992), standard normalization.
CARTESIAN_TABLE = {
    (0, 0): Integer(1),
    (1, 1): X,
    (1, -1): Y,
    (2, -2): 2 * X * Y,
    (2, 0): 2 * X**2 + 2 * Y**2 - 1,
    (2, 2): X**2 - Y**2,
    (3, -3): 3 * X**2 * Y - Y**3,
    (3, -1): (3 * (X**2 + Y**2) - 2) * Y,
    (3, 1): (3 * (X**2 + Y**2) - 2) * X,
    (3, 3): X**3 - 3 * X * Y**2,
    (4, 0): 6 * (X**2 + Y**2) ** 2 - 6 * (X**2 + Y**2) + 1,
    (4, 2): (4 * (X**2 + Y**2) - 3) * (X**2 - Y**2),
    (4, -4): 4 * X**3 * Y - 4 * X * Y**3,
}


@pytest.mark.parametrize("nm", sorted(CARTESIAN_TABLE))
def test_cartesian_table(nm):
    n, m = nm
    assert expand(zernike(n, m, cartesian=True) - CARTESIAN_TABLE[nm]) == 0


@pytest.mark.parametrize("norm", ["standard", "noll", "orthonormal"])
def test_cartesian_matches_polar(norm):
    from sympy import Symbol

    s = Symbol("s", positive=True)
    for n in range(9):
        for m in range(-n, n + 1, 2):
            cart = zernike(n, m, normalization=norm, cartesian=True)
            assert cart.free_symbols <= {X, Y}
            polar = zernike(n, m, normalization=norm).subs(rho, s)
            back = cart.subs({X: s * cos(phi), Y: s * sin(phi)}, simultaneous=True)
            # Compare at a few angles (exact trigonometric values).
            for angle in (0, pi / 6, pi / 4, 2 * pi / 3):
                diff = expand((back - polar).subs(phi, angle))
                assert simplify(diff) == 0, (n, m, norm, angle)
    assert zernike(3, 0, cartesian=True) == 0
    from polyharmonics import harmonic_polynomials

    assert X == harmonic_polynomials.X and Y == harmonic_polynomials.Y
    assert zernike(5, -1, normalization="noll", cartesian=True).is_polynomial(X, Y)


def test_cartesian_numeric():
    rng = np.random.default_rng(7)
    xs, ys = rng.uniform(-0.8, 0.8, (2, 40))
    for n, m in [(0, 0), (2, 2), (3, -1), (5, -3), (6, 0), (7, 5), (8, -8)]:
        for norm in ("standard", "noll", "orthonormal"):
            f = lambdify((X, Y), zernike(n, m, normalization=norm, cartesian=True))
            expected = np.broadcast_to(np.asarray(f(xs, ys), dtype=float), xs.shape)
            values = zernike(n, m, xs, ys, normalization=norm, cartesian=True)
            np.testing.assert_allclose(values, expected, rtol=1e-12, atol=1e-13)
    # Center, broadcasting and scalars.
    assert zernike(2, 0, 0.0, 0.0, cartesian=True) == -1.0
    assert zernike(1, 1, 0.0, 0.0, cartesian=True) == 0.0
    value = zernike(2, 2, 0.6, 0.8, cartesian=True)
    assert isinstance(value, float) and value == pytest.approx(0.36 - 0.64, abs=1e-15)
    grid = zernike(
        2, -2, np.linspace(-1, 1, 3)[:, None], np.linspace(-1, 1, 4), cartesian=True
    )
    assert grid.shape == (3, 4)
    with pytest.raises(TypeError):
        zernike(2, 0, 0.5, cartesian=True)
