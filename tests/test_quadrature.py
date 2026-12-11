"""Tests for the quadrature rules (``polyharmonics.quadrature``, A5 and B8).

The references are independent of the implementation: ``numpy.polynomial.legendre.
leggauss`` and ``scipy.special.roots_legendre``, mpmath (``findroot`` on
``mpmath.legendre`` and a multiprecision recurrence written here), the published
closed forms of the small Gauss-Legendre rules, exact integrals of monomials and of
spherical harmonics (evaluated with ``scipy.special.sph_harm_y`` where possible),
``scipy.integrate.lebedev_rule`` and the published numbers of points of the Lebedev
rules.
"""

import io
import math

import mpmath
import numpy as np
import pytest
import sympy

from polyharmonics.quadrature import (
    BenchmarkRow,
    OrthogonalityReport,
    QuadratureBenchmark,
    SphereQuadrature,
    check_orthogonality,
    gauss_legendre,
    gram_matrix,
    inner_product,
    lebedev_orders,
    quadrature_benchmark,
    sphere_grid,
    sphere_quadrature,
)

FOUR_PI = 4 * math.pi
# Published numbers of points of the Lebedev-Laikov rules of orders 3, 5, ..., 31.
LEBEDEV_POINTS = {
    3: 6, 5: 14, 7: 26, 9: 38, 11: 50, 13: 74, 15: 86, 17: 110, 19: 146, 21: 170,
    23: 194, 25: 230, 27: 266, 29: 302, 31: 350,
}  # fmt: skip


def scipy_y(n, m, theta, phi):
    """Library-convention ``Y_n^m`` from scipy: ``Y_lib = (-1)^m sph_harm_y``."""
    sp = pytest.importorskip("scipy.special")
    return (-1) ** (m % 2) * sp.sph_harm_y(n, m, theta, phi)


def scipy_harmonics(L, theta, phi):
    """All ``Y_n^m`` with ``n <= L`` (packed order) from scipy."""
    return np.array(
        [scipy_y(n, m, theta, phi) for n in range(L + 1) for m in range(-n, n + 1)]
    )


# --- Gauss-Legendre ---------------------------------------------------------------------


@pytest.mark.parametrize("n", list(range(1, 41)) + [64, 100])
def test_gauss_legendre_matches_leggauss(n):
    x, w = gauss_legendre(n)
    xr, wr = np.polynomial.legendre.leggauss(n)
    assert x.shape == w.shape == (n,)
    np.testing.assert_allclose(x, xr, rtol=0, atol=4e-16)
    # leggauss' own weights are only accurate to ~1e-13 (n = 24) or ~1e-12 (n = 100);
    # the accuracy of these ones is checked against mpmath below
    np.testing.assert_allclose(w, wr, rtol=1e-11)
    assert np.all(np.diff(x) > 0)
    np.testing.assert_array_equal(x, -x[::-1])  # exactly symmetric
    np.testing.assert_array_equal(w, w[::-1])
    if n % 2:
        assert x[n // 2] == 0.0


@pytest.mark.parametrize("n", [5, 50, 200, 1000, 3000])
def test_gauss_legendre_matches_scipy(n):
    sp = pytest.importorskip("scipy.special")
    x, w = gauss_legendre(n)
    xs, ws = sp.roots_legendre(n)
    np.testing.assert_allclose(x, xs, rtol=0, atol=1e-13)
    # roots_legendre loses accuracy in the weights for large n (~1e-8 at n = 1000)
    np.testing.assert_allclose(w, ws, rtol=1e-7)
    np.testing.assert_allclose(w.sum(), 2.0, rtol=1e-14)
    x2, w2 = gauss_legendre(n, method="scipy")
    np.testing.assert_array_equal(x2, xs)
    np.testing.assert_array_equal(w2, ws)


def test_gauss_legendre_against_mpmath_findroot():
    """Nodes within 1 ulp, weights within a few ulps of mpmath's Legendre zeros."""
    n = 64
    x, w = gauss_legendre(n)
    with mpmath.workdps(40):
        roots = [
            mpmath.findroot(lambda t: mpmath.legendre(n, t), float(v)) for v in x[n // 2 :]
        ]
        dp = [mpmath.diff(lambda t: mpmath.legendre(n, t), r) for r in roots]
        wref = [2 / ((1 - r**2) * d**2) for r, d in zip(roots, dp, strict=True)]
        xref = np.array([float(r) for r in roots])
        wref_f = np.array([float(v) for v in wref])
    assert np.max(np.abs(x[n // 2 :] - xref) / np.spacing(xref)) <= 1.0
    np.testing.assert_allclose(w[n // 2 :], wref_f, rtol=5e-15)


def _mp_legendre_pair(n, t):
    pm, pn = mpmath.mpf(1), t
    for k in range(2, n + 1):
        pm, pn = pn, ((2 * k - 1) * t * pn - (k - 1) * pm) / k
    return pn, pm


def test_gauss_legendre_large_n_ulp_accuracy():
    """n = 500 against a 30-digit Newton refinement written independently here.

    From a double within a few ulps, one Newton step already lands within 1e-20 of the
    root (quadratic convergence); the weights use P_n, P_{n-1} at that refined node
    (relative change ~1e-24 against three steps, far below the asserted 2e-14), and a
    second step refines the node (same nodes as three steps to 1e-30).
    """
    n = 500
    x, w = gauss_legendre(n)
    xr, wr = [], []
    with mpmath.workdps(30):
        for v in x[n // 2 :]:
            t = mpmath.mpf(float(v))
            pn, pm = _mp_legendre_pair(n, t)
            t -= pn * (1 - t * t) / (n * (pm - t * pn))
            pn, pm = _mp_legendre_pair(n, t)
            wr.append(float(2 * (1 - t * t) / (n * (pm - t * pn)) ** 2))
            t -= pn * (1 - t * t) / (n * (pm - t * pn))
            xr.append(float(t))
    xr_a, wr_a = np.array(xr), np.array(wr)
    assert np.max(np.abs(x[n // 2 :] - xr_a) / np.spacing(xr_a)) <= 2.0
    np.testing.assert_allclose(w[n // 2 :], wr_a, rtol=2e-14)


@pytest.mark.parametrize("n", [1000, 2000])
def test_gauss_legendre_central_nodes_relative_ulp(n):
    """Nodes near x = 0 are within 1 ulp *relative* (the plain recurrence gave 8 ulp).

    Regression: the recurrence evaluates P_n with an absolute error of about
    eps sqrt(n), which moved the most central nodes of n = 2000 by 8 ulp.
    """
    x, _ = gauss_legendre(n)
    central = x[n // 2 : n // 2 + 12]
    xr = []
    with mpmath.workdps(40):
        for v in central:
            t = mpmath.mpf(float(v))
            for _ in range(2):
                pn, pm = _mp_legendre_pair(n, t)
                t -= pn * (1 - t * t) / (n * (pm - t * pn))
            xr.append(float(t))
    xr_a = np.array(xr)
    assert np.max(np.abs(central - xr_a) / np.spacing(xr_a)) <= 1.0
    np.testing.assert_array_equal(x[: n // 2], -x[::-1][: n // 2])


def test_gauss_legendre_newton_converges_quickly(monkeypatch):
    """Regression: for n = 8000 the stopping test was never met (100 iterations).

    The relative correction of the node nearest the pole stalled at ~2 eps, above the
    old tolerance of 4 eps, so the loop ran 100 recurrences (about 18 s).
    """
    from polyharmonics import quadrature

    calls = []
    original = quadrature._legendre_u

    def counting(n, u):
        calls.append(n)
        return original(n, u)

    monkeypatch.setattr(quadrature, "_legendre_u", counting)
    quadrature._gl_newton.cache_clear()
    try:
        x, w = gauss_legendre(8000)
    finally:
        quadrature._gl_newton.cache_clear()
    assert len(calls) <= 12
    assert abs(math.fsum(w) - 2.0) < 1e-14
    # the node nearest the pole against an independent 30-digit Newton refinement
    with mpmath.workdps(30):
        t = mpmath.mpf(float(x[-1]))
        for _ in range(2):
            pn, pm = _mp_legendre_pair(8000, t)
            t -= pn * (1 - t * t) / (8000 * (pm - t * pn))
    assert abs(x[-1] - float(t)) <= np.spacing(1.0)


@pytest.mark.parametrize("n", [1, 2, 3, 6, 11, 20])
def test_gauss_legendre_exact_for_polynomials(n):
    x, w = gauss_legendre(n)
    for k in range(2 * n):
        exact = 2 / (k + 1) if k % 2 == 0 else 0.0
        assert abs(w @ x**k - exact) < 2e-15
    # and not beyond: ∫ x^(2n) is not integrated exactly (the error is tiny for large n)
    if n <= 6:
        assert abs(w @ x ** (2 * n) - 2 / (2 * n + 1)) > 1e-6


def test_gauss_legendre_exact_closed_forms():
    s = sympy.sqrt
    r = sympy.Rational
    expected = {
        1: ([0], [2]),
        2: ([-1 / s(3), 1 / s(3)], [1, 1]),
        3: ([-s(r(3, 5)), 0, s(r(3, 5))], [r(5, 9), r(8, 9), r(5, 9)]),
        4: (
            [
                -s(r(3, 7) + r(2, 7) * s(r(6, 5))),
                -s(r(3, 7) - r(2, 7) * s(r(6, 5))),
                s(r(3, 7) - r(2, 7) * s(r(6, 5))),
                s(r(3, 7) + r(2, 7) * s(r(6, 5))),
            ],
            [
                (18 - s(30)) / 36,
                (18 + s(30)) / 36,
                (18 + s(30)) / 36,
                (18 - s(30)) / 36,
            ],
        ),
        5: (
            [
                -s(5 + 2 * s(r(10, 7))) / 3,
                -s(5 - 2 * s(r(10, 7))) / 3,
                0,
                s(5 - 2 * s(r(10, 7))) / 3,
                s(5 + 2 * s(r(10, 7))) / 3,
            ],
            [
                (322 - 13 * s(70)) / 900,
                (322 + 13 * s(70)) / 900,
                r(128, 225),
                (322 + 13 * s(70)) / 900,
                (322 - 13 * s(70)) / 900,
            ],
        ),
    }
    for n, (xs, ws) in expected.items():
        nodes, weights = gauss_legendre(n, method="exact")
        assert len(nodes) == len(weights) == n
        for a, b in zip(nodes + weights, xs + ws, strict=True):
            assert isinstance(a, sympy.Expr)
            assert sympy.simplify(sympy.sqrtdenest(a - b)) == 0 or abs(
                sympy.N(a - b, 60)
            ) < sympy.Float("1e-55")
            assert not a.has(sympy.Float)


@pytest.mark.parametrize("n", [3, 4])
def test_gauss_legendre_exact_integrates_monomials_exactly(n):
    nodes, weights = gauss_legendre(n, method="exact")
    for k in range(2 * n):
        total = sympy.nsimplify(sum(w * x**k for x, w in zip(nodes, weights, strict=True)))
        assert sympy.simplify(total - (sympy.Rational(2, k + 1) if k % 2 == 0 else 0)) == 0


def test_gauss_legendre_exact_rootof_beyond_five():
    nodes, weights = gauss_legendre(7, method="exact")
    xr, wr = np.polynomial.legendre.leggauss(7)
    np.testing.assert_allclose([float(v.evalf(30)) for v in nodes], xr, atol=1e-15)
    np.testing.assert_allclose([float(v.evalf(30)) for v in weights], wr, rtol=1e-14)
    assert all(v.is_real for v in nodes)


@pytest.mark.parametrize("n", [1, 2, 7, 12])
def test_gauss_legendre_mpmath_dps(n):
    nodes, weights = gauss_legendre(n, dps=50)
    assert len(nodes) == len(weights) == n
    with mpmath.workdps(60):
        for a, wa in zip(nodes, weights, strict=True):
            ref = mpmath.findroot(lambda t: mpmath.legendre(n, t), a)
            d = mpmath.diff(lambda t: mpmath.legendre(n, t), ref)
            wref = 2 / ((1 - ref**2) * d**2)
            assert abs(a - ref) < mpmath.mpf(10) ** -48
            assert abs(wa - wref) < mpmath.mpf(10) ** -47
        assert abs(sum(weights) - 2) < mpmath.mpf(10) ** -47
        for a, b in zip(nodes, nodes[::-1], strict=True):
            assert a == -b


def test_gauss_legendre_validation():
    with pytest.raises(ValueError):
        gauss_legendre(0)
    with pytest.raises(TypeError):
        gauss_legendre(2.0)
    with pytest.raises(ValueError):
        gauss_legendre(3, method="golub")
    with pytest.raises(ValueError):
        gauss_legendre(3, method="exact", dps=20)
    with pytest.raises(ValueError):
        gauss_legendre(3, dps=0)
    x, _ = gauss_legendre(4)
    x[0] = 7.0  # the returned arrays are copies of the cached ones
    assert gauss_legendre(4)[0][0] != 7.0


# --- Lebedev ----------------------------------------------------------------------------


def test_lebedev_orders_and_point_counts():
    assert lebedev_orders(include_scipy=False) == tuple(LEBEDEV_POINTS)
    assert lebedev_orders()[-1] == 131
    for order, count in LEBEDEV_POINTS.items():
        rule = sphere_quadrature(order, rule="lebedev")
        assert rule.degree == order
        assert rule.size == count
        np.testing.assert_allclose(rule.weights.sum(), FOUR_PI, rtol=1e-14)
        np.testing.assert_allclose(np.linalg.norm(rule.xyz, axis=0), 1.0, rtol=1e-15)
        has_negative = bool(np.any(rule.weights < 0))
        assert has_negative == (order in (13, 25, 27))
    # the smallest order >= the requested degree
    assert sphere_quadrature(0, rule="lebedev").size == 6
    assert sphere_quadrature(18, rule="lebedev").degree == 19


@pytest.mark.parametrize("order", list(LEBEDEV_POINTS))
def test_lebedev_matches_scipy(order):
    si = pytest.importorskip("scipy.integrate")
    if not hasattr(si, "lebedev_rule"):
        pytest.skip("scipy.integrate.lebedev_rule needs SciPy >= 1.15")
    rule = sphere_quadrature(order, rule="lebedev")
    xyz = rule.xyz.T
    ref_xyz, ref_w = si.lebedev_rule(order)
    ref_xyz = ref_xyz.T
    key = np.lexsort(np.round(xyz, 12).T[::-1])
    ref_key = np.lexsort(np.round(ref_xyz, 12).T[::-1])
    np.testing.assert_allclose(xyz[key], ref_xyz[ref_key], atol=2e-16)
    np.testing.assert_allclose(rule.weights[key], ref_w[ref_key], rtol=1e-14, atol=1e-16)


def _sphere_monomial(a, b, c):
    """∫ x^a y^b z^c dΩ over the unit sphere (Folland 2001)."""
    if a % 2 or b % 2 or c % 2:
        return 0.0
    g = math.gamma
    return 2 * g((a + 1) / 2) * g((b + 1) / 2) * g((c + 1) / 2) / g((a + b + c + 3) / 2)


@pytest.mark.parametrize("order", list(LEBEDEV_POINTS))
def test_lebedev_integrates_monomials_exactly(order):
    """Exact for every monomial x^a y^b z^c with a + b + c <= order (no scipy needed)."""
    rule = sphere_quadrature(order, rule="lebedev")
    x, y, z = rule.xyz
    for a in range(order + 1):
        for b in range(order + 1 - a):
            for c in range(order + 1 - a - b):
                value = rule.weights @ (x**a * y**b * z**c)
                assert abs(value - _sphere_monomial(a, b, c)) < 2e-14
    # z^(order + 1) is not integrated exactly
    assert abs(rule.weights @ z ** (order + 1) - _sphere_monomial(0, 0, order + 1)) > 1e-12


@pytest.mark.parametrize("order", [3, 7, 11, 13, 19, 25, 27, 31])
def test_lebedev_integrates_harmonics_exactly(order):
    """∫ Y_n^m dΩ = sqrt(4π) δ_n0 for every n <= order (harmonics from scipy)."""
    theta, phi, w = sphere_quadrature(order, rule="lebedev")
    y = scipy_harmonics(order, theta, phi)
    integrals = y @ w
    expected = np.zeros(len(integrals), dtype=complex)
    expected[0] = math.sqrt(FOUR_PI)
    np.testing.assert_allclose(integrals, expected, atol=5e-14)
    # the first degree that is not exact
    y_next = np.array(
        [scipy_y(order + 1, m, theta, phi) for m in range(-order - 1, order + 2)]
    )
    assert np.max(np.abs(y_next @ w)) > 1e-6


def test_lebedev_high_orders_from_scipy():
    si = pytest.importorskip("scipy.integrate")
    if not hasattr(si, "lebedev_rule"):
        pytest.skip("scipy.integrate.lebedev_rule needs SciPy >= 1.15")
    rule = sphere_quadrature(40, rule="lebedev")
    assert (rule.degree, rule.size) == (41, 590)
    assert check_orthogonality(20, real=True, rule=rule).max_deviation < 1e-13
    with pytest.raises(ValueError):
        sphere_quadrature(132, rule="lebedev")


# --- grids and rules on the sphere ------------------------------------------------------


@pytest.mark.parametrize("kind", ["gl", "dh", "equiangular"])
@pytest.mark.parametrize("L", [0, 1, 4, 9])
def test_sphere_grid_products_exact(kind, L):
    grid = sphere_grid(L, kind=kind)
    assert isinstance(grid, SphereQuadrature)
    assert grid.degree == (2 * L + 1 if kind == "dh" else 2 * L)
    theta, phi, w = grid
    assert theta.shape == phi.shape == w.shape and theta.ndim == 2
    np.testing.assert_allclose(w.sum(), FOUR_PI, rtol=1e-14)
    assert np.all((theta >= 0) & (theta <= math.pi))
    assert np.all((phi >= 0) & (phi < 2 * math.pi))
    y = scipy_harmonics(L, theta.ravel(), phi.ravel())
    gram = (np.conj(y) * w.ravel()) @ y.T
    np.testing.assert_allclose(gram, np.eye((L + 1) ** 2), atol=2e-14)


def test_sphere_grid_shapes_and_nodes():
    assert sphere_grid(3).theta.shape == (4, 7)
    assert sphere_grid(3, kind="dh").theta.shape == (8, 8)
    assert sphere_grid(3, kind="equiangular").theta.shape == (7, 7)
    # Gauss-Legendre in cos θ, θ increasing from the north pole
    x, _ = np.polynomial.legendre.leggauss(4)
    np.testing.assert_allclose(np.cos(sphere_grid(3).theta[:, 0]), x[::-1], atol=1e-15)
    dh = sphere_grid(3, kind="dh")
    np.testing.assert_allclose(dh.theta[:, 0], np.pi * np.arange(8) / 8)
    assert dh.weights[0, 0] == 0.0  # the north pole has weight 0
    eq = sphere_grid(3, kind="equiangular")
    np.testing.assert_allclose(eq.theta[:, 0], np.pi * (np.arange(7) + 0.5) / 7)


@pytest.mark.parametrize("kind", ["gl", "dh", "equiangular"])
def test_sphere_grid_is_sharp(kind):
    """sphere_grid(L) does not integrate products of degree-(L + 1) harmonics."""
    L = 5
    grid = sphere_grid(L, kind=kind)
    report = check_orthogonality(L + 1, rule=grid)
    assert not report.passed and report.max_deviation > 1e-6


@pytest.mark.parametrize("kind", ["dh", "equiangular"])
def test_theta_weights_integrate_legendre_polynomials(kind):
    """The polar weights alone integrate P_k(cos θ) exactly for k < N_θ."""
    grid = sphere_grid(6, kind=kind)
    theta = grid.theta[:, 0]
    w = grid.weights.sum(axis=1) / (2 * math.pi)
    n_theta = theta.size
    for k in range(n_theta):
        pk = np.polynomial.legendre.legval(np.cos(theta), [0] * k + [1])
        assert abs(w @ pk - (2.0 if k == 0 else 0.0)) < 1e-14


@pytest.mark.parametrize("rule", ["gl", "dh", "equiangular", "lebedev"])
@pytest.mark.parametrize("degree", [0, 1, 2, 7, 12])
def test_sphere_quadrature_degree(rule, degree):
    quad = sphere_quadrature(degree, rule=rule)
    assert quad.rule == rule and quad.degree >= degree
    assert quad.theta.ndim == 1 and quad.theta.shape == quad.weights.shape
    np.testing.assert_allclose(quad.weights.sum(), FOUR_PI, rtol=1e-14)
    y = scipy_harmonics(degree, quad.theta, quad.phi)
    expected = np.zeros(len(y), dtype=complex)
    expected[0] = math.sqrt(FOUR_PI)
    np.testing.assert_allclose(y @ quad.weights, expected, atol=5e-14)


def test_sphere_quadrature_sizes_and_unpacking():
    assert sphere_quadrature(17).size == 9 * 18
    assert sphere_quadrature(18).size == 10 * 19
    assert sphere_quadrature(17, rule="dh").size == 18 * 18
    assert sphere_quadrature(17, rule="equiangular").size == 18 * 18
    theta, phi, w = sphere_quadrature(4)
    assert theta.size == phi.size == w.size == 15
    grid = sphere_grid(2)
    flat = grid.ravel()
    np.testing.assert_array_equal(flat.weights, grid.weights.ravel())
    assert flat.degree == grid.degree == 4


def test_fibonacci_rule():
    quad = sphere_quadrature(5, rule="fibonacci")
    assert quad.degree is None and quad.rule == "fibonacci"
    assert quad.size == 36
    np.testing.assert_allclose(quad.weights, FOUR_PI / 36)
    assert sphere_quadrature(0, rule="fibonacci", npoints=1000).size == 1000
    with pytest.raises(ValueError):
        sphere_quadrature(3, rule="gl", npoints=10)
    with pytest.raises(ValueError):
        sphere_quadrature(3, rule="fibonacci", npoints=0)


def test_fibonacci_converges():
    """∫ exp(cos θ) dΩ = 4π sinh(1) and the orthonormality of low-degree harmonics."""
    exact = FOUR_PI * math.sinh(1.0)
    errors = []
    gram_errors = []
    for npoints in (100, 1000, 10_000, 100_000):
        quad = sphere_quadrature(0, rule="fibonacci", npoints=npoints)
        errors.append(abs(quad.integrate(lambda t, p: np.exp(np.cos(t))) - exact))
        gram_errors.append(check_orthogonality(4, rule=quad).max_deviation)
    assert all(b < a / 5 for a, b in zip(errors, errors[1:], strict=False))
    assert all(b < a / 5 for a, b in zip(gram_errors, gram_errors[1:], strict=False))
    assert gram_errors[-1] < 1e-5


def test_montecarlo_rule():
    quad = sphere_quadrature(5, rule="montecarlo")
    assert quad.degree is None and quad.rule == "montecarlo" and quad.size == 36
    np.testing.assert_allclose(quad.weights, FOUR_PI / 36)
    again = sphere_quadrature(5, rule="montecarlo")
    np.testing.assert_array_equal(quad.theta, again.theta)  # reproducible
    other = sphere_quadrature(5, rule="montecarlo", seed=1)
    assert not np.array_equal(quad.theta, other.theta)
    # uniform on the sphere: ∫ exp(cos θ) dΩ = 4π sinh(1), error ~ N^(-1/2)
    big = sphere_quadrature(0, rule="montecarlo", npoints=200_000, seed=3)
    exact = FOUR_PI * math.sinh(1.0)
    assert abs(big.integrate(lambda t, p: np.exp(np.cos(t))) - exact) < 0.02
    assert abs(np.mean(np.cos(big.theta))) < 0.01 and abs(np.mean(big.phi) - np.pi) < 0.02


def test_sphere_quadrature_validation():
    with pytest.raises(ValueError):
        sphere_quadrature(-1)
    with pytest.raises(ValueError):
        sphere_quadrature(3, rule="simpson")
    with pytest.raises(TypeError):
        sphere_quadrature(3.0)
    with pytest.raises(ValueError):
        sphere_grid(2, kind="lebedev")
    with pytest.raises(ValueError):
        sphere_grid(-1)


# --- inner products and Gram matrices ---------------------------------------------------


def test_inner_product():
    # ∫ cos² θ dΩ = 4π/3
    cos_t = lambda t, p: np.cos(t)  # noqa: E731
    assert abs(inner_product(cos_t, cos_t, L=1) - FOUR_PI / 3) < 1e-14
    y11 = lambda t, p: scipy_y(1, 1, t, p)  # noqa: E731
    y21 = lambda t, p: scipy_y(2, 1, t, p)  # noqa: E731
    value = inner_product(y11, y11, L=1)
    assert isinstance(value, complex) and abs(value - 1) < 1e-14
    assert abs(inner_product(y11, y21, L=2)) < 1e-15
    # antilinear in the first argument
    iy11 = lambda t, p: 1j * scipy_y(1, 1, t, p)  # noqa: E731
    assert abs(inner_product(iy11, y11, L=1) - (-1j)) < 1e-14
    assert abs(inner_product(y11, iy11, L=1) - 1j) < 1e-14
    # with an explicit rule
    rule = sphere_quadrature(4, rule="lebedev")
    assert abs(inner_product(y21, y21, rule=rule) - 1) < 1e-14
    with pytest.raises(TypeError):
        inner_product(y11, y11)
    with pytest.raises(TypeError):
        inner_product(y11, y11, L=1, rule=rule)


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("rule", ["gl", "lebedev", "dh"])
def test_gram_matrix_identity(real, csphase, rule):
    L = 8
    g = gram_matrix(L, real=real, csphase=csphase, rule=rule)
    assert g.shape == ((L + 1) ** 2, (L + 1) ** 2)
    assert g.dtype == (np.float64 if real else np.complex128)
    np.testing.assert_allclose(g, np.eye((L + 1) ** 2), atol=1e-14)
    # Hermitian up to rounding: the entries are sums of ~100 products, and the BLAS
    # summation order (which can vary between runs and platforms) moves the last bits.
    np.testing.assert_allclose(g, np.conj(g.T), atol=1e-14)


def _analytic_norms(L, real, normalization):
    out = []
    for n in range(L + 1):
        for m in range(-n, n + 1):
            if normalization == "orthonormal":
                out.append(1.0)
            elif normalization == "4pi":
                out.append(FOUR_PI)
            elif normalization == "schmidt":
                out.append(FOUR_PI / (2 * n + 1))
            else:
                k = abs(m) if real else m
                ratio = math.factorial(n + k) / math.factorial(n - k)
                azimuth = math.pi if (real and m != 0) else 2 * math.pi
                out.append(azimuth * 2 / (2 * n + 1) * ratio)
    return np.array(out)


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("normalization", ["orthonormal", "4pi", "schmidt", "unnormalized"])
def test_gram_matrix_diagonal(real, normalization):
    L = 7
    g = gram_matrix(L, real=real, normalization=normalization)
    norms = _analytic_norms(L, real, normalization)
    scale = np.sqrt(np.outer(norms, norms))
    np.testing.assert_allclose(np.abs(g - np.diag(norms)) / scale, 0, atol=1e-14)


def test_gram_matrix_against_scipy_harmonics():
    """The library harmonics on the rule equal scipy's (phase-corrected) ones."""
    L = 6
    quad = sphere_quadrature(2 * L)
    y = scipy_harmonics(L, quad.theta, quad.phi)
    ref = (np.conj(y) * quad.weights) @ y.T
    np.testing.assert_allclose(gram_matrix(L, rule=quad), ref, atol=1e-14)


def test_check_orthogonality_report():
    report = check_orthogonality(6, rule="lebedev")
    assert isinstance(report, OrthogonalityReport)
    assert report.passed and bool(report)
    assert report.L == 6 and report.rule == "lebedev" and report.npoints == 74
    assert float(report) == report.max_deviation < 1e-13
    assert report.max_deviation == max(report.max_diagonal_error, report.max_offdiagonal)
    assert "passed" in str(report)
    for normalization in ("4pi", "schmidt", "unnormalized"):
        assert check_orthogonality(10, normalization=normalization, real=True).passed
    bad = check_orthogonality(6, rule="fibonacci")
    assert not bad and "FAILED" in str(bad)
    strict = check_orthogonality(6, rule="gl", tol=0.0)
    assert strict.tol == 0.0
    # unnormalized harmonics: relative errors stay small despite factorial norms
    assert check_orthogonality(30, normalization="unnormalized").max_deviation < 1e-12


@pytest.mark.parametrize("real", [False, True])
def test_unnormalized_overflow_raises(real):
    """Regression: L >= 86 unnormalized gave a bare OverflowError / inf entries."""
    from polyharmonics.quadrature import _expected_diagonal

    with pytest.raises(ValueError, match="overflows float64"):
        gram_matrix(86, real=real, normalization="unnormalized")
    with pytest.raises(ValueError, match="overflows float64"):
        check_orthogonality(100, real=real, normalization="unnormalized")
    # L = 85 is still allowed: its largest squared norm 4π/171 · 170! fits in float64
    diag = _expected_diagonal(85, real, "unnormalized")
    assert np.isfinite(diag).all()
    # (the real S_85^85 carries cos(85φ), whose azimuthal integral is π, not 2π)
    biggest = (2 if real else 4) * math.pi / 171 * float(math.factorial(170))
    assert math.isclose(float(diag.max()), biggest, rel_tol=1e-12)
    # other normalizations are not limited
    assert check_orthogonality(2, real=real, normalization="schmidt").passed


# --- benchmark --------------------------------------------------------------------------


def test_quadrature_benchmark(tmp_path):
    bench = quadrature_benchmark(8, rules=("gl", "lebedev", "dh", "fibonacci"))
    assert isinstance(bench, QuadratureBenchmark)
    assert len(bench) == 4 * 9
    groups = bench.by_rule()
    assert list(groups) == ["gl", "lebedev", "dh", "fibonacci"]
    for rule, rows in groups.items():
        assert [row.L for row in rows] == list(range(9))
        for row in rows:
            assert isinstance(row, BenchmarkRow)
            assert row.npoints == sphere_quadrature(2 * row.L, rule=rule).size
            if rule != "fibonacci":
                assert row.degree >= 2 * row.L
                assert row.max_error < 1e-13
            else:
                assert row.degree is None
    fib = [row.max_error for row in groups["fibonacci"]]
    assert fib[0] < 1e-14  # L = 0: one point with weight 4π
    assert all(err > 1e-6 for err in fib[1:])
    # Lebedev needs about two thirds of the points of the Gauss-Legendre rule
    assert groups["lebedev"][-1].npoints < groups["gl"][-1].npoints
    text = bench.to_csv(tmp_path / "bench.csv")
    assert (tmp_path / "bench.csv").read_text(encoding="utf-8") == text
    assert text.splitlines()[0] == "rule,L,degree,npoints,max_error"
    assert len(text.splitlines()) == 1 + len(bench)
    stream = io.StringIO()
    bench.to_csv(stream)
    assert stream.getvalue() == text
    assert "lebedev" in bench.table() and str(bench) == bench.table()
    assert bench.as_dicts()[0] == groups["gl"][0]._asdict()


def test_quadrature_benchmark_degrees_and_skips():
    bench = quadrature_benchmark(70, rules=("lebedev",), degrees=(3, 66))
    assert [row.L for row in bench] == [3]
    assert "lebedev" in bench.skipped
    with pytest.raises(ValueError):
        quadrature_benchmark(3, degrees=(4,))
    with pytest.raises(ValueError):
        quadrature_benchmark(3, rules=("simpson",))


def test_mpmath_precision_is_thread_safe():
    # Every change of mpmath's process-wide precision holds the same lock: concurrent
    # calls neither lose the requested digits nor leave mp.dps changed.
    import sys
    import threading

    degrees = range(12, 30)
    with mpmath.workdps(80):
        references = {n: gauss_legendre(n, dps=80)[0] for n in degrees}
    start_dps = mpmath.mp.dps
    results: dict[int, list] = {}
    errors: list[BaseException] = []

    def high():
        try:
            for n in degrees:
                results[n] = gauss_legendre(n, dps=80)[0]
        except BaseException as exc:  # pragma: no cover - reported below
            errors.append(exc)

    def low():
        try:
            for n in degrees:
                gauss_legendre(n, dps=15)
        except BaseException as exc:  # pragma: no cover - reported below
            errors.append(exc)

    interval = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    try:
        threads = [threading.Thread(target=high), threading.Thread(target=low)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
    finally:
        sys.setswitchinterval(interval)
    assert not errors
    assert mpmath.mp.dps == start_dps
    with mpmath.workdps(80):
        worst = max(
            abs(a - b)
            for n in degrees
            for a, b in zip(results[n], references[n], strict=True)
        )
    assert worst < mpmath.mpf(10) ** -75
