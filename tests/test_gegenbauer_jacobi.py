"""Tests for the Gegenbauer and Jacobi polynomials and the Jacobi forms of Legendre.

References are independent of the implementation: ``sympy.gegenbauer``,
``sympy.jacobi``, ``sympy.chebyshevt``/``chebyshevu``, ``mpmath.gegenbauer``/``jacobi``,
``scipy.special.eval_gegenbauer``/``eval_jacobi``/``roots_*``, exact integrals with
sympy, and the library's own Legendre functions (an independent implementation).
"""

import numpy as np
import pytest
import sympy
from mpmath import mp
from sympy import Rational, Symbol, cos, expand, integrate, simplify, sqrt

from polyharmonics import associated_legendre, legendre
from polyharmonics.gegenbauer_polynomials import (
    gegenbauer,
    gegenbauer_norm_squared,
    gegenbauer_roots,
    gegenbauer_weight,
)
from polyharmonics.jacobi_polynomials import (
    associated_legendre_jacobi,
    jacobi,
    jacobi_norm_squared,
    jacobi_roots,
    jacobi_weight,
    legendre_rodrigues,
    needs_explicit_sum,
)
from polyharmonics.symbols import th, x

sp = pytest.importorskip("scipy.special")

RNG = np.random.default_rng(20261209)
X_GRID = np.concatenate([np.linspace(-1, 1, 101), RNG.uniform(-1, 1, 32)])
LAMBDAS = [
    Rational(1, 2),
    1,
    Rational(3, 2),
    Rational(1, 3),
    Rational(-1, 3),
    2,
    Rational(7, 2),
    0,
    -1,
    Rational(-3, 2),
]
JACOBI_PARAMS = [
    (0, 0),
    (1, 0),
    (Rational(1, 2), Rational(-1, 2)),
    (Rational(-1, 2), Rational(-1, 2)),
    (2, 3),
    (Rational(-2, 3), Rational(5, 4)),
    (Rational(-1, 3), Rational(-2, 3)),  # α + β = -1
    (-1, -1),  # degenerate for the recurrence of sympy
    (Rational(-5, 2), Rational(1, 2)),  # α + β = -2
    (Rational(7, 3), 4),
]


def jacobi_binomial(n, alpha, beta):
    """``P_n^(α,β)`` from the binomial sum DLMF 18.5.7 (generalized binomials)."""
    return sum(
        sympy.binomial(n + alpha, n - s)
        * sympy.binomial(n + beta, s)
        * ((x - 1) / 2) ** s
        * ((x + 1) / 2) ** (n - s)
        for s in range(n + 1)
    )


def close(a, b, rtol=1e-12):
    """Relative error with respect to the size of the reference values."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    scale = max(float(np.max(np.abs(b))), 1e-300)
    return float(np.max(np.abs(a - b))) <= rtol * scale


# ---------------------------------------------------------------------------------------
# Symbolic Gegenbauer.


@pytest.mark.parametrize("lam", LAMBDAS)
def test_gegenbauer_symbolic_vs_sympy(lam):
    # sympy returns 0 for every n when λ is a negative integer, which contradicts the
    # generating function (checked below): skip those.
    if not (sympy.Integer(lam) == lam and lam < 0):
        for n in range(9):
            assert expand(gegenbauer(n, lam) - sympy.gegenbauer(n, lam, x)) == 0
    # Generating function (1 - 2xt + t^2)^(-λ) = Σ C_n^λ(x) t^n.
    t = Symbol("t")
    series = sympy.series((1 - 2 * x * t + t**2) ** (-lam), t, 0, 7).removeO()
    for n in range(7):
        assert expand(series.coeff(t, n) - gegenbauer(n, lam)) == 0


def test_gegenbauer_symbolic_parameter():
    a = Symbol("a")
    for n in range(7):
        assert expand(gegenbauer(n, a) - sympy.gegenbauer(n, a, x)) == 0


def test_gegenbauer_half_is_legendre_exactly():
    for n in range(16):
        assert gegenbauer(n, Rational(1, 2)) == legendre(n)


def test_gegenbauer_special_cases():
    for n in range(10):
        assert expand(gegenbauer(n, 1) - sympy.chebyshevu(n, x)) == 0
    assert gegenbauer(0, 0) == 1
    assert all(gegenbauer(n, 0) == 0 for n in range(1, 6))
    # Generating function (1 - 2xt + t^2)^(-λ) with λ = 3/2.
    t = Symbol("t")
    series = sympy.series((1 - 2 * x * t + t**2) ** Rational(-3, 2), t, 0, 7).removeO()
    for n in range(7):
        assert expand(series.coeff(t, n) - gegenbauer(n, Rational(3, 2))) == 0


def test_float_parameter_is_read_as_decimal():
    assert gegenbauer(3, 0.1) == gegenbauer(3, Rational(1, 10))
    assert gegenbauer(3, "0.1") == gegenbauer(3, Rational(1, 10))
    assert gegenbauer(3, sympy.Float(0.1)) == gegenbauer(3, Rational(1, 10))
    assert jacobi(2, 0.25, "1/3") == jacobi(2, Rational(1, 4), Rational(1, 3))
    from decimal import Decimal
    from fractions import Fraction

    assert gegenbauer(2, Fraction(1, 3)) == gegenbauer(2, Rational(1, 3))
    assert jacobi(2, Decimal("0.5"), np.int64(2)) == jacobi(2, Rational(1, 2), 2)


# ---------------------------------------------------------------------------------------
# Symbolic Jacobi.


@pytest.mark.parametrize("alpha, beta", JACOBI_PARAMS)
def test_jacobi_symbolic(alpha, beta):
    for n in range(8):
        pol = jacobi(n, alpha, beta)
        assert expand(pol - jacobi_binomial(n, alpha, beta)) == 0
        # sympy's recurrence breaks down for some parameters (ZeroDivisionError, nan
        # or non-polynomial results): compare only where it returns a polynomial.
        try:
            reference = sympy.jacobi(n, alpha, beta, x)
            ok = reference.is_polynomial(x) and not reference.has(sympy.nan)
        except ZeroDivisionError:
            ok = False
        if ok:
            assert expand(pol - reference) == 0
        # mpmath (hypergeometric representation) at rational points, where finite.
        with mp.workdps(40):
            for value in (Rational(-7, 9), Rational(1, 3), Rational(5, 4)):
                expected = mp.jacobi(n, mp.mpf(alpha), mp.mpf(beta), mp.mpf(value))
                if not mp.isfinite(expected):
                    continue
                got = pol.subs(x, value)
                assert abs(mp.mpf(got) - expected) <= mp.mpf(10) ** -30 * (
                    1 + abs(expected)
                )


def test_jacobi_symbolic_parameters():
    a, b = Symbol("a"), Symbol("b")
    for n in range(6):
        assert expand(jacobi(n, a, b) - sympy.jacobi(n, a, b, x)) == 0


def test_jacobi_legendre_and_gegenbauer_relations():
    for n in range(14):
        assert jacobi(n, 0, 0) == legendre(n)
    for lam in (Rational(1, 3), 1, Rational(5, 2), Rational(-1, 4)):
        alpha = lam - Rational(1, 2)
        for n in range(8):
            factor = sympy.rf(2 * lam, n) / sympy.rf(lam + Rational(1, 2), n)
            assert expand(gegenbauer(n, lam) - factor * jacobi(n, alpha, alpha)) == 0


def test_legendre_rodrigues_matches_legendre_exactly():
    for n in range(16):
        assert legendre_rodrigues(n) == legendre(n)
    for n in range(8):
        assert legendre_rodrigues(n, polar=True) == legendre(n, polar=True)
        # Independent Rodrigues computation without expanding first.
        rodrigues = sympy.diff((x**2 - 1) ** n, x, n) / (2**n * sympy.factorial(n))
        assert expand(legendre_rodrigues(n) - rodrigues) == 0


# ---------------------------------------------------------------------------------------
# Normalization: exact norms and orthonormal polynomials.


def test_norm_squared_exact():
    for n in range(5):
        assert gegenbauer_norm_squared(n, Rational(1, 2)) == Rational(2, 2 * n + 1)
        assert gegenbauer_norm_squared(n, 1) == sympy.pi / 2
        expected = integrate((1 - x**2) * gegenbauer(n, Rational(3, 2)) ** 2, (x, -1, 1))
        assert simplify(gegenbauer_norm_squared(n, Rational(3, 2)) - expected) == 0
        expected = integrate((1 - x) * (1 + x) ** 2 * jacobi(n, 1, 2) ** 2, (x, -1, 1))
        assert simplify(jacobi_norm_squared(n, 1, 2) - expected) == 0
    assert gegenbauer_norm_squared(0, 0) == sympy.pi
    assert gegenbauer_norm_squared(3, 0) == 0
    assert jacobi_norm_squared(0, Rational(-1, 2), Rational(-1, 2)) == sympy.pi


def test_orthonormal_symbolic():
    for n in range(7):
        expected = sqrt(Rational(2 * n + 1, 2)) * legendre(n)
        assert (
            expand(gegenbauer(n, Rational(1, 2), normalization="orthonormal") - expected)
            == 0
        )
        assert expand(jacobi(n, 0, 0, normalization="orthonormal") - expected) == 0
        # λ = 0: the orthonormal Chebyshev polynomials (the limit λ -> 0).
        factor = 1 / sqrt(sympy.pi) if n == 0 else sqrt(2 / sympy.pi)
        chebyshev = gegenbauer(n, 0, normalization="orthonormal")
        assert simplify(chebyshev - factor * sympy.chebyshevt(n, x)) == 0
        # λ = 3/2: exact integral with the weight 1 - x^2.
        p = gegenbauer(n, Rational(3, 2), normalization="orthonormal")
        assert simplify(integrate((1 - x**2) * p**2, (x, -1, 1)) - 1) == 0
        q = jacobi(n, 1, 2, normalization="orthonormal")
        assert simplify(integrate((1 - x) * (1 + x) ** 2 * q**2, (x, -1, 1)) - 1) == 0


@pytest.mark.parametrize(
    "alpha, beta",
    [(0, 0), (0.5, -0.5), (-0.5, -0.5), (2.5, 1.25), (-0.75, 3.0), (-0.3, -0.7), (12, 7)],
)
def test_orthonormal_jacobi_gram_matrix(alpha, beta):
    with np.errstate(invalid="ignore"):  # scipy divides 0/0 internally at α+β = -1
        nodes, weights = sp.roots_jacobi(40, alpha, beta)
    values = np.array(
        [jacobi(n, alpha, beta, at=nodes, normalization="orthonormal") for n in range(30)]
    )
    gram = (values * weights) @ values.T
    assert np.allclose(gram, np.eye(30), atol=1e-11)


@pytest.mark.parametrize("lam", [0.5, 1.0, 0.0, -0.25, 2.75, 15.0])
def test_orthonormal_gegenbauer_gram_matrix(lam):
    if lam == 0:
        nodes, weights = sp.roots_chebyt(40)
    else:
        nodes, weights = sp.roots_gegenbauer(40, lam)
    values = np.array(
        [gegenbauer(n, lam, at=nodes, normalization="orthonormal") for n in range(30)]
    )
    gram = (values * weights) @ values.T
    assert np.allclose(gram, np.eye(30), atol=1e-11)


def test_orthonormal_symbolic_matches_numeric():
    for lam in (Rational(1, 3), Rational(5, 2)):
        for n in range(6):
            expr = gegenbauer(n, lam, normalization="orthonormal")
            f = sympy.lambdify(x, expr, "numpy")
            got = gegenbauer(n, lam, at=X_GRID, normalization="orthonormal")
            assert close(got, f(X_GRID) + 0 * X_GRID)
    for n in range(6):
        expr = jacobi(n, Rational(-1, 3), Rational(3, 4), normalization="orthonormal")
        f = sympy.lambdify(x, expr, "numpy")
        got = jacobi(n, -1 / 3, 0.75, at=X_GRID, normalization="orthonormal")
        assert close(got, f(X_GRID) + 0 * X_GRID)


# ---------------------------------------------------------------------------------------
# Numeric evaluation.


@pytest.mark.parametrize("lam", [0.5, 1.0, 1.5, 0.3, -0.3, 2.0, 7.25, -0.75])
def test_gegenbauer_numeric_vs_scipy(lam):
    xs = np.concatenate([X_GRID, [1.3, -2.0]])
    for n in (0, 1, 2, 3, 5, 10, 25, 60):
        got = gegenbauer(n, lam, at=xs)
        assert got.shape == xs.shape
        assert close(got, sp.eval_gegenbauer(n, lam, xs), rtol=1e-11)


def test_gegenbauer_numeric_non_classical():
    # λ <= -1/2: plain recurrence, accurate relative to the size of the polynomial.
    for lam in (Rational(-27, 10), Rational(-3, 2), -1, Rational(-7, 4)):
        for n in (2, 5, 13, 30):
            pol = gegenbauer(n, lam)
            expected = [float(pol.subs(x, Rational(repr(float(v))))) for v in X_GRID[::4]]
            got = gegenbauer(n, float(lam), at=X_GRID[::4])
            assert close(got, expected, rtol=1e-10)


def test_gegenbauer_zero_parameter_and_scalars():
    assert gegenbauer(0, 0, at=0.3) == 1.0
    assert np.all(gegenbauer(4, 0, at=X_GRID) == 0)
    ortho = gegenbauer(7, 0, at=X_GRID, normalization="orthonormal")
    assert close(ortho, np.sqrt(2 / np.pi) * sp.eval_chebyt(7, X_GRID))
    value = gegenbauer(3, 1, at=0.25)
    assert isinstance(value, float)
    assert value == pytest.approx(float(sp.eval_chebyu(3, 0.25)), rel=1e-14)
    assert gegenbauer(3, 1, at=[[0.1, 0.2]]).shape == (1, 2)


@pytest.mark.parametrize(
    "alpha, beta",
    [
        (0, 0),
        (1, 0),
        (0.5, -0.5),
        (2.5, 1.25),
        (-0.75, 3.0),
        (-0.3, -0.7),
        (12, 7),
        (-1.5, 4),
    ],
)
def test_jacobi_numeric_vs_scipy(alpha, beta):
    xs = np.concatenate([X_GRID, [1.2, -1.7]])
    for n in (0, 1, 2, 3, 7, 20, 50):
        got = jacobi(n, alpha, beta, at=xs)
        assert close(got, sp.eval_jacobi(n, alpha, beta, xs), rtol=1e-11)


@pytest.mark.parametrize("alpha, beta", [(-2.5, 0.5), (-1, -1), (-3, 1), (-4.5, 0.5)])
def test_jacobi_numeric_degenerate_parameters(alpha, beta):
    # α + β is an integer <= -2: the recurrence breaks down (scipy returns nan).
    xs = np.array([-0.9, -0.2, 0.3, 0.8, 1.0])
    a, b = Rational(repr(alpha)), Rational(repr(beta))
    for n in range(9):
        got = jacobi(n, alpha, beta, at=xs)
        reference = jacobi_binomial(n, a, b)
        expected = [float(reference.subs(x, Rational(repr(float(v))))) for v in xs]
        assert close(got, expected, rtol=1e-12)


def test_large_degree_vs_mpmath():
    xs = [-0.95, -0.3, 0.123, 0.7, 0.999]
    with mp.workdps(40):
        # Orthonormal Gegenbauer, n = 10^4 and λ = 50.
        n, lam = 10_000, 50
        h = (
            mp.pi
            * mp.power(2, 1 - 2 * lam)
            * mp.gamma(n + 2 * lam)
            / ((n + lam) * mp.factorial(n) * mp.gamma(lam) ** 2)
        )
        expected = [float(mp.gegenbauer(n, lam, v) / mp.sqrt(h)) for v in xs]
        got = gegenbauer(n, lam, at=xs, normalization="orthonormal")
        assert np.all(np.isfinite(got))
        assert close(got, expected, rtol=1e-10)
        # Standard Jacobi with large parameters, n = 2000.
        expected = [float(mp.jacobi(2000, 30.5, 12, v)) for v in xs]
        got = jacobi(2000, 30.5, 12, at=xs)
        assert close(got, expected, rtol=1e-10)
        # Orthonormal Jacobi whose h_0 = 2^1101 / 1101 is beyond the float range.
        assert mp.power(2, 1101) / 1101 > 1e308
        h5 = mp.power(2, 1101) / 1111  # h_n with n = 5, α = 1100, β = 0
        expected = [float(mp.jacobi(5, 1100, 0, v) / mp.sqrt(h5)) for v in xs]
        got = jacobi(5, 1100, 0, at=xs, normalization="orthonormal")
        assert np.all(np.isfinite(got))
        assert close(got, expected, rtol=1e-10)
    # Legendre of high degree, against the library's Legendre recurrence.
    xs = np.linspace(-1, 1, 51)
    assert close(gegenbauer(5000, 0.5, at=xs), legendre(5000, at=xs), rtol=1e-11)
    assert close(jacobi(5000, 0, 0, at=xs), legendre(5000, at=xs), rtol=1e-11)


def test_true_overflow_is_inf():
    # C_n^λ(1) = (2λ)_n / n! is far beyond the float range here.
    assert gegenbauer(600, 400, at=1.0) == np.inf
    assert gegenbauer(600, 400, at=-1.0) == np.inf  # n even
    # ... while the orthonormal value is finite.
    assert np.isfinite(gegenbauer(400, 300, at=1.0, normalization="orthonormal"))
    # Close to the float limit, but representable: no spurious overflow.
    with mp.workdps(30):
        expected = float(mp.gegenbauer(400, 300, 0.9))
    assert gegenbauer(400, 300, at=0.9) == pytest.approx(expected, rel=1e-11)


# ---------------------------------------------------------------------------------------
# Associated Legendre functions through Jacobi.


def test_associated_legendre_jacobi_symbolic():
    for n in range(8):
        for m in range(-n - 1, n + 2):
            got = associated_legendre_jacobi(n, m)
            assert expand(got - associated_legendre(n, m)) == 0
    for n in range(5):
        for m in range(-n, n + 1):
            got = associated_legendre_jacobi(n, m, polar=True)
            assert simplify(got - associated_legendre(n, m, polar=True)) == 0


def test_associated_legendre_jacobi_same_expressions():
    # Regression: the expressions are structurally identical to associated_legendre's
    # (same form of sin(θ)^m Q(cos θ) and of the powers of 1 - x^2), not only equal.
    # Both functions switch form at n = 8|m| (|m| >= 2 for the Jacobi one), reached
    # with |m| = 2 only at n = 16, 17: every order up to n = 11, and from n = 12 on the
    # orders around that switch (|m| <= 3), the middle one and the last two.
    for n in range(18):
        if n < 12:
            orders = range(-n, n + 1)
        else:
            orders = sorted(
                {sign * a for a in (0, 1, 2, 3, n // 2, n - 1, n) for sign in (1, -1)}
            )
        for m in orders:
            assert associated_legendre_jacobi(n, m) == associated_legendre(n, m)
            got = associated_legendre_jacobi(n, m, polar=True)
            assert got == associated_legendre(n, m, polar=True)


def test_associated_legendre_jacobi_no_condon_shortley():
    # Library convention: P_n^m = (-1)^m * scipy's lpmv (which has the CS phase).
    for n in range(12):
        for m in range(-n, n + 1):
            got = associated_legendre_jacobi(n, m, at=X_GRID)
            assert close(got, (-1) ** m * sp.lpmv(m, n, X_GRID), rtol=1e-12)


def test_associated_legendre_jacobi_numeric():
    th_grid = np.linspace(-7, 7, 61)
    for n in range(0, 61, 4):
        for m in sorted({-n, -n // 2, -1, 0, 1, n // 3, n - 1, n} - {-n - 1}):
            if abs(m) > n:
                continue
            got = associated_legendre_jacobi(n, m, at=X_GRID)
            assert close(got, associated_legendre(n, m, at=X_GRID), rtol=1e-12)
            got = associated_legendre_jacobi(n, m, at=th_grid, polar=True)
            assert close(got, associated_legendre(n, m, at=th_grid, polar=True), rtol=1e-12)
    # Large degrees, where the constant (n+m)!/(2^m n!) alone overflows.
    xs = [0.3, 0.99, -0.7]
    for n, m in [(200, 150), (300, 10), (150, -100), (120, 80)]:
        got = associated_legendre_jacobi(n, m, at=xs)
        expected = associated_legendre(n, m, at=xs)
        finite = np.isfinite(expected)
        assert np.array_equal(np.isfinite(got), finite)
        assert close(got[finite], expected[finite], rtol=1e-11)
    assert np.all(associated_legendre_jacobi(3, 4, at=X_GRID) == 0)
    assert associated_legendre_jacobi(3, -4) == 0


# ---------------------------------------------------------------------------------------
# Gauss quadrature.


@pytest.mark.parametrize(
    "n, alpha, beta",
    [(1, 0, 0), (5, 0.5, 1.5), (20, -0.5, -0.5), (33, 2.0, -0.7), (60, 0, 0), (40, 7.5, 3)],
)
def test_jacobi_roots_vs_scipy(n, alpha, beta):
    nodes, weights = jacobi_roots(n, alpha, beta)
    ref_nodes, ref_weights = sp.roots_jacobi(n, alpha, beta)
    assert np.allclose(nodes, ref_nodes, rtol=0, atol=1e-13)
    # scipy's weights are only accurate to ~1e-12 (see the mpmath test below).
    assert np.allclose(weights, ref_weights, rtol=5e-12, atol=0)
    # The nodes are zeros of P_n^(α,β) (relative to the size of the polynomial).
    values = jacobi(n, alpha, beta, at=nodes)
    scale = np.max(np.abs(jacobi(n, alpha, beta, at=np.linspace(-1, 1, 1001))))
    assert np.max(np.abs(values)) <= 1e-12 * scale


def test_jacobi_roots_vs_mpmath():
    # Nodes refined with mpmath.findroot; Gauss-Jacobi weights (Szegő 15.3.5):
    # w_i = 2^(α+β+1) Γ(n+α+1) Γ(n+β+1) / (Γ(n+α+β+1) n! (1-x_i^2) P_n'(x_i)^2).
    n, a, b = 12, 2.0, -0.7
    nodes, weights = jacobi_roots(n, a, b)
    with mp.workdps(40):
        constant = (
            mp.power(2, a + b + 1)
            * mp.gamma(n + a + 1)
            * mp.gamma(n + b + 1)
            / (mp.gamma(n + a + b + 1) * mp.factorial(n))
        )
        for node, weight in zip(nodes, weights, strict=True):
            root = mp.findroot(lambda t: mp.jacobi(n, a, b, t), mp.mpf(node))
            derivative = mp.diff(lambda t: mp.jacobi(n, a, b, t), root)
            assert abs(node - float(root)) <= 4e-16
            expected = constant / ((1 - root**2) * derivative**2)
            assert abs(weight / float(expected) - 1) <= 1e-13


@pytest.mark.parametrize("n, lam", [(1, 1), (6, 0.25), (25, 2.5), (30, -0.3)])
def test_gegenbauer_roots_vs_scipy(n, lam):
    nodes, weights = gegenbauer_roots(n, lam)
    ref_nodes, ref_weights = sp.roots_gegenbauer(n, lam)
    assert np.allclose(nodes, ref_nodes, rtol=0, atol=1e-13)
    assert np.allclose(weights, ref_weights, rtol=1e-12, atol=0)


def test_gegenbauer_roots_chebyshev():
    nodes, weights = gegenbauer_roots(9, 0)
    ref_nodes, ref_weights = sp.roots_chebyt(9)
    assert np.allclose(nodes, ref_nodes, atol=1e-14)
    assert np.allclose(weights, ref_weights, rtol=1e-13)


# ---------------------------------------------------------------------------------------
# Validation.


def test_errors():
    with pytest.raises(ValueError, match="n must be"):
        gegenbauer(-1, 1)
    with pytest.raises(TypeError):
        gegenbauer(2.0, 1)
    with pytest.raises(TypeError):
        gegenbauer(2, True)
    with pytest.raises(TypeError):
        gegenbauer(2, 1 + 2j)
    with pytest.raises(TypeError):
        gegenbauer(2, sympy.I)
    with pytest.raises(TypeError):
        gegenbauer(2, "abc")
    with pytest.raises(ValueError):
        gegenbauer(2, float("nan"))
    with pytest.raises(TypeError, match="numeric evaluation"):
        gegenbauer(2, Symbol("a"), at=0.5)
    with pytest.raises(ValueError, match="normalization"):
        gegenbauer(2, 1, normalization="schmidt")
    with pytest.raises(ValueError, match="alpha > -1/2"):
        gegenbauer(2, Rational(-1, 2), normalization="orthonormal")
    with pytest.raises(ValueError, match="beta > -1"):
        jacobi(2, 0, -1, normalization="orthonormal", at=0.1)
    with pytest.raises(ValueError):
        jacobi_norm_squared(2, -1, 0)
    with pytest.raises(ValueError):
        jacobi_roots(0, 0, 0)
    with pytest.raises(ValueError):
        gegenbauer_roots(3, -1)
    with pytest.raises(TypeError):
        jacobi(2, 0, 0, at="0.5")
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        associated_legendre_jacobi(3, 1, at=1.5)
    # m = 0 is a polynomial: any x is allowed.
    assert associated_legendre_jacobi(3, 0, at=1.5) == pytest.approx(
        float(legendre(3).subs(x, 1.5))
    )
    with pytest.raises(TypeError):
        legendre_rodrigues(2, polar=1)
    assert legendre_rodrigues(2, polar=True) == legendre(2).subs(x, cos(th))


# ---------------------------------------------------------------------------------------
# Regressions (verifier findings).


def mp_jacobi(n, alpha, beta, xs):
    """``P_n^(α,β)(x)`` with mpmath's hypergeometric jacobi and exact parameters."""
    with mp.workdps(60):
        a = mp.mpf(alpha.p) / alpha.q
        b = mp.mpf(beta.p) / beta.q
        return np.array([float(mp.jacobi(n, a, b, mp.mpf(float(v)))) for v in xs])


def binomial_sum(n, alpha, beta, xs, dps=120):
    """``P_n^(α,β)(x)`` from DLMF 18.5.7 in mpmath (independent of the library)."""
    with mp.workdps(dps):
        a = mp.mpf(alpha.p) / alpha.q
        b = mp.mpf(beta.p) / beta.q
        # The binomials do not depend on the point: computed once, not once per point.
        coefficients = [
            mp.binomial(n + a, n - s) * mp.binomial(n + b, s) for s in range(n + 1)
        ]
        out = []
        for v in xs:
            t = mp.mpf(float(v))
            terms = (
                coefficients[s] * ((t - 1) / 2) ** s * ((t + 1) / 2) ** (n - s)
                for s in range(n + 1)
            )
            out.append(float(mp.fsum(terms)))
        return np.array(out)


@pytest.mark.parametrize("lam", [Rational(-1, 4), Rational(-2, 5), Rational(-1, 10)])
def test_orthonormal_gegenbauer_negative_parameter_sign(lam):
    # For -1/2 < λ < 0, C_n^λ / sqrt(h_n) has the sign of (2λ)_n < 0 (n >= 1): the
    # numeric values agree with the symbolic expression and with scipy / sqrt(h_n).
    xs = np.array([-0.9, -0.3, 0.3, 0.7])
    for n in range(5):
        expr = gegenbauer(n, lam, normalization="orthonormal")
        expected = [float(expr.subs(x, Rational(repr(float(v))))) for v in xs]
        got = gegenbauer(n, lam, at=xs, normalization="orthonormal")
        assert close(got, expected, rtol=1e-13)
        h = float(gegenbauer_norm_squared(n, lam))
        scipy_values = sp.eval_gegenbauer(n, float(lam), xs) / np.sqrt(h)
        assert close(got, scipy_values, rtol=1e-12)
    # The leading coefficient is negative for n >= 1 (positive at λ = 0, the limit).
    assert gegenbauer(3, lam, at=np.inf, normalization="orthonormal") == -np.inf
    assert gegenbauer(3, 0, at=np.inf, normalization="orthonormal") == np.inf


def test_breakdown_detected_from_exact_parameters():
    # α + β = -2 exactly, but -2.3 + 0.3 is -1.9999999999999998 in floating point.
    assert jacobi(3, "-23/10", "3/10", at=0.3) == pytest.approx(819 / 4000, rel=1e-15)
    xs = np.array([0.3, -0.5, 0.9, -1.0])
    a, b = Rational(-23, 10), Rational(3, 10)
    for n in (3, 6, 10, 20):
        expr = jacobi(n, a, b)
        expected = [float(expr.subs(x, Rational(repr(float(v))))) for v in xs]
        assert close(jacobi(n, -2.3, 0.3, at=xs), expected, rtol=1e-13)


@pytest.mark.parametrize(
    "alpha, beta",
    [
        (Rational(-3, 5), Rational(-7, 5)),
        (Rational(-6, 5), Rational(-9, 5)),
        (Rational(-12, 10), Rational(-18, 10)),
    ],
)
def test_breakdown_with_parameters_inexact_in_binary(alpha, beta):
    # α + β = -2 or -3 with α, β not representable in binary: the explicit sum uses
    # the exact rational coefficients.
    xs = np.array([-1.0, -0.95, -0.8, 0.4])
    for n in (20, 60):
        got = jacobi(n, alpha, beta, at=xs)
        assert close(got, mp_jacobi(n, alpha, beta, xs), rtol=1e-13)
        # Relative accuracy point by point, also where the value is tiny.
        assert np.allclose(got, mp_jacobi(n, alpha, beta, xs), rtol=1e-12, atol=0)
    got = jacobi(20, float(alpha), float(beta), at=xs)  # floats read as decimals
    assert np.allclose(got, mp_jacobi(20, alpha, beta, xs), rtol=1e-12, atol=0)


@pytest.mark.parametrize(
    "alpha, beta",
    [
        (Rational(-23, 10), Rational(300000001, 10**9)),
        (Rational(-23, 10), Rational(29999999, 10**8)),
        (Rational(-7, 10), Rational(-33, 10) + Rational(11, 10**4)),  # α+β = -4+1.1e-3
        (Rational(-7, 10), Rational(-13, 10) + Rational(1, 100)),  # α+β = -2+1e-2
    ],
)
def test_near_breakdown_uses_explicit_sum(alpha, beta):
    xs = np.array([-0.9, 0.3, 0.8])
    for n in (10, 20):
        got = jacobi(n, alpha, beta, at=xs)
        assert np.allclose(got, binomial_sum(n, alpha, beta, xs), rtol=1e-12, atol=0)


def test_very_negative_parameter_endpoint():
    # Near x = -1 with β = -4.8, P_n is the minimal solution of the recurrence: the
    # plain recurrence gave a relative error of 7e3 at x = -1 for n = 100.
    a, b = Rational(-7, 10), Rational(-48, 10)
    assert needs_explicit_sum(100, a, b)
    xs = np.array([-1.0, -0.999, -0.95, 0.0, 0.9])
    got = jacobi(100, a, b, at=xs)
    assert np.allclose(got, binomial_sum(100, a, b, xs, dps=200), rtol=1e-12, atol=0)
    # Mildly non-classical parameters stay on the recurrence, still accurate.
    a, b = Rational(1, 2), Rational(-13, 10)
    assert not needs_explicit_sum(200, a, b)
    xs = np.linspace(-1, 1, 9)
    assert close(jacobi(200, a, b, at=xs), binomial_sum(200, a, b, xs, dps=200), 1e-11)


def test_small_gegenbauer_parameter_relative_accuracy():
    # C_1 = 2λx used to be computed as 1 + (2λx - 1) (relative error eps/λ).
    assert gegenbauer(1, 1e-8, at=0.0) == 0.0
    assert gegenbauer(1, 1e-10, at=0.5) == pytest.approx(1e-10, rel=1e-15)
    xs = np.array([-0.95, -0.4, 0.1, 0.5, 0.999])
    with mp.workdps(40):
        for lam in ("1e-3", "1e-8", "1e-14"):
            for n in (1, 2, 5, 13, 30):
                expected = [float(mp.gegenbauer(n, mp.mpf(lam), mp.mpf(v))) for v in xs]
                got = gegenbauer(n, lam, at=xs)
                assert np.allclose(got, expected, rtol=1e-13, atol=0), (lam, n)


def test_small_jacobi_parameter_near_minus_one():
    # α close to -1: P_n(1) = binomial(n+α, n) is O(α+1).
    a, b = Rational(-999999, 10**6), Rational(1, 2)
    xs = np.array([1.0, 0.999, 0.5])
    for n in (1, 2, 7):
        assert np.allclose(
            jacobi(n, a, b, at=xs), mp_jacobi(n, a, b, xs), rtol=1e-12, atol=0
        )


def test_limits_at_infinity_and_huge_parameters():
    inf = np.inf
    xs = [0.25, -0.5]
    # Leading coefficient (n+α+β+1)_n / (2^n n!): the sign gives the limits.
    assert np.array_equal(jacobi(3, -1.5, 0.2, at=[inf, -inf]), [inf, -inf])
    assert np.array_equal(jacobi(3, 1.5, 0.2, at=[inf, -inf]), [inf, -inf])
    assert np.array_equal(gegenbauer(3, -1.5, at=[inf, -inf]), [inf, -inf])
    assert np.array_equal(gegenbauer(4, "-1/3", at=[inf, -inf]), [-inf, -inf])
    got = jacobi(3, -0.6, -1.4, at=[inf, -inf, np.nan])
    lead = sympy.Poly(jacobi(3, Rational(-3, 5), Rational(-7, 5)), x).LC()
    assert lead > 0 and np.array_equal(got[:2], [inf, -inf]) and np.isnan(got[2])
    # The degree drops: (n+α+β+1)_n = 0 for α+β = -5, n = 3 (here P_3 has degree 1).
    expr = jacobi(3, "-1/2", "-9/2")
    assert sympy.degree(expr, x) == 1 and sympy.Poly(expr, x).LC() < 0
    assert np.array_equal(jacobi(3, -0.5, -4.5, at=[inf, -inf]), [-inf, inf])
    assert jacobi(3, -2, -3) == 0 and jacobi(3, -2, -3, at=-inf) == 0.0
    # Constant and zero polynomials.
    assert gegenbauer(3, 0, at=inf) == 0.0
    assert jacobi(2, -1, -2, at=-inf) == float(jacobi(2, -1, -2).subs(x, 7))
    # Huge parameters: the true value overflows (inf), it is not nan.
    assert jacobi(2, 1e300, 0, at=0.5) == inf
    assert gegenbauer(3, 1e300, at=0.5) == inf
    with mp.workdps(300):  # 1e110 > 1e100: explicit sum in mpmath (value ~ 1e220)
        expected = [float(mp.jacobi(2, mp.mpf(10) ** 110, 2, mp.mpf(v))) for v in xs]
    got = jacobi(2, "1e110", 2, at=xs)
    assert np.allclose(got, expected, rtol=1e-14, atol=0)
    with pytest.raises(ValueError, match="too large"):
        jacobi(2, "1e400", 0, at=0.5)
    with pytest.raises(ValueError, match="too large"):
        gegenbauer(2, "-1e400", at=0.5)


def test_polar_option():
    assert gegenbauer(3, "3/2", polar=True) == gegenbauer(3, "3/2").subs(x, cos(th))
    assert jacobi(2, 1, "1/2", polar=True) == jacobi(2, 1, "1/2").subs(x, cos(th))
    expr = gegenbauer(2, 0, polar=True, normalization="orthonormal")
    assert expr == gegenbauer(2, 0, normalization="orthonormal").subs(x, cos(th))
    angles = np.linspace(-4, 4, 17)
    got = gegenbauer(5, 0.75, at=angles, polar=True)
    assert close(got, sp.eval_gegenbauer(5, 0.75, np.cos(angles)), rtol=1e-13)
    got = jacobi(4, 1.5, -0.25, at=angles, polar=True, normalization="orthonormal")
    expected = jacobi(4, 1.5, -0.25, at=np.cos(angles), normalization="orthonormal")
    assert np.array_equal(got, expected)
    assert isinstance(gegenbauer(2, 1, at=0.3, polar=True), float)
    with pytest.raises(TypeError):
        gegenbauer(2, 1, polar="yes")
    with pytest.raises(TypeError):
        jacobi(2, 1, 1, polar=1)


def test_weights():
    assert jacobi_weight(1, 2) == (1 - x) * (1 + x) ** 2
    assert gegenbauer_weight(1) == sqrt(1 - x**2)
    assert gegenbauer_weight("1/2") == 1
    assert gegenbauer_weight(Symbol("a")) == (1 - x**2) ** (Symbol("a") - Rational(1, 2))
    xs = np.array([-0.9, 0.0, 0.5, 1.0])
    assert close(jacobi_weight(0.5, 1.5, at=xs), (1 - xs) ** 0.5 * (1 + xs) ** 1.5)
    with np.errstate(divide="ignore"):
        expected = (1 - xs**2) ** -0.25
    assert np.array_equal(gegenbauer_weight(0.25, at=xs), expected)
    assert isinstance(jacobi_weight(1, 1, at=0.5), float)
    # Orthogonality with the weight (exact integrals). The first one with x = t^2 - 1
    # (t > 0), which turns sqrt(1 + x) into t and the integrand into a polynomial; the
    # second one with manual integration. Both are far faster than plain integrate.
    t = Symbol("t", positive=True)
    w = jacobi_weight(1, Rational(1, 2))
    integrand = w * jacobi(1, 1, "1/2") * jacobi(2, 1, "1/2")
    assert integrate((integrand * 2 * t).subs(x, t**2 - 1), (t, 0, sqrt(2))) == 0
    w = gegenbauer_weight(1)
    integrand = w * gegenbauer(1, 1) * gegenbauer(3, 1)
    assert integrate(integrand, (x, -1, 1), manual=True) == 0
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        jacobi_weight(1, 1, at=1.5)
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        gegenbauer_weight(1, at=-2)


def test_limits_at_infinity_large_degree_and_irrational_parameters():
    # The sign of the leading coefficient comes from its factors (fast for large n).
    got = gegenbauer(10_000, 50, at=[np.inf, -np.inf], normalization="orthonormal")
    assert np.array_equal(got, [np.inf, np.inf])
    assert np.array_equal(
        jacobi(5001, "-1/3", "-1/2", at=[np.inf, -np.inf]), [np.inf, -np.inf]
    )
    assert jacobi(0, 1, 1, at=-np.inf) == 1.0
    # Irrational parameters: recurrence (α+β ≈ -1.73) and exact breakdown (α+β = -3).
    for alpha, beta in [(sqrt(2), -sympy.pi), (sqrt(2), -sqrt(2) - 3)]:
        xs = np.array([-0.6, 0.3, 0.9])
        expr = jacobi(3, alpha, beta)
        expected = [float(expr.subs(x, Rational(repr(float(v))))) for v in xs]
        assert close(jacobi(3, alpha, beta, at=xs), expected, rtol=1e-13)
    assert needs_explicit_sum(3, sqrt(2), -sqrt(2) - 3)
    lead = sympy.Poly(jacobi(3, sqrt(2), -sympy.pi), x).LC()
    assert lead > 0
    assert np.array_equal(
        jacobi(3, sqrt(2), -sympy.pi, at=[np.inf, -np.inf]), [np.inf, -np.inf]
    )
