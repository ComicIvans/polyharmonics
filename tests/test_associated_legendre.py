"""Tests for the associated Legendre functions ``P_n^m``.

Convention under test (no Condon-Shortley phase):
``P_n^m = (1 - x^2)^(m/2) d^m/dx^m P_n`` and ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``.

References are independent of the library: hand-written closed forms, Rodrigues'
formula ``(1 - x^2)^(m/2) d^(n+m)/dx^(n+m) (x^2 - 1)^n / (2^n n!)`` (valid for every
``-n <= m <= n`` in this convention), ``(-1)^m scipy.special.lpmv`` /
``scipy.special.assoc_legendre_p`` and ``mpmath.legenp``.
"""

import math
import random
import threading
from concurrent.futures import ThreadPoolExecutor
from functools import cache

import mpmath
import numpy as np
import pytest
import scipy.special as sp
import sympy
from sympy import Integer, Rational, cos, sin, sqrt

from polyharmonics import associated_legendre
from polyharmonics.associated_legendre_functions import (
    ass_legendre_store,
    associated_legendre_def,
    associated_legendre_rec,
    associated_legendre_rec_alt,
)
from polyharmonics.symbols import th, x

RNG = np.random.default_rng(20261207)
S = sqrt(1 - x**2)

# Rationals for which sqrt(1 - x^2) is rational: symbolic results compare exactly.
EXACT_POINTS = [
    Rational(0),
    Rational(3, 5),
    Rational(-5, 13),
    Rational(8, 17),
    Rational(-24, 25),
]
X_GRID = np.concatenate([np.linspace(-1, 1, 201), RNG.uniform(-1, 1, 40)])
# Polar angles inside and outside [0, π], including the poles.
TH_GRID = np.concatenate(
    [np.linspace(-2 * np.pi, 3 * np.pi, 121), [0.0, np.pi, -np.pi, 2 * np.pi]]
)
# associated_legendre_rec divides by sqrt(1 - x^2): ill-conditioned near the poles (with
# store=True the relative error of P_8^8 is 5e-8 at x = 0.95), so it is only checked
# away from them.
X_AWAY = np.linspace(-0.8, 0.8, 33)
TH_AWAY = np.array([-5.0, -2.2, -0.8, 1.0, 1.7, 2.3, 4.0, 7.5])  # |sin θ| > 0.6


@cache
def rodrigues(n: int, m: int) -> sympy.Expr:
    """``P_n^m`` from Rodrigues' formula (independent symbolic reference)."""
    poly = sympy.Poly((x**2 - 1) ** n, x).diff((x, n + m)).as_expr()
    return (1 - x**2) ** Rational(m, 2) * poly / (2**n * sympy.factorial(n))


def ref_p(n: int, m: int, xv) -> np.ndarray:
    """Reference ``P_n^m(x)`` from scipy (Condon-Shortley phase removed)."""
    xv = np.asarray(xv, dtype=float)
    if abs(m) > n:
        return np.zeros_like(xv)
    if n <= 80:  # lpmv returns nan for larger degrees and orders
        ref = (-1) ** m * sp.lpmv(m, n, xv)
    else:
        # With diff_n=0 the result has a leading axis of length 1 (one per derivative).
        ref = (-1) ** m * sp.assoc_legendre_p(n, m, xv, diff_n=0)[0]
    assert np.all(np.isfinite(ref)), f"reference is not finite for n={n}, m={m}"
    return ref


def ref_polar(n: int, m: int, theta) -> np.ndarray:
    """Reference ``P_n^m(cos θ)`` with ``sqrt(1 - x^2) = sin θ`` (signed) for any real θ."""
    theta = np.asarray(theta, dtype=float)
    return np.sign(np.sin(theta)) ** abs(m) * ref_p(n, m, np.cos(theta))


def assert_close_scaled(got, ref, rtol, msg=""):
    """Compare with a relative tolerance and an absolute one relative to max |ref|."""
    scale = float(np.max(np.abs(ref), initial=0.0))
    np.testing.assert_allclose(got, ref, rtol=rtol, atol=rtol * scale, err_msg=msg)


def assert_exact(expr, n, m):
    """``expr`` equals Rodrigues' ``P_n^m`` exactly at the points of EXACT_POINTS."""
    ref = rodrigues(n, m)
    for xv in EXACT_POINTS:
        diff = sympy.nsimplify(sympy.expand((expr - ref).subs(x, xv)))
        assert diff == 0, f"P_{n}^{m} differs at x={xv}: {diff}"


def eval_polar_expr(expr, theta):
    f = sympy.lambdify(th, expr, "numpy")
    with np.errstate(all="ignore"):
        out = np.asarray(f(theta), dtype=float)
    return np.broadcast_to(out, np.shape(theta))


def degrees(max_n):
    return [pytest.param(n, id=f"n{n}") for n in range(max_n + 1)]


# --------------------------------------------------------------------------------------
# Symbolic expressions of the public function
# --------------------------------------------------------------------------------------

CLOSED_FORMS = [
    (0, 0, Integer(1)),
    (1, 0, x),
    (1, 1, S),
    (1, -1, -S / 2),
    (2, 1, 3 * x * S),
    (2, -1, -x * S / 2),
    (2, 2, 3 * (1 - x**2)),
    (2, -2, (1 - x**2) / 8),
    (3, 1, Rational(3, 2) * (5 * x**2 - 1) * S),
    (3, 2, 15 * x * (1 - x**2)),
    (3, 3, 15 * S**3),
    (3, -3, -(S**3) / 48),
    (4, 3, 105 * x * S**3),
    (4, 4, 105 * (1 - x**2) ** 2),
    (5, 5, 945 * S**5),
]


@pytest.mark.parametrize(
    ("n", "m", "expected"), [pytest.param(*c, id=f"n{c[0]}m{c[1]}") for c in CLOSED_FORMS]
)
def test_closed_form(n, m, expected):
    got = associated_legendre(n, m)
    assert sympy.simplify(got - expected) == 0
    for xv in EXACT_POINTS:
        assert sympy.nsimplify((got - expected).subs(x, xv)) == 0


POLAR_CLOSED_FORMS = [
    (1, 1, sin(th)),
    (2, 2, 3 * sin(th) ** 2),
    (2, -1, -sin(th) * cos(th) / 2),
    (3, 1, Rational(3, 2) * (5 * cos(th) ** 2 - 1) * sin(th)),
    (3, 2, 15 * cos(th) * sin(th) ** 2),
    (3, 3, 15 * sin(th) ** 3),
    (4, -3, -(sin(th) ** 3) * cos(th) / 48),
]


@pytest.mark.parametrize(
    ("n", "m", "expected"),
    [pytest.param(*c, id=f"n{c[0]}m{c[1]}") for c in POLAR_CLOSED_FORMS],
)
def test_closed_form_polar(n, m, expected):
    got = associated_legendre(n, m, polar=True)
    assert got.free_symbols <= {th}
    assert sympy.simplify(got - expected) == 0


@pytest.mark.parametrize("n", degrees(10))
def test_symbolic_matches_rodrigues(n):
    for m in range(-n, n + 1):
        got = associated_legendre(n, m)
        assert got.free_symbols <= {x}
        assert_exact(got, n, m)


@pytest.mark.parametrize(
    ("n", "m"), [(0, 1), (0, -1), (3, 4), (3, -4), (10, 100), (10, -11)], ids=str
)
def test_order_beyond_degree_is_zero(n, m):
    assert associated_legendre(n, m) is sympy.S.Zero
    assert associated_legendre(n, m, polar=True) is sympy.S.Zero
    got = associated_legendre(n, m, at=[[0.1, -0.5, 1.0]])
    assert isinstance(got, np.ndarray) and got.shape == (1, 3)
    np.testing.assert_array_equal(got, 0.0)
    assert type(associated_legendre(n, m, at=0.3)) is float
    assert associated_legendre(n, m, at=0.3) == 0.0
    np.testing.assert_array_equal(associated_legendre(n, m, polar=True, at=TH_GRID), 0.0)


@pytest.mark.parametrize("n", range(1, 13), ids=lambda n: f"n{n}")
def test_negative_order_relation(n):
    """``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``, symbolically and numerically."""
    for m in range(1, n + 1):
        factor = (-1) ** m * sympy.factorial(n - m) / sympy.factorial(n + m)
        diff = associated_legendre(n, -m) - factor * associated_legendre(n, m)
        for xv in EXACT_POINTS:
            assert sympy.nsimplify(diff.subs(x, xv)) == 0, (n, m, xv)
        np.testing.assert_allclose(
            associated_legendre(n, -m, at=X_GRID),
            float(factor) * associated_legendre(n, m, at=X_GRID),
            rtol=1e-12,
            atol=1e-300,
        )


@pytest.mark.parametrize("n", [20, 60, 100], ids=lambda n: f"n{n}")
def test_negative_order_relation_high_degree(n):
    for m in sorted({1, 2, n // 3, n // 2, n - 1, n}):
        # The factor (n-m)!/(n+m)! underflows for large m: apply it in log space.
        log_factor = math.lgamma(n - m + 1) - math.lgamma(n + m + 1)
        neg = associated_legendre(n, -m, at=X_GRID)
        pos = associated_legendre(n, m, at=X_GRID)
        ok = np.isfinite(pos) & (pos != 0)
        expected = (
            (-1) ** m * np.sign(pos[ok]) * np.exp(np.log(np.abs(pos[ok])) + log_factor)
        )
        np.testing.assert_allclose(neg[ok], expected, rtol=1e-11, atol=0, err_msg=f"m={m}")
        np.testing.assert_array_equal(neg[pos == 0], 0.0)


# --------------------------------------------------------------------------------------
# Numeric evaluation of the public function
# --------------------------------------------------------------------------------------

LPMV_DEGREES = [*range(0, 21), 25, 30, 40, 50, 60, 70, 80]


@pytest.mark.parametrize("n", LPMV_DEGREES, ids=lambda n: f"n{n}")
def test_numeric_matches_scipy(n):
    for m in range(-n, n + 1):
        got = associated_legendre(n, m, at=X_GRID)
        assert got.shape == X_GRID.shape and got.dtype == np.float64
        assert_close_scaled(got, ref_p(n, m, X_GRID), rtol=1e-10, msg=f"n={n}, m={m}")


@pytest.mark.parametrize("n", [85, 100, 150], ids=lambda n: f"n{n}")
def test_numeric_matches_scipy_high_degree(n):
    # scipy.special.assoc_legendre_p underflows to 0 for m close to -n at these degrees;
    # negative orders are covered by test_negative_order_relation_high_degree and
    # test_high_degree_matches_mpmath.
    for m in range(0, n + 1):
        got = associated_legendre(n, m, at=X_GRID)
        assert_close_scaled(got, ref_p(n, m, X_GRID), rtol=1e-10, msg=f"n={n}, m={m}")


@pytest.mark.parametrize("n", [*range(0, 11), 25, 60], ids=lambda n: f"n{n}")
def test_polar_numeric_matches_reference(n):
    """Polar evaluation for θ inside and outside [0, π] (sin θ keeps its sign)."""
    for m in range(-n, n + 1):
        got = associated_legendre(n, m, polar=True, at=TH_GRID)
        assert got.shape == TH_GRID.shape
        assert_close_scaled(got, ref_polar(n, m, TH_GRID), rtol=1e-10, msg=f"n={n}, m={m}")


@cache
def public_polar_expr(n, m):
    return associated_legendre(n, m, polar=True)


@pytest.mark.parametrize("n", degrees(6))
def test_polar_symbolic_matches_polar_numeric(n):
    for m in range(-n, n + 1):
        expr = public_polar_expr(n, m)
        assert expr.free_symbols <= {th}
        sym = eval_polar_expr(expr, TH_GRID)
        num = associated_legendre(n, m, polar=True, at=TH_GRID)
        assert_close_scaled(num, sym, rtol=1e-11, msg=f"m={m}")


@pytest.mark.parametrize(
    "value",
    [0.3, 0, 1, np.float64(-0.4), np.float32(0.25), np.int64(0), np.array(0.3)],
    ids=["float", "int0", "int1", "np.float64", "np.float32", "np.int64", "0-d"],
)
@pytest.mark.parametrize(("n", "m"), [(0, 0), (3, 2), (4, -3)], ids=str)
def test_scalar_returns_python_float(n, m, value):
    got = associated_legendre(n, m, at=value)
    assert type(got) is float
    assert got == pytest.approx(float(ref_p(n, m, float(value))), rel=1e-12, abs=1e-14)
    assert type(associated_legendre(n, m, polar=True, at=value)) is float


@pytest.mark.parametrize(
    "value",
    [[0.1, 0.2], (0.3,), np.linspace(-1, 1, 12).reshape(2, 3, 2), np.zeros(0)],
    ids=["list", "tuple", "3d", "empty"],
)
def test_array_shape_preserved(value):
    arr = np.asarray(value, dtype=float)
    for polar in (False, True):
        got = associated_legendre(5, 3, polar=polar, at=value)
        assert isinstance(got, np.ndarray)
        assert got.dtype == np.float64 and got.shape == arr.shape


@pytest.mark.parametrize("m", [1, -1, 2, 5], ids=lambda m: f"m{m}")
@pytest.mark.parametrize("bad", [1.5, -1.0001, [0.5, -1.2], np.array([[2.0]])], ids=str)
def test_domain_error_without_polar(m, bad):
    with pytest.raises(ValueError):
        associated_legendre(5, m, at=bad)


def test_domain_with_m_zero_and_polar():
    # m = 0 is a polynomial: any real x is accepted.
    assert associated_legendre(3, 0, at=2.0) == pytest.approx(sp.eval_legendre(3, 2.0))
    # polar=True accepts any angle.
    got = associated_legendre(4, 3, polar=True, at=[10.0, -7.0, 100.0])
    np.testing.assert_allclose(got, ref_polar(4, 3, [10.0, -7.0, 100.0]), rtol=1e-12)


def test_poles_are_exact_zeros():
    for n in (1, 5, 50, 200):
        for m in (1, -1, n // 2 or 1, n, -n):
            np.testing.assert_array_equal(associated_legendre(n, m, at=[1.0, -1.0]), 0.0)
            assert associated_legendre(n, m, polar=True, at=0.0) == 0.0
            # sin(π) is not exactly 0 in floating point.
            np.testing.assert_allclose(
                associated_legendre(n, m, polar=True, at=[np.pi, -np.pi, 2 * np.pi]),
                0.0,
                atol=1e-9,
            )


@pytest.mark.parametrize(
    ("n", "m", "xv"),
    [
        (170, 85, 0.3),
        (170, -85, 0.3),
        (150, -100, 0.6),
        (300, 10, -0.4),
        (120, 120, 0.2),
        (171, 0, 0.9),
    ],
    ids=str,
)
def test_high_degree_matches_mpmath(n, m, xv):
    got = associated_legendre(n, m, at=xv)
    with mpmath.workdps(40):
        ref = float((-1) ** m * mpmath.legenp(n, m, xv))
    assert math.isfinite(ref)
    assert math.isfinite(got)
    assert got == pytest.approx(ref, rel=1e-11)


def test_overflow_is_inf_not_nan():
    # P_200^200(0) = 399!! ~ 1e434 overflows; P_200^-200(0) ~ 1e-434 underflows to 0.
    big = associated_legendre(200, 200, at=[0.0, 0.5, 1.0])
    assert big[0] == np.inf and big[1] == np.inf and big[2] == 0.0
    small = associated_legendre(200, -200, at=[0.0, 0.5, 1.0])
    assert np.all(np.isfinite(small))


def test_convention_no_condon_shortley():
    """The package's ``P_n^m`` has no ``(-1)^m`` phase: ``P_1^1 = +sqrt(1 - x^2)``."""
    assert associated_legendre(1, 1) == sqrt(1 - x**2)
    assert associated_legendre(1, 1, polar=True) == sin(th)
    assert associated_legendre(1, 1, at=0.6) == pytest.approx(0.8, rel=1e-15)
    assert associated_legendre(3, 3, at=0.0) == pytest.approx(15.0, rel=1e-15)
    # scipy includes the phase.
    assert sp.lpmv(1, 1, 0.6) == pytest.approx(-0.8, rel=1e-15)


@pytest.mark.parametrize("m", range(0, 6), ids=lambda m: f"m{m}")
def test_orthogonality_fixed_order(m):
    """``∫ P_k^m P_l^m dx = 2/(2l+1) (l+m)!/(l-m)! δ_kl`` by Gauss-Legendre quadrature.

    For odd m the integrand is still a polynomial (the (1 - x^2)^(m/2) factors pair up),
    so 64 nodes integrate it exactly.
    """
    nodes, weights = np.polynomial.legendre.leggauss(64)
    degrees = range(m, m + 25)
    vals = np.array([associated_legendre(ell, m, at=nodes) for ell in degrees])
    norms = np.array(
        [
            2 / (2 * ell + 1) * math.factorial(ell + m) / math.factorial(ell - m)
            for ell in degrees
        ]
    )
    gram = (vals * weights) @ vals.T / np.sqrt(np.outer(norms, norms))
    np.testing.assert_allclose(gram, np.eye(len(norms)), rtol=0, atol=1e-13)


@pytest.mark.parametrize("n", [1, 2, 5, 8, 30, 80], ids=lambda n: f"n{n}")
def test_diagonal_closed_forms(n):
    """``P_n^n = (2n-1)!! (1-x^2)^(n/2)`` and ``P_n^(n-1) = (2n-1) x P_(n-1)^(n-1)``."""
    double_factorial = float(math.prod(range(1, 2 * n, 2)))
    s = np.sqrt(1 - X_GRID**2)
    np.testing.assert_allclose(
        associated_legendre(n, n, at=X_GRID), double_factorial * s**n, rtol=1e-12, atol=0
    )
    np.testing.assert_allclose(
        associated_legendre(n, n - 1, at=X_GRID),
        (2 * n - 1) * X_GRID * associated_legendre(n - 1, n - 1, at=X_GRID),
        rtol=1e-12,
        atol=0,
    )
    if n <= 8:
        assert sympy.expand(associated_legendre(n, n) - double_factorial * S**n) == 0


# Pinned regressions (review findings T4/T5 and the verifier's polar finding):
# associated_legendre_rec(store=False) used m instead of the loop index (wrong for
# m >= 3), multiplied by sqrt(1 - x^2) instead of dividing in its numeric branch (wrong
# for m >= 2) and applied cos() twice with polar=True and at=.
@pytest.mark.parametrize(("n", "m"), [(5, 3), (6, 4), (7, 5), (8, -6)], ids=str)
def test_rec_no_store_symbolic_high_order(n, m):
    expr = associated_legendre_rec(n, m, store=False)
    assert_exact(expr, n, m)
    assert float(expr.subs(x, 0.3)) == pytest.approx(float(ref_p(n, m, 0.3)), rel=1e-12)


@pytest.mark.parametrize(("n", "m"), [(5, 2), (5, 3), (6, 4), (7, -5)], ids=str)
def test_rec_no_store_numeric(n, m):
    ref = float(ref_p(n, m, 0.3))
    assert associated_legendre_rec(n, m, store=False, at=0.3) == pytest.approx(
        ref, rel=1e-12
    )


@pytest.mark.parametrize("store", [False, True], ids=["nostore", "store"])
@pytest.mark.parametrize(("n", "m"), [(4, 2), (5, 2), (6, 3)], ids=str)
def test_rec_polar_eval(n, m, store):
    theta = 0.4
    got = associated_legendre_rec(n, m, polar=True, at=theta, store=store)
    assert got == pytest.approx(float(ref_polar(n, m, theta)), rel=1e-10)


# --------------------------------------------------------------------------------------
# Benchmarked symbolic variants
# --------------------------------------------------------------------------------------

VARIANTS = {
    "def-store": lambda n, m, **kw: associated_legendre_def(n, m, store=True, **kw),
    "def-nostore": lambda n, m, **kw: associated_legendre_def(n, m, store=False, **kw),
    "rec-store": lambda n, m, **kw: associated_legendre_rec(n, m, store=True, **kw),
    "rec-nostore": lambda n, m, **kw: associated_legendre_rec(n, m, store=False, **kw),
    "rec_alt": lambda n, m, **kw: associated_legendre_rec_alt(n, m, **kw),
}
# Every order -n <= m <= n is checked inside each test (odd m and m >= 3 included).
VARIANT_CASES = [
    pytest.param(v, n, id=f"{v}-n{n}") for v in sorted(VARIANTS) for n in range(0, 9)
]


@pytest.mark.parametrize(("variant", "n"), VARIANT_CASES)
def test_variant_symbolic(variant, n):
    for m in range(-n, n + 1):
        expr = VARIANTS[variant](n, m)
        assert sympy.sympify(expr).free_symbols <= {x}
        assert_exact(expr, n, m)


@pytest.mark.parametrize(("variant", "n"), VARIANT_CASES)
def test_variant_numeric(variant, n):
    fun = VARIANTS[variant]
    pts = X_AWAY if variant.startswith("rec-") else X_GRID
    for m in range(-n, n + 1):
        got = fun(n, m, at=pts)
        assert isinstance(got, np.ndarray) and got.shape == pts.shape
        assert_close_scaled(got, ref_p(n, m, pts), rtol=1e-9, msg=f"m={m}")

        scalar = fun(n, m, at=0.37)
        assert type(scalar) is float
        assert_close_scaled(scalar, ref_p(n, m, 0.37), rtol=1e-9, msg=f"m={m}")
        assert fun(n, m, at=pts[:6].reshape(2, 3)).shape == (2, 3)


@pytest.mark.parametrize(("variant", "n"), VARIANT_CASES)
def test_variant_polar_numeric(variant, n):
    fun = VARIANTS[variant]
    pts = TH_AWAY if variant.startswith("rec-") else TH_GRID
    for m in range(-n, n + 1):
        got = fun(n, m, polar=True, at=pts)
        assert isinstance(got, np.ndarray) and got.shape == pts.shape
        assert_close_scaled(got, ref_polar(n, m, pts), rtol=1e-9, msg=f"m={m}")
        assert type(fun(n, m, polar=True, at=1.1)) is float


def assert_sin_power_times_cos_polynomial(expr, m):
    """``expr`` is ``sin(θ)^|m|`` times a polynomial in ``cos θ``: no sqrt, Abs, tan..."""
    assert not expr.has(sympy.Abs, sympy.sqrt(1 - cos(th) ** 2), sympy.tan, sympy.cot)
    for power in expr.atoms(sympy.Pow):
        assert power.exp.is_Integer, power
    c = sympy.Symbol("c")
    q = sympy.cancel(expr / sin(th) ** abs(m)).subs(cos(th), c)
    assert not q.has(th), q
    assert q.is_polynomial(c), q


# Every variant, every (n, m) with n <= 8. The polar expressions are built directly as
# sin(θ)^|m| Q(cos θ), so they can be checked everywhere, poles and θ outside [0, π]
# included (a sqrt(1 - cos²θ) simplified to |sin θ| would fail there for odd m).
POLAR_SYMBOLIC_CASES = [
    pytest.param(v, n, id=f"{v}-n{n}") for v in sorted(VARIANTS) for n in range(0, 9)
]


@pytest.mark.parametrize(("variant", "n"), POLAR_SYMBOLIC_CASES)
def test_variant_polar_symbolic(variant, n):
    fun = VARIANTS[variant]
    for m in range(-n, n + 1):
        expr = sympy.sympify(fun(n, m, polar=True))
        assert expr.free_symbols <= {th}
        assert_sin_power_times_cos_polynomial(expr, m)
        assert_close_scaled(
            eval_polar_expr(expr, TH_GRID),
            ref_polar(n, m, TH_GRID),
            rtol=1e-10,
            msg=f"m={m}",
        )


@pytest.mark.parametrize("n", range(0, 9), ids=lambda n: f"n{n}")
def test_variant_polar_symbolic_identical(n):
    """All the symbolic methods give the very same polar expression."""
    for m in range(-n, n + 1):
        exprs = {v: fun(n, m, polar=True) for v, fun in VARIANTS.items()}
        exprs["public"] = associated_legendre(n, m, polar=True)
        assert len(set(exprs.values())) == 1, exprs


@pytest.mark.parametrize("n", [1, 2, 3, 5, 8, 11], ids=lambda n: f"n{n}")
def test_polar_symbolic_matches_numeric_beyond_pi(n):
    """Odd orders change sign with sin θ: symbolic and numeric agree on (π, 2π).

    (Moderate degrees only: the expanded polynomial loses precision in floating point.)
    """
    theta = np.linspace(np.pi + 0.05, 2 * np.pi - 0.05, 23)
    for m in range(-n, n + 1):
        expr = associated_legendre(n, m, polar=True)
        num = associated_legendre(n, m, polar=True, at=theta)
        assert_close_scaled(eval_polar_expr(expr, theta), num, rtol=1e-10, msg=f"m={m}")
        if m % 2:
            # sin θ < 0 here: the sign is opposite to that at 2π - θ (same cos θ).
            mirror = associated_legendre(n, m, polar=True, at=2 * np.pi - theta)
            assert_close_scaled(num, -mirror, rtol=1e-12, msg=f"m={m}")


def test_store_reset():
    ass_legendre_store.reset()
    assert ass_legendre_store.definition == {} and ass_legendre_store.recursion == {}
    associated_legendre_def(6, 4, store=True)
    associated_legendre_rec(6, 5, store=True)
    assert len(ass_legendre_store.definition[6]) >= 5
    assert len(ass_legendre_store.recursion[6]) == 6

    ass_legendre_store.reset(definition=False)
    assert 6 in ass_legendre_store.definition
    assert ass_legendre_store.recursion == {}

    associated_legendre_rec(6, 3, store=True)
    ass_legendre_store.reset(recursion=False)
    assert ass_legendre_store.definition == {}
    assert 6 in ass_legendre_store.recursion

    ass_legendre_store.reset()
    assert ass_legendre_store.definition == {} and ass_legendre_store.recursion == {}
    assert_exact(associated_legendre_def(6, 4, store=True), 6, 4)
    assert_exact(associated_legendre_rec(6, 5, store=True), 6, 5)


def test_store_thread_safety():
    """Concurrent store=True calls of the def and rec variants give correct results."""
    ass_legendre_store.reset()
    tasks = [(n, m) for n in range(2, 9) for m in range(-n, n + 1)] * 2
    random.Random(4321).shuffle(tasks)
    n_threads = 8
    barrier = threading.Barrier(n_threads)

    def work(chunk):
        barrier.wait()
        return [
            (n, m, associated_legendre_def(n, m, store=True), associated_legendre_rec(n, m))
            for n, m in chunk
        ]

    chunks = [tasks[i::n_threads] for i in range(n_threads)]
    with ThreadPoolExecutor(max_workers=n_threads) as pool:
        results = [r for rs in pool.map(work, chunks) for r in rs]

    assert len(results) == len(tasks)
    # Every distinct expression is checked once: each task runs twice and the store
    # entries repeat results of the threads (identical expressions compare alike).
    checked = set()

    def check(expr, n, m):
        if (n, m, expr) not in checked:
            assert_exact(expr, n, m)
            checked.add((n, m, expr))

    for n, m, dfn, rec in results:
        check(dfn, n, m)
        check(rec, n, m)
    for n, funs in ass_legendre_store.recursion.items():
        for i, fun in enumerate(funs):
            check(fun, n, i)
    ass_legendre_store.reset()


# --- Regressions found by the final adversarial review -------------------------------


def _fac2(k: int) -> mpmath.mpf:
    return mpmath.fac2(k)


@pytest.mark.parametrize(("n", "m"), [(300, 300), (1000, 500), (2000, 1000), (1000, 999)])
def test_huge_factor_gives_inf_or_zero_never_raises(n, m):
    """The factorial factor beyond the float range must not raise OverflowError."""
    values = associated_legendre(n, m, at=[0.0, 0.5, 1.0])
    assert values[2] == 0.0  # pole: exactly zero
    assert np.all(np.isinf(values[:2]) | np.isfinite(values[:2]))
    assert not np.any(np.isnan(values))


@pytest.mark.parametrize(
    ("n", "theta"), [(300, 0.01), (180, 0.01), (150, 0.005), (120, 0.001), (260, 0.01)]
)
def test_sectoral_near_pole_is_not_flushed_to_zero(n, theta):
    """``P_n^n = (2n-1)!! sin^n θ`` is representable here although ``sin^n θ`` is not."""
    expected = float(_fac2(2 * n - 1) * mpmath.sin(theta) ** n)
    assert associated_legendre(n, n, polar=True, at=theta) == pytest.approx(
        expected, rel=1e-11
    )


def test_rec_variants_are_zero_at_the_poles():
    for store in (True, False):
        assert associated_legendre_rec(5, 3, at=[1.0, -1.0], store=store).tolist() == [
            0.0,
            0.0,
        ]
        polar = associated_legendre_rec(5, 4, polar=True, at=[np.pi, 0.0], store=store)
        assert polar.tolist() == [0.0, 0.0]


def test_rec_alt_large_order_does_not_overflow_to_nan():
    assert associated_legendre_rec_alt(160, 152, at=0.9) == pytest.approx(
        associated_legendre(160, 152, at=0.9), rel=1e-10
    )


def test_polar_precision_near_pole():
    assert associated_legendre(1, 1, polar=True, at=1e-8) == pytest.approx(1e-8, rel=1e-12)
    t = 1e-6
    assert associated_legendre(3, 2, polar=True, at=t) == pytest.approx(
        15 * math.cos(t) * math.sin(t) ** 2, rel=1e-12
    )


@cache
def _derivative_coefficients(n, a):
    """Exact coefficients of ``d^a P_n / dx^a`` (from sympy's Legendre polynomial)."""
    return [
        (int(c.p), int(c.q))
        for c in sympy.Poly(sympy.diff(sympy.legendre(n, x), x, a), x).all_coeffs()
    ]


def _near_pole_reference(n, m, xv):
    """``P_n^m(x) = (1 - x^2)^(m/2) d^m P_n/dx^m`` evaluated at 80 digits."""
    a = abs(m)
    with mpmath.workdps(80):
        point = mpmath.mpf(xv)
        q = mpmath.polyval(
            [mpmath.mpf(p) / d for p, d in _derivative_coefficients(n, a)], point
        )
        value = ((1 - point) * (1 + point)) ** (mpmath.mpf(a) / 2) * q
        if m < 0:
            value *= (-1) ** a * mpmath.factorial(n - a) / mpmath.factorial(n + a)
        return value


@pytest.mark.parametrize("n,m", [(1, 1), (3, -1), (7, 4), (50, 49)])
@pytest.mark.parametrize("normalization", ["unnormalized", "orthonormal"])
def test_cartesian_accuracy_near_the_poles(n, m, normalization):
    # sqrt(1 - x^2) must be computed as sqrt((1 - x)(1 + x)): 1 - x^2 cancels near ±1
    # (relative error up to 1e-9 for x = 1 - 1e-8 with the naive formula).
    rng = np.random.default_rng(20261209)
    deltas = 10.0 ** rng.uniform(-14, -6, 40)
    points = np.concatenate([1 - deltas, deltas - 1])
    values = associated_legendre(n, m, at=points, normalization=normalization)
    derivative = associated_legendre(n, m, at=points, normalization=normalization, diff_n=1)
    with mpmath.workdps(40):
        factor = 1
        if normalization == "orthonormal":
            factor = mpmath.sqrt(
                mpmath.mpf(2 * n + 1)
                / 2
                * mpmath.factorial(n - m)
                / mpmath.factorial(n + m)
            )
        for xv, got, got_d in zip(points, values, derivative[0], strict=True):
            ref = factor * _near_pole_reference(n, m, xv)
            if abs(ref) < 1e-290:
                continue
            assert abs(got / ref - 1) < 1e-13, xv
            assert got_d == got


@pytest.mark.parametrize("bad", [1, 0, "x", None, 1.0])
def test_polar_must_be_a_bool(bad):
    from polyharmonics import legendre

    with pytest.raises(TypeError, match="polar must be a bool"):
        associated_legendre(3, 1, at=0.5, polar=bad)
    with pytest.raises(TypeError, match="polar must be a bool"):
        associated_legendre(3, 1, polar=bad)
    with pytest.raises(TypeError, match="polar must be a bool"):
        legendre(3, at=0.5, polar=bad)
    assert associated_legendre(3, 1, at=0.5, polar=np.True_) == associated_legendre(
        3, 1, at=0.5, polar=True
    )
