"""Tests for the Legendre polynomials ``P_n``.

References are independent of the library: hand-written closed forms, Rodrigues'
formula computed with sympy, and ``scipy.special.eval_legendre``.
"""

import random
import threading
from concurrent.futures import ThreadPoolExecutor
from functools import cache

import numpy as np
import pytest
import scipy.special as sp
import sympy
from sympy import Integer, Rational, cos

from polyharmonics import legendre
from polyharmonics.legendre_polynomials import (
    legendre_def,
    legendre_exp,
    legendre_rec,
    legendre_store,
)
from polyharmonics.symbols import th, x

RNG = np.random.default_rng(20261207)
X_GRID = np.concatenate([np.linspace(-1, 1, 257), RNG.uniform(-1, 1, 64)])
TH_GRID = np.concatenate(
    [np.linspace(-2 * np.pi, 3 * np.pi, 201), RNG.uniform(-10, 10, 32)]
)

CLOSED_FORMS = {
    0: Integer(1),
    1: x,
    2: Rational(1, 2) * (3 * x**2 - 1),
    3: Rational(1, 2) * (5 * x**3 - 3 * x),
    4: Rational(1, 8) * (35 * x**4 - 30 * x**2 + 3),
    5: Rational(1, 8) * (63 * x**5 - 70 * x**3 + 15 * x),
}


@cache
def rodrigues(n: int) -> sympy.Expr:
    """``P_n`` from Rodrigues' formula (independent symbolic reference)."""
    poly = sympy.Poly((x**2 - 1) ** n, x).diff((x, n))
    return sympy.expand(poly.as_expr() / (2**n * sympy.factorial(n)))


def _same_polynomial(a, b) -> bool:
    return sympy.expand(a - b) == 0


# --------------------------------------------------------------------------------------
# Symbolic expressions
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("n", sorted(CLOSED_FORMS), ids=lambda n: f"P{n}")
def test_closed_form(n):
    assert _same_polynomial(legendre(n), CLOSED_FORMS[n])


@pytest.mark.parametrize("n", sorted(CLOSED_FORMS), ids=lambda n: f"P{n}")
def test_closed_form_polar(n):
    got = legendre(n, polar=True)
    assert got.free_symbols <= {th}
    assert sympy.simplify(got - CLOSED_FORMS[n].subs(x, cos(th))) == 0


@pytest.mark.parametrize("n", range(0, 21), ids=lambda n: f"n{n}")
def test_symbolic_matches_rodrigues(n):
    assert _same_polynomial(legendre(n), rodrigues(n))


# --------------------------------------------------------------------------------------
# Numeric evaluation
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "n", [0, 1, 2, 3, 4, 5, 10, 25, 50, 100, 200, 500, 1000], ids=lambda n: f"n{n}"
)
def test_numeric_matches_scipy(n):
    got = legendre(n, eval=X_GRID)
    ref = sp.eval_legendre(n, X_GRID)
    assert isinstance(got, np.ndarray)
    assert got.dtype == np.float64
    assert got.shape == X_GRID.shape
    # scipy itself drifts by ~1e-12 at x = -1 for n ~ 1000 (see test_numeric_endpoints).
    np.testing.assert_allclose(got, ref, rtol=0, atol=1e-13 + 3e-15 * n)


@pytest.mark.parametrize("n", [0, 1, 2, 3, 10, 101, 1000, 5000], ids=lambda n: f"n{n}")
def test_numeric_endpoints(n):
    """``P_n(1) = 1``, ``P_n(-1) = (-1)^n`` and ``P_n(0) = 0`` for odd n, exactly."""
    np.testing.assert_array_equal(legendre(n, eval=[1.0, -1.0]), [1.0, (-1.0) ** n])
    np.testing.assert_array_equal(
        legendre(n, polar=True, eval=[0.0, np.pi]), [1.0, (-1.0) ** n]
    )
    if n % 2 == 1:
        assert legendre(n, eval=0.0) == 0.0


@pytest.mark.parametrize("n", [0, 1, 2, 7, 30], ids=lambda n: f"n{n}")
def test_numeric_outside_unit_interval(n):
    # Legendre polynomials are polynomials: any real x is valid.
    pts = np.array([-3.0, -1.5, 1.25, 2.0])
    np.testing.assert_allclose(legendre(n, eval=pts), sp.eval_legendre(n, pts), rtol=1e-12)


@pytest.mark.parametrize("n", [0, 1, 3, 10, 100, 1000], ids=lambda n: f"n{n}")
def test_polar_numeric_matches_scipy(n):
    got = legendre(n, polar=True, eval=TH_GRID)
    # Rounding of cos(θ) is amplified by |P_n'| <= n^2 / 2.
    atol = 1e-13 + 2e-16 * n**2
    np.testing.assert_allclose(got, sp.eval_legendre(n, np.cos(TH_GRID)), rtol=0, atol=atol)


@pytest.mark.parametrize("n", [0, 1, 4], ids=lambda n: f"n{n}")
def test_polar_symbolic_matches_polar_numeric(n):
    f = sympy.lambdify(th, legendre(n, polar=True), "numpy")
    sym = np.broadcast_to(np.asarray(f(TH_GRID), dtype=float), TH_GRID.shape)
    np.testing.assert_allclose(legendre(n, polar=True, eval=TH_GRID), sym, atol=1e-13)


@pytest.mark.parametrize(
    "value",
    [0.3, 1, -1, np.float64(0.3), np.float32(0.25), np.int64(1), np.array(0.3)],
    ids=["float", "int", "neg-int", "np.float64", "np.float32", "np.int64", "0-d"],
)
@pytest.mark.parametrize("n", [0, 1, 5], ids=lambda n: f"n{n}")
def test_scalar_returns_python_float(n, value):
    got = legendre(n, eval=value)
    assert type(got) is float
    assert got == pytest.approx(sp.eval_legendre(n, float(value)), abs=1e-15)
    assert type(legendre(n, polar=True, eval=value)) is float


@pytest.mark.parametrize(
    "value",
    [
        [0.1, 0.2],
        (0.1, -0.5, 0.9),
        np.linspace(-1, 1, 12).reshape(3, 4),
        np.zeros((2, 0)),
        [[0.5]],
    ],
    ids=["list", "tuple", "2d", "empty", "1x1"],
)
@pytest.mark.parametrize("n", [0, 1, 6], ids=lambda n: f"n{n}")
def test_array_shape_preserved(n, value):
    got = legendre(n, eval=value)
    arr = np.asarray(value, dtype=float)
    assert isinstance(got, np.ndarray)
    assert got.dtype == np.float64
    assert got.shape == arr.shape
    np.testing.assert_allclose(got, sp.eval_legendre(n, arr), atol=1e-14)


def test_numeric_does_not_modify_input():
    pts = np.array([0.1, 0.2, 0.3])
    copy = pts.copy()
    legendre(5, eval=pts)
    legendre(5, polar=True, eval=pts)
    np.testing.assert_array_equal(pts, copy)


def test_orthogonality_quadrature():
    """``∫ P_k P_l dx = 2/(2l+1) δ_kl`` (64 Gauss-Legendre nodes: exact for k + l < 128)."""
    nodes, weights = np.polynomial.legendre.leggauss(64)
    degrees = np.arange(50)
    vals = np.array([legendre(int(k), eval=nodes) for k in degrees])
    gram = (vals * weights) @ vals.T
    np.testing.assert_allclose(gram, np.diag(2 / (2 * degrees + 1)), rtol=0, atol=1e-13)


@pytest.mark.parametrize("n", [1, 2, 9, 100, 999], ids=lambda n: f"n{n}")
def test_bonnet_recurrence(n):
    """``(n+1) P_{n+1} = (2n+1) x P_n - n P_{n-1}``."""
    left = (n + 1) * legendre(n + 1, eval=X_GRID)
    right = (2 * n + 1) * X_GRID * legendre(n, eval=X_GRID) - n * legendre(
        n - 1, eval=X_GRID
    )
    np.testing.assert_allclose(left, right, rtol=0, atol=1e-13 * n)


# --------------------------------------------------------------------------------------
# Benchmarked symbolic variants
# --------------------------------------------------------------------------------------

VARIANTS = {
    "def-store": lambda n, **kw: legendre_def(n, store=True, **kw),
    "def-nostore": lambda n, **kw: legendre_def(n, store=False, **kw),
    "rec-store": lambda n, **kw: legendre_rec(n, store=True, **kw),
    "rec-nostore": lambda n, **kw: legendre_rec(n, store=False, **kw),
    "exp": lambda n, **kw: legendre_exp(n, **kw),
}


# legendre_def differentiates the generating function n times and substitutes t = 0,
# which grows very fast (store=False: 1 s at n = 10, 14 s at n = 15; store=True: 7 s at
# n = 15). Its highest degrees are left out to keep the suite fast.
_MAX_DEGREE = {"def-nostore": 10, "def-store": 12}
# Every degree 0 <= n <= max is checked inside each test.
VARIANT_CASES = [pytest.param(v, _MAX_DEGREE.get(v, 15), id=v) for v in sorted(VARIANTS)]


@pytest.mark.parametrize(("variant", "max_n"), VARIANT_CASES)
def test_variant_symbolic(variant, max_n):
    for n in range(max_n + 1):
        assert _same_polynomial(VARIANTS[variant](n), rodrigues(n)), f"n={n}"


@pytest.mark.parametrize(("variant", "max_n"), VARIANT_CASES)
def test_variant_numeric(variant, max_n):
    fun = VARIANTS[variant]
    for n in range(max_n + 1):
        got = fun(n, eval=X_GRID)
        assert isinstance(got, np.ndarray)
        assert got.shape == X_GRID.shape
        np.testing.assert_allclose(
            got, sp.eval_legendre(n, X_GRID), rtol=0, atol=1e-11, err_msg=f"n={n}"
        )

        scalar = fun(n, eval=0.37)
        assert type(scalar) is float
        assert scalar == pytest.approx(sp.eval_legendre(n, 0.37), abs=1e-12), f"n={n}"

        grid2d = X_GRID[:12].reshape(3, 4)
        assert fun(n, eval=grid2d).shape == (3, 4)


def test_store_reset():
    legendre_store.reset()
    assert len(legendre_store.definition) == 2
    assert len(legendre_store.recursion) == 2

    legendre_rec(6, store=True)
    legendre_def(5, store=True)
    assert len(legendre_store.recursion) == 7
    assert len(legendre_store.definition) == 6

    legendre_store.reset(definition=False)
    assert len(legendre_store.definition) == 6
    assert len(legendre_store.recursion) == 2

    legendre_rec(4, store=True)
    legendre_store.reset(recursion=False)
    assert len(legendre_store.definition) == 2
    assert len(legendre_store.recursion) == 5

    legendre_store.reset()
    assert len(legendre_store.definition) == 2
    assert len(legendre_store.recursion) == 2
    # The stores are rebuilt correctly after a reset.
    assert _same_polynomial(legendre_rec(5, store=True), CLOSED_FORMS[5])
    assert _same_polynomial(legendre_def(5, store=True), CLOSED_FORMS[5])


def test_store_thread_safety():
    """Concurrent ``legendre_rec``/``legendre_def`` with ``store=True`` stay correct."""
    legendre_store.reset()
    degrees = list(range(2, 31)) * 3
    random.Random(1234).shuffle(degrees)
    n_threads = 8
    barrier = threading.Barrier(n_threads)

    def work(chunk):
        barrier.wait()
        out = []
        for n in chunk:
            # legendre_def is much slower: exercise it only for the lower degrees.
            dfn = legendre_def(n, store=True) if n <= 8 else None
            out.append((n, legendre_rec(n, store=True), dfn))
        return out

    chunks = [degrees[i::n_threads] for i in range(n_threads)]
    with ThreadPoolExecutor(max_workers=n_threads) as pool:
        results = [r for rs in pool.map(work, chunks) for r in rs]

    assert len(results) == len(degrees)
    for n, rec, dfn in results:
        assert _same_polynomial(rec, rodrigues(n)), f"legendre_rec({n}) wrong"
        if dfn is not None:
            assert _same_polynomial(dfn, rodrigues(n)), f"legendre_def({n}) wrong"

    assert len(legendre_store.recursion) == 31
    for i, pol in enumerate(legendre_store.recursion):
        assert _same_polynomial(pol, rodrigues(i)), f"store entry {i} corrupted"
    assert len(legendre_store.definition) == 9
    legendre_store.reset()
