"""The public symbols and the cache helpers."""

import numpy as np
import pytest
import sympy

import polyharmonics
from polyharmonics import (
    associated_legendre,
    clear_cache,
    legendre,
    spherical_harmonic,
    symbols,
)
from polyharmonics._lambdify import _compiled
from polyharmonics.associated_legendre_functions import (
    ass_legendre_store,
    associated_legendre_def,
    associated_legendre_rec,
    associated_legendre_rec_alt,
)
from polyharmonics.legendre_polynomials import (
    legendre_def,
    legendre_exp,
    legendre_rec,
    legendre_store,
)


def test_symbols_are_reexported():
    assert polyharmonics.x is symbols.x
    assert polyharmonics.th is symbols.th
    assert polyharmonics.theta is symbols.theta
    assert polyharmonics.phi is symbols.phi
    assert (symbols.x.name, symbols.th.name, symbols.phi.name) == ("x", "θ", "φ")
    assert {"x", "th", "theta", "phi", "clear_cache", "symbols"} <= set(
        polyharmonics.__all__
    )
    assert "theta" in dir(polyharmonics)


def test_theta_is_th():
    assert symbols.theta is symbols.th
    assert set(symbols.__all__) == {"x", "th", "theta", "phi", "X", "Y", "Z", "rho"}


def test_cartesian_symbols_are_shared():
    """X, Y (and Z, rho) are one definition re-exported by the modules that use them."""
    from polyharmonics import harmonic_polynomials, zernike_polynomials

    assert harmonic_polynomials.X is symbols.X is zernike_polynomials.X
    assert harmonic_polynomials.Y is symbols.Y is zernike_polynomials.Y
    assert harmonic_polynomials.Z is symbols.Z
    assert zernike_polynomials.rho is symbols.rho
    assert symbols.X != symbols.x
    assert all(getattr(symbols, name).is_real for name in ("X", "Y", "Z", "rho"))


@pytest.mark.parametrize("name", ["x", "th", "phi"])
def test_symbols_are_real(name):
    sym = getattr(symbols, name)
    assert sym.is_real is True
    assert sym.is_positive is None  # no other assumption (θ and x can be negative)
    assert sympy.re(sym) == sym
    assert sympy.im(sym) == 0
    assert sympy.conjugate(sym) == sym
    assert sympy.Abs(sym) != sym
    # A plain Symbol with the same name is a different symbol.
    assert sympy.Symbol(sym.name) != sym


def test_real_and_imaginary_parts_simplify():
    th, phi = symbols.th, symbols.phi
    y11 = spherical_harmonic(1, 1)
    expected_re = (
        sympy.sqrt(6) * sympy.sin(th) * sympy.cos(phi) / (4 * sympy.sqrt(sympy.pi))
    )
    assert sympy.simplify(sympy.re(y11)) == expected_re
    assert sympy.simplify(sympy.re(y11) - expected_re) == 0
    expected_im = (
        sympy.sqrt(6) * sympy.sin(th) * sympy.sin(phi) / (4 * sympy.sqrt(sympy.pi))
    )
    assert sympy.simplify(sympy.im(y11) - expected_im) == 0
    # The polar Legendre functions are real expressions. (The Cartesian ones contain
    # sqrt(1 - x**2), which sympy only knows to be real for |x| <= 1, an assumption it
    # cannot express: x is just real.)
    for n in range(4):
        for m in range(-n, n + 1):
            p = associated_legendre(n, m, polar=True)
            assert sympy.im(p) == 0, (n, m)
            assert sympy.conjugate(p) == p, (n, m)
            assert sympy.im(legendre(n)) == 0, n


def test_symbolic_polar_has_no_abs_with_real_symbols():
    for n in range(7):
        for m in range(-n, n + 1):
            for expr in (
                associated_legendre(n, m, polar=True),
                spherical_harmonic(n, m),
                legendre(n, polar=True),
            ):
                assert not expr.has(sympy.Abs), (n, m, expr)
                assert not expr.has(sympy.sign), (n, m, expr)


@pytest.mark.parametrize(
    ("make", "expected"),
    [
        (lambda: legendre(4), {"x"}),
        (lambda: legendre(4, polar=True), {"th"}),
        (lambda: associated_legendre(4, 3), {"x"}),
        (lambda: associated_legendre(4, -1, polar=True), {"th"}),
        (lambda: spherical_harmonic(3, 2), {"th", "phi"}),
        (lambda: spherical_harmonic(3, 0), {"th"}),
        (lambda: legendre_def(4, store=False), {"x"}),
        (lambda: legendre_rec(4, store=False), {"x"}),
        (lambda: legendre_exp(4), {"x"}),
        (lambda: associated_legendre_def(4, 3, store=False), {"x"}),
        (lambda: associated_legendre_rec(4, 3, store=False), {"x"}),
        (lambda: associated_legendre_rec_alt(4, 3), {"x"}),
        (lambda: associated_legendre_rec_alt(4, 3, polar=True), {"th"}),
    ],
    ids=[
        "legendre",
        "legendre-polar",
        "associated_legendre",
        "associated_legendre-polar",
        "spherical_harmonic",
        "spherical_harmonic-m0",
        "legendre_def",
        "legendre_rec",
        "legendre_exp",
        "associated_legendre_def",
        "associated_legendre_rec",
        "associated_legendre_rec_alt",
        "associated_legendre_rec_alt-polar",
    ],
)
def test_returned_expressions_use_public_symbols(make, expected):
    expr = sympy.sympify(make())
    assert expr.free_symbols == {getattr(symbols, name) for name in expected}


def test_substitution_with_public_symbols():
    assert legendre(2).subs(symbols.x, 1) == 1
    assert legendre(3, polar=True).subs(symbols.th, 0) == 1
    assert associated_legendre(2, 1).subs(
        symbols.x, sympy.Rational(3, 5)
    ) == sympy.Rational(36, 25)
    y = spherical_harmonic(1, 1).subs({symbols.th: sympy.pi / 2, symbols.phi: 0})
    assert sympy.simplify(y - sympy.sqrt(3 / (8 * sympy.pi))) == 0


def _fill_caches():
    legendre_rec(8, store=True)
    legendre_def(4, store=True)
    associated_legendre_def(5, 3, store=True)
    associated_legendre_rec(5, 2, store=True)
    # The symbolic variants compile their expressions to evaluate them.
    legendre_rec(5, at=0.3)
    associated_legendre_rec_alt(4, 3, at=0.3)


def test_clear_cache_empties_the_stores():
    _fill_caches()
    assert len(legendre_store.recursion) > 2 and len(legendre_store.definition) > 2
    assert ass_legendre_store.definition and ass_legendre_store.recursion
    assert _compiled.cache_info().currsize > 0

    clear_cache()

    assert len(legendre_store.recursion) == 2 and len(legendre_store.definition) == 2
    assert ass_legendre_store.definition == {} and ass_legendre_store.recursion == {}
    assert _compiled.cache_info().currsize == 0


def test_results_unchanged_after_clear_cache():
    before = (
        legendre_rec(7, store=True),
        associated_legendre_def(6, 4, store=True),
        legendre_rec(6, at=np.array([0.1, 0.5])),
    )
    clear_cache()
    after = (
        legendre_rec(7, store=True),
        associated_legendre_def(6, 4, store=True),
        legendre_rec(6, at=np.array([0.1, 0.5])),
    )
    assert sympy.expand(before[0] - after[0]) == 0
    assert sympy.expand(before[1] - after[1]) == 0
    np.testing.assert_array_equal(before[2], after[2])
    clear_cache()


_THREADED_SCRIPT = r"""
import math, random, sys, threading
sys.setswitchinterval(1e-5)
import sympy
import polyharmonics as ph
from polyharmonics.symbols import x

def reference(n):  # 2^-n sum_k (-1)^k C(n,k) C(2n-2k,n) x^(n-2k), no sympy factorial
    return sum(
        sympy.Rational((-1) ** k * math.comb(n, k) * math.comb(2 * n - 2 * k, n), 2**n)
        * x ** (n - 2 * k)
        for k in range(n // 2 + 1)
    )

results = []
def worker(seed):
    rng = random.Random(seed)
    for _ in range(100):
        n = rng.randrange(30)
        results.append((n, ph.legendre(n)))

threads = [threading.Thread(target=worker, args=(i,)) for i in range(4)]
for t in threads:
    t.start()
for t in threads:
    t.join()
# Each distinct (n, P_n) result is checked once (the 400 calls give few distinct ones).
references = {n: reference(n) for n in {n for n, _ in results}}
bad = sum(sympy.expand(value - references[n]) != 0 for n, value in set(results))
bad += sum(int(sympy.factorial(k)) != math.factorial(k) for k in range(80))
print(bad)
"""


def test_concurrent_symbolic_calls_are_exact():
    # sympy grows factorial tables lazily and without a lock; two threads growing them
    # at once corrupted every later factorial of the process (and so the polynomials).
    # A fresh process, so that nothing has warmed the tables before the threads start.
    import subprocess
    import sys

    result = subprocess.run(
        [sys.executable, "-c", _THREADED_SCRIPT],
        capture_output=True,
        text=True,
        check=True,
        env={**__import__("os").environ, "POLYHARMONICS_DISK_CACHE": "0"},
    )
    assert result.stdout.strip() == "0", result.stdout + result.stderr
