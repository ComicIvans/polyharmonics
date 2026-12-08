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
    assert polyharmonics.phi is symbols.phi
    assert (symbols.x.name, symbols.th.name, symbols.phi.name) == ("x", "θ", "φ")
    assert {"x", "th", "phi", "clear_cache", "symbols"} <= set(polyharmonics.__all__)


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
    legendre_rec(5, eval=0.3)
    associated_legendre_rec_alt(4, 3, eval=0.3)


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
        legendre_rec(6, eval=np.array([0.1, 0.5])),
    )
    clear_cache()
    after = (
        legendre_rec(7, store=True),
        associated_legendre_def(6, 4, store=True),
        legendre_rec(6, eval=np.array([0.1, 0.5])),
    )
    assert sympy.expand(before[0] - after[0]) == 0
    assert sympy.expand(before[1] - after[1]) == 0
    np.testing.assert_array_equal(before[2], after[2])
    clear_cache()
