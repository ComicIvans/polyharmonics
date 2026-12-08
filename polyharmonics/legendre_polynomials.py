"""Legendre polynomials ``P_n``.

The public entry point is :func:`legendre`. The functions ``legendre_def``,
``legendre_rec`` and ``legendre_exp`` implement the different symbolic methods compared
by ``polyharmonics benchmark legendre``.
"""

from __future__ import annotations

import threading
from typing import List, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, Integer, Rational, cos, diff, expand, factorial, symbols

from . import _numeric
from ._lambdify import evaluate
from ._validation import as_degree, as_points
from .symbols import th, x

__all__ = ["legendre", "legendre_def", "legendre_rec", "legendre_exp", "legendre_store"]

t = symbols("t")
gen_Legendre: Expr = (1 - 2 * x * t + t**2) ** Rational(-1, 2)

_EXPAND = dict(
    deep=True,
    mul=True,
    multinomial=False,
    power_exp=False,
    power_base=False,
    log=False,
)


class LegendreStore:
    """Cache of intermediate results of the symbolic methods (thread-safe)."""

    def __init__(self):
        self.lock = threading.RLock()
        self.reset()

    def reset(self, definition: bool = True, recursion: bool = True) -> None:
        with self.lock:
            # Derivatives of the generating function (``legendre_def``)
            if definition:
                self.definition: List[Expr] = [
                    gen_Legendre,
                    -Rational(1, 2)
                    * (2 * t - 2 * x)
                    * (1 - 2 * x * t + t**2) ** Rational(-3, 2),
                ]
            # Legendre polynomials obtained by recursion (``legendre_rec``)
            if recursion:
                self.recursion: List[Expr] = [x**0, x**1]


legendre_store = LegendreStore()


def _evaluate(pol: Expr, eval):
    """Numeric evaluation of a symbolic polynomial (used by the benchmarked methods)."""
    return evaluate(pol, (x,), eval)


def _low_degree(n: int, eval):
    if n == 0:
        if eval is None:
            return Integer(1)
        return 1.0 if np.ndim(eval) == 0 else np.ones_like(eval, dtype=float)
    if eval is None:
        return x
    return float(eval) if np.ndim(eval) == 0 else np.array(eval, dtype=float)


def legendre_def(n: int, eval: ArrayLike | None = None, store: bool = True):
    """``P_n`` from the n-th derivative of the generating function at ``t = 0``."""
    if n <= 1:
        return _low_degree(n, eval)
    if store:
        with legendre_store.lock:
            for i in range(len(legendre_store.definition), n + 1):
                legendre_store.definition.append(
                    diff(legendre_store.definition[i - 1], t, 1)
                )
            derivative = legendre_store.definition[n]
    else:
        derivative = diff(gen_Legendre, t, n)
    pol = expand((1 / factorial(n)) * derivative.subs(t, 0), **_EXPAND)
    return pol if eval is None else _evaluate(pol, eval)


def legendre_rec(n: int, eval: ArrayLike | None = None, store: bool = True):
    """``P_n`` from Bonnet's recursion ``n P_n = (2n-1) x P_{n-1} - (n-1) P_{n-2}``.

    With ``store=False`` and ``eval`` given, the recursion is carried out directly on the
    numbers, which is the numerically stable way to evaluate ``P_n``.
    """
    if n <= 1:
        return _low_degree(n, eval)
    if store:
        with legendre_store.lock:
            for i in range(len(legendre_store.recursion), n + 1):
                legendre_store.recursion.append(
                    expand(
                        (
                            (2 * i - 1) * x * legendre_store.recursion[i - 1]
                            - (i - 1) * legendre_store.recursion[i - 2]
                        )
                        / i,
                        **_EXPAND,
                    ),
                )
            pol = legendre_store.recursion[n]
        return pol if eval is None else _evaluate(pol, eval)
    if eval is not None:
        values = _numeric.legendre_p(n, np.asarray(eval, dtype=float))
        return float(values) if np.ndim(eval) == 0 else values
    prev_pol, curr_pol = x**0, x**1
    for i in range(2, n + 1):
        prev_pol, curr_pol = (
            curr_pol,
            expand(((2 * i - 1) * x * curr_pol - (i - 1) * prev_pol) / i, **_EXPAND),
        )
    return curr_pol


def legendre_exp(n: int, eval: ArrayLike | None = None):
    """``P_n`` from its explicit expression as a finite sum."""
    pol: Expr = Integer(0)
    for k in range(n // 2 + 1):
        pol += (
            (-1) ** k
            * factorial(2 * n - 2 * k)
            / (2**n * factorial(k) * factorial(n - k) * factorial(n - 2 * k))
            * x ** (n - 2 * k)
        )
    return pol if eval is None else _evaluate(pol, eval)


@overload
def legendre(n: SupportsIndex, *, polar: bool = ..., eval: None = ...) -> Expr: ...
@overload
def legendre(n: SupportsIndex, *, polar: bool = ..., eval: float) -> float: ...
@overload
def legendre(
    n: SupportsIndex, *, polar: bool = ..., eval: ArrayLike
) -> float | NDArray[np.float64]: ...
def legendre(
    n: SupportsIndex,
    *,
    polar: bool = False,
    eval: ArrayLike | None = None,
) -> Expr | float | NDArray[np.float64]:
    """
    Legendre polynomial of degree ``n``.

    Args:
        n (int): The degree of the polynomial. An integer greater than or equal to 0.
        polar (bool): Keyword-only. If True, use ``x = cos θ``: the expression is
            returned in terms of ``θ`` and ``eval`` is interpreted as θ in radians.
        eval (float, array-like, None): Keyword-only. The point(s) where the polynomial
            is evaluated. If None (default) the symbolic expression is returned.

    Returns:
        A sympy expression in ``x`` (or ``θ``) if ``eval`` is None, a ``float`` if
        ``eval`` is a number, or a float ``numpy.ndarray`` with the shape of ``eval``.

    Numeric evaluation uses Bonnet's recurrence in floating point, so it is accurate
    and fast for any degree (it never evaluates the symbolic expression).

    Examples:
        >>> legendre(0)
        1
        >>> legendre(2)
        3*x**2/2 - 1/2
        >>> legendre(2, eval=0.5)
        -0.125
        >>> legendre(1, polar=True)
        cos(θ)
    """
    n = as_degree(n)
    if eval is None:
        pol = legendre_exp(n)
        return pol.subs(x, cos(th)) if polar else pol
    points, is_scalar = as_points(eval, "eval")
    if polar:
        points = np.cos(points)
    values = _numeric.legendre_p(n, points)
    return float(values) if is_scalar else values
