"""Associated Legendre functions ``P_n^m``.

Convention: ``P_n^m(x) = (1 - x^2)^(m/2) d^m/dx^m P_n(x)`` for ``m >= 0`` (*without* the
Condon-Shortley phase ``(-1)^m``) and ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``. In polar
coordinates ``x = cos θ`` and ``sqrt(1 - x^2) = sin θ``.

The public entry point is :func:`associated_legendre`. The functions
``associated_legendre_def``, ``associated_legendre_rec`` and
``associated_legendre_rec_alt`` implement the symbolic methods compared by
``polyharmonics benchmark associated-legendre``.
"""

from __future__ import annotations

import threading
from math import factorial as fact
from typing import Dict, List, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Expr,
    Integer,
    Rational,
    Symbol,
    cos,
    diff,
    expand,
    factorial,
    factorial2,
    sin,
    trigsimp,
)

from . import _numeric
from ._lambdify import evaluate
from ._validation import as_degree, as_int, as_points
from .legendre_polynomials import legendre
from .symbols import th, x

__all__ = [
    "associated_legendre",
    "associated_legendre_def",
    "associated_legendre_rec",
    "associated_legendre_rec_alt",
    "ass_legendre_store",
]

_S = Symbol("_s")  # placeholder for sqrt(1 - x^2) when compiling expressions
_SQRT = (1 - x**2) ** Rational(1, 2)

_EXPAND = dict(
    deep=True,
    mul=True,
    multinomial=False,
    power_exp=False,
    power_base=False,
    log=False,
)


class AssLegendreStore:
    """Cache of intermediate results of the symbolic methods (thread-safe)."""

    def __init__(self):
        self.lock = threading.RLock()
        self.reset()

    def reset(self, definition: bool = True, recursion: bool = True) -> None:
        with self.lock:
            # Derivatives of the Legendre polynomials (``associated_legendre_def``)
            if definition:
                self.definition: Dict[int, List[Expr]] = {}
            # Functions obtained by recursion in m (``associated_legendre_rec``)
            if recursion:
                self.recursion: Dict[int, List[Expr]] = {}


ass_legendre_store = AssLegendreStore()


def _zero(eval):
    if eval is None:
        return Integer(0)
    return 0.0 if np.ndim(eval) == 0 else np.zeros_like(eval, dtype=float)


def _negative_factor(n: int, m: int, symbolic: bool):
    """Factor ``(-1)^m (n-m)!/(n+m)!`` relating ``P_n^{-m}`` and ``P_n^m`` (m >= 0)."""
    sign = 1 if m % 2 == 0 else -1
    if symbolic:
        return sign * factorial(n - m) / factorial(n + m)
    return sign * fact(n - m) / fact(n + m)


def _to_polar(fun: Expr) -> Expr:
    return trigsimp(fun.subs(_SQRT, sin(th)).subs(x, cos(th)))


def _coordinates(polar: bool, eval):
    """Return ``(x, sqrt(1 - x^2))`` at the points, or ``(cos θ, sin θ)`` if polar."""
    if polar:
        return np.cos(eval), np.sin(eval)
    with np.errstate(invalid="ignore"):
        return eval, np.sqrt(1 - np.square(eval))


def _evaluate(fun: Expr, polar: bool, eval):
    """Numeric evaluation of a symbolic expression (used by the benchmarked methods)."""
    xv, sv = _coordinates(polar, eval)
    result = evaluate(fun.subs(_SQRT, _S), (x, _S), xv, sv)
    # P_n^m = 0 at the poles for m >= 1. Expressions with 1/sqrt(1 - x^2) give 0/0 there,
    # or huge values in polar mode, where sin(π) is 1.2e-16 rather than 0: detect the
    # poles from x = ±1, which cos(θ) does return exactly.
    result = np.where(np.abs(np.asarray(xv)) == 1, 0.0, result)
    return float(result) if np.ndim(result) == 0 else result


def _finish(fun: Expr, polar: bool, eval):
    if eval is None:
        return _to_polar(fun) if polar else fun
    return _evaluate(fun, polar, eval)


def associated_legendre_def(
    n: int,
    m: int,
    polar: bool = False,
    eval: ArrayLike | None = None,
    store: bool = True,
):
    """``P_n^m`` from its definition: the m-th derivative of ``P_n``."""
    if abs(m) > n:
        return _zero(eval)
    if m < 0:
        return _negative_factor(n, -m, eval is None) * associated_legendre_def(
            n, -m, polar=polar, eval=eval, store=store
        )
    if m == 0:
        return legendre(n, polar=polar, eval=eval)

    if store:
        with ass_legendre_store.lock:
            derivatives = ass_legendre_store.definition.setdefault(n, [legendre(n)])
            for i in range(len(derivatives), m + 1):
                derivatives.append(expand(diff(derivatives[i - 1], x, 1)))
            derivative = derivatives[m]
    else:
        derivative = diff(legendre(n), x, m)
    fun = expand((1 - x**2) ** Rational(m, 2) * derivative)
    return _finish(fun, polar, eval)


def associated_legendre_rec(
    n: int,
    m: int,
    polar: bool = False,
    eval: ArrayLike | None = None,
    store: bool = True,
):
    """``P_n^m`` from the recursion in the order m.

    ``P_n^m = 2(m-1) x / sqrt(1-x^2) P_n^{m-1} - (n+m-1)(n-m+2) P_n^{m-2}``.

    The recursion divides by ``sqrt(1 - x^2)``, so its numeric values lose relative
    precision near the poles (``x = ±1``); use :func:`associated_legendre` for accurate
    values.
    """
    if abs(m) > n:
        return _zero(eval)
    if m < 0:
        return _negative_factor(n, -m, eval is None) * associated_legendre_rec(
            n, -m, polar=polar, eval=eval, store=store
        )
    if m <= 1:
        return associated_legendre_def(n, m, polar=polar, eval=eval, store=store)

    if store:
        with ass_legendre_store.lock:
            funs = ass_legendre_store.recursion.setdefault(
                n,
                [
                    associated_legendre_def(n, 0, store=store),
                    associated_legendre_def(n, 1, store=store),
                ],
            )
            for i in range(len(funs), m + 1):
                funs.append(
                    expand(
                        2 * (i - 1) * x * (1 - x**2) ** Rational(-1, 2) * funs[i - 1]
                        - (n + i - 1) * (n - i + 2) * funs[i - 2],
                        **_EXPAND,
                    )
                )
            fun = funs[m]
        return _finish(fun, polar, eval)

    if eval is None:
        prev_fun = associated_legendre_def(n, 0, store=False)
        curr_fun = associated_legendre_def(n, 1, store=False)
        for i in range(2, m + 1):
            prev_fun, curr_fun = (
                curr_fun,
                expand(
                    2 * (i - 1) * x * (1 - x**2) ** Rational(-1, 2) * curr_fun
                    - (n + i - 1) * (n - i + 2) * prev_fun,
                    **_EXPAND,
                ),
            )
        return _to_polar(curr_fun) if polar else curr_fun

    # Numeric recursion on the values.
    xv, sv = _coordinates(polar, np.asarray(eval, dtype=float))
    prev_val = _numeric.legendre_p(n, xv)
    curr_val = _numeric.assoc_legendre_p(n, 1, xv, sv)
    with np.errstate(all="ignore"):
        for i in range(2, m + 1):
            prev_val, curr_val = (
                curr_val,
                2 * (i - 1) * xv / sv * curr_val - (n + i - 1) * (n - i + 2) * prev_val,
            )
    curr_val = np.where(np.abs(xv) == 1, 0.0, curr_val)  # poles (see _evaluate)
    return float(curr_val) if np.ndim(eval) == 0 else curr_val


def associated_legendre_rec_alt(
    n: int,
    m: int,
    polar: bool = False,
    eval: ArrayLike | None = None,
):
    """``P_n^m`` from the recursion in the degree n, starting at ``P_m^m``.

    ``(l-m+1) P_{l+1}^m = (2l+1) x P_l^m - (l+m) P_{l-1}^m`` with
    ``P_m^m = (2m-1)!! (1-x^2)^(m/2)``.
    """
    if abs(m) > n:
        return _zero(eval)
    if m < 0:
        return _negative_factor(n, -m, eval is None) * associated_legendre_rec_alt(
            n, -m, polar=polar, eval=eval
        )

    if eval is None:
        if m <= 1:
            return associated_legendre_def(n, m, polar=polar, store=False)
        fun: Expr = expand(factorial2(2 * m - 1) * (1 - x**2) ** Rational(m, 2), **_EXPAND)
        pos_fun: Expr = expand((2 * m + 1) * x * fun, **_EXPAND)
        for i in range(m + 1, n):
            fun, pos_fun = (
                pos_fun,
                expand(
                    ((2 * i + 1) * x * pos_fun - (i + m) * fun) / (i - m + 1), **_EXPAND
                ),
            )
        if n == m:
            pos_fun = fun
        return _to_polar(pos_fun) if polar else pos_fun

    # Numeric recursion on the values. P_m^m is built step by step so that it only
    # overflows when the true value does (never inf * 0).
    xv, sv = _coordinates(polar, np.asarray(eval, dtype=float))
    with np.errstate(all="ignore"):  # overflow to inf is the true value here
        val = np.ones(np.shape(xv))
        for k in range(1, m + 1):
            val = val * ((2 * k - 1) * sv)
        pos_val = (2 * m + 1) * xv * val
        for i in range(m + 1, n):
            val, pos_val = (
                pos_val,
                ((2 * i + 1) * xv * pos_val - (i + m) * val) / (i - m + 1),
            )
    if n == m:
        pos_val = val
    return float(pos_val) if np.ndim(eval) == 0 else pos_val


@overload
def associated_legendre(
    n: SupportsIndex, m: SupportsIndex, *, polar: bool = ..., eval: None = ...
) -> Expr: ...
@overload
def associated_legendre(
    n: SupportsIndex, m: SupportsIndex, *, polar: bool = ..., eval: float
) -> float: ...
@overload
def associated_legendre(
    n: SupportsIndex, m: SupportsIndex, *, polar: bool = ..., eval: ArrayLike
) -> float | NDArray[np.float64]: ...
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    *,
    polar: bool = False,
    eval: ArrayLike | None = None,
) -> Expr | float | NDArray[np.float64]:
    """
    Associated Legendre function ``P_n^m``.

    Uses ``P_n^m(x) = (1 - x^2)^(m/2) d^m/dx^m P_n(x)`` for ``m >= 0``, **without** the
    Condon-Shortley phase ``(-1)^m`` (multiply by ``(-1)^m`` to compare with
    ``scipy.special.lpmv``), and ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``.

    Args:
        n (int): The degree. An integer greater than or equal to 0.
        m (int): The order. Any integer; ``P_n^m = 0`` when ``|m| > n``.
        polar (bool): Keyword-only. If True, use ``x = cos θ`` and
            ``sqrt(1 - x^2) = sin θ``: the expression is returned in terms of ``θ`` and
            ``eval`` is interpreted as θ in radians.
        eval (float, array-like, None): Keyword-only. The point(s) where the function is
            evaluated. If None (default) the symbolic expression is returned. Without
            ``polar`` the points must lie in ``[-1, 1]`` when ``m != 0``.

    Returns:
        A sympy expression if ``eval`` is None, a ``float`` if ``eval`` is a number, or a
        float ``numpy.ndarray`` with the shape of ``eval``.

    Numeric evaluation uses a normalized recurrence in floating point: it is accurate
    and fast and does not overflow for high degrees unless the value itself does.

    Examples:
        >>> associated_legendre(1, 0)
        x
        >>> associated_legendre(1, 1, polar=True)
        sin(θ)
        >>> associated_legendre(2, 1, eval=0.5)
        1.299038105676658
        >>> associated_legendre(1, 2)
        0
    """
    n = as_degree(n)
    m = as_int(m, "m")
    if eval is None:
        if abs(m) > n:
            return Integer(0)
        if m != 0 and n / abs(m) < 8:
            return associated_legendre_rec_alt(n, m, polar=polar)
        return associated_legendre_def(n, m, polar=polar)

    points, is_scalar = as_points(eval, "eval")
    xv: float | np.ndarray
    sv: float | np.ndarray | None
    if polar:
        xv, sv = np.cos(points), np.sin(points)
    else:
        if m != 0 and np.any(np.abs(points) > 1):
            raise ValueError(
                "eval must lie in [-1, 1] when m != 0 (use polar=True to pass angles)"
            )
        xv, sv = points, None
    values = _numeric.assoc_legendre_p(n, m, xv, sv)
    return float(values) if is_scalar else values
