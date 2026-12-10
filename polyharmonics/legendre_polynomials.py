"""Legendre polynomials ``P_n``.

The public entry point is :func:`legendre`. The functions ``legendre_def``,
``legendre_rec`` and ``legendre_exp`` implement the different symbolic methods compared
by ``polyharmonics benchmark legendre``.
"""

from __future__ import annotations

import threading
from typing import Any, List, Literal, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, Integer, Rational, cos, diff, expand, factorial, symbols

from . import _disk_cache, _exact, _mp, _numeric
from ._lambdify import evaluate
from ._mp import map_points, round_result
from ._validation import (
    Backend,
    as_degree,
    as_mp_points,
    as_points,
    as_sympy_points,
    check_backend,
    check_dps,
    check_verify,
)
from .conventions import check_polar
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
    """Cache of intermediate results of the symbolic methods.

    Its methods are thread-safe (they hold ``lock``); concurrent symbolic calls are also
    safe because :mod:`polyharmonics._symbolic` fills SymPy's lazily grown tables.
    """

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


def _evaluate(pol: Expr, at):
    """Numeric evaluation of a symbolic polynomial (used by the benchmarked methods)."""
    return evaluate(pol, (x,), at)


def _low_degree(n: int, at):
    if n == 0:
        if at is None:
            return Integer(1)
        return 1.0 if np.ndim(at) == 0 else np.ones_like(at, dtype=float)
    if at is None:
        return x
    return float(at) if np.ndim(at) == 0 else np.array(at, dtype=float)


def legendre_def(n: int, /, at: ArrayLike | None = None, store: bool = True):
    """``P_n`` from the n-th derivative of the generating function at ``t = 0``."""
    if n <= 1:
        return _low_degree(n, at)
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
    return pol if at is None else _evaluate(pol, at)


def legendre_rec(n: int, /, at: ArrayLike | None = None, store: bool = True):
    """``P_n`` from Bonnet's recursion ``n P_n = (2n-1) x P_{n-1} - (n-1) P_{n-2}``.

    With ``store=False`` and ``at`` given, the recursion is carried out directly on the
    numbers, which is the numerically stable way to evaluate ``P_n``.
    """
    if n <= 1:
        return _low_degree(n, at)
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
        return pol if at is None else _evaluate(pol, at)
    if at is not None:
        values = _numeric.legendre_p(n, np.asarray(at, dtype=float))
        return float(values) if np.ndim(at) == 0 else values
    prev_pol, curr_pol = x**0, x**1
    for i in range(2, n + 1):
        prev_pol, curr_pol = (
            curr_pol,
            expand(((2 * i - 1) * x * curr_pol - (i - 1) * prev_pol) / i, **_EXPAND),
        )
    return curr_pol


def legendre_exp(n: int, /, at: ArrayLike | None = None):
    """``P_n`` from its explicit expression as a finite sum."""
    pol: Expr = Integer(0)
    for k in range(n // 2 + 1):
        pol += (
            (-1) ** k
            * factorial(2 * n - 2 * k)
            / (2**n * factorial(k) * factorial(n - k) * factorial(n - 2 * k))
            * x ** (n - 2 * k)
        )
    return pol if at is None else _evaluate(pol, at)


def _symbolic_legendre(n: int, polar: bool) -> Expr:
    """Symbolic ``P_n`` in ``x`` (or in ``θ`` if polar)."""
    pol = legendre_exp(n)
    return pol.subs(x, cos(th)) if polar else pol


@overload
def legendre(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: None = ...,
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> Expr: ...
@overload
def legendre(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: float,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def legendre(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: ArrayLike,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def legendre(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: Any,
    backend: Literal["mpmath", "sympy"],
    dps: int | None = ...,
    verify: Literal[False] = ...,
) -> Any: ...
def legendre(
    n: SupportsIndex,
    /,
    *,
    polar: bool = False,
    at: Any = None,
    backend: Backend = "numpy",
    dps: int | None = None,
    verify: float | Literal[False] = False,
) -> Any:
    """
    Legendre polynomial of degree ``n``.

    Args:
        n (int): Positional-only. The degree of the polynomial, an integer greater than
            or equal to 0.
        polar (bool): Keyword-only. If True, use ``x = cos θ``: the expression is
            returned in terms of ``θ`` and ``at`` is interpreted as θ in radians.
        at (float, array-like, None): Keyword-only. The point(s) where the polynomial
            is evaluated. If None (default) the symbolic expression is returned.
        backend (str): Keyword-only. How ``at`` is evaluated: ``"numpy"`` (default,
            floats), ``"mpmath"`` (arbitrary precision, ``dps`` digits) or ``"sympy"``
            (exact). See :func:`~polyharmonics.associated_legendre` for the accepted
            inputs and the returned types.
        dps (int, None): Keyword-only. Decimal digits of the ``"mpmath"`` backend
            (None: the current ``mpmath.mp.dps``), or of the reference of ``verify``
            (None: 30).
        verify (float, False): Keyword-only. With the numpy backend, re-evaluate (a
            sample of at most 64 of) the points in mpmath and issue a
            :class:`~polyharmonics.warnings.PrecisionWarning` if the relative deviation
            exceeds this tolerance.

    Returns:
        A sympy expression in ``x`` (or ``θ``) if ``at`` is None, a ``float`` if
        ``at`` is a number, or a float ``numpy.ndarray`` with the shape of ``at``. With
        ``backend="mpmath"`` an ``mpf`` (or an object array of them), with
        ``backend="sympy"`` an exact sympy number (or an object array of them).

    Numeric evaluation uses Bonnet's recurrence in floating point, so it is accurate
    and fast for any degree (it never evaluates the symbolic expression).

    Examples:
        >>> legendre(0)
        1
        >>> legendre(2)
        3*x**2/2 - 1/2
        >>> legendre(2, at=0.5)
        -0.125
        >>> legendre(1, polar=True)
        cos(θ)
        >>> legendre(3, at="1/3", backend="sympy")
        -11/27
        >>> legendre(3, at="0.1", backend="mpmath", dps=25)
        mpf('-0.1475000000000000000000000014')
    """
    n = as_degree(n)
    polar = check_polar(polar)
    backend = check_backend(backend)
    tolerance = check_verify(verify, backend)
    dps = check_dps(dps, backend, tolerance)
    if at is None:
        if backend == "mpmath" or tolerance is not None:
            raise ValueError("backend='mpmath' and verify need evaluation points (at=...)")
        return _disk_cache.cached(
            "legendre", (n, polar), lambda: _symbolic_legendre(n, polar)
        )
    if backend == "mpmath":
        with _mp.precision(dps, n) as out_dps:
            points, _ = as_mp_points(at, "at")
            values = map_points(lambda v: _mp.legendre_point(n, v, polar)[0], points)
            return round_result(values, out_dps)
    if backend == "sympy":
        points, _ = as_sympy_points(at, "at")
        return map_points(lambda v: _exact.legendre_q(n, 0, cos(v) if polar else v), points)
    points, is_scalar = as_points(at, "at")
    xv = np.cos(points) if polar else points
    values = _numeric.legendre_p(n, xv)
    if tolerance is not None:
        _mp.verify(
            values,
            (points,),
            lambda v: _mp.legendre_point(n, v, polar),
            tolerance,
            dps,
            n,
            f"legendre({n})",
        )
    return float(values) if is_scalar else values
