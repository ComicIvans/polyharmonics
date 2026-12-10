"""Associated Legendre functions ``P_n^m``.

Convention: ``P_n^m(x) = (1 - x^2)^(m/2) d^m/dx^m P_n(x)`` for ``m >= 0`` (*without* the
Condon-Shortley phase ``(-1)^m``) and ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``. In polar
coordinates ``x = cos θ`` and ``sqrt(1 - x^2) = sin θ``, so that the polar expressions are
``sin(θ)^|m|`` times a polynomial in ``cos θ``, valid for every real θ.

The public entry point is :func:`associated_legendre`. The functions
``associated_legendre_def``, ``associated_legendre_rec`` and
``associated_legendre_rec_alt`` implement the symbolic methods compared by
``polyharmonics benchmark associated-legendre``.
"""

from __future__ import annotations

import math
import threading
from math import factorial as fact
from typing import Any, Dict, List, Literal, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Expr,
    Integer,
    Mul,
    Poly,
    Rational,
    Symbol,
    cos,
    diff,
    div,
    expand,
    factorial,
    factorial2,
    sin,
    sqrt,
)

from . import _disk_cache, _exact, _mp, _numeric
from ._derivatives import (
    Wrt,
    check_diff_n,
    check_wrt,
    kernel_factor,
    symbolic_derivatives,
    theta_to_x,
    x_pole_limits,
)
from ._lambdify import evaluate
from ._mp import map_points, round_result
from ._validation import (
    Backend,
    as_complex_points,
    as_degree,
    as_int,
    as_mp_points,
    as_points,
    as_sympy_points,
    check_backend,
    check_branch_cut,
    check_dps,
    check_verify,
)
from .conventions import (
    Norm,
    _kernel_scale,
    check_csphase,
    check_normalization,
    check_polar,
    csphase_factor,
    legendre_normalization,
)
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
    """Cache of intermediate results of the symbolic methods.

    Its methods are thread-safe (they hold ``lock``); concurrent symbolic calls are also
    safe because :mod:`polyharmonics._symbolic` fills SymPy's lazily grown tables.
    """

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


def _zero(at):
    if at is None:
        return Integer(0)
    return 0.0 if np.ndim(at) == 0 else np.zeros_like(at, dtype=float)


def _negative_factor(n: int, m: int, symbolic: bool):
    """Factor ``(-1)^m (n-m)!/(n+m)!`` relating ``P_n^{-m}`` and ``P_n^m`` (m >= 0)."""
    sign = 1 if m % 2 == 0 else -1
    if symbolic:
        return sign * factorial(n - m) / factorial(n + m)
    return sign * fact(n - m) / fact(n + m)


def _scaled(factor, value):
    """``factor * value``. A polar expression stays ``sin(θ)^m`` times a polynomial."""
    if not isinstance(value, Expr) or not value.has(th):
        return factor * value
    sin_m = Mul(*[f for f in Mul.make_args(value) if f.as_base_exp()[0] == sin(th)])
    return sin_m * expand(factor * value / sin_m)


def _polar(q: Expr, m: int) -> Expr:
    """Polar form ``sin(θ)^m Q(cos θ)`` of ``P_n^m = (1 - x^2)^(m/2) Q(x)`` (m >= 0).

    It is built directly from the polynomial ``Q`` instead of substituting
    ``sqrt(1 - x^2) = sin θ`` and simplifying: the result has no ``sqrt`` or ``Abs`` and
    is valid for every real θ (``sin θ`` keeps its sign outside ``[0, π]``).
    """
    return sin(th) ** m * expand(q).subs(x, cos(th))


def _rec_polynomial(n: int, m: int) -> Expr:
    """``Q`` such that ``P_n^m = (1 - x^2)^(m/2) Q(x)``, by the recursion in m (m >= 1).

    With ``P_n^i = (1 - x^2)^(i/2) Q_i`` the recursion of :func:`associated_legendre_rec`
    becomes ``(1 - x^2) Q_i = 2(i-1) x Q_{i-1} - (n+i-1)(n-i+2) Q_{i-2}``, an exact
    polynomial division.
    """
    one_minus_x2 = Poly(1 - x**2, x)
    prev_q = Poly(legendre(n), x)
    curr_q = prev_q.diff(x)
    for i in range(2, m + 1):
        numerator = 2 * (i - 1) * Poly(x, x) * curr_q - (n + i - 1) * (n - i + 2) * prev_q
        quotient, remainder = div(numerator, one_minus_x2)
        if not remainder.is_zero:  # pragma: no cover - would be a bug
            raise ArithmeticError(f"inexact division computing P_{n}^{i}")
        prev_q, curr_q = curr_q, quotient
    return curr_q.as_expr()


def _rec_alt_polynomial(n: int, m: int) -> Expr:
    """``Q`` such that ``P_n^m = (1 - x^2)^(m/2) Q(x)``, by the recursion in n (m >= 0).

    ``Q_m = (2m-1)!!``, ``Q_{m+1} = (2m+1) x Q_m`` and
    ``(l-m+1) Q_{l+1} = (2l+1) x Q_l - (l+m) Q_{l-1}``.
    """
    q: Expr = Integer(factorial2(2 * m - 1))
    if n == m:
        return q
    pos_q: Expr = (2 * m + 1) * x * q
    for i in range(m + 1, n):
        q, pos_q = (
            pos_q,
            expand(((2 * i + 1) * x * pos_q - (i + m) * q) / (i - m + 1), **_EXPAND),
        )
    return pos_q


def _coordinates(polar: bool, at):
    """Return ``(x, sqrt(1 - x^2))`` at the points, or ``(cos θ, sin θ)`` if polar."""
    if polar:
        return np.cos(at), np.sin(at)
    return at, _numeric.sin_from_cos(at)


def _evaluate(fun: Expr, polar: bool, at):
    """Numeric evaluation of a symbolic expression (used by the benchmarked methods)."""
    xv, sv = _coordinates(polar, at)
    result = evaluate(fun.subs(_SQRT, _S), (x, _S), xv, sv)
    # P_n^m = 0 at the poles for m >= 1. Expressions with 1/sqrt(1 - x^2) give 0/0 there,
    # or huge values in polar mode, where sin(π) is 1.2e-16 rather than 0: detect the
    # poles from x = ±1, which cos(θ) does return exactly.
    result = np.where(np.abs(np.asarray(xv)) == 1, 0.0, result)
    return float(result) if np.ndim(result) == 0 else result


def _finish(fun: Expr, polar: bool, at):
    """Cartesian expression or numeric values (polar expressions are built apart)."""
    if at is None:
        return fun
    return _evaluate(fun, polar, at)


def associated_legendre_def(
    n: int,
    m: int,
    /,
    polar: bool = False,
    at: ArrayLike | None = None,
    store: bool = True,
):
    """``P_n^m`` from its definition: the m-th derivative of ``P_n``."""
    if abs(m) > n:
        return _zero(at)
    if m < 0:
        return _scaled(
            _negative_factor(n, -m, at is None),
            associated_legendre_def(n, -m, polar=polar, at=at, store=store),
        )
    if m == 0:
        return legendre(n, polar=polar, at=at)

    if store:
        with ass_legendre_store.lock:
            derivatives = ass_legendre_store.definition.setdefault(n, [legendre(n)])
            for i in range(len(derivatives), m + 1):
                derivatives.append(expand(diff(derivatives[i - 1], x, 1)))
            derivative = derivatives[m]
    else:
        derivative = diff(legendre(n), x, m)
    if polar and at is None:
        return _polar(derivative, m)
    fun = expand((1 - x**2) ** Rational(m, 2) * derivative)
    return _finish(fun, polar, at)


def associated_legendre_rec(
    n: int,
    m: int,
    /,
    polar: bool = False,
    at: ArrayLike | None = None,
    store: bool = True,
):
    """``P_n^m`` from the recursion in the order m.

    ``P_n^m = 2(m-1) x / sqrt(1-x^2) P_n^{m-1} - (n+m-1)(n-m+2) P_n^{m-2}``.

    The recursion divides by ``sqrt(1 - x^2)``, so its numeric values lose relative
    precision near the poles (``x = ±1``); use :func:`associated_legendre` for accurate
    values.
    """
    if abs(m) > n:
        return _zero(at)
    if m < 0:
        return _scaled(
            _negative_factor(n, -m, at is None),
            associated_legendre_rec(n, -m, polar=polar, at=at, store=store),
        )
    if m <= 1:
        return associated_legendre_def(n, m, polar=polar, at=at, store=store)
    if polar and at is None:
        return _polar(_rec_polynomial(n, m), m)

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
        return _finish(fun, polar, at)

    if at is None:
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
        return curr_fun

    # Numeric recursion on the values.
    xv, sv = _coordinates(polar, np.asarray(at, dtype=float))
    prev_val = _numeric.legendre_p(n, xv)
    curr_val = _numeric.assoc_legendre_p(n, 1, xv, sv)
    with np.errstate(all="ignore"):
        for i in range(2, m + 1):
            prev_val, curr_val = (
                curr_val,
                2 * (i - 1) * xv / sv * curr_val - (n + i - 1) * (n - i + 2) * prev_val,
            )
    curr_val = np.where(np.abs(xv) == 1, 0.0, curr_val)  # poles (see _evaluate)
    return float(curr_val) if np.ndim(at) == 0 else curr_val


def associated_legendre_rec_alt(
    n: int,
    m: int,
    /,
    polar: bool = False,
    at: ArrayLike | None = None,
):
    """``P_n^m`` from the recursion in the degree n, starting at ``P_m^m``.

    ``(l-m+1) P_{l+1}^m = (2l+1) x P_l^m - (l+m) P_{l-1}^m`` with
    ``P_m^m = (2m-1)!! (1-x^2)^(m/2)``.
    """
    if abs(m) > n:
        return _zero(at)
    if m < 0:
        return _scaled(
            _negative_factor(n, -m, at is None),
            associated_legendre_rec_alt(n, -m, polar=polar, at=at),
        )

    if at is None:
        if m <= 1:
            return associated_legendre_def(n, m, polar=polar, store=False)
        if polar:
            return _polar(_rec_alt_polynomial(n, m), m)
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
        return pos_fun

    # Numeric recursion on the values. P_m^m is built step by step so that it only
    # overflows when the true value does (never inf * 0).
    xv, sv = _coordinates(polar, np.asarray(at, dtype=float))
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
    return float(pos_val) if np.ndim(at) == 0 else pos_val


def _normalized_symbolic(
    n: int, m: int, polar: bool, csphase: bool, normalization: Norm
) -> Expr:
    """Symbolic ``P_n^m`` in the requested convention (``|m| <= n``)."""
    if m != 0 and n / abs(m) < 8:
        method = associated_legendre_rec_alt
    else:
        method = associated_legendre_def
    return _assemble_symbolic(
        n, m, polar, csphase, normalization, method(n, abs(m), polar=polar)
    )


def _assemble_symbolic(
    n: int, m: int, polar: bool, csphase: bool, normalization: Norm, base: Expr
) -> Expr:
    """``P_n^m`` in the requested convention from ``base``, the unnormalized
    ``P_n^{|m|}`` (polar or Cartesian expression)."""
    sign = csphase_factor(m, csphase)
    a = abs(m)
    if normalization == "unnormalized":
        if m < 0:
            base = _scaled(_negative_factor(n, a, True), base)
        return base if sign == 1 else _scaled(Integer(sign), base)
    # Normalized: P̄_n^{-a} = (-1)^a P̄_n^a, with the factor of the positive order.
    if m < 0 and a % 2:
        sign = -sign
    factor = sign * legendre_normalization(n, a, normalization)
    if polar:
        return _scaled(factor, base)
    return expand(factor * base, **_EXPAND)


def _normalized_numeric(
    n: int,
    m: int,
    xv: float | np.ndarray,
    sv: float | np.ndarray | None,
    csphase: bool,
    normalization: Norm,
) -> np.ndarray:
    """Numeric ``P_n^m`` in the requested convention."""
    sign = csphase_factor(m, csphase)
    a = abs(m)
    if normalization == "unnormalized" or a > n:
        values = _numeric.assoc_legendre_p(n, m, xv, sv)
        return values if sign == 1 else -values
    if m < 0 and a % 2:
        sign = -sign
    if a == 0:
        # Bonnet's recurrence, also valid for |x| > 1 in Cartesian mode.
        factor = legendre_normalization(n, 0, normalization, exact=False)
        return (sign * factor) * _numeric.legendre_p(n, xv)
    if sv is None:
        sv = _numeric.sin_from_cos(xv)
    # The kernel is sqrt((2n+1)/(4π) r) P_n^a: rescale it without unnormalizing.
    scale = _kernel_scale(n, a, normalization, "legendre")
    return _numeric.scaled_normalized_assoc_legendre(n, a, xv, sv, sign * scale)


def _numeric_derivatives(
    n: int,
    m: int,
    xv: float | np.ndarray,
    sv: float | np.ndarray,
    csphase: bool,
    normalization: Norm,
    diff_n: int,
    wrt: Wrt,
) -> list[np.ndarray]:
    """Numeric ``[P, dP, d²P][:diff_n + 1]`` in the requested convention (any m)."""
    xv = np.asarray(xv, dtype=float)
    sv = np.asarray(sv, dtype=float)
    if abs(m) > n:
        shape = np.broadcast(xv, sv).shape
        return [np.zeros(shape) for _ in range(diff_n + 1)]
    factor, order = kernel_factor(n, m, "legendre", normalization, csphase)
    results = [
        _numeric.to_float(mant, exp, factor)
        for mant, exp in _numeric.kernel_theta_derivatives(n, order, xv, sv, diff_n)
    ]
    if wrt == "x":
        d1, d2, sigma = x_pole_limits(n, np.array([m]), normalization, csphase)
        results = theta_to_x(results, xv, sv, (d1[0], d2[0], sigma[0]))
    return results


def _hobson_symbolic(n: int, m: int, csphase: bool, normalization: Norm) -> Expr:
    """Symbolic type-3 (Hobson) ``P_n^m`` in the requested convention (``|m| <= n``).

    ``P_n^a = (x - 1)^(a/2) (x + 1)^(a/2) d^a P_n/dx^a`` for ``a >= 0``, written with
    ``sqrt(x - 1)*sqrt(x + 1)`` for odd ``a`` (the branch of DLMF, scipy and mpmath),
    and ``P_n^{-a} = (n-a)!/(n+a)! P_n^a`` (no ``(-1)^a``).
    """
    a = abs(m)
    if a == 0:
        q: Expr = legendre(n)
    elif n / a < 8:
        q = _rec_alt_polynomial(n, a)
    else:
        q = expand(diff(legendre(n), x, a))
    if a % 2 == 0:
        base: Expr = expand((x**2 - 1) ** (a // 2) * q)
    else:
        base = sqrt(x - 1) * sqrt(x + 1) * expand((x**2 - 1) ** ((a - 1) // 2) * q)
    sign = csphase_factor(m, csphase)
    if normalization == "unnormalized":
        factor: Expr = factorial(n - a) / factorial(n + a) if m < 0 else Integer(1)
    else:
        factor = legendre_normalization(n, a, normalization)
    return expand(sign * factor * base, **_EXPAND)


def _symbolic_value(
    n: int, m: int, polar: bool, csphase: bool, normalization: Norm, hobson: bool
) -> Expr:
    """Symbolic ``P_n^m`` (type 2, or type 3 if ``hobson``) in the requested convention."""
    if abs(m) > n:
        return Integer(0)
    if hobson:
        return _hobson_symbolic(n, m, csphase, normalization)
    return _normalized_symbolic(n, m, polar, csphase, normalization)


def _hobson_numeric(
    n: int, m: int, z: complex | np.ndarray, csphase: bool, normalization: Norm
) -> np.ndarray:
    """Numeric type-3 (Hobson) ``P_n^m(z)`` in the requested convention (complex)."""
    a = abs(m)
    if a > n:
        return np.zeros(np.shape(z), dtype=complex)
    mant, exp = _numeric.hobson_kernel(n, a, z)
    sign = csphase_factor(m, csphase)
    if normalization == "unnormalized":
        # P_n^{-a} = (n-a)!/(n+a)! P_n^a, so 1/N_n^m with the signed m (no sign).
        f_mant, f_exp = _numeric.inv_kernel_norm(n, m)
        return _numeric.hobson_to_complex(mant, exp, (sign * f_mant, f_exp))
    f_mant, f_exp = math.frexp(sign * _kernel_scale(n, a, normalization, "legendre"))
    return _numeric.hobson_to_complex(mant, exp, (f_mant, f_exp))


def _check_real_interval(points: Any, name: str) -> None:
    """Raise ``ValueError`` if a (sympy or mpmath) point lies outside ``[-1, 1]``."""
    items = points.flat if isinstance(points, np.ndarray) else (points,)
    for v in items:
        if bool(abs(v) > 1):
            raise ValueError(
                f"the points in {name} must lie in [-1, 1] when m != 0 or diff_n > 0 "
                "(use polar=True to pass angles, or branch_cut=3 for |x| > 1)"
            )


@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    wrt: Wrt = ...,
    branch_cut: Literal[2, 3] = ...,
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> Expr: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[1, 2],
    wrt: Wrt = ...,
    branch_cut: Literal[2] = ...,
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> tuple[Expr, ...]: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: float,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    wrt: Wrt = ...,
    branch_cut: Literal[2] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: float,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[1, 2],
    wrt: Wrt = ...,
    branch_cut: Literal[2] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> tuple[float, ...]: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    wrt: Wrt = ...,
    branch_cut: Literal[2] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[1, 2],
    wrt: Wrt = ...,
    branch_cut: Literal[2] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> tuple[float | NDArray[np.float64], ...]: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: Literal[False] = ...,
    at: complex,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    wrt: Wrt = ...,
    branch_cut: Literal[3],
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> complex: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: Literal[False] = ...,
    at: complex | ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    wrt: Wrt = ...,
    branch_cut: Literal[3],
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> complex | NDArray[np.complex128]: ...
@overload
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: Any = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: int = ...,
    wrt: Wrt = ...,
    branch_cut: Literal[2, 3] = ...,
    backend: Backend = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> Any: ...
def associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = False,
    at: Any = None,
    csphase: bool = False,
    normalization: Norm = "unnormalized",
    diff_n: int = 0,
    wrt: Wrt = "theta",
    branch_cut: Literal[2, 3] = 2,
    backend: Backend = "numpy",
    dps: int | None = None,
    verify: float | Literal[False] = False,
) -> Any:
    """
    Associated Legendre function ``P_n^m``.

    Uses ``P_n^m(x) = (1 - x^2)^(m/2) d^m/dx^m P_n(x)`` for ``m >= 0``, **without** the
    Condon-Shortley phase ``(-1)^m`` (pass ``csphase=True`` to include it, as
    ``scipy.special.lpmv`` does), and ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``.
    These are the Ferrers functions (``branch_cut=2``); ``branch_cut=3`` gives the
    Hobson functions for ``|x| > 1`` and complex arguments (see below).

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer; ``P_n^m = 0`` when
            ``|m| > n``.
        polar (bool): Keyword-only. If True, use ``x = cos θ`` and
            ``sqrt(1 - x^2) = sin θ``: the expression is returned in terms of ``θ``, as
            ``sin(θ)^|m|`` times a polynomial in ``cos θ`` (valid for every real θ), and
            ``at`` is interpreted as θ in radians.
        at (float, array-like, None): Keyword-only. The point(s) where the function is
            evaluated. If None (default) the symbolic expression is returned. Without
            ``polar`` the points must lie in ``[-1, 1]`` when ``m != 0`` (unless
            ``branch_cut=3``, which also accepts complex points).
        csphase (bool): Keyword-only. If True, multiply by the Condon-Shortley phase
            ``(-1)^m`` (for every m). Default False.
        normalization (str): Keyword-only. ``"unnormalized"`` (default), or
            ``"orthonormal"`` (``sqrt((2n+1)/2 (n-m)!/(n+m)!) P_n^m``, orthonormal on
            ``[-1, 1]``), ``"4pi"`` (``sqrt((2-δ_m0)(2n+1)(n-m)!/(n+m)!) P_n^m``) or
            ``"schmidt"`` (``sqrt((2-δ_m0)(n-m)!/(n+m)!) P_n^m``). The factors use the
            signed m, so every normalized function satisfies
            ``P_n^{-m} = (-1)^m P_n^m``. See :mod:`polyharmonics.conventions`.
        diff_n (int): Keyword-only. 0 (default), 1 or 2. If positive, return the tuple
            ``(P, dP, d²P)`` truncated to ``diff_n + 1`` items, with the derivatives
            taken with respect to ``wrt``.
        wrt (str): Keyword-only. ``"theta"`` (default) to differentiate with respect to
            the polar angle θ, or ``"x"`` to differentiate with respect to
            ``x = cos θ``. The variable of the result (and the meaning of ``at``) is
            still set by ``polar``: without ``polar``, ``wrt="theta"`` gives ``dP/dθ``
            as a function of x, that is ``-sqrt(1 - x^2) dP/dx``.
        branch_cut (int): Keyword-only. ``2`` (default) for the Ferrers functions on
            ``[-1, 1]``, or ``3`` for the Hobson functions, defined in the complex plane
            cut along ``[-1, 1]``. As in ``scipy.special.assoc_legendre_p``.
        backend (str): Keyword-only. How ``at`` is evaluated: ``"numpy"`` (default,
            floats), ``"mpmath"`` (arbitrary precision, see ``dps``) or ``"sympy"``
            (exact). Ignored for symbolic results, except that ``"mpmath"`` needs
            ``at``.
        dps (int, None): Keyword-only. Decimal digits of the ``"mpmath"`` backend
            (None: the current ``mpmath.mp.dps``), or of the reference of ``verify``
            (None: 30).
        verify (float, False): Keyword-only. With the numpy backend, re-evaluate (a
            sample of at most 64 of) the points in mpmath and issue a
            :class:`~polyharmonics.warnings.PrecisionWarning` if the relative deviation
            of the float result exceeds this tolerance. The deviation is measured
            against the local size of the function, so its zeros give no false alarms.
            Only the function values are checked, not the derivatives.

    Returns:
        A sympy expression if ``at`` is None, a ``float`` if ``at`` is a number, or a
        float ``numpy.ndarray`` with the shape of ``at``. With ``diff_n > 0``, a tuple
        of ``diff_n + 1`` of them. With ``branch_cut=3`` the numeric values are
        ``complex`` (or a complex array). With ``backend="mpmath"``: an ``mpf`` (``mpc``
        for ``branch_cut=3``) or an object ``numpy.ndarray`` of them; with
        ``backend="sympy"``: an exact sympy number or an object array of them.

    Derivatives. The symbolic ones are ``sympy.diff`` of the expression (through the
    chain rule when ``wrt`` is not the variable of the expression; they are not
    simplified). The numeric ones use the identity (without the Condon-Shortley phase)
    ``dP_n^m/dθ = 1/2 [(n+m)(n-m+1) P_n^{m-1} - P_n^{m+1}]``, applied twice for the
    second derivative, on normalized values with an extended exponent range: they are
    exact at the poles and never divide by ``sin θ``. This identity has the opposite
    sign to the usual one with the Condon-Shortley phase. With ``wrt="x"``,
    ``dP/dx = -(1/sin θ) dP/dθ`` and
    ``d²P/dx² = (d²P/dθ² - x/sin θ dP/dθ)/sin² θ``; at ``x = ±1`` exactly (``θ = 0``
    or ``π``) the exact limits are returned: finite for ``|m| = 0, 2, 4``, ``±inf``
    for ``|m| = 1`` (first and second derivatives) and ``|m| = 3`` (second), and 0
    otherwise. Close to ``x = ±1`` the x-derivatives lose relative accuracy (about
    ``1e-16 / sin² θ`` for the second one). Numeric derivatives require the points to
    lie in ``[-1, 1]`` (or ``polar=True``), also for ``m = 0``. They are not available
    with ``branch_cut=3`` or ``backend="mpmath"``.

    Numeric evaluation uses a normalized recurrence in floating point: it is accurate
    and fast and does not overflow for high degrees unless the value itself does. The
    normalized functions are computed without going through the unnormalized ones.

    Type 3 (``branch_cut=3``). The Hobson functions are, for ``m >= 0``,
    ``P_n^m(z) = (z + 1)^(m/2) (z - 1)^(m/2) d^m/dz^m P_n(z)`` (principal powers; DLMF
    14.3.6 and 14.7.11), analytic off ``[-1, 1]``, and
    ``P_n^{-m} = (n-m)!/(n+m)! P_n^m`` (DLMF 14.9.13, **no** ``(-1)^m``). Without
    ``csphase`` they are exactly ``scipy.special.assoc_legendre_p(n, m, z,
    branch_cut=3)`` and ``mpmath.legenp(n, m, z, type=3)`` for every m (no phase
    correction, unlike type 2, where scipy includes the Condon-Shortley phase); the
    normalizations multiply them by the same factors as the Ferrers functions (with the
    signed m), so the normalized ones satisfy ``P_n^{-m} = P_n^m``. On the cut, a real
    ``x`` in ``(-1, 1)`` is taken as ``x + i0`` (as mpmath does; a complex input with
    imaginary part ``-0.0`` gives the lower side in the numpy backend), and the two
    types are related by ``P_n^m(x + i0) [type 3] = i^m P_n^m(x) [type 2]`` for every
    integer m, with the Ferrers functions of this package (with the Condon-Shortley
    phase the factor is ``(-i)^m``, DLMF 14.23.4). The symbolic expression uses
    ``sqrt(x - 1)*sqrt(x + 1)`` for odd ``|m|``: it agrees with the numeric values
    everywhere, whereas ``sqrt(x**2 - 1)`` would have the opposite sign for
    ``Re x < 0``. The numeric values come from the normalized forward recurrence in the
    degree (stable, since ``P_n^m`` is the dominant solution off the cut) with an
    extended exponent range, so they only overflow when the true value does.

    Backends. ``backend="mpmath"`` applies the same normalized recurrences to mpmath
    numbers, with ``dps`` plus some guard digits inside ``mpmath.workdps`` (the global
    ``mp.dps`` is restored afterwards, and concurrent calls from several threads are
    serialized by a lock), and rounds the result to ``dps`` digits. It is about
    10^3 to 10^4 times slower than numpy: use it as a reference. Its points can be
    int, float (taken exactly), ``Fraction``, ``Decimal``, numeric strings such as
    ``"0.1"`` (parsed at the working precision), mpmath numbers and real sympy numbers
    (``pi/4``). ``backend="sympy"`` evaluates the recurrence exactly on sympy numbers:
    floats are converted exactly (``0.5`` is ``1/2``; use ``Rational(1, 10)`` or
    ``"0.1"`` for decimal values), and sympy numbers such as ``sqrt(2)/2`` or
    ``pi/3`` stay exact.

    Examples:
        >>> associated_legendre(1, 0)
        x
        >>> associated_legendre(1, 1, polar=True)
        sin(θ)
        >>> associated_legendre(3, 2, polar=True)
        15*sin(θ)**2*cos(θ)
        >>> associated_legendre(2, 1, at=0.5)
        1.299038105676658
        >>> associated_legendre(1, 2)
        0
        >>> associated_legendre(1, 1, polar=True, csphase=True)
        -sin(θ)
        >>> associated_legendre(2, 1, polar=True, normalization="orthonormal")
        sqrt(15)*sin(θ)*cos(θ)/2
        >>> associated_legendre(2, -1, normalization="schmidt", at=0.5)
        -0.75
        >>> associated_legendre(1000, 500, normalization="4pi", at=0.3)
        0.5317100795386908
        >>> associated_legendre(2, 1, polar=True, diff_n=1)
        (3*sin(θ)*cos(θ), -3*sin(θ)**2 + 3*cos(θ)**2)
        >>> associated_legendre(2, 0, at=0.5, diff_n=2, wrt="x")
        (-0.125, 1.5, 3.0)
        >>> associated_legendre(1, 1, polar=True, at=0.0, diff_n=1)
        (0.0, 1.0)
        >>> associated_legendre(2, 1, at="1/2", backend="sympy")
        3*sqrt(3)/4
        >>> from mpmath import nstr
        >>> nstr(associated_legendre(1000, 3, at="0.5", backend="mpmath", dps=30), 30)
        '19244007.8510250750708290329614'
        >>> associated_legendre(2, 1, branch_cut=3)
        3*x*sqrt(x - 1)*sqrt(x + 1)
        >>> associated_legendre(2, 1, at=2.0, branch_cut=3)
        (10.392304845413262+0j)
        >>> associated_legendre(2, 1, at=0.5, branch_cut=3)
        1.2990381056766578j
    """
    n = as_degree(n)
    m = as_int(m, "m")
    polar = check_polar(polar)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    diff_n = check_diff_n(diff_n)
    wrt = check_wrt(wrt)
    hobson = check_branch_cut(branch_cut) == 3
    backend = check_backend(backend)
    tolerance = check_verify(verify, backend)
    dps = check_dps(dps, backend, tolerance)
    if hobson and polar:
        raise ValueError("branch_cut=3 cannot be combined with polar=True")
    if hobson and diff_n:
        raise ValueError("derivatives (diff_n > 0) are not available with branch_cut=3")
    if at is None:
        if backend == "mpmath" or tolerance is not None:
            raise ValueError("backend='mpmath' and verify need evaluation points (at=...)")
        key = (n, m, polar, csphase, normalization, hobson)

        def value() -> Expr:
            return _disk_cache.cached(
                "associated_legendre",
                key,
                lambda: _symbolic_value(n, m, polar, csphase, normalization, hobson),
            )

        if diff_n == 0:
            return value()
        return _disk_cache.cached(
            "associated_legendre_diff",
            (*key, diff_n, wrt),
            lambda: symbolic_derivatives(value(), polar, wrt, diff_n),
        )

    check_interval = not polar and not hobson and (m != 0 or diff_n > 0)
    if backend == "mpmath":
        if diff_n:
            raise ValueError(
                "derivatives (diff_n > 0) are not available with backend='mpmath'"
            )
        with _mp.precision(dps, n) as out_dps:
            mp_points, _ = as_mp_points(at, "at", allow_complex=hobson)
            if check_interval:
                _check_real_interval(mp_points, "at")
            mp_values = map_points(
                lambda v: _mp.assoc_legendre_point(
                    n, m, v, polar, csphase, normalization, hobson
                )[0],
                mp_points,
            )
            return round_result(mp_values, out_dps)
    if backend == "sympy":
        exact_points, _ = as_sympy_points(at, "at", allow_complex=hobson)
        if check_interval:
            _check_real_interval(exact_points, "at")
        if diff_n:
            variable = th if polar else x
            expressions = associated_legendre(
                n,
                m,
                polar=polar,
                csphase=csphase,
                normalization=normalization,
                diff_n=diff_n,
                wrt=wrt,
            )
            return tuple(
                map_points(lambda v, e=e: e.subs(variable, v), exact_points)
                for e in expressions
            )
        return map_points(
            lambda v: _exact.assoc_legendre(n, m, v, polar, csphase, normalization, hobson),
            exact_points,
        )

    def reference(v: Any) -> tuple[Any, Any]:
        return _mp.assoc_legendre_point(n, m, v, polar, csphase, normalization, hobson)

    label = f"associated_legendre({n}, {m})"
    if hobson:
        z, z_scalar = as_complex_points(at, "at")
        complex_values = _hobson_numeric(n, m, z, csphase, normalization)
        if tolerance is not None:
            _mp.verify(complex_values, (z,), reference, tolerance, dps, n, label)
        return complex(complex_values) if z_scalar else complex_values

    points, is_scalar = as_points(at, "at")
    xv: float | np.ndarray
    sv: float | np.ndarray | None
    if polar:
        xv, sv = np.cos(points), np.sin(points)
    else:
        if check_interval and np.any(np.abs(points) > 1):
            raise ValueError(
                "the points in at must lie in [-1, 1] when m != 0 or diff_n > 0 "
                "(use polar=True to pass angles, or branch_cut=3 for |x| > 1)"
            )
        xv, sv = points, None
    if diff_n == 0:
        values = _normalized_numeric(n, m, xv, sv, csphase, normalization)
        if tolerance is not None:
            _mp.verify(values, (points,), reference, tolerance, dps, n, label)
        return float(values) if is_scalar else values
    if sv is None:
        sv = _numeric.sin_from_cos(xv)
    results = _numeric_derivatives(n, m, xv, sv, csphase, normalization, diff_n, wrt)
    if tolerance is not None:
        _mp.verify(results[0], (points,), reference, tolerance, dps, n, label)
    if is_scalar:
        return tuple(float(r) for r in results)
    return tuple(results)
