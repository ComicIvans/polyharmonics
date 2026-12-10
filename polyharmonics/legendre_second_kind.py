"""Legendre functions of the second kind ``Q_n`` and ``Q_n^m``.

They are the second, non-polynomial, solution of the Legendre equation
``(1 - x^2) y'' - 2 x y' + (n(n+1) - m^2/(1 - x^2)) y = 0``. The public entry points are
:func:`legendre_q` and :func:`associated_legendre_q`.

Two families are provided, as for :func:`~polyharmonics.associated_legendre`:

``branch_cut=2`` (default): Ferrers functions, real, on ``(-1, 1)``
    ``Q_0(x) = atanh(x) = 1/2 log((1 + x)/(1 - x))``, ``Q_1(x) = x Q_0(x) - 1`` and
    Bonnet's recurrence ``(n+1) Q_{n+1} = (2n+1) x Q_n - n Q_{n-1}`` (the one of
    ``P_n``). In closed form ``Q_n = P_n Q_0 - W_{n-1}`` with the polynomial
    ``W_{n-1} = Σ_{k=1}^n P_{k-1} P_{n-k} / k`` (DLMF §14.5(ii) and §14.7). For
    ``m >= 0``, ``Q_n^m(x) = (1 - x^2)^(m/2) d^m Q_n(x)/dx^m``, **without** the
    Condon-Shortley phase, like ``P_n^m`` in this package.

``branch_cut=3``: Hobson functions, complex plane cut along ``[-1, 1]``
    ``Q_0(z) = acoth(z) = 1/2 (log(z + 1) - log(z - 1))``, the same recurrence, and
    ``Q_n^m(z) = (z + 1)^(m/2) (z - 1)^(m/2) d^m Q_n(z)/dz^m`` for ``m >= 0``
    (DLMF §14.6; principal powers). ``Q_n(z)`` decays like
    ``z^(-n-1)`` at infinity: it is the minimal solution of the recurrence.
"""

from __future__ import annotations

import math
from typing import Any, Literal, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Expr,
    Integer,
    Poly,
    Rational,
    binomial,
    cancel,
    cos,
    diff,
    expand,
    factorial,
    log,
    simplify,
    sin,
    sqrt,
)

from ._validation import as_complex_points, as_degree, as_int, as_points, check_branch_cut
from .associated_legendre_functions import associated_legendre
from .conventions import check_csphase, check_polar, csphase_factor
from .legendre_polynomials import legendre
from .symbols import th, x

__all__ = ["legendre_q", "associated_legendre_q", "check_wronskian"]

#: Construction of the polynomial ``W_{n-1}`` of the symbolic expressions: ``"rec"``
#: (Bonnet's recurrence) or ``"exp"`` (the explicit sum of products of ``P_k``).
Method = Literal["rec", "exp"]

# Forward recurrence is used for the type-3 Q_n(z) while 2 n log|z + sqrt(z^2 - 1)|
# (the logarithm of the growth of P_n/Q_n) stays below this, that is, while it loses
# at most about one digit; beyond, Q_n is computed by Miller's backward algorithm.
_FORWARD_LIMIT = math.log(10.0)
# Damping (in nepers) required from the backward recurrence: 2 (N - n) log|w| >= this.
_MILLER_DAMPING = 40.0


# ---------------------------------------------------------------------------------------
# Validation and convention factors.


def _check_order(n: int, m: int) -> None:
    """Reject ``m < -n``, where ``Q_n^m`` is not defined (DLMF §14.3, ``n + m < 0``)."""
    if m < -n:
        raise ValueError(
            f"Q_n^m is not defined for m < -n (n + m a negative integer), got n={n}, m={m}"
        )


def _check_method(method: object) -> Method:
    """Validate the ``method`` option (``"rec"`` or ``"exp"``)."""
    if not isinstance(method, str) or method not in ("rec", "exp"):
        raise ValueError(f'method must be "rec" or "exp", got {method!r}')
    return method  # type: ignore[return-value]


def _negative_order_factor(n: int, a: int) -> tuple[float, int]:
    """``(n-a)!/(n+a)!`` (``0 <= a <= n``) as ``(mantissa, exponent)`` (no overflow)."""
    product = 1
    for k in range(n - a + 1, n + a + 1):
        product *= k
    shift = max(product.bit_length() - 64, 0)
    mant, exp = math.frexp(1.0 / float(product >> shift))
    return mant, exp - shift


def _convention_factor(n: int, m: int, hobson: bool, csphase: bool) -> tuple[float, int]:
    """Factor ``c`` with ``Q_n^m = c Q_n^{|m|}``, as ``(mantissa, exponent)``.

    It includes the Condon-Shortley phase if requested and, for ``m < 0``,
    ``(-1)^m (n-m)!/(n+m)!`` (Ferrers) or ``(n-m)!/(n+m)!`` (Hobson).
    """
    sign = csphase_factor(m, csphase)
    if m >= 0:
        return float(sign) / 2, 1
    a = -m
    if not hobson and a % 2:
        sign = -sign
    mant, exp = _negative_order_factor(n, a)
    return sign * mant, exp


# ---------------------------------------------------------------------------------------
# Symbolic expressions.


def _w_polynomial(n: int, method: Method = "rec") -> Poly:
    """The polynomial ``W_{n-1}`` of ``Q_n = P_n Q_0 - W_{n-1}`` (``W_{-1} = 0``).

    ``"rec"``: Bonnet's recurrence from ``W_{-1} = 0``, ``W_0 = 1``,
    ``(k+1) W_k = (2k+1) x W_{k-1} - k W_{k-2}``. ``"exp"``: the explicit sum
    ``W_{n-1} = Σ_{k=1}^n P_{k-1} P_{n-k} / k`` (DLMF §14.7(i)).
    """
    prev, curr = Poly(0, x, domain="QQ"), Poly(1, x, domain="QQ")
    if n == 0:
        return prev
    if method == "exp":
        total = prev
        for k in range(1, n + 1):
            product = Poly(legendre(k - 1), x, domain="QQ") * Poly(
                legendre(n - k), x, domain="QQ"
            )
            total += product * Rational(1, k)
        return total
    xp = Poly(x, x, domain="QQ")
    for k in range(1, n):
        prev, curr = curr, ((2 * k + 1) * xp * curr - k * prev) * Rational(1, k + 1)
    return curr


def _rational_part(n: int, a: int, method: Method = "rec") -> tuple[Poly, int]:
    """``(N, d)`` with ``d^a/dx^a Q_n - P_n^{(a)} Q_0 = N / (1 - x^2)^d``, reduced.

    By Leibniz's rule, with ``Q_0^{(k)} = (k-1)!/2 [(1-x)^-k + (-1)^(k-1) (1+x)^-k]``
    for ``k >= 1``. The same polynomials serve for both types, since the type-3
    ``Q_0 = acoth`` has the same derivatives as ``atanh``.
    """
    p = Poly(legendre(n), x, domain="QQ")
    one_minus, one_plus = Poly(1 - x, x, domain="QQ"), Poly(1 + x, x, domain="QQ")
    numerator = -_w_polynomial(n, method).diff((x, a)) * (one_minus * one_plus) ** a
    for k in range(1, a + 1):
        coefficient = binomial(a, k) * factorial(k - 1) * Rational(1, 2)
        term = (
            one_minus ** (a - k) * one_plus**a
            + (-1) ** (k - 1) * one_plus ** (a - k) * one_minus**a
        )
        numerator += p.diff((x, a - k)) * term * coefficient
    d = a
    one_minus_x2 = one_minus * one_plus
    while d > 0 and not numerator.is_zero:
        quotient, remainder = numerator.div(one_minus_x2)
        if not remainder.is_zero:
            break
        numerator, d = quotient, d - 1
    if numerator.is_zero:
        d = 0
    return numerator, d


def _sqrt_power(k: int, hobson: bool, polar: bool) -> Expr:
    """``σ^k`` for an integer k, with ``σ = sqrt(1 - x^2)``, ``sin θ`` or
    ``sqrt(x - 1)*sqrt(x + 1)`` (type 3)."""
    if k < 0:
        return 1 / _sqrt_power(-k, hobson, polar)
    if polar:
        return sin(th) ** k
    if hobson:
        even: Expr = (x**2 - 1) ** (k // 2)
        return even * sqrt(x - 1) * sqrt(x + 1) if k % 2 else even
    return (1 - x**2) ** Rational(k, 2)


def _symbolic(
    n: int, m: int, polar: bool, hobson: bool, csphase: bool, method: Method = "rec"
) -> Expr:
    """Exact ``Q_n^m`` (``m >= -n``) as ``P-part * Q_0 + rational part``."""
    a = abs(m)
    factor: Expr = Integer(csphase_factor(m, csphase))
    if m < 0:
        factor *= factorial(n - a) / factorial(n + a)
        if not hobson and a % 2:
            factor = -factor
    variable = cos(th) if polar else x
    if hobson:
        q0: Expr = (log(x + 1) - log(x - 1)) / 2
    else:
        q0 = log((1 + variable) / (1 - variable)) / 2
    # Polynomial part: σ^a P_n^{(a)} (the P_n^a of the same type, without phase).
    derivative = Poly(legendre(n), x, domain="QQ").diff((x, a)) * factor
    if a % 2 and not polar:
        sigma_odd = _sqrt_power(1, hobson, polar)
        poly_part: Expr = sigma_odd * (derivative * _even_power(a - 1, hobson)).as_expr()
    elif polar:
        poly_part = sin(th) ** a * derivative.as_expr().subs(x, cos(th))
    else:
        poly_part = (derivative * _even_power(a, hobson)).as_expr()
    # Rational part: σ^a N / (1 - x^2)^d = N / σ^(2d - a) (type 2), and for type 3
    # (1 - x^2)^-d = (-1)^d (x^2 - 1)^-d, so the same with the sign (-1)^d.
    numerator, d = _rational_part(n, a, method)
    numerator = numerator * factor
    if hobson and d % 2:
        numerator = -numerator
    rational = numerator.as_expr()
    if polar:
        rational = rational.subs(x, cos(th))
    rational = rational * _sqrt_power(a - 2 * d, hobson, polar)
    return poly_part * q0 + rational


def _even_power(k: int, hobson: bool) -> Poly:
    """``(1 - x^2)^(k/2)`` (``(x^2 - 1)^(k/2)`` for type 3) for an even ``k >= 0``."""
    base = Poly(x**2 - 1 if hobson else 1 - x**2, x, domain="QQ")
    return base ** (k // 2)


# ---------------------------------------------------------------------------------------
# Numeric evaluation. The kernels return the values as ``mantissa * 2**exponent``.


def _forward(n: int, z: np.ndarray, q0: np.ndarray, dq0: np.ndarray):
    """``Q_n`` and ``dQ_n/dz`` by forward recurrence (float or complex).

    ``(k+1) Q_{k+1} = (2k+1) z Q_k - k Q_{k-1}`` and
    ``Q'_{k+1} = Q'_{k-1} + (2k+1) Q_k``, from ``Q_1 = z Q_0 - 1`` and
    ``Q'_1 = Q_0 + z Q'_0``.
    """
    if n == 0:
        return q0, dq0
    q_prev, q = q0, z * q0 - 1
    dq_prev, dq = dq0, q0 + z * dq0
    for k in range(1, n):
        q_prev, q, dq_prev, dq = (
            q,
            ((2 * k + 1) * z * q - k * q_prev) / (k + 1),
            dq,
            dq_prev + (2 * k + 1) * q,
        )
    return q, dq


def _renormalize(*values: np.ndarray) -> tuple[list[np.ndarray], np.ndarray]:
    """Scale the arrays by a common power of 2 so that the largest part is ~1."""
    size = np.zeros(np.shape(values[0]))
    for v in values:
        size = np.maximum(size, np.abs(np.real(v)))
        size = np.maximum(size, np.abs(np.imag(v)))
    _, exp = np.frexp(np.where(np.isfinite(size), size, 1.0))
    scale = np.ldexp(1.0, -exp)
    return [v * scale for v in values], exp


def _ferrers_kernel(n: int, xv: np.ndarray, sv: np.ndarray, q0: np.ndarray):
    """Type 2: ``(Q_n, Q_n^1, exponent)`` on ``(-1, 1)``, ``sv = sqrt(1 - x^2)``.

    ``q0 = Q_0 = atanh(x)`` is passed in, so that the polar mode can compute it from θ
    without the cancellation in ``1 - cos θ``. The derivative is carried scaled by
    ``σ``, ``r_k = σ Q_k'``, from ``r_0 = 1/σ`` (``Q_0' = 1/(1 - x^2) = 1/σ^2``),
    ``r_1 = σ Q_0 + x r_0`` and ``r_{k+1} = r_{k-1} + (2k+1) σ Q_k``: then
    ``Q_n^1 = r_n`` neither cancels nor overflows for tiny ``σ``.
    """
    r = 1.0 / sv
    q = q0
    if n > 0:
        q_prev, q = q0, xv * q0 - 1
        r_prev, r = r, sv * q0 + xv * r
        for k in range(1, n):
            q_prev, q, r_prev, r = (
                q,
                ((2 * k + 1) * xv * q - k * q_prev) / (k + 1),
                r,
                r_prev + (2 * k + 1) * sv * q,
            )
    return q, r, np.zeros(np.shape(xv), dtype=int)


def _acoth(z: np.ndarray) -> np.ndarray:
    """Type-3 ``Q_0(z) = 1/2 (log(z + 1) - log(z - 1))``, cut along ``[-1, 1]``.

    ``atanh(1/z)`` is used for ``|z| > 2``, where the difference of logarithms would
    cancel. A real ``x`` in ``(-1, 1)`` with imaginary part ``+0.0`` gives the value at
    ``x + i0``, ``atanh(x) - iπ/2`` (with ``-0.0``, the lower side).
    """
    big = np.abs(z) > 2
    safe = np.where(big, z, 4.0)
    near = np.where(big, 0.5, z)
    return np.where(big, np.arctanh(1 / safe), 0.5 * (np.log(near + 1) - np.log(near - 1)))


def _hobson_kernel(n: int, z: np.ndarray, sv: np.ndarray):
    """Type 3: ``(Q_n, Q_n^1, exponent)`` at complex ``z``, ``sv = sqrt(z-1) sqrt(z+1)``.

    ``Q_n`` is minimal, so it is computed by forward recurrence only where the
    dominant solution ``P_n`` grows little (close to the cut), and elsewhere from the
    ratios ``r_k = Q_k/Q_{k-1} = k / ((2k+1) z - (k+1) r_{k+1})``, run backwards from
    ``r_{N+1} = 1/w`` (``w = z + sqrt(z^2 - 1)``, the limit of the ratios), with
    ``Q_n = Q_0 r_1 ... r_n`` and ``Q_n^1 = (n+1) Q_n (r_{n+1} - z)/σ``.
    """
    q0 = _acoth(z)
    log_rho = np.log(np.abs(z + sv))
    miller = 2 * n * log_rho > _FORWARD_LIMIT
    q = np.empty(z.shape, dtype=complex)
    q1 = np.empty(z.shape, dtype=complex)
    exp = np.zeros(z.shape, dtype=int)
    forward = ~miller
    if np.any(forward):
        zf = z[forward]
        qf, dqf = _forward(n, zf, q0[forward], -1.0 / ((zf - 1.0) * (zf + 1.0)))
        q[forward], q1[forward] = qf, sv[forward] * dqf
    if np.any(miller):
        zm, wm = z[miller], (z + sv)[miller]
        steps = int(np.ceil(np.max(_MILLER_DAMPING / (2 * log_rho[miller]))))
        ratio = 1 / wm
        ratio_next = ratio
        product = np.ones(zm.shape, dtype=complex)
        exp_m = np.zeros(zm.shape, dtype=int)
        for k in range(n + steps, 0, -1):
            ratio = k / ((2 * k + 1) * zm - (k + 1) * ratio)
            if k == n + 1:
                ratio_next = ratio
            if k <= n:
                (product,), shift = _renormalize(product * ratio)
                exp_m += shift
        qm = q0[miller] * product
        q[miller] = qm
        q1[miller] = (n + 1) * qm * (ratio_next - zm) / sv[miller]
        exp[miller] = exp_m
    return q, q1, exp


def _numeric(
    n: int,
    m: int,
    xv: np.ndarray,
    sv: np.ndarray,
    hobson: bool,
    csphase: bool,
    poles: np.ndarray,
    q0: np.ndarray | None = None,
) -> np.ndarray:
    """``Q_n^m`` at the points (``m >= -n``), float (type 2) or complex (type 3).

    ``poles`` marks the points ``x = ±1`` (the end is taken from the sign of
    ``Re x``), where the signed infinite limit is returned. ``q0`` is the type-2
    ``Q_0`` (computed from ``xv`` if None).
    """
    a = abs(m)
    with np.errstate(all="ignore"):
        if hobson:
            q, q1, exp = _hobson_kernel(n, xv, sv)
        else:
            q, q1, exp = _ferrers_kernel(n, xv, sv, np.arctanh(xv) if q0 is None else q0)
        # Upward recurrence in the order (forward stable: P_n^m is the minimal
        # solution, it vanishes for m > n). Without the Condon-Shortley phase:
        # type 2: Q^{k+2} = 2(k+1) x/σ Q^{k+1} - (n-k)(n+k+1) Q^k,
        # type 3: Q^{k+2} = -2(k+1) z/σ Q^{k+1} + (n-k)(n+k+1) Q^k.
        if a == 0:
            value = q
        else:
            sign = -1.0 if hobson else 1.0
            ratio = xv / sv
            (prev, value), shift = _renormalize(q, q1)
            exp = exp + shift
            for k in range(a - 1):
                prev, value = (
                    value,
                    sign * (2 * (k + 1) * ratio * value - (n - k) * (n + k + 1) * prev),
                )
                (prev, value), shift = _renormalize(prev, value)
                exp = exp + shift
        mant, f_exp = _convention_factor(n, m, hobson, csphase)
        value = value * mant
        exp = exp + f_exp
        if hobson:
            # Scale the parts separately: 1j * inf would put a nan in the real part.
            scaled = np.empty(value.shape, dtype=complex)
            scaled.real = np.ldexp(value.real, exp)
            scaled.imag = np.ldexp(value.imag, exp)
            value = scaled
        else:
            value = np.ldexp(value, exp)
    # Logarithmic singularities at x = ±1: the limits along the real axis (from inside
    # [-1, 1] for type 2 and from outside for type 3).
    if np.any(poles):
        at_one = 1.0 if not hobson or a % 2 == 0 else -1.0
        at_minus_one = 1.0 if (n + a + 1) % 2 == 0 else -1.0
        sign = np.sign(mant) * np.where(xv.real[poles] > 0, at_one, at_minus_one)
        value[poles] = sign * np.inf
    return value


def _evaluate(n: int, m: int, at: Any, polar: bool, hobson: bool, csphase: bool) -> Any:
    """Validate the points and evaluate ``Q_n^m`` there."""
    if hobson:
        z, z_scalar = as_complex_points(at, "at")
        zv = np.atleast_1d(np.asarray(z, dtype=complex))
        # Q_n^m(z) ~ z^(-n-1) for every order m >= -n (DLMF §14.8(iii)): the limit at
        # infinity is 0. A finite placeholder keeps nan out of the kernels.
        infinite = np.isinf(zv) & ~np.isnan(zv)
        zv = np.where(infinite, 2.0, zv)
        with np.errstate(all="ignore"):
            sv = np.sqrt(zv - 1) * np.sqrt(zv + 1)
        poles = (zv.imag == 0) & ((zv.real == 1) | (zv.real == -1))
        values = _numeric(n, m, zv, sv, hobson, csphase, poles)
        values[infinite] = 0
        return complex(values[0]) if z_scalar else values.reshape(np.shape(z))
    points, is_scalar = as_points(at, "at")
    pv = np.atleast_1d(np.asarray(points, dtype=float))
    if polar:
        # From θ directly: 1 - cos θ would cancel near the poles (cos θ == 1.0 for
        # θ < 1.5e-8). atanh(cos θ) = -log|tan(θ/2)| and 1 - x^2 = sin^2 θ. The poles
        # are the θ within rounding of a multiple of π (0, math.pi, ...).
        xv, sv = np.cos(pv), np.sin(pv)
        with np.errstate(divide="ignore"):
            q0 = -np.log(np.abs(np.tan(pv / 2)))
        poles = np.abs(sv) <= np.finfo(float).eps * np.abs(pv)
    else:
        if np.any(np.abs(pv) > 1):
            raise ValueError(
                "the points in at must lie in [-1, 1] "
                "(use polar=True to pass angles, or branch_cut=3 for |x| > 1)"
            )
        xv = pv
        sv = np.sqrt((1.0 - pv) * (1.0 + pv))
        with np.errstate(divide="ignore"):
            q0 = np.arctanh(pv)
        poles = (pv == 1) | (pv == -1)
    values = _numeric(n, m, xv, sv, hobson, csphase, poles, q0)
    return float(values[0]) if is_scalar else values.reshape(np.shape(points))


# ---------------------------------------------------------------------------------------
# Public functions.


@overload
def legendre_q(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: None = ...,
    branch_cut: Literal[2, 3] = ...,
    method: Method = ...,
) -> Expr: ...
@overload
def legendre_q(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: float,
    branch_cut: Literal[2] = ...,
    method: Method = ...,
) -> float: ...
@overload
def legendre_q(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: ArrayLike,
    branch_cut: Literal[2] = ...,
    method: Method = ...,
) -> float | NDArray[np.float64]: ...
@overload
def legendre_q(
    n: SupportsIndex,
    /,
    *,
    polar: Literal[False] = ...,
    at: complex,
    branch_cut: Literal[3],
    method: Method = ...,
) -> complex: ...
@overload
def legendre_q(
    n: SupportsIndex,
    /,
    *,
    polar: Literal[False] = ...,
    at: complex | ArrayLike,
    branch_cut: Literal[3],
    method: Method = ...,
) -> complex | NDArray[np.complex128]: ...
def legendre_q(
    n: SupportsIndex,
    /,
    *,
    polar: bool = False,
    at: Any = None,
    branch_cut: Literal[2, 3] = 2,
    method: Method = "rec",
) -> Any:
    """
    Legendre function of the second kind ``Q_n``.

    ``Q_n(x) = P_n(x) Q_0(x) - W_{n-1}(x)``, with ``Q_0(x) = 1/2 log((1+x)/(1-x))``
    and the polynomial ``W_{n-1} = Σ_{k=1}^n P_{k-1} P_{n-k}/k`` (DLMF §14.7), so that
    ``Q_1 = x Q_0 - 1`` and ``(n+1) Q_{n+1} = (2n+1) x Q_n - n Q_{n-1}``. It is the
    second solution of Legendre's equation: the Wronskian is
    ``P_n Q_n' - P_n' Q_n = 1/(1 - x^2)``. This is :func:`associated_legendre_q` with
    ``m = 0``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        polar (bool): Keyword-only. If True, use ``x = cos θ``: the expression is
            returned in terms of ``θ`` and ``at`` is interpreted as θ in radians.
            Only with ``branch_cut=2``.
        at (float, complex, array-like, None): Keyword-only. The point(s) where the
            function is evaluated. If None (default) the symbolic expression is
            returned. With ``branch_cut=2`` they must lie in ``[-1, 1]`` (unless
            ``polar``); with ``branch_cut=3`` they can be any complex numbers.
        branch_cut (int): Keyword-only. ``2`` (default) for the Ferrers function on
            ``(-1, 1)`` (real, with ``Q_0 = atanh(x)``), or ``3`` for the function
            analytic in the complex plane cut along ``[-1, 1]``, with
            ``Q_0(z) = acoth(z) = 1/2 (log(z + 1) - log(z - 1))``, real for real
            ``|z| > 1``.
        method (str): Keyword-only. How the polynomial ``W_{n-1}`` of the symbolic
            expression is built: ``"rec"`` (default), Bonnet's recurrence, or
            ``"exp"``, the explicit sum ``Σ_{k=1}^n P_{k-1} P_{n-k}/k``. Both give the
            same expression; the option exists to compare them (benchmark). The
            numeric values always come from the stable recurrences described below
            (the closed form ``P_n Q_0 - W_{n-1}`` cancels catastrophically off the
            cut).

    Returns:
        A sympy expression if ``at`` is None, a ``float`` if ``at`` is a number, or a
        float ``numpy.ndarray`` with the shape of ``at``. With ``branch_cut=3`` the
        numeric values are ``complex`` (or a complex array).

    The values agree with ``scipy.special.lqn`` and ``mpmath.legenq(n, 0, x, type=2)``
    (``type=3`` for ``branch_cut=3``). At ``x = ±1`` the function has a logarithmic
    singularity: ``Q_n(1) = inf`` and ``Q_n(-1) = (-1)^(n+1) inf`` (scipy returns
    ``1e300`` instead). On the cut, a real ``x`` in ``(-1, 1)`` with ``branch_cut=3``
    is taken as ``x + i0``, where ``Q_n(x + i0) = Q_n(x) - (iπ/2) P_n(x)`` in terms of
    the Ferrers function (DLMF §14.23).

    Numerics. On ``(-1, 1)`` neither ``P_n`` nor ``Q_n`` dominates and the forward
    recurrence is stable. Off the cut ``Q_n`` is the minimal solution
    (``|Q_n(z)| ~ |z + sqrt(z^2 - 1)|^(-n)``) and forward recurrence would lose all
    accuracy, so it is computed with Miller's backward recurrence on the ratios
    ``Q_k/Q_{k-1}``, normalized by ``Q_0``, with an extended exponent range: the result
    underflows to 0 only when the true value does (for instance ``Q_50(1e8)``).

    Examples:
        >>> legendre_q(0)
        log((x + 1)/(1 - x))/2
        >>> legendre_q(2)
        -3*x/2 + (3*x**2/2 - 1/2)*log((x + 1)/(1 - x))/2
        >>> legendre_q(1, at=0.5)
        -0.7253469278329725
        >>> legendre_q(1, branch_cut=3)
        x*(-log(x - 1)/2 + log(x + 1)/2) - 1
        >>> legendre_q(2, at=2.0, branch_cut=3)
        (0.021183793837301654+0j)
        >>> legendre_q(40, at=10.0, branch_cut=3).real
        1.4011994810847716e-54
    """
    return associated_legendre_q(
        n, 0, polar=polar, at=at, branch_cut=branch_cut, method=method
    )


@overload
def associated_legendre_q(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: None = ...,
    csphase: bool = ...,
    branch_cut: Literal[2, 3] = ...,
    method: Method = ...,
) -> Expr: ...
@overload
def associated_legendre_q(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: float,
    csphase: bool = ...,
    branch_cut: Literal[2] = ...,
    method: Method = ...,
) -> float: ...
@overload
def associated_legendre_q(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: ArrayLike,
    csphase: bool = ...,
    branch_cut: Literal[2] = ...,
    method: Method = ...,
) -> float | NDArray[np.float64]: ...
@overload
def associated_legendre_q(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: Literal[False] = ...,
    at: complex,
    csphase: bool = ...,
    branch_cut: Literal[3],
    method: Method = ...,
) -> complex: ...
@overload
def associated_legendre_q(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: Literal[False] = ...,
    at: complex | ArrayLike,
    csphase: bool = ...,
    branch_cut: Literal[3],
    method: Method = ...,
) -> complex | NDArray[np.complex128]: ...
def associated_legendre_q(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = False,
    at: Any = None,
    csphase: bool = False,
    branch_cut: Literal[2, 3] = 2,
    method: Method = "rec",
) -> Any:
    """
    Associated Legendre function of the second kind ``Q_n^m``.

    For ``m >= 0``, ``Q_n^m(x) = (1 - x^2)^(m/2) d^m/dx^m Q_n(x)``, **without** the
    Condon-Shortley phase ``(-1)^m``, like :func:`~polyharmonics.associated_legendre`
    (pass ``csphase=True`` to include it), and
    ``Q_n^{-m} = (-1)^m (n-m)!/(n+m)! Q_n^m``. Unlike ``P_n^m``, ``Q_n^m`` does not
    vanish for ``m > n``; it is not defined for ``m < -n`` (DLMF §14.3: ``n + m`` is a
    negative integer), which raises ``ValueError``. ``branch_cut=3`` gives the
    Hobson functions for ``|x| > 1`` and complex arguments (see below).

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, an integer greater than or equal to
            ``-n``.
        polar (bool): Keyword-only. If True, use ``x = cos θ`` and
            ``sqrt(1 - x^2) = sin θ``: the expression is returned in terms of ``θ`` and
            ``at`` is interpreted as θ in radians. Only with ``branch_cut=2``.
        at (float, complex, array-like, None): Keyword-only. The point(s) where the
            function is evaluated. If None (default) the symbolic expression is
            returned. With ``branch_cut=2`` they must lie in ``[-1, 1]`` (unless
            ``polar``); with ``branch_cut=3`` they can be any complex numbers.
        csphase (bool): Keyword-only. If True, multiply by the Condon-Shortley phase
            ``(-1)^m`` (for every m). Default False.
        branch_cut (int): Keyword-only. ``2`` (default) for the Ferrers functions on
            ``(-1, 1)``, or ``3`` for the Hobson functions, analytic in the complex
            plane cut along ``[-1, 1]``.
        method (str): Keyword-only. How the polynomial ``W_{n-1}`` of the symbolic
            expression is built: ``"rec"`` (default), Bonnet's recurrence, or
            ``"exp"``, the explicit sum ``Σ_{k=1}^n P_{k-1} P_{n-k}/k``. Both give the
            same expression; the option exists to compare them (benchmark). The
            numeric values always come from the stable recurrences described in
            :func:`legendre_q` (the closed form ``P_n Q_0 - W_{n-1}`` cancels
            catastrophically off the cut).

    Returns:
        A sympy expression if ``at`` is None, a ``float`` if ``at`` is a number, or a
        float ``numpy.ndarray`` with the shape of ``at``. With ``branch_cut=3`` the
        numeric values are ``complex`` (or a complex array).

    The symbolic expression is ``P_n^m Q_0 + R`` with the ``P_n^m`` of the same type
    (0 for ``m > n``), ``Q_0`` the logarithm of :func:`legendre_q` and ``R`` a
    polynomial divided by a power of ``sqrt(1 - x^2)`` (``sin θ`` if ``polar``, and
    ``sqrt(x - 1)*sqrt(x + 1)`` for type 3). For ``0 <= m <= n`` the Wronskian with the
    ``P_n^m`` of this package is ``P_n^m dQ_n^m/dx - dP_n^m/dx Q_n^m =
    (n+m)!/(n-m)! / (1 - x^2)`` for type 2 and ``(-1)^m (n+m)!/(n-m)! / (1 - z^2)`` for
    type 3.

    Relation to other libraries. ``scipy.special.lqmn`` and
    ``mpmath.legenq(n, m, x, type=2)`` include the Condon-Shortley phase (DLMF §14.6):
    for type 2, ``Q_n^m = (-1)^m lqmn(m, n, x)[0][m, n] = (-1)^m legenq(n, m, x)`` for
    every m (they are equal with ``csphase=True``); in particular ``Q_1^1(0.5)`` has
    opposite signs. The Hobson functions have no phase in DLMF §14.6, scipy or mpmath:
    without ``csphase``, ``branch_cut=3`` gives exactly ``lqmn(m, n, z)`` (``|z| > 1``)
    and ``mpmath.legenq(n, m, z, type=3)``, with ``Q_n^{-m} = (n-m)!/(n+m)! Q_n^m``
    (DLMF §14.9, no ``(-1)^m``).

    Singularities and the cut. At ``x = ±1`` the functions are infinite: the value
    returned is the signed limit, ``+inf`` at ``x = 1`` and ``(-1)^(n+m+1) inf`` at
    ``x = -1`` for type 2 (``m >= 0``, before the convention factors), and the limit
    along the real axis from ``|x| > 1`` for type 3. On the cut, a real ``x`` in
    ``(-1, 1)`` with ``branch_cut=3`` is taken as ``x + i0`` (as mpmath does; a complex
    input with imaginary part ``-0.0`` gives the lower side), and the two types are
    related by ``Q_n^m(x + i0) [type 3] = i^m (Q_n^m(x) - (iπ/2) P_n^m(x)) [type 2]``,
    with the functions of this package (no Condon-Shortley phase). With
    ``polar=True`` the poles are the angles within rounding of a multiple of π
    (``0``, ``math.pi``, ...); a θ close to them but farther than that, such as
    ``1e-9``, gives the finite value. The limit at ``z = ∞`` (type 3) is 0 for every
    order.

    Numerics. ``Q_n`` and ``Q_n^1`` come from the recurrence in the degree (forward on
    and near the cut, Miller's backward algorithm where ``Q_n`` is the minimal
    solution, see :func:`legendre_q`) and the orders above from the forward recurrence
    in m, stable because ``P_n^m`` is the minimal solution there. The values carry an
    extended exponent range, so they only overflow or underflow when the true value
    does. The type-2 values are accurate to about ``1e-14`` relative to the size of
    ``|P_n^m| + |Q_n^m|`` (degree 60, also within ``1e-7`` of ``x = ±1``); near the
    poles they grow like ``(1 - x^2)^(-m/2)``. With ``polar=True``, ``Q_0`` and
    ``1 - x^2`` are computed from θ (``-log|tan(θ/2)|`` and ``sin^2 θ``), so the
    accuracy holds up to the poles (``θ = 1e-9`` or ``π - 1e-9``), where ``cos θ``
    alone has lost the information. Off the cut the relative error is about ``1e-15``
    relative to ``|Q_n^m|`` (a real or imaginary part much smaller than the modulus
    is only accurate to that absolute level), ``1e-13`` for very high degrees close
    to the cut.

    Examples:
        >>> associated_legendre_q(1, 1)
        x/sqrt(1 - x**2) + sqrt(1 - x**2)*log((x + 1)/(1 - x))/2
        >>> associated_legendre_q(0, 1, polar=True)
        1/sin(θ)
        >>> associated_legendre_q(1, 1, at=0.5)
        1.0530633446377988
        >>> associated_legendre_q(2, 3)
        8/(1 - x**2)**(3/2)
        >>> associated_legendre_q(2, 3, at=0.5)
        12.31680574271202
        >>> associated_legendre_q(0, 1, branch_cut=3)
        -1/(sqrt(x - 1)*sqrt(x + 1))
        >>> associated_legendre_q(2, -1, at=2.0, branch_cut=3)
        (-0.010824297753030312+0j)
        >>> associated_legendre_q(1, 1, at=1.0)
        inf
    """
    n = as_degree(n)
    m = as_int(m, "m")
    polar = check_polar(polar)
    csphase = check_csphase(csphase)
    hobson = check_branch_cut(branch_cut) == 3
    _check_order(n, m)
    method = _check_method(method)
    if hobson and polar:
        raise ValueError("branch_cut=3 cannot be combined with polar=True")
    if at is None:
        return _symbolic(n, m, polar, hobson, csphase, method)
    return _evaluate(n, m, at, polar, hobson, csphase)


def check_wronskian(
    n: SupportsIndex, m: SupportsIndex = 0, /, *, branch_cut: Literal[2, 3] = 2
) -> bool:
    """
    Check exactly the Wronskian of ``P_n^m`` and ``Q_n^m``.

    The two functions of this package (:func:`~polyharmonics.associated_legendre` and
    :func:`associated_legendre_q`, without the Condon-Shortley phase) are independent
    solutions of the Legendre equation, with Wronskian (DLMF §14.2(iv))

    ``P_n^m dQ_n^m/dx - dP_n^m/dx Q_n^m = (n+m)!/(n-m)! / (1 - x^2)`` (type 2) and
    ``(-1)^m (n+m)!/(n-m)! / (1 - z^2)`` (type 3),

    in particular ``W[P_n, Q_n] = 1/(1 - x^2)``. The check is symbolic: the Wronskian
    of the exact expressions is reduced and compared with the closed form (the
    logarithms cancel). It is a consistency check of the expressions; the
    simplification takes up to about a second at degree 6 (type 3, odd m).

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, ``-n <= m <= n`` (default 0).
        branch_cut (int): Keyword-only. ``2`` (default, Ferrers) or ``3`` (Hobson).

    Returns:
        True if the Wronskian equals the closed form, False otherwise.

    Raises:
        ValueError: If ``|m| > n`` (for ``m > n``, ``P_n^m = 0``).

    Examples:
        >>> check_wronskian(3)
        True
        >>> check_wronskian(2, 1, branch_cut=3)
        True
    """
    n = as_degree(n)
    m = as_int(m, "m")
    cut = check_branch_cut(branch_cut)
    if abs(m) > n:
        raise ValueError(f"check_wronskian needs -n <= m <= n, got n={n}, m={m}")
    p = associated_legendre(n, m, branch_cut=cut)
    q = associated_legendre_q(n, m, branch_cut=cut)
    target: Expr = factorial(n + m) / factorial(n - m) / (1 - x**2)
    if cut == 3 and m % 2:
        target = -target
    difference = cancel(expand(p * diff(q, x) - diff(p, x) * q - target))
    return bool(difference == 0 or simplify(difference) == 0)
