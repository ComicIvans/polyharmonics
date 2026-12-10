"""Exact evaluation with sympy numbers (``backend="sympy"`` with evaluation points).

The functions evaluate the unnormalized recurrence in the degree,
``(l-a+1) Q_{l+1} = (2l+1) x Q_l - (l+a) Q_{l-1}`` with ``Q_a = (2a-1)!!``, directly
on the given sympy number ``x``. Then ``P_n^a = s^a Q_n`` with ``s = sqrt(1 - x^2)``
(Ferrers), ``sin θ`` (polar) or ``sqrt(x - 1) sqrt(x + 1)`` (Hobson). For rational
``x`` every step is exact rational arithmetic, so even high degrees are fast; other
numbers (``sqrt(2)/2``, ``cos(1/3)``...) are expanded at each step.
"""

from __future__ import annotations

from typing import Any

from sympy import (
    Expr,
    I,
    Integer,
    Rational,
    cos,
    exp,
    expand,
    factorial,
    factorial2,
    sin,
    sqrt,
)

from .conventions import (
    Norm,
    csphase_factor,
    harmonic_normalization,
    legendre_normalization,
)


def legendre_q(n: int, a: int, x: Expr) -> Expr:
    """``Q_n^a(x) = d^a P_n/dx^a`` at the sympy number ``x`` (``0 <= a <= n``)."""
    step = (lambda e: e) if isinstance(x, Rational) else expand
    q: Expr = Integer(factorial2(2 * a - 1))
    if n == a:
        return q
    q_next: Expr = step((2 * a + 1) * x * q)
    for ell in range(a + 1, n):
        q, q_next = (
            q_next,
            step(((2 * ell + 1) * x * q_next - (ell + a) * q) / (ell - a + 1)),
        )
    return q_next


def _unnormalized_positive(n: int, a: int, x: Expr, s: Expr) -> Expr:
    q = legendre_q(n, a, x)
    return q if a == 0 else s**a * q


def assoc_legendre(
    n: int,
    m: int,
    value: Any,
    polar: bool,
    csphase: bool,
    normalization: Norm,
    hobson: bool,
) -> Expr:
    """Exact ``P_n^m`` at the sympy number ``value`` (x, or θ if ``polar``)."""
    a = abs(m)
    if a > n:
        return Integer(0)
    if polar:
        x, s = cos(value), sin(value)
    elif hobson:
        x, s = value, sqrt(value - 1) * sqrt(value + 1)
    else:
        x, s = value, sqrt(1 - value**2)
    base = _unnormalized_positive(n, a, x, s)
    sign = csphase_factor(m, csphase)
    if normalization == "unnormalized":
        if m < 0:
            factor = factorial(n - a) / factorial(n + a)
            if a % 2 and not hobson:
                factor = -factor
        else:
            factor = Integer(1)
    else:
        factor = legendre_normalization(n, a, normalization)
        if m < 0 and a % 2 and not hobson:
            sign = -sign
    return expand(sign * factor * base)


def harmonic(
    n: int,
    m: int,
    th: Any,
    phi: Any,
    csphase: bool,
    normalization: Norm,
    real: bool,
) -> Expr:
    """Exact ``Y_n^m(θ, φ)`` (or ``S_n^m`` if ``real``) at sympy numbers."""
    a = abs(m)
    if a > n:
        return Integer(0)
    sign = csphase_factor(m, csphase)
    base = _unnormalized_positive(n, a, cos(th), sin(th))
    if not real:
        # Y = N(n, m) P_n^m e^{imφ}, with P_n^{-a} = (-1)^a (n-a)!/(n+a)! P_n^a.
        factor = harmonic_normalization(n, m, normalization)
        if m < 0:
            factor = factor * (-1) ** a * factorial(n - a) / factorial(n + a)
        return expand(sign * factor * base) * exp(I * m * phi)
    factor = harmonic_normalization(n, a, normalization, real=True)
    if m == 0:
        trig: Expr = Integer(1)
    else:
        trig = cos(m * phi) if m > 0 else sin(a * phi)
    return expand(sign * factor * base) * trig
