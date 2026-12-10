"""Shared helpers for derivatives and convention factors of the numeric kernels.

The numeric kernels of :mod:`polyharmonics._numeric` return the *signed kernel*
``P̄_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m`` (signed m, so that
``P̄_n^{-m} = (-1)^m P̄_n^m``) as extended-exponent numbers. The functions here give the
constant that turns it into the function of a given convention, the limits of the
x-derivatives at ``x = ±1`` and the symbolic derivatives.
"""

from __future__ import annotations

import math
from typing import Literal

import numpy as np
from sympy import Expr, Rational, diff, expand, sin

from . import _numeric
from .conventions import Norm, _float_factor, _kernel_scale, csphase_factor
from .symbols import th, x

Kind = Literal["legendre", "complex", "real"]
Wrt = Literal["theta", "x"]

_EXPAND = dict(
    deep=True,
    mul=True,
    multinomial=False,
    power_exp=False,
    power_base=False,
    log=False,
)


def check_diff_n(diff_n: object) -> int:
    """Validate ``diff_n`` (0, 1 or 2)."""
    if isinstance(diff_n, (bool, np.bool_)) or not isinstance(diff_n, (int, np.integer)):
        raise TypeError(f"diff_n must be 0, 1 or 2, got {diff_n!r}")
    if diff_n not in (0, 1, 2):
        raise ValueError(f"diff_n must be 0, 1 or 2, got {diff_n!r}")
    return int(diff_n)


def check_wrt(wrt: object) -> Wrt:
    """Validate ``wrt`` (``"theta"`` or ``"x"``)."""
    if wrt not in ("theta", "x") or not isinstance(wrt, str):
        raise ValueError(f"wrt must be 'theta' or 'x', got {wrt!r}")
    return wrt


def kernel_factor(
    n: int, m: int, kind: Kind, normalization: Norm, csphase: bool
) -> tuple[tuple[float, int], int]:
    """Return ``((mantissa, exponent), order)`` such that the function of the convention
    is ``mantissa * 2**exponent`` times the signed kernel ``P̄_n^order`` (``|m| <= n``).

    For ``kind="real"`` the order is ``|m|`` (the real harmonics use ``P_n^{|m|}``);
    otherwise it is m itself.
    """
    a = abs(m)
    order = a if kind == "real" else m
    sign = csphase_factor(m, csphase)
    if normalization == "unnormalized":
        f_mant, f_exp = _numeric.inv_kernel_norm(n, order)
        return (sign * f_mant, f_exp), order
    f_mant, f_exp = math.frexp(sign * _kernel_scale(n, a, normalization, kind))
    return (f_mant, f_exp), order


def row_kernel_factors(
    n: int, kind: Kind, normalization: Norm, csphase: bool
) -> tuple[np.ndarray, np.ndarray]:
    """Factors ``(mantissas, exponents)`` for the signed row ``m = -n..n``.

    The function of the convention is the factor times the signed kernel ``P̄_n^m``.
    For real harmonics the factor includes ``(-1)^m`` for ``m < 0``, which cancels the
    sign of the signed kernel (they use ``P_n^{|m|}``).
    """
    ms = np.arange(-n, n + 1)
    if normalization == "unnormalized":
        f_mant, f_exp = _numeric.row_inv_kernel_norm(n)
        if kind == "real":  # 1/N_n^{|m|}: mirror the m >= 0 half
            f_mant = np.concatenate([f_mant[:n:-1], f_mant[n:]])
            f_exp = np.concatenate([f_exp[:n:-1], f_exp[n:]])
    else:
        scales = np.full(2 * n + 1, _kernel_scale(n, 1, normalization, kind))
        scales[n] = _kernel_scale(n, 0, normalization, kind)
        f_mant, f_exp = np.frexp(scales)
        f_exp = f_exp.astype(np.int64)
    signs = np.ones(2 * n + 1)
    if csphase:
        signs[ms % 2 == 1] = -1.0
    if kind == "real":
        signs[(ms < 0) & (ms % 2 == 1)] *= -1.0
    return f_mant * signs, f_exp


def _legendre_ratio(n: int, m: int, normalization: Norm, csphase: bool) -> float:
    """Float ``G`` with ``(function of the convention) = G P_n^{|m|}`` (``|m| <= n``)."""
    a = abs(m)
    g = float(csphase_factor(m, csphase))
    if m < 0:
        g *= (-1) ** a / math.prod(range(n - a + 1, n + a + 1))
    if normalization != "unnormalized":
        g *= _float_factor(n, m, normalization, "legendre")
    return g


def x_pole_limits(
    n: int, ms: np.ndarray, normalization: Norm, csphase: bool
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Limits at ``x = 1`` of the first and second x-derivatives and the parity sign.

    Returns ``(d1, d2, sigma)`` arrays over the orders ``ms`` such that the limits at
    ``x = -1`` are ``-sigma d1`` and ``sigma d2``. Infinite limits are returned as
    ``±inf``.
    """
    ms = np.asarray(ms)
    d1 = np.zeros(len(ms))
    d2 = np.zeros(len(ms))
    sigma = np.where((n + np.abs(ms)) % 2 == 1, -1.0, 1.0)
    # Only |m| <= 4 can have non-zero limits.
    for i in np.flatnonzero(np.abs(ms) <= min(n, 4)):
        m = int(ms[i])
        a = abs(m)
        lim1, lim2 = _numeric.x_pole_limits(n, a)
        g = _legendre_ratio(n, m, normalization, csphase)
        d1[i] = lim1 * g if lim1 else 0.0
        d2[i] = lim2 * g if lim2 else 0.0
    return d1, d2, sigma


def theta_to_x(
    values: list[np.ndarray],
    xv: np.ndarray,
    sv: np.ndarray,
    limits: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> list[np.ndarray]:
    """Turn ``[f, df/dθ, d²f/dθ²]`` into ``[f, df/dx, d²f/dx²]`` (``x = cos θ``).

    ``df/dx = -(1/sin θ) df/dθ`` and ``d²f/dx² = (d²f/dθ² - x/sin θ df/dθ)/sin² θ``.
    Where ``x = ±1`` exactly the exact limits are used instead (``limits`` from
    :func:`x_pole_limits`, with a leading axis matching the values).
    """
    lead = values[0].ndim - np.ndim(xv)
    col = (-1,) + (1,) * np.ndim(xv) if lead else ()

    def shaped(a: np.ndarray) -> np.ndarray:
        return a.reshape(col) if lead else a.reshape(())

    lim1, lim2, sigma = (shaped(np.asarray(v)) for v in limits)
    plus, minus = xv == 1.0, xv == -1.0
    with np.errstate(all="ignore"):
        d1 = -values[1] / sv
        result = [values[0], np.where(plus, lim1, np.where(minus, -sigma * lim1, d1))]
        if len(values) > 2:
            d2 = (values[2] - xv * values[1] / sv) / (sv * sv)
            result.append(np.where(plus, lim2, np.where(minus, sigma * lim2, d2)))
    return result


def symbolic_derivatives(
    expr: Expr, polar: bool, wrt: Wrt, diff_n: int
) -> tuple[Expr, ...]:
    """``(expr, d expr, d² expr)[:diff_n + 1]`` with respect to θ or x.

    ``expr`` is in terms of θ if ``polar`` else of x; the derivatives are expressed in
    the same variable, using ``d/dθ = -sqrt(1 - x^2) d/dx`` and
    ``d/dx = -(1/sin θ) d/dθ`` when the variable and ``wrt`` differ.
    """
    if polar and wrt == "theta":

        def step(f: Expr) -> Expr:
            return diff(f, th)
    elif not polar and wrt == "x":

        def step(f: Expr) -> Expr:
            return diff(f, x)
    elif polar:  # d/dx in terms of θ

        def step(f: Expr) -> Expr:
            return expand(-diff(f, th) / sin(th), **_EXPAND)
    else:  # d/dθ in terms of x, with sqrt(1 - x^2) = sin θ

        def step(f: Expr) -> Expr:
            return expand(-((1 - x**2) ** Rational(1, 2)) * diff(f, x), **_EXPAND)

    result = [expr]
    for _ in range(diff_n):
        result.append(step(result[-1]))
    return tuple(result)
