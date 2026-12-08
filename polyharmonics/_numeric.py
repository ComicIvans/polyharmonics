"""Numerically stable, vectorized evaluation with numpy.

All the public functions evaluate numerically through this module. Symbolic
expressions are never evaluated point by point: expanding a Legendre polynomial in the
monomial basis and evaluating it in floating point loses all precision for moderate
degrees (catastrophic cancellation), and is orders of magnitude slower.

Conventions (shared with the symbolic functions of the package):

* ``P_n^m(x) = (1 - x^2)^(m/2) d^m/dx^m P_n(x)`` for ``m >= 0``, i.e. *without* the
  Condon-Shortley phase ``(-1)^m``.
* ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``.
* ``Y_n^m(θ, φ) = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m(cos θ) e^{imφ}`` (orthonormal).

In polar coordinates ``sqrt(1 - x^2)`` is taken as ``sin θ`` (with its sign), exactly as
in the symbolic expressions, so both agree for every real θ.
"""

from __future__ import annotations

import math

import numpy as np

_INV_SQRT_4PI = 1.0 / math.sqrt(4.0 * math.pi)
# Binary exponents are clipped to this range before np.ldexp: anything beyond it is
# 0 or inf in float64 anyway.
_EXP_LIMIT = 1 << 14
# Rescale the degree recurrence every this many steps; each step changes the size of
# the values by a bounded factor (< 4), so 32 steps cannot overflow or underflow.
_RESCALE_EVERY = 32


def legendre_p(n: int, x: float | np.ndarray) -> np.ndarray:
    """Legendre polynomial ``P_n(x)`` via Bonnet's three-term recurrence."""
    x = np.asarray(x, dtype=float)
    if n == 0:
        return np.ones_like(x)
    prev, curr = np.ones_like(x), x.copy()
    with np.errstate(all="ignore"):  # |x| > 1 may overflow to inf: that is the value
        for k in range(2, n + 1):
            prev, curr = curr, ((2 * k - 1) * x * curr - (k - 1) * prev) / k
    return curr


def _scaled_normalized_assoc_legendre(
    n: int, m: int, x: float | np.ndarray, s: float | np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Normalized ``P̄_n^m`` as ``mantissa * 2**exponent`` (extended exponent range).

    ``P̄_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m`` for ``0 <= m <= n``, where ``s``
    is ``sqrt(1 - x^2)`` (or ``sin θ`` in polar coordinates, with its sign).

    The seed ``P̄_m^m ∝ s^m`` and the values of the degree recurrence are kept as a
    float mantissa plus an integer binary exponent (the "X-numbers" of Fukushima,
    J. Geodesy 86, 2012), so nothing underflows or overflows for any degree and order:
    the result only becomes 0 or inf when it is applied to a float at the very end.
    """
    x = np.asarray(x, dtype=float)
    s = np.asarray(s, dtype=float)
    shape = np.broadcast(x, s).shape
    x = np.broadcast_to(x, shape)
    s_mant, s_exp = np.frexp(np.broadcast_to(s, shape))
    pmm = np.full(shape, _INV_SQRT_4PI)
    exp = np.zeros(shape, dtype=np.int64)
    for k in range(1, m + 1):
        pmm, e = np.frexp(pmm * (math.sqrt((2 * k + 1) / (2 * k)) * s_mant))
        exp += e + s_exp
    if n == m:
        return pmm, exp
    with np.errstate(all="ignore"):
        pm1 = math.sqrt(2 * m + 3) * x * pmm
        for ell in range(m + 2, n + 1):
            a = math.sqrt((4 * ell * ell - 1) / (ell * ell - m * m))
            b = math.sqrt(((ell - 1) ** 2 - m * m) / (4 * (ell - 1) ** 2 - 1))
            pmm, pm1 = pm1, a * (x * pm1 - b * pmm)
            if (ell - m) % _RESCALE_EVERY == 0:
                # Joint rescaling by the larger of the two keeps their ratio exact.
                _, e = np.frexp(np.maximum(np.abs(pmm), np.abs(pm1)))
                pmm, pm1 = np.ldexp(pmm, -e), np.ldexp(pm1, -e)
                exp += e
    return pm1, exp


def _to_float(mant: np.ndarray, exp: np.ndarray) -> np.ndarray:
    with np.errstate(all="ignore"):
        return np.ldexp(mant, np.clip(exp, -_EXP_LIMIT, _EXP_LIMIT).astype(np.int32))


def normalized_assoc_legendre(
    n: int, m: int, x: float | np.ndarray, s: float | np.ndarray
) -> np.ndarray:
    """Fully normalized ``sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m(x)`` for ``0 <= m <= n``.

    ``s`` is ``sqrt(1 - x^2)`` (or ``sin θ`` in polar coordinates). Intermediate values
    use an extended exponent range, so the result only underflows to 0 when its true
    value is below the smallest float.
    """
    return _to_float(*_scaled_normalized_assoc_legendre(n, m, x, s))


def _log_factorial_ratio(n: int, m: int) -> tuple[int, float]:
    """Return ``(n+m)!/(n-m)!`` as an exact int and its natural logarithm."""
    ratio = math.prod(range(n - m + 1, n + m + 1))
    return ratio, math.log(ratio)


def assoc_legendre_p(
    n: int,
    m: int,
    x: float | np.ndarray,
    s: float | np.ndarray | None = None,
) -> np.ndarray:
    """Associated Legendre function ``P_n^m(x)`` (no Condon-Shortley phase).

    Computed as ``P̄_n^m`` times ``sqrt(4π/(2n+1) (n+m)!/(n-m)!)`` with the factor folded
    into the extended exponent, so the result is ``inf`` (or 0) only when the true
    value is beyond the float range.
    """
    x = np.asarray(x, dtype=float)
    a = abs(m)
    if a > n:
        return np.zeros_like(x if s is None else x + np.asarray(s, dtype=float))
    if a == 0:
        return legendre_p(n, x)
    if s is None:
        with np.errstate(invalid="ignore"):
            s = np.sqrt(1.0 - x * x)
    mant, exp = _scaled_normalized_assoc_legendre(n, a, x, s)
    ratio, log_ratio = _log_factorial_ratio(n, a)
    norm = 4.0 * math.pi / (2 * n + 1)
    # P_n^{-a} = (-1)^a (n-a)!/(n+a)! P_n^a only needs the inverse factor.
    sign = -1 if m < 0 and a % 2 == 1 else 1
    try:
        ratio_f = float(ratio)
        factor = math.sqrt(norm / ratio_f if m < 0 else norm * ratio_f)
    except OverflowError:
        factor = 0.0
    if factor > 0.0 and math.isfinite(factor):
        f_mant, f_exp = math.frexp(sign * factor)
        return _to_float(mant * f_mant, exp + f_exp)
    # The factor itself is beyond the float range: apply it through its base-2 log.
    log2_factor = (
        0.5 * (math.log(norm) + (-log_ratio if m < 0 else log_ratio)) / math.log(2)
    )
    whole = math.floor(log2_factor)
    return _to_float(sign * mant * 2.0 ** (log2_factor - whole), exp + whole)


def spherical_harmonic_y(
    n: int, m: int, th: float | np.ndarray, phi: float | np.ndarray
) -> np.ndarray:
    """Orthonormal complex spherical harmonic ``Y_n^m(θ, φ)`` (no Condon-Shortley phase)."""
    th = np.asarray(th, dtype=float)
    phi = np.asarray(phi, dtype=float)
    th, phi = np.broadcast_arrays(th, phi)
    a = abs(m)
    if a > n:
        return np.zeros(th.shape, dtype=complex)
    pbar = normalized_assoc_legendre(n, a, np.cos(th), np.sin(th))
    if m < 0 and a % 2 == 1:
        pbar = -pbar
    return pbar * np.exp(1j * m * phi)
