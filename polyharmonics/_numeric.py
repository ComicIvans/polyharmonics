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
from functools import reduce
from typing import Iterator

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


def scaled_normalized_assoc_legendre(
    n: int, m: int, x: float | np.ndarray, s: float | np.ndarray, scale: float
) -> np.ndarray:
    """``scale`` times :func:`normalized_assoc_legendre` (``0 <= m <= n``).

    The constant is applied to the mantissa before the conversion to float, so the
    product only underflows when its true value is below the smallest float.
    """
    mant, exp = _scaled_normalized_assoc_legendre(n, m, x, s)
    f_mant, f_exp = math.frexp(scale)
    return _to_float(mant * f_mant, exp + f_exp)


def sqrt_integer_factor(c: float, product: int, inverse: bool) -> tuple[float, int]:
    """``sqrt(c * product)`` (``sqrt(c / product)`` if ``inverse``) as
    ``(mantissa, exponent)``, for ``c > 0`` and a positive integer ``product`` of any
    size.

    The integer is written as ``q 2^k`` with ``q < 2^1000`` and an even ``k`` (``k = 0``
    when it fits), so the result has a relative error of a couple of ulps (no
    logarithms), whatever the size of the integer.
    """
    shift = max(product.bit_length() - 1000, 0)
    shift -= shift % 2
    q = float(product >> shift)
    mant, exp = math.frexp(math.sqrt(c / q if inverse else c * q))
    return mant, exp + (-(shift // 2) if inverse else shift // 2)


def inv_kernel_norm(n: int, m: int) -> tuple[float, int]:
    """``1 / N_n^m`` as ``(mantissa, exponent)``.

    Here ``N_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!)`` and ``m`` is signed
    (``|m| <= n``), so that ``P_n^m = P̄_n^m / N_n^m`` with the signed
    kernel ``P̄_n^{-m} = (-1)^m P̄_n^m`` (see :func:`xkernel`). The factor is computed
    from the exact integer ``(n+|m|)!/(n-|m|)!`` (:func:`sqrt_integer_factor`), so it is
    accurate to a few ulps also beyond the float range.
    """
    a = abs(m)
    ratio = math.prod(range(n - a + 1, n + a + 1))
    return sqrt_integer_factor(4.0 * math.pi / (2 * n + 1), ratio, m < 0)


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
        s = sin_from_cos(x)
    mant, exp = xkernel(n, m, x, s)
    f_mant, f_exp = inv_kernel_norm(n, m)
    return _to_float(mant * f_mant, exp + f_exp)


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
    return times_phase(pbar, np.cos(m * phi), np.sin(m * phi))


def sin_from_cos(x: float | np.ndarray) -> np.ndarray:
    """``sqrt(1 - x^2)``, computed as ``sqrt((1 - x)(1 + x))``.

    The factored form is exact to rounding also near ``x = ±1``, where ``1 - x^2``
    cancels (about ``eps / (1 - |x|)`` relative error). NaN for ``|x| > 1``.
    """
    x = np.asarray(x, dtype=float)
    with np.errstate(invalid="ignore"):
        return np.sqrt((1.0 - x) * (1.0 + x))


def times_trig(values: np.ndarray, trig: float | np.ndarray) -> np.ndarray:
    """``values * trig`` for a real trigonometric factor, with +0 where ``trig == 0``.

    An unnormalized function can overflow to ``±inf`` where the exact value of the
    product is 0 (``sin(0) = 0``): the plain product would give ``inf * 0 = nan``. NaN
    values stay NaN.
    """
    with np.errstate(invalid="ignore"):
        product = np.multiply(values, trig)
    return np.where((np.asarray(trig) == 0) & ~np.isnan(values), 0.0, product)


def times_phase(
    values: np.ndarray, cos_part: float | np.ndarray, sin_part: float | np.ndarray
) -> np.ndarray:
    """``values * (cos_part + i sin_part)`` for real ``values``, built part by part.

    Unlike the complex product, it gives no NaN when ``values`` overflows to ``±inf``:
    each part is computed with :func:`times_trig`.
    """
    real = times_trig(values, cos_part)
    imag = times_trig(values, sin_part)
    out = np.empty(np.broadcast(real, imag).shape, dtype=complex)
    out.real = real
    out.imag = imag
    return out


# ---------------------------------------------------------------------------------------
# Extended-exponent ("X-number") arithmetic, derivatives and the all-degrees kernel.
#
# An X-number is a pair ``(mantissa, exponent)`` of a float array and an int64 array
# with the value ``mantissa * 2**exponent``. Linear combinations align the exponents
# before adding, so values far below the smallest float (sectoral seeds ``∝ sin^m θ``
# for large m, or the ``(n+m)!/(n-m)!`` factor of the unnormalized functions) keep
# their full relative precision until the final conversion to float.
#
# All the functions below work with the *signed kernel*
# ``P̄_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m`` with the signed m, so that
# ``P̄_n^{-m} = (-1)^m P̄_n^m`` and ``P̄_n^m = 0`` for ``|m| > n``. In this normalization
# the identities without the Condon-Shortley phase read
#
#   dP̄_n^m/dθ = 1/2 [c⁻(n, m) P̄_n^{m-1} - c⁺(n, m) P̄_n^{m+1}],
#   m P̄_n^m / sin θ = 1/2 sqrt((2n+1)/(2n-1))
#                     [sqrt((n-m)(n-m-1)) P̄_{n-1}^{m+1} + sqrt((n+m-1)(n+m)) P̄_{n-1}^{m-1}],
#
# with ``c⁻(n, m) = sqrt((n+m)(n-m+1))`` and ``c⁺(n, m) = sqrt((n+m+1)(n-m))``. They hold
# for every signed m (m = 0 included, through ``P̄^{-1} = -P̄^1``) and never divide by
# ``sin θ``, so they are exact at the poles. Applying the first one twice gives
#
#   d²P̄_n^m/dθ² = 1/4 [c⁻(m) c⁻(m-1) P̄^{m-2} - 2 (n(n+1) - m²) P̄^m
#                      + c⁺(m) c⁺(m+1) P̄^{m+2}].

XNumber = tuple[np.ndarray, np.ndarray]

# Exponent given to zero terms when aligning exponents (they must not win the maximum).
_ZERO_EXP = -(1 << 40)
# Relative shifts below this are exact zeros in float64 (mantissas are below 1).
_SHIFT_LIMIT = 1 << 12


def _xzeros(shape: tuple[int, ...]) -> XNumber:
    return np.zeros(shape), np.zeros(shape, dtype=np.int64)


def xlincomb(*terms: tuple[float | np.ndarray, np.ndarray, np.ndarray]) -> XNumber:
    """``Σ c_i X_i`` for terms ``(c_i, mantissa_i, exponent_i)``, as a normalized X-number.

    The coefficients are floats or arrays broadcastable against the mantissas. Zero
    terms (zero mantissa or coefficient) never decide the common exponent.
    """
    exps = [
        np.where((mant == 0) | (np.asarray(coef) == 0), _ZERO_EXP, exp)
        for coef, mant, exp in terms
    ]
    top = reduce(np.maximum, exps)
    total: np.ndarray | None = None
    for (coef, mant, _), exp in zip(terms, exps, strict=True):
        shift = np.maximum(exp - top, -_SHIFT_LIMIT).astype(np.int32)
        part = coef * np.ldexp(mant, shift)
        total = part if total is None else total + part
    assert total is not None
    mant, exp = np.frexp(total)
    return mant, top + exp


def to_float(
    mant: np.ndarray, exp: np.ndarray, factor: tuple[object, object]
) -> np.ndarray:
    """Float value of an X-number times ``factor = (mantissa, exponent)``.

    The factor's parts are scalars or arrays broadcastable against the X-number; it is
    applied before the conversion, so the product only overflows or underflows when
    its true value is beyond the float range.
    """
    f_mant, f_exp = factor
    return _to_float(mant * f_mant, exp + f_exp)


def xkernel(n: int, m: int, x: float | np.ndarray, s: float | np.ndarray) -> XNumber:
    """The signed kernel ``P̄_n^m`` (any integer m) as an X-number.

    ``P̄_n^{-m} = (-1)^m P̄_n^m``, and 0 when ``|m| > n``. ``s`` is ``sin θ`` (or
    ``sqrt(1 - x^2)``).
    """
    a = abs(m)
    if a > n:
        return _xzeros(np.broadcast(np.asarray(x), np.asarray(s)).shape)
    mant, exp = _scaled_normalized_assoc_legendre(n, a, x, s)
    if m < 0 and a % 2:
        mant = -mant
    return mant, exp


def _c_minus(n: int, m: int | np.ndarray) -> np.ndarray:
    """``sqrt((n+m)(n-m+1))``, the coefficient of ``P̄^{m-1}`` in ``dP̄^m/dθ``."""
    m = np.asarray(m)
    return np.sqrt(np.maximum((n + m) * (n - m + 1), 0).astype(float))


def _c_plus(n: int, m: int | np.ndarray) -> np.ndarray:
    """``sqrt((n+m+1)(n-m))``, the coefficient of ``P̄^{m+1}`` in ``dP̄^m/dθ``."""
    m = np.asarray(m)
    return np.sqrt(np.maximum((n + m + 1) * (n - m), 0).astype(float))


def stencil_coefficients(
    n: int, m: int | np.ndarray, diff_n: int
) -> list[tuple[np.ndarray, ...]]:
    """Coefficients of the θ-derivative stencils of the signed kernel.

    Returns, for the derivatives ``1..diff_n``, tuples ``(c_{-2}, c_{-1}, c_0, c_1, c_2)``
    such that ``d^k P̄^m/dθ^k = Σ_j c_j P̄^{m+j}``.
    """
    if diff_n == 0:
        return []
    m = np.asarray(m)
    cm, cp = _c_minus(n, m), _c_plus(n, m)
    zero = np.zeros_like(cm)
    result: list[tuple[np.ndarray, ...]] = [(zero, 0.5 * cm, zero, -0.5 * cp, zero)]
    if diff_n >= 2:
        middle = -0.5 * (n * (n + 1) - m * m).astype(float)
        result.append(
            (
                0.25 * cm * _c_minus(n, m - 1),
                zero,
                middle,
                zero,
                0.25 * cp * _c_plus(n, m + 1),
            )
        )
    return result[:diff_n]


def m_over_sin_coefficients(n: int, m: int | np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``(c_lo, c_hi)`` with ``m P̄_n^m / sin θ = c_lo P̄_{n-1}^{m-1} + c_hi P̄_{n-1}^{m+1}``.

    Valid for ``n >= 1`` and every signed m.
    """
    k = 0.5 * math.sqrt((2 * n + 1) / (2 * n - 1))
    m = np.asarray(m)
    lo = k * np.sqrt(np.maximum((n + m - 1) * (n + m), 0).astype(float))
    hi = k * np.sqrt(np.maximum((n - m) * (n - m - 1), 0).astype(float))
    return lo, hi


def kernel_theta_derivatives(
    n: int, m: int, x: float | np.ndarray, s: float | np.ndarray, diff_n: int
) -> list[XNumber]:
    """``[P̄_n^m, dP̄_n^m/dθ, d²P̄_n^m/dθ²][:diff_n + 1]`` (signed kernel, X-numbers).

    Uses the neighbouring orders ``m ± 1`` (and ``m ± 2``), each from the O(n) single
    order recurrence: no division by ``sin θ``, so the poles are exact.
    """
    values = {k: xkernel(n, k, x, s) for k in range(m - diff_n, m + diff_n + 1)}
    result = [values[m]]
    for coefs in stencil_coefficients(n, m, diff_n):
        terms = [
            (float(c), *values[m + j - 2])
            for j, c in enumerate(coefs)
            if m + j - 2 in values and float(c) != 0.0
        ]
        result.append(xlincomb(*terms) if terms else _xzeros(values[m][0].shape))
    return result


def kernel_m_over_sin(
    n: int, m: int, x: float | np.ndarray, s: float | np.ndarray
) -> XNumber:
    """``m P̄_n^m / sin θ`` (signed kernel, X-number), finite and exact at the poles."""
    if n == 0 or m == 0 or abs(m) > n:
        return _xzeros(np.broadcast(np.asarray(x), np.asarray(s)).shape)
    lo, hi = m_over_sin_coefficients(n, m)
    return xlincomb(
        (float(lo), *xkernel(n - 1, m - 1, x, s)),
        (float(hi), *xkernel(n - 1, m + 1, x, s)),
    )


def kernel_rows(L: int, x: float | np.ndarray, s: float | np.ndarray) -> Iterator[XNumber]:
    """Yield the rows ``P̄_n^m``, ``m = 0..n``, for ``n = 0..L`` in one sweep.

    Each row is an X-number of shape ``(n + 1, *shape)``. Every order m keeps its own
    exponent array and the sectoral seeds are built incrementally in m, so the total
    cost is O(L² N) and nothing underflows or overflows before the final conversion
    (the X-numbers of Fukushima, J. Geodesy 86, 2012).

    The yielded arrays are views into buffers that the next step overwrites: use (or
    copy) them before advancing the iterator.
    """
    x = np.asarray(x, dtype=float)
    s = np.asarray(s, dtype=float)
    shape = np.broadcast(x, s).shape
    x = np.broadcast_to(x, shape)
    s_mant, s_exp = np.frexp(np.broadcast_to(s, shape))
    prev = np.zeros((L + 1,) + shape)
    curr = np.zeros((L + 1,) + shape)
    exp = np.zeros((L + 1,) + shape, dtype=np.int64)
    curr[0] = _INV_SQRT_4PI
    yield curr[:1], exp[:1]
    column = (slice(None),) + (None,) * len(shape)
    with np.errstate(all="ignore"):
        for n in range(1, L + 1):
            # Sectoral seed P̄_n^n from P̄_{n-1}^{n-1}, before the column n-1 moves on.
            seed, e = np.frexp(curr[n - 1] * (math.sqrt((2 * n + 1) / (2 * n)) * s_mant))
            seed_exp = exp[n - 1] + e + s_exp
            if n >= 2:
                ms = np.arange(n - 1, dtype=float)
                a = np.sqrt((4.0 * n * n - 1.0) / (n * n - ms * ms))
                b = np.sqrt(((n - 1.0) ** 2 - ms * ms) / (4.0 * (n - 1.0) ** 2 - 1.0))
                new = a[column] * (x * curr[: n - 1] - b[column] * prev[: n - 1])
                prev[: n - 1] = curr[: n - 1]
                curr[: n - 1] = new
            prev[n - 1] = curr[n - 1]
            curr[n - 1] = math.sqrt(2 * n + 1) * x * curr[n - 1]
            curr[n], prev[n], exp[n] = seed, 0.0, seed_exp
            if n % _RESCALE_EVERY == 0:
                # Joint rescaling of each column keeps the ratio of its two values exact.
                _, e = np.frexp(np.maximum(np.abs(prev[: n + 1]), np.abs(curr[: n + 1])))
                prev[: n + 1] = np.ldexp(prev[: n + 1], -e)
                curr[: n + 1] = np.ldexp(curr[: n + 1], -e)
                exp[: n + 1] += e
            yield curr[: n + 1], exp[: n + 1]


def signed_row(mant: np.ndarray, exp: np.ndarray, pad: int = 0) -> XNumber:
    """Extend a row ``m = 0..n`` to ``m = -n-pad..n+pad``.

    Uses ``P̄^{-m} = (-1)^m P̄^m`` and zeros beyond ``|m| = n``.
    """
    n = mant.shape[0] - 1
    signs = np.where(np.arange(n, 0, -1) % 2 == 1, -1.0, 1.0)
    signs = signs.reshape((n,) + (1,) * (mant.ndim - 1))
    zeros = np.zeros((pad,) + mant.shape[1:])
    izeros = np.zeros((pad,) + mant.shape[1:], dtype=np.int64)
    full_mant = np.concatenate([zeros, signs * mant[:0:-1], mant, zeros])
    full_exp = np.concatenate([izeros, exp[:0:-1], exp, izeros])
    return full_mant, full_exp


def row_theta_derivatives(
    n: int, mant: np.ndarray, exp: np.ndarray, diff_n: int
) -> list[XNumber]:
    """``[P̄, dP̄/dθ, d²P̄/dθ²][:diff_n + 1]`` for the signed row ``m = -n..n``.

    ``mant`` and ``exp`` hold the row ``m = 0..n`` as yielded by :func:`kernel_rows`.
    """
    full_mant, full_exp = signed_row(mant, exp, pad=2)
    size = 2 * n + 1
    result = [(full_mant[2 : 2 + size], full_exp[2 : 2 + size])]
    if diff_n == 0:
        return result
    ms = np.arange(-n, n + 1)
    col = (size,) + (1,) * (mant.ndim - 1)
    for coefs in stencil_coefficients(n, ms, diff_n):
        terms = [
            (c.reshape(col), full_mant[j : j + size], full_exp[j : j + size])
            for j, c in enumerate(coefs)
            if np.any(c != 0)
        ]
        result.append(xlincomb(*terms) if terms else _xzeros(result[0][0].shape))
    return result


def row_m_over_sin(n: int, prev_mant: np.ndarray, prev_exp: np.ndarray) -> XNumber:
    """``m P̄_n^m / sin θ`` for ``m = -n..n`` from the row ``m = 0..n-1`` of degree n-1."""
    size = 2 * n + 1
    if n == 0:
        return _xzeros((size,) + prev_mant.shape[1:])
    # Degree n-1 for m = -(n+1)..n+1.
    full_mant, full_exp = signed_row(prev_mant, prev_exp, pad=2)
    lo, hi = m_over_sin_coefficients(n, np.arange(-n, n + 1))
    col = (size,) + (1,) * (prev_mant.ndim - 1)
    return xlincomb(
        (lo.reshape(col), full_mant[0:size], full_exp[0:size]),
        (hi.reshape(col), full_mant[2 : 2 + size], full_exp[2 : 2 + size]),
    )


def row_inv_kernel_norm(n: int) -> tuple[np.ndarray, np.ndarray]:
    """``1 / N_n^m`` for ``m = -n..n`` as ``(mantissa, exponent)`` arrays.

    ``log2 (n+|m|)!/(n-|m|)!`` is accumulated in m from the exact integer factors,
    whose binary mantissas and exponents are summed apart, so the relative error stays
    at a few ulps times ``n``.
    """
    k = np.arange(1, n + 1, dtype=float)
    t_mant, t_exp = np.frexp((n + k) * (n - k + 1))  # exact integers below 2**53
    log2_mant = np.concatenate([[0.0], np.cumsum(np.log2(t_mant))])
    int_exp = np.concatenate([[0], np.cumsum(t_exp)]).astype(np.int64)
    signs = np.concatenate([-np.ones(n, dtype=np.int64), np.ones(n + 1, dtype=np.int64)])
    absm = np.abs(np.arange(-n, n + 1))
    # 1/N = 2^(base + 0.5 sign (log2_mant + int_exp)), with the integer half kept exact.
    whole_exp = signs * int_exp[absm]
    half_int = np.floor_divide(whole_exp, 2)
    frac = (
        0.5 * math.log2(4.0 * math.pi / (2 * n + 1))
        + 0.5 * signs * log2_mant[absm]
        + 0.5 * (whole_exp - 2 * half_int)
    )
    whole = np.floor(frac)
    return np.exp2(frac - whole), half_int + whole.astype(np.int64)


def legendre_p_rows(L: int, x: float | np.ndarray) -> np.ndarray:
    """``P_0(x), ..., P_L(x)`` stacked on a leading axis (Bonnet's recurrence)."""
    x = np.asarray(x, dtype=float)
    out = np.empty((L + 1,) + x.shape)
    out[0] = 1.0
    if L >= 1:
        out[1] = x
    with np.errstate(all="ignore"):  # |x| > 1 may overflow to inf: that is the value
        for k in range(2, L + 1):
            out[k] = ((2 * k - 1) * x * out[k - 1] - (k - 1) * out[k - 2]) / k
    return out


def x_pole_limits(n: int, a: int) -> tuple[float, float]:
    """Limits at ``x = 1`` of ``dP_n^a/dx`` and ``d²P_n^a/dx²`` (``0 <= a <= n``).

    ``P_n^a`` is the unnormalized function without the Condon-Shortley phase.

    With ``t = 1 - x``, ``P_n^a = t^(a/2) (2 - t)^(a/2) Q(1 - t)`` where
    ``Q = d^a P_n/dx^a`` and ``Q^(k)(1) = P_n^(a+k)(1) = (n+j)!/(2^j j! (n-j)!)`` with
    ``j = a + k``. The first derivative is infinite for ``a = 1`` and the second for
    ``a = 1, 3``; both vanish for ``a >= 5``. At ``x = -1`` use
    ``f^(k)(-1) = (-1)^(k+n+a) f^(k)(1)``.
    """
    if a % 2:
        if a == 1:
            return -math.inf, -math.inf
        if a == 3:
            return 0.0, math.inf
        return 0.0, 0.0
    j = a // 2
    if j > 2:
        return 0.0, 0.0

    def legendre_derivative_at_1(k: int) -> float:
        order = a + k
        if order > n:
            return 0.0
        return math.prod(range(n - order + 1, n + order + 1)) / (
            2**order * math.factorial(order)
        )

    # Coefficients of t^1 and t^2 of t^j (2 - t)^j Q(1 - t).
    coef = [0.0, 0.0, 0.0]
    for i in range(j + 1):
        binom = math.comb(j, i) * 2.0 ** (j - i) * (-1) ** i
        for k in range(3 - j - i):
            coef[j + i + k] += (
                binom * legendre_derivative_at_1(k) * (-1) ** k / math.factorial(k)
            )
    return -coef[1], 2.0 * coef[2]


# ---------------------------------------------------------------------------------------
# Associated Legendre functions of type 3 (Hobson), for complex z off the cut [-1, 1].


def _ldexp_complex(z: np.ndarray, e: np.ndarray) -> np.ndarray:
    """``z * 2**e`` for complex ``z`` (``np.ldexp`` only takes real mantissas)."""
    e = np.clip(e, -_EXP_LIMIT, _EXP_LIMIT).astype(np.int32)
    out = np.empty(np.broadcast(z, e).shape, dtype=complex)
    with np.errstate(all="ignore"):
        out.real = np.ldexp(z.real, e)
        out.imag = np.ldexp(z.imag, e)
    return out


def _xnormalize_complex(mant: np.ndarray, exp: np.ndarray) -> XNumber:
    """Move the binary exponent of a complex mantissa into ``exp`` (|parts| < 1)."""
    _, e = np.frexp(np.maximum(np.abs(mant.real), np.abs(mant.imag)))
    return _ldexp_complex(mant, -e), exp + e


def hobson_kernel(n: int, a: int, z: complex | np.ndarray) -> XNumber:
    """Normalized type-3 function ``sqrt((2n+1)/(4π) (n-a)!/(n+a)!) P_n^a(z)`` (a >= 0).

    ``P_n^a(z) = (z+1)^(a/2) (z-1)^(a/2) d^a P_n/dz^a`` is the associated Legendre
    function of type 3 (Hobson; DLMF 14.3.6 and 14.7.11), analytic in the complex plane
    cut along ``[-1, 1]``. It satisfies the same recurrence in the degree as the Ferrers
    function, with the seed ``P_a^a = (2a-1)!! (z+1)^(a/2) (z-1)^(a/2)``. The recurrence
    is forward in the degree, which is stable because ``P_n^a`` is the dominant solution
    (``Q_n^a`` is the minimal one) everywhere off the cut and neutral on it.

    The result is a complex X-number: the mantissa and the exponent are rescaled at
    every step, so nothing overflows or underflows before the final conversion, even
    when ``|z|`` is large. Non-finite points give NaN (without warnings).
    """
    z = np.asarray(z, dtype=complex)
    shape = z.shape
    zero_exp = np.zeros(shape, dtype=np.int64)
    pmm = np.full(shape, _INV_SQRT_4PI, dtype=complex)
    exp = zero_exp.copy()
    with np.errstate(all="ignore"):
        w = np.sqrt(z - 1.0) * np.sqrt(z + 1.0)
        w_mant, w_exp = _xnormalize_complex(w, zero_exp)
        for k in range(1, a + 1):
            pmm, exp = _xnormalize_complex(
                pmm * (math.sqrt((2 * k + 1) / (2 * k)) * w_mant), exp + w_exp
            )
    if n == a:
        return pmm, exp
    with np.errstate(all="ignore"):
        pm1 = math.sqrt(2 * a + 3) * z * pmm
        # Rescale before the first step, so that z * pm1 cannot overflow for |z| large.
        _, e = np.frexp(
            np.maximum(
                np.maximum(np.abs(pmm.real), np.abs(pmm.imag)),
                np.maximum(np.abs(pm1.real), np.abs(pm1.imag)),
            )
        )
        pmm, pm1 = _ldexp_complex(pmm, -e), _ldexp_complex(pm1, -e)
        exp = exp + e
        for ell in range(a + 2, n + 1):
            alpha = math.sqrt((4 * ell * ell - 1) / (ell * ell - a * a))
            beta = math.sqrt(((ell - 1) ** 2 - a * a) / (4 * (ell - 1) ** 2 - 1))
            pmm, pm1 = pm1, alpha * (z * pm1 - beta * pmm)
            # Joint rescaling by the larger of the two keeps their ratio exact.
            top = np.maximum(
                np.maximum(np.abs(pmm.real), np.abs(pmm.imag)),
                np.maximum(np.abs(pm1.real), np.abs(pm1.imag)),
            )
            _, e = np.frexp(top)
            pmm, pm1 = _ldexp_complex(pmm, -e), _ldexp_complex(pm1, -e)
            exp = exp + e
    return pm1, exp


def hobson_to_complex(mant: np.ndarray, exp: np.ndarray, factor: tuple[float, int]):
    """Complex value of a complex X-number times ``factor = (mantissa, exponent)``."""
    f_mant, f_exp = factor
    return _ldexp_complex(mant * f_mant, exp + f_exp)
