"""Arbitrary precision evaluation with mpmath (``backend="mpmath"`` and ``verify=``).

The functions apply the same normalized recurrences as :mod:`polyharmonics._numeric`
to ``mpf``/``mpc`` numbers. mpmath numbers have an unbounded exponent, so no extended
exponent bookkeeping is needed. Everything runs inside :func:`precision`, which holds a
module-level lock and enters ``mp.workdps(dps + guard)``: the global ``mp.dps`` is
restored on exit, and concurrent calls from several threads are serialized, so none of
them sees the working precision of another (mpmath has a single, process-wide context).
Code that uses mpmath's global context in another thread *at the same time* can still
see the temporary working precision.

The kernel is the signed normalized function
``P̄_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m``; the convention factors mirror
:func:`polyharmonics.conventions._kernel_scale` and
:func:`polyharmonics._numeric.inv_kernel_norm`.
"""

from __future__ import annotations

import math
import threading
import warnings
from contextlib import contextmanager
from functools import lru_cache
from typing import Any, Callable, Iterator, Literal

import numpy as np
from mpmath import mp

from .conventions import Norm, csphase_factor
from .warnings import PrecisionWarning

Kind = Literal["legendre", "complex", "real"]

#: Default number of decimal digits of the reference used by ``verify``.
VERIFY_DPS = 30
#: At most this many points of an array are re-evaluated by ``verify``.
VERIFY_SAMPLE = 64


def guard_digits(n: int) -> int:
    """Extra decimal digits for a recurrence of ``n`` steps (rounding grows like n)."""
    return 10 + len(str(n))


#: Serializes every section that changes the precision of the global mpmath context.
_LOCK = threading.RLock()


def working_precision(dps: int | None, n: int) -> tuple[int, int]:
    """``(output dps, working dps)``; ``None`` uses the current ``mp.dps``.

    Call it while holding the lock (:func:`precision` does): otherwise ``mp.dps`` may be
    the temporary working precision of another thread.
    """
    out = mp.dps if dps is None else dps
    return out, out + guard_digits(n)


@contextmanager
def precision(dps: int | None, n: int) -> Iterator[int]:
    """Hold the lock and work at ``dps`` plus guard digits; yield the output dps.

    ``dps=None`` is read as the caller's ``mp.dps`` inside the lock. Round the results
    with :func:`round_result` before leaving the block.
    """
    with _LOCK:
        out, work = working_precision(dps, n)
        with mp.workdps(work):
            yield out


@contextmanager
def locked_workdps(dps: int) -> Iterator[None]:
    """``mpmath.workdps(dps)`` holding the lock of the global mpmath context.

    Every change of the precision of the process-wide mpmath context goes through this
    lock (or :func:`locked_workprec` and :func:`precision`), so that threads never see,
    or restore, each other's temporary precision.
    """
    with _LOCK, mp.workdps(dps):
        yield


@contextmanager
def locked_workprec(prec: int) -> Iterator[None]:
    """``mpmath.workprec(prec)`` (bits) holding the lock (see :func:`locked_workdps`)."""
    with _LOCK, mp.workprec(prec):
        yield


def round_result(values: Any, dps: int) -> Any:
    """Round an mpmath number (or an object array of them) to ``dps`` digits."""
    with _LOCK, mp.workdps(dps):
        if isinstance(values, np.ndarray):
            out = np.empty(values.shape, dtype=object)
            for index, v in np.ndenumerate(values):
                out[index] = +v
            return out
        return +values


def map_points(fun: Callable[..., Any], *points: Any) -> Any:
    """Apply ``fun`` to scalars, or item by item to broadcast object arrays."""
    if not any(isinstance(p, np.ndarray) for p in points):
        return fun(*points)
    arrays = np.broadcast_arrays(*(np.asarray(p, dtype=object) for p in points))
    out = np.empty(arrays[0].shape, dtype=object)
    for index in np.ndindex(out.shape):
        out[index] = fun(*(a[index] for a in arrays))
    return out


@lru_cache(maxsize=64)
def _coefficients(n: int, a: int, prec: int) -> tuple[tuple[Any, ...], ...]:
    """Seed and recurrence coefficients of the kernel at the binary precision ``prec``."""
    with mp.workprec(prec):
        seed = tuple(mp.sqrt(mp.mpf(2 * k + 1) / (2 * k)) for k in range(1, a + 1))
        alpha = tuple(
            mp.sqrt(mp.mpf(4 * ell * ell - 1) / (ell * ell - a * a))
            for ell in range(a + 2, n + 1)
        )
        beta = tuple(
            mp.sqrt(mp.mpf((ell - 1) ** 2 - a * a) / (4 * (ell - 1) ** 2 - 1))
            for ell in range(a + 2, n + 1)
        )
        first = (1 / mp.sqrt(4 * mp.pi), mp.sqrt(2 * a + 3))
    return (first, seed, alpha, beta)


def kernel(n: int, a: int, x: Any, s: Any) -> tuple[Any, Any]:
    """``(P̄_n^a, P̄_{n-1}^a)`` for ``0 <= a <= n`` (``P̄_{n-1}^a = 0`` when n = a).

    ``s`` is the factor of the seed: ``sqrt(1 - x^2)`` or ``sin θ`` (Ferrers) or
    ``sqrt(z - 1) sqrt(z + 1)`` (Hobson). Real or complex mpmath numbers.
    """
    (inv_sqrt_4pi, root), seed, alpha, beta = _coefficients(n, a, mp.prec)
    p = inv_sqrt_4pi
    for c in seed:
        p = p * c * s
    if n == a:
        return p, mp.zero
    prev, curr = p, root * x * p
    for al, be in zip(alpha, beta, strict=True):
        prev, curr = curr, al * (x * curr - be * prev)
    return curr, prev


def legendre(n: int, x: Any) -> tuple[Any, Any]:
    """``(P_n(x), P_{n-1}(x))`` by Bonnet's recurrence (``P_{-1} = 0``)."""
    prev, curr = mp.zero, mp.one
    for k in range(1, n + 1):
        prev, curr = curr, ((2 * k - 1) * x * curr - (k - 1) * prev) / k
    return curr, prev


def kernel_scale(n: int, a: int, normalization: Norm, kind: Kind) -> Any:
    """mpmath version of :func:`polyharmonics.conventions._kernel_scale`."""
    two = 2 if a != 0 and kind != "complex" else 1
    if normalization == "orthonormal":
        if kind == "legendre":
            return mp.sqrt(2 * mp.pi)
        return mp.sqrt(two)
    if normalization == "4pi":
        return mp.sqrt(two * 4 * mp.pi)
    return mp.sqrt(two * 4 * mp.pi / (2 * n + 1))


def inv_kernel_norm(n: int, m: int) -> Any:
    """``1 / N_n^m`` with ``N_n^m = sqrt((2n+1)/(4π) (n-m)!/(n+m)!)`` (signed m)."""
    a = abs(m)
    ratio = mp.mpf(math.prod(range(n - a + 1, n + a + 1)))
    if m < 0:
        ratio = 1 / ratio
    return mp.sqrt(4 * mp.pi / (2 * n + 1) * ratio)


def convention_factor(
    n: int,
    m: int,
    normalization: Norm,
    csphase: bool,
    kind: Kind,
    hobson: bool = False,
) -> Any:
    """Factor ``F`` such that the function of the convention is ``F P̄_n^{|m|}``.

    ``kind`` is ``"legendre"`` (``P_n^m``), ``"complex"`` (the θ part of ``Y_n^m``) or
    ``"real"`` (the θ part of ``S_n^m``, built on ``P_n^{|m|}``). ``hobson`` selects the
    type-3 functions, whose negative orders have no ``(-1)^m``.
    """
    a = abs(m)
    order = a if kind == "real" else m
    sign = csphase_factor(m, csphase)
    if order < 0 and a % 2 and not hobson:
        sign = -sign  # P̄_n^{-a} = (-1)^a P̄_n^a (Ferrers)
    if normalization == "unnormalized":
        return sign * inv_kernel_norm(n, order)
    return sign * kernel_scale(n, a, normalization, kind)


def assoc_legendre_point(
    n: int,
    m: int,
    xv: Any,
    polar: bool,
    csphase: bool,
    normalization: Norm,
    hobson: bool,
) -> tuple[Any, Any]:
    """``(value, scale)`` of ``P_n^m`` at one mpmath point (``|m| <= n``).

    ``scale`` is ``|F| sqrt(|P̄_n|^2 + |P̄_{n-1}|^2)``, the local size of the function
    used by :func:`verify` (it does not vanish at the zeros of ``P_n^m``).
    """
    a = abs(m)
    if a > n:
        return (mp.mpc(0) if hobson else mp.zero), mp.zero
    if polar:
        x, s = mp.cos(xv), mp.sin(xv)
    elif hobson:
        x = mp.mpc(xv)
        s = mp.sqrt(x - 1) * mp.sqrt(x + 1)
    else:
        x = xv
        s = mp.sqrt((1 - x) * (1 + x)) if a else mp.zero
    k, k_prev = kernel(n, a, x, s)
    factor = convention_factor(n, m, normalization, csphase, "legendre", hobson)
    value = factor * k
    if hobson:
        value = mp.mpc(value)
    return value, abs(factor) * mp.sqrt(abs(k) ** 2 + abs(k_prev) ** 2)


def harmonic_point(
    n: int,
    m: int,
    th: Any,
    phi: Any,
    csphase: bool,
    normalization: Norm,
    real: bool,
) -> tuple[Any, Any]:
    """``(value, scale)`` of ``Y_n^m`` (or ``S_n^m``) at one point (``|m| <= n``)."""
    a = abs(m)
    if a > n:
        return (mp.zero if real else mp.mpc(0)), mp.zero
    k, k_prev = kernel(n, a, mp.cos(th), mp.sin(th))
    factor = convention_factor(n, m, normalization, csphase, "real" if real else "complex")
    if not real:
        trig = mp.expj(m * phi)
    elif m == 0:
        trig = mp.one
    else:
        trig = mp.cos(m * phi) if m > 0 else mp.sin(a * phi)
    value = factor * k * trig
    return value, abs(factor) * mp.sqrt(abs(k) ** 2 + abs(k_prev) ** 2)


def legendre_point(n: int, xv: Any, polar: bool) -> tuple[Any, Any]:
    """``(P_n, scale)`` at one point, with ``scale = sqrt(P_n^2 + P_{n-1}^2)``."""
    x = mp.cos(xv) if polar else xv
    p, p_prev = legendre(n, x)
    return p, mp.sqrt(abs(p) ** 2 + abs(p_prev) ** 2)


# Values below this size are compared in absolute terms: they are at most a few
# rounding errors of the smallest normal float away from 0 (underflow is not an error).
_FLOOR = float(np.finfo(float).tiny / np.finfo(float).eps)


def _deviation(result: Any, ref: Any, scale: Any) -> float:
    """Relative deviation of one float (complex) result from its mpmath reference."""
    rounded = complex(ref) if isinstance(ref, mp.mpc) else float(ref)
    if result == rounded:
        return 0.0  # also when the true value overflows to inf or underflows to 0
    if not np.isfinite(result):
        return math.inf
    err = abs(mp.mpmathify(complex(result)) - ref)
    return float(err / max(abs(ref), scale, _FLOOR))


def verify(
    values: Any,
    points: tuple[Any, ...],
    reference: Callable[..., tuple[Any, Any]],
    tolerance: float,
    dps: int | None,
    n: int,
    label: str,
    stacklevel: int = 3,
) -> float:
    """Compare float results with an mpmath re-evaluation and warn on large deviations.

    Args:
        values: the float (complex) result, a number or an array.
        points: the float (complex) points that produced it, broadcastable.
        reference: ``reference(*mp_points) -> (value, scale)`` in mpmath.
        tolerance: largest accepted relative deviation.
        dps: decimal digits of the reference (default :data:`VERIFY_DPS`).
        n: degree (sets the guard digits).
        label: name of the function for the warning message.

    The deviation at a point is ``|f - ref| / max(|ref|, scale, 1e-292)``, where
    ``scale`` is the local size of the function (see :func:`assoc_legendre_point`), so
    the zeros of the function do not give false alarms. A result equal to the reference
    rounded to float counts as exact, also when the true value overflows to ``inf`` or
    underflows to 0, since no float is closer. At most :data:`VERIFY_SAMPLE` points, evenly
    spread over the flattened array, are re-evaluated.

    Returns:
        The largest deviation found. Issues a :class:`PrecisionWarning` if it exceeds
        ``tolerance``.
    """
    arrays = np.broadcast_arrays(*(np.asarray(p) for p in points), np.asarray(values))
    flat = [a.reshape(-1) for a in arrays]
    size = flat[0].size
    if size == 0:
        return 0.0
    count = min(size, VERIFY_SAMPLE)
    indices = np.unique(np.linspace(0, size - 1, count).round().astype(np.int64))
    worst, where = 0.0, None
    with precision(VERIFY_DPS if dps is None else dps, n):
        for i in indices:
            args = [
                mp.mpmathify(complex(f[i]) if f.dtype.kind == "c" else float(f[i]))
                for f in flat[:-1]
            ]
            ref, scale = reference(*args)
            deviation = _deviation(flat[-1][i], ref, scale)
            if deviation > worst or math.isnan(deviation):
                worst = math.inf if math.isnan(deviation) else deviation
                where = tuple(f[i].item() for f in flat[:-1])
    if worst > tolerance:
        warnings.warn(
            f"{label}: the float result deviates from the mpmath reference by "
            f"{worst:.3g} (relative) at {where[0] if where and len(where) == 1 else where}"
            f", above the tolerance {tolerance:g}",
            PrecisionWarning,
            stacklevel=stacklevel,
        )
    return worst
