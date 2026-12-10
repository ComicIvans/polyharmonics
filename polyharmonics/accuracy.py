"""Accuracy tables of the float functions against high-precision references.

:func:`accuracy_table` evaluates :func:`~polyharmonics.legendre`,
:func:`~polyharmonics.associated_legendre` or :func:`~polyharmonics.spherical_harmonic`
(and, optionally, scipy or any other callable) in double precision on a grid of points,
and compares the results with a reference computed at ``dps`` decimal digits. It
returns an :class:`AccuracyTable`, a list of :class:`AccuracyRow` (one row per
candidate, degree and order) with :meth:`~AccuracyTable.to_markdown` and
:meth:`~AccuracyTable.to_csv`.

The reference
    The reference does not use any code of the functions it checks. It evaluates the
    Rodrigues formula (without the Condon-Shortley phase)

    ``P_n^a(x) = (1 - x^2)^(a/2) / (2^n n!) d^(n+a)/dx^(n+a) (x^2 - 1)^n``,

    expanded with exact integer coefficients, as a polynomial in ``x^2``. Horner's rule
    runs in fixed-point integer arithmetic with a rigorous error bound: the number of
    fraction bits starts from the size of the coefficients and is raised until the
    bound is below ``10^-dps`` times the local size of the function (the explicit
    expansion cancels heavily, hundreds of digits for ``n = 1000``, so a fixed working
    precision would not do). Points ``x`` given as floats are exact binary fractions;
    angles are converted with ``cos θ`` and ``sin θ`` at the working precision. The
    convention factors are written out here from their definitions: negative orders use
    ``P_n^{-a} = (-1)^a (n-a)!/(n+a)! P_n^a``, the normalized functions the factors of
    :mod:`polyharmonics.conventions` (with exact factorial ratios and ``mpmath.pi``),
    and ``Y_n^m = N P_n^m(cos θ) e^{imφ}``. The tests check it against
    ``mpmath.legenp``, ``mpmath.spherharm`` (times ``(-1)^m``) and sympy's exact
    values. (``mpmath.legenp`` itself is not used: its hypergeometric series takes
    seconds near ``x = -1`` and fails at the zeros of the function.)

The error measures
    For a float result ``f`` and its reference ``r`` the table reports, over the points
    of a row, the largest and the median of

    * the relative error ``|f - r| / d`` and
    * the error in units in the last place, ``|f - r| / spacing(d)`` (see
      :func:`ulp_error`),

    where the denominator ``d`` depends on ``metric``. With ``"local"`` (default) it is
    the local size of the function, ``d = |K| sqrt(P̄_n^a(x)^2 + P̄_{n-1}^a(x)^2)``
    with ``a = |m|``, the normalized functions
    ``P̄_k^a = sqrt((2k+1)/(4π) (k-a)!/(k+a)!) P_k^a`` and the constant ``K`` for which
    the function is ``K P̄_n^a`` (times ``e^{imφ}``). It equals ``|r|`` up to a factor
    of order one away from the zeros of the function and does not vanish at them: an
    oscillating function cannot be computed with a small *relative* error next to its
    zeros, where the result is the difference of two large numbers. (This is the
    measure of the ``verify=`` option of the functions.) With ``"pointwise"``,
    ``d = |r|``: the error is infinite where the reference is exactly 0 and the result
    is not (for example odd functions at ``x = 0``).

Underflow and overflow
    A point whose reference is outside the float range is not an error when the result
    is the closest float: it is counted as ``underflow`` when the reference (or ``d``)
    is below the smallest normal float and ``|f - r|`` is at most that number (the
    result is 0 or subnormal, with the sign, or for complex values the half-plane, of
    the reference: a subnormal result of the wrong sign is an error, measured in
    units of the smallest subnormal), and as ``overflow`` when ``|r|`` exceeds the largest
    float and ``f`` is the infinity of the right sign. Those points are left out of
    the errors; :attr:`AccuracyRow.log10_range` gives the range of ``log10 |r|`` and
    :attr:`AccuracyRow.max_log10_error` compares the nonzero subnormal results with
    the reference in log space. A result that is ``nan``, or infinite where the
    reference is finite, is counted in ``nonfinite`` and makes the errors infinite.
"""

from __future__ import annotations

import csv
import io
import math
import statistics
import warnings
from dataclasses import astuple, dataclass, fields
from pathlib import Path
from typing import (
    Any,
    Callable,
    Iterable,
    Literal,
    Sequence,
    SupportsIndex,
    Union,
    overload,
)

import numpy as np
from mpmath import mp
from numpy.typing import ArrayLike, NDArray

from ._mp import locked_workdps, locked_workprec
from ._validation import as_bool, as_degree, as_int, as_points

__all__ = [
    "AccuracyRow",
    "AccuracyTable",
    "accuracy_table",
    "default_points",
    "reference_values",
    "ulp_error",
]

Function = Literal["legendre", "associated_legendre", "spherical_harmonic"]
Metric = Literal["local", "pointwise"]
Candidate = Union[str, tuple[str, Callable[..., Any]]]

_FUNCTIONS: dict[str, Function] = {
    "legendre": "legendre",
    "p": "legendre",
    "associated_legendre": "associated_legendre",
    "pnm": "associated_legendre",
    "spherical_harmonic": "spherical_harmonic",
    "ynm": "spherical_harmonic",
}
_NORMALIZATIONS = ("unnormalized", "orthonormal", "4pi", "schmidt")
_CANDIDATES = ("polyharmonics", "polyharmonics-mpmath", "scipy")

#: Default degrees of :func:`accuracy_table`.
DEFAULT_DEGREES: tuple[int, ...] = (0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000)

_TINY = float(np.finfo(float).tiny)
_HUGE = float(np.finfo(float).max)
_LOG2_10 = math.log2(10)
_HALF_SUBNORMAL = mp.ldexp(1, -1075)

#: Per-call memo of the exact and fixed-point coefficients (see :func:`_kernel_pair`).
#: It is created for each set of points of one (n, m) and dropped afterwards: at
#: n = 1000 one entry holds big integers of several hundred kilobytes.
_Memo = dict[tuple[Any, ...], Any]


# --------------------------------------------------------------------------------------
# Reference: Rodrigues formula in fixed-point integer arithmetic
# --------------------------------------------------------------------------------------


def _rodrigues_coefficients(
    n: int, a: int, memo: _Memo
) -> tuple[tuple[int, ...], int, int]:
    """Integer coefficients of ``d^(n+a)/dx^(n+a) (x^2 - 1)^n = x^par Σ_j c_j (x^2)^j``.

    Returns ``(c, par, D)`` with ``D = 2^n n!``, so that
    ``P_n^a(x) = (1 - x^2)^(a/2) x^par Σ_j c_j (x^2)^j / D``.
    """
    key = ("exact", n, a)
    if key not in memo:
        memo[key] = _rodrigues_coefficients_uncached(n, a)
    result: tuple[tuple[int, ...], int, int] = memo[key]
    return result


def _rodrigues_coefficients_uncached(n: int, a: int) -> tuple[tuple[int, ...], int, int]:
    d = n + a
    k0 = (d + 1) // 2
    c = tuple(
        math.comb(n, k) * (-1 if (n - k) % 2 else 1) * math.perm(2 * k, d)
        for k in range(k0, n + 1)
    )
    return c, d % 2, (1 << n) * math.factorial(n)


def _fixed_coefficients(
    n: int, a: int, frac: int, memo: _Memo
) -> tuple[tuple[int, ...], int]:
    """Coefficients ``round(c_j 2^frac / D)`` and the error bound of their Horner sum.

    Returns ``(cs, bound)``: ``bound`` is an integer upper bound, in units of
    ``2^-frac``, of the error of the fixed-point Horner sum for any ``|y| <= 1``.
    """
    key = ("fixed", n, a, frac)
    if key in memo:
        cached: tuple[tuple[int, ...], int] = memo[key]
        return cached
    c, _, big_d = _rodrigues_coefficients(n, a, memo)
    cs = tuple((2 * (cj << frac) + big_d) // (2 * big_d) for cj in c)
    # Rounding of the coefficients (1/2 each), truncation of the products (1 each), and
    # the rounding of y (2^-frac) times sum_j j |c_j / D| <= sum_j j |cs_j| 2^-frac + J.
    weighted = sum(j * abs(cj) for j, cj in enumerate(cs))
    bound = 2 * len(cs) + 2 + (weighted >> frac) + 1
    memo[key] = (cs, bound)
    return cs, bound


def _start_bits(n: int, a: int, target: int, memo: _Memo) -> int:
    """First guess of the fraction bits of the fixed-point evaluation of ``P_n^a``.

    The error bound grows with ``Σ_j j |c_j| / D`` (the size of the coefficients), while
    the polynomial part ``P_n^a / (1-x^2)^(a/2)`` of a function whose normalized value
    ``P̄ = N P`` is of order one is about ``1/N``, with
    ``N ~ sqrt((n-a)!/(n+a)!)``: the difference of the two sizes is the cancellation.
    """
    c, _, big_d = _rodrigues_coefficients(n, a, memo)
    weighted = sum(j * abs(cj) for j, cj in enumerate(c)) + 1
    size = weighted.bit_length() - big_d.bit_length()
    log2_inv_norm = 0.5 * (math.lgamma(n + a + 1) - math.lgamma(n - a + 1)) / math.log(2)
    return target + 48 + max(0, size - int(log2_inv_norm)) + 2 * n.bit_length()


def _horner(cs: Sequence[int], y_fixed: int, frac: int) -> int:
    """``Σ_j cs_j y^j`` in fixed point (``2^-frac`` units), with ``y = y_fixed 2^-frac``."""
    acc = cs[-1]
    for cj in reversed(cs[:-1]):
        acc = ((acc * y_fixed) >> frac) + cj
    return acc


class _Point:
    """One evaluation point: ``x`` (an exact float) or an angle ``θ``."""

    __slots__ = ("value", "polar")

    def __init__(self, value: float, polar: bool) -> None:
        self.value = value
        self.polar = polar

    def x_and_s2(self, prec: int) -> tuple[Any, Any, Any]:
        """``(x, 1 - x^2, sin θ or None)`` as mpf at ``prec`` bits."""
        with locked_workprec(prec):
            if self.polar:
                t = mp.mpf(self.value)
                s = mp.sin(t)
                return mp.cos(t), s * s, s
            x = mp.mpf(self.value)
            return x, (1 - x) * (1 + x), None


def _y_fixed(x: Any, frac: int) -> int:
    """``floor(x^2 2^frac)`` from the exact binary value of the mpf ``x``."""
    man, exp = mp.mpf(x).man_exp
    shift = 2 * exp + frac
    sq = man * man
    return sq << shift if shift >= 0 else sq >> -shift


def _kernel_pair(n: int, a: int, point: _Point, dps: int, memo: _Memo) -> tuple[Any, Any]:
    """``(P_n^a, P_{n-1}^a)`` (unnormalized, no phase) at one point, to ``dps`` digits.

    The accuracy is relative to the local size
    ``sqrt(P_n^a^2 + ((2n-1)(n+a)/((2n+1)(n-a))) P_{n-1}^a^2)``.
    """
    target = int(dps * _LOG2_10) + 8
    degrees = [n] + ([n - 1] if n - 1 >= a else [])
    ratio2 = (
        mp.mpf((2 * n - 1) * (n + a)) / ((2 * n + 1) * (n - a)) if n - 1 >= a else mp.zero
    )
    frac = max(_start_bits(k, a, target, memo) for k in degrees)
    for _ in range(8):
        prec = frac + 64
        with locked_workprec(prec):
            x, s2, s = point.x_and_s2(prec)
            if a == 0:
                sin_part = mp.one
            elif point.polar:
                sin_part = s**a
            else:
                sin_part = mp.sqrt(s2) ** a if s2 > 0 else mp.zero
            y = _y_fixed(x, frac)
            values, bounds = [], []
            for k in degrees:
                cs, bound = _fixed_coefficients(k, a, frac, memo)
                par = (k + a) % 2
                xpar = x if par else mp.one
                total = _horner(cs, y, frac)
                factor = sin_part * xpar
                values.append(factor * mp.ldexp(mp.mpf(total), -frac))
                bounds.append(abs(factor) * mp.ldexp(mp.mpf(bound), -frac))
            current = values[0]
            previous = values[1] if len(values) > 1 else mp.zero
            scale = mp.sqrt(current**2 + ratio2 * previous**2)
            error = max(bounds[0], mp.sqrt(ratio2) * bounds[-1])
            if error == 0 or error <= scale * mp.ldexp(1, -target):
                return +current, +previous
            # Not accurate enough relative to the local size: add the missing bits.
            missing = int(mp.log(error / scale, 2)) + target if scale > 0 else frac
            frac += max(32, missing + 16)
    raise RuntimeError(  # pragma: no cover - the bound converges in one or two steps
        f"the reference of P_{n}^{a} at {point.value!r} did not converge"
    )


def _factorial_ratio(n: int, a: int) -> int:
    """``(n+a)!/(n-a)!`` as an exact integer (``a >= 0``)."""
    return math.prod(range(n - a + 1, n + a + 1))


def _convention_factor(function: Function, n: int, m: int, normalization: str) -> Any:
    """Signed factor ``K`` with ``f = K P_n^{|m|}`` (times ``e^{imφ}`` for ``Y``).

    Written from the definitions: no Condon-Shortley phase,
    ``P_n^{-a} = (-1)^a (n-a)!/(n+a)! P_n^a`` and the normalization factors with the
    signed order (``r = (n-m)!/(n+m)!``).
    """
    a = abs(m)
    big = mp.mpf(_factorial_ratio(n, a))
    # P_n^m = rho P_n^a with rho = 1 (m >= 0) or (-1)^a (n-a)!/(n+a)! (m < 0).
    rho = mp.one if m >= 0 else (-1) ** a / big
    # r = (n-m)!/(n+m)! with the signed m.
    r = 1 / big if m >= 0 else big
    delta = 1 if m == 0 else 0
    if function == "legendre" or normalization == "unnormalized":
        norm = mp.one
    elif function == "associated_legendre":
        if normalization == "orthonormal":
            norm = mp.sqrt(mp.mpf(2 * n + 1) / 2 * r)
        elif normalization == "4pi":
            norm = mp.sqrt((2 - delta) * (2 * n + 1) * r)
        else:
            norm = mp.sqrt((2 - delta) * r)
    elif normalization == "orthonormal":
        norm = mp.sqrt((2 * n + 1) / (4 * mp.pi) * r)
    elif normalization == "4pi":
        norm = mp.sqrt((2 * n + 1) * r)
    else:
        norm = mp.sqrt(r)
    return norm * rho


def _check_function(function: object) -> Function:
    if isinstance(function, str) and function.lower() in _FUNCTIONS:
        return _FUNCTIONS[function.lower()]
    raise ValueError(
        "function must be 'legendre', 'associated_legendre' or 'spherical_harmonic', "
        f"got {function!r}"
    )


def _check_normalization(function: Function, normalization: object) -> str | None:
    if function == "legendre":
        return None
    if normalization is None:
        return "orthonormal"
    if normalization not in _NORMALIZATIONS:
        raise ValueError(
            f"normalization must be one of {', '.join(map(repr, _NORMALIZATIONS))}, "
            f"got {normalization!r}"
        )
    return str(normalization)


def _check_dps(dps: object) -> int:
    if isinstance(dps, bool) or not isinstance(dps, (int, np.integer)) or dps < 20:
        raise ValueError(f"dps must be an integer >= 20, got {dps!r}")
    return int(dps)


def _reference_arrays(
    function: Function,
    n: int,
    m: int,
    first: np.ndarray,
    phi: np.ndarray | None,
    polar: bool,
    normalization: str | None,
    dps: int,
    cache: dict[tuple[int, int, float], tuple[Any, Any]] | None = None,
) -> tuple[list[Any], list[Any]]:
    """Reference values and local sizes (mpf/mpc lists) at the flattened points."""
    a = abs(m)
    norm = "unnormalized" if normalization is None else normalization
    with locked_workdps(dps + 10):
        factor = _convention_factor(function, n, m, norm)
        size = abs(factor)
        ratio = (
            mp.sqrt(mp.mpf((2 * n - 1) * (n + a)) / ((2 * n + 1) * (n - a)))
            if n - 1 >= a
            else mp.zero
        )
    use_polar = polar or function == "spherical_harmonic"
    values: list[Any] = []
    scales: list[Any] = []
    memo: _Memo = {}  # coefficients of this (n, |m|) only: released on return
    for i, v in enumerate(first.tolist()):
        key = (n, a, float(v))
        pair = cache.get(key) if cache is not None else None
        if pair is None:
            pair = _kernel_pair(n, a, _Point(float(v), use_polar), dps, memo)
            if cache is not None:
                cache[key] = pair
        current, previous = pair
        with locked_workdps(dps + 10):
            value = factor * current
            scale = size * mp.sqrt(current**2 + (ratio * previous) ** 2)
            if function == "spherical_harmonic":
                assert phi is not None
                value = value * mp.expj(m * mp.mpf(float(phi[i])))
            values.append(+value)
            scales.append(+scale)
    return values, scales


@overload
def reference_values(
    function: str,
    n: SupportsIndex,
    m: SupportsIndex = ...,
    /,
    at: Any = ...,
    phi: Any = ...,
    *,
    polar: bool = ...,
    normalization: str | None = ...,
    dps: int = ...,
    scale: Literal[False] = ...,
) -> NDArray[np.object_]: ...
@overload
def reference_values(
    function: str,
    n: SupportsIndex,
    m: SupportsIndex = ...,
    /,
    at: Any = ...,
    phi: Any = ...,
    *,
    polar: bool = ...,
    normalization: str | None = ...,
    dps: int = ...,
    scale: Literal[True],
) -> tuple[NDArray[np.object_], NDArray[np.object_]]: ...
@overload
def reference_values(
    function: str,
    n: SupportsIndex,
    m: SupportsIndex = ...,
    /,
    at: Any = ...,
    phi: Any = ...,
    *,
    polar: bool = ...,
    normalization: str | None = ...,
    dps: int = ...,
    scale: bool,
) -> NDArray[np.object_] | tuple[NDArray[np.object_], NDArray[np.object_]]: ...
def reference_values(
    function: str,
    n: SupportsIndex,
    m: SupportsIndex = 0,
    /,
    at: Any = None,
    phi: Any = None,
    *,
    polar: bool = False,
    normalization: str | None = None,
    dps: int = 50,
    scale: bool = False,
) -> NDArray[np.object_] | tuple[NDArray[np.object_], NDArray[np.object_]]:
    """High-precision reference values used by :func:`accuracy_table`.

    Args:
        function (str): Positional-only. ``"legendre"``, ``"associated_legendre"`` or
            ``"spherical_harmonic"``.
        n (int): Positional-only. The degree.
        m (int): Positional-only. The order (ignored for ``"legendre"``).
        at (float, array-like): The points (required): ``x`` in ``[-1, 1]``, or the
            angle θ with ``polar=True`` (always θ for ``"spherical_harmonic"``). They
            must be finite real numbers.
        phi (float, array-like): The azimuth φ (only for ``"spherical_harmonic"``),
            broadcast against ``at``.
        polar (bool): Keyword-only. Interpret ``at`` as θ (Legendre functions).
        normalization (str, None): Keyword-only. As in the functions of the package;
            None means ``"orthonormal"`` (``"legendre"`` has none).
        dps (int): Keyword-only. Decimal digits of the reference (at least 20).
        scale (bool): Keyword-only. Also return the local size of the function (the
            denominator of ``metric="local"`` in :func:`accuracy_table`).

    Returns:
        An object ``numpy.ndarray`` of ``mpf`` (``mpc`` for the spherical harmonics)
        with the broadcast shape of the points, or a pair ``(values, sizes)`` with
        ``scale=True``. The values follow the conventions of the package (no
        Condon-Shortley phase).

    Raises:
        TypeError: ``n`` or ``m`` is not an integer, ``at`` (or ``phi`` for the
            spherical harmonics) is missing or not real.
        ValueError: a point is not finite, or ``x`` is outside ``[-1, 1]``.

    Examples:
        >>> from polyharmonics.accuracy import reference_values
        >>> float(reference_values("legendre", 2, at=0.5)[()])
        -0.125
        >>> float(reference_values("associated_legendre", 2, -1, at=0.5,
        ...                        normalization="unnormalized")[()])
        -0.21650635094610965
        >>> complex(reference_values("spherical_harmonic", 1, 1, 0.0, 0.0)[()])
        0j
    """
    fun = _check_function(function)
    norm = _check_normalization(fun, normalization)
    dps = _check_dps(dps)
    n_int = as_degree(n)
    m_int = 0 if fun == "legendre" else as_int(m, "m")
    if at is None:
        raise TypeError("reference_values needs the points at=")
    points = np.asarray(as_points(at, "at")[0], dtype=float)
    if fun == "spherical_harmonic":
        if phi is None:
            raise TypeError("spherical_harmonic needs both at (θ) and phi")
        phi_values = np.asarray(as_points(phi, "phi")[0], dtype=float)
        points, phis = np.broadcast_arrays(points, phi_values)
        if not np.all(np.isfinite(phis)):
            raise ValueError("the points must be finite")
    else:
        phis = None
    if not np.all(np.isfinite(points)):
        raise ValueError("the points must be finite")
    shape = points.shape
    if abs(m_int) > n_int:
        zero = mp.mpc(0) if fun == "spherical_harmonic" else mp.zero
        out = np.empty(shape, dtype=object)
        out.fill(zero)
        return (out, out.copy()) if scale else out
    use_polar = polar or fun == "spherical_harmonic"
    if not use_polar and np.any(np.abs(points) > 1):
        raise ValueError("the points must lie in [-1, 1] (use polar=True for angles)")
    values, sizes = _reference_arrays(
        fun,
        n_int,
        m_int,
        points.reshape(-1),
        None if phis is None else phis.reshape(-1),
        use_polar,
        norm,
        dps,
    )
    out_values = np.empty(len(values), dtype=object)
    out_values[:] = values
    if not scale:
        return out_values.reshape(shape)
    out_sizes = np.empty(len(sizes), dtype=object)
    out_sizes[:] = sizes
    return out_values.reshape(shape), out_sizes.reshape(shape)


# --------------------------------------------------------------------------------------
# Error measures
# --------------------------------------------------------------------------------------


def _abs_difference(computed: Any, reference: Any) -> float:
    """``|computed - reference|`` rounded to float (exact difference when mpmath)."""
    if isinstance(reference, (mp.mpf, mp.mpc)):
        c = complex(computed)
        value = mp.mpc(c.real, c.imag) if c.imag else mp.mpf(c.real)
        with locked_workprec(max(mp.prec, 1200)):
            return float(abs(value - reference))
    return float(abs(complex(computed) - complex(reference)))


@overload
def ulp_error(
    computed: float | complex,
    reference: float | complex,
    /,
    *,
    scale: float | None = ...,
) -> float: ...
@overload
def ulp_error(
    computed: NDArray[Any], reference: Any, /, *, scale: Any = ...
) -> NDArray[np.float64]: ...
@overload
def ulp_error(
    computed: ArrayLike, reference: Any, /, *, scale: Any = ...
) -> float | NDArray[np.float64]: ...
def ulp_error(
    computed: ArrayLike, reference: Any, /, *, scale: Any = None
) -> float | NDArray[np.float64]:
    """Error of ``computed`` in units in the last place of the reference.

    ``|computed - reference| / numpy.spacing(|d|)`` with ``d = scale`` if given, else
    ``d = reference`` (rounded to float). ``numpy.spacing(|d|)`` is the distance from
    ``|d|`` to the next larger float, so a correctly rounded result has an error of at
    most 0.5 ulp. The difference is computed exactly when the reference is an mpmath
    number (or an object array of them). Complex values use the modulus.

    Args:
        computed (float, complex, array-like): Positional-only. The float result(s).
        reference (float, complex, mpf, mpc, array-like): Positional-only. The exact or
            high-precision value(s), broadcastable against ``computed``.
        scale (float, array-like, None): Keyword-only. Measure the error in ulps of
            this size instead of the reference (for example the local size of an
            oscillating function, so that its zeros do not give infinite errors).

    Returns:
        A float, or a float ``numpy.ndarray`` with the broadcast shape. ``inf`` when
        ``computed`` is not finite (``nan`` if it is ``nan``) or the denominator is
        beyond the float range.

    Examples:
        >>> import numpy as np
        >>> from polyharmonics.accuracy import ulp_error
        >>> ulp_error(1.0 + 2**-52, 1.0)
        1.0
        >>> ulp_error(0.1, 0.1)
        0.0
        >>> float(ulp_error(np.float64(1e-17), 0.0, scale=1.0))
        0.045035996273704966
    """
    comp = np.asarray(computed)
    ref = np.asarray(reference, dtype=object if _is_mp_like(reference) else None)
    den = ref if scale is None else np.asarray(scale, dtype=object)
    comp_b, ref_b, den_b = np.broadcast_arrays(comp, ref, den)
    out = np.empty(comp_b.shape, dtype=float)
    for index in np.ndindex(out.shape):
        c, r, d = comp_b[index], ref_b[index], den_b[index]
        c_complex = complex(c)
        if math.isnan(c_complex.real) or math.isnan(c_complex.imag):
            out[index] = math.nan
            continue
        if not (math.isfinite(c_complex.real) and math.isfinite(c_complex.imag)):
            out[index] = math.inf
            continue
        size = abs(complex(d)) if not isinstance(d, (mp.mpf, mp.mpc)) else float(abs(d))
        if not math.isfinite(size):
            out[index] = math.inf
            continue
        out[index] = _abs_difference(c, r) / float(np.spacing(size))
    return float(out[()]) if out.ndim == 0 else out


def _is_mp_like(value: Any) -> bool:
    if isinstance(value, (mp.mpf, mp.mpc)):
        return True
    return isinstance(value, np.ndarray) and value.dtype == object


# --------------------------------------------------------------------------------------
# Candidates
# --------------------------------------------------------------------------------------


def _import_scipy_special() -> Any:
    try:
        import scipy.special as special
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            'the "scipy" comparison needs scipy >= 1.15: pip install "polyharmonics[scipy]"'
        ) from exc
    return special


def _values_only(result: Any, shape: tuple[int, ...]) -> np.ndarray:
    """Drop the leading derivative axis that some scipy versions add (``diff_n=0``)."""
    values = np.asarray(result)
    if values.shape != shape:
        values = values.reshape((-1, *shape))[0]
    return values


def _scipy_candidate(function: Function) -> Callable[..., np.ndarray]:
    special = _import_scipy_special()
    from .conventions import csphase_factor  # scipy includes the Condon-Shortley phase

    def lpmv(n: int, m: int, z: np.ndarray, norm: bool) -> np.ndarray:
        return _values_only(special.assoc_legendre_p(n, m, z, norm=norm), np.shape(z))

    def legendre(n: int, m: int, x: np.ndarray, phi: Any, norm: Any, polar: bool) -> Any:
        z = np.cos(x) if polar else x
        return _values_only(special.legendre_p(n, z), np.shape(z))

    def assoc(n: int, m: int, x: np.ndarray, phi: Any, norm: Any, polar: bool) -> Any:
        z = np.cos(x) if polar else x
        sign = csphase_factor(m)
        if norm == "unnormalized":
            return sign * lpmv(n, m, z, False)
        value = sign * lpmv(n, m, z, True)
        two = 1.0 if m == 0 else 2.0
        if norm == "4pi":
            return value * math.sqrt(2.0 * two)
        if norm == "schmidt":
            return value * math.sqrt(2.0 * two / (2 * n + 1))
        return value

    def harmonic(n: int, m: int, th: np.ndarray, phi: Any, norm: Any, polar: bool) -> Any:
        sign = csphase_factor(m)
        if norm == "unnormalized":
            return sign * lpmv(n, m, np.cos(th), False) * np.exp(1j * m * phi)
        value = sign * _values_only(special.sph_harm_y(n, m, th, phi), np.shape(th))
        if norm == "4pi":
            return value * math.sqrt(4 * math.pi)
        if norm == "schmidt":
            return value * math.sqrt(4 * math.pi / (2 * n + 1))
        return value

    return {
        "legendre": legendre,
        "associated_legendre": assoc,
        "spherical_harmonic": harmonic,
    }[function]


def _library_candidate(function: Function, backend: str, dps: int) -> Callable[..., Any]:
    from .associated_legendre_functions import associated_legendre
    from .legendre_polynomials import legendre
    from .spherical_harmonics import spherical_harmonic

    extra: dict[str, Any] = {} if backend == "numpy" else {"backend": backend, "dps": dps}
    complex_out = function == "spherical_harmonic"

    def to_float(values: Any) -> np.ndarray:
        if backend == "numpy":
            return np.asarray(values)
        kind = complex if complex_out else float
        return np.vectorize(kind, otypes=[complex if complex_out else float])(values)

    def evaluate(n: int, m: int, x: np.ndarray, phi: Any, norm: Any, polar: bool) -> Any:
        if function == "legendre":
            return to_float(legendre(n, polar=polar, at=x, **extra))
        if function == "associated_legendre":
            return to_float(
                associated_legendre(n, m, at=x, polar=polar, normalization=norm, **extra)
            )
        return to_float(spherical_harmonic(n, m, x, phi, normalization=norm, **extra))

    return evaluate


def _wrap_callable(function: Function, fun: Callable[..., Any]) -> Callable[..., Any]:
    def evaluate(n: int, m: int, x: np.ndarray, phi: Any, norm: Any, polar: bool) -> Any:
        if function == "legendre":
            return fun(n, x)
        if function == "associated_legendre":
            return fun(n, m, x)
        return fun(n, m, x, phi)

    return evaluate


def _resolve_candidates(
    function: Function, compare: Iterable[Candidate] | None, dps: int
) -> list[tuple[str, Callable[..., Any]]]:
    if compare is None:
        names: list[Candidate] = ["polyharmonics"]
        try:
            import scipy.special  # noqa: F401
        except ImportError:  # pragma: no cover - depends on the environment
            pass
        else:
            names.append("scipy")
        compare = names
    elif isinstance(compare, str):
        compare = [compare]
    resolved: list[tuple[str, Callable[..., Any]]] = []
    for item in compare:
        if isinstance(item, tuple) and len(item) == 2 and callable(item[1]):
            resolved.append((str(item[0]), _wrap_callable(function, item[1])))
        elif item == "polyharmonics":
            resolved.append((item, _library_candidate(function, "numpy", dps)))
        elif item == "polyharmonics-mpmath":
            resolved.append((item, _library_candidate(function, "mpmath", 25)))
        elif item == "scipy":
            resolved.append((item, _scipy_candidate(function)))
        else:
            raise ValueError(
                f"unknown candidate {item!r}: use {', '.join(map(repr, _CANDIDATES))} or "
                "a (label, callable) pair"
            )
    if not resolved:
        raise ValueError("compare must name at least one candidate")
    return resolved


# --------------------------------------------------------------------------------------
# Table
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class AccuracyRow:
    """Errors of one candidate for one degree and order.

    Attributes:
        function: ``"legendre"``, ``"associated_legendre"`` or ``"spherical_harmonic"``.
        candidate: the implementation that was measured (``"polyharmonics"``,
            ``"scipy"``, ``"polyharmonics-mpmath"`` or a custom label).
        n: the degree.
        m: the order (0 for ``"legendre"``).
        normalization: the normalization (None for ``"legendre"``).
        points: the number of points of the grid.
        compared: the points that enter the errors (``points`` minus ``underflow`` and
            ``overflow``).
        max_rel_error, median_rel_error: largest and median relative error.
        max_ulp_error, median_ulp_error: largest and median error in ulps.
        worst_point: the point of the largest error (``x``, ``θ`` or ``(θ, φ)``).
        underflow: points whose reference is below the smallest normal float and whose
            result is within that distance of it (0, or subnormal with the right
            sign).
        overflow: points whose reference exceeds the largest float and whose result is
            the infinity of the right sign.
        nonfinite: points with a ``nan`` result, or ``inf`` where the reference is
            finite (counted in the errors as ``inf``).
        log10_range: ``(min, max)`` of ``log10 |reference|`` over the nonzero
            references.
        max_log10_error: largest ``|log10 |f| - log10 |r||`` over the underflow points
            with a nonzero (subnormal) result; ``nan`` if there are none.
    """

    function: str
    candidate: str
    n: int
    m: int
    normalization: str | None
    points: int
    compared: int
    max_rel_error: float
    median_rel_error: float
    max_ulp_error: float
    median_ulp_error: float
    worst_point: float | tuple[float, float] | None
    underflow: int
    overflow: int
    nonfinite: int
    log10_range: tuple[float, float]
    max_log10_error: float


_MARKDOWN_COLUMNS: tuple[tuple[str, str], ...] = (
    ("candidate", "candidate"),
    ("n", "n"),
    ("m", "m"),
    ("compared", "compared"),
    ("max_rel_error", "max rel"),
    ("median_rel_error", "median rel"),
    ("max_ulp_error", "max ulp"),
    ("median_ulp_error", "median ulp"),
    ("underflow", "underflow"),
    ("max_log10_error", "max log10 err"),
    ("overflow", "overflow"),
    ("nonfinite", "nonfinite"),
)


def _format_cell(value: Any, field: str) -> str:
    if isinstance(value, float):
        if math.isnan(value):
            return "-"
        if field.endswith("rel_error"):
            return f"{value:.2e}"
        if field.endswith("ulp_error") or field == "max_log10_error":
            return f"{value:.3g}"
        return f"{value:.6g}"
    if isinstance(value, tuple):
        return "(" + ", ".join(_format_cell(v, field) for v in value) + ")"
    return "" if value is None else str(value)


class AccuracyTable(list[AccuracyRow]):
    """The rows of :func:`accuracy_table` (a ``list`` of :class:`AccuracyRow`).

    Attributes:
        function: the function that was measured.
        normalization: its normalization (None for ``"legendre"``).
        metric: ``"local"`` or ``"pointwise"`` (see :mod:`polyharmonics.accuracy`).
        dps: decimal digits of the reference.
        polar: whether the points were angles (always True for
            ``"spherical_harmonic"``).
    """

    def __init__(
        self,
        rows: Iterable[AccuracyRow] = (),
        *,
        function: str = "",
        normalization: str | None = None,
        metric: str = "local",
        dps: int = 50,
        polar: bool = False,
    ) -> None:
        super().__init__(rows)
        self.function = function
        self.normalization = normalization
        self.metric = metric
        self.dps = dps
        self.polar = polar

    def to_markdown(self) -> str:
        """A GitHub-flavoured markdown table (one line per row).

        The columns are the candidate, ``n``, ``m``, the compared points (the grid minus
        the underflow and overflow points), the largest and median relative and ulp
        errors, the underflow count with the largest log10 error of those points
        (:attr:`AccuracyRow.max_log10_error`), and the overflow and nonfinite counts.
        Errors without compared points show ``-``.
        """
        header = "| " + " | ".join(title for _, title in _MARKDOWN_COLUMNS) + " |"
        rule = (
            "|"
            + "|".join(
                "---" if name == "candidate" else "---:" for name, _ in _MARKDOWN_COLUMNS
            )
            + "|"
        )
        lines = [header, rule]
        for row in self:
            cells = [
                _format_cell(getattr(row, name), name) for name, _ in _MARKDOWN_COLUMNS
            ]
            lines.append("| " + " | ".join(cells) + " |")
        return "\n".join(lines) + "\n"

    def to_csv(self, path: str | Path | None = None) -> str:
        """All the fields of the rows as CSV (with a header line).

        ``worst_point`` and ``log10_range`` pairs are written as ``a;b``. If ``path`` is
        given, the text is also written to that file. Returns the CSV text.
        """
        buffer = io.StringIO()
        writer = csv.writer(buffer, lineterminator="\n")
        writer.writerow([f.name for f in fields(AccuracyRow)])
        for row in self:
            writer.writerow(
                [
                    ";".join(repr(float(v)) for v in value)
                    if isinstance(value, tuple)
                    else ("" if value is None else value)
                    for value in astuple(row)
                ]
            )
        text = buffer.getvalue()
        if path is not None:
            Path(path).write_text(text, encoding="utf-8", newline="")
        return text

    def __repr__(self) -> str:
        return (
            f"AccuracyTable(function={self.function!r}, rows={len(self)}, "
            f"metric={self.metric!r}, dps={self.dps})"
        )


def default_points(function: str, /, *, polar: bool = False) -> Any:
    """The default grid of :func:`accuracy_table`.

    For the Legendre functions (``polar=False``): the 24 Gauss-Legendre nodes, the
    points ``-1, -1/2, 0, 1/2, 1`` and ``±cos θ`` for θ = 1e-7, 1e-4, 1e-2 (next to
    the poles). With ``polar=True`` (and for the spherical harmonics) the angles
    ``arccos`` of the nodes, ``0, π/2, π`` and θ = 1e-7, 1e-4, 1e-2 from both poles;
    the harmonics use them with φ = 0.3 and 2.0, returned as a pair ``(θ, φ)`` of
    broadcast arrays.

    Examples:
        >>> from polyharmonics.accuracy import default_points
        >>> default_points("legendre").shape
        (35,)
        >>> [a.shape for a in default_points("spherical_harmonic")]
        [(2, 33), (2, 33)]
    """
    fun = _check_function(function)
    nodes = np.polynomial.legendre.leggauss(24)[0]
    small = np.array([1e-7, 1e-4, 1e-2])
    polar = as_bool(polar, "polar")
    if fun == "spherical_harmonic" or polar:
        theta = np.concatenate(
            [np.arccos(nodes), [0.0, np.pi / 2, np.pi], small, np.pi - small]
        )
        theta = np.unique(theta)
        if fun != "spherical_harmonic":
            return theta
        phi = np.array([[0.3], [2.0]])
        th_b, phi_b = np.broadcast_arrays(theta[np.newaxis, :], phi)
        return th_b.copy(), phi_b.copy()
    near = np.cos(small)
    return np.unique(np.concatenate([nodes, [-1.0, -0.5, 0.0, 0.5, 1.0], near, -near]))


def _default_orders(n: int) -> list[int]:
    return sorted({m for m in (0, 1, 2, n // 2, n - 1, n, -1, -n) if abs(m) <= n})


def _orders_for(n: int, orders: Any) -> list[int]:
    if orders is None:
        return _default_orders(n)
    if isinstance(orders, str):
        if orders != "all":
            raise ValueError(f"orders must be None, 'all' or a sequence, got {orders!r}")
        return list(range(-n, n + 1))
    selected = orders(n) if callable(orders) else orders
    return sorted({m for m in (as_int(v, "orders") for v in selected) if abs(m) <= n})


def _opposite_phase(f: complex, r: Any) -> bool:
    """True when ``f`` and ``r`` are nonzero and point in opposite half-planes.

    For real values this is a sign error. The product is formed in mpmath, so a
    reference far below the float range (``1e-330``) keeps its sign. A reference below
    half the smallest subnormal rounds to 0, so its sign carries no information.
    """
    if f == 0 or abs(r) < _HALF_SUBNORMAL:
        return False
    product = mp.mpc(f.real, f.imag) * mp.conj(r)
    return bool(mp.re(product) <= 0)


def _harmonic_pair(points: Any) -> tuple[Any, Any]:
    """Split the ``points`` of the spherical harmonics into ``(θ, φ)``.

    A tuple of two items, an array with a first axis of length 2 (and at least two
    dimensions) or a list of two array-likes is the pair. Anything else is ambiguous
    (``[0.3, 1.2]`` could be two values of θ) and is rejected.
    """
    message = (
        "the points of spherical_harmonic must be a pair (θ, φ): a tuple of two "
        "array-likes or scalars, a list of two array-likes or an array of shape (2, ...)"
    )
    if isinstance(points, tuple):
        if len(points) != 2:
            raise ValueError(message)
        return points[0], points[1]
    if isinstance(points, np.ndarray):
        if points.ndim < 2 or points.shape[0] != 2:
            raise ValueError(message)
        return points[0], points[1]
    if isinstance(points, list) and len(points) == 2:
        if all(np.ndim(item) >= 1 for item in points):
            return points[0], points[1]
    raise ValueError(message)


def _classify(f: complex, r: Any, d: Any, metric: str) -> tuple[str, float, float, float]:
    """``(status, relative error, ulp error, log10 error)`` of one point."""
    if math.isnan(f.real) or math.isnan(f.imag):
        return "nonfinite", math.inf, math.inf, math.nan
    abs_r = abs(r)
    if not (math.isfinite(f.real) and math.isfinite(f.imag)):
        rounded = complex(r) if isinstance(r, mp.mpc) else complex(float(r))
        if abs_r > _HUGE and f == rounded:
            return "overflow", math.nan, math.nan, math.nan
        return "nonfinite", math.inf, math.inf, math.nan
    if r == 0 and f == 0:
        return "ok", 0.0, 0.0, math.nan
    denominator = abs_r if metric == "pointwise" else max(abs_r, abs(d))
    error = _abs_difference(f, r)
    if denominator < _TINY and error <= _TINY and not _opposite_phase(f, r):
        log10_error = math.nan
        if f != 0 and abs_r > 0:
            log10_error = abs(math.log10(abs(f)) - float(mp.log10(abs_r)))
        return "underflow", math.nan, math.nan, log10_error
    if denominator == 0:
        return "ok", math.inf, math.inf, math.nan
    relative = float(mp.mpf(error) / denominator)
    ulps = error / float(np.spacing(min(float(denominator), _HUGE)))
    return "ok", relative, ulps, math.nan


def _row(
    function: Function,
    label: str,
    n: int,
    m: int,
    normalization: str | None,
    computed: np.ndarray,
    refs: list[Any],
    scales: list[Any],
    locations: list[Any],
    metric: str,
) -> AccuracyRow:
    rel_errors: list[float] = []
    ulp_errors: list[float] = []
    log_errors: list[float] = []
    counts = {"underflow": 0, "overflow": 0, "nonfinite": 0}
    worst_value, worst_point = -1.0, None
    logs = [float(mp.log10(abs(r))) for r in refs if r != 0]
    for f, r, d, where in zip(computed.tolist(), refs, scales, locations, strict=True):
        status, rel, ulps, log_err = _classify(complex(f), r, d, metric)
        if status in ("underflow", "overflow"):
            counts[status] += 1
            if not math.isnan(log_err):
                log_errors.append(log_err)
            continue
        if status == "nonfinite":
            counts["nonfinite"] += 1
        rel_errors.append(rel)
        ulp_errors.append(ulps)
        if ulps > worst_value or (math.isnan(ulps) and worst_point is None):
            worst_value, worst_point = ulps, where
    nan = math.nan
    return AccuracyRow(
        function=function,
        candidate=label,
        n=n,
        m=m,
        normalization=normalization,
        points=len(refs),
        compared=len(rel_errors),
        max_rel_error=max(rel_errors) if rel_errors else nan,
        median_rel_error=statistics.median(rel_errors) if rel_errors else nan,
        max_ulp_error=max(ulp_errors) if ulp_errors else nan,
        median_ulp_error=statistics.median(ulp_errors) if ulp_errors else nan,
        worst_point=worst_point,
        underflow=counts["underflow"],
        overflow=counts["overflow"],
        nonfinite=counts["nonfinite"],
        log10_range=(min(logs), max(logs)) if logs else (nan, nan),
        max_log10_error=max(log_errors) if log_errors else nan,
    )


def accuracy_table(
    function: str = "associated_legendre",
    /,
    *,
    degrees: Sequence[int] = DEFAULT_DEGREES,
    orders: Sequence[int] | Literal["all"] | Callable[[int], Iterable[int]] | None = None,
    points: Any = None,
    polar: bool = False,
    normalization: str | None = None,
    metric: Metric = "local",
    dps: int = 50,
    compare: Iterable[Candidate] | None = None,
) -> AccuracyTable:
    """Errors of the float functions against a high-precision reference.

    Evaluates ``function`` in double precision with each candidate of ``compare`` and
    compares the values with the reference of :func:`reference_values` (an exact
    Rodrigues expansion evaluated with ``dps`` correct digits, independent of the code
    being measured). See :mod:`polyharmonics.accuracy` for the reference and the
    error measures.

    Args:
        function (str): Positional-only. ``"legendre"``, ``"associated_legendre"``
            (default) or ``"spherical_harmonic"`` (aliases ``"P"``, ``"Pnm"``,
            ``"Ynm"``).
        degrees (sequence of int): Keyword-only. The degrees ``n`` (default
            :data:`DEFAULT_DEGREES`, 0 to 1000).
        orders (None, "all", sequence of int or callable): Keyword-only. The orders of
            each degree; those with ``|m| > n`` are skipped. None (default) uses
            ``0, 1, 2, n//2, n-1, n, -1, -n``; ``"all"`` every ``-n <= m <= n``; a
            callable receives ``n`` and returns the orders. Ignored for
            ``"legendre"``. At ``n = 1000`` the reference costs a few tenths of a
            second per value of ``|m|`` (mostly building its exact coefficients, so
            nearly independent of the number of points; both signs of ``m`` share
            it), so ``"all"`` there takes several minutes.
        points (array-like, pair, None): Keyword-only. The grid: ``x`` in ``[-1, 1]``
            (θ with ``polar=True``) for the Legendre functions, or for the spherical
            harmonics a pair ``(θ, φ)`` of broadcastable arrays: a tuple of two items,
            a list of two arrays or an array of shape ``(2, ...)`` (a plain list of two
            numbers is rejected as ambiguous). None (default) uses
            :func:`default_points`.
        polar (bool): Keyword-only. Pass angles to the Legendre functions
            (``associated_legendre(..., polar=True)``). ``legendre`` and scipy get
            ``cos θ`` rounded to float, so their polar rows include the error of that
            rounding (next to the poles, where ``P_n^m`` behaves like ``sin^m θ``,
            millions of ulps or more, for example ``cos(float π) = -1`` exactly):
            measure the algorithms with ``polar=False``. For θ outside ``[0, π]``
            the reference and the package use the signed ``sin θ`` and scipy
            ``|sin θ|``; a ``UserWarning`` says so when scipy is compared. The
            spherical harmonics always take angles (``table.polar`` is then True).
        normalization (str, None): Keyword-only. The normalization of the associated
            Legendre functions or harmonics; None (default) means ``"orthonormal"``
            (the unnormalized functions overflow float64 from n of about 150). Ignored
            for ``"legendre"``.
        metric (str): Keyword-only. ``"local"`` (default) measures the errors relative
            to the local size of the function, ``"pointwise"`` relative to the value
            itself (infinite at the zeros).
        dps (int): Keyword-only. Decimal digits of the reference (default 50, at least
            20).
        compare (iterable, None): Keyword-only. The candidates: ``"polyharmonics"``
            (the numpy backend), ``"polyharmonics-mpmath"`` (the mpmath backend at 25
            digits, whatever ``dps`` is, rounded to float: about 0.5 ulp per real
            component, up to about 0.71 ulp in modulus for complex values),
            ``"scipy"`` (``scipy.special.legendre_p``,
            ``assoc_legendre_p`` or ``sph_harm_y`` with the ``(-1)^m`` phase removed)
            or ``(label, callable)`` pairs, called as ``f(n, x)``, ``f(n, m, x)`` or
            ``f(n, m, θ, φ)`` with the flattened points. None (default) means
            ``("polyharmonics", "scipy")``, without scipy if it is not installed.

    Returns:
        An :class:`AccuracyTable` with one :class:`AccuracyRow` per candidate, degree
        and order (in that nesting order: degree, order, candidate).

    Raises:
        ImportError: ``"scipy"`` is requested and scipy is not installed.
        TypeError: a degree, order or point is not an integer or real number.
        ValueError: an invalid option, a negative degree, a point that is not finite
            or outside ``[-1, 1]``, or ambiguous points of the spherical harmonics.

    Examples:
        >>> from polyharmonics.accuracy import accuracy_table
        >>> table = accuracy_table("legendre", degrees=(3, 40), points=[-0.7, 0.2, 0.9],
        ...                        compare=("polyharmonics",))
        >>> len(table), table[1].n, table[1].compared
        (2, 40, 3)
        >>> all(row.max_ulp_error < 64 for row in table)
        True
        >>> print(table.to_markdown().splitlines()[0])
        | candidate | n | m | compared | max rel | median rel | max ulp | median ulp | underflow | max log10 err | overflow | nonfinite |
    """  # noqa: E501
    fun = _check_function(function)
    norm = _check_normalization(fun, normalization)
    dps = _check_dps(dps)
    if metric not in ("local", "pointwise"):
        raise ValueError(f"metric must be 'local' or 'pointwise', got {metric!r}")
    if not isinstance(polar, (bool, np.bool_)):
        raise TypeError(f"polar must be a bool, got {polar!r}")
    polar = bool(polar)
    degree_list = [as_int(n, "degrees") for n in degrees]
    if any(n < 0 for n in degree_list):
        raise ValueError(f"the degrees must be >= 0, got {list(degrees)}")
    candidates = _resolve_candidates(fun, compare, dps)

    if fun == "spherical_harmonic":
        polar = True  # the harmonics always take angles
    if points is None:
        points = default_points(fun, polar=polar)
    if fun == "spherical_harmonic":
        theta_points, phi_points = _harmonic_pair(points)
        th_b, phi_b = np.broadcast_arrays(
            np.asarray(as_points(theta_points, "θ")[0], dtype=float),
            np.asarray(as_points(phi_points, "φ")[0], dtype=float),
        )
        first = th_b.reshape(-1).copy()
        phis: np.ndarray | None = phi_b.reshape(-1).copy()
        assert phis is not None
        locations: list[Any] = list(zip(first.tolist(), phis.tolist(), strict=True))
    else:
        first = np.asarray(as_points(points, "points")[0], dtype=float).reshape(-1).copy()
        phis = None
        if not polar and np.any(np.abs(first) > 1):
            raise ValueError("the points must lie in [-1, 1] (use polar=True for angles)")
        locations = first.tolist()
    if not np.all(np.isfinite(first)) or (
        phis is not None and not np.all(np.isfinite(phis))
    ):
        raise ValueError("the points must be finite")
    use_polar = polar
    scipy_compared = any(label == "scipy" for label, _ in candidates)
    if use_polar and fun != "legendre" and scipy_compared:
        outside = (first < 0) | (first > math.pi)
        if np.any(outside):
            warnings.warn(
                f"{int(outside.sum())} angle(s) θ outside [0, π]: scipy uses |sin θ| "
                "where polyharmonics and the reference use sin θ, so the scipy rows "
                "measure that difference of convention for odd orders, not accuracy",
                UserWarning,
                stacklevel=2,
            )

    cache: dict[tuple[int, int, float], tuple[Any, Any]] = {}
    table = AccuracyTable(
        function=fun, normalization=norm, metric=metric, dps=dps, polar=polar
    )
    for n in degree_list:
        order_list = [0] if fun == "legendre" else _orders_for(n, orders)
        for m in order_list:
            refs, scales = _reference_arrays(
                fun, n, m, first, phis, use_polar, norm, dps, cache
            )
            for label, evaluate in candidates:
                with warnings.catch_warnings(), np.errstate(all="ignore"):
                    warnings.simplefilter("ignore")
                    values = evaluate(n, m, first, phis, norm, polar)
                computed = np.broadcast_to(np.asarray(values), first.shape)
                table.append(
                    _row(fun, label, n, m, norm, computed, refs, scales, locations, metric)
                )
    return table
