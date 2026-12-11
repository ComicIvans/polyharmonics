"""Phase and normalization conventions, and conversion of expansion coefficients.

The functions of polyharmonics default to the conventions described in the README:
associated Legendre functions ``P_n^m`` **without** the Condon-Shortley phase and
orthonormal complex spherical harmonics. :func:`~polyharmonics.associated_legendre`,
:func:`~polyharmonics.spherical_harmonic` and
:func:`~polyharmonics.real_spherical_harmonic` accept two keyword arguments to use
other conventions:

``csphase`` (bool, default False)
    If True the function is multiplied by the Condon-Shortley phase ``(-1)^m`` (for
    every m, negative ones included). This reproduces, up to rounding,
    ``scipy.special.lpmv``, ``scipy.special.assoc_legendre_p`` and
    ``scipy.special.sph_harm_y``. This applies to the Ferrers functions (the default
    ``branch_cut=2``): for the Hobson functions (``branch_cut=3``) scipy and mpmath
    have no phase, so they equal the functions of this package *without* ``csphase``.

``normalization`` (:data:`Norm`)
    One of ``"unnormalized"``, ``"orthonormal"``, ``"4pi"`` and ``"schmidt"``. With
    ``r = (n-m)!/(n+m)!`` (with the *signed* m) and ``δ`` equal to 1 for ``m = 0`` and
    0 otherwise, the factors returned by :func:`legendre_normalization` and
    :func:`harmonic_normalization` are:

    ==============  ===========================  ===============================
    normalization   ``N`` in ``N P_n^m(x)``      ``N`` in ``N P_n^m(cos θ) e^{imφ}``
    ==============  ===========================  ===============================
    unnormalized    ``1``                        ``1``
    orthonormal     ``sqrt((2n+1)/2 r)``         ``sqrt((2n+1)/(4π) r)``
    4pi             ``sqrt((2-δ)(2n+1) r)``      ``sqrt((2n+1) r)``
    schmidt         ``sqrt((2-δ) r)``            ``sqrt(r)``
    ==============  ===========================  ===============================

    * The ``"orthonormal"`` associated Legendre functions are orthonormal on
      ``[-1, 1]``: they are scipy's ``assoc_legendre_p(..., norm=True)`` up to the
      phase (they are *not* the ``"ortho"`` functions of pyshtools, which include
      ``(2-δ)/(4π)``). The ``"4pi"`` and ``"schmidt"`` ones are the geodesy
      (4π-normalized) and geomagnetism (Schmidt semi-normalized) functions, which
      include ``2-δ``.
    * The complex harmonics satisfy ``∫ |Y_n^m|^2 dΩ = 1``, ``4π`` and ``4π/(2n+1)``
      for ``"orthonormal"``, ``"4pi"`` and ``"schmidt"``.
    * Since the factors use the signed m, the normalized functions satisfy
      ``P_n^{-m} = (-1)^m P_n^m`` and ``Y_n^{-m} = (-1)^m conj(Y_n^m)``. The
      unnormalized ones keep the factorials: ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``
      and ``Y_n^{-m} = (-1)^m (n-m)!/(n+m)! conj(Y_n^m)``.

Real (tesseral) spherical harmonics are ``S_n^m = A P_n^{|m|}(cos θ) cos(mφ)`` for
``m >= 0`` and ``S_n^m = A P_n^{|m|}(cos θ) sin(|m|φ)`` for ``m < 0``, with
``r = (n-|m|)!/(n+|m|)!`` and ``A`` equal to ``sqrt((2-δ)(2n+1)/(4π) r)``
(``"orthonormal"``), ``sqrt((2-δ)(2n+1) r)`` (``"4pi"``), ``sqrt((2-δ) r)``
(``"schmidt"``) and ``1`` (``"unnormalized"``), as in pyshtools. The orthonormal ones
are ``sqrt(2) Re Y_n^m`` (``m > 0``), ``Y_n^0`` and ``sqrt(2) Im Y_n^{|m|}`` (``m < 0``)
with the complex ``Y`` of this package, without any extra sign. The ``"4pi"`` and
``"schmidt"`` ones are ``sqrt(4π)`` and ``sqrt(4π/(2n+1))`` times the orthonormal ones.
Note that the unnormalized real harmonics have no ``sqrt(2)``. With ``csphase=True``
the real harmonics are multiplied by ``(-1)^m``, which is the pyshtools ``csphase=-1``
convention.

All the factors are positive: the only signs are the Condon-Shortley phase and the
``(-1)^m`` of ``P_n^{-m}``.
"""

from __future__ import annotations

import math
from typing import Literal, Mapping, SupportsIndex, cast, get_args, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Basic, Expr, Integer, Rational, factorial, pi, sqrt

from . import _numeric
from ._validation import as_degree, as_int

__all__ = [
    "Norm",
    "NORMALIZATIONS",
    "csphase_factor",
    "legendre_normalization",
    "log_legendre_normalization",
    "harmonic_normalization",
    "log_harmonic_normalization",
    "convert_coefficients",
]

#: Normalization of the associated Legendre functions and spherical harmonics.
Norm = Literal["unnormalized", "orthonormal", "4pi", "schmidt"]
#: The accepted values of :data:`Norm`.
NORMALIZATIONS: tuple[str, ...] = get_args(Norm)

_Kind = Literal["legendre", "complex", "real"]
_4PI = 4.0 * math.pi


def check_normalization(normalization: object) -> Norm:
    """Validate a :data:`Norm` value (``ValueError`` if it is not one of them)."""
    if not isinstance(normalization, str) or normalization not in NORMALIZATIONS:
        raise ValueError(
            f"normalization must be one of {', '.join(map(repr, NORMALIZATIONS))}, "
            f"got {normalization!r}"
        )
    return normalization  # type: ignore[return-value]


def _check_flag(value: object, name: str) -> bool:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a bool, got {value!r}")
    return bool(value)


def check_csphase(csphase: object) -> bool:
    """Validate the ``csphase`` flag (``TypeError`` if it is not a bool)."""
    return _check_flag(csphase, "csphase")


def check_real(real: object) -> bool:
    """Validate the ``real`` flag (``TypeError`` if it is not a bool)."""
    return _check_flag(real, "real")


def check_polar(polar: object) -> bool:
    """Validate the ``polar`` flag (``TypeError`` if it is not a bool)."""
    return _check_flag(polar, "polar")


def csphase_factor(m: SupportsIndex, /, csphase: bool = True) -> int:
    """Condon-Shortley phase: ``(-1)^m`` if ``csphase`` is True, else 1.

    Examples:
        >>> csphase_factor(3)
        -1
        >>> csphase_factor(-2)
        1
        >>> csphase_factor(3, csphase=False)
        1
    """
    m = as_int(m, "m")
    return -1 if check_csphase(csphase) and m % 2 else 1


def _check_order(n: object, m: object) -> tuple[int, int]:
    n = as_degree(n)
    m = as_int(m, "m")
    if abs(m) > n:
        raise ValueError(f"the order must satisfy |m| <= n, got n={n}, m={m}")
    return n, m


# Every factor is 1 ("unnormalized") or sqrt(c r) with r = (n-m)!/(n+m)! (signed m;
# |m| for real harmonics) and a constant c that only depends on n and on whether
# m = 0. The constants are kept apart so that conversions between normalized
# conventions never go through the factorials (no cancellation and no overflow).


def _exact_constant(n: int, m: int, normalization: Norm, kind: _Kind) -> Expr:
    delta = 2 if m != 0 and kind != "complex" else 1
    if normalization == "orthonormal":
        if kind == "legendre":
            return Rational(2 * n + 1, 2)
        return Rational(delta * (2 * n + 1), 4) / pi
    if normalization == "4pi":
        return Integer(delta * (2 * n + 1))
    return Integer(delta)


def _float_constant(n: int, m: int, normalization: Norm, kind: _Kind) -> float:
    delta = 2.0 if m != 0 and kind != "complex" else 1.0
    if normalization == "orthonormal":
        if kind == "legendre":
            return (2 * n + 1) / 2
        return delta * (2 * n + 1) / _4PI
    if normalization == "4pi":
        return delta * (2 * n + 1)
    return delta


def _kernel_scale(n: int, m: int, normalization: Norm, kind: _Kind) -> float:
    """Constant ``k`` such that the normalized function is ``k`` times the kernel.

    The kernel is ``sqrt((2n+1)/(4π) (n-a)!/(n+a)!) P_n^a`` with ``a = |m|``
    (:func:`polyharmonics._numeric.normalized_assoc_legendre`); ``normalization`` must
    not be ``"unnormalized"``. The constants are written directly (not as ratios of the
    factors), so the default orthonormal harmonics use exactly ``k = 1``.
    """
    two = 2.0 if m != 0 and kind != "complex" else 1.0
    if normalization == "orthonormal":
        if kind == "legendre":
            return math.sqrt(2.0 * math.pi)
        return math.sqrt(two)
    if normalization == "4pi":
        return math.sqrt(two * _4PI)
    return math.sqrt(two * _4PI / (2 * n + 1))


def _sqrt_c_r(c: float, n: int, m: int, power: int = 1) -> float:
    """``sqrt(c r)**power`` (``power`` is 1 or -1) with ``r = (n-m)!/(n+m)!``.

    Computed from the exact integer ``(n+|m|)!/(n-|m|)!`` without logarithms
    (:func:`polyharmonics._numeric.sqrt_integer_factor`), so it is accurate to a few
    ulps also when the integer is beyond the float range; the result is ``inf`` or 0
    only when it is itself beyond the float range.
    """
    a = abs(m)
    # (n+a)!/(n-a)! = (n-a+1) ... (n+a); math.perm multiplies it out divide-and-conquer
    # (much faster than one factor at a time for large integers).
    product = math.perm(n + a, 2 * a)
    # r = 1/product for m > 0 and r = product for m <= 0.
    exponent = -power if m > 0 else power
    mant, exp = _numeric.sqrt_integer_factor(
        c if power == 1 else 1.0 / c, product, inverse=exponent == -1
    )
    try:
        return math.ldexp(mant, exp)
    except OverflowError:
        return math.inf


def _exact_factor(n: int, m: int, normalization: Norm, kind: _Kind) -> Expr:
    if normalization == "unnormalized":
        return Integer(1)
    if kind == "real":
        m = abs(m)
    c = _exact_constant(n, m, normalization, kind)
    return sqrt(c * factorial(n - m) / factorial(n + m))


def _float_factor(n: int, m: int, normalization: Norm, kind: _Kind) -> float:
    if normalization == "unnormalized":
        return 1.0
    if kind == "real":
        m = abs(m)
    return _sqrt_c_r(_float_constant(n, m, normalization, kind), n, m)


def _log_factor(n: int, m: int, normalization: Norm, kind: _Kind) -> float:
    if normalization == "unnormalized":
        return 0.0
    if kind == "real":
        m = abs(m)
    c = _float_constant(n, m, normalization, kind)
    return 0.5 * (math.log(c) + math.lgamma(n - m + 1) - math.lgamma(n + m + 1))


@overload
def legendre_normalization(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    normalization: Norm,
    *,
    exact: Literal[True] = ...,
) -> Expr: ...
@overload
def legendre_normalization(
    n: SupportsIndex, m: SupportsIndex, /, normalization: Norm, *, exact: Literal[False]
) -> float: ...
def legendre_normalization(
    n: SupportsIndex, m: SupportsIndex, /, normalization: Norm, *, exact: bool = True
) -> Expr | float:
    """Factor ``N`` such that the normalized associated Legendre function is ``N P_n^m``.

    ``P_n^m`` is the unnormalized function of this package (signed m, ``|m| <= n``);
    the table of factors is in the documentation of :mod:`polyharmonics.conventions`.
    The Condon-Shortley phase is not included.

    Args:
        n (int): Positional-only. The degree.
        m (int): Positional-only. The order, ``|m| <= n``.
        normalization (Norm): The normalization.
        exact (bool): Keyword-only. If True (default) return an exact sympy expression,
            else a float (0 or ``inf`` beyond the float range: see
            :func:`log_legendre_normalization`).

    Examples:
        >>> legendre_normalization(2, 1, "orthonormal")
        sqrt(15)/6
        >>> legendre_normalization(2, 0, "4pi")
        sqrt(5)
        >>> legendre_normalization(2, 1, "schmidt", exact=False)
        0.5773502691896257
    """
    n, m = _check_order(n, m)
    normalization = check_normalization(normalization)
    if exact:
        return _exact_factor(n, m, normalization, "legendre")
    return _float_factor(n, m, normalization, "legendre")


def log_legendre_normalization(
    n: SupportsIndex, m: SupportsIndex, /, normalization: Norm
) -> float:
    """Natural logarithm of :func:`legendre_normalization`, for any degree.

    Examples:
        >>> round(log_legendre_normalization(1000, 500, "orthonormal"), 6)
        -3428.083736
    """
    n, m = _check_order(n, m)
    return _log_factor(n, m, check_normalization(normalization), "legendre")


@overload
def harmonic_normalization(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    normalization: Norm,
    *,
    real: bool = ...,
    exact: Literal[True] = ...,
) -> Expr: ...
@overload
def harmonic_normalization(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    normalization: Norm,
    *,
    real: bool = ...,
    exact: Literal[False],
) -> float: ...
def harmonic_normalization(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    normalization: Norm,
    *,
    real: bool = False,
    exact: bool = True,
) -> Expr | float:
    """Factor of a spherical harmonic in terms of the associated Legendre function.

    For complex harmonics (``real=False``) it is ``N`` such that
    ``Y_n^m = N P_n^m(cos θ) e^{imφ}`` (signed m). For real harmonics it is ``A`` such
    that ``S_n^m = A P_n^{|m|}(cos θ) cos(mφ)`` (``m >= 0``) or
    ``A P_n^{|m|}(cos θ) sin(|m|φ)`` (``m < 0``). The Condon-Shortley phase is not
    included.

    Args:
        n (int): Positional-only. The degree.
        m (int): Positional-only. The order, ``|m| <= n``.
        normalization (Norm): The normalization.
        real (bool): Keyword-only. Factor of the real harmonics instead of the complex
            ones.
        exact (bool): Keyword-only. If True (default) return an exact sympy expression,
            else a float.

    Examples:
        >>> harmonic_normalization(1, 1, "orthonormal")
        sqrt(6)/(4*sqrt(pi))
        >>> harmonic_normalization(1, -1, "orthonormal", real=True)
        sqrt(3)/(2*sqrt(pi))
        >>> harmonic_normalization(2, 2, "4pi", exact=False)
        0.4564354645876385
    """
    n, m = _check_order(n, m)
    normalization = check_normalization(normalization)
    kind: _Kind = "real" if check_real(real) else "complex"
    if exact:
        return _exact_factor(n, m, normalization, kind)
    return _float_factor(n, m, normalization, kind)


def log_harmonic_normalization(
    n: SupportsIndex, m: SupportsIndex, /, normalization: Norm, *, real: bool = False
) -> float:
    """Natural logarithm of :func:`harmonic_normalization`, for any degree.

    Examples:
        >>> round(log_harmonic_normalization(3, 2, "schmidt"), 12)
        -2.393745871391
    """
    n, m = _check_order(n, m)
    kind: _Kind = "real" if check_real(real) else "complex"
    return _log_factor(n, m, check_normalization(normalization), kind)


def _conversion_factor(
    n: int, m: int, source: tuple[Norm, bool], target: tuple[Norm, bool], kind: _Kind
) -> float:
    """``μ = N_source / N_target`` times the phases, so that ``c_target = μ c_source``."""
    sign = csphase_factor(m, source[1]) * csphase_factor(m, target[1])
    s_norm, t_norm = source[0], target[0]
    if kind == "real":
        m = abs(m)
    if s_norm == t_norm:
        return float(sign)
    if t_norm == "unnormalized":
        return sign * _float_factor(n, m, s_norm, kind)
    if s_norm == "unnormalized":
        return sign * _sqrt_c_r(_float_constant(n, m, t_norm, kind), n, m, power=-1)
    # Both normalized: the factorials cancel.
    c_s = _float_constant(n, m, s_norm, kind)
    c_t = _float_constant(n, m, t_norm, kind)
    return sign * math.sqrt(c_s / c_t)


def _exact_conversion_factor(
    n: int, m: int, source: tuple[Norm, bool], target: tuple[Norm, bool], kind: _Kind
) -> Expr:
    sign = csphase_factor(m, source[1]) * csphase_factor(m, target[1])
    return (
        sign * _exact_factor(n, m, source[0], kind) / _exact_factor(n, m, target[0], kind)
    )


def _is_zero(value: object) -> bool:
    try:
        return bool(value == 0)
    except (TypeError, ValueError):
        return False


def _check_convention(value: object, name: str) -> tuple[Norm, bool]:
    if not isinstance(value, tuple) or len(value) != 2:
        raise TypeError(
            f"{name} must be a tuple (normalization, csphase), for example "
            f"('orthonormal', False); got {value!r}"
        )
    return check_normalization(value[0]), check_csphase(value[1])


@overload
def convert_coefficients(
    coeffs: Mapping[tuple[int, int], object],
    /,
    *,
    from_: tuple[Norm, bool],
    to: tuple[Norm, bool],
    real: bool = ...,
) -> dict[tuple[int, int], object]: ...
@overload
def convert_coefficients(
    coeffs: ArrayLike,
    /,
    *,
    from_: tuple[Norm, bool],
    to: tuple[Norm, bool],
    real: bool = ...,
) -> NDArray[np.float64] | NDArray[np.complex128]: ...
def convert_coefficients(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    *,
    from_: tuple[Norm, bool],
    to: tuple[Norm, bool],
    real: bool = False,
) -> dict[tuple[int, int], object] | NDArray[np.float64] | NDArray[np.complex128]:
    """Convert the coefficients of a spherical harmonic expansion between conventions.

    Given the coefficients ``c_nm`` of ``f = Σ c_nm F_nm``, where ``F_nm`` are the
    spherical harmonics in the convention ``from_``, return the coefficients ``c'_nm``
    such that ``f = Σ c'_nm F'_nm`` with the harmonics ``F'_nm`` in the convention
    ``to``. Since ``F'_nm = λ_nm F_nm`` for a constant ``λ_nm`` (the ratio of the
    factors given by :func:`harmonic_normalization`, times the Condon-Shortley phases),
    ``c'_nm = c_nm / λ_nm``. The conversion is exact: it does not depend on the
    function being band-limited.

    Args:
        coeffs: Positional-only. Either an array whose first axis holds the
            coefficients in packed layout, ``coeffs[n*n + n + m]`` for ``0 <= n <= L``
            and ``-n <= m <= n`` (length ``(L+1)^2``; further axes are converted
            alike), or a mapping ``{(n, m): c_nm}``. Mapping values may be numbers or
            sympy expressions; sympy values are converted with exact factors.
        from_ (tuple[Norm, bool]): Keyword-only. The convention of the input,
            ``(normalization, csphase)``.
        to (tuple[Norm, bool]): Keyword-only. The convention of the output.
        real (bool): Keyword-only. If True the coefficients are those of real
            harmonics (:func:`~polyharmonics.real_spherical_harmonic`), else of the
            complex ones (:func:`~polyharmonics.spherical_harmonic`).

    Returns:
        A float or complex ``numpy.ndarray`` with the shape of the input, or a new
        ``dict`` with the same keys.

    Examples:
        Coefficients of ``f = Y_1^1`` (orthonormal, without the Condon-Shortley phase)
        in the 4π-normalized convention with the phase:

        >>> c = [0, 0, 0, 1]  # packed: (0, 0), (1, -1), (1, 0), (1, 1)
        >>> convert_coefficients(c, from_=("orthonormal", False), to=("4pi", True))
        array([ 0.        ,  0.        ,  0.        , -0.28209479])
        >>> convert_coefficients({(1, 1): 1.0}, from_=("orthonormal", False),
        ...                      to=("4pi", False))
        {(1, 1): 0.28209479177387814}
        >>> from sympy import Integer
        >>> convert_coefficients({(1, 1): Integer(1)}, from_=("orthonormal", False),
        ...                      to=("4pi", False))
        {(1, 1): 1/(2*sqrt(pi))}
    """
    source = _check_convention(from_, "from_")
    target = _check_convention(to, "to")
    kind: _Kind = "real" if check_real(real) else "complex"

    if isinstance(coeffs, Mapping):
        result: dict[tuple[int, int], object] = {}
        for key, value in coeffs.items():
            if not isinstance(key, tuple) or len(key) != 2:
                raise TypeError(f"the keys must be (n, m) tuples, got {key!r}")
            n, m = _check_order(*key)
            if isinstance(value, Basic):
                result[key] = value * _exact_conversion_factor(n, m, source, target, kind)
            elif _is_zero(value):
                # A zero stays zero, also when the factor is beyond the float range
                # (0 * inf would be NaN).
                result[key] = value * 0.0  # type: ignore[operator]
            else:
                result[key] = value * _conversion_factor(n, m, source, target, kind)  # type: ignore[operator]
        return result

    array = np.asarray(coeffs)
    if array.dtype.kind not in "iufc":
        raise TypeError("coeffs must be a numeric array or a {(n, m): c} mapping")
    if array.ndim == 0:
        raise ValueError("coeffs must have at least one dimension (the packed axis)")
    size = array.shape[0]
    degree = math.isqrt(size) - 1
    if size == 0 or (degree + 1) ** 2 != size:
        raise ValueError(f"the packed axis of coeffs must have length (L+1)^2, got {size}")
    factors = np.empty(size)
    for n in range(degree + 1):
        for m in range(-n, n + 1):
            factors[n * n + n + m] = _conversion_factor(n, m, source, target, kind)
    column = factors.reshape((size,) + (1,) * (array.ndim - 1))
    out_dtype = np.complex128 if array.dtype.kind == "c" else np.float64
    # Zero coefficients stay zero, also where the factor is beyond the float range
    # (to or from "unnormalized" at high degree), instead of 0 * inf = NaN.
    converted = np.zeros(array.shape, dtype=out_dtype)
    with np.errstate(over="ignore"):
        np.multiply(array.astype(out_dtype), column, out=converted, where=array != 0)
    return cast("NDArray[np.float64] | NDArray[np.complex128]", converted)
