"""Zernike polynomials on the unit disk.

* :func:`zernike_radial`: the radial polynomial ``R_n^m(ρ)``, exact (sympy) or numeric
  (stable for large degrees).
* :func:`zernike`: the Zernike polynomial ``Z_n^m(ρ, φ)``, with the ``"standard"``,
  ``"orthonormal"`` and ``"noll"`` normalizations.
* :func:`noll_to_nm`, :func:`nm_to_noll`, :func:`osa_to_nm`, :func:`nm_to_osa`:
  conversions between ``(n, m)`` and the single indices of Noll (1976) and OSA/ANSI
  (Z80.28).
* :func:`zernike_basis`, :func:`zernike_series`, :func:`zernike_fit`: the matrix of all
  the polynomials up to a degree, the sum of a Zernike series and the least-squares
  coefficients of sampled data.

Conventions (Born & Wolf; DLMF 18.37 / 18.9; Noll 1976):

* ``R_n^m(ρ) = Σ_s (-1)^s (n-s)! / (s! ((n+m)/2-s)! ((n-m)/2-s)!) ρ^(n-2s)`` for
  ``0 <= m <= n`` with ``n - m`` even, so ``R_n^m(1) = 1`` and ``R_n^n = ρ^n``;
  ``R_n^(-m) = R_n^m``, and ``R_n^m = 0`` when ``n - |m|`` is odd or ``|m| > n``.
* ``Z_n^m = N R_n^|m|(ρ) cos(m φ)`` for ``m >= 0`` and ``N R_n^|m|(ρ) sin(|m| φ)``
  for ``m < 0``, with ``N = 1`` (standard), ``N = sqrt((2 - δ_m0)(n + 1))`` (Noll, also
  ANSI Z80.28: ``(1/π) ∫ Z_i Z_j dA = δ_ij`` over the unit disk) or
  ``N = sqrt((2 - δ_m0)(n + 1) / π)`` (orthonormal: ``∫ Z_i Z_j dA = δ_ij``).
* Noll's single index ``j >= 1`` orders by degree ``n`` and then by ``|m|``; for
  ``m != 0`` even ``j`` is the cosine term (``m > 0``) and odd ``j`` the sine term
  (``m < 0``). The OSA/ANSI index is ``j = (n (n + 2) + m) / 2 >= 0``.

The numeric radial polynomial uses the Jacobi relation (DLMF 18.9 with ``x = 1 - 2ρ^2``)
``R_n^m(ρ) = (-1)^k ρ^m P_k^(m,0)(1 - 2ρ^2)``, ``k = (n - m)/2``, in floating point with
an extended exponent range. For ``|ρ| >= 1/2`` the argument ``1 - 2ρ^2`` is exact and the
stable recurrence of :func:`~polyharmonics.jacobi_polynomials.jacobi` is used. For
``|ρ| < 1/2`` the rounding of ``1 - 2ρ^2`` would lose the information in ``ρ^2``
(absolute errors up to about ``n^2 eps``), so the recurrence runs instead in ``t = ρ^2``
on the normalized polynomial ``P_k^(m,0)(1 - 2t) / P_k^(m,0)(1)`` and its first
differences (a Reinsch-type modification). Both are accurate for large degrees; near
``ρ = 1`` the error is the one inherited from rounding ``ρ`` itself.

The polar expressions use the symbols :data:`rho` (``ρ``, declared nonnegative) and
:data:`polyharmonics.symbols.phi` (``φ``); the Cartesian ones (``cartesian=True``) use
:data:`X` and :data:`Y`.
"""

from __future__ import annotations

import math
from typing import Literal, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, Integer, cos, expand, pi, sin, sqrt

from ._validation import as_bool, as_degree, as_int, as_points
from .jacobi_polynomials import jacobi_exp, jacobi_standard_scaled, to_float
from .symbols import X, Y, rho
from .symbols import phi as _phi_symbol
from .symbols import x as _x_symbol

__all__ = [
    "ZernikeNorm",
    "ZernikeIndex",
    "rho",
    "X",
    "Y",
    "zernike_radial",
    "zernike",
    "noll_to_nm",
    "nm_to_noll",
    "osa_to_nm",
    "nm_to_osa",
    "zernike_indices",
    "zernike_basis",
    "zernike_series",
    "zernike_fit",
]

# The radial variable ``rho`` and the Cartesian coordinates on the unit disk
# (``X = ρ cos φ``, ``Y = ρ sin φ``, for ``zernike(..., cartesian=True)``) are defined in
# :mod:`polyharmonics.symbols` and re-exported here.

#: Normalization of the Zernike polynomials: ``"standard"`` (``R_n^m(1) = 1``),
#: ``"orthonormal"`` (``∫ Z_i Z_j dA = δ_ij`` over the unit disk) or ``"noll"``
#: (``(1/π) ∫ Z_i Z_j dA = δ_ij``, also ANSI Z80.28).
ZernikeNorm = Literal["standard", "orthonormal", "noll"]
_NORMS: tuple[str, ...] = ("standard", "orthonormal", "noll")

#: Single-index ordering of the Zernike polynomials: ``"osa"`` (OSA/ANSI, from 0) or
#: ``"noll"`` (Noll 1976, from 1).
ZernikeIndex = Literal["osa", "noll"]
_INDICES: tuple[str, ...] = ("osa", "noll")

_METHODS: tuple[str, ...] = ("jacobi", "exp")


# ---------------------------------------------------------------------------------------
# Validation.


def _check_normalization(normalization: object) -> ZernikeNorm:
    if not isinstance(normalization, str) or normalization not in _NORMS:
        raise ValueError(
            f"normalization must be one of {', '.join(map(repr, _NORMS))}, "
            f"got {normalization!r}"
        )
    return normalization  # type: ignore[return-value]


def _check_index(index: object) -> ZernikeIndex:
    if not isinstance(index, str) or index not in _INDICES:
        raise ValueError(
            f"index must be one of {', '.join(map(repr, _INDICES))}, got {index!r}"
        )
    return index  # type: ignore[return-value]


def _check_method(method: object) -> Literal["jacobi", "exp"]:
    if not isinstance(method, str) or method not in _METHODS:
        raise ValueError(
            f"method must be one of {', '.join(map(repr, _METHODS))}, got {method!r}"
        )
    return method  # type: ignore[return-value]


def _check_nm(n: object, m: object) -> tuple[int, int]:
    """Validate a Zernike index pair: ``n >= 0``, ``|m| <= n`` and ``n - m`` even."""
    n = as_degree(n)
    m = as_int(m, "m")
    if abs(m) > n:
        raise ValueError(f"|m| must be less than or equal to n, got n={n}, m={m}")
    if (n - m) % 2:
        raise ValueError(f"n - m must be even, got n={n}, m={m}")
    return n, m


def _is_zero(n: int, a: int) -> bool:
    """True when ``R_n^a`` vanishes identically (``a = |m|``)."""
    return a > n or (n - a) % 2 == 1


# ---------------------------------------------------------------------------------------
# Radial polynomial.


def _radial_coefficients(n: int, a: int) -> list[int]:
    """Integer coefficients ``c_s`` of ``ρ^(n-2s)`` in ``R_n^a``, ``s = 0..(n-a)/2``."""
    k, h = (n - a) // 2, (n + a) // 2
    return [
        (-1) ** s
        * math.factorial(n - s)
        // (math.factorial(s) * math.factorial(h - s) * math.factorial(k - s))
        for s in range(k + 1)
    ]


def _radial_symbolic(n: int, a: int, method: str) -> Expr:
    if _is_zero(n, a):
        return Integer(0)
    if method == "jacobi":
        k = (n - a) // 2
        jac = jacobi_exp(k, Integer(a), Integer(0))
        return expand((-1) ** k * rho**a * jac.subs(_x_symbol, 1 - 2 * rho**2))
    coefficients = _radial_coefficients(n, a)
    return sum(
        (Integer(c) * rho ** (n - 2 * s) for s, c in enumerate(coefficients)),
        Integer(0),
    )


def _power_scaled(base: np.ndarray, power: int) -> tuple[np.ndarray, np.ndarray]:
    """``base**power`` as ``mant * 2**exp`` (binary exponentiation, no under/overflow)."""
    mant = np.ones_like(base)
    exp = np.zeros(base.shape, dtype=np.int64)
    b_mant, b_exp = np.frexp(base)
    b_exp = b_exp.astype(np.int64)
    while power:
        if power & 1:
            mant, e = np.frexp(mant * b_mant)
            exp = exp + b_exp + e
        power >>= 1
        if power:
            b_mant, e = np.frexp(b_mant * b_mant)
            b_exp = 2 * b_exp + e
    return mant, exp


def _int_scaled(value: int) -> tuple[float, int]:
    """A positive integer as ``mant * 2**exp`` with ``0.5 <= mant < 1`` (no overflow)."""
    bits = value.bit_length()
    shift = max(bits - 64, 0)
    mant = float(value >> shift) / 2.0 ** (bits - shift)
    return mant, bits


def _jacobi_near_one(k: int, a: int, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``P_k^(a,0)(1 - 2t) / P_k^(a,0)(1)`` as ``mant * 2**exp``, recurring in ``t``.

    With ``p_j`` the normalized polynomial (``p_j(1) = 1``, ``|p_j| <= 1`` on
    ``[-1, 1]``) the three-term recurrence reads
    ``p_j = (A_j - E_j t) p_{j-1} - C_j p_{j-2}`` with ``A_j - C_j = 1``, so the first
    differences ``d_j = p_j - p_{j-1}`` satisfy ``d_j = C_j d_{j-1} - E_j t p_{j-1}``,
    ``C_j = (j-1)^2 (2j+a) / ((j+a)^2 (2j+a-2))``, ``E_j = (2j+a-1)(2j+a) / (j+a)^2``.
    ``t`` enters exactly (never through the rounded ``1 - 2t``); meant for small ``t``.
    """
    p = np.ones_like(t)
    exp = np.zeros(t.shape, dtype=np.int64)
    if k == 0:
        return p, exp
    d = -(a + 2) / (a + 1) * t
    p = p + d
    for j in range(2, k + 1):
        c = (j - 1) ** 2 * (2 * j + a) / ((j + a) ** 2 * (2 * j + a - 2))
        e = (2 * j + a - 1) * (2 * j + a) / (j + a) ** 2
        d = c * d - e * t * p
        p = p + d
        if j % 16 == 0:  # keep p and d (scaled together) away from underflow
            big = np.maximum(np.abs(p), np.abs(d))
            _, s = np.frexp(np.where(big > 0, big, 1.0))
            p = np.ldexp(p, -s)
            d = np.ldexp(d, -s)
            exp = exp + s
    return p, exp


def _radial_jacobi(n: int, a: int, r: np.ndarray) -> np.ndarray:
    """Numeric ``R_n^a(r)`` through ``(-1)^k r^a P_k^(a,0)(1 - 2r^2)``."""
    k = (n - a) // 2
    t = r * r
    j_mant = np.empty_like(t)
    j_exp = np.zeros(t.shape, dtype=np.int64)
    # For |r| >= 1/2 (and non-finite r) the argument 1 - 2t is exact (Sterbenz);
    # below, the recurrence in t keeps the information that rounding 1 - 2t loses.
    near = np.abs(r) < 0.5
    far = ~near
    if np.any(far):
        f_mant, f_exp = jacobi_standard_scaled(k, Integer(a), Integer(0), 1 - 2 * t[far])
        j_mant[far] = f_mant
        j_exp[far] = f_exp
    if np.any(near):
        n_mant, n_exp = _jacobi_near_one(k, a, t[near])
        h_mant, h_exp = _int_scaled(math.comb(k + a, k))  # P_k^(a,0)(1)
        j_mant[near] = n_mant * h_mant
        j_exp[near] = n_exp + h_exp
    p_mant, p_exp = _power_scaled(r, a)
    sign = -1.0 if k % 2 else 1.0
    return to_float(sign * j_mant * p_mant, j_exp + p_exp)


def _radial_exp(n: int, a: int, r: np.ndarray) -> np.ndarray:
    """Numeric ``R_n^a(r)`` from the explicit sum in float64 (Horner in ``r^2``)."""
    try:
        coefficients = [float(c) for c in _radial_coefficients(n, a)]
    except OverflowError:
        raise ValueError(
            f"the coefficients of R_{n}^{a} overflow float64 with method='exp'; "
            "use method='jacobi'"
        ) from None
    t = r * r
    total = np.zeros_like(r)
    for c in coefficients:  # highest power of t first
        total = total * t + c
    return total * r**a


def _radial_numeric(n: int, a: int, r: np.ndarray, method: str) -> np.ndarray:
    if _is_zero(n, a):
        return np.zeros_like(r)
    if method == "exp":
        return _radial_exp(n, a, r)
    return _radial_jacobi(n, a, r)


@overload
def zernike_radial(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: None = ...,
    *,
    method: Literal["jacobi", "exp"] = ...,
) -> Expr: ...
@overload
def zernike_radial(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: float,
    *,
    method: Literal["jacobi", "exp"] = ...,
) -> float: ...
@overload
def zernike_radial(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: ArrayLike,
    *,
    method: Literal["jacobi", "exp"] = ...,
) -> float | NDArray[np.float64]: ...
def zernike_radial(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: ArrayLike | None = None,
    *,
    method: Literal["jacobi", "exp"] = "jacobi",
) -> Expr | float | NDArray[np.float64]:
    """
    Radial Zernike polynomial ``R_n^m(ρ)``.

    ``R_n^m(ρ) = Σ_s (-1)^s (n-s)! / (s! ((n+m)/2-s)! ((n-m)/2-s)!) ρ^(n-2s)``
    for ``0 <= m <= n`` with ``n - m`` even. ``R_n^(-m) = R_n^m``, and the polynomial
    is 0 when ``n - |m|`` is odd or ``|m| > n``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order (only ``|m|`` matters).
        rho (float, array-like, None): Positional or keyword. The radius (or radii)
            where the polynomial is evaluated. If None (default) the symbolic expression
            in :data:`rho` is returned. The polynomial is defined for every real
            ``ρ``, although the Zernike polynomials are meant for ``0 <= ρ <= 1``;
            ``R_n^m(-ρ) = (-1)^m R_n^m(ρ)``.
        method (str): Keyword-only. ``"jacobi"`` (default) or ``"exp"``. Symbolically
            both give the same exact polynomial (from the Jacobi polynomial
            ``P_k^(m,0)`` or from the explicit sum). Numerically ``"jacobi"`` uses the
            relation ``R_n^m(ρ) = (-1)^k ρ^m P_k^(m,0)(1 - 2ρ^2)``,
            ``k = (n - m)/2``, and a stable Jacobi recurrence with an extended
            exponent range, run in ``t = ρ^2`` for ``|ρ| < 1/2`` so that the rounding
            of ``1 - 2ρ^2`` costs no accuracy near the center (accurate for large
            degrees); ``"exp"`` evaluates the
            explicit sum in float64, which suffers from cancellation near ``ρ = 1``
            (absolute errors around ``1e-10`` for ``n = 20`` and ``1e-3`` for
            ``n = 40``) and is meant for comparison only.

    Returns:
        A sympy expression in ``ρ`` if ``rho`` is None, a ``float`` if ``rho`` is a
        number, or a float ``numpy.ndarray`` with the shape of ``rho``.

    Examples:
        >>> zernike_radial(2, 0)
        2*ρ**2 - 1
        >>> zernike_radial(4, 2)
        4*ρ**4 - 3*ρ**2
        >>> zernike_radial(3, -1)
        3*ρ**3 - 2*ρ
        >>> zernike_radial(3, 0)
        0
        >>> zernike_radial(4, 0, 0.5)
        -0.125
        >>> zernike_radial(4, 0, [0.0, 1.0])
        array([1., 1.])
    """
    n = as_degree(n)
    a = abs(as_int(m, "m"))
    method = _check_method(method)
    if rho is None:
        return _radial_symbolic(n, a, method)
    points, is_scalar = as_points(rho, "rho")
    values = _radial_numeric(n, a, np.asarray(points, dtype=float), method)
    return float(values) if is_scalar else values


# ---------------------------------------------------------------------------------------
# Zernike polynomials.


def _factor_squared(n: int, m: int, normalization: str) -> Integer | Expr:
    """Square of the normalization factor ``N`` (exact)."""
    if normalization == "standard":
        return Integer(1)
    value = Integer((1 if m == 0 else 2) * (n + 1))
    return value if normalization == "noll" else value / pi


def _factor(n: int, m: int, normalization: str) -> float:
    if normalization == "standard":
        return 1.0
    value = (1 if m == 0 else 2) * (n + 1)
    return math.sqrt(value if normalization == "noll" else value / math.pi)


def _cartesian_symbolic(n: int, m: int, normalization: str) -> Expr:
    """Expanded ``Z_n^m`` in :data:`X`, :data:`Y` (exact integer coefficients)."""
    a = abs(m)
    if _is_zero(n, a):
        return Integer(0)
    # R_n^a = ρ^a Σ_s c_s (ρ^2)^(k-s), and ρ^a (cos aφ, sin aφ) = (Re, Im) (X + iY)^a.
    k = (n - a) // 2
    r2 = X**2 + Y**2
    radial = sum(
        (c * r2 ** (k - s) for s, c in enumerate(_radial_coefficients(n, a))),
        Integer(0),
    )
    start = 0 if m >= 0 else 1
    angular = sum(
        (
            (-1) ** (j // 2) * math.comb(a, j) * X ** (a - j) * Y**j
            for j in range(start, a + 1, 2)
        ),
        Integer(0),
    )
    return sqrt(_factor_squared(n, m, normalization)) * expand(radial * angular)


def _azimuthal(m: int, p: np.ndarray) -> np.ndarray:
    if m == 0:
        return np.ones_like(p)
    return np.cos(m * p) if m > 0 else np.sin(-m * p)


@overload
def zernike(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: None = ...,
    phi: None = ...,
    *,
    normalization: ZernikeNorm = ...,
    cartesian: bool = ...,
) -> Expr: ...
@overload
def zernike(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: float,
    phi: float,
    *,
    normalization: ZernikeNorm = ...,
    cartesian: bool = ...,
) -> float: ...
@overload
def zernike(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: ArrayLike,
    phi: ArrayLike,
    *,
    normalization: ZernikeNorm = ...,
    cartesian: bool = ...,
) -> float | NDArray[np.float64]: ...
def zernike(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    rho: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    normalization: ZernikeNorm = "standard",
    cartesian: bool = False,
) -> Expr | float | NDArray[np.float64]:
    """
    Zernike polynomial ``Z_n^m(ρ, φ)`` on the unit disk.

    ``Z_n^m = N R_n^|m|(ρ) cos(m φ)`` for ``m >= 0`` and
    ``Z_n^m = N R_n^|m|(ρ) sin(|m| φ)`` for ``m < 0`` (see :func:`zernike_radial`).
    It is 0 when ``n - |m|`` is odd or ``|m| > n``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The (signed) azimuthal order.
        rho, phi (float, array-like, None): Positional or keyword. The polar
            coordinates (``φ`` in radians) where the polynomial is evaluated, or the
            Cartesian coordinates ``x, y`` (in this order) if ``cartesian`` is True;
            they are broadcast together. If both are None (default) the symbolic
            expression is returned; giving only one of them raises ``TypeError``.
        normalization (str): Keyword-only. ``"standard"`` (default, ``N = 1``, so
            ``Z_n^m(1, 0) = 1`` for ``m >= 0``), ``"noll"``
            (``N = sqrt((2 - δ_m0)(n + 1))``: unit mean square over the disk,
            ``(1/π) ∫ Z_i Z_j dA = δ_ij``, as in Noll 1976 and ANSI Z80.28) or
            ``"orthonormal"`` (``N = sqrt((2 - δ_m0)(n + 1)/π)``:
            ``∫ Z_i Z_j dA = δ_ij`` over the unit disk).
        cartesian (bool): Keyword-only. If True, use the Cartesian form: the symbolic
            result is an expanded polynomial in :data:`X` and :data:`Y`
            (``ρ^|m| cos(m φ)`` and ``ρ^|m| sin(|m| φ)`` are the real and imaginary
            parts of ``(X + iY)^|m|`` and ``ρ^2 = X^2 + Y^2``), and the two
            coordinates are read as ``x, y`` (numerically
            ``ρ = hypot(x, y)``, ``φ = atan2(y, x)``). Defaults to False.

    Returns:
        A sympy expression if the coordinates are None, a ``float`` if both are
        numbers, or a float ``numpy.ndarray`` with their broadcast shape.

    Examples:
        >>> zernike(2, 0)
        2*ρ**2 - 1
        >>> zernike(2, -2)
        ρ**2*sin(2*φ)
        >>> zernike(3, 1, normalization="noll")
        2*sqrt(2)*(3*ρ**3 - 2*ρ)*cos(φ)
        >>> zernike(1, 1, normalization="orthonormal")
        2*ρ*cos(φ)/sqrt(pi)
        >>> zernike(2, 2, 1.0, 0.0)
        1.0
        >>> zernike(1, -1, [0.5, 1.0], 0.5 * 3.141592653589793)
        array([0.5, 1. ])
        >>> zernike(2, 0, cartesian=True)
        2*X**2 + 2*Y**2 - 1
        >>> zernike(2, -2, cartesian=True)
        2*X*Y
        >>> zernike(2, 2, 0.6, 0.8, cartesian=True)  # X**2 - Y**2
        -0.28
    """
    n = as_degree(n)
    m = as_int(m, "m")
    normalization = _check_normalization(normalization)
    cartesian = as_bool(cartesian, "cartesian")
    a = abs(m)
    if (rho is None) != (phi is None):
        raise TypeError("rho and phi must be both given or both None")
    if rho is None:
        if cartesian:
            return _cartesian_symbolic(n, m, normalization)
        radial = _radial_symbolic(n, a, "exp")
        if radial == 0:
            return Integer(0)
        trig = (
            Integer(1)
            if m == 0
            else (cos(m * _phi_symbol) if m > 0 else sin(a * _phi_symbol))
        )
        return sqrt(_factor_squared(n, m, normalization)) * radial * trig
    r_points, r_scalar = as_points(rho, "rho")
    p_points, p_scalar = as_points(phi, "phi")
    r, p = np.broadcast_arrays(
        np.asarray(r_points, dtype=float), np.asarray(p_points, dtype=float)
    )
    if cartesian:  # the coordinates are x, y
        r, p = np.hypot(r, p), np.arctan2(p, r)
    values = _radial_numeric(n, a, np.array(r), "jacobi")
    values = _factor(n, m, normalization) * values * _azimuthal(m, np.array(p))
    return float(values) if r_scalar and p_scalar else values


# ---------------------------------------------------------------------------------------
# Single indices.


def noll_to_nm(j: SupportsIndex, /) -> tuple[int, int]:
    """
    ``(n, m)`` of the Zernike polynomial with Noll index ``j``.

    Noll (1976) orders the polynomials by degree ``n`` and then by ``|m|``; for
    ``m != 0`` even ``j`` is the cosine term (``m > 0``) and odd ``j`` the sine term
    (``m < 0``).

    Args:
        j (int): Positional-only. The Noll index, an integer greater than or equal to 1.

    Examples:
        >>> [noll_to_nm(j) for j in range(1, 7)]
        [(0, 0), (1, 1), (1, -1), (2, 0), (2, -2), (2, 2)]
    """
    j = as_int(j, "j")
    if j < 1:
        raise ValueError(f"the Noll index j must be greater than or equal to 1, got {j}")
    # Degree n holds the indices n(n+1)/2 + 1 .. (n+1)(n+2)/2.
    n = (math.isqrt(8 * j - 7) - 1) // 2
    k = j - n * (n + 1) // 2  # position in the degree, 1 .. n+1
    a = 2 * (k // 2) if n % 2 == 0 else 2 * ((k - 1) // 2) + 1
    return n, (-a if a and j % 2 else a)


def nm_to_noll(n: SupportsIndex, m: SupportsIndex, /) -> int:
    """
    Noll index ``j`` (from 1) of the Zernike polynomial ``Z_n^m``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The signed order, with ``|m| <= n`` and ``n - m``
            even.

    Examples:
        >>> nm_to_noll(2, 0), nm_to_noll(2, -2), nm_to_noll(2, 2), nm_to_noll(4, -4)
        (4, 5, 6, 15)
    """
    n, m = _check_nm(n, m)
    a = abs(m)
    base = n * (n + 1) // 2
    if a == 0:
        return base + 1
    # |m| occupies the positions a and a+1 of the degree; the parity of j picks the sign.
    j = base + a
    return j if (j % 2 == 0) == (m > 0) else j + 1


def osa_to_nm(j: SupportsIndex, /) -> tuple[int, int]:
    """
    ``(n, m)`` of the Zernike polynomial with OSA/ANSI index ``j = (n (n+2) + m)/2``.

    Args:
        j (int): Positional-only. The OSA/ANSI index, an integer greater than or equal
            to 0.

    Examples:
        >>> [osa_to_nm(j) for j in range(6)]
        [(0, 0), (1, -1), (1, 1), (2, -2), (2, 0), (2, 2)]
    """
    j = as_int(j, "j")
    if j < 0:
        raise ValueError(f"the OSA index j must be greater than or equal to 0, got {j}")
    n = (math.isqrt(8 * j + 1) - 1) // 2
    return n, 2 * j - n * (n + 2)


def nm_to_osa(n: SupportsIndex, m: SupportsIndex, /) -> int:
    """
    OSA/ANSI index ``j = (n (n+2) + m)/2`` (from 0) of the Zernike polynomial ``Z_n^m``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The signed order, with ``|m| <= n`` and ``n - m``
            even.

    Examples:
        >>> nm_to_osa(0, 0), nm_to_osa(2, 0), nm_to_osa(4, 4)
        (0, 4, 14)
    """
    n, m = _check_nm(n, m)
    return (n * (n + 2) + m) // 2


def zernike_indices(
    n_max: SupportsIndex, /, *, index: ZernikeIndex = "osa"
) -> list[tuple[int, int]]:
    """
    The ``(n, m)`` pairs of degree up to ``n_max``, in the order of a single index.

    There are ``(n_max + 1)(n_max + 2)/2`` of them; element ``i`` has OSA index ``i``
    (``index="osa"``) or Noll index ``i + 1`` (``index="noll"``).

    Examples:
        >>> zernike_indices(2)
        [(0, 0), (1, -1), (1, 1), (2, -2), (2, 0), (2, 2)]
        >>> zernike_indices(2, index="noll")
        [(0, 0), (1, 1), (1, -1), (2, 0), (2, -2), (2, 2)]
    """
    n_max = as_int(n_max, "n_max")
    if n_max < 0:
        raise ValueError(f"n_max must be greater than or equal to 0, got {n_max}")
    index = _check_index(index)
    count = (n_max + 1) * (n_max + 2) // 2
    if index == "osa":
        return [osa_to_nm(j) for j in range(count)]
    return [noll_to_nm(j) for j in range(1, count + 1)]


# ---------------------------------------------------------------------------------------
# Series and least-squares fit.


def _basis(
    n_max: int, r: np.ndarray, p: np.ndarray, normalization: str, index: ZernikeIndex
) -> np.ndarray:
    pairs = zernike_indices(n_max, index=index)
    out = np.empty(r.shape + (len(pairs),))
    radial: dict[tuple[int, int], np.ndarray] = {}
    for i, (n, m) in enumerate(pairs):
        a = abs(m)
        if (n, a) not in radial:
            radial[n, a] = _radial_jacobi(n, a, r)
        out[..., i] = _factor(n, m, normalization) * radial[n, a] * _azimuthal(m, p)
    return out


def _broadcast_points(rho: ArrayLike, phi: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
    r_points, _ = as_points(rho, "rho")
    p_points, _ = as_points(phi, "phi")
    r, p = np.broadcast_arrays(
        np.asarray(r_points, dtype=float), np.asarray(p_points, dtype=float)
    )
    return np.array(r), np.array(p)


def zernike_basis(
    n_max: SupportsIndex,
    rho: ArrayLike,
    phi: ArrayLike,
    /,
    *,
    normalization: ZernikeNorm = "standard",
    index: ZernikeIndex = "osa",
) -> NDArray[np.float64]:
    """
    Values of all the Zernike polynomials of degree up to ``n_max``.

    Args:
        n_max (int): Positional-only. The largest degree.
        rho, phi (float, array-like): Positional-only. The polar coordinates of the
            points, broadcast together.
        normalization (str): Keyword-only. As in :func:`zernike`.
        index (str): Keyword-only. The order of the polynomials: ``"osa"`` (default) or
            ``"noll"`` (see :func:`zernike_indices`).

    Returns:
        A float ``numpy.ndarray`` of shape ``shape + ((n_max+1)(n_max+2)/2,)``, where
        ``shape`` is the broadcast shape of ``rho`` and ``phi``.

    Examples:
        >>> zernike_basis(1, 1.0, 0.0)
        array([1., 0., 1.])
    """
    n_max = as_int(n_max, "n_max")
    if n_max < 0:
        raise ValueError(f"n_max must be greater than or equal to 0, got {n_max}")
    normalization = _check_normalization(normalization)
    index = _check_index(index)
    r, p = _broadcast_points(rho, phi)
    return _basis(n_max, r, p, normalization, index)


def _degree_from_count(count: int) -> int:
    n_max = (math.isqrt(8 * count + 1) - 3) // 2
    if count == 0 or (n_max + 1) * (n_max + 2) // 2 != count:
        raise ValueError(
            "the number of coefficients must be (n_max + 1)(n_max + 2)/2 for some "
            f"n_max >= 0, got {count}"
        )
    return n_max


def zernike_series(
    coefficients: ArrayLike,
    rho: ArrayLike,
    phi: ArrayLike,
    /,
    *,
    normalization: ZernikeNorm = "standard",
    index: ZernikeIndex = "osa",
) -> float | NDArray[np.float64]:
    """
    Sum ``Σ_j c_j Z_j(ρ, φ)`` of a Zernike series.

    Args:
        coefficients (array-like): Positional-only. The coefficients ``c_j``, a 1-D
            array of length ``(n_max + 1)(n_max + 2)/2`` in the order given by
            ``index`` (as returned by :func:`zernike_fit`).
        rho, phi (float, array-like): Positional-only. The polar coordinates of the
            points, broadcast together.
        normalization (str): Keyword-only. As in :func:`zernike`.
        index (str): Keyword-only. ``"osa"`` (default) or ``"noll"``.

    Returns:
        A ``float`` if ``rho`` and ``phi`` are numbers, otherwise a float
        ``numpy.ndarray`` with their broadcast shape.

    Examples:
        >>> zernike_series([0.0, 0.0, 0.0, 0.0, 1.0, 0.0], 1.0, 0.0)  # defocus
        1.0
    """
    c = np.asarray(coefficients, dtype=float)
    if c.ndim != 1:
        raise ValueError("coefficients must be a 1-D array")
    n_max = _degree_from_count(c.size)
    normalization = _check_normalization(normalization)
    index = _check_index(index)
    r, p = _broadcast_points(rho, phi)
    values = _basis(n_max, r, p, normalization, index) @ c
    return float(values) if values.ndim == 0 else values


def zernike_fit(
    values: ArrayLike,
    rho: ArrayLike,
    phi: ArrayLike,
    n_max: SupportsIndex,
    /,
    *,
    normalization: ZernikeNorm = "standard",
    index: ZernikeIndex = "osa",
) -> NDArray[np.float64]:
    """
    Least-squares Zernike coefficients of sampled data.

    Finds the coefficients ``c_j`` that minimize ``Σ_i (Σ_j c_j Z_j(ρ_i, φ_i) - v_i)^2``
    over the sample points (``numpy.linalg.lstsq``; the minimum-norm solution if the
    points do not determine every coefficient). The points are usually inside the unit
    disk, but no point is rejected. Points where the value or a coordinate is not finite
    (NaN masks outside a pupil, for example) are ignored.

    Args:
        values (array-like): Positional-only. The sampled values ``v_i``.
        rho, phi (array-like): Positional-only. The polar coordinates of the samples;
            ``values``, ``rho`` and ``phi`` are broadcast together.
        n_max (int): Positional-only. The largest degree of the fit.
        normalization (str): Keyword-only. As in :func:`zernike`.
        index (str): Keyword-only. The order of the coefficients: ``"osa"`` (default) or
            ``"noll"`` (see :func:`zernike_indices`).

    Returns:
        A float ``numpy.ndarray`` with the ``(n_max + 1)(n_max + 2)/2`` coefficients.

    Examples:
        >>> import numpy as np
        >>> r = np.linspace(0, 1, 7)
        >>> p = np.linspace(0, 6, 7)
        >>> c = zernike_fit(2 * r**2 - 1 + r * np.cos(p), r, p, 2)
        >>> np.round(c, 12) + 0.0
        array([0., 0., 1., 0., 1., 0.])
    """
    n_max = as_int(n_max, "n_max")
    if n_max < 0:
        raise ValueError(f"n_max must be greater than or equal to 0, got {n_max}")
    normalization = _check_normalization(normalization)
    index = _check_index(index)
    v_points, _ = as_points(values, "values")
    r, p = _broadcast_points(rho, phi)
    v, r, p = (np.ravel(arr) for arr in np.broadcast_arrays(v_points, r, p))
    keep = np.isfinite(v) & np.isfinite(r) & np.isfinite(p)
    if not np.any(keep):
        raise ValueError("there are no finite sample points to fit")
    matrix = _basis(n_max, r[keep], p[keep], normalization, index)
    coefficients, *_ = np.linalg.lstsq(matrix, v[keep], rcond=None)
    return coefficients
