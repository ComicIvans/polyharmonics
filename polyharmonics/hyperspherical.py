"""Hyperspherical harmonics on ``S^(d-1)``, the addition theorem and Funk-Hecke in ``R^d``.

Throughout, ``d`` is the dimension of the **ambient space** ``R^d``: the sphere is
``S^(d-1)`` (``d = 3`` is the usual sphere ``S²``).

**Coordinates.** A point of ``S^(d-1)`` has the angles ``(θ_1, ..., θ_{d-2}, φ)`` with
``θ_j`` in ``[0, π]`` and ``φ`` in ``[0, 2π)``, and the Cartesian coordinates
(:func:`hyperspherical_to_cartesian`)

    ``x_d = cos θ_1``, ``x_{d-1} = sin θ_1 cos θ_2``, ...,
    ``x_3 = sin θ_1 ... sin θ_{d-3} cos θ_{d-2}``,
    ``x_2 = sin θ_1 ... sin θ_{d-2} sin φ``, ``x_1 = sin θ_1 ... sin θ_{d-2} cos φ``,

so that ``d = 3`` gives the usual ``(x, y, z) = (sin θ cos φ, sin θ sin φ, cos θ)``. The
surface measure is ``dσ = Π_j sin^(d-1-j)(θ_j) dθ_j dφ``.

**Harmonics.** A harmonic of degree ``n`` is labelled by the chain
``n = k_0 >= k_1 >= ... >= k_{d-3} >= |m|`` (the labels are ``(k_1, ..., k_{d-3}, m)``,
``d - 2`` integers). It is the product (Vilenkin; Avery 1989; Atkinson & Han 2012, §2.3)

    ``Y(θ, φ) = Π_{j=1}^{d-2} sin^(k_j)(θ_j) C̃_{k_{j-1} - k_j}^{λ_j}(cos θ_j)
    · e^{imφ} / sqrt(2π)``,  ``λ_j = k_j + (d-1-j)/2``  (``k_{d-2} = |m|``),

where ``C̃_k^λ = C_k^λ / sqrt(h_k)`` is the orthonormal Gegenbauer polynomial
(:func:`~polyharmonics.gegenbauer_polynomials.gegenbauer`). Since
``sin^(2 k_j) θ · sin^(d-1-j) θ dθ`` is the Gegenbauer weight ``(1-t²)^(λ_j - 1/2) dt``,
every factor has unit norm and the harmonics are an orthonormal basis of ``H_n(S^(d-1))``.
For negative ``m`` the library's phase convention is extended:
``Y_{n,(..., m)} = (-1)^m conj(Y_{n,(..., -m)})``, so that ``d = 3`` gives exactly the
library's :func:`~polyharmonics.spherical_harmonic` ``Y_n^m`` (no Condon-Shortley phase).
The real harmonics replace ``e^{imφ}/sqrt(2π)`` by ``cos(mφ)/sqrt(π)`` (``m > 0``),
``1/sqrt(2π)`` (``m = 0``) or ``sin(|m|φ)/sqrt(π)`` (``m < 0``), as
:func:`~polyharmonics.real_spherical_harmonic` does.

**Addition theorem** (dimension ``d``, ``λ = (d-2)/2``):

    ``Σ_labels Y(ξ) conj(Y(η)) = dim H_n / |S^(d-1)| · C_n^λ(ξ·η) / C_n^λ(1)
    = (n+λ)/(λ |S^(d-1)|) C_n^λ(ξ·η)``,

the zonal harmonic :func:`zonal_harmonic_d`. **Funk-Hecke**: for a kernel ``f(ξ·η)``
and any ``Y`` in ``H_n(S^(d-1))``, ``∫ f(ξ·η) Y(η) dσ(η) = λ_n Y(ξ)`` with

    ``λ_n = |S^(d-2)| ∫_{-1}^{1} f(t) C_n^λ(t) / C_n^λ(1) (1-t²)^((d-3)/2) dt``

(:func:`funk_hecke_d`; for ``d = 3`` this is :func:`~polyharmonics.zonal.funk_hecke`).

References: Avery, *Hyperspherical Harmonics* (1989); Atkinson & Han, *Spherical
Harmonics and Approximations on the Unit Sphere* (2012), ch. 2; Dai & Xu,
*Approximation Theory and Harmonic Analysis on Spheres and Balls* (2013), ch. 1;
DLMF 18.18.
"""

from __future__ import annotations

import math
import warnings
from functools import lru_cache
from typing import Any, Callable, Literal, Sequence, SupportsIndex, TypeAlias, overload

import numpy as np
import sympy
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Add,
    Basic,
    Expr,
    I,
    Integer,
    Integral,
    Rational,
    Symbol,
    chebyshevt,
    cos,
    exp,
    gamma,
    integrate,
    pi,
    sin,
    sqrt,
    sympify,
)

from . import _numeric
from ._validation import as_degree, as_int, as_points
from .conventions import check_polar, check_real
from .gegenbauer_polynomials import gegenbauer, gegenbauer_norm_squared
from .harmonic_polynomials import dim_harmonic
from .jacobi_polynomials import _scale, jacobi_orthonormal_scaled
from .symbols import phi as PHI
from .symbols import th as TH
from .symbols import x as X
from .warnings import PrecisionWarning
from .zonal import (
    AdditionTheorem,
    _as_kernel,
    _gauss_legendre,
    _kernel_values,
    _numeric_callable,
    _tidy,
    _try_exact,
)

__all__ = [
    "hyperspherical_harmonic",
    "hyperspherical_angles",
    "harmonic_indices",
    "dimension_of_harmonics",
    "surface_area",
    "sphere_area",
    "zonal_harmonic_d",
    "addition_theorem_check_d",
    "funk_hecke_d",
    "hyperspherical_to_cartesian",
    "cartesian_to_hyperspherical",
]

_HALF = Rational(1, 2)
_SUBSCRIPTS = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")

FunkHeckeMethod = Literal["auto", "exact", "quad"]

#: The ``d - 1`` angles ``(θ_1, ..., θ_{d-2}, φ)``: a sequence of numbers or arrays, or
#: an array whose first axis has length ``d - 1``.
Angles: TypeAlias = Sequence[ArrayLike] | NDArray[Any]
_METHODS: tuple[str, ...] = ("auto", "exact", "quad")


# --- validation -------------------------------------------------------------------------


def _check_d(d: object, minimum: int) -> int:
    d = as_int(d, "d")
    if d < minimum:
        raise ValueError(f"d must be greater than or equal to {minimum}, got {d}")
    return d


def _check_labels(labels: object, d: int) -> tuple[int, ...]:
    """Validate ``(k_1, ..., k_{d-3}, m)``: ``d - 2`` integers, all but ``m`` >= 0."""
    if isinstance(labels, (str, bytes)) or not isinstance(labels, Sequence):
        if isinstance(labels, np.ndarray) and labels.ndim == 1:
            labels = labels.tolist()
        else:
            raise TypeError(
                f"labels must be a sequence of d - 2 = {d - 2} integers "
                f"(k_1, ..., k_{{d-3}}, m), got {labels!r}"
            )
    assert isinstance(labels, Sequence)
    if len(labels) != d - 2:
        raise ValueError(
            f"labels must have d - 2 = {d - 2} entries (k_1, ..., k_{{d-3}}, m) for "
            f"d = {d}, got {len(labels)}"
        )
    values = tuple(as_int(k, f"labels[{i}]") for i, k in enumerate(labels))
    for i, k in enumerate(values[:-1]):
        if k < 0:
            raise ValueError(f"labels[{i}] must be greater than or equal to 0, got {k}")
    return values


def _admissible(n: int, labels: tuple[int, ...]) -> bool:
    """Whether ``n >= k_1 >= ... >= k_{d-3} >= |m|``."""
    chain = (n, *labels[:-1], abs(labels[-1]))
    return all(a >= b for a, b in zip(chain, chain[1:], strict=False))


def _levels(n: int, labels: tuple[int, ...], d: int) -> list[tuple[int, int, Rational]]:
    """``(degree, power, λ)`` of each angle ``θ_j``: ``sin^power θ_j C̃_degree^λ``."""
    chain = (n, *labels[:-1], abs(labels[-1]))
    return [
        (chain[j - 1] - chain[j], chain[j], Rational(2 * chain[j] + d - 1 - j, 2))
        for j in range(1, d - 1)
    ]


# --- coordinates ------------------------------------------------------------------------


@lru_cache(maxsize=32)
def hyperspherical_angles(d: SupportsIndex) -> tuple[Symbol, ...]:
    """
    Symbols of the angles ``(θ_1, ..., θ_{d-2}, φ)`` of ``S^(d-1)`` (all real).

    For ``d = 3`` they are :data:`polyharmonics.symbols.th` and
    :data:`polyharmonics.symbols.phi`, the symbols of
    :func:`~polyharmonics.spherical_harmonic`; for ``d >= 4`` the polar angles are new
    symbols ``θ₁, ..., θ_{d-2}`` and the azimuth is :data:`polyharmonics.symbols.phi`.
    These are the symbols of the expressions returned by
    :func:`hyperspherical_harmonic`.

    Examples:
        >>> hyperspherical_angles(3)
        (θ, φ)
        >>> hyperspherical_angles(5)
        (θ₁, θ₂, θ₃, φ)
    """
    d = _check_d(d, 3)
    if d == 3:
        return (TH, PHI)
    thetas = tuple(
        Symbol(f"θ{str(j).translate(_SUBSCRIPTS)}", real=True) for j in range(1, d - 1)
    )
    return (*thetas, PHI)


def _angle_arrays(angles: object, count: int, name: str) -> tuple[list[np.ndarray], bool]:
    """``count`` broadcast float arrays from a sequence of angles (and if all scalar)."""
    if isinstance(angles, (str, bytes)):
        raise TypeError(f"{name} must be a sequence of {count} angles")
    try:
        items = list(angles)  # type: ignore[call-overload]
    except TypeError:
        raise TypeError(
            f"{name} must be a sequence of {count} angles (θ_1, ..., θ_{{d-2}}, φ), got "
            f"{angles!r}"
        ) from None
    if len(items) != count:
        raise ValueError(
            f"{name} must have {count} entries (θ_1, ..., θ_{{d-2}}, φ), got {len(items)}"
        )
    values = []
    scalar = True
    for i, item in enumerate(items):
        points, is_scalar = as_points(item, f"{name}[{i}]")
        values.append(points)
        scalar = scalar and is_scalar
    try:
        arrays = np.broadcast_arrays(*[np.asarray(v, dtype=float) for v in values])
    except ValueError:
        raise ValueError(
            f"the entries of {name} must have broadcastable shapes, got "
            + ", ".join(str(np.shape(v)) for v in values)
        ) from None
    return list(arrays), scalar


def hyperspherical_to_cartesian(angles: Angles) -> NDArray[np.float64]:
    """
    Cartesian coordinates of the points with angles ``(θ_1, ..., θ_{d-2}, φ)``.

    ``d`` is ``len(angles) + 1``. The coordinates are ``x_d = cos θ_1``,
    ``x_{d-j+1} = sin θ_1 ... sin θ_{j-1} cos θ_j`` (``j <= d-2``),
    ``x_2 = sin θ_1 ... sin θ_{d-2} sin φ`` and ``x_1 = sin θ_1 ... sin θ_{d-2} cos φ``
    (for ``d = 3``: ``(sin θ cos φ, sin θ sin φ, cos θ)``).

    Args:
        angles: The ``d - 1`` angles in radians (numbers or broadcastable arrays).

    Returns:
        A float array with the broadcast shape of the angles plus a last axis of length
        ``d`` holding ``(x_1, ..., x_d)``.

    Examples:
        >>> hyperspherical_to_cartesian([0.0, 0.0])  # north pole of S²
        array([0., 0., 1.])
        >>> import numpy as np
        >>> hyperspherical_to_cartesian([np.pi / 2, np.pi / 2, 0.0]).round(15)
        array([1., 0., 0., 0.])
    """
    if isinstance(angles, (str, bytes)):
        raise TypeError(f"angles must be a sequence of angles, got {angles!r}")
    try:
        count = len(angles)
    except TypeError:
        raise TypeError(f"angles must be a sequence of angles, got {angles!r}") from None
    if count < 1:
        raise ValueError("angles must contain at least the azimuth φ")
    arrays, _ = _angle_arrays(angles, count, "angles")
    d = count + 1
    thetas, azimuth = arrays[:-1], arrays[-1]
    coordinates: list[np.ndarray] = [np.empty(0)] * d
    product = np.ones(azimuth.shape)
    for j, theta in enumerate(thetas, start=1):
        coordinates[d - j] = product * np.cos(theta)
        product = product * np.sin(theta)
    coordinates[1] = product * np.sin(azimuth)
    coordinates[0] = product * np.cos(azimuth)
    return np.stack(coordinates, axis=-1)


def cartesian_to_hyperspherical(
    points: ArrayLike,
) -> tuple[float | NDArray[np.float64], ...]:
    """
    Angles ``(θ_1, ..., θ_{d-2}, φ)`` of points of ``R^d`` (inverse of
    :func:`hyperspherical_to_cartesian`).

    Args:
        points: Nonzero vectors (any length: only the direction matters), the
            coordinates ``(x_1, ..., x_d)`` on the last axis (``d >= 2``).

    Returns:
        A tuple of ``d - 1`` floats (one point) or arrays with the leading shape of
        ``points``: ``θ_j`` in ``[0, π]`` and ``φ`` in ``[0, 2π)``.

    Examples:
        >>> cartesian_to_hyperspherical([0.0, 1.0, 0.0])
        (1.5707963267948966, 1.5707963267948966)
        >>> cartesian_to_hyperspherical([0.0, 0.0, 0.0, -2.0])
        (3.141592653589793, 0.0, 0.0)
    """
    try:
        arr = np.asarray(points, dtype=float)
    except (TypeError, ValueError):
        raise TypeError("points must be an array of real vectors") from None
    if arr.ndim == 0 or arr.shape[-1] < 2:
        raise ValueError(
            f"points must have a last axis of length d >= 2, got shape {arr.shape}"
        )
    d = arr.shape[-1]
    angles: list[np.ndarray] = []
    for j in range(1, d - 1):
        # θ_j = atan2(|(x_1, ..., x_{d-j})|, x_{d-j+1})
        rest = np.sqrt(np.sum(arr[..., : d - j] ** 2, axis=-1))
        angles.append(np.arctan2(rest, arr[..., d - j]))
    azimuth = np.arctan2(arr[..., 1], arr[..., 0])
    angles.append(np.where(azimuth < 0, azimuth + 2 * np.pi, azimuth))
    if arr.ndim == 1:
        return tuple(float(a) for a in angles)
    return tuple(angles)


# --- counting ---------------------------------------------------------------------------


def dimension_of_harmonics(n: SupportsIndex, d: SupportsIndex, /) -> int:
    """
    Dimension of ``H_n(R^d)``, the spherical harmonics of degree ``n`` on ``S^(d-1)``.

    ``dim H_n = (2n + d - 2) (n + d - 3)! / (n! (d - 2)!)`` for ``d >= 2`` (and
    ``n + d >= 3``): ``2n + 1`` for ``d = 3``, ``(n + 1)²`` for ``d = 4``, 2 for ``d = 2``
    and ``n >= 1``. It is the number of label chains of :func:`harmonic_indices`
    (computed by :func:`~polyharmonics.harmonic_polynomials.dim_harmonic`).

    Examples:
        >>> [dimension_of_harmonics(n, 3) for n in range(4)]
        [1, 3, 5, 7]
        >>> [dimension_of_harmonics(n, 4) for n in range(4)]
        [1, 4, 9, 16]
        >>> dimension_of_harmonics(3, 5)
        30
    """
    n = as_degree(n)
    d = _check_d(d, 1)
    return dim_harmonic(n, d)


def harmonic_indices(n: SupportsIndex, d: SupportsIndex, /) -> list[tuple[int, ...]]:
    """
    Labels ``(k_1, ..., k_{d-3}, m)`` of the hyperspherical harmonics of degree ``n``.

    All chains ``n >= k_1 >= ... >= k_{d-3} >= |m|`` (``d >= 3``), ordered by
    ``k_1``, then ``k_2``, ..., then ``m`` increasing; for ``d = 3`` the order is
    ``m = -n, ..., n`` (the packed order of :mod:`polyharmonics.all_degrees`). There are
    :func:`dimension_of_harmonics` ``(n, d)`` of them.

    Examples:
        >>> harmonic_indices(1, 3)
        [(-1,), (0,), (1,)]
        >>> harmonic_indices(1, 4)
        [(0, 0), (1, -1), (1, 0), (1, 1)]
    """
    n = as_degree(n)
    d = _check_d(d, 3)

    def chains(top: int, depth: int) -> list[tuple[int, ...]]:
        if depth == 1:
            return [(m,) for m in range(-top, top + 1)]
        return [(k, *rest) for k in range(top + 1) for rest in chains(k, depth - 1)]

    return chains(n, d - 2)


def surface_area(d: SupportsIndex, /) -> Expr:
    """
    Area ``|S^(d-1)| = 2 π^(d/2) / Γ(d/2)`` of the unit sphere of ``R^d`` (exact).

    ``d`` is the ambient dimension: 2 for ``d = 1`` (the two points of ``S^0``),
    ``2π`` (circle), ``4π`` (``S²``), ``2π²`` (``S³``), ...

    Examples:
        >>> [surface_area(d) for d in range(1, 6)]
        [2, 2*pi, 4*pi, 2*pi**2, 8*pi**2/3]
    """
    d = _check_d(d, 1)
    return 2 * pi ** Rational(d, 2) / gamma(Rational(d, 2))


# --- hyperspherical harmonics -----------------------------------------------------------


def _symbolic(n: int, labels: tuple[int, ...], d: int, real: bool) -> Expr:
    if not _admissible(n, labels):
        return Integer(0)
    angles = hyperspherical_angles(d)
    m = labels[-1]
    a = abs(m)
    norm_squared: Expr = Integer(1)
    factors: list[Expr] = []
    for (degree, power, lam), theta in zip(_levels(n, labels, d), angles[:-1], strict=True):
        norm_squared *= gegenbauer_norm_squared(degree, lam)
        polynomial = gegenbauer(degree, lam).subs(X, cos(theta))
        factors.append(sin(theta) ** power)
        factors.append(polynomial)
    azimuth = angles[-1]
    if real and m != 0:
        constant = 1 / sqrt(pi * norm_squared)
        trig: Expr = cos(m * azimuth) if m > 0 else sin(a * azimuth)
    else:
        constant = (
            (-1) ** a / sqrt(2 * pi * norm_squared)
            if m < 0
            else 1 / sqrt(2 * pi * norm_squared)
        )
        trig = Integer(1) if real else exp(I * m * azimuth)
    sums = [i for i, f in enumerate(factors) if isinstance(f, Add)]
    if len(sums) == 1:  # put the constant inside the only non-monomial factor
        factors[sums[0]] = _scale(factors[sums[0]], constant)
        constant = Integer(1)
    result = constant * trig
    for factor in factors:
        result *= factor
    return result


def _xpow(s: np.ndarray, k: int) -> tuple[np.ndarray, np.ndarray]:
    """``s**k`` as ``mantissa * 2**exponent`` (no underflow for large ``k``)."""
    mant, exp_ = np.frexp(s)
    result = np.ones(np.shape(s))
    exponent = k * exp_.astype(np.int64)
    remaining = k
    while remaining:
        step = min(remaining, 512)  # 0.5**512 is still a normal float
        result = result * mant**step
        result, e = np.frexp(result)
        exponent = exponent + e
        remaining -= step
    return result, exponent


def _level_factor(
    degree: int, power: int, lam: Rational, theta: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """``sin^power(θ) C̃_degree^λ(cos θ)`` as ``mant * 2**exp`` (orthonormal Gegenbauer)."""
    mant, exponent = jacobi_orthonormal_scaled(
        degree, lam - _HALF, lam - _HALF, np.asarray(np.cos(theta))
    )
    if power:
        s_mant, s_exp = _xpow(np.sin(theta), power)
        mant = mant * s_mant
        exponent = exponent + s_exp
    mant, e = np.frexp(mant)
    return mant, exponent + e


def _numeric_values(
    n: int, labels: tuple[int, ...], d: int, real: bool, arrays: list[np.ndarray]
) -> np.ndarray:
    shape = arrays[0].shape
    m = labels[-1]
    if not _admissible(n, labels):
        return np.zeros(shape, dtype=float if real else complex)
    mant = np.ones(shape)
    exponent = np.zeros(shape, dtype=np.int64)
    for (degree, power, lam), theta in zip(_levels(n, labels, d), arrays[:-1], strict=True):
        f_mant, f_exp = _level_factor(degree, power, lam, theta)
        mant, e = np.frexp(mant * f_mant)
        exponent = exponent + f_exp + e
    azimuth = arrays[-1]
    a = abs(m)
    if real and m != 0:
        values = _numeric._to_float(mant, exponent) / math.sqrt(math.pi)
        trig = np.cos(m * azimuth) if m > 0 else np.sin(a * azimuth)
        return _numeric.times_trig(values, trig)
    sign = -1.0 if m < 0 and a % 2 else 1.0
    values = sign * _numeric._to_float(mant, exponent) / math.sqrt(2 * math.pi)
    if real:
        return values
    return _numeric.times_phase(values, np.cos(m * azimuth), np.sin(m * azimuth))


@overload
def hyperspherical_harmonic(
    n: SupportsIndex,
    labels: Sequence[SupportsIndex],
    /,
    angles: None = ...,
    *,
    d: SupportsIndex,
    real: bool = ...,
) -> Expr: ...
@overload
def hyperspherical_harmonic(
    n: SupportsIndex,
    labels: Sequence[SupportsIndex],
    /,
    angles: Angles,
    *,
    d: SupportsIndex,
    real: Literal[False] = ...,
) -> complex | NDArray[np.complex128]: ...
@overload
def hyperspherical_harmonic(
    n: SupportsIndex,
    labels: Sequence[SupportsIndex],
    /,
    angles: Angles,
    *,
    d: SupportsIndex,
    real: Literal[True],
) -> float | NDArray[np.float64]: ...
@overload
def hyperspherical_harmonic(
    n: SupportsIndex,
    labels: Sequence[SupportsIndex],
    /,
    angles: Angles,
    *,
    d: SupportsIndex,
    real: bool,
) -> complex | float | NDArray[np.complex128] | NDArray[np.float64]: ...
def hyperspherical_harmonic(
    n: SupportsIndex,
    labels: Sequence[SupportsIndex],
    /,
    angles: Angles | None = None,
    *,
    d: SupportsIndex,
    real: bool = False,
) -> Any:
    """
    Orthonormal hyperspherical harmonic of degree ``n`` on ``S^(d-1)``.

    ``Y = Π_j sin^(k_j)(θ_j) C̃_{k_{j-1}-k_j}^{k_j + (d-1-j)/2}(cos θ_j) e^{imφ}/sqrt(2π)``
    with ``k_0 = n``, ``k_{d-2} = |m|`` and ``C̃`` the orthonormal Gegenbauer
    polynomials (see the module documentation). The harmonics of all label chains form
    an orthonormal basis of ``H_n(S^(d-1))`` with respect to the surface measure;
    ``r^n Y`` is a harmonic homogeneous polynomial of ``R^d``. For ``d = 3`` (labels
    ``(m,)``) it is the library's :func:`~polyharmonics.spherical_harmonic` ``Y_n^m``
    (``real=True``: :func:`~polyharmonics.real_spherical_harmonic`).

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        labels (sequence of int): Positional-only. The ``d - 2`` labels
            ``(k_1, ..., k_{d-3}, m)``, integers with ``k_j >= 0``. If the chain
            ``n >= k_1 >= ... >= k_{d-3} >= |m|`` does not hold, the harmonic is 0
            (as ``spherical_harmonic(n, m)`` for ``|m| > n``).
        angles (sequence, None): The ``d - 1`` angles ``(θ_1, ..., θ_{d-2}, φ)`` in
            radians: numbers or broadcastable arrays. If None (default) the symbolic
            expression in the symbols of :func:`hyperspherical_angles` is returned.
        d (int): Keyword-only, required. The ambient dimension (``d >= 3``).
        real (bool): Keyword-only. If True, return the real harmonic (``cos(mφ)``,
            1 or ``sin(|m|φ)`` instead of ``e^{imφ}``, normalized).

    Returns:
        A sympy expression if ``angles`` is None; otherwise a ``complex`` (``float`` if
        ``real``) for scalar angles or a numpy array with their broadcast shape.

    Numeric values multiply the orthonormal Gegenbauer polynomials (stable recurrence)
    and the powers of ``sin θ_j`` with an extended exponent range, so they only
    underflow when the true value does.

    Examples:
        >>> hyperspherical_harmonic(1, (1,), d=3)  # Y_1^1
        sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
        >>> hyperspherical_harmonic(1, (0, 0), d=4)
        sqrt(2)*cos(θ₁)/pi
        >>> hyperspherical_harmonic(2, (1, -1), d=4, real=True)
        2*sqrt(3)*sin(θ₁)*sin(θ₂)*sin(φ)*cos(θ₁)/pi
        >>> hyperspherical_harmonic(2, (1,), [0.3, 0.5], d=3)
        (0.19140674259771+0.10456598005402j)
        >>> from polyharmonics import spherical_harmonic
        >>> spherical_harmonic(2, 1, 0.3, 0.5)
        (0.19140674259771+0.10456598005402j)
    """
    n = as_degree(n)
    d = _check_d(d, 3)
    labels_ = _check_labels(labels, d)
    real = check_real(real)
    if angles is None:
        return _symbolic(n, labels_, d, real)
    arrays, scalar = _angle_arrays(angles, d - 1, "angles")
    values = _numeric_values(n, labels_, d, real, arrays)
    if scalar:
        return float(values) if real else complex(values)
    return values


# --- zonal harmonic and addition theorem ------------------------------------------------


def _lambda(d: int) -> Rational:
    return Rational(d - 2, 2)


@overload
def zonal_harmonic_d(
    n: SupportsIndex, d: SupportsIndex, /, *, at: None = ..., polar: bool = ...
) -> Expr: ...
@overload
def zonal_harmonic_d(
    n: SupportsIndex, d: SupportsIndex, /, *, at: float, polar: bool = ...
) -> float: ...
@overload
def zonal_harmonic_d(
    n: SupportsIndex, d: SupportsIndex, /, *, at: ArrayLike, polar: bool = ...
) -> float | NDArray[np.float64]: ...
def zonal_harmonic_d(
    n: SupportsIndex,
    d: SupportsIndex,
    /,
    *,
    at: ArrayLike | None = None,
    polar: bool = False,
) -> Any:
    """
    Zonal harmonic of degree ``n`` on ``S^(d-1)``: the reproducing kernel of ``H_n``.

    ``Z_n(t) = dim H_n / |S^(d-1)| · C_n^λ(t) / C_n^λ(1) = (n+λ)/(λ |S^(d-1)|) C_n^λ(t)``
    with ``λ = (d-2)/2``, so that ``Σ_labels Y(ξ) conj(Y(η)) = Z_n(ξ·η)`` (addition
    theorem). For ``d = 3`` it is :func:`~polyharmonics.zonal.zonal_harmonic`,
    ``(2n+1)/(4π) P_n(t)``; for ``d = 2`` the limit ``λ → 0`` gives ``T_n(t)/π``
    (``1/(2π)`` for ``n = 0``).

    Args:
        n (int): Positional-only. The degree (>= 0).
        d (int): Positional-only. The ambient dimension (>= 2).
        at (float, array-like, None): Keyword-only. The value(s) of ``t = ξ·η`` (θ in
            radians if ``polar``). If None (default) the symbolic expression in ``x``
            (or ``θ``) is returned.
        polar (bool): Keyword-only. If True, use ``t = cos θ``.

    Returns:
        A sympy expression, a ``float`` or a float ``numpy.ndarray`` with the shape of
        ``at``.

    Examples:
        >>> zonal_harmonic_d(1, 3)
        3*x/(4*pi)
        >>> zonal_harmonic_d(2, 4)
        6*x**2/pi**2 - 3/(2*pi**2)
        >>> zonal_harmonic_d(2, 4, at=1.0)  # dim H_2 / |S³| = 9 / (2π²)
        0.455945326390
        >>> zonal_harmonic_d(3, 2)
        4*x**3/pi - 3*x/pi
    """
    n = as_degree(n)
    d = _check_d(d, 2)
    polar = check_polar(polar)
    area = surface_area(d)
    lam = _lambda(d)
    if at is None:
        if d == 2:
            expr = Integer(1) / (2 * pi) if n == 0 else chebyshevt(n, X) / pi
            expr = sympy.expand(expr)
        else:
            expr = _scale(gegenbauer(n, lam), (n + lam) / (lam * area))
        return expr.subs(X, cos(TH)) if polar else expr
    points, scalar = as_points(at, "at")
    if d == 2:
        if n == 0:
            values = np.full(np.shape(points), 1 / (2 * math.pi))
        else:  # sqrt(2/π) T_n is the orthonormal Gegenbauer polynomial at λ = 0
            orthonormal = gegenbauer(
                n, 0, at=points, polar=polar, normalization="orthonormal"
            )
            values = np.asarray(orthonormal) / math.sqrt(2 * math.pi)
    else:
        factor = float((n + lam) / (lam * area))
        values = factor * np.asarray(gegenbauer(n, lam, at=points, polar=polar))
    return float(values) if scalar else np.asarray(values, dtype=float)


def _as_points_d(value: object, d: int, name: str) -> tuple[list[np.ndarray], bool]:
    """Angles (last axis ``d-1``) and unit vectors (last axis ``d``) of some points."""
    try:
        arr = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        raise TypeError(
            f"{name} must be an array of vectors (last axis of length d = {d}) or of "
            f"angles (last axis of length d - 1 = {d - 1})"
        ) from None
    if arr.ndim == 0 or arr.shape[-1] not in (d - 1, d):
        raise ValueError(
            f"{name} must have a last axis of length d = {d} (vectors) or d - 1 = "
            f"{d - 1} (angles θ_1, ..., θ_{{d-2}}, φ), got shape {arr.shape}"
        )
    if arr.shape[-1] == d:
        norms = np.linalg.norm(arr, axis=-1)
        if not np.all(norms > 0) or not np.all(np.isfinite(norms)):
            raise ValueError(f"{name} contains zero or non-finite vectors")
        angles = cartesian_to_hyperspherical(arr)
        return [np.asarray(a, dtype=float) for a in angles], arr.ndim == 1
    return [arr[..., i] for i in range(d - 1)], arr.ndim == 1


def _addition_sum(
    n: int, d: int, angles_u: list[np.ndarray], angles_v: list[np.ndarray]
) -> np.ndarray:
    """``Σ_labels Y(u) conj(Y(v))`` summed level by level (nested sums over the chain).

    ``Y(u) conj(Y(v))`` is the product over the levels ``j`` of
    ``f_j(u) f_j(v)``, ``f_j = sin^(k_j) θ_j C̃_{k_{j-1}-k_j}^{λ_j}(cos θ_j)``, times
    ``e^{im(φ_u - φ_v)} / (2π)`` (the sign of ``m < 0`` cancels). Summing the innermost
    level first, ``S_j(k) = Σ_{k' <= k} f_{j}(u) f_{j}(v) S_{j+1}(k')``, needs each level
    factor once per pair ``(k_{j-1}, k_j)``: ``O((d - 2) n^2)`` Gegenbauer evaluations
    instead of one chain per label (``dim H_n`` grows like ``n^(d-2)``).
    """
    delta = angles_u[-1] - angles_v[-1]
    # S_{d-1}(a) = Σ_{m = ±a} e^{im(φ_u - φ_v)} / (2π)
    inner = [np.full(delta.shape, 1 / (2 * math.pi), dtype=complex)]
    for a in range(1, n + 1):
        phase_u = np.exp(1j * a * angles_u[-1])
        phase_v = np.exp(1j * a * angles_v[-1])
        inner.append(
            (phase_u * np.conj(phase_v) + np.conj(phase_u) * phase_v) / (2 * math.pi)
        )
    for j in range(d - 2, 0, -1):
        tops = range(n, n + 1) if j == 1 else range(n + 1)
        outer: list[np.ndarray] = [np.empty(0)] * (n + 1)
        for top in tops:
            total = np.zeros(delta.shape, dtype=complex)
            for k in range(top + 1):
                lam = Rational(2 * k + d - 1 - j, 2)
                mant_u, exp_u = _level_factor(top - k, k, lam, angles_u[j - 1])
                mant_v, exp_v = _level_factor(top - k, k, lam, angles_v[j - 1])
                total += _numeric._to_float(mant_u * mant_v, exp_u + exp_v) * inner[k]
            outer[top] = total
        inner = outer
    return inner[n]


def addition_theorem_check_d(
    n: SupportsIndex, u: ArrayLike, v: ArrayLike, /, *, d: SupportsIndex
) -> AdditionTheorem:
    """
    Both sides of the addition theorem on ``S^(d-1)`` at the points ``u`` and ``v``.

    ``Σ_labels Y(u) conj(Y(v)) = (n+λ)/(λ |S^(d-1)|) C_n^λ(u·v)``, ``λ = (d-2)/2``. The
    left side sums the products of the :func:`hyperspherical_harmonic` factors over all
    labels of :func:`harmonic_indices`, the right side is :func:`zonal_harmonic_d`;
    comparing them checks the orthonormal basis (the phase convention cancels). The
    left sum is nested level by level (the factors of each angle depend only on two
    consecutive labels), so its cost grows like ``(d - 2) n^3`` per point instead of
    ``dim H_n ~ n^(d-2)`` full evaluations.

    Args:
        n (int): Positional-only. The degree (>= 0).
        u, v (array-like): Positional-only. The points: vectors (last axis of length
            ``d``, any nonzero length) or angles ``(θ_1, ..., θ_{d-2}, φ)`` (last axis
            of length ``d - 1``). Leading axes are broadcast.
        d (int): Keyword-only, required. The ambient dimension (``d >= 3``).

    Returns:
        An :class:`~polyharmonics.zonal.AdditionTheorem` ``(lhs, rhs)``: a complex and a
        float (or arrays with the broadcast leading shape).

    Examples:
        >>> lhs, rhs = addition_theorem_check_d(3, [0.4, 1.0, 2.0], [1.3, 0.2, -1.0], d=4)
        >>> bool(abs(lhs - rhs) < 1e-14)
        True
    """
    n = as_degree(n)
    d = _check_d(d, 3)
    angles_u, scalar_u = _as_points_d(u, d, "u")
    angles_v, scalar_v = _as_points_d(v, d, "v")
    try:
        shape = np.broadcast_shapes(angles_u[0].shape, angles_v[0].shape)
    except ValueError:
        raise ValueError(
            f"u and v must have broadcastable shapes, got {angles_u[0].shape} and "
            f"{angles_v[0].shape}"
        ) from None
    angles_u = [np.broadcast_to(a, shape) for a in angles_u]
    angles_v = [np.broadcast_to(a, shape) for a in angles_v]
    lhs = _addition_sum(n, d, angles_u, angles_v)
    t = np.sum(
        hyperspherical_to_cartesian(angles_u) * hyperspherical_to_cartesian(angles_v),
        axis=-1,
    )
    rhs = zonal_harmonic_d(n, d, at=np.clip(t, -1.0, 1.0))
    if scalar_u and scalar_v:
        return AdditionTheorem(complex(lhs), float(rhs))
    return AdditionTheorem(lhs, np.asarray(rhs, dtype=float))


# --- Funk-Hecke -------------------------------------------------------------------------


def _check_method(method: object) -> FunkHeckeMethod:
    if not isinstance(method, str) or method not in _METHODS:
        raise ValueError(
            f"method must be one of {', '.join(map(repr, _METHODS))}, got {method!r}"
        )
    return method  # type: ignore[return-value]


def _check_quad_order(quad_order: object) -> int | None:
    if quad_order is None:
        return None
    order = as_int(quad_order, "quad_order")
    if order < 2:
        raise ValueError(f"quad_order must be an integer >= 2, got {order}")
    return order


def _ratio_polynomial(n: int, d: int, var: Symbol) -> Expr:
    """Exact ``C_n^λ(t) / C_n^λ(1)`` (``T_n`` for ``d = 2``) in ``var``."""
    if d == 2:
        return chebyshevt(n, var)
    lam = _lambda(d)
    value_at_one = sympy.rf(2 * lam, n) / sympy.factorial(n)
    return sympy.expand(gegenbauer(n, lam).subs(X, var) / value_at_one)


def _moment(k: int, mu: Rational) -> Expr:
    """``∫_{-1}^{1} t^k (1-t²)^μ dt`` (Beta function)."""
    if k % 2:
        return Integer(0)
    return gamma(Rational(k + 1, 2)) * gamma(mu + 1) / gamma(Rational(k + 1, 2) + mu + 1)


def _exact_eigenvalue(expr: Expr, var: Symbol, n: int, d: int) -> Expr | None:
    mu = Rational(d - 3, 2)
    ratio = _ratio_polynomial(n, d, var)
    if expr.is_polynomial(var):
        poly = sympy.Poly(sympy.expand(expr * ratio), var)
        total: Expr = Integer(0)
        for (k,), c in poly.terms():
            total += c * _moment(k, mu)
        return _tidy(surface_area(d - 1) * total)
    try:
        result = integrate(expr * ratio * (1 - var**2) ** mu, (var, -1, 1), conds="none")
    except Exception:  # noqa: BLE001 - any sympy failure: report (or quadrature)
        return None
    if result.has(Integral):
        return None
    return _tidy(surface_area(d - 1) * result)


def _ratio_values(n: int, d: int, t: np.ndarray) -> np.ndarray:
    """``C_n^λ(t) / C_n^λ(1)`` (``T_n(t)`` for ``d = 2``) at the nodes ``t``."""
    if n == 0:
        return np.ones(t.shape)
    if d == 2:
        values = gegenbauer(n, 0, at=t, normalization="orthonormal")
        return np.asarray(values) * math.sqrt(math.pi / 2)
    lam = _lambda(d)
    lf = float(lam)
    log_value_at_one = math.lgamma(n + 2 * lf) - math.lgamma(2 * lf) - math.lgamma(n + 1)
    return np.asarray(gegenbauer(n, lam, at=t)) / math.exp(log_value_at_one)


def _quad_rule(
    function: Callable[..., Any], n: int, d: int, order: int
) -> tuple[Any, float]:
    """``(λ_n, |S^(d-2)| ∫ |f| w)`` with an ``order``-node Gauss-Legendre rule.

    Odd ``d``: Gauss-Legendre in ``t`` (the weight ``(1-t²)^((d-3)/2)`` is a
    polynomial, so the rule is exact for polynomial kernels of low degree). Even ``d``:
    Gauss-Legendre in ``θ`` on ``[0, π]`` (``t = cos θ``), where
    ``(1-t²)^((d-3)/2) dt = sin^(d-2) θ dθ`` is smooth.
    """
    nodes, weights = _gauss_legendre(order)
    if d % 2:
        t = np.asarray(nodes)
        w = np.asarray(weights) * ((1 - t) * (1 + t)) ** ((d - 3) // 2)
    else:
        theta = np.pi * (np.asarray(nodes) + 1) / 2
        t = np.cos(theta)
        w = np.pi / 2 * np.asarray(weights) * np.sin(theta) ** (d - 2)
    values = _kernel_values(function, t)
    area = float(surface_area(d - 1))
    eigenvalue = area * np.sum(w * values * _ratio_values(n, d, t))
    return eigenvalue, area * float(np.sum(w * np.abs(values)))


#: Largest number of nodes of the adaptive quadrature.
_MAX_QUAD_ORDER = 8192
#: Rounding floor of the quadrature, relative to ``|S^(d-2)| ∫ |f| w``.
_ROUNDING = 1e-15
#: An eigenvalue below this multiple of its error estimate is flagged.
_SMALL_FACTOR = 100.0


def _quad_eigenvalue(
    function: Callable[..., Any], n: int, d: int, order: int | None
) -> tuple[Any, float]:
    """``λ_n`` by quadrature and its absolute error estimate (adaptive if no order)."""
    if order is not None:
        value, scale = _quad_rule(function, n, d, order)
        return value, _ROUNDING * scale
    order = max(64, n + 32)
    previous, _ = _quad_rule(function, n, d, order)
    last_difference = math.inf
    while True:
        order *= 2
        current, scale = _quad_rule(function, n, d, order)
        difference = float(abs(current - previous))
        error = max(difference, _ROUNDING * scale)
        if not np.isfinite(scale) or difference <= 1e-14 * scale:
            return current, error
        if difference <= 1e-10 * scale and difference > last_difference / 4:
            return current, error  # stalled at the rounding level of the kernel
        last_difference = difference
        if order >= _MAX_QUAD_ORDER:
            warnings.warn(
                f"the Funk-Hecke quadrature did not converge with {order} nodes (last "
                f"change {difference:.2e}, relative to |S^(d-2)|∫|f|w = {scale:.2e}); "
                "the kernel may be too peaked or not smooth: try method='exact'",
                PrecisionWarning,
                stacklevel=4,
            )
            return current, error
        previous = current


def _auto_exact(expr: Expr, var: Symbol, d: int) -> bool:
    """``method='auto'``: exact for polynomials and parametric kernels.

    For odd ``d`` (polynomial weight) also for the kernels that
    :func:`~polyharmonics.zonal.funk_hecke` integrates exactly (piecewise polynomials,
    powers and exponentials of linear functions).
    """
    if expr.free_symbols - {var}:
        return True
    if expr.has(sympy.Float):
        return False
    if expr.is_polynomial(var):
        return True
    return bool(d % 2) and _try_exact(expr, var)


@overload
def funk_hecke_d(
    f: Expr,
    n: SupportsIndex,
    d: SupportsIndex,
    /,
    *,
    method: Literal["exact"],
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> Expr: ...
@overload
def funk_hecke_d(
    f: Callable[..., Any] | Expr,
    n: SupportsIndex,
    d: SupportsIndex,
    /,
    *,
    method: Literal["quad"],
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> float | complex: ...
@overload
def funk_hecke_d(
    f: Any,
    n: SupportsIndex,
    d: SupportsIndex,
    /,
    *,
    method: FunkHeckeMethod = ...,
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> Any: ...
def funk_hecke_d(
    f: Any,
    n: SupportsIndex,
    d: SupportsIndex,
    /,
    *,
    method: FunkHeckeMethod = "auto",
    quad_order: int | None = None,
    var: Symbol | None = None,
) -> Any:
    """
    Funk-Hecke eigenvalue of a zonal kernel on ``S^(d-1)``.

    ``λ_n = |S^(d-2)| ∫_{-1}^{1} f(t) C_n^λ(t) / C_n^λ(1) (1-t²)^((d-3)/2) dt`` with
    ``λ = (d-2)/2`` (``T_n`` instead of the Gegenbauer ratio for ``d = 2``), so that
    ``∫_{S^(d-1)} f(ξ·η) Y(η) dσ(η) = λ_n Y(ξ)`` for every ``Y`` in ``H_n(S^(d-1))``
    (surface measure, no ``1/|S^(d-1)|`` factor). For ``d = 3`` it is
    :func:`~polyharmonics.zonal.funk_hecke`, ``2π ∫ f P_n``.

    Args:
        f: Positional-only. The kernel as a function of ``t = ξ·η``: a sympy expression
            (in :data:`polyharmonics.symbols.x`, in its only free symbol or in ``var``),
            a number, or a callable ``f(t)`` (called with a numpy array of nodes if it
            accepts one, otherwise point by point).
        n (int): Positional-only. The degree (>= 0).
        d (int): Positional-only. The ambient dimension (>= 2).
        method (str): Keyword-only. ``"exact"`` (polynomials by their exact moments
            ``∫ t^k (1-t²)^μ dt``, other expressions with sympy ``integrate``; a
            callable is called with a sympy symbol), ``"quad"`` (Gauss-Legendre, in
            ``t`` for odd ``d`` and in ``θ`` for even ``d``) or ``"auto"`` (default:
            exact for polynomials, for kernels with free parameters and, for odd ``d``,
            for the kernels that :func:`~polyharmonics.zonal.funk_hecke` integrates
            exactly; the quadrature otherwise, or when sympy fails).
        quad_order (int, None): Keyword-only. Number of quadrature nodes. If None, it
            starts at ``max(64, n + 32)`` and doubles until two results agree to about
            ``1e-14`` of ``|S^(d-2)| ∫ |f| (1-t²)^((d-3)/2) dt`` (at most 8192 nodes; a
            :class:`~polyharmonics.warnings.PrecisionWarning` is issued otherwise).
        var (Symbol, None): Keyword-only. The integration variable of a sympy ``f``.

    Returns:
        A sympy expression (exact) or a ``float`` (``complex`` for a complex kernel).

    Examples:
        >>> from polyharmonics.symbols import x
        >>> [funk_hecke_d(x**2, n, 4) for n in range(3)]
        [pi**2/2, 0, pi**2/6]
        >>> funk_hecke_d(x**2, 2, 3)  # = funk_hecke(x**2, 2)
        8*pi/15

        ``e^{κt}`` has ``λ_n = (2π)^(d/2) κ^(1-d/2) I_{n+d/2-1}(κ)``; in ``d = 4``,
        ``4π² I_{n+1}(κ)/κ``:

        >>> import numpy as np
        >>> round(funk_hecke_d(np.exp, 1, 4), 12)  # 4π² I_2(1)
        5.359103195882
    """
    n = as_degree(n)
    d = _check_d(d, 2)
    method = _check_method(method)
    order = _check_quad_order(quad_order)
    expr, function, symbol = _as_kernel(f, var)
    if method == "exact" and expr is None:
        assert function is not None
        candidate = function(symbol)
        if not isinstance(candidate, Basic):
            raise TypeError(
                "method='exact' needs f to be a sympy expression (or a callable that "
                "returns one when called with a sympy symbol)"
            )
        expr, function = sympify(candidate), None
    if expr is not None and (
        method == "exact" or (method == "auto" and _auto_exact(expr, symbol, d))
    ):
        value = _exact_eigenvalue(expr, symbol, n, d)
        if value is not None:
            return value
        if method == "exact" or expr.free_symbols - {symbol}:
            raise ValueError(
                f"sympy could not integrate the Funk-Hecke integral of degree {n} in "
                f"d = {d} exactly; use method='quad' (or 'auto') for a numeric value"
            )
    numeric, error = _quad_eigenvalue(
        _numeric_callable(expr, function, symbol), n, d, order
    )
    value = complex(numeric) if np.iscomplexobj(numeric) else float(numeric)
    if abs(value) < _SMALL_FACTOR * error:
        warnings.warn(
            f"the Funk-Hecke eigenvalue of degree {n} ({value:.3e}) is not well above "
            f"the estimated quadrature error {error:.1e}: it may have few or no correct "
            "digits, although its absolute error is small",
            PrecisionWarning,
            stacklevel=2,
        )
    return value


#: Alias of :func:`surface_area`.
sphere_area = surface_area
