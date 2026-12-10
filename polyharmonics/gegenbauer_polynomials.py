"""Gegenbauer (ultraspherical) polynomials ``C_n^λ``.

* :func:`gegenbauer`: the Gegenbauer polynomial ``C_n^λ(x)``, symbolic (exact for
  rational λ, symbolic λ allowed) or numeric (stable three-term recurrence).
* :func:`gegenbauer_norm_squared`: ``h_n = ∫ (1-x^2)^(λ-1/2) C_n^λ(x)^2 dx`` over
  ``[-1, 1]``.
* :func:`gegenbauer_roots`: Gauss-Gegenbauer nodes and weights.

Conventions (DLMF 18.3): generating function
``(1 - 2xt + t^2)^(-λ) = Σ C_n^λ(x) t^n``, so ``C_n^λ(1) = (2λ)_n / n!``. Special cases:
``C_n^(1/2) = P_n`` (Legendre), ``C_n^1 = U_n`` (Chebyshev of the second kind) and
``C_n^((d-2)/2)`` is the zonal polynomial of the sphere ``S^(d-1)``. The coefficients are
polynomials in λ, so ``C_0^0 = 1`` and ``C_n^0 = 0`` for ``n >= 1`` (as in sympy and
scipy); the orthonormal polynomials do have a limit at ``λ = 0``, the orthonormal
Chebyshev polynomials ``1/sqrt(π)`` and ``sqrt(2/π) T_n``.

The Gegenbauer polynomials are Jacobi polynomials with ``α = β = λ - 1/2``:
``C_n^λ = (2λ)_n / (λ+1/2)_n P_n^(λ-1/2, λ-1/2)``. Their orthonormal polynomials
``C_n^λ / sqrt(h_n)`` are the orthonormal Jacobi ones times the sign of ``(2λ)_n``:
equal for ``λ > 0`` (and at the limit ``λ = 0``), opposite for ``-1/2 < λ < 0`` and
``n >= 1``.
"""

from __future__ import annotations

import math
from typing import SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, Integer, Rational, cos, factorial, gamma, pi, sqrt

from ._validation import as_degree, as_int, as_points
from .conventions import check_polar
from .jacobi_polynomials import (
    _HUGE_PARAMETER,
    Parameter,
    PolyNorm,
    _assemble,
    _check_orthonormal_range,
    _rising,
    _scale,
    as_parameter,
    check_poly_normalization,
    evaluate_scaled,
    float_parameter,
    gauss_jacobi,
    jacobi_orthonormal_scaled,
    mp_polyval_scaled,
    parameter_values,
    rising_sign,
    scaled_recurrence,
    to_float,
    with_parity,
)
from .symbols import th, x

__all__ = [
    "gegenbauer",
    "gegenbauer_norm_squared",
    "gegenbauer_roots",
    "gegenbauer_weight",
]

_HALF = Rational(1, 2)


def _gegenbauer_coefficients(n: int, lam: Expr) -> list[Expr]:
    """Monomial coefficients of ``C_n^λ(x)`` (lowest degree first).

    From the explicit sum (DLMF 18.5.10)
    ``C_n^λ(x) = Σ_k (-1)^k (λ)_{n-k} / (k! (n-2k)!) (2x)^(n-2k)``, valid for every λ.
    """
    coefficients: list[Expr] = [Integer(0)] * (n + 1)
    for k in range(n // 2 + 1):
        coefficients[n - 2 * k] = (
            (-1) ** k
            * _rising(lam, n - k)
            * Integer(2) ** (n - 2 * k)
            / (factorial(k) * factorial(n - 2 * k))
        )
    return coefficients


def _gegenbauer_u_coefficients(n: int, lam: Expr) -> list:
    """Coefficients of ``C_n^λ`` in powers of ``u = 2x`` (lowest degree first).

    ``(-1)^k (λ)_{n-k} / (k! (n-2k)!)`` for ``u^(n-2k)`` (DLMF 18.5.10): exact
    ``Fraction`` for rational λ (exact zeros included), mpmath numbers at the working
    precision otherwise.
    """
    (lv,), one = parameter_values(lam)
    rising = [one]  # rising[j] = (λ)_j
    for j in range(n):
        rising.append(rising[-1] * (lv + j))
    coefficients = [one * 0] * (n + 1)
    for k in range(n // 2 + 1):
        coefficients[n - 2 * k] = (
            (-1) ** k * rising[n - k] / (math.factorial(k) * math.factorial(n - 2 * k))
        )
    return coefficients


def gegenbauer_exp(n: int, lam: Expr) -> Expr:
    """Symbolic ``C_n^λ(x)`` from its explicit expression as a finite sum."""
    return _assemble(_gegenbauer_coefficients(n, lam))


def _chebyshev_t(n: int) -> Expr:
    """``T_n(x)`` as the limit ``n/2 lim_{λ→0} C_n^λ / λ`` of the explicit sum."""
    if n == 0:
        return Integer(1)
    coefficients: list[Expr] = [Integer(0)] * (n + 1)
    for k in range(n // 2 + 1):
        coefficients[n - 2 * k] = (
            Rational(n, 2)
            * (-1) ** k
            * factorial(n - k - 1)
            * Integer(2) ** (n - 2 * k)
            / (factorial(k) * factorial(n - 2 * k))
        )
    return _assemble(coefficients)


def _gegenbauer_norm_squared(n: int, lam: Expr) -> Expr:
    """Exact ``h_n`` of the Gegenbauer polynomials (DLMF 18.3, table 18.3.1)."""
    if lam == 0:
        return pi if n == 0 else Integer(0)
    if n == 0:
        return sqrt(pi) * gamma(lam + _HALF) / gamma(lam + 1)
    return (
        pi
        * Integer(2) ** (1 - 2 * lam)
        * gamma(n + 2 * lam)
        / ((n + lam) * factorial(n) * gamma(lam) ** 2)
    )


@overload
def gegenbauer(
    n: SupportsIndex,
    alpha: Parameter,
    /,
    *,
    at: None = ...,
    polar: bool = ...,
    normalization: PolyNorm = ...,
) -> Expr: ...
@overload
def gegenbauer(
    n: SupportsIndex,
    alpha: Parameter,
    /,
    *,
    at: float,
    polar: bool = ...,
    normalization: PolyNorm = ...,
) -> float: ...
@overload
def gegenbauer(
    n: SupportsIndex,
    alpha: Parameter,
    /,
    *,
    at: ArrayLike,
    polar: bool = ...,
    normalization: PolyNorm = ...,
) -> float | NDArray[np.float64]: ...
def gegenbauer(
    n: SupportsIndex,
    alpha: Parameter,
    /,
    *,
    at: ArrayLike | None = None,
    polar: bool = False,
    normalization: PolyNorm = "standard",
) -> Expr | float | NDArray[np.float64]:
    """
    Gegenbauer (ultraspherical) polynomial ``C_n^α(x)``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        alpha: Positional-only. The parameter α (λ in DLMF): a number (exact for ints,
            ``Rational``, ``Fraction`` and strings such as ``"1/3"``; a float is read as
            its shortest decimal representation, ``0.1`` is ``1/10``) or a sympy
            expression (symbolic parameter, only without ``at``).
        at (float, array-like, None): Keyword-only. The point(s) where the polynomial
            is evaluated (θ in radians if ``polar``). If None (default) the symbolic
            expression is returned.
        polar (bool): Keyword-only. If True, use ``x = cos θ``: the expression is in
            ``θ`` and ``at`` holds angles.
        normalization (str): Keyword-only. ``"standard"`` (default, DLMF 18.3:
            ``C_n^α(1) = (2α)_n / n!``) or ``"orthonormal"`` (``C_n^α / sqrt(h_n)``,
            unit norm with respect to the weight ``(1-x^2)^(α-1/2)`` on ``[-1, 1]``;
            needs ``α > -1/2``, and at ``α = 0`` it is the limit from ``α > 0``, the
            orthonormal Chebyshev polynomial ``sqrt(2/π) T_n``). For
            ``-1/2 < α < 0`` and ``n >= 1`` its leading coefficient is negative, like
            that of ``C_n^α``.

    Returns:
        A sympy expression in ``x`` (or ``θ``) if ``at`` is None, a ``float`` if ``at``
        is a number, or a float ``numpy.ndarray`` with the shape of ``at``.

    The symbolic polynomial comes from the explicit sum (DLMF 18.5.10), valid for every
    α (``C_n^0 = 0`` for ``n >= 1``). Numeric values come from the three-term recurrence
    ``n C_n = 2(n+α-1) x C_{n-1} - (n+2α-2) C_{n-2}`` in floating point with an
    extended exponent range, so they only overflow when the true value does. For
    ``α > -1/2`` it runs on the differences ``C_k - C_{k-1}`` (and uses the parity
    ``C_n(-x) = (-1)^n C_n(x)``), starting from ``C_1 = 2αx``, which keeps it accurate
    to a few ulps also near ``x = ±1``, for large degrees and for small α. For
    ``α <= -1/2`` (not orthogonal) the plain recurrence is used: its error is small
    compared to the largest values of the polynomial in ``[-1, 1]``, not necessarily
    where the polynomial is tiny. Parameters larger than ``1e100`` use the explicit sum
    in mpmath. At ``x = ±inf`` the result is the limit of the polynomial. The
    orthonormal values are the orthonormal Jacobi polynomials
    ``P_n^(α-1/2, α-1/2) / sqrt(h_n)`` times the sign of ``(2α)_n``.

    Examples:
        >>> gegenbauer(2, 1)
        4*x**2 - 1
        >>> gegenbauer(3, "1/2")
        5*x**3/2 - 3*x/2
        >>> gegenbauer(2, 0.5, at=0.5)
        -0.125
        >>> gegenbauer(1, 0, normalization="orthonormal")
        sqrt(2)*x/sqrt(pi)
        >>> gegenbauer(2, 1, polar=True)
        4*cos(θ)**2 - 1
        >>> from sympy import Symbol
        >>> gegenbauer(2, Symbol("a"))
        -a + x**2*(2*a**2 + 2*a)
    """
    n = as_degree(n)
    lam = as_parameter(alpha, "alpha")
    polar = check_polar(polar)
    normalization = check_poly_normalization(normalization)
    orthonormal = normalization == "orthonormal"
    if orthonormal:
        _check_orthonormal_range(lam, -_HALF, "alpha")
    if at is None:
        if orthonormal and lam == 0:
            factor = 1 / sqrt(pi) if n == 0 else sqrt(2) / sqrt(pi)
            pol = _scale(_chebyshev_t(n), factor)
        else:
            pol = gegenbauer_exp(n, lam)
            if orthonormal:
                pol = _scale(pol, 1 / sqrt(_gegenbauer_norm_squared(n, lam)))
        return pol.subs(x, cos(th)) if polar else pol
    lf = float_parameter(lam, "alpha")
    points, is_scalar = as_points(at, "at")
    xv = np.asarray(points, dtype=float)
    if polar:
        xv = np.cos(xv)
    if orthonormal:
        mant, exp = jacobi_orthonormal_scaled(n, lam - _HALF, lam - _HALF, xv)
        if n >= 1 and lam < 0:  # sign((2α)_n / (α+1/2)_n) for -1/2 < α < 0
            mant = -mant
        values = to_float(mant, exp)
    else:
        values = to_float(*_gegenbauer_standard_scaled(n, lam, lf, xv))
    return float(values) if is_scalar else values


def _gegenbauer_standard_scaled(
    n: int, lam: Expr, lf: float, xv: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Standard ``C_n^λ(x)`` as ``mantissa * 2**exponent`` (``lf = float(λ)``)."""

    def build() -> list:
        return _gegenbauer_u_coefficients(n, lam)

    leading = (rising_sign(lam, n), n)  # leading coefficient (λ)_n / n! in powers of 2x
    if abs(lf) > _HUGE_PARAMETER:
        return evaluate_scaled(
            xv, lambda points: mp_polyval_scaled(build, points, 0.0, 2.0), build, leading
        )

    # A_k = 2(k+α-1), B_k = 0, C_k = k+2α-2, D_k = k, E_k = A_k - C_k - D_k = 0. The
    # integer parts are added last: C_2 = 2α keeps its relative accuracy for small α.
    def coefficients(k: int) -> tuple[float, float, float, float, float]:
        return 2 * ((k - 1) + lf), 0.0, (k - 2) + 2 * lf, k, 0.0

    def first(points: np.ndarray) -> np.ndarray:
        return 2 * lf * points  # C_1 = 2αx, without the cancellation of 1 + (2αx - 1)

    difference = bool(lam > -_HALF)

    def run(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return scaled_recurrence(n, points, (0.5, 1), coefficients, difference, first)

    def finite(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return with_parity(points, run, run, (-1) ** n)

    return evaluate_scaled(xv, finite, build, leading)


@overload
def gegenbauer_weight(alpha: Parameter, /, *, at: None = ...) -> Expr: ...
@overload
def gegenbauer_weight(alpha: Parameter, /, *, at: float) -> float: ...
@overload
def gegenbauer_weight(
    alpha: Parameter, /, *, at: ArrayLike
) -> float | NDArray[np.float64]: ...
def gegenbauer_weight(
    alpha: Parameter, /, *, at: ArrayLike | None = None
) -> Expr | float | NDArray[np.float64]:
    """
    Weight ``(1-x^2)^(α-1/2)`` of the Gegenbauer polynomials on ``[-1, 1]``.

    Args:
        alpha: Positional-only. The parameter (as in :func:`gegenbauer`).
        at (float, array-like, None): Keyword-only. The point(s) in ``[-1, 1]`` where
            the weight is evaluated. If None (default) the symbolic expression is
            returned.

    Examples:
        >>> gegenbauer_weight(1)
        sqrt(1 - x**2)
        >>> gegenbauer_weight("1/2")
        1
        >>> gegenbauer_weight(0, at=0.6)
        1.25
    """
    lam = as_parameter(alpha, "alpha")
    if at is None:
        return (1 - x**2) ** (lam - _HALF)
    lf = float_parameter(lam, "alpha")
    points, is_scalar = as_points(at, "at")
    xv = np.asarray(points, dtype=float)
    if np.any(np.abs(xv) > 1):
        raise ValueError("the points in at must lie in [-1, 1]")
    with np.errstate(divide="ignore"):
        values = np.power((1 - xv) * (1 + xv), lf - 0.5)
    return float(values) if is_scalar else values


def gegenbauer_norm_squared(n: SupportsIndex, alpha: Parameter, /) -> Expr:
    """
    Squared norm ``h_n = ∫_{-1}^{1} (1-x^2)^(α-1/2) C_n^α(x)^2 dx`` (exact).

    Valid for ``α > -1/2`` (checked when α is a number). At ``α = 0`` it is ``π`` for
    ``n = 0`` and ``0`` otherwise, since ``C_n^0 = 0`` for ``n >= 1``.

    Examples:
        >>> gegenbauer_norm_squared(3, "1/2")
        2/7
        >>> gegenbauer_norm_squared(2, 1)
        pi/2
    """
    n = as_degree(n)
    lam = as_parameter(alpha, "alpha")
    _check_orthonormal_range(lam, -_HALF, "alpha")
    return _gegenbauer_norm_squared(n, lam)


def gegenbauer_roots(
    n: SupportsIndex, alpha: Parameter, /
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """
    Gauss-Gegenbauer quadrature: the ``n`` zeros of ``C_n^α`` and their weights.

    ``Σ w_i f(x_i)`` approximates ``∫_{-1}^{1} (1-x^2)^(α-1/2) f(x) dx`` and is exact
    for polynomials of degree ``<= 2n-1`` (Golub-Welsch, see
    :func:`~polyharmonics.jacobi_polynomials.jacobi_roots`). Needs ``α > -1/2`` and
    ``n >= 1``; ``α = 0`` gives the Gauss-Chebyshev rule.

    Returns:
        ``(nodes, weights)``: two float arrays of length ``n``, nodes increasing.

    Examples:
        >>> nodes, weights = gegenbauer_roots(2, 1)
        >>> nodes
        array([-0.5,  0.5])
        >>> weights
        array([0.78539816, 0.78539816])
    """
    n = as_int(n, "n")
    if n < 1:
        raise ValueError(f"n must be greater than or equal to 1, got {n}")
    lam = as_parameter(alpha, "alpha")
    _check_orthonormal_range(lam, -_HALF, "alpha")
    lf = float_parameter(lam, "alpha")
    return gauss_jacobi(n, lf - 0.5, lf - 0.5)
