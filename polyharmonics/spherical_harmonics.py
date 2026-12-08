"""Complex spherical harmonics ``Y_n^m``."""

from __future__ import annotations

from typing import SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, I, Integer, Rational, exp, factorial, pi

from . import _numeric
from ._validation import as_degree, as_int, as_points
from .associated_legendre_functions import associated_legendre
from .symbols import phi as PHI

__all__ = ["spherical_harmonic"]


@overload
def spherical_harmonic(
    n: SupportsIndex, m: SupportsIndex, th: None = ..., phi: None = ...
) -> Expr: ...
@overload
def spherical_harmonic(
    n: SupportsIndex, m: SupportsIndex, th: float, phi: float
) -> complex: ...
@overload
def spherical_harmonic(
    n: SupportsIndex, m: SupportsIndex, th: ArrayLike, phi: ArrayLike
) -> complex | NDArray[np.complex128]: ...
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
) -> Expr | complex | NDArray[np.complex128]:
    """
    Orthonormal complex spherical harmonic ``Y_n^m(θ, φ)``.

    ``Y_n^m(θ, φ) = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m(cos θ) e^{imφ}``, where
    ``P_n^m`` is the associated Legendre function of this package (**without** the
    Condon-Shortley phase, so ``Y_n^m`` differs from ``scipy.special.sph_harm_y`` by
    ``(-1)^m`` for every m). The functions are orthonormal on the unit sphere and satisfy
    ``Y_n^{-m} = (-1)^m conj(Y_n^m)``.

    Args:
        n (int): The degree. An integer greater than or equal to 0.
        m (int): The order. Any integer; ``Y_n^m = 0`` when ``|m| > n``.
        th (float, array-like, None): The polar angle θ (colatitude) in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians.
            ``th`` and ``phi`` must both be given (and broadcastable against each
            other) or both be None, in which case the symbolic expression is returned.

    Returns:
        A sympy expression in ``θ`` and ``φ`` if no angles are given, a ``complex`` if
        both angles are numbers, or a complex ``numpy.ndarray`` with the broadcast shape
        of the angles.

    Examples:
        >>> spherical_harmonic(0, 0)
        1/(2*sqrt(pi))
        >>> spherical_harmonic(1, 0)
        sqrt(3)*cos(θ)/(2*sqrt(pi))
        >>> spherical_harmonic(0, 0, th=0, phi=0)
        (0.28209479177387814+0j)
    """
    n = as_degree(n)
    m = as_int(m, "m")
    if (th is None) != (phi is None):
        raise ValueError("th and phi must both be provided or both be None")

    if th is None:
        if abs(m) > n:
            return Integer(0)
        return (
            (
                ((2 * n + 1) / (4 * pi) * factorial(n - m) / factorial(n + m))
                ** Rational(1, 2)
            )
            * associated_legendre(n, m, polar=True)
            * exp(I * m * PHI)
        )

    th_values, th_scalar = as_points(th, "th")
    phi_values, phi_scalar = as_points(phi, "phi")
    try:
        values = _numeric.spherical_harmonic_y(n, m, th_values, phi_values)
    except ValueError:
        raise ValueError(
            f"th and phi must have broadcastable shapes, got {np.shape(th_values)} "
            f"and {np.shape(phi_values)}"
        ) from None
    return complex(values) if th_scalar and phi_scalar else values
