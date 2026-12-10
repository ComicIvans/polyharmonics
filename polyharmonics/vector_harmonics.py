"""Vector spherical harmonics ``Y_n^m``, ``Ψ_n^m`` and ``Φ_n^m`` (and Hill's ``V``, ``W``).

Definitions
    With the scalar harmonics ``Y_n^m`` of :func:`~polyharmonics.spherical_harmonic`
    (orthonormal, **without** the Condon-Shortley phase), the vector spherical harmonics
    are the tangent and normal vector fields on the unit sphere

    * ``Y_n^m = Y_n^m r̂`` (radial),
    * ``Ψ_n^m = r ∇Y_n^m = ∂Y/∂θ e_θ + (1/sin θ) ∂Y/∂φ e_φ`` (gradient, tangential),
    * ``Φ_n^m = r̂ × Ψ_n^m = -(1/sin θ) ∂Y/∂φ e_θ + ∂Y/∂θ e_φ`` (toroidal, tangential),

    where ``(r̂, e_θ, e_φ)`` is the local orthonormal frame of spherical coordinates. They
    are the fields of Barrera, Estévez and Giraldo, *Eur. J. Phys.* 6 (1985) 287, with
    ``Ψ = r ∇Y`` and ``Φ = r × ∇Y``. Barrera et al. build them from the Condon-Shortley
    harmonics, so the fields of this module are ``(-1)^m`` times theirs; pass
    ``csphase=True`` to get theirs exactly.

Orthogonality
    On the unit sphere, with ``⟨F, G⟩ = ∫ F · conj(G) dΩ``,

    ``⟨Y_n^m, Y_n'^m'⟩ = δ_nn' δ_mm'``,
    ``⟨Ψ_n^m, Ψ_n'^m'⟩ = ⟨Φ_n^m, Φ_n'^m'⟩ = n(n+1) δ_nn' δ_mm'``,

    and every cross product (``Y``-``Ψ``, ``Y``-``Φ``, ``Ψ``-``Φ``) integrates to 0 (the
    radial field is orthogonal to the tangential ones at every point; ``Ψ · conj(Φ)``
    is not zero pointwise but integrates to zero). With ``normalization="unit"``, ``Ψ``
    and ``Φ`` are divided by ``sqrt(n(n+1))`` so that the three families together are
    orthonormal (and ``Ψ_0^0 = Φ_0^0 = 0``). The same holds for the real fields built
    from the real harmonics ``S_n^m`` (``real=True``). The symmetry
    ``Y_n^{-m} = (-1)^m conj(Y_n^m)`` carries over to ``Ψ`` and ``Φ``.

Surface operators
    For a tangent field ``F = F_θ e_θ + F_φ e_φ``, :func:`surface_divergence` is
    ``∇_S · F = (1/sin θ) [∂(sin θ F_θ)/∂θ + ∂F_φ/∂φ]`` and :func:`surface_curl` is the
    radial component ``r̂ · (∇_S × F) = (1/sin θ) [∂(sin θ F_φ)/∂θ - ∂F_θ/∂φ]``. They give
    ``∇_S · Ψ_n^m = r̂ · (∇_S × Φ_n^m) = -n(n+1) Y_n^m`` and
    ``∇_S · Φ_n^m = r̂ · (∇_S × Ψ_n^m) = 0``.

Hill's harmonics
    ``kind="V"`` and ``kind="W"`` are the unit-norm combinations of Hill (*Am. J.
    Phys.* 22 (1954) 211), defined here by the formulas

    ``V_n^m = [-(n+1) Y_n^m r̂ + Ψ_n^m] / sqrt((n+1)(2n+1))``,
    ``W_n^m = [n Y_n^m r̂ + Ψ_n^m] / sqrt(n(2n+1))``  (``W_0^0 = 0``),

    for which ``∇(r^n Y_n^m) = sqrt(n(2n+1)) r^{n-1} W_n^m`` and
    ``∇(r^{-n-1} Y_n^m) = sqrt((n+1)(2n+1)) r^{-n-2} V_n^m`` (the gradients of the
    interior and exterior solid harmonics). The third field of Hill's set is ``Φ`` with
    ``normalization="unit"`` (up to a constant phase factor that varies between
    references). Jackson's ``X_lm = L Y_lm / sqrt(l(l+1))`` with ``L = -i r × ∇`` is
    ``-i Φ_l^m`` with ``normalization="unit"`` and ``csphase=True``.

Numerics
    Numeric values never divide by ``sin θ``: the tangential components come from
    :func:`~polyharmonics.surface_gradient`, so the fields are exact and finite at the
    poles, and in Cartesian components they do not depend on ``φ`` there (as a
    single-valued vector field must not).
"""

from __future__ import annotations

from typing import Any, Literal, Sequence, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, Integer, Matrix, Rational, cos, diff, sin, sqrt, sympify

from ._validation import as_degree, as_int, as_points
from .conventions import check_csphase, check_real
from .spherical_harmonics import (
    _check_broadcast,
    _numeric_gradient,
    _numeric_values,
    _resolve_theta,
    _symbolic,
)
from .symbols import phi as PHI
from .symbols import th as TH

__all__ = [
    "VectorKind",
    "VectorNorm",
    "VectorBasis",
    "vector_spherical_harmonic",
    "vector_harmonic_squared_norm",
    "surface_divergence",
    "surface_curl",
]

#: The vector harmonic families: radial ``Y``, gradient ``Psi``, toroidal ``Phi`` and
#: Hill's unit-norm ``V`` and ``W``.
VectorKind = Literal["Y", "Psi", "Phi", "V", "W"]
#: ``"orthonormal"``: built from orthonormal ``Y`` (``Ψ``, ``Φ`` of norm² ``n(n+1)``);
#: ``"unit"``: every field of unit norm.
VectorNorm = Literal["orthonormal", "unit"]
#: Components along ``(r̂, e_θ, e_φ)`` or along ``(x̂, ŷ, ẑ)``.
VectorBasis = Literal["spherical", "cartesian"]

_KINDS: tuple[str, ...] = ("Y", "Psi", "Phi", "V", "W")
_NORMS: tuple[str, ...] = ("orthonormal", "unit")
_BASES: tuple[str, ...] = ("spherical", "cartesian")


def _check_choice(value: object, allowed: tuple[str, ...], name: str) -> str:
    if not isinstance(value, str) or value not in allowed:
        raise ValueError(
            f"{name} must be one of {', '.join(map(repr, allowed))}, got {value!r}"
        )
    return value


def _coefficients(n: int, kind: str, normalization: str) -> tuple[Expr, Expr, bool]:
    """``(radial, tangential, toroidal)``: the field is ``a Y r̂ + b Ψ`` (or ``b Φ``).

    Returns exact sympy constants ``a``, ``b`` and whether the tangential part is ``Φ``.
    """
    zero, one = Integer(0), Integer(1)
    if kind == "Y":
        return one, zero, False
    if kind in ("Psi", "Phi"):
        if normalization == "unit" and n > 0:
            return zero, 1 / sqrt(Integer(n * (n + 1))), kind == "Phi"
        return zero, one, kind == "Phi"
    if kind == "V":
        return (
            -sqrt(Rational(n + 1, 2 * n + 1)),
            1 / sqrt(Integer((n + 1) * (2 * n + 1))),
            False,
        )
    # W
    if n == 0:
        return zero, zero, False
    return sqrt(Rational(n, 2 * n + 1)), 1 / sqrt(Integer(n * (2 * n + 1))), False


def _symbolic_field(
    n: int, m: int, kind: str, basis: str, normalization: str, real: bool, csphase: bool
) -> Matrix:
    a, b, toroidal = _coefficients(n, kind, normalization)
    y = _symbolic(n, m, csphase, "orthonormal", real)
    g_theta = diff(y, TH)
    g_phi = diff(y, PHI) / sin(TH)
    if toroidal:
        g_theta, g_phi = -g_phi, g_theta
    f_r, f_t, f_p = a * y, b * g_theta, b * g_phi
    if basis == "spherical":
        return Matrix([f_r, f_t, f_p])
    st, ct, sp, cp = sin(TH), cos(TH), sin(PHI), cos(PHI)
    return Matrix(
        [
            f_r * st * cp + f_t * ct * cp - f_p * sp,
            f_r * st * sp + f_t * ct * sp + f_p * cp,
            f_r * ct - f_t * st,
        ]
    )


def _numeric_field(
    n: int,
    m: int,
    th: float | np.ndarray,
    phi: float | np.ndarray,
    kind: str,
    basis: str,
    normalization: str,
    real: bool,
    csphase: bool,
) -> np.ndarray:
    th_arr, phi_arr = np.broadcast_arrays(
        np.asarray(th, dtype=float), np.asarray(phi, dtype=float)
    )
    a_exact, b_exact, toroidal = _coefficients(n, kind, normalization)
    a, b = float(a_exact), float(b_exact)
    dtype = float if real else complex
    zeros = np.zeros(th_arr.shape, dtype=dtype)
    f_r = zeros
    f_t = f_p = zeros
    if a != 0.0:
        f_r = a * _numeric_values(n, m, th_arr, phi_arr, csphase, "orthonormal", real)
    if b != 0.0:
        g_theta, g_phi = _numeric_gradient(
            n, m, th_arr, phi_arr, csphase, "orthonormal", real
        )
        if toroidal:
            g_theta, g_phi = -g_phi, g_theta
        f_t, f_p = b * g_theta, b * g_phi
    if basis == "spherical":
        return np.stack([f_r, f_t, f_p]).astype(dtype, copy=False)
    st, ct, sp, cp = np.sin(th_arr), np.cos(th_arr), np.sin(phi_arr), np.cos(phi_arr)
    return np.stack(
        [
            f_r * st * cp + f_t * ct * cp - f_p * sp,
            f_r * st * sp + f_t * ct * sp + f_p * cp,
            f_r * ct - f_t * st,
        ]
    ).astype(dtype, copy=False)


@overload
def vector_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    kind: VectorKind,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    basis: VectorBasis = ...,
    normalization: VectorNorm = ...,
    real: bool = ...,
    csphase: bool = ...,
) -> Matrix: ...
@overload
def vector_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    kind: VectorKind,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    basis: VectorBasis = ...,
    normalization: VectorNorm = ...,
    real: bool = ...,
    csphase: bool = ...,
) -> NDArray[Any]: ...
@overload
def vector_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    kind: VectorKind,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    basis: VectorBasis = ...,
    normalization: VectorNorm = ...,
    real: bool = ...,
    csphase: bool = ...,
) -> NDArray[Any]: ...
def vector_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    kind: VectorKind,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    basis: VectorBasis = "spherical",
    normalization: VectorNorm = "orthonormal",
    real: bool = False,
    csphase: bool = False,
) -> Any:
    """
    Vector spherical harmonic ``Y_n^m r̂``, ``Ψ_n^m = r ∇Y_n^m`` or ``Φ_n^m = r̂ × Ψ_n^m``.

    See the module documentation (:mod:`polyharmonics.vector_harmonics`) for the
    definitions, the orthogonality relations and the relation to the conventions of
    Barrera et al. (1985), Hill (1954) and Jackson.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer (zero field if ``|m| > n``).
        kind (str): Required. ``"Y"`` (radial ``Y_n^m r̂``), ``"Psi"`` (gradient
            ``r ∇Y_n^m``), ``"Phi"`` (toroidal ``r̂ × r ∇Y_n^m``) or Hill's unit-norm
            ``"V"`` and ``"W"``. It comes right after the order, so the angles go after
            it: ``vector_spherical_harmonic(n, m, "Psi", th, phi)``.
        th (float, array-like, None): The polar angle θ (colatitude) in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians. ``th`` and
            ``phi`` must both be given (and broadcastable) or both be None, in which
            case the symbolic field is returned.
        theta (float, array-like, None): Keyword-only alias of ``th``. Passing both
            ``th`` and ``theta`` raises ``TypeError``.
        basis (str): Keyword-only. ``"spherical"`` (default): components along
            ``(r̂, e_θ, e_φ)``; ``"cartesian"``: components along ``(x̂, ŷ, ẑ)``.
        normalization (str): Keyword-only. ``"orthonormal"`` (default): built from the
            orthonormal ``Y_n^m``, so ``Ψ`` and ``Φ`` have squared norm ``n(n+1)`` (the
            convention of Barrera et al.); ``"unit"``: ``Ψ`` and ``Φ`` divided by
            ``sqrt(n(n+1))`` (zero for ``n = 0``). ``Y``, ``V`` and ``W`` always have
            unit norm.
        real (bool): Keyword-only. If True, build the fields from the real harmonic
            ``S_n^m`` of :func:`~polyharmonics.real_spherical_harmonic`.
        csphase (bool): Keyword-only. If True, include the Condon-Shortley phase
            ``(-1)^m``: the fields are then exactly those of Barrera et al.

    Returns:
        A 3×1 ``sympy.Matrix`` of expressions in ``θ`` and ``φ`` if no angles are given
        (it unpacks like a 3-tuple: ``f_r, f_t, f_p = vector_spherical_harmonic(...)``);
        otherwise a complex (float if ``real``) ``numpy.ndarray`` of shape
        ``(3, *shape)``, where ``shape`` is the broadcast shape of the angles (``(3,)``
        for scalar angles). The tangential components are evaluated without dividing by
        ``sin θ``, so they are exact and finite at the poles.

    Raises:
        TypeError: For non-integer ``n`` or ``m``, non-real angles or both ``th`` and
            ``theta``.
        ValueError: For ``n < 0``, an unknown ``kind``, ``basis`` or ``normalization``,
            only one of the angles, or non-broadcastable angles.

    Examples:
        >>> vector_spherical_harmonic(1, 0, "Psi")
        Matrix([
        [                           0],
        [-sqrt(3)*sin(θ)/(2*sqrt(pi))],
        [                           0]])
        >>> vector_spherical_harmonic(1, 1, "Phi", normalization="unit", real=True)
        Matrix([
        [                                 0],
        [       sqrt(6)*sin(φ)/(4*sqrt(pi))],
        [sqrt(6)*cos(θ)*cos(φ)/(4*sqrt(pi))]])
        >>> v = vector_spherical_harmonic(1, 0, "Psi", 0.0, 0.0, basis="cartesian")
        >>> v.shape, v.dtype
        ((3,), dtype('complex128'))
        >>> import numpy as np
        >>> np.round(v.real, 12).tolist()  # Ψ_1^0 vanishes at the pole
        [0.0, 0.0, 0.0]
        >>> w = vector_spherical_harmonic(1, 1, "Psi", [0.0, 0.0], [0.0, 2.0],
        ...                               basis="cartesian", real=True)
        >>> bool(np.allclose(w[:, 0], w[:, 1]))  # single-valued at the pole
        True
    """
    th = _resolve_theta(th, theta)
    n = as_degree(n)
    m = as_int(m, "m")
    kind = _check_choice(kind, _KINDS, "kind")  # type: ignore[assignment]
    basis = _check_choice(basis, _BASES, "basis")  # type: ignore[assignment]
    normalization = _check_choice(normalization, _NORMS, "normalization")  # type: ignore[assignment]
    real = check_real(real)
    csphase = check_csphase(csphase)
    if (th is None) != (phi is None):
        raise ValueError("th (or theta) and phi must both be provided or both be None")
    if th is None:
        return _symbolic_field(n, m, kind, basis, normalization, real, csphase)
    th_values, _ = as_points(th, "th")
    phi_values, _ = as_points(phi, "phi")
    _check_broadcast(th_values, phi_values)
    return _numeric_field(
        n, m, th_values, phi_values, kind, basis, normalization, real, csphase
    )


def vector_harmonic_squared_norm(
    n: SupportsIndex,
    /,
    *,
    kind: VectorKind = "Y",
    normalization: VectorNorm = "orthonormal",
) -> Expr:
    """
    Squared norm ``∫ |F|² dΩ`` of the vector harmonics of degree ``n`` (any ``|m| <= n``).

    Args:
        n (int): Positional-only. The degree (>= 0).
        kind (str): Keyword-only. As in :func:`vector_spherical_harmonic`.
        normalization (str): Keyword-only. As in :func:`vector_spherical_harmonic`.

    Returns:
        An exact sympy integer: 1 for ``Y``, ``V`` and ``W`` (0 for ``W_0^0``),
        ``n(n+1)`` for ``Psi`` and ``Phi`` (1 with ``normalization="unit"``, 0 for
        ``n = 0``).

    Examples:
        >>> vector_harmonic_squared_norm(3, kind="Psi")
        12
        >>> vector_harmonic_squared_norm(3, kind="Phi", normalization="unit")
        1
        >>> vector_harmonic_squared_norm(0, kind="Phi")
        0
    """
    n = as_degree(n)
    kind = _check_choice(kind, _KINDS, "kind")  # type: ignore[assignment]
    normalization = _check_choice(normalization, _NORMS, "normalization")  # type: ignore[assignment]
    if kind in ("Psi", "Phi"):
        if n == 0:
            return Integer(0)
        return Integer(1) if normalization == "unit" else Integer(n * (n + 1))
    if kind == "W" and n == 0:
        return Integer(0)
    return Integer(1)


def _tangential(field: Sequence[Any] | Matrix) -> tuple[Expr, Expr]:
    items = list(field)
    if len(items) == 3:
        items = items[1:]
    if len(items) != 2:
        raise ValueError(
            "field must have 3 spherical components (r, θ, φ) or 2 tangential ones "
            f"(θ, φ), got {len(items)}"
        )
    f_theta, f_phi = (sympify(item) for item in items)
    if not all(isinstance(f, Expr) for f in (f_theta, f_phi)):
        raise TypeError("the components of field must be sympy expressions in θ and φ")
    return f_theta, f_phi


def surface_divergence(field: Sequence[Any] | Matrix, /) -> Expr:
    """
    Surface divergence ``∇_S · F = (1/sin θ) [∂(sin θ F_θ)/∂θ + ∂F_φ/∂φ]``.

    Args:
        field (sequence, sympy.Matrix): Positional-only. The spherical components
            ``(F_r, F_θ, F_φ)`` (as returned by :func:`vector_spherical_harmonic` with
            ``basis="spherical"``; ``F_r`` is ignored) or the tangential ones
            ``(F_θ, F_φ)``, as sympy expressions in :data:`polyharmonics.symbols.th` and
            :data:`polyharmonics.symbols.phi`.

    Returns:
        A sympy expression (not simplified).

    Examples:
        >>> from sympy import simplify
        >>> psi = vector_spherical_harmonic(2, 1, "Psi")
        >>> y = vector_spherical_harmonic(2, 1, "Y")[0]
        >>> simplify(surface_divergence(psi) + 6 * y)
        0
    """
    f_theta, f_phi = _tangential(field)
    return (diff(sin(TH) * f_theta, TH) + diff(f_phi, PHI)) / sin(TH)


def surface_curl(field: Sequence[Any] | Matrix, /) -> Expr:
    """
    Radial component of the surface curl, ``r̂ · (∇_S × F)``, of a tangent field.

    ``r̂ · (∇_S × F) = (1/sin θ) [∂(sin θ F_φ)/∂θ - ∂F_θ/∂φ]``; it equals
    ``-∇_S · (r̂ × F)``.

    Args:
        field (sequence, sympy.Matrix): Positional-only. The spherical components
            ``(F_r, F_θ, F_φ)`` (``F_r`` is ignored) or the tangential ones
            ``(F_θ, F_φ)``, as sympy expressions in θ and φ.

    Returns:
        A sympy expression (not simplified).

    Examples:
        >>> from sympy import simplify
        >>> phi_field = vector_spherical_harmonic(2, 1, "Phi")
        >>> y = vector_spherical_harmonic(2, 1, "Y")[0]
        >>> simplify(surface_curl(phi_field) + 6 * y)
        0
    """
    f_theta, f_phi = _tangential(field)
    return (diff(sin(TH) * f_phi, TH) - diff(f_theta, PHI)) / sin(TH)
