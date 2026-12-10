"""Zonal harmonics, the reproducing kernel of ``H_n(S²)`` and the Funk-Hecke formula.

The **zonal harmonic** of degree ``n`` (orthonormal convention) is

    ``Z_n(t) = (2n+1)/(4π) P_n(t)``,

a function of ``t = ξ·η``, the cosine of the angle between two points ``ξ`` and ``η`` of
the unit sphere. By the **addition theorem** it is the reproducing kernel of the space
``H_n`` of spherical harmonics of degree ``n``:

    ``Σ_m Y_n^m(ξ) conj(Y_n^m(η)) = (2n+1)/(4π) P_n(ξ·η)``,

so ``∫ Z_n(ξ·η) Y(η) dσ(η) = Y(ξ)`` for every ``Y`` in ``H_n``. The phase of the
harmonics cancels in ``Y conj(Y)``, so the theorem holds for any phase convention (with
or without Condon-Shortley); it does depend on the orthonormal normalization. Taking
``ξ = η`` gives **Unsöld's theorem**, ``Σ_m |Y_n^m|² = (2n+1)/(4π)``.

The **Funk-Hecke formula** (sphere ``S²``, ``d = 3``) says that every rotation-invariant
integral operator is diagonal on the spherical harmonics: for a kernel ``f(ξ·η)`` and any
``Y`` in ``H_n``,

    ``∫_{S²} f(ξ·η) Y(η) dσ(η) = λ_n Y(ξ)``,  ``λ_n = 2π ∫_{-1}^{1} f(t) P_n(t) dt``,

where ``dσ`` is the usual surface measure (total area ``4π``). Normalizations of
``λ_n`` vary between references; this module always uses the one above (no ``1/(4π)``
factor). For example the Poisson kernel ``(1-r²)/(1-2rt+r²)^{3/2}`` has
``λ_n = 4π r^n``, so :func:`poisson_kernel`, which includes the ``1/(4π)``, has
``λ_n = r^n``.

References: Atkinson & Han, *Spherical Harmonics and Approximations on the Unit Sphere*
(2012), §2.4-2.5; Axler, Bourdon & Ramey, *Harmonic Function Theory*, ch. 5; DLMF 14.30.9.
"""

from __future__ import annotations

import math
import numbers
import time
import warnings
from functools import lru_cache
from typing import Any, Callable, Literal, Mapping, NamedTuple, SupportsIndex, overload

import numpy as np
import sympy
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Basic,
    Dummy,
    Expr,
    Integer,
    Integral,
    Rational,
    Symbol,
    conjugate,
    cos,
    exp,
    expand,
    expand_complex,
    integrate,
    lambdify,
    pi,
    simplify,
    sin,
    sqrt,
    sympify,
)

from . import _exact, _mp, _numeric
from ._mp import map_points, round_result
from ._validation import (
    Backend,
    as_degree,
    as_int,
    as_mp_points,
    as_points,
    as_sympy_points,
    check_backend,
    check_dps,
    check_verify,
)
from .all_degrees import _packed_coefficients, spherical_harmonic_all
from .conventions import _check_order, check_polar
from .legendre_polynomials import legendre
from .spherical_harmonics import _check_broadcast, _resolve_theta, spherical_harmonic
from .symbols import phi as PHI
from .symbols import th as TH
from .symbols import x as X
from .warnings import PrecisionWarning

__all__ = [
    "AdditionTheorem",
    "zonal_harmonic",
    "reproducing_kernel",
    "addition_theorem_check",
    "unsold",
    "funk_hecke",
    "apply_funk_hecke",
    "poisson_kernel",
    "heat_kernel",
]

FunkHeckeMethod = Literal["auto", "exact", "quad"]
_METHODS: tuple[str, ...] = ("auto", "exact", "quad")


def _zonal_constant(n: int) -> Expr:
    return Rational(2 * n + 1, 4) / pi


# --- zonal harmonic ---------------------------------------------------------------------


@overload
def zonal_harmonic(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: None = ...,
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> Expr: ...
@overload
def zonal_harmonic(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: float,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def zonal_harmonic(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: ArrayLike,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def zonal_harmonic(
    n: SupportsIndex,
    /,
    *,
    polar: bool = ...,
    at: Any,
    backend: Literal["mpmath", "sympy"],
    dps: int | None = ...,
    verify: Literal[False] = ...,
) -> Any: ...
def zonal_harmonic(
    n: SupportsIndex,
    /,
    *,
    polar: bool = False,
    at: Any = None,
    backend: Backend = "numpy",
    dps: int | None = None,
    verify: float | Literal[False] = False,
) -> Any:
    """
    Orthonormal zonal harmonic ``Z_n(t) = (2n+1)/(4π) P_n(t)``.

    ``Z_n(ξ·η)`` is the reproducing kernel of the spherical harmonics of degree ``n``
    (see :func:`reproducing_kernel`). As a function of the polar angle (``polar=True``,
    ``t = cos θ``) it is the zonal spherical harmonic with pole at the north pole:
    ``Z_n(cos θ) = sqrt((2n+1)/(4π)) Y_n^0(θ, φ)``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        polar (bool): Keyword-only. If True, use ``t = cos θ``: the expression is
            returned in terms of ``θ`` and ``at`` is interpreted as θ in radians.
        at (float, array-like, None): Keyword-only. The value(s) of ``t = ξ·η`` (or of
            θ). If None (default) the symbolic expression in ``x`` (or ``θ``) is
            returned.
        backend (str): Keyword-only. ``"numpy"`` (default), ``"mpmath"`` or
            ``"sympy"``, as in :func:`~polyharmonics.legendre`.
        dps (int, None): Keyword-only. Decimal digits of the ``"mpmath"`` backend, or of
            the reference of ``verify``.
        verify (float, False): Keyword-only. With the numpy backend, check (a sample of)
            the values against mpmath and warn if the relative deviation exceeds this
            tolerance.

    Returns:
        A sympy expression if ``at`` is None, a ``float`` for a number, or a float
        ``numpy.ndarray`` with the shape of ``at`` (``mpf`` or exact sympy numbers with
        the other backends).

    Examples:
        >>> zonal_harmonic(0)
        1/(4*pi)
        >>> zonal_harmonic(1)
        3*x/(4*pi)
        >>> zonal_harmonic(2, at=1.0)  # (2n+1)/(4π) at t = 1
        0.3978873577297384
        >>> zonal_harmonic(2, at="1/2", backend="sympy")
        -5/(32*pi)
        >>> zonal_harmonic(1, polar=True)
        3*cos(θ)/(4*pi)
    """
    n = as_degree(n)
    polar = check_polar(polar)
    backend = check_backend(backend)
    tolerance = check_verify(verify, backend)
    dps = check_dps(dps, backend, tolerance)
    constant = _zonal_constant(n)
    if at is None:
        if backend == "mpmath" or tolerance is not None:
            raise ValueError("backend='mpmath' and verify need evaluation points (at=...)")
        return constant * legendre(n, polar=polar)
    if backend == "mpmath":
        with _mp.precision(dps, n) as out_dps:
            mp = _mp.mp
            factor = mp.mpf(2 * n + 1) / (4 * mp.pi)
            points, _ = as_mp_points(at, "at")
            values = map_points(
                lambda v: factor * _mp.legendre_point(n, v, polar)[0], points
            )
            return round_result(values, out_dps)
    if backend == "sympy":
        points, _ = as_sympy_points(at, "at")
        return map_points(
            lambda v: constant * _exact.legendre_q(n, 0, cos(v) if polar else v),
            points,
        )
    points, is_scalar = as_points(at, "at")
    xv = np.cos(points) if polar else points
    values = (2 * n + 1) / (4 * math.pi) * _numeric.legendre_p(n, xv)
    if tolerance is not None:
        _mp.verify(
            values,
            (points,),
            lambda v: _scaled_legendre_point(n, v, polar),
            tolerance,
            dps,
            n,
            f"zonal_harmonic({n})",
        )
    return float(values) if is_scalar else values


def _scaled_legendre_point(n: int, v: Any, polar: bool) -> tuple[Any, Any]:
    factor = _mp.mp.mpf(2 * n + 1) / (4 * _mp.mp.pi)
    value, scale = _mp.legendre_point(n, v, polar)
    return factor * value, factor * scale


# --- points on the sphere ---------------------------------------------------------------


def _as_unit_vectors(value: object, name: str) -> tuple[np.ndarray, bool]:
    """Unit vectors (last axis 3) from vectors or from ``(θ, φ)`` pairs (last axis 2)."""
    try:
        arr = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        raise TypeError(
            f"{name} must be an array of unit vectors (last axis of length 3) or of "
            f"(theta, phi) pairs (last axis of length 2)"
        ) from None
    if arr.ndim == 0 or arr.shape[-1] not in (2, 3):
        raise ValueError(
            f"{name} must have a last axis of length 3 (unit vectors) or 2 "
            f"((theta, phi) pairs), got shape {arr.shape}"
        )
    if arr.shape[-1] == 2:
        theta, azimuth = arr[..., 0], arr[..., 1]
        s = np.sin(theta)
        vectors = np.stack([s * np.cos(azimuth), s * np.sin(azimuth), np.cos(theta)], -1)
    else:
        norms = np.linalg.norm(arr, axis=-1, keepdims=True)
        if not np.all(norms > 0) or not np.all(np.isfinite(norms)):
            raise ValueError(f"{name} contains zero or non-finite vectors")
        vectors = arr / norms
    return vectors, arr.ndim == 1


def reproducing_kernel(
    n: SupportsIndex, /, u: ArrayLike, v: ArrayLike
) -> float | NDArray[np.float64]:
    """
    Reproducing kernel of ``H_n``: ``K_n(u, v) = Σ_m Y_n^m(u) conj(Y_n^m(v))``.

    By the addition theorem it equals ``(2n+1)/(4π) P_n(u·v)``, which is how it is
    computed. It reproduces every spherical harmonic ``Y`` of degree ``n``:
    ``∫ K_n(u, v) Y(v) dσ(v) = Y(u)``, and it is the zonal harmonic of degree ``n``
    with pole ``v`` (the same as ``Y_n^0`` rotated to ``v``, up to the factor
    ``sqrt((2n+1)/(4π))``).

    Args:
        n (int): Positional-only. The degree (>= 0).
        u, v (array-like): The points. Each is either a vector (last axis of length 3,
            normalized here, so any nonzero vector gives its direction) or a pair
            ``(θ, φ)`` of angles in radians (last axis of length 2). The leading axes
            of ``u`` and ``v`` are broadcast against each other. Arrays of angles must
            be stacked on the last axis (``np.stack([th, phi], axis=-1)``): a tuple
            ``(th, phi)`` of arrays has the points on the last axis instead.

    Returns:
        A ``float`` if both ``u`` and ``v`` are single points, otherwise a float
        ``numpy.ndarray`` with the broadcast leading shape.

    Examples:
        >>> reproducing_kernel(2, [0, 0, 1], [0, 0, 1])  # = (2n+1)/(4π)
        0.3978873577297384
        >>> reproducing_kernel(1, [0.0, 0.0], [1.0, 0.0, 0.0])  # orthogonal points
        0.0

        The reproducing property ``∫ K_2(u, v) Y_2^1(v) dσ(v) = Y_2^1(u)``, with a
        product rule (Gauss-Legendre in ``cos θ`` times uniform ``φ``) that is exact
        for this integrand:

        >>> import numpy as np
        >>> from polyharmonics import spherical_harmonic
        >>> t, w = np.polynomial.legendre.leggauss(8)
        >>> th, ph = np.meshgrid(np.arccos(t), 2 * np.pi * np.arange(8) / 8, indexing="ij")
        >>> v = np.stack([th, ph], axis=-1)  # (θ, φ) pairs on the last axis
        >>> kernel = reproducing_kernel(2, (0.7, 2.0), v)
        >>> integrand = kernel * spherical_harmonic(2, 1, th, ph)
        >>> integral = np.sum(w[:, None] * integrand) * 2 * np.pi / 8
        >>> bool(abs(integral - spherical_harmonic(2, 1, 0.7, 2.0)) < 1e-14)
        True
    """
    n = as_degree(n)
    vu, scalar_u = _as_unit_vectors(u, "u")
    vv, scalar_v = _as_unit_vectors(v, "v")
    try:
        np.broadcast_shapes(vu.shape, vv.shape)
    except ValueError:
        raise ValueError(
            f"u and v must have broadcastable shapes, got {vu.shape[:-1]} and "
            f"{vv.shape[:-1]}"
        ) from None
    t = np.clip(np.sum(vu * vv, axis=-1), -1.0, 1.0)
    values = (2 * n + 1) / (4 * math.pi) * _numeric.legendre_p(n, t)
    return float(values) if scalar_u and scalar_v else values


# --- addition theorem and Unsöld --------------------------------------------------------


class AdditionTheorem(NamedTuple):
    """Both sides of the addition theorem (see :func:`addition_theorem_check`)."""

    #: ``Σ_m Y_n^m(θ₁, φ₁) conj(Y_n^m(θ₂, φ₂))`` (complex; its imaginary part is
    #: rounding error).
    lhs: Any
    #: ``(2n+1)/(4π) P_n(cos γ)`` with ``cos γ`` the cosine of the angle between the
    #: points (real).
    rhs: Any


def _cos_gamma(module: Any, th1: Any, phi1: Any, th2: Any, phi2: Any) -> Any:
    return module.cos(th1) * module.cos(th2) + module.sin(th1) * module.sin(
        th2
    ) * module.cos(phi1 - phi2)


def addition_theorem_check(
    n: SupportsIndex,
    /,
    th1: Any,
    phi1: Any,
    th2: Any,
    phi2: Any,
    *,
    exact: bool = False,
) -> AdditionTheorem:
    """
    Both sides of the addition theorem at the points ``(θ₁, φ₁)`` and ``(θ₂, φ₂)``.

    ``Σ_{m=-n}^{n} Y_n^m(θ₁, φ₁) conj(Y_n^m(θ₂, φ₂)) = (2n+1)/(4π) P_n(cos γ)``, with
    ``cos γ = cos θ₁ cos θ₂ + sin θ₁ sin θ₂ cos(φ₁ - φ₂)``. The left side is computed
    with the library's orthonormal harmonics (:func:`~polyharmonics.spherical_harmonic`),
    the right side with :func:`~polyharmonics.legendre`, so comparing them checks the
    harmonics (the phase convention cancels).

    Args:
        n (int): Positional-only. The degree (>= 0).
        th1, phi1, th2, phi2: The angles in radians: numbers or broadcastable arrays
            (numeric), or sympy numbers or real symbols if ``exact``.
        exact (bool): Keyword-only. If True, return exact sympy expressions (the
            symbolic harmonics evaluated at the given angles, which may be real
            symbols; the left side is passed through ``expand_complex``). They are not
            simplified further: ``sympy.simplify(lhs - rhs)`` should give 0
            (expensive for ``n`` above about 3 with symbolic angles).

    Returns:
        An :class:`AdditionTheorem` ``(lhs, rhs)``: a complex and a float (or arrays
        with the broadcast shape of the angles), or two sympy expressions if ``exact``.

    Examples:
        >>> lhs, rhs = addition_theorem_check(3, 0.4, 1.0, 1.3, -2.0)
        >>> abs(lhs - rhs) < 1e-15
        True
        >>> from sympy import pi, simplify
        >>> check = addition_theorem_check(2, pi / 3, 0, pi / 2, pi / 4, exact=True)
        >>> check.rhs
        5/(64*pi)
        >>> simplify(check.lhs - check.rhs)
        0
    """
    n = as_degree(n)
    if not isinstance(exact, (bool, np.bool_)):
        raise TypeError(f"exact must be a bool, got {exact!r}")
    if exact:
        angles = [sympify(a) for a in (th1, phi1, th2, phi2)]
        lhs: Expr = Integer(0)
        for m in range(-n, n + 1):
            y = spherical_harmonic(n, m)
            lhs += y.subs({TH: angles[0], PHI: angles[1]}) * conjugate(
                y.subs({TH: angles[2], PHI: angles[3]})
            )
        t = _cos_gamma(sympy, *angles)
        return AdditionTheorem(
            expand_complex(lhs), _zonal_constant(n) * legendre(n).subs(X, t)
        )
    values = []
    scalar = True
    for value, name in ((th1, "th1"), (phi1, "phi1"), (th2, "th2"), (phi2, "phi2")):
        points, is_scalar = as_points(value, name)
        values.append(points)
        scalar = scalar and is_scalar
    try:
        a1, b1, a2, b2 = np.broadcast_arrays(*values)
    except ValueError:
        raise ValueError(
            "the angles th1, phi1, th2 and phi2 must have broadcastable shapes, got "
            + ", ".join(str(np.shape(v)) for v in values)
        ) from None
    y1 = spherical_harmonic_all(n, a1, b1)[n * n : (n + 1) ** 2]
    y2 = spherical_harmonic_all(n, a2, b2)[n * n : (n + 1) ** 2]
    lhs_values = np.sum(y1 * np.conj(y2), axis=0)
    t = np.clip(_cos_gamma(np, a1, b1, a2, b2), -1.0, 1.0)
    rhs_values = (2 * n + 1) / (4 * math.pi) * _numeric.legendre_p(n, t)
    if scalar:
        return AdditionTheorem(complex(lhs_values), float(rhs_values))
    return AdditionTheorem(lhs_values, rhs_values)


@overload
def unsold(
    n: SupportsIndex, /, th: None = ..., phi: None = ..., *, theta: None = ...
) -> Expr: ...
@overload
def unsold(n: SupportsIndex, /, th: float, phi: float, *, theta: None = ...) -> float: ...
@overload
def unsold(n: SupportsIndex, /, th: None = ..., *, phi: float, theta: float) -> float: ...
@overload
def unsold(
    n: SupportsIndex, /, th: ArrayLike, phi: ArrayLike, *, theta: None = ...
) -> float | NDArray[np.float64]: ...
@overload
def unsold(
    n: SupportsIndex, /, th: None = ..., *, phi: ArrayLike, theta: ArrayLike
) -> float | NDArray[np.float64]: ...
def unsold(
    n: SupportsIndex,
    /,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
) -> Any:
    """
    Unsöld's sum ``Σ_{m=-n}^{n} |Y_n^m(θ, φ)|²``, equal to ``(2n+1)/(4π)``.

    This is the addition theorem with both points equal. The sum is computed from the
    library's orthonormal harmonics, so comparing it with ``(2n+1)/(4π)`` checks them.

    Args:
        n (int): Positional-only. The degree (>= 0).
        th (float, array-like, None): The polar angle θ in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians. Both or none
            must be given (broadcastable).
        theta (float, array-like, None): Keyword-only alias of ``th``.

    Returns:
        Without angles, the exact symbolic sum, reduced (by writing ``sin²θ = 1 -
        cos²θ`` and expanding) to the constant ``(2n+1)/(4π)``. With angles, a
        ``float`` or a float array with their broadcast shape.

    Examples:
        >>> unsold(3)
        7/(4*pi)
        >>> unsold(3, 0.7, 2.0)  # 7/(4π) = 0.5570...
        0.5570423008216337
    """
    th = _resolve_theta(th, theta)
    n = as_degree(n)
    if (th is None) != (phi is None):
        raise ValueError("th (or theta) and phi must both be provided or both be None")
    if th is None:
        c = Dummy("c", real=True)
        total: Expr = Integer(0)
        for m in range(-n, n + 1):
            y = spherical_harmonic(n, m)
            total += y * conjugate(y)
        # On real angles the φ-phases cancel; sin θ = sqrt(1 - cos²θ) for θ in [0, π].
        reduced = expand(expand(total).subs({sin(TH): sqrt(1 - c**2)}).subs({cos(TH): c}))
        return reduced.subs(c, cos(TH))
    th_values, th_scalar = as_points(th, "th")
    phi_values, phi_scalar = as_points(phi, "phi")
    _check_broadcast(th_values, phi_values)
    y = spherical_harmonic_all(n, th_values, phi_values)[n * n : (n + 1) ** 2]
    values = np.sum(y.real**2 + y.imag**2, axis=0)
    return float(values) if th_scalar and phi_scalar else values


# --- Funk-Hecke -------------------------------------------------------------------------


def _check_method(method: object) -> FunkHeckeMethod:
    if not isinstance(method, str) or method not in _METHODS:
        raise ValueError(
            f"method must be one of {', '.join(map(repr, _METHODS))}, got {method!r}"
        )
    return method  # type: ignore[return-value]


def _kernel_variable(expr: Basic, var: Symbol | None) -> Symbol:
    if var is not None:
        if not isinstance(var, Symbol):
            raise TypeError(f"var must be a sympy Symbol, got {var!r}")
        return var
    free = expr.free_symbols
    if X in free:
        return X
    if len(free) == 1:
        (symbol,) = free
        return symbol
    if not free:
        return X
    raise ValueError(
        f"f has several free symbols ({', '.join(sorted(map(str, free)))}) and none is "
        "polyharmonics.symbols.x: pass the integration variable as var="
    )


def _as_kernel(
    f: object, var: Symbol | None
) -> tuple[Expr | None, Callable[..., Any] | None, Symbol]:
    """Split ``f`` into a sympy expression (or None) and a callable (or None)."""
    if isinstance(f, Basic):
        expr = f
    elif isinstance(f, numbers.Number) and not isinstance(f, bool):
        expr = sympify(f)
    elif callable(f):
        return None, f, var if var is not None else X
    else:
        raise TypeError(
            "f must be a sympy expression of t = ξ·η, a number or a callable f(t), "
            f"got {f!r}"
        )
    return expr, None, _kernel_variable(expr, var)


def _linear_power_term(term: Expr, var: Symbol) -> tuple[Expr, Expr, Expr] | None:
    """Split ``term`` as ``q(t) (a + b t)^p`` with ``q`` a polynomial, or None."""
    polynomial: Expr = Integer(1)
    power: Expr | None = None
    for factor in sympy.Mul.make_args(term):
        if factor.is_polynomial(var):
            polynomial *= factor
        elif (
            power is None
            and isinstance(factor, sympy.Pow)
            and not factor.exp.has(var)
            and factor.base.is_polynomial(var)
            and sympy.degree(factor.base, var) == 1
        ):
            power = factor
        else:
            return None
    if power is None:
        return None
    return polynomial, power.base, power.exp


def _linear_power_eigenvalue(expr: Expr, var: Symbol, p: Expr) -> Expr | None:
    """``∫_{-1}^{1} f P_n`` for sums of ``q(t) (a + b t)^s`` with ``a ± b > 0``.

    The substitution ``u = a + b t`` turns each term into a sum of powers of ``u``, so
    the integral is elementary and fast at any degree (sympy's ``integrate`` needs
    minutes for the Poisson kernel at ``n = 20``). None if a term has another form or
    the sign of ``a ± b`` is not known to be positive.
    """
    u = Dummy("u", positive=True)
    total: Expr = Integer(0)
    for term in sympy.Add.make_args(sympy.expand(expr, deep=False)):
        split = _linear_power_term(term, var)
        if split is None:
            return None
        polynomial, base, exponent = split
        b = base.coeff(var, 1)
        a = sympy.expand(base - b * var)
        lower, upper = a - b, a + b
        if not (lower.is_positive and upper.is_positive):
            return None
        q = sympy.Poly(sympy.expand(polynomial * p).subs(var, (u - a) / b), u)
        for (k,), c in q.terms():
            e = k + exponent + 1
            if e == 0:
                total += c * (sympy.log(upper) - sympy.log(lower)) / b
            else:
                total += c * (upper**e - lower**e) / (e * b)
    return total


def _exact_eigenvalue(expr: Expr, var: Symbol, n: int) -> Expr | None:
    """``2π ∫ f P_n`` with sympy, or None if sympy cannot evaluate the integral."""
    p = legendre(n).subs(X, var)
    try:
        fast = _linear_power_eigenvalue(expr, var, p)
    except Exception:  # noqa: BLE001 - unusual expression: use integrate
        fast = None
    if fast is not None:
        return _tidy(2 * pi * fast)
    try:
        result = integrate(expr * p, (var, -1, 1), conds="none")
    except Exception:  # noqa: BLE001 - any sympy failure: fall back (or report)
        return None
    if result.has(Integral):
        return None
    return _tidy(2 * pi * result)


def _tidy(value: Expr) -> Expr:
    """Simplify an eigenvalue; with logarithms, only collect terms.

    ``simplify`` combines ``k log(3)`` into ``log(3**k)``, which for the large integer
    ``k`` of a high degree is an integer with thousands of digits.
    """
    if value.has(sympy.log):
        return sympy.factor_terms(sympy.expand(value))
    return simplify(value)


#: Functions of a linear argument that ``method='auto'`` hands to sympy (``sin``,
#: ``cos``, ``log``, ... are left out: sympy needs minutes for ``sin(3t) P_20(t)``).
_ELEMENTARY = (sympy.exp,)


def _degree_at_most(expr: Basic, var: Symbol, degree: int) -> bool:
    return bool(expr.is_polynomial(var)) and sympy.degree(expr, var) <= degree


def _simple_condition(condition: Basic, var: Symbol) -> bool:
    return all(
        (relation.lhs - relation.rhs).is_polynomial(var)
        for relation in condition.atoms(sympy.core.relational.Relational)
    )


def _simple_kernel(expr: Basic, var: Symbol) -> bool:
    """Whether ``method='auto'`` hands ``expr`` to sympy (see :func:`funk_hecke`).

    True for kernels whose products with ``P_n`` sympy integrates reliably and fast:
    polynomials, piecewise polynomials, powers of linear functions (with any constant
    exponent), exponentials of linear functions, and sums and products with at most
    one such non-polynomial factor.
    """
    if not expr.has(var) or expr.is_polynomial(var):
        return True
    if isinstance(expr, sympy.Add):
        return all(_simple_kernel(term, var) for term in expr.args)
    if isinstance(expr, sympy.Piecewise):
        return all(
            _simple_kernel(piece, var) and _simple_condition(condition, var)
            for piece, condition in expr.args
        )
    if isinstance(expr, sympy.Mul):
        others = [a for a in expr.args if a.has(var) and not a.is_polynomial(var)]
        return len(others) == 1 and _simple_kernel(others[0], var)
    if isinstance(expr, sympy.Pow):
        base, power = expr.args
        if not power.has(var):
            return _degree_at_most(base, var, 1)
        return not base.has(var) and _degree_at_most(power, var, 1)
    if isinstance(expr, _ELEMENTARY):
        return _degree_at_most(expr.args[0], var, 1)
    return False


def _try_exact(expr: Expr, var: Symbol) -> bool:
    """``method='auto'``: try sympy first (always if ``f`` has free parameters).

    Kernels with floating-point coefficients use the quadrature: sympy's exact formulas
    cancel catastrophically in floating point (``exp(2.5 t)`` at ``n = 20``).
    """
    if expr.free_symbols - {var}:
        return True
    if expr.has(sympy.Float):
        return False
    try:
        rewritten = sympy.piecewise_fold(expr.rewrite(sympy.Piecewise))
    except Exception:  # noqa: BLE001 - unusual expression: use the quadrature
        return False
    return _simple_kernel(rewritten, var)


@lru_cache(maxsize=16)
def _gauss_legendre(order: int) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre nodes and weights.

    Newton's method on θ (``x = cos θ``) with Bonnet's recurrence, from Tricomi's
    initial guesses (O(N²)). For every order this is more accurate than numpy's
    ``leggauss``, whose weights lose about 1e-11 at 128 nodes.
    """
    # Newton on θ, so that 1 - x² = sin²θ keeps its relative accuracy near ±1.
    k = np.arange(order, 0, -1)
    angles = np.pi * (4 * k - 1) / (4 * order + 2)  # ascending nodes
    for _ in range(20):
        xv, sv = np.cos(angles), np.sin(angles)
        p, p_prev = _numeric.legendre_p(order, xv), _numeric.legendre_p(order - 1, xv)
        # d/dθ P_N(cos θ) = -N (P_{N-1} - x P_N) / sin θ
        step = p * sv / (order * (p_prev - xv * p))
        angles = angles + step
        if np.max(np.abs(step)) < 1e-9:
            break  # quadratic convergence: this last step reached full accuracy
    xv, sv = np.cos(angles), np.sin(angles)
    p, p_prev = _numeric.legendre_p(order, xv), _numeric.legendre_p(order - 1, xv)
    nodes = np.asarray(xv, dtype=float)
    weights = np.asarray(2 * sv**2 / (order * (p_prev - xv * p)) ** 2, dtype=float)
    nodes.setflags(write=False)
    weights.setflags(write=False)
    return nodes, weights


def _numeric_callable(
    expr: Expr | None, function: Callable[..., Any] | None, var: Symbol
) -> Callable[[np.ndarray], Any]:
    if function is not None:
        return function
    assert expr is not None
    others = expr.free_symbols - {var}
    if others:
        raise ValueError(
            f"f has free parameters ({', '.join(sorted(map(str, others)))}): give them "
            "numeric values or use method='exact'"
        )
    return lambdify(var, expr, modules="numpy")


def _kernel_values(function: Callable[..., Any], nodes: np.ndarray) -> np.ndarray:
    with np.errstate(all="ignore"):
        try:
            values = np.asarray(function(nodes))
        except Exception:  # noqa: BLE001 - not vectorized: fall back to a loop
            values = np.asarray([function(float(t)) for t in nodes])
    if values.ndim == 0:
        values = np.full(nodes.shape, values.item())
    if values.shape != nodes.shape:
        values = np.asarray([function(float(t)) for t in nodes])
    if values.dtype.kind not in "iufc":
        values = values.astype(complex)
    if values.dtype.kind == "c" and not np.any(values.imag):
        values = values.real
    return values.astype(complex if values.dtype.kind == "c" else float)


#: Largest number of nodes of the adaptive quadrature.
_MAX_QUAD_ORDER = 8192

#: Rounding floor of the quadrature, relative to ``2π ∫ |f|``: the terms of the sum
#: are of that size and cancel when ``λ_n`` is small.
_ROUNDING = 1e-15

#: A quadrature eigenvalue is flagged by :func:`funk_hecke` when ``|λ_n|`` is below
#: this multiple of its estimated absolute error (fewer than about two correct digits).
_SMALL_FACTOR = 100.0

#: An exact (sympy) eigenvalue slower than this (seconds) switches the remaining
#: degrees of a ``method='auto'`` sweep to the quadrature.
_EXACT_TIME_BUDGET = 5.0


def _quad_rule(
    function: Callable[..., Any], L: int, order: int
) -> tuple[np.ndarray, float]:
    """``(λ_0..λ_L, scale)`` with ``order`` nodes; ``scale = 2π ∫ |f|``."""
    nodes, weights = _gauss_legendre(order)
    values = _kernel_values(function, nodes)
    rows = _numeric.legendre_p_rows(L, nodes)
    eigenvalues = 2 * math.pi * (rows @ (weights * values))
    return eigenvalues, 2 * math.pi * float(np.sum(weights * np.abs(values)))


def _quad_eigenvalues(
    function: Callable[..., Any], L: int, order: int | None
) -> tuple[np.ndarray, float]:
    """``(λ_0, ..., λ_L)`` by Gauss-Legendre quadrature, and their absolute error.

    With ``order`` None the number of nodes starts at ``max(64, L + 32)`` and doubles
    until two successive results agree to ``1e-14`` of ``2π ∫ |f|`` (the rounding
    level of the sum), or agree to ``1e-10`` of it and stop improving (the rounding
    level of the kernel values), up to :data:`_MAX_QUAD_ORDER` nodes; a
    :class:`~polyharmonics.warnings.PrecisionWarning` is issued if they never do. The
    error estimate is the last change, and at least ``1e-15`` of ``2π ∫ |f|``.
    """
    if order is not None:
        values, scale = _quad_rule(function, L, order)
        return values, _ROUNDING * scale
    order = max(64, L + 32)
    previous, _ = _quad_rule(function, L, order)
    last_difference = math.inf
    while True:
        order *= 2
        current, scale = _quad_rule(function, L, order)
        difference = float(np.max(np.abs(current - previous)))
        error = max(difference, _ROUNDING * scale)
        if not np.isfinite(scale) or difference <= 1e-14 * scale:
            return current, error
        if difference <= 1e-10 * scale and difference > last_difference / 4:
            # no longer decreasing: the rounding floor of the kernel values (for
            # example 1 - 2rt + r² near a peak) has been reached
            return current, error
        last_difference = difference
        if order >= _MAX_QUAD_ORDER:
            warnings.warn(
                f"the Funk-Hecke quadrature did not converge with {order} nodes "
                f"(last change {difference:.2e}, relative to 2π∫|f| = {scale:.2e}); "
                "the kernel may be too peaked or not smooth: try method='exact'",
                PrecisionWarning,
                stacklevel=4,
            )
            return current, error
        previous = current


def _check_quad_order(quad_order: object) -> int | None:
    if quad_order is None:
        return None
    order = as_int(quad_order, "quad_order")
    if order < 1:
        raise ValueError(f"quad_order must be a positive integer, got {order}")
    return order


def _eigenvalues(
    f: object,
    degrees: list[int],
    method: FunkHeckeMethod,
    quad_order: int | None,
    var: Symbol | None,
) -> tuple[list[Any], float | None]:
    """``λ_n`` for each ``n`` in ``degrees`` (see :func:`funk_hecke`).

    Also returns the absolute error estimate of the quadrature values (None if every
    value is exact).
    """
    expr, function, symbol = _as_kernel(f, var)
    if method == "exact" and expr is None:
        assert function is not None
        candidate = function(symbol)
        if not isinstance(candidate, Basic):
            raise TypeError(
                "method='exact' needs f to be a sympy expression (or a callable that "
                "returns one when called with a sympy symbol)"
            )
        expr, function = candidate, None
    L = max(degrees)
    if (
        method == "quad"
        or expr is None
        or (method == "auto" and not _try_exact(expr, symbol))
    ):
        values, error = _quad_eigenvalues(
            _numeric_callable(expr, function, symbol), L, quad_order
        )
        return [_from_numpy(values[n]) for n in degrees], error
    parameters = bool(expr.free_symbols - {symbol})
    result: list[Any] = []
    fallback: np.ndarray | None = None
    fallback_error = math.nan
    used_quadrature = False
    for index, n in enumerate(degrees):
        value = None
        if fallback is None:
            start = time.perf_counter()
            value = _exact_eigenvalue(expr, symbol, n)
            if value is None and method == "exact":
                raise ValueError(
                    f"sympy could not integrate f(t) P_{n}(t) exactly; use "
                    "method='quad' (or 'auto') for a numeric eigenvalue"
                )
            # sympy failed, or was slow with degrees still to go: one quadrature
            # sweep for the remaining degrees (impossible with free parameters)
            slow = (
                index + 1 < len(degrees)
                and not parameters
                and time.perf_counter() - start > _EXACT_TIME_BUDGET
            )
            if value is None or (slow and method == "auto"):
                fallback, fallback_error = _quad_eigenvalues(
                    _numeric_callable(expr, None, symbol), L, quad_order
                )
        if value is None:
            assert fallback is not None
            value = _from_numpy(fallback[n])
            used_quadrature = True
        result.append(value)
    return result, (fallback_error if used_quadrature else None)


def _from_numpy(value: Any) -> float | complex:
    return complex(value) if np.iscomplexobj(value) else float(value)


@overload
def funk_hecke(
    f: Expr,
    n: SupportsIndex,
    /,
    *,
    d: SupportsIndex = ...,
    method: Literal["exact"],
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> Expr: ...
@overload
def funk_hecke(
    f: Callable[..., Any] | Expr,
    n: SupportsIndex,
    /,
    *,
    d: SupportsIndex = ...,
    method: Literal["quad"],
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> float | complex: ...
@overload
def funk_hecke(
    f: Any,
    n: SupportsIndex,
    /,
    *,
    d: SupportsIndex = ...,
    method: FunkHeckeMethod = ...,
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> Any: ...
def funk_hecke(
    f: Any,
    n: SupportsIndex,
    /,
    *,
    d: SupportsIndex = 3,
    method: FunkHeckeMethod = "auto",
    quad_order: int | None = None,
    var: Symbol | None = None,
) -> Any:
    """
    Funk-Hecke eigenvalue ``λ_n = 2π ∫_{-1}^{1} f(t) P_n(t) dt`` of a zonal kernel.

    For every spherical harmonic ``Y`` of degree ``n`` (in any normalization or phase
    convention, real or complex), ``∫_{S²} f(ξ·η) Y(η) dσ(η) = λ_n Y(ξ)``, where ``dσ``
    is the surface measure of the unit sphere (total area ``4π``; no ``1/(4π)`` in
    ``λ_n``).

    Args:
        f: Positional-only. The kernel as a function of ``t = ξ·η``: a sympy expression
            (in :data:`polyharmonics.symbols.x`, or in its only free symbol, or in
            ``var``; other symbols are parameters of the exact result), a number, or a
            callable ``f(t)`` (called with a numpy array of nodes if it accepts one,
            otherwise point by point).
        n (int): Positional-only. The degree (>= 0).
        d (int): Keyword-only. Dimension of the ambient space (default 3, the sphere
            ``S²``). Any other ``d >= 2`` returns
            :func:`polyharmonics.hyperspherical.funk_hecke_d` ``(f, n, d, ...)``, the
            eigenvalue on ``S^(d-1)`` (with the same options).
        method (str): Keyword-only. ``"exact"`` (sympy ``integrate``; a callable is
            called with a sympy symbol to obtain an expression), ``"quad"``
            (Gauss-Legendre quadrature) or ``"auto"`` (default). ``"auto"`` tries sympy
            for numbers and for sympy expressions that it integrates reliably:
            polynomials, piecewise polynomials (``Piecewise``, ``Max``, ``Min``,
            ``Abs``, ``Heaviside``, ``sign``), powers of linear functions (such as the
            Poisson kernel, integrated by substitution at any degree), exponentials of
            linear functions, and sums and products with at most one such
            non-polynomial factor, all with exact (not floating-point) coefficients;
            and for every expression with free parameters. Other kernels (``sin``,
            ``cos``, ``log``, ``sqrt(1 - t²)``, floating-point coefficients, ...) and
            callables use the quadrature, which also takes
            over when sympy fails (and, in a sweep of several degrees, for the degrees
            after an exact integral that took more than 5 s). A single sympy integral
            can still take tens of seconds (for example ``sin(3t)`` at ``n = 20`` with
            ``method="exact"``): use ``method="quad"`` when a float is enough.
        quad_order (int, None): Keyword-only. Number of Gauss-Legendre nodes. If None
            (default), the number starts at ``max(64, n + 32)`` and doubles until two
            successive results agree to about ``1e-14`` of ``2π ∫ |f|``, or stop
            improving at the rounding level of the kernel values (at most 8192
            nodes, enough for the Poisson kernel up to ``r`` of about 0.99; a
            :class:`~polyharmonics.warnings.PrecisionWarning` is issued otherwise). A
            given ``quad_order`` is used as is: it is exact for polynomial kernels of
            degree below ``2 quad_order - n``. Quadrature converges fast for smooth
            (analytic) kernels but only slowly for kernels with a kink or a jump
            (hemispherical indicator, Lambertian ``max(t, 0)``): use the exact method
            for those. The absolute error is limited by rounding to about ``1e-15``
            to ``1e-14`` times ``2π ∫ |f|`` (``1e-10`` if the kernel values themselves
            are inaccurate), which may be large relative to a small ``λ_n``: a
            :class:`~polyharmonics.warnings.PrecisionWarning` is issued when ``|λ_n|``
            is below 100 times the error estimate (the last change of the adaptive
            sweep, at least ``1e-15 · 2π ∫ |f|``), as for ``e^{40t}`` at ``n = 60``.
        var (Symbol, None): Keyword-only. The integration variable of a sympy ``f``.

    Returns:
        A sympy expression (exact) or a ``float`` (``complex`` for a complex kernel).

    Examples:
        Polynomial kernels (exact):

        >>> from polyharmonics.symbols import x
        >>> funk_hecke(x**2, 0), funk_hecke(x**2, 1), funk_hecke(x**2, 2)
        (4*pi/3, 0, 8*pi/15)

        The Poisson kernel ``(1-r²)/(1-2rt+r²)^{3/2}`` has ``λ_n = 4π r^n``:

        >>> from sympy import Rational
        >>> r = Rational(1, 2)
        >>> funk_hecke((1 - r**2) / (1 - 2 * r * x + r**2) ** Rational(3, 2), 3)
        pi/2

        Lambertian (clamped cosine) kernel, ``max(t, 0)`` (Ramamoorthi & Hanrahan 2001):

        >>> from sympy import Max
        >>> [funk_hecke(Max(x, 0), n) for n in range(4)]
        [pi, 2*pi/3, pi/4, 0]

        Hemispherical indicator (1 on the hemisphere around ``ξ``, 0 elsewhere):

        >>> from sympy import Piecewise
        >>> [funk_hecke(Piecewise((1, x > 0), (0, True)), n) for n in range(4)]
        [2*pi, pi, 0, -pi/4]

        Numeric kernels: ``e^{κt}`` has ``λ_n = 4π i_n(κ)`` (modified spherical Bessel):

        >>> import numpy as np
        >>> round(funk_hecke(lambda t: np.exp(2 * t), 1), 12)  # 4π i_1(2)
        12.244454676063
        >>> funk_hecke(heat_kernel(0.1), 2)  # e^{-n(n+1)τ}
        0.548811636094
    """
    n = as_degree(n)
    if as_int(d, "d") != 3:
        from .hyperspherical import funk_hecke_d

        return funk_hecke_d(f, n, d, method=method, quad_order=quad_order, var=var)
    method = _check_method(method)
    order = _check_quad_order(quad_order)
    (value,), error = _eigenvalues(f, [n], method, order, var)
    if (
        error is not None
        and not isinstance(value, Basic)
        and abs(value) < _SMALL_FACTOR * error
    ):
        warnings.warn(
            f"the Funk-Hecke eigenvalue of degree {n} ({value:.3e}) is not well above "
            f"the estimated quadrature error {error:.1e} (rounding in the cancellation "
            "of the integral of f P_n): it may have few or no correct digits, although "
            "its absolute error is small; use method='exact' if sympy can integrate "
            "the kernel",
            PrecisionWarning,
            stacklevel=2,
        )
    return value


@overload
def apply_funk_hecke(
    f: Any,
    coeffs: Mapping[tuple[int, int], Any],
    /,
    *,
    method: FunkHeckeMethod = ...,
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> dict[tuple[int, int], Any]: ...
@overload
def apply_funk_hecke(
    f: Any,
    coeffs: ArrayLike,
    /,
    *,
    method: FunkHeckeMethod = ...,
    quad_order: int | None = ...,
    var: Symbol | None = ...,
) -> NDArray[Any]: ...
def apply_funk_hecke(
    f: Any,
    coeffs: Mapping[tuple[int, int], Any] | ArrayLike,
    /,
    *,
    method: FunkHeckeMethod = "auto",
    quad_order: int | None = None,
    var: Symbol | None = None,
) -> Any:
    """
    Apply the zonal integral operator ``g ↦ ∫ f(ξ·η) g(η) dσ(η)`` to an SH series.

    By the Funk-Hecke formula the operator multiplies the coefficients of degree ``n``
    by :func:`funk_hecke` ``(f, n)``. ``λ_n`` does not depend on the normalization, the
    phase convention or on whether the harmonics are real or complex (the operator acts
    as a scalar on each space ``H_n``), so the coefficients may be in any convention.

    Args:
        f: Positional-only. The kernel, as in :func:`funk_hecke`.
        coeffs: Positional-only. A numeric array whose first axis has length ``(L+1)²``
            in packed layout (``(n, m)`` at ``n*n + n + m``; further axes, for example
            several fields, are allowed), or a mapping ``{(n, m): c_nm}``.
        method, quad_order, var: Keyword-only. As in :func:`funk_hecke`; the
            eigenvalues ``λ_0, ..., λ_L`` are computed once (in a single quadrature
            sweep when numeric). Quadrature eigenvalues have an absolute error of about
            ``1e-15`` to ``1e-14`` times ``2π ∫ |f|`` (the operator norm is at most
            that), so tiny ``λ_n`` (high degrees of a smoothing kernel) are accurate
            only in absolute terms; unlike :func:`funk_hecke`, no warning is issued
            for them.

    Returns:
        A new array of the same shape (float, or complex if the coefficients or the
        eigenvalues are complex) or a new ``dict`` with the same keys (whose values are
        sympy expressions when the eigenvalues are exact).

    Examples:
        Smoothing with the Poisson kernel at ``r = 1/2`` (``λ_n = r^n``):

        >>> apply_funk_hecke(poisson_kernel(0.5), [1.0, 1.0, 1.0, 1.0])
        array([1. , 0.5, 0.5, 0.5])
        >>> from polyharmonics.symbols import x
        >>> apply_funk_hecke(x, {(1, 0): 1, (2, 1): 3})
        {(1, 0): 4*pi/3, (2, 1): 0}
    """
    method = _check_method(method)
    order = _check_quad_order(quad_order)
    if isinstance(coeffs, Mapping):
        if not coeffs:
            raise ValueError("coeffs must not be empty")
        keys = []
        for key in coeffs:
            if not isinstance(key, tuple) or len(key) != 2:
                raise TypeError(f"the keys must be (n, m) tuples, got {key!r}")
            keys.append(_check_order(*key))
        L = max(n for n, _ in keys)
        eigenvalues, _ = _eigenvalues(f, list(range(L + 1)), method, order, var)
        return {
            key: _times(coeffs[key], eigenvalues[n])
            for key, (n, _) in zip(coeffs, keys, strict=True)
        }
    array = np.asarray(coeffs)
    if array.dtype.kind not in "iufc":
        raise TypeError("coeffs must be a numeric array or a {(n, m): c} mapping")
    if array.ndim == 0:
        raise ValueError("coeffs must be at least one-dimensional")
    size = array.shape[0]
    if size == 0 or math.isqrt(size) ** 2 != size:
        raise ValueError(f"the first axis of coeffs must have length (L+1)^2, got {size}")
    if array.ndim == 1:
        _packed_coefficients(array)  # same validation as synthesize
    L = math.isqrt(size) - 1
    values, _ = _eigenvalues(f, list(range(L + 1)), method, order, var)
    eigen = np.asarray([_to_number(v) for v in values])
    degrees = np.repeat(np.arange(L + 1), 2 * np.arange(L + 1) + 1)
    factors = eigen[degrees].reshape((size,) + (1,) * (array.ndim - 1))
    return array * factors


def _to_number(value: Any) -> float | complex:
    if isinstance(value, Basic):
        try:
            number = complex(value.evalf())
        except TypeError:
            raise TypeError(
                f"the eigenvalue {value} is not a number: the kernel has free "
                "parameters (use a mapping of coefficients to keep exact results)"
            ) from None
        return number.real if number.imag == 0 else number
    return value


def _times(c: Any, eigenvalue: Any) -> Any:
    if isinstance(eigenvalue, Basic):
        return sympify(c) * eigenvalue
    return c * eigenvalue


# --- kernels ----------------------------------------------------------------------------


def _check_radius(r: object) -> Any:
    if isinstance(r, Basic) and not r.is_number:
        return r
    value = float(r)  # type: ignore[arg-type]
    if not 0 <= value < 1:
        raise ValueError(f"r must be in [0, 1), got {r!r}")
    return r


def _check_numeric_parameter(value: object, name: str, at: object) -> None:
    if at is not None and isinstance(value, Basic) and not value.is_number:
        raise TypeError(
            f"at= needs a numeric {name}, got the symbolic {value}: call without at= "
            "and substitute into the expression (expr.subs(x, t))"
        )


#: A numpy-vectorized kernel ``f(t)``, as returned by the kernel builders.
_NumericKernel = Callable[[ArrayLike], Any]


@overload
def poisson_kernel(r: float, /, *, at: None = ...) -> _NumericKernel: ...
@overload
def poisson_kernel(r: Basic, /, *, at: None = ...) -> Expr: ...
@overload
def poisson_kernel(r: float | Basic, /, *, at: float) -> float: ...
@overload
def poisson_kernel(
    r: float | Basic, /, *, at: ArrayLike
) -> float | NDArray[np.float64]: ...
def poisson_kernel(r: Any, /, *, at: Any = None) -> Any:
    """
    Poisson kernel of the unit ball, ``(1-r²) / (4π (1-2rt+r²)^{3/2})``.

    The harmonic function in the unit ball with boundary values ``g`` is
    ``u(rξ) = ∫ P_r(ξ·η) g(η) dσ(η)``; its Funk-Hecke eigenvalues are ``λ_n = r^n``
    (``Σ (2n+1)/(4π) r^n P_n(t)``, the generating function of the Legendre
    polynomials).

    Args:
        r (float, sympy expression): Positional-only. The radius, ``0 <= r < 1`` (or a
            sympy symbol).
        at (float, array-like, None): Keyword-only. The values of ``t = ξ·η``. If None,
            return the kernel as a sympy expression in ``x`` if ``r`` is a sympy
            object, or as a numpy-vectorized callable otherwise. Needs a numeric
            ``r`` (``TypeError`` for a symbol).

    Returns:
        A sympy expression, a callable ``f(t)``, a ``float`` or a float array.

    Examples:
        >>> from sympy import Rational
        >>> poisson_kernel(Rational(1, 2))
        3/(16*pi*(5/4 - x)**(3/2))
        >>> funk_hecke(poisson_kernel(0.25), 2)  # r^2
        0.0625
        >>> poisson_kernel(0.5, at=1.0)  # (1 + r) / (4π (1 - r)²)
        0.477464829275686
    """
    _check_numeric_parameter(r, "r", at)
    r = _check_radius(r)
    if isinstance(r, Basic):
        expr = (1 - r**2) / (4 * pi * (1 - 2 * r * X + r**2) ** Rational(3, 2))
        if at is None:
            return expr
        return poisson_kernel(float(r), at=at)
    radius = float(r)

    def kernel(t: Any) -> Any:
        t = np.asarray(t, dtype=float)
        return (1 - radius**2) / (4 * math.pi * (1 - 2 * radius * t + radius**2) ** 1.5)

    if at is None:
        return kernel
    points, is_scalar = as_points(at, "at")
    values = kernel(points)
    return float(values) if is_scalar else values


@overload
def heat_kernel(
    tau: float, /, *, at: None = ..., nmax: SupportsIndex | None = ...
) -> _NumericKernel: ...
@overload
def heat_kernel(
    tau: Basic, /, *, at: None = ..., nmax: SupportsIndex | None = ...
) -> Expr: ...
@overload
def heat_kernel(
    tau: float | Basic, /, *, at: float, nmax: SupportsIndex | None = ...
) -> float: ...
@overload
def heat_kernel(
    tau: float | Basic, /, *, at: ArrayLike, nmax: SupportsIndex | None = ...
) -> float | NDArray[np.float64]: ...
def heat_kernel(tau: Any, /, *, at: Any = None, nmax: SupportsIndex | None = None) -> Any:
    """
    Heat kernel of the unit sphere, ``Σ_{n=0}^{nmax} (2n+1)/(4π) e^{-n(n+1)τ} P_n(t)``.

    ``u(τ, ξ) = ∫ K_τ(ξ·η) g(η) dσ(η)`` solves the heat equation ``∂u/∂τ = Δ_S u``
    with ``u(0) = g``; the Funk-Hecke eigenvalues are ``λ_n = e^{-n(n+1)τ}`` (exactly,
    for ``n <= nmax``; 0 beyond the truncation).

    Args:
        tau (float, sympy expression): Positional-only. The time, ``0 < τ < ∞``.
        at (float, array-like, None): Keyword-only. The values of ``t = ξ·η``. If None,
            return a sympy expression in ``x`` if ``tau`` is a sympy object, or a
            numpy-vectorized callable otherwise. Needs a numeric ``tau``
            (``TypeError`` for a symbol).
        nmax (int, None): Keyword-only. The truncation degree. Default: the smallest
            degree with ``e^{-n(n+1)τ} < 1e-17`` (required for a symbolic ``tau``).

    Returns:
        A sympy expression, a callable ``f(t)``, a ``float`` or a float array.

    Examples:
        >>> from sympy import Integer
        >>> heat_kernel(Integer(1), nmax=1)
        3*x*exp(-2)/(4*pi) + 1/(4*pi)
        >>> round(funk_hecke(heat_kernel(0.5), 1), 12)  # e^{-2·0.5}
        0.367879441171
    """
    _check_numeric_parameter(tau, "tau", at)
    symbolic = isinstance(tau, Basic) and not tau.is_number
    if not symbolic:
        if not (float(tau) > 0 and math.isfinite(float(tau))):
            raise ValueError(f"tau must be positive and finite, got {tau!r}")
    if nmax is None:
        if symbolic:
            raise ValueError("nmax is required for a symbolic tau")
        # e^{-n(n+1)τ} < 1e-17  <=>  n(n+1) > 17 ln(10) / τ
        bound = 17 * math.log(10) / float(tau)
        degree = math.ceil((-1 + math.sqrt(1 + 4 * bound)) / 2)
    else:
        degree = as_degree(nmax)
    if isinstance(tau, Basic):
        tau_s = sympify(tau)
        expr: Expr = Integer(0)
        for k in range(degree + 1):
            expr += _zonal_constant(k) * exp(-k * (k + 1) * tau_s) * legendre(k)
        if at is None:
            return expr
    time = float(tau)
    weights = np.array(
        [
            (2 * k + 1) / (4 * math.pi) * math.exp(-k * (k + 1) * time)
            for k in range(degree + 1)
        ]
    )

    def kernel(t: Any) -> Any:
        t = np.asarray(t, dtype=float)
        return np.tensordot(weights, _numeric.legendre_p_rows(degree, t), axes=(0, 0))

    if at is None:
        return kernel
    points, is_scalar = as_points(at, "at")
    values = kernel(points)
    return float(values) if is_scalar else values
