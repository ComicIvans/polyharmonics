"""Harmonic polynomials, solid harmonics and the Fischer decomposition.

Spherical harmonics are the restrictions to the unit sphere of the *harmonic
homogeneous polynomials*: the polynomials ``h`` in the Cartesian variables with
``Δh = 0``. The space ``H_n`` of those of degree ``n`` has dimension ``2n + 1`` in three
variables (:func:`dim_harmonic`), and the regular solid harmonics
``R_n^m = r^n Y_n^m(θ, φ)``, ``-n <= m <= n``, are a basis of it
(:func:`solid_harmonic`, :func:`harmonic_polynomial_basis`).

Every polynomial ``p`` splits in a unique way as

    ``p = h_0 + |x|^2 h_1 + |x|^4 h_2 + ...``

with harmonic ``h_k`` (the Fischer or Gauss decomposition,
:func:`fischer_decomposition`). If ``p`` is homogeneous of degree ``n``, ``h_k`` is
homogeneous of degree ``n - 2k``. On the unit sphere ``|x| = 1``, so the decomposition
is the exact and finite expansion of ``p`` in spherical harmonics:
:func:`project_onto_harmonics` returns its component of degree ``n``.

The functions work with exact sympy expressions in the Cartesian symbols :data:`X`,
:data:`Y` and :data:`Z` of this module (declared real). They are different from the
symbol ``x = cos θ`` of :mod:`polyharmonics.symbols`, the variable of the Legendre
functions; for that reason passing an expression in ``x``, ``θ`` or ``φ`` raises
``ValueError``, and so does any other symbol named ``x, y, z, X, Y, Z`` (such as those
of ``sympy.abc``), which would otherwise be silently taken as a constant. Most
functions accept ``vars=`` (a sequence of symbols) to work in another set of
variables, whose length is the dimension ``d`` (3 by default). Strings are read with
``x, y, z`` and ``X, Y, Z`` meaning :data:`X`, :data:`Y`, :data:`Z`.

Examples:
    >>> from polyharmonics.harmonic_polynomials import X, Y, Z
    >>> fischer_decomposition(X**2)
    {0: 2*X**2/3 - Y**2/3 - Z**2/3, 1: 1/3}
    >>> solid_harmonic(1, 1, real=True)
    X
    >>> is_harmonic(X*Y*Z)
    True
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import Any, Literal, SupportsIndex, cast, overload

import numpy as np
from numpy.typing import ArrayLike
from sympy import (
    Basic,
    Dummy,
    Expr,
    I,
    Integer,
    Poly,
    Rational,
    Symbol,
    diff,
    expand,
    factor_terms,
    simplify,
    sympify,
)
from sympy.polys.polyerrors import PolynomialError

from ._validation import as_degree, as_int
from .conventions import (
    NORMALIZATIONS,
    Norm,
    check_csphase,
    check_real,
    csphase_factor,
    harmonic_normalization,
)
from .spherical_harmonics import spherical_harmonic
from .symbols import X, Y, Z
from .symbols import phi as _PHI
from .symbols import th as _TH
from .symbols import x as _LEGENDRE_X

__all__ = [
    "X",
    "Y",
    "Z",
    "SolidNorm",
    "laplacian",
    "is_harmonic",
    "dim_harmonic",
    "solid_harmonic",
    "harmonic_polynomial_basis",
    "fischer_decomposition",
    "project_onto_harmonics",
    "kelvin_transform",
]


#: Normalization of the solid harmonics: the :data:`~polyharmonics.conventions.Norm`
#: values plus ``"racah"`` (``sqrt(4π/(2n+1)) r^n Y_n^m``, the same factor as
#: ``"schmidt"``).
SolidNorm = Literal["racah", "unnormalized", "orthonormal", "4pi", "schmidt"]

_CARTESIAN: tuple[Symbol, Symbol, Symbol] = (X, Y, Z)
_SPHERICAL_SYMBOLS = frozenset({_LEGENDRE_X, _TH, _PHI})
# Names accepted when a polynomial is given as a string (e.g. from the command line).
_STRING_LOCALS = {"X": X, "Y": Y, "Z": Z, "x": X, "y": Y, "z": Z}


# --------------------------------------------------------------------------------------
# Validation helpers
# --------------------------------------------------------------------------------------


def _check_vars(
    vars: Sequence[Symbol] | None, size: int | None = None
) -> tuple[Symbol, ...]:
    """Validate ``vars`` (default ``(X, Y, Z)``): distinct sympy symbols."""
    if vars is None:
        return _CARTESIAN
    if isinstance(vars, (str, Basic)) or not isinstance(vars, Sequence):
        raise TypeError("vars must be a sequence of sympy symbols, e.g. (X, Y, Z)")
    gens = tuple(vars)
    if not gens or not all(isinstance(v, Symbol) for v in gens):
        raise TypeError("vars must be a non-empty sequence of sympy symbols")
    if len(set(gens)) != len(gens):
        raise ValueError("vars must not repeat a symbol")
    if size is not None and len(gens) != size:
        raise ValueError(f"vars must have {size} symbols, got {len(gens)}")
    return gens


def _as_expr(p: object, gens: tuple[Symbol, ...], default: bool) -> Expr:
    """Convert ``p`` (sympy expression, number or string) to a sympy expression."""
    if isinstance(p, bool):
        raise TypeError("p must be a sympy expression, a number or a string, got a bool")
    if isinstance(p, str):
        local = dict(_STRING_LOCALS) if default else {}
        local.update({v.name: v for v in gens})
        expr = sympify(p, locals=local)
    else:
        try:
            expr = sympify(p, strict=True)
        except Exception:
            raise TypeError(
                f"p must be a sympy expression, a number or a string, got {p!r}"
            ) from None
    if not isinstance(expr, Expr):
        raise TypeError(f"p must be a scalar sympy expression, got {expr!r}")
    if default:
        if expr.free_symbols & _SPHERICAL_SYMBOLS:
            raise ValueError(
                "p contains the Legendre variable x = cos θ or the angles θ, φ of "
                "polyharmonics.symbols; harmonic polynomials use the Cartesian symbols "
                "X, Y, Z of polyharmonics.harmonic_polynomials (or pass vars=...)"
            )
        # A user's own x, y, z (e.g. from sympy.abc) would otherwise be silently taken
        # as constant coefficients, giving wrong answers (Δ(x**2) = 0).
        foreign = sorted(
            str(s)
            for s in expr.free_symbols
            if isinstance(s, Symbol) and s.name in _STRING_LOCALS and s not in _CARTESIAN
        )
        if foreign:
            raise ValueError(
                f"p contains the symbol(s) {', '.join(foreign)}, which are not the "
                "Cartesian variables of this module and would be taken as constants; "
                "use X, Y, Z from polyharmonics.harmonic_polynomials or pass "
                "vars=(x, y, z) with your own symbols"
            )
    return expr


def _prepare(p: object, vars: Sequence[Symbol] | None) -> tuple[Expr, tuple[Symbol, ...]]:
    gens = _check_vars(vars)
    # An explicit vars=(X, Y, Z) behaves like the default (same checks, same strings).
    return _as_expr(p, gens, gens == _CARTESIAN), gens


def _to_poly(expr: Expr, gens: tuple[Symbol, ...]) -> Poly:
    try:
        poly = Poly(expr, *gens)
    except PolynomialError:
        raise ValueError(
            f"p must be a polynomial in {', '.join(map(str, gens))}, got {expr}"
        ) from None
    return poly.to_field() if poly.domain.has_assoc_Field else poly


def _try_poly(expr: Expr, gens: tuple[Symbol, ...]) -> Poly | None:
    try:
        return _to_poly(expr, gens)
    except ValueError:
        return None


def _check_solid_normalization(normalization: object) -> SolidNorm:
    if normalization == "racah" or (
        isinstance(normalization, str) and normalization in NORMALIZATIONS
    ):
        return cast(SolidNorm, normalization)
    raise ValueError(
        "normalization must be one of 'racah', "
        f"{', '.join(map(repr, NORMALIZATIONS))}, got {normalization!r}"
    )


# --------------------------------------------------------------------------------------
# Polynomial kernels (sympy Poly)
# --------------------------------------------------------------------------------------


def _poly_laplacian(poly: Poly) -> Poly:
    result = poly.zero
    for g in poly.gens:
        result = result + poly.diff(g).diff(g)
    return result


def _homogeneous_parts(poly: Poly) -> dict[int, Poly]:
    """Split ``poly`` by total degree (only the nonzero parts)."""
    terms: dict[int, dict[tuple[int, ...], object]] = {}
    for monom, coeff in poly.terms():
        terms.setdefault(sum(monom), {})[monom] = coeff
    return {
        degree: Poly.from_dict(part, *poly.gens, domain=poly.domain)
        for degree, part in sorted(terms.items())
    }


def _radius_squared(poly: Poly) -> Poly:
    return Poly(sum(g**2 for g in poly.gens), *poly.gens, domain=poly.domain)


def _harmonic_part(q: Poly, n: int, rsq: Poly) -> Poly:
    """Projection of the homogeneous ``q`` of degree ``n`` onto ``H_n``.

    Closed form (Axler, Bourdon & Ramey, *Harmonic Function Theory*, Thm. 5.18)::

        π(q) = Σ_j (-1)^j |x|^{2j} Δ^j q / (2^j j! Π_{i=1}^{j} (d + 2n - 2 - 2i))
    """
    d = len(q.gens)
    result = q
    lap = q
    rpow = rsq**0
    denominator = 1
    for j in range(1, n // 2 + 1):
        lap = _poly_laplacian(lap)
        if lap.is_zero:
            break
        rpow = rpow * rsq
        denominator *= -2 * j * (d + 2 * n - 2 - 2 * j)
        result = result + (lap * rpow).mul_ground(
            q.domain.convert(Rational(1, denominator))
        )
    return result


def _chop(poly: Poly, tolerance: float) -> Poly:
    """Drop the coefficients of ``poly`` with absolute value at most ``tolerance``."""
    kept = {
        monom: coeff for monom, coeff in poly.terms() if abs(complex(coeff)) > tolerance
    }
    return Poly.from_dict(kept, *poly.gens, domain=poly.domain)


def _noise_tolerance(poly: Poly) -> float | None:
    """Rounding-noise threshold for a floating-point domain (None if exact).

    ``64 ε`` times the largest coefficient, with ``ε`` the machine epsilon of the
    domain's precision. Only plain real or complex floating-point domains (``RR``,
    ``CC``) are chopped: with other symbols in the coefficients (``RR[a]``) there is
    no single scale to compare with, and the pieces are returned as computed.
    """
    domain = poly.domain
    if domain.is_Exact or not (domain.is_RR or domain.is_CC):
        return None
    eps = 2.0 ** (1 - int(getattr(domain, "precision", 53)))
    scale = max((abs(complex(c)) for c in poly.coeffs()), default=0.0)
    return 64 * eps * scale


def _fischer_pieces(poly: Poly) -> dict[tuple[int, int], Poly]:
    """Fischer pieces ``(k, degree) -> h`` with ``poly = Σ |x|^{2k} h``."""
    pieces: dict[tuple[int, int], Poly] = {}
    if poly.is_zero:
        return pieces
    rsq = _radius_squared(poly)
    exact = poly.domain.is_Exact
    for degree, q in _homogeneous_parts(poly).items():
        # With floating-point coefficients, the pieces and quotients carry rounding
        # noise of order ε times the size of this homogeneous part: chop it, so that
        # e.g. 1.0*r**6 gives {3: 1.0} and not spurious pieces of size 1e-16.
        tolerance = _noise_tolerance(q)
        k = 0
        while not q.is_zero:
            h = _harmonic_part(q, degree - 2 * k, rsq)
            if tolerance is not None:
                h = _chop(h, tolerance)
            if not h.is_zero:
                pieces[(k, degree - 2 * k)] = h
            q, remainder = (q - h).div(rsq)
            # The remainder is exactly 0 by the theory; with floating-point coefficients
            # (an inexact domain) it is only rounding noise, which is dropped.
            if exact and not remainder.is_zero:  # pragma: no cover
                raise ArithmeticError("the Fischer remainder is not divisible by |x|^2")
            if tolerance is not None:
                q = _chop(q, tolerance)
            k += 1
    return pieces


# --------------------------------------------------------------------------------------
# Public functions
# --------------------------------------------------------------------------------------


def laplacian(p: Expr | str | float, /, *, vars: Sequence[Symbol] | None = None) -> Expr:
    """Laplacian ``Δp = Σ_i ∂²p/∂x_i²`` in the Cartesian variables.

    Args:
        p: A sympy expression (a polynomial or not), a number, or a string such as
            ``"x**2*y"`` (``x, y, z`` are read as :data:`X`, :data:`Y`, :data:`Z`).
        vars: The variables (default ``(X, Y, Z)``).

    Returns:
        The Laplacian, expanded if ``p`` is a polynomial in ``vars``.

    Examples:
        >>> laplacian(X**2 * Y + Z**4)
        2*Y + 12*Z**2
        >>> from sympy import symbols
        >>> u, v = symbols("u v", real=True)
        >>> laplacian(u**3 - 3*u*v**2, vars=(u, v))
        0
    """
    expr, gens = _prepare(p, vars)
    poly = _try_poly(expr, gens)
    if poly is not None:
        return cast(Expr, _poly_laplacian(poly).as_expr())
    return cast(Expr, sum((diff(expr, g, 2) for g in gens), Integer(0)))


def is_harmonic(p: Expr | str | float, /, *, vars: Sequence[Symbol] | None = None) -> bool:
    """True if ``Δp = 0``.

    For polynomials the test is exact. For other expressions (such as the irregular
    solid harmonics) the Laplacian is simplified with ``sympy.simplify``, which may fail
    to recognize zero for complicated expressions (then the result is False).

    Examples:
        >>> is_harmonic(X**2 - Y**2)
        True
        >>> is_harmonic(X**2)
        False
        >>> is_harmonic(1 / (X**2 + Y**2 + Z**2) ** Rational(1, 2))
        True
    """
    expr, gens = _prepare(p, vars)
    poly = _try_poly(expr, gens)
    if poly is not None:
        return bool(_poly_laplacian(poly).is_zero)
    lap = sum((diff(expr, g, 2) for g in gens), Integer(0))
    return bool(simplify(lap) == 0)


def dim_harmonic(n: SupportsIndex, d: SupportsIndex = 3, /) -> int:
    """Dimension of the space of harmonic homogeneous polynomials of degree ``n``.

    In ``d`` variables it is ``C(n+d-1, d-1) - C(n+d-3, d-1)``: ``2n + 1`` for
    ``d = 3``, 2 for ``d = 2`` and ``n >= 1``. Both arguments are positional-only;
    :func:`polyharmonics.hyperspherical.dimension_of_harmonics` ``(n, d)`` is the same
    number (with ``d`` required).

    Examples:
        >>> [dim_harmonic(n) for n in range(5)]
        [1, 3, 5, 7, 9]
        >>> [dim_harmonic(n, 2) for n in range(4)]
        [1, 2, 2, 2]
        >>> dim_harmonic(2, 4)
        9
    """
    n = as_degree(n)
    d = as_int(d, "d")
    if d < 1:
        raise ValueError(f"d must be greater than or equal to 1, got {d}")

    def count(degree: int) -> int:  # number of monomials of a given degree
        return math.comb(degree + d - 1, d - 1) if degree >= 0 else 0

    return count(n) - count(n - 2)


def _legendre_derivative_coefficients(n: int, a: int) -> list[Rational]:
    """Coefficients ``c_k`` of ``d^a P_n/dt^a = Σ_k c_k t^{n-a-2k}``."""
    scale = Rational(1, 2**n)
    return [
        scale
        * (-1) ** k
        * math.comb(n, k)
        * math.comb(2 * n - 2 * k, n)
        * math.perm(n - 2 * k, a)
        for k in range((n - a) // 2 + 1)
    ]


def _zonal_factor(n: int, a: int, gens: tuple[Symbol, ...]) -> Expr:
    """``r^{n-a} P_n^{(a)}(z/r)`` as a polynomial in ``x, y, z``."""
    x, y, z = gens
    rsq = x**2 + y**2 + z**2
    return cast(
        Expr,
        sum(
            (
                c * z ** (n - a - 2 * k) * rsq**k
                for k, c in enumerate(_legendre_derivative_coefficients(n, a))
            ),
            Integer(0),
        ),
    )


def _evaluate_solid(
    n: int,
    m: int,
    xyz: ArrayLike,
    kind: str,
    real: bool,
    csphase: bool,
    normalization: Norm,
) -> Any:
    """Numeric solid harmonic at Cartesian points (``xyz`` with last axis of size 3).

    Uses the stable recurrences of :func:`~polyharmonics.spherical_harmonic` for the
    angular part and multiplies by ``r^n`` (or ``r^{-n-1}``): the expanded polynomial
    is not used, because its coefficients grow fast and cancel at moderate degree.
    """
    if isinstance(xyz, (bool, np.bool_, str, bytes)):
        raise TypeError("xyz must be an array of real numbers with last axis of size 3")
    points = np.asarray(xyz)
    if points.dtype.kind not in "iuf" or points.ndim == 0 or points.shape[-1] != 3:
        raise TypeError(
            "xyz must be an array of real numbers with last axis of size 3, "
            f"got shape {points.shape} and dtype {points.dtype}"
        )
    points = points.astype(float)
    x, y, z = points[..., 0], points[..., 1], points[..., 2]
    rho = np.hypot(x, y)
    r = np.hypot(rho, z)
    # arctan2 keeps full relative accuracy near the poles (arccos(z/r) does not); at
    # the origin it gives θ = φ = 0, where r^n = 0 for n > 0.
    theta = np.arctan2(rho, z)
    phi = np.arctan2(y, x)
    angular = np.asarray(
        spherical_harmonic(
            n, m, theta, phi, real=real, csphase=csphase, normalization=normalization
        )
    )
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        radial = r**n if kind == "regular" else r ** (-n - 1.0)
        values = angular * radial
    if points.ndim == 1:
        return float(values) if real else complex(values)
    return values


@overload
def solid_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    xyz: None = ...,
    *,
    kind: Literal["regular", "irregular"] = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: SolidNorm = ...,
    vars: Sequence[Symbol] | None = ...,
) -> Expr: ...
@overload
def solid_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    xyz: ArrayLike,
    *,
    kind: Literal["regular", "irregular"] = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: SolidNorm = ...,
    vars: None = ...,
) -> np.ndarray | float | complex: ...
def solid_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    xyz: ArrayLike | None = None,
    *,
    kind: Literal["regular", "irregular"] = "regular",
    real: bool = False,
    csphase: bool = False,
    normalization: SolidNorm = "racah",
    vars: Sequence[Symbol] | None = None,
) -> Expr | np.ndarray | float | complex:
    """Regular ``r^n Y_n^m`` or irregular ``r^{-n-1} Y_n^m`` solid harmonic.

    The regular solid harmonic is returned as an exact, expanded polynomial in
    :data:`X`, :data:`Y`, :data:`Z`, homogeneous of degree ``n`` and harmonic: with
    ``a = |m|`` and no Condon-Shortley phase,
    ``r^n P_n^a(cos θ) e^{±iaφ} = (X ± iY)^a r^{n-a} P_n^{(a)}(Z/r)``, which only has
    even powers of ``r``. The irregular one is ``R_n^m / r^{2n+1}``, harmonic away from
    the origin (it is the Kelvin transform of ``R_n^m``, :func:`kelvin_transform`).

    The angular part follows the conventions of
    :func:`~polyharmonics.spherical_harmonic` and
    :func:`~polyharmonics.real_spherical_harmonic` (see
    :mod:`polyharmonics.conventions`): with ``normalization="orthonormal"`` the
    restriction to the unit sphere ``(X, Y, Z) = (sin θ cos φ, sin θ sin φ, cos θ)`` is
    exactly ``spherical_harmonic(n, m)``.

    With ``xyz`` the solid harmonic is evaluated numerically at Cartesian points. The
    angular part comes from the stable recurrences of
    :func:`~polyharmonics.spherical_harmonic` at ``θ = atan2(sqrt(x²+y²), z)``,
    ``φ = atan2(y, x)``, times ``r^n`` (or ``r^{-n-1}``); the expanded polynomial is
    not used, since its large alternating coefficients lose accuracy (and overflow
    ``lambdify``) at moderate degree. The irregular harmonic is infinite or nan at the
    origin.

    Args:
        n: Degree, ``n >= 0``.
        m: Order, ``|m| <= n``.
        xyz: Optional Cartesian points, an array of real numbers whose last axis has
            size 3 (a single point ``(x, y, z)`` or shape ``(..., 3)``).
        kind: ``"regular"`` (default) or ``"irregular"``.
        real: If True, the real (tesseral) harmonics: ``Re`` of ``(X + iY)^m`` for
            ``m > 0`` and ``Im`` of ``(X + iY)^{|m|}`` for ``m < 0``, with the factors of
            :func:`~polyharmonics.real_spherical_harmonic`.
        csphase: If True, multiply by the Condon-Shortley phase ``(-1)^m``.
        normalization: ``"racah"`` (default): ``sqrt(4π/(2n+1)) r^n Y_n^m``, so that
            ``R_n^0 = r^n P_n(cos θ)`` and ``R_n^0(0, 0, 1) = 1`` (the multipole
            convention of Helgaker et al.; it equals the ``"schmidt"`` factor), or any
            :data:`~polyharmonics.conventions.Norm` value.
        vars: The three Cartesian symbols (default ``(X, Y, Z)``); only for the
            symbolic form.

    Returns:
        A sympy expression if ``xyz`` is None. Otherwise the values at the points: a
        ``float`` (``real=True``) or ``complex`` for a single point, else an array of
        shape ``xyz.shape[:-1]``.

    Examples:
        >>> solid_harmonic(2, 0)
        -X**2/2 - Y**2/2 + Z**2
        >>> solid_harmonic(1, 1)
        sqrt(2)*X/2 + sqrt(2)*I*Y/2
        >>> solid_harmonic(2, 1, real=True)
        sqrt(3)*X*Z
        >>> solid_harmonic(1, 0, normalization="orthonormal")
        sqrt(3)*Z/(2*sqrt(pi))
        >>> solid_harmonic(1, 0, kind="irregular")
        Z/(X**2 + Y**2 + Z**2)**(3/2)
        >>> round(solid_harmonic(2, 0, (0.0, 0.0, 2.0), real=True), 12)
        4.0
        >>> solid_harmonic(2, 1, [[1.0, 0.0, 1.0], [0.0, 1.0, 1.0]], real=True).round(12)
        array([1.73205081, 0.        ])
    """
    n = as_degree(n)
    m = as_int(m, "m")
    if abs(m) > n:
        raise ValueError(f"the order must satisfy |m| <= n, got n={n}, m={m}")
    if kind not in ("regular", "irregular"):
        raise ValueError(f"kind must be 'regular' or 'irregular', got {kind!r}")
    real = check_real(real)
    csphase = check_csphase(csphase)
    norm = _check_solid_normalization(normalization)
    library_norm: Norm = "schmidt" if norm == "racah" else norm
    if xyz is not None:
        if vars is not None:
            raise TypeError("vars only applies to the symbolic form (xyz=None)")
        return _evaluate_solid(n, m, xyz, kind, real, csphase, library_norm)
    gens = _check_vars(vars, size=3)
    x, y, _ = gens

    a = abs(m)
    zonal = _zonal_factor(n, a, gens)
    sign = csphase_factor(m, csphase)
    if real:
        # Re and Im of (x + iy)^a as explicit binomial sums.
        parity = 0 if m >= 0 else 1
        trig = sum(
            (
                (-1) ** (j // 2) * math.comb(a, j) * x ** (a - j) * y**j
                for j in range(parity, a + 1, 2)
            ),
            Integer(0),
        )
        factor = sign * harmonic_normalization(n, a, library_norm, real=True)
    else:
        trig = (x + I * y) ** a if m >= 0 else (x - I * y) ** a
        factor = sign * harmonic_normalization(n, m, library_norm)
        if m < 0:
            # r^n P_n^{-a} e^{-iaφ} = (-1)^a (n-a)!/(n+a)! (x - iy)^a r^{n-a} P_n^{(a)}.
            factor *= (-1) ** a * Rational(math.factorial(n - a), math.factorial(n + a))
    regular = cast(Expr, expand(factor * expand(trig * zonal)))
    if kind == "regular":
        return regular
    rsq = sum((g**2 for g in gens), Integer(0))
    return cast(Expr, regular * rsq ** Rational(-(2 * n + 1), 2))


def harmonic_polynomial_basis(
    n: SupportsIndex,
    /,
    *,
    real: bool = True,
    csphase: bool = False,
    normalization: SolidNorm = "racah",
    vars: Sequence[Symbol] | None = None,
) -> list[Expr]:
    """Basis of the harmonic homogeneous polynomials of degree ``n`` in ``X, Y, Z``.

    The ``2n + 1`` regular solid harmonics ``R_n^m`` for ``m = -n, ..., n`` (in that
    order), real by default; see :func:`solid_harmonic` for the options. With
    ``normalization="orthonormal"`` their restrictions to the unit sphere are
    orthonormal.

    Examples:
        >>> harmonic_polynomial_basis(1)
        [Y, Z, X]
        >>> len(harmonic_polynomial_basis(4)) == dim_harmonic(4)
        True
    """
    n = as_degree(n)
    return [
        solid_harmonic(
            n, m, real=real, csphase=csphase, normalization=normalization, vars=vars
        )
        for m in range(-n, n + 1)
    ]


def fischer_decomposition(
    p: Expr | str | float, /, *, vars: Sequence[Symbol] | None = None
) -> dict[int, Expr]:
    """Fischer (Gauss) decomposition ``p = Σ_k |x|^{2k} h_k`` with harmonic ``h_k``.

    The decomposition exists and is unique for every polynomial ``p``. If ``p`` is
    homogeneous of degree ``n``, each ``h_k`` is homogeneous of degree ``n - 2k``; in
    general ``h_k`` is the sum of the pieces of every homogeneous part of ``p``.
    Restricted to the unit sphere, ``p = Σ_k h_k``: an exact and finite expansion in
    spherical harmonics. The computation is exact (sympy polynomial arithmetic) and uses
    the closed-form projection onto harmonics of Axler, Bourdon & Ramey, *Harmonic
    Function Theory*, Thm. 5.18.

    Args:
        p: A polynomial in ``vars`` (sympy expression, number or string; coefficients
            may contain other symbols).
        vars: The variables (default ``(X, Y, Z)``); ``d = len(vars)``.

    Returns:
        A dict ``k -> h_k`` with the nonzero pieces only, in increasing ``k`` (empty for
        ``p = 0``). With floating-point coefficients, coefficients below ``64 ε`` times
        the largest coefficient of their homogeneous part of ``p`` are rounding noise
        and are dropped (only for plain float or complex coefficients, not when they
        also contain other symbols).

    Raises:
        ValueError: if ``p`` is not a polynomial in ``vars``.

    Examples:
        >>> fischer_decomposition(X**2)
        {0: 2*X**2/3 - Y**2/3 - Z**2/3, 1: 1/3}
        >>> fischer_decomposition(X**2 + Y**2 + Z**2)
        {1: 1}
        >>> fischer_decomposition(X*Y + 3)
        {0: X*Y + 3}
    """
    expr, gens = _prepare(p, vars)
    total: dict[int, Poly] = {}
    for (k, _), h in _fischer_pieces(_to_poly(expr, gens)).items():
        total[k] = total[k] + h if k in total else h
    return {k: cast(Expr, h.as_expr()) for k, h in sorted(total.items()) if not h.is_zero}


def project_onto_harmonics(
    p: Expr | str | float,
    n: SupportsIndex | None = None,
    /,
    *,
    vars: Sequence[Symbol] | None = None,
) -> Expr:
    """Component of degree ``n`` of ``p`` in the spherical-harmonic expansion.

    Returns the harmonic homogeneous polynomial ``h`` of degree ``n`` whose restriction
    to the unit sphere is the orthogonal projection (in ``L²`` of the sphere) of the
    restriction of ``p`` onto the spherical harmonics of degree ``n``: the sum of the
    Fischer pieces of degree ``n`` of every homogeneous part of ``p``.

    If ``n`` is omitted, ``p`` must be homogeneous and ``n`` is its degree: then the
    result is the projection of ``p`` onto the harmonic polynomials of its own degree,
    ``π(p) = Σ_j (-1)^j |x|^{2j} Δ^j p / (2^j j! Π_{i=1}^{j} (d + 2n - 2 - 2i))``.

    Examples:
        >>> project_onto_harmonics(X**2)
        2*X**2/3 - Y**2/3 - Z**2/3
        >>> project_onto_harmonics(X**2, 0)
        1/3
        >>> project_onto_harmonics(X**3 + X, 1)
        8*X/5
    """
    expr, gens = _prepare(p, vars)
    poly = _to_poly(expr, gens)
    if n is None:
        if poly.is_zero:
            return Integer(0)
        if not poly.is_homogeneous:
            raise ValueError("p is not homogeneous: give the degree n explicitly")
        n = poly.total_degree()
    else:
        n = as_degree(n)
    pieces = [h for (_, degree), h in _fischer_pieces(poly).items() if degree == n]
    if not pieces:
        return Integer(0)
    result = pieces[0]
    for h in pieces[1:]:
        result = result + h
    return cast(Expr, result.as_expr())


def kelvin_transform(
    f: Expr | str | float, /, *, vars: Sequence[Symbol] | None = None
) -> Expr:
    """Kelvin transform ``K[f](x) = |x|^{2-d} f(x / |x|^2)``.

    ``K`` maps functions harmonic in a domain to functions harmonic in its inversion
    in the unit sphere, is an involution (``K[K[f]] = f``) and equals the identity on
    the unit sphere. In three variables it sends the regular solid harmonic
    ``R_n^m`` to the irregular one ``R_n^m / r^{2n+1}``.

    A polynomial is transformed homogeneous part by homogeneous part,
    ``K[f_N] = |x|^{2-d-2N} f_N``. Other expressions are transformed by substitution;
    powers of ``|x|`` are combined but the result is not otherwise simplified.

    Examples:
        >>> kelvin_transform(Z)
        Z/(X**2 + Y**2 + Z**2)**(3/2)
        >>> kelvin_transform(1)
        1/sqrt(X**2 + Y**2 + Z**2)
        >>> kelvin_transform(kelvin_transform(X*Y))
        X*Y
    """
    expr, gens = _prepare(f, vars)
    d = len(gens)
    rsq = sum((g**2 for g in gens), Integer(0))
    poly = _try_poly(expr, gens)
    if poly is not None:
        return cast(
            Expr,
            sum(
                (
                    part.as_expr() * rsq ** Rational(2 - d - 2 * degree, 2)
                    for degree, part in _homogeneous_parts(poly).items()
                ),
                Integer(0),
            ),
        )
    # f(t x) with a positive dummy t, so that |t x| = t |x| (factor_terms pulls t out of
    # the sums), then t = 1 / |x|^2.
    t = Dummy("t", positive=True)
    scaled = factor_terms(expr.subs({g: t * g for g in gens}, simultaneous=True))
    return cast(Expr, scaled.subs(t, 1 / rsq) * rsq ** Rational(2 - d, 2))
