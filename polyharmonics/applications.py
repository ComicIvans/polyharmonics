"""Solved applications: angular momentum, boundary value problems and classic expansions.

This module turns the building blocks of the library into the canonical problems of a
course on mathematical methods, electromagnetism or quantum mechanics. Every function
has an exact symbolic form (sympy) and a numeric one (pass the evaluation points).
The conventions are those of the library: the orthonormal ``Y_n^m`` of
:func:`~polyharmonics.spherical_harmonic` *without* the Condon-Shortley phase
(``Y_lib = (-1)^m Y_CS``, ``Y_n^{-m} = (-1)^m conj(Y_n^m)``) and the real ``S_n^m`` of
:func:`~polyharmonics.real_spherical_harmonic`.

Angular momentum (``ħ = 1``)
    :func:`angular_momentum` applies ``L_z = -i ∂_φ``,
    ``L_± = e^{±iφ} (±∂_θ + i cot θ ∂_φ)``, ``L_x = (L_+ + L_-)/2``,
    ``L_y = (L_+ - L_-)/(2i)`` and ``L² = -(∂_θ² + cot θ ∂_θ + ∂_φ²/sin²θ)`` to a sympy
    expression in θ and φ (or to the coefficients of an
    :class:`~polyharmonics.expansion.SHCoeffs`); :func:`laplace_beltrami` is
    ``Δ_S = -L²``. On the library's harmonics

    ``L_z Y_n^m = m Y_n^m``, ``L² Y_n^m = n(n+1) Y_n^m``,

    ``L_± Y_n^m = -sqrt((n∓m)(n±m+1)) Y_n^{m±1}``.

    The **minus sign** is the price of dropping the Condon-Shortley phase: with
    ``Y_CS^m = (-1)^m Y_lib^m`` the textbook relation
    ``L_± Y_CS^m = +sqrt(...) Y_CS^{m±1}`` becomes
    ``(-1)^m L_± Y_lib^m = (-1)^{m±1} sqrt(...) Y_lib^{m±1}``. See
    :func:`ladder_coefficient` and :func:`angular_momentum_matrix`.

Boundary value problems
    :func:`dirichlet_ball` solves Laplace's equation inside (or outside) the sphere of
    radius ``a`` with boundary values ``f(θ, φ) = Σ f_nm Y_n^m``:
    ``u = Σ (r/a)^n f_nm Y_n^m`` (interior) or ``u = Σ (a/r)^{n+1} f_nm Y_n^m``
    (exterior, vanishing at infinity). :func:`poisson_integral` is the same solution
    written as the Poisson integral, for boundary data that is not band-limited.
    :func:`heat_sphere` solves the heat equation ``∂_t u = κ Δ_S u / a²`` on the sphere:
    ``u = Σ e^{-n(n+1) κ t / a²} f_nm Y_n^m``.

Multipole expansions (Gaussian units, Jackson §4.1)
    :func:`multipole_moments` returns ``q_nm = Σ_i q_i r_i^n conj(Y_n^m(r̂_i))`` of point
    charges (or ``∫ ρ r^n conj(Y_n^m) d³x`` of a charge density) and
    :func:`multipole_potential` the potential
    ``Φ = Σ 4π/(2n+1) q_nm Y_n^m(θ, φ) / r^{n+1}`` (valid outside the charges). Since
    ``q_nm`` carries ``conj(Y)`` and ``Φ`` carries ``Y``, the potential does not depend
    on the phase convention, but the moments do: here ``q_10 = sqrt(3/4π) p_z`` and
    ``q_11 = +sqrt(3/8π) (p_x - i p_y)`` (Jackson's value, with Condon-Shortley phase,
    has a minus sign). :func:`inverse_distance_expansion` is the generating function
    ``1/|x - x'| = Σ r_<^n / r_>^{n+1} P_n(cos γ)`` and its form with the addition
    theorem ``P_n(cos γ) = 4π/(2n+1) Σ_m conj(Y_n^m(x̂')) Y_n^m(x̂)``.

Plane waves
    :func:`plane_wave_expansion` is Rayleigh's expansion
    ``e^{ik·x} = 4π Σ_l i^l j_l(kr) Σ_m conj(Y_l^m(k̂)) Y_l^m(x̂)
    = Σ_l i^l (2l+1) j_l(kr) P_l(k̂·x̂)`` (DLMF 10.60.7), with the spherical Bessel
    functions ``j_l`` (:class:`sympy.jn`; numerically scipy's ``spherical_jn`` if SciPy
    is installed, mpmath otherwise).

Hydrogen-like atoms (atomic units, ``ħ = m_e = e = 4πε_0 = 1``)
    :func:`hydrogen_orbital` is ``ψ_nlm = R_nl(r) Y_l^m(θ, φ)`` with
    ``R_nl = sqrt((2Z/n)³ (n-l-1)!/(2n (n+l)!)) e^{-ρ/2} ρ^l L_{n-l-1}^{(2l+1)}(ρ)``,
    ``ρ = 2Zr/n`` (:func:`hydrogen_radial`, with the modern generalized Laguerre
    polynomials of :func:`sympy.assoc_laguerre`), so ``ψ_lib = (-1)^m`` the ``Psi_nlm``
    of :mod:`sympy.physics.hydrogen`. With ``real=True`` the angular part is
    ``S_l^m``, the real orbitals of chemistry (:func:`orbital_label`: ``p_x`` is
    ``m = 1``, ``d_xy`` is ``m = -2``...). The energy is
    :func:`hydrogen_energy` ``E_n = -Z²/(2n²)``.

Symbols
    The symbolic results use the radius :data:`r`, the time :data:`t`, the wave number
    :data:`k` and, for a second point, :data:`r_p`, :data:`th_p`, :data:`phi_p`, besides
    the angles :data:`~polyharmonics.symbols.th` and :data:`~polyharmonics.symbols.phi`.

References: Jackson, *Classical Electrodynamics* (3rd ed.), §3.6, §4.1;
Griffiths, *Introduction to Quantum Mechanics*, ch. 4; Arfken, Weber & Harris,
*Mathematical Methods for Physicists*, ch. 15-16; Sakurai, *Modern Quantum Mechanics*,
§3.6; DLMF 10.60.7 and 18.12.8; :mod:`sympy.physics.hydrogen`.
"""

from __future__ import annotations

import math
import numbers
from fractions import Fraction
from typing import (
    TYPE_CHECKING,
    Any,
    Callable,
    Literal,
    Mapping,
    NamedTuple,
    SupportsIndex,
    cast,
    get_args,
    overload,
)

import numpy as np
import sympy
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Basic,
    Expr,
    I,
    Integer,
    Matrix,
    Rational,
    Symbol,
    assoc_laguerre,
    cos,
    cot,
    diff,
    exp,
    factorial,
    jn,
    pi,
    sin,
    sqrt,
    sympify,
)
from sympy.polys.polyerrors import BasePolynomialError

from ._validation import as_degree, as_int, as_points
from .symbols import phi as _PHI
from .symbols import th as _TH
from .symbols import x as _X

if TYPE_CHECKING:
    from .expansion import SHCoeffs

__all__ = [
    "r",
    "t",
    "k",
    "r_p",
    "th_p",
    "phi_p",
    "AngularOperator",
    "Region",
    "angular_momentum",
    "laplace_beltrami",
    "ladder_coefficient",
    "angular_momentum_matrix",
    "dirichlet_ball",
    "poisson_integral",
    "heat_sphere",
    "multipole_moments",
    "multipole_potential",
    "inverse_distance_expansion",
    "plane_wave_expansion",
    "hydrogen_radial",
    "hydrogen_orbital",
    "hydrogen_energy",
    "orbital_label",
]

#: Radial coordinate of the symbolic solutions (declared positive).
r = Symbol("r", positive=True)
#: Time of :func:`heat_sphere` (declared nonnegative).
t = Symbol("t", nonnegative=True)
#: Wave number of :func:`plane_wave_expansion` (declared positive).
k = Symbol("k", positive=True)
#: Radius of the second point of :func:`inverse_distance_expansion` (positive).
r_p = Symbol("r'", positive=True)
#: Polar angle of the second point of :func:`inverse_distance_expansion` (real).
th_p = Symbol("θ'", real=True)
#: Azimuth of the second point of :func:`inverse_distance_expansion` (real).
phi_p = Symbol("φ'", real=True)
# Aliases for the functions whose evaluation keywords shadow the symbols.
_R = r
_T = t

#: The operators of :func:`angular_momentum`.
AngularOperator = Literal["Lz", "Lx", "Ly", "L+", "L-", "L2"]
_OPERATORS: tuple[str, ...] = get_args(AngularOperator)
#: Interior or exterior problem.
Region = Literal["interior", "exterior"]
_REGIONS: tuple[str, ...] = get_args(Region)
_FORMS = ("legendre", "harmonics")


# --- validation -------------------------------------------------------------------------


def _check_choice(value: object, name: str, choices: tuple[str, ...]) -> str:
    if not isinstance(value, str) or value not in choices:
        options = ", ".join(repr(c) for c in choices)
        raise ValueError(f"{name} must be one of {options}, got {value!r}")
    return value


def _check_bool(value: object, name: str) -> bool:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a bool, got {value!r}")
    return bool(value)


def _is_symbolic(value: object) -> bool:
    return isinstance(value, Basic) and not value.is_number


def _positive(value: object, name: str) -> Any:
    """A positive number (kept as given) or a sympy expression with free symbols."""
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a positive number, got {value!r}")
    if _is_symbolic(value):
        return value
    try:
        number = float(value)  # type: ignore[arg-type]
    except (TypeError, ValueError):
        raise TypeError(f"{name} must be a positive number, got {value!r}") from None
    if not (number > 0 and math.isfinite(number)):
        raise ValueError(f"{name} must be positive and finite, got {value!r}")
    return value


def _numeric_parameter(value: Any, name: str) -> float:
    if _is_symbolic(value):
        raise TypeError(
            f"numeric evaluation needs a numeric {name}, got the symbolic {value}: "
            "call without the points and substitute into the expression"
        )
    return float(value)


def _resolve_theta(th: Any, theta: Any) -> Any:
    if theta is not None:
        if th is not None:
            raise TypeError("th and theta are aliases: pass only one of them")
        return theta
    return th


class _Points(NamedTuple):
    first: np.ndarray
    th: np.ndarray
    phi: np.ndarray
    scalar: bool


def _points(first: Any, th: Any, phi: Any, name: str) -> _Points | None:
    """Broadcast ``(first, th, phi)``; None if all three are None."""
    given = [v is not None for v in (first, th, phi)]
    if not any(given):
        return None
    if not all(given):
        raise ValueError(f"give {name}, th (or theta) and phi, or none of them")
    a, sa = as_points(first, name)
    b, sb = as_points(th, "th")
    c, sc = as_points(phi, "phi")
    try:
        arrays = np.broadcast_arrays(np.asarray(a), np.asarray(b), np.asarray(c))
    except ValueError:
        raise ValueError(f"{name}, th and phi must be broadcastable") from None
    return _Points(arrays[0], arrays[1], arrays[2], sa and sb and sc)


#: Names a string expression may use for the library's (real) symbols.
_STRING_SYMBOLS: dict[str, Symbol] = {
    "th": _TH,
    "theta": _TH,
    "θ": _TH,
    "phi": _PHI,
    "φ": _PHI,
    "x": _X,
}


def _angular_expression(expr: object) -> Expr:
    try:
        if isinstance(expr, str):
            # Plain sympify would create Symbol("th") without assumptions, a different
            # symbol from the library's real th: map the names to the library's symbols.
            expression = sympify(expr, locals=dict(_STRING_SYMBOLS))
        else:
            expression = sympify(expr)
    except (sympy.SympifyError, TypeError):
        raise TypeError(
            f"expr must be a sympy expression in th and phi, got {type(expr).__name__}"
        ) from None
    return cast(Expr, expression.subs(_X, cos(_TH)))


def _is_theta_trig(f: Basic) -> bool:
    return isinstance(f, (sin, cos, sympy.tan, cot)) and f.has(_TH) and not f.has(_PHI)


def _remove_sin_squared(poly: Expr, c: Symbol) -> tuple[Expr, int]:
    """Split ``poly = (c² - 1)^j q`` (j maximal) and return ``(q, j)``."""
    count = 0
    if poly == 0:
        return poly, 0
    while sympy.rem(poly, c**2 - 1, c) == 0:
        poly = sympy.quo(poly, c**2 - 1, c)
        count += 1
    return poly, count


def _tidy_rational(value: Expr, c: Symbol, s: Symbol) -> Expr:
    numerator, denominator = sympy.fraction(sympy.cancel(value))
    numerator, j_num = _remove_sin_squared(sympy.expand(numerator), c)
    denominator, j_den = _remove_sin_squared(sympy.expand(denominator), c)
    j = j_num - j_den
    # c² - 1 = -s²
    return cast(Expr, sympy.factor(numerator / denominator) * (-(s**2)) ** j)


def _tidy(expr: Expr) -> Expr:
    """Canonical form ``P(cos θ) + Q(cos θ) sin θ`` of a trigonometric expression in θ.

    Every function of θ is written with ``c = cos θ`` and ``s = sin θ``, the
    denominators are freed of ``s`` and ``s²`` is reduced to ``1 - c²``; the two
    rational functions of ``c`` are factored, with their powers of ``c² - 1`` written
    as ``-sin²θ``. Expressions with other θ-dependence fall back to
    :func:`sympy.simplify`.
    """
    c = sympy.Dummy("c", real=True)
    s = sympy.Dummy("s", positive=True)
    expression = expr.replace(_is_theta_trig, sympy.expand_trig)
    expression = expression.subs(
        {cot(_TH): cos(_TH) / sin(_TH), sympy.tan(_TH): sin(_TH) / cos(_TH)}
    ).subs({sin(_TH): s, cos(_TH): c})
    if expression.has(_TH):
        return cast(Expr, sympy.simplify(expr))
    try:
        modulus = s**2 + c**2 - 1
        numerator, denominator = sympy.fraction(sympy.together(expression))
        numerator = sympy.rem(sympy.expand(numerator), modulus, s)
        denominator = sympy.rem(sympy.expand(denominator), modulus, s)
        if denominator.has(s):
            a0, b0 = denominator.coeff(s, 0), denominator.coeff(s, 1)
            numerator = sympy.rem(sympy.expand(numerator * (a0 - b0 * s)), modulus, s)
            denominator = sympy.expand(a0**2 - b0**2 * (1 - c**2))
        numerator = sympy.expand(numerator)
        even = _tidy_rational(numerator.coeff(s, 0) / denominator, c, s)
        odd = _tidy_rational(numerator.coeff(s, 1) / denominator, c, s)
    except BasePolynomialError:
        return cast(Expr, sympy.simplify(expr))
    result = (even + odd * s).subs({c: cos(_TH), s: sin(_TH)})
    return cast(Expr, result)


# --- angular momentum -------------------------------------------------------------------


def _ladder(n: int, m: int, sign: int, csphase: bool) -> Expr:
    """Coefficient of ``L_± Y_n^m = c Y_n^{m±1}`` (``sign`` = ±1)."""
    if abs(m) > n or abs(m + sign) > n:
        return Integer(0)
    value = sqrt(Integer((n - sign * m) * (n + sign * m + 1)))
    return value if csphase else -value


def ladder_coefficient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    op: Literal["L+", "L-"] = "L+",
    *,
    csphase: bool = False,
) -> Expr:
    """
    The constant ``c`` of ``L_± Y_n^m = c Y_n^{m±1}`` (``ħ = 1``).

    Without the Condon-Shortley phase (the library's default)
    ``c = -sqrt((n∓m)(n±m+1))``; with ``csphase=True`` (the harmonics of scipy, sympy
    and most physics textbooks) ``c = +sqrt((n∓m)(n±m+1))``. ``c = 0`` when
    ``Y_n^{m±1} = 0`` (``|m ± 1| > n``) or ``|m| > n``.

    Args:
        n (int): Positional-only. The degree (>= 0).
        m (int): Positional-only. The order.
        op (str): ``"L+"`` (default) or ``"L-"``.
        csphase (bool): Keyword-only. Harmonics with the Condon-Shortley phase.

    Returns:
        The exact constant (a sympy number).

    Examples:
        >>> ladder_coefficient(1, 0)
        -sqrt(2)
        >>> ladder_coefficient(1, 0, "L-", csphase=True)
        sqrt(2)
        >>> ladder_coefficient(2, 2)
        0
    """
    degree = as_degree(n)
    order = as_int(m, "m")
    _check_choice(op, "op", ("L+", "L-"))
    csphase = _check_bool(csphase, "csphase")
    return _ladder(degree, order, 1 if op == "L+" else -1, csphase)


def angular_momentum_matrix(
    n: SupportsIndex,
    /,
    op: AngularOperator,
    *,
    csphase: bool = False,
) -> Matrix:
    """
    Matrix of an angular momentum operator on the harmonics of degree ``n``.

    The entry ``[i, j]`` is ``<Y_n^{m_i}| op |Y_n^{m_j}>`` with
    ``m_i = -n, ..., n`` (the order of the packed layout, increasing ``m``; physics
    texts usually list ``m = n, ..., -n``). ``L_z`` is ``diag(m)``, ``L²`` is
    ``n(n+1)`` times the identity and ``L_±`` have the constants of
    :func:`ladder_coefficient` (negative without the Condon-Shortley phase) on the
    first sub/superdiagonal; ``L_x = (L_+ + L_-)/2`` and ``L_y = (L_+ - L_-)/(2i)``.
    Changing ``csphase`` conjugates the matrices by ``diag((-1)^m)``; the commutation
    relations ``[L_x, L_y] = i L_z`` hold in both conventions.

    Args:
        n (int): Positional-only. The degree (>= 0).
        op (str): ``"Lz"``, ``"Lx"``, ``"Ly"``, ``"L+"``, ``"L-"`` or
            ``"L2"``.
        csphase (bool): Keyword-only. Basis with the Condon-Shortley phase.

    Returns:
        A ``(2n+1) x (2n+1)`` sympy :class:`~sympy.Matrix` with exact entries.

    Examples:
        >>> angular_momentum_matrix(1, "L+")
        Matrix([
        [       0,        0, 0],
        [-sqrt(2),        0, 0],
        [       0, -sqrt(2), 0]])
        >>> Lx, Ly, Lz = (angular_momentum_matrix(1, op) for op in ("Lx", "Ly", "Lz"))
        >>> (Lx * Ly - Ly * Lx - I * Lz).is_zero_matrix
        True
    """
    degree = as_degree(n)
    _check_choice(op, "op", _OPERATORS)
    csphase = _check_bool(csphase, "csphase")
    size = 2 * degree + 1
    if op == "Lz":
        return cast(Matrix, sympy.diag(*range(-degree, degree + 1)))
    if op == "L2":
        return cast(Matrix, Integer(degree * (degree + 1)) * sympy.eye(size))
    plus = sympy.zeros(size, size)
    minus = sympy.zeros(size, size)
    for j, m in enumerate(range(-degree, degree + 1)):
        if m < degree:
            plus[j + 1, j] = _ladder(degree, m, 1, csphase)
        if m > -degree:
            minus[j - 1, j] = _ladder(degree, m, -1, csphase)
    if op == "L+":
        return plus
    if op == "L-":
        return minus
    if op == "Lx":
        return cast(Matrix, (plus + minus) / 2)
    return cast(Matrix, ((plus - minus) / (2 * I)).applyfunc(sympy.expand))


def _apply_operator(f: Expr, op: str) -> Expr:
    f_th = diff(f, _TH)
    f_phi = diff(f, _PHI)
    # cos/sin, not cot: sympy < 1.13 lambdifies cot(θ)**2 as tan(θ)**(-1.0)**2,
    # which Python reads as tan(θ)**1
    cot_th = cos(_TH) / sin(_TH)
    if op == "Lz":
        return cast(Expr, -I * f_phi)
    if op == "L+":
        return cast(Expr, exp(I * _PHI) * (f_th + I * cot_th * f_phi))
    if op == "L-":
        return cast(Expr, exp(-I * _PHI) * (-f_th + I * cot_th * f_phi))
    if op == "Lx":
        return cast(Expr, I * (sin(_PHI) * f_th + cot_th * cos(_PHI) * f_phi))
    if op == "Ly":
        return cast(Expr, I * (-cos(_PHI) * f_th + cot_th * sin(_PHI) * f_phi))
    return cast(
        Expr,
        -(diff(f_th, _TH) + cot_th * f_th + diff(f_phi, _PHI) / sin(_TH) ** 2),
    )


def _coefficient_operator(coeffs: Any, op: str) -> Any:
    from .expansion import SHCoeffs

    complex_ = coeffs.convert(real=False, csphase=False, normalization="orthonormal")
    a = complex_.array.astype(complex)
    L = complex_.L
    out = np.zeros_like(a)
    plus = np.zeros_like(a)
    minus = np.zeros_like(a)
    for n in range(L + 1):
        for m in range(-n, n + 1):
            value = a[n * n + n + m]
            if op == "Lz":
                out[n * n + n + m] = m * value
            elif op == "L2":
                out[n * n + n + m] = n * (n + 1) * value
            else:
                if m < n:
                    plus[n * n + n + m + 1] = -math.sqrt((n - m) * (n + m + 1)) * value
                if m > -n:
                    minus[n * n + n + m - 1] = -math.sqrt((n + m) * (n - m + 1)) * value
    if op == "L+":
        out = plus
    elif op == "L-":
        out = minus
    elif op == "Lx":
        out = (plus + minus) / 2
    elif op == "Ly":
        out = (plus - minus) / 2j
    result = SHCoeffs(out, real=False, csphase=False, normalization="orthonormal")
    return result.convert(
        real=coeffs.real, csphase=coeffs.csphase, normalization=coeffs.normalization
    )


@overload
def angular_momentum(
    expr: Expr | float, op: AngularOperator, /, *, simplify: bool = ...
) -> Expr: ...
@overload
def angular_momentum(
    expr: SHCoeffs, op: AngularOperator, /, *, simplify: bool = ...
) -> SHCoeffs: ...
def angular_momentum(expr: Any, op: AngularOperator, /, *, simplify: bool = True) -> Any:
    """
    Apply an angular momentum operator (``ħ = 1``) to a function on the sphere.

    The operators are the orbital angular momentum ``L = -i x × ∇`` in spherical
    coordinates:

    * ``"Lz"``: ``-i ∂_φ``;
    * ``"L+"``, ``"L-"``: ``e^{±iφ} (±∂_θ + i cot θ ∂_φ)``;
    * ``"Lx"``: ``i (sin φ ∂_θ + cot θ cos φ ∂_φ)``;
    * ``"Ly"``: ``i (-cos φ ∂_θ + cot θ sin φ ∂_φ)``;
    * ``"L2"``: ``-(∂_θ² + cot θ ∂_θ + ∂_φ²/sin²θ)`` (``= -Δ_S``).

    The operators do not depend on any convention, but their action on the harmonics
    does: on the library's ``Y_n^m`` (no Condon-Shortley phase)
    ``L_± Y_n^m = -sqrt((n∓m)(n±m+1)) Y_n^{m±1}`` (see :func:`ladder_coefficient`).

    Args:
        expr: Positional-only. A sympy expression in
            :data:`~polyharmonics.symbols.th` and :data:`~polyharmonics.symbols.phi`
            (``x`` is read as ``cos θ``; other symbols are constants), or an
            :class:`~polyharmonics.expansion.SHCoeffs`, whose coefficients are
            transformed exactly with the relations above (the result is in the
            convention of the input; ``L_z``, ``L_x``, ``L_y`` and ``L_±`` of a real
            function are complex).
        op (str): Positional-only. ``"Lz"``, ``"Lx"``, ``"Ly"``, ``"L+"``, ``"L-"`` or
            ``"L2"``.
        simplify (bool): Keyword-only. Simplify the symbolic result (default True):
            it is written as ``P(cos θ) + Q(cos θ) sin θ`` with factored rational
            functions ``P``, ``Q`` (expressions that are not rational in ``cos θ`` and
            ``sin θ`` go to :func:`sympy.simplify`).

    Returns:
        A sympy expression, or an :class:`~polyharmonics.expansion.SHCoeffs`.

    Examples:
        >>> from polyharmonics import spherical_harmonic
        >>> angular_momentum(spherical_harmonic(1, 1), "Lz")
        sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
        >>> angular_momentum(spherical_harmonic(1, 0), "L+")  # -sqrt(2) Y_1^1
        -sqrt(3)*exp(I*φ)*sin(θ)/(2*sqrt(pi))
        >>> angular_momentum(spherical_harmonic(2, -1), "L2")  # 6 Y_2^-1
        -3*sqrt(30)*exp(-I*φ)*sin(θ)*cos(θ)/(2*sqrt(pi))
    """
    from .expansion import SHCoeffs

    _check_choice(op, "op", _OPERATORS)
    simplify = _check_bool(simplify, "simplify")
    if isinstance(expr, SHCoeffs):
        return _coefficient_operator(expr, op)
    result = _apply_operator(_angular_expression(expr), op)
    return _tidy(result) if simplify else result


@overload
def laplace_beltrami(expr: Expr | float, /, *, simplify: bool = ...) -> Expr: ...
@overload
def laplace_beltrami(expr: SHCoeffs, /, *, simplify: bool = ...) -> SHCoeffs: ...
def laplace_beltrami(expr: Any, /, *, simplify: bool = True) -> Any:
    """
    The Laplace-Beltrami operator of the unit sphere, ``Δ_S = -L²``.

    ``Δ_S f = (1/sin θ) ∂_θ(sin θ ∂_θ f) + (1/sin²θ) ∂_φ² f``, so
    ``Δ_S Y_n^m = -n(n+1) Y_n^m``.

    Args:
        expr: Positional-only. A sympy expression in θ and φ or an
            :class:`~polyharmonics.expansion.SHCoeffs` (see :func:`angular_momentum`).
        simplify (bool): Keyword-only. Simplify the symbolic result.

    Returns:
        A sympy expression, or an :class:`~polyharmonics.expansion.SHCoeffs`.

    Examples:
        >>> from sympy import cos
        >>> from polyharmonics.symbols import th
        >>> laplace_beltrami(cos(th))
        -2*cos(θ)
    """
    from .expansion import SHCoeffs

    result = angular_momentum(expr, "L2", simplify=simplify)
    if isinstance(result, SHCoeffs):
        return -result
    return _tidy(-result) if simplify else -result


# --- coefficients of boundary data ------------------------------------------------------


class _Coeffs(NamedTuple):
    """Orthonormal coefficients ``{(n, m): c}`` (library convention) and their basis."""

    values: dict[tuple[int, int], Any]
    L: int
    real: bool
    exact: bool


def _is_exact_number(value: object) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return False
    return isinstance(value, (int, Fraction, Basic)) and not isinstance(value, sympy.Float)


def _boundary_coefficients(f: Any, nmax: Any, real: bool) -> _Coeffs:
    from .expansion import SHCoeffs, sh_expand, sh_expand_symbolic

    L = as_degree(nmax)
    real = _check_bool(real, "real")
    if isinstance(f, SHCoeffs):
        c = f.convert(real=real, csphase=False, normalization="orthonormal").truncate(L)
        return _Coeffs(c.to_dict(), L, real, False)
    if isinstance(f, Mapping):
        values: dict[tuple[int, int], Any] = {}
        for key, value in f.items():
            n, m = (as_int(v, "n") for v in key)
            if n < 0 or abs(m) > n:
                raise ValueError(f"invalid coefficient index {key!r}")
            if n <= L:
                values[(n, m)] = value
        exact = all(_is_exact_number(v) for v in values.values())
        return _Coeffs(values, L, real, exact)
    if isinstance(f, (Basic, numbers.Number)) and not isinstance(f, (bool, np.bool_)):
        exact_values = sh_expand_symbolic(sympify(f), L, real=real)
        return _Coeffs(exact_values, L, real, True)
    return _Coeffs(sh_expand(f, L, real=real).to_dict(), L, real, False)


def _to_complex(value: Any) -> complex:
    if isinstance(value, Basic):
        if value.free_symbols:
            names = ", ".join(sorted(map(str, value.free_symbols)))
            raise TypeError(
                f"the coefficients depend on {names}: substitute them before evaluating"
            )
        return complex(sympy.N(value, 17))
    return complex(value)


def _packed(values: Mapping[tuple[int, int], Any], L: int) -> np.ndarray:
    packed = np.zeros((L + 1) ** 2, dtype=complex)
    for (n, m), value in values.items():
        if n <= L:
            packed[n * n + n + m] = _to_complex(value)
    return packed


def _harmonic(n: int, m: int, real: bool) -> Expr:
    from .spherical_harmonics import spherical_harmonic

    return cast(Expr, spherical_harmonic(n, m, real=real))


def _symbolic_degrees(coeffs: _Coeffs, radial: Callable[[int], Expr]) -> Expr:
    """``Σ_n radial(n) f_n(θ, φ)``, each angular part simplified if exact."""
    total: Expr = Integer(0)
    for n in range(coeffs.L + 1):
        angular: Expr = Integer(0)
        for m in range(-n, n + 1):
            c = sympify(coeffs.values.get((n, m), 0))
            if c != 0:
                angular += c * _harmonic(n, m, coeffs.real)
        if angular == 0:
            continue
        if coeffs.exact:
            angular = _tidy(angular)
        total += radial(n) * angular
    return total


def _numeric_series(
    packed: np.ndarray,
    real: bool,
    radial: Callable[[int], Any],
    th: np.ndarray,
    phi: np.ndarray,
    scalar: bool,
) -> Any:
    """``Σ_n radial(n) Σ_m c_nm F_nm(θ, φ)`` at broadcast points."""
    from .all_degrees import spherical_harmonic_all

    L = math.isqrt(packed.shape[0]) - 1
    is_real = real and not np.any(packed.imag)
    coefficients = packed.real if is_real else packed
    values = spherical_harmonic_all(L, th, phi, real=real)
    total = np.zeros(th.shape, dtype=float if is_real else complex)
    for n in range(L + 1):
        block = coefficients[n * n : (n + 1) ** 2]
        used = np.flatnonzero(block)
        if used.size:
            rows = values[n * n : (n + 1) ** 2][used]
            total = total + radial(n) * np.tensordot(block[used], rows, axes=(0, 0))
    if scalar:
        return float(total) if is_real else complex(total)
    return total


# --- boundary value problems ------------------------------------------------------------


@overload
def dirichlet_ball(
    f: Any,
    /,
    nmax: SupportsIndex,
    *,
    a: Any = ...,
    region: Region = ...,
    real: bool = ...,
    r: None = ...,
    th: None = ...,
    phi: None = ...,
    theta: None = ...,
) -> Expr: ...
@overload
def dirichlet_ball(
    f: Any,
    /,
    nmax: SupportsIndex,
    *,
    a: Any = ...,
    region: Region = ...,
    real: bool = ...,
    r: ArrayLike,
    th: ArrayLike | None = ...,
    phi: ArrayLike,
    theta: ArrayLike | None = ...,
) -> Any: ...
def dirichlet_ball(
    f: Any,
    /,
    nmax: SupportsIndex,
    *,
    a: Any = 1,
    region: Region = "interior",
    real: bool = False,
    r: ArrayLike | None = None,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    theta: ArrayLike | None = None,
) -> Any:
    """
    Solve the Dirichlet problem for Laplace's equation in or outside a sphere.

    With boundary values ``u(a, θ, φ) = f(θ, φ) = Σ f_nm Y_n^m(θ, φ)`` (truncated at
    degree ``nmax``) the harmonic function is

    * inside (``r <= a``): ``u = Σ (r/a)^n f_nm Y_n^m(θ, φ)``;
    * outside (``r >= a``, ``u → 0`` at infinity): ``u = Σ (a/r)^{n+1} f_nm Y_n^m``.

    For boundary data of degree ``<= nmax`` this is the exact solution; otherwise it
    is the truncation of the series (see :func:`poisson_integral` for the full
    solution).

    Args:
        f: Positional-only. The boundary values: a sympy expression in θ and φ (exact
            coefficients with :func:`~polyharmonics.expansion.sh_expand_symbolic`), a
            vectorized callable ``f(theta, phi)`` (coefficients by quadrature with
            :func:`~polyharmonics.expansion.sh_expand`), an
            :class:`~polyharmonics.expansion.SHCoeffs` or a mapping ``{(n, m): f_nm}``
            of orthonormal coefficients in the library's convention (of the real
            harmonics if ``real``).
        nmax (int): Positional-only. The truncation degree (>= 0).
        a (float, sympy expression): Keyword-only. The radius of the sphere (> 0).
        region (str): Keyword-only. ``"interior"`` (default) or ``"exterior"``.
        real (bool): Keyword-only. Expand in the real harmonics ``S_n^m`` (a real
            ``f`` then gives a real expression).
        r, th, phi (float, array-like, None): Keyword-only. The evaluation points
            (broadcast together); all three or none. ``r`` must lie in the region.
        theta: Keyword-only alias of ``th``.

    Returns:
        A sympy expression in :data:`r`, θ and φ if no points are given; otherwise a
        ``float`` or ``complex`` (scalar points) or an array.

    Examples:
        >>> from sympy import cos, simplify
        >>> from polyharmonics.symbols import th
        >>> dirichlet_ball(cos(th) ** 2, 2, real=True)
        r**2*(cos(θ)**2 - 1/3) + 1/3
        >>> dirichlet_ball(cos(th), 1, region="exterior", a=2, real=True)
        4*cos(θ)/r**2
        >>> round(dirichlet_ball(cos(th) ** 2, 2, real=True, r=0.0, th=1.0, phi=0.0), 12)
        0.333333333333
    """
    region = cast(Region, _check_choice(region, "region", _REGIONS))
    radius = _positive(a, "a")
    points = _points(r, _resolve_theta(th, theta), phi, "r")
    coeffs = _boundary_coefficients(f, nmax, real)
    if points is None:
        R = sympify(radius)
        if region == "interior":
            return _symbolic_degrees(coeffs, lambda n: (_R / R) ** n)
        return _symbolic_degrees(coeffs, lambda n: (R / _R) ** (n + 1))
    a_value = _numeric_parameter(radius, "a")
    radii = points.first
    if region == "interior" and (np.any(radii < 0) or np.any(radii > a_value)):
        raise ValueError(f"the interior problem needs 0 <= r <= a = {a_value}")
    if region == "exterior" and np.any(radii < a_value):
        raise ValueError(f"the exterior problem needs r >= a = {a_value}")
    if region == "interior":
        scaled = radii / a_value

        def radial(n: int) -> Any:
            return scaled**n

    else:
        scaled = a_value / radii

        def radial(n: int) -> Any:
            return scaled ** (n + 1)

    packed = _packed(coeffs.values, coeffs.L)
    return _numeric_series(
        packed, coeffs.real, radial, points.th, points.phi, points.scalar
    )


def poisson_integral(
    g: Any,
    /,
    r: ArrayLike,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    a: float = 1.0,
    region: Region = "interior",
    degree: SupportsIndex = 96,
) -> Any:
    """
    The Dirichlet problem of the sphere of radius ``a``, as a Poisson integral.

    ``u(x) = a |a² - |x|²| / (4π) ∫ g(η) / |x - aη|³ dΩ(η)`` is the harmonic function
    inside (``|x| < a``) or outside (``|x| > a``, ``u → 0`` at infinity) the sphere with
    boundary values ``g``. Unlike :func:`dirichlet_ball` it needs no expansion of
    ``g``, which may have kinks or jumps; the integral is computed with a
    Gauss-Legendre product rule. Its accuracy degrades near the sphere, where the
    kernel is peaked (width ``~ |a - r|``): increase ``degree`` there.

    Args:
        g: Positional-only. The boundary values: a vectorized callable
            ``g(theta, phi)`` or a sympy expression in θ and φ.
        r, th, phi (float, array-like): The evaluation points (broadcast together),
            with ``r < a`` (interior) or ``r > a`` (exterior).
        theta: Keyword-only alias of ``th``.
        a (float): Keyword-only. The radius of the sphere (> 0).
        region (str): Keyword-only. ``"interior"`` (default) or ``"exterior"``.
        degree (int): Keyword-only. The degree of exactness of the quadrature rule
            (:func:`~polyharmonics.quadrature.sphere_quadrature`), default 96.

    Returns:
        A ``float`` or ``complex`` for scalar points, else an array.

    Examples:
        >>> import numpy as np
        >>> round(poisson_integral(lambda t, p: np.cos(t), 0.5, 0.0, 0.0), 12)  # r cos θ
        0.5
    """
    from .expansion import _sample
    from .quadrature import sphere_quadrature

    region = cast(Region, _check_choice(region, "region", _REGIONS))
    radius = _numeric_parameter(_positive(a, "a"), "a")
    points = _points(r, _resolve_theta(th, theta), phi, "r")
    if points is None:
        raise ValueError("poisson_integral needs the points r, th and phi")
    radii = points.first
    if region == "interior" and (np.any(radii < 0) or np.any(radii >= radius)):
        raise ValueError(f"the interior Poisson integral needs 0 <= r < a = {radius}")
    if region == "exterior" and np.any(radii <= radius):
        raise ValueError(f"the exterior Poisson integral needs r > a = {radius}")
    rule = sphere_quadrature(as_degree(degree))
    values_at_nodes = _sample(g, rule.theta, rule.phi)
    kind = complex if values_at_nodes.dtype.kind == "c" else float
    samples = values_at_nodes.astype(kind) * rule.weights
    nodes = np.stack(
        [
            np.sin(rule.theta) * np.cos(rule.phi),
            np.sin(rule.theta) * np.sin(rule.phi),
            np.cos(rule.theta),
        ],
        axis=-1,
    )
    flat_r = radii.ravel()
    flat_t = points.th.ravel()
    flat_p = points.phi.ravel()
    xi = np.stack(
        [np.sin(flat_t) * np.cos(flat_p), np.sin(flat_t) * np.sin(flat_p), np.cos(flat_t)],
        axis=-1,
    )
    out = np.empty(flat_r.shape, dtype=samples.dtype)
    chunk = max(1, 2_000_000 // max(1, rule.size))
    for start in range(0, flat_r.size, chunk):
        stop = start + chunk
        rr = flat_r[start:stop, None]
        cos_gamma = xi[start:stop] @ nodes.T
        distance2 = rr**2 + radius**2 - 2 * radius * rr * cos_gamma
        kernel = radius * np.abs(radius**2 - rr**2) / (4 * np.pi * distance2**1.5)
        out[start:stop] = kernel @ samples
    values = out.reshape(radii.shape)
    if points.scalar:
        return complex(values) if values.dtype.kind == "c" else float(values)
    return values


@overload
def heat_sphere(
    f: Any,
    /,
    nmax: SupportsIndex,
    *,
    diffusivity: Any = ...,
    a: Any = ...,
    real: bool = ...,
    t: None = ...,
    th: None = ...,
    phi: None = ...,
    theta: None = ...,
) -> Expr: ...
@overload
def heat_sphere(
    f: Any,
    /,
    nmax: SupportsIndex,
    *,
    diffusivity: Any = ...,
    a: Any = ...,
    real: bool = ...,
    t: ArrayLike,
    th: ArrayLike | None = ...,
    phi: ArrayLike,
    theta: ArrayLike | None = ...,
) -> Any: ...
def heat_sphere(
    f: Any,
    /,
    nmax: SupportsIndex,
    *,
    diffusivity: Any = 1,
    a: Any = 1,
    real: bool = False,
    t: ArrayLike | None = None,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    theta: ArrayLike | None = None,
) -> Any:
    """
    Solve the heat equation on the sphere of radius ``a``.

    ``∂_t u = (κ/a²) Δ_S u`` with ``u(0, θ, φ) = f(θ, φ) = Σ f_nm Y_n^m`` has the
    solution ``u = Σ e^{-n(n+1) κ t / a²} f_nm Y_n^m``: every degree decays at the rate
    of its eigenvalue ``-n(n+1)`` of :func:`laplace_beltrami`, the mean value
    (``n = 0``) is conserved. It is the convolution of ``f`` with
    :func:`~polyharmonics.zonal.heat_kernel` at ``τ = κ t / a²``.

    Args:
        f: Positional-only. The initial values (as in :func:`dirichlet_ball`).
        nmax (int): Positional-only. The truncation degree (>= 0).
        diffusivity (float, sympy expression): Keyword-only. ``κ > 0`` (default 1).
        a (float, sympy expression): Keyword-only. The radius of the sphere (> 0).
        real (bool): Keyword-only. Expand in the real harmonics ``S_n^m``.
        t, th, phi (float, array-like, None): Keyword-only. The evaluation times
            (``t >= 0``) and points, broadcast together; all three or none.
        theta: Keyword-only alias of ``th``.

    Returns:
        A sympy expression in :data:`t`, θ and φ if no points are given; otherwise a
        ``float`` or ``complex`` (scalars) or an array.

    Examples:
        >>> from sympy import cos
        >>> from polyharmonics.symbols import th
        >>> heat_sphere(1 + cos(th), 1, real=True)
        1 + exp(-2*t)*cos(θ)
    """
    kappa = _positive(diffusivity, "diffusivity")
    radius = _positive(a, "a")
    points = _points(t, _resolve_theta(th, theta), phi, "t")
    coeffs = _boundary_coefficients(f, nmax, real)
    if points is None:
        rate = sympify(kappa) / sympify(radius) ** 2
        return _symbolic_degrees(coeffs, lambda n: exp(-n * (n + 1) * rate * _T))
    rate_value = _numeric_parameter(kappa, "diffusivity") / (
        _numeric_parameter(radius, "a") ** 2
    )
    times = points.first
    if np.any(times < 0):
        raise ValueError("t must be >= 0")

    def radial(n: int) -> Any:
        return np.exp(-n * (n + 1) * rate_value * times)

    packed = _packed(coeffs.values, coeffs.L)
    return _numeric_series(
        packed, coeffs.real, radial, points.th, points.phi, points.scalar
    )


# --- multipoles -------------------------------------------------------------------------


def _parse_charges(charges: Any) -> tuple[list[Any], list[tuple[Any, Any, Any]], bool]:
    if isinstance(charges, np.ndarray):
        array = np.asarray(charges, dtype=float)
        if array.ndim != 2 or array.shape[1] != 4:
            raise ValueError("a charge array must have shape (N, 4): rows (q, x, y, z)")
        rows = [(row[0], (row[1], row[2], row[3])) for row in array]
    else:
        try:
            rows = list(charges)
        except TypeError:
            raise TypeError(
                "charges must be an iterable of (q, (x, y, z)) pairs, an (N, 4) array "
                "or a sympy charge density"
            ) from None
    qs: list[Any] = []
    positions: list[tuple[Any, Any, Any]] = []
    for row in rows:
        try:
            q, position = row
            x, y, z = position
        except (TypeError, ValueError):
            raise ValueError(
                f"every charge must be a pair (q, (x, y, z)), got {row!r}"
            ) from None
        qs.append(q)
        positions.append((x, y, z))
    if not qs:
        raise ValueError("charges is empty")
    values = qs + [c for p in positions for c in p]
    for value in values:
        if isinstance(value, (bool, np.bool_, str, bytes)):
            raise TypeError(f"charges and coordinates must be numbers, got {value!r}")
    exact = all(_is_exact_number(v) for v in values)
    return qs, positions, exact


def _exact_moments(
    qs: list[Any],
    positions: list[tuple[Any, Any, Any]],
    L: int,
    real: bool,
    region: str,
) -> dict[tuple[int, int], Any]:
    from .harmonic_polynomials import X, Y, Z, solid_harmonic

    moments: dict[tuple[int, int], Any] = {}
    points = [tuple(sympify(c) for c in p) for p in positions]
    charges = [sympify(q) for q in qs]
    if region == "interior" and any(all(c == 0 for c in p) for p in points):
        raise ValueError("the interior moments need charges away from the origin")
    for n in range(L + 1):
        for m in range(-n, n + 1):
            # conj(r^n Y_n^m) = (-1)^m r^n Y_n^{-m} at real points; S_n^m is real.
            if real:
                poly = solid_harmonic(n, m, real=True, normalization="orthonormal")
            else:
                poly = Integer(-1) ** m * solid_harmonic(n, -m, normalization="orthonormal")
            total: Expr = Integer(0)
            for q, (x0, y0, z0) in zip(charges, points, strict=True):
                value = cast(Expr, poly).subs({X: x0, Y: y0, Z: z0}, simultaneous=True)
                if region == "interior":
                    value = value / (x0**2 + y0**2 + z0**2) ** Rational(2 * n + 1, 2)
                total += q * value
            moments[(n, m)] = sympy.simplify(total)
    return moments


def _numeric_moments(
    qs: list[Any],
    positions: list[tuple[Any, Any, Any]],
    L: int,
    real: bool,
    region: str,
) -> dict[tuple[int, int], Any]:
    from .all_degrees import spherical_harmonic_all

    q = np.array([_to_complex(v) for v in qs])
    if not np.any(q.imag):
        q = q.real
    xyz = np.array([[float(sympify(c)) for c in p] for p in positions], dtype=float)
    radius = np.linalg.norm(xyz, axis=1)
    if region == "interior" and np.any(radius == 0):
        raise ValueError("the interior moments need charges away from the origin")
    polar = np.arctan2(np.hypot(xyz[:, 0], xyz[:, 1]), xyz[:, 2])
    azimuth = np.arctan2(xyz[:, 1], xyz[:, 0])
    harmonics = np.conj(spherical_harmonic_all(L, polar, azimuth, real=real))
    moments: dict[tuple[int, int], Any] = {}
    for n in range(L + 1):
        weight = q * (radius**n if region == "exterior" else radius ** (-n - 1.0))
        block = harmonics[n * n : (n + 1) ** 2] @ weight
        for m in range(-n, n + 1):
            value = block[m + n]
            moments[(n, m)] = (
                float(np.real(value)) if real and not np.iscomplexobj(q) else complex(value)
            )
    return moments


def _density_moments(
    rho: Expr, L: int, real: bool, radius: Any
) -> dict[tuple[int, int], Any]:
    from .expansion import sh_expand_symbolic

    moments: dict[tuple[int, int], Any] = {}
    density = rho.subs(_X, cos(_TH))
    for n in range(L + 1):
        angular = sympy.integrate(density * r ** (n + 2), (r, 0, radius))
        if angular.has(sympy.Integral):
            raise ValueError(f"sympy could not integrate the density times r^{n + 2} in r")
        coefficients = sh_expand_symbolic(angular, n, real=real)
        for m in range(-n, n + 1):
            moments[(n, m)] = sympy.simplify(coefficients[(n, m)])
    return moments


def multipole_moments(
    charges: Any,
    /,
    nmax: SupportsIndex,
    *,
    real: bool = False,
    region: Region = "exterior",
    radius: Any = None,
) -> dict[tuple[int, int], Any]:
    """
    Multipole moments of point charges or of a charge density (Jackson §4.1).

    * exterior (default): ``q_nm = Σ_i q_i r_i^n conj(F_nm(θ_i, φ_i))``, the moments
      of the expansion valid outside the charges, ``r > max r_i``;
    * interior: ``q_nm = Σ_i q_i r_i^{-n-1} conj(F_nm(θ_i, φ_i))``, for the
      expansion valid inside, ``r < min r_i``;

    where ``F_nm`` is ``Y_n^m`` (or the real ``S_n^m`` if ``real``). For a density
    ``ρ(r, θ, φ)`` supported in the ball ``r <= radius`` the sum is the integral
    ``q_nm = ∫ ρ r^n conj(F_nm) d³x``. :func:`multipole_potential` sums the series.

    In the library's convention (no Condon-Shortley phase) the dipole moments are
    ``q_10 = sqrt(3/4π) p_z`` and ``q_1,±1 = ±sqrt(3/8π) (± p_x - i p_y)``, i.e.
    ``q_11 = sqrt(3/8π) (p_x - i p_y)``, ``q_1,-1 = -sqrt(3/8π) (p_x + i p_y)``;
    in general ``q_n,-m = (-1)^m conj(q_nm)`` for real charges. In the real basis
    ``q_11 = sqrt(3/4π) p_x`` and ``q_1,-1 = sqrt(3/4π) p_y``.

    Args:
        charges: Positional-only. An iterable of pairs ``(q, (x, y, z))`` (Cartesian
            positions), an array of shape ``(N, 4)`` with rows ``(q, x, y, z)``, or a
            sympy expression ``ρ`` in :data:`r`, θ and φ (needs ``radius``). Exact
            numbers (ints, fractions, sympy numbers and symbols) give exact moments;
            floats give floating-point moments.
        nmax (int): Positional-only. The maximum degree (>= 0).
        real (bool): Keyword-only. Moments in the real harmonics ``S_n^m``.
        region (str): Keyword-only. ``"exterior"`` (default) or ``"interior"`` (point
            charges only).
        radius: Keyword-only. The radius of the ball that contains the density.

    Returns:
        A ``dict`` ``{(n, m): q_nm}`` for every ``n <= nmax``, ``|m| <= n``.

    Examples:
        >>> from sympy import Symbol
        >>> d = Symbol("d", positive=True)
        >>> q = multipole_moments([(1, (0, 0, d)), (-1, (0, 0, -d))], 2)
        >>> q[(0, 0)], q[(1, 0)], q[(2, 0)]
        (0, sqrt(3)*d/sqrt(pi), 0)
        >>> multipole_moments([(1, (1, 0, 0))], 1)[(1, 1)]  # sqrt(3/8π) p_x
        sqrt(6)/(4*sqrt(pi))
    """
    L = as_degree(nmax)
    real = _check_bool(real, "real")
    region = cast(Region, _check_choice(region, "region", _REGIONS))
    if isinstance(charges, Basic):
        if region != "exterior":
            raise ValueError("the moments of a density are only computed for the exterior")
        if radius is None:
            raise ValueError("a charge density needs the radius of its support")
        return _density_moments(cast(Expr, charges), L, real, sympify(radius))
    if radius is not None:
        raise TypeError("radius is only used with a charge density")
    qs, positions, exact = _parse_charges(charges)
    if exact:
        return _exact_moments(qs, positions, L, real, region)
    return _numeric_moments(qs, positions, L, real, region)


def _moment_degree(moments: Mapping[tuple[int, int], Any]) -> int:
    if not isinstance(moments, Mapping) or not moments:
        raise TypeError("moments must be a non-empty mapping {(n, m): q_nm}")
    degree = 0
    for key in moments:
        n, m = (as_int(v, "n") for v in key)
        if n < 0 or abs(m) > n:
            raise ValueError(f"invalid moment index {key!r}")
        degree = max(degree, n)
    return degree


@overload
def multipole_potential(
    moments: Mapping[tuple[int, int], Any],
    /,
    r: None = ...,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    real: bool = ...,
    region: Region = ...,
    coulomb: Any = ...,
) -> Expr: ...
@overload
def multipole_potential(
    moments: Mapping[tuple[int, int], Any],
    /,
    r: ArrayLike,
    th: ArrayLike | None = ...,
    phi: ArrayLike | None = ...,
    *,
    theta: ArrayLike | None = ...,
    real: bool = ...,
    region: Region = ...,
    coulomb: Any = ...,
) -> Any: ...
def multipole_potential(
    moments: Mapping[tuple[int, int], Any],
    /,
    r: ArrayLike | None = None,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    real: bool = False,
    region: Region = "exterior",
    coulomb: Any = 1,
) -> Any:
    """
    The electrostatic potential of a multipole expansion.

    * exterior: ``Φ = k Σ_{n,m} 4π/(2n+1) q_nm F_nm(θ, φ) / r^{n+1}``;
    * interior: ``Φ = k Σ_{n,m} 4π/(2n+1) q_nm r^n F_nm(θ, φ)``;

    with the moments of :func:`multipole_moments` (same ``real`` and ``region``) and
    ``k`` the Coulomb constant (1 in Gaussian units, ``1/(4π ε_0)`` in SI). For point
    charges the truncation error of the exterior series decreases like
    ``(max r_i / r)^{nmax+1}``.

    Args:
        moments: Positional-only. A mapping ``{(n, m): q_nm}``.
        r, th, phi (float, array-like, None): The evaluation points (broadcast
            together); all three or none.
        theta: Keyword-only alias of ``th``.
        real (bool): Keyword-only. The moments are those of the real harmonics.
        region (str): Keyword-only. ``"exterior"`` (default) or ``"interior"``.
        coulomb (float, sympy expression): Keyword-only. The Coulomb constant ``k``.

    Returns:
        A sympy expression in :data:`r`, θ and φ if no points are given; otherwise a
        ``float`` or ``complex`` (scalars) or an array (real for real charges, up
        to rounding, in the complex basis).

    Examples:
        >>> q = multipole_moments([(1, (0, 0, 1)), (-1, (0, 0, -1))], 1)
        >>> multipole_potential(q)  # dipole p = 2 along z: p cos θ / r²
        2*cos(θ)/r**2
        >>> round(multipole_potential(q, 10.0, 0.0, 0.0).real, 12)
        0.02
    """
    degree = _moment_degree(moments)
    real = _check_bool(real, "real")
    region = cast(Region, _check_choice(region, "region", _REGIONS))
    points = _points(r, _resolve_theta(th, theta), phi, "r")
    coeffs = _Coeffs(
        dict(moments),
        degree,
        real,
        all(_is_exact_number(v) for v in moments.values()),
    )
    if points is None:
        constant = sympify(coulomb)
        if region == "exterior":
            return _symbolic_degrees(
                coeffs, lambda n: constant * 4 * pi / (2 * n + 1) / _R ** (n + 1)
            )
        return _symbolic_degrees(coeffs, lambda n: constant * 4 * pi / (2 * n + 1) * _R**n)
    constant_value = _numeric_parameter(coulomb, "coulomb")
    radii = points.first
    if region == "exterior" and np.any(radii <= 0):
        raise ValueError("r must be positive")

    def radial(n: int) -> Any:
        factor = constant_value * 4 * math.pi / (2 * n + 1)
        if region == "exterior":
            return factor / radii ** (n + 1)
        return factor * radii**n

    packed = _packed(moments, degree)
    return _numeric_series(packed, real, radial, points.th, points.phi, points.scalar)


def _as_cartesian(value: Any, name: str) -> np.ndarray:
    array = np.asarray(value, dtype=float)
    if array.ndim == 0 or array.shape[-1] != 3:
        raise ValueError(f"{name} must have a last axis of size 3 (x, y, z)")
    return array


def _spherical(xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    radius = np.linalg.norm(xyz, axis=-1)
    polar = np.arctan2(np.hypot(xyz[..., 0], xyz[..., 1]), xyz[..., 2])
    azimuth = np.arctan2(xyz[..., 1], xyz[..., 0])
    return radius, polar, azimuth


def _cos_gamma(th1: Any, phi1: Any, th2: Any, phi2: Any) -> Any:
    return cos(th1) * cos(th2) + sin(th1) * sin(th2) * cos(phi1 - phi2)


def _addition_sum(n: int, th1: Any, phi1: Any, th2: Any, phi2: Any) -> Expr:
    """``Σ_m conj(Y_n^m(θ2, φ2)) Y_n^m(θ1, φ1)`` at real angles."""
    total: Expr = Integer(0)
    for m in range(-n, n + 1):
        y1 = _harmonic(n, m, False).subs({_TH: th1, _PHI: phi1}, simultaneous=True)
        # conj(Y_n^m) = (-1)^m Y_n^{-m} at real angles.
        y2 = Integer(-1) ** m * _harmonic(n, -m, False).subs(
            {_TH: th2, _PHI: phi2}, simultaneous=True
        )
        total += y1 * y2
    return total


@overload
def inverse_distance_expansion(
    nmax: SupportsIndex,
    /,
    x1: None = ...,
    x2: None = ...,
    *,
    form: Literal["legendre", "harmonics"] = ...,
) -> Expr: ...
@overload
def inverse_distance_expansion(
    nmax: SupportsIndex,
    /,
    x1: ArrayLike,
    x2: ArrayLike,
    *,
    form: Literal["legendre", "harmonics"] = ...,
) -> Any: ...
def inverse_distance_expansion(
    nmax: SupportsIndex,
    /,
    x1: ArrayLike | None = None,
    x2: ArrayLike | None = None,
    *,
    form: Literal["legendre", "harmonics"] = "legendre",
) -> Any:
    """
    The multipole (Laplace) expansion of ``1/|x - x'|``, truncated at degree ``nmax``.

    ``1/|x - x'| = Σ_n r_<^n / r_>^{n+1} P_n(cos γ)`` with ``r_< = min(r, r')``,
    ``r_> = max(r, r')`` and ``γ`` the angle between ``x`` and ``x'`` (the generating
    function of the Legendre polynomials). With ``form="harmonics"`` the addition
    theorem ``P_n(cos γ) = 4π/(2n+1) Σ_m conj(Y_n^m(θ', φ')) Y_n^m(θ, φ)`` separates
    the two points. The truncation error is ``O((r_</r_>)^{nmax+1})``.

    Args:
        nmax (int): Positional-only. The truncation degree (>= 0).
        x1, x2 (array-like, None): The two points in Cartesian coordinates (last axis
            of size 3, broadcast together). If both are None, return the symbolic
            series in :data:`r`, θ, φ (point ``x``) and :data:`r_p`, :data:`th_p`,
            :data:`phi_p` (point ``x'``), for ``r > r'``.
        form (str): Keyword-only. ``"legendre"`` (default) or ``"harmonics"``.

    Returns:
        A sympy expression, or a ``float`` (one pair of points) or float array.

    Examples:
        >>> inverse_distance_expansion(1)
        1/r + r'*(sin(θ)*sin(θ')*cos(φ - φ') + cos(θ)*cos(θ'))/r**2
        >>> round(inverse_distance_expansion(40, [0, 0, 2.0], [0.5, 0, 0]), 12)
        0.485071250073
        >>> round(1 / ((2.0**2 + 0.5**2) ** 0.5), 12)
        0.485071250073
    """
    from .legendre_polynomials import legendre

    L = as_degree(nmax)
    _check_choice(form, "form", _FORMS)
    if (x1 is None) != (x2 is None):
        raise ValueError("give both points x1 and x2, or none")
    if x1 is None:
        total: Expr = Integer(0)
        cos_gamma = _cos_gamma(_TH, _PHI, th_p, phi_p)
        for n in range(L + 1):
            radial = r_p**n / r ** (n + 1)
            if form == "legendre":
                angular = cast(Expr, legendre(n)).subs(_X, cos_gamma)
            else:
                angular = 4 * pi / (2 * n + 1) * _addition_sum(n, _TH, _PHI, th_p, phi_p)
            total += radial * angular
        return total
    p1, p2 = np.broadcast_arrays(_as_cartesian(x1, "x1"), _as_cartesian(x2, "x2"))
    scalar = p1.ndim == 1
    r1, t1, f1 = _spherical(p1)
    r2, t2, f2 = _spherical(p2)
    small = np.minimum(r1, r2)
    large = np.maximum(r1, r2)
    if np.any(large == 0):
        raise ValueError("1/|x - x'| is infinite when both points are the origin")
    ratio = small / large
    if form == "legendre":
        from ._numeric import legendre_p_rows

        unit1 = np.where(r1[..., None] > 0, p1 / np.where(r1 > 0, r1, 1)[..., None], 0)
        unit2 = np.where(r2[..., None] > 0, p2 / np.where(r2 > 0, r2, 1)[..., None], 0)
        cos_g = np.clip(np.sum(unit1 * unit2, axis=-1), -1.0, 1.0)
        rows = legendre_p_rows(L, cos_g)
        powers = ratio[None] ** np.arange(L + 1).reshape((-1,) + (1,) * ratio.ndim)
        values = np.sum(powers * rows, axis=0) / large
    else:
        from .all_degrees import spherical_harmonic_all

        y1 = spherical_harmonic_all(L, t1, f1)
        y2 = np.conj(spherical_harmonic_all(L, t2, f2))
        values = np.zeros(ratio.shape)
        for n in range(L + 1):
            block = np.sum(y1[n * n : (n + 1) ** 2] * y2[n * n : (n + 1) ** 2], axis=0)
            values = values + 4 * np.pi / (2 * n + 1) * ratio**n * block.real
        values = values / large
    return float(values) if scalar else values


# --- plane waves ------------------------------------------------------------------------


def _spherical_jn(L: int, z: np.ndarray) -> np.ndarray:
    """``j_0(z), ..., j_L(z)`` stacked on a leading axis (scipy, or mpmath)."""
    orders = np.arange(L + 1).reshape((-1,) + (1,) * z.ndim)
    try:
        from scipy.special import spherical_jn
    except ImportError:
        import mpmath

        def value(n: int, x: float) -> float:
            if x == 0:
                return 1.0 if n == 0 else 0.0
            return float(mpmath.sqrt(mpmath.pi / (2 * x)) * mpmath.besselj(n + 0.5, x))

        vectorized = np.frompyfunc(value, 2, 1)
        return np.asarray(vectorized(orders, z[None]), dtype=float)
    return np.asarray(spherical_jn(orders, z[None]), dtype=float)


def _direction(k_dir: Any) -> tuple[Any, Any] | None:
    if k_dir is None:
        return None
    try:
        th_k, phi_k = k_dir
    except (TypeError, ValueError):
        raise ValueError("k_dir must be a pair of angles (theta_k, phi_k)") from None
    return th_k, phi_k


@overload
def plane_wave_expansion(
    lmax: SupportsIndex,
    /,
    k_dir: tuple[Any, Any] | None = ...,
    *,
    wavenumber: Any = ...,
    form: Literal["legendre", "harmonics"] = ...,
    r: None = ...,
    th: None = ...,
    phi: None = ...,
    theta: None = ...,
) -> Expr: ...
@overload
def plane_wave_expansion(
    lmax: SupportsIndex,
    /,
    k_dir: tuple[Any, Any] | None = ...,
    *,
    wavenumber: Any = ...,
    form: Literal["legendre", "harmonics"] = ...,
    r: ArrayLike,
    th: ArrayLike | None = ...,
    phi: ArrayLike,
    theta: ArrayLike | None = ...,
) -> Any: ...
def plane_wave_expansion(
    lmax: SupportsIndex,
    /,
    k_dir: tuple[Any, Any] | None = None,
    *,
    wavenumber: Any = None,
    form: Literal["legendre", "harmonics"] = "harmonics",
    r: ArrayLike | None = None,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    theta: ArrayLike | None = None,
) -> Any:
    """
    Rayleigh's expansion of a plane wave ``e^{i k·x}``, truncated at degree ``lmax``.

    ``e^{i k·x} = 4π Σ_l i^l j_l(kr) Σ_m conj(Y_l^m(θ_k, φ_k)) Y_l^m(θ, φ)
    = Σ_l i^l (2l+1) j_l(kr) P_l(cos γ)`` (DLMF 10.60.7), where ``k = |k|``,
    ``(θ_k, φ_k)`` is the direction of propagation, ``γ`` the angle between ``k`` and
    ``x`` and ``j_l`` the spherical Bessel function. The truncation converges quickly
    once ``lmax`` exceeds ``kr`` (``j_l(kr)`` decays like ``(kr)^l/(2l+1)!!``).

    Args:
        lmax (int): Positional-only. The truncation degree (>= 0).
        k_dir (tuple, None): The direction ``(θ_k, φ_k)`` of the wave vector (sympy
            or float angles). None (default) is the z axis, where only ``m = 0``
            remains: ``Σ i^l (2l+1) j_l(kr) P_l(cos θ)``.
        wavenumber (float, sympy expression, None): Keyword-only. ``k = |k|``. Default
            None: the symbol :data:`k` (a number is required for numeric evaluation).
        form (str): Keyword-only. ``"harmonics"`` (default) or ``"legendre"``.
        r, th, phi (float, array-like, None): Keyword-only. The evaluation points
            (broadcast together); all three or none.
        theta: Keyword-only alias of ``th``.

    Returns:
        A sympy expression in :data:`k` (or the given wave number), :data:`r`, θ
        and φ, with :class:`sympy.jn` (``sympy.expand_func`` turns it into sines
        and cosines); or a ``complex`` or complex array.

    Examples:
        >>> plane_wave_expansion(1, form="legendre")
        3*I*cos(θ)*jn(1, k*r) + jn(0, k*r)
        >>> import cmath
        >>> value = plane_wave_expansion(30, (0.3, 1.0), wavenumber=2.0, r=1.5, th=1.0,
        ...                              phi=0.2)
        >>> cos_gamma = (math.cos(0.3) * math.cos(1.0)
        ...              + math.sin(0.3) * math.sin(1.0) * math.cos(0.8))
        >>> abs(value - cmath.exp(3j * cos_gamma)) < 1e-12
        True
    """
    from .legendre_polynomials import legendre

    L = as_degree(lmax)
    _check_choice(form, "form", _FORMS)
    direction = _direction(k_dir)
    points = _points(r, _resolve_theta(th, theta), phi, "r")
    if points is None:
        wave = k if wavenumber is None else sympify(_positive(wavenumber, "wavenumber"))
        th_k, phi_k = (Integer(0), Integer(0)) if direction is None else direction
        th_k, phi_k = sympify(th_k), sympify(phi_k)
        total: Expr = Integer(0)
        for n in range(L + 1):
            bessel = I**n * jn(n, wave * _R)
            if direction is None:
                angular: Expr = (2 * n + 1) * cast(Expr, legendre(n)).subs(_X, cos(_TH))
            elif form == "legendre":
                cos_gamma = _cos_gamma(_TH, _PHI, th_k, phi_k)
                angular = (2 * n + 1) * cast(Expr, legendre(n)).subs(_X, cos_gamma)
            else:
                angular = 4 * pi * _addition_sum(n, _TH, _PHI, th_k, phi_k)
            total += bessel * angular
        return total
    if wavenumber is None:
        raise TypeError("numeric evaluation needs a numeric wavenumber")
    wave_value = _numeric_parameter(_positive(wavenumber, "wavenumber"), "wavenumber")
    th_k_value, phi_k_value = (
        (0.0, 0.0)
        if direction is None
        else (
            _numeric_parameter(direction[0], "k_dir"),
            _numeric_parameter(direction[1], "k_dir"),
        )
    )
    radii, polar, azimuth = points.first, points.th, points.phi
    bessel_rows = _spherical_jn(L, wave_value * radii)
    phases = np.array([1j**n for n in range(L + 1)]).reshape((-1,) + (1,) * radii.ndim)
    if form == "legendre" or direction is None:
        from ._numeric import legendre_p_rows

        cos_g = np.cos(polar) * math.cos(th_k_value) + np.sin(polar) * math.sin(
            th_k_value
        ) * np.cos(azimuth - phi_k_value)
        rows = legendre_p_rows(L, np.clip(cos_g, -1.0, 1.0))
        weights = (2 * np.arange(L + 1) + 1).reshape(phases.shape)
        values = np.sum(phases * weights * bessel_rows * rows, axis=0)
    else:
        from .all_degrees import spherical_harmonic_all

        yk = np.conj(spherical_harmonic_all(L, th_k_value, phi_k_value))
        yx = spherical_harmonic_all(L, polar, azimuth)
        values = np.zeros(radii.shape, dtype=complex)
        for n in range(L + 1):
            block = np.tensordot(yk[n * n : (n + 1) ** 2], yx[n * n : (n + 1) ** 2], 1)
            values = values + 4 * np.pi * phases[n] * bessel_rows[n] * block
    return complex(values) if points.scalar else values


# --- hydrogen-like atoms ----------------------------------------------------------------


def _quantum_numbers(n: Any, ell: Any, m: Any | None = None) -> tuple[int, int, int]:
    principal = as_int(n, "n")
    if principal < 1:
        raise ValueError(f"n must be >= 1, got {principal}")
    azimuthal = as_int(ell, "l")
    if not 0 <= azimuthal < principal:
        raise ValueError(f"l must satisfy 0 <= l < n = {principal}, got {azimuthal}")
    magnetic = 0 if m is None else as_int(m, "m")
    if abs(magnetic) > azimuthal:
        raise ValueError(f"m must satisfy |m| <= l = {azimuthal}, got {magnetic}")
    return principal, azimuthal, magnetic


def _radial_expr(n: int, ell: int, Z: Any) -> Expr:
    rho = 2 * Z * r / n
    norm = sqrt((2 * Z / n) ** 3 * factorial(n - ell - 1) / (2 * n * factorial(n + ell)))
    return cast(
        Expr,
        norm * exp(-rho / 2) * rho**ell * assoc_laguerre(n - ell - 1, 2 * ell + 1, rho),
    )


def _radial_values(n: int, ell: int, Z: float, radii: np.ndarray) -> np.ndarray:
    # Overflow (ρ = inf for a huge finite r, or ρ^l L(ρ) far out) is repaired below.
    with np.errstate(divide="ignore", invalid="ignore", under="ignore", over="ignore"):
        rho = 2 * Z * radii / n
        alpha = 2 * ell + 1
        degree = n - ell - 1
        previous = np.zeros_like(rho)
        current = np.ones_like(rho)
        for j in range(degree):
            previous, current = (
                current,
                ((2 * j + 1 + alpha - rho) * current - (j + alpha) * previous) / (j + 1),
            )
        log_norm = 0.5 * (
            3 * math.log(2 * Z / n)
            + math.lgamma(n - ell)
            - math.log(2 * n)
            - math.lgamma(n + ell + 1)
        )
        power = rho**ell if ell else np.ones_like(rho)
        values = np.exp(log_norm - rho / 2) * power * current
        # Far out, e^{-ρ/2} underflows while ρ^l L(ρ) overflows (inf·0 = nan): redo
        # those points in log space with a rescaled Laguerre recurrence.
        far = np.isfinite(rho) & ((rho > 600) | ~np.isfinite(values))
        if np.any(far):
            values = np.where(far, _radial_log_values(rho, ell, degree, log_norm), values)
        # R_nl -> 0 as r -> inf.
        return np.where(np.isposinf(rho), 0.0, values)


def _radial_log_values(
    rho: np.ndarray, ell: int, degree: int, log_norm: float
) -> np.ndarray:
    """``e^{log_norm - ρ/2} ρ^l L_degree^{(2l+1)}(ρ)`` evaluated in log space."""
    alpha = 2 * ell + 1
    x = np.where(np.isfinite(rho), rho, 0.0)
    previous = np.zeros_like(x)
    current = np.ones_like(x)
    log_scale = np.zeros_like(x)
    for j in range(degree):
        previous, current = (
            current,
            ((2 * j + 1 + alpha - x) * current - (j + alpha) * previous) / (j + 1),
        )
        # Exact power-of-two rescaling keeps the recurrence finite.
        _, exponent = np.frexp(np.maximum(np.abs(current), np.abs(previous)))
        current = np.ldexp(current, -exponent)
        previous = np.ldexp(previous, -exponent)
        log_scale += exponent * math.log(2.0)
    log_power = ell * np.log(x) if ell else np.zeros_like(x)
    log_magnitude = log_norm - x / 2 + log_power + log_scale + np.log(np.abs(current))
    return np.sign(current) * np.exp(log_magnitude)


@overload
def hydrogen_radial(
    n: SupportsIndex,
    ell: SupportsIndex,
    /,
    r: None = ...,
    *,
    Z: Any = ...,
) -> Expr: ...
@overload
def hydrogen_radial(
    n: SupportsIndex,
    ell: SupportsIndex,
    /,
    r: float,
    *,
    Z: Any = ...,
) -> float: ...
@overload
def hydrogen_radial(
    n: SupportsIndex,
    ell: SupportsIndex,
    /,
    r: ArrayLike,
    *,
    Z: Any = ...,
) -> float | NDArray[np.float64]: ...
def hydrogen_radial(
    n: SupportsIndex,
    ell: SupportsIndex,
    /,
    r: ArrayLike | None = None,
    *,
    Z: Any = 1,
) -> Any:
    """
    Radial function ``R_nl(r)`` of a hydrogen-like atom (atomic units).

    ``R_nl = sqrt((2Z/n)³ (n-l-1)! / (2n (n+l)!)) e^{-ρ/2} ρ^l L_{n-l-1}^{(2l+1)}(ρ)``
    with ``ρ = 2Zr/n`` and the generalized Laguerre polynomial of
    :func:`sympy.assoc_laguerre`; ``∫_0^∞ R_nl² r² dr = 1``. Equal to
    :func:`sympy.physics.hydrogen.R_nl`.

    Args:
        n (int): Positional-only. The principal quantum number (>= 1).
        l (int): Positional-only. The azimuthal quantum number, ``0 <= l < n``.
        r (float, array-like, None): The radius (in Bohr radii); None for the sympy
            expression in :data:`r`.
        Z (int, sympy expression): Keyword-only. The nuclear charge (> 0).

    Returns:
        A sympy expression, a ``float`` or a float array.

    Examples:
        >>> hydrogen_radial(1, 0)
        2*exp(-r)
        >>> hydrogen_radial(2, 1)
        sqrt(6)*r*exp(-r/2)/12
        >>> round(hydrogen_radial(2, 0, 1.0), 12)
        0.21444097124
    """
    principal, azimuthal, _ = _quantum_numbers(n, ell)
    charge = _positive(Z, "Z")
    if r is None:
        return sympy.simplify(_radial_expr(principal, azimuthal, sympify(charge)))
    radii, scalar = as_points(r, "r")
    values = np.asarray(radii, dtype=float)
    if np.any(values < 0):
        raise ValueError("r must be >= 0")
    result = _radial_values(principal, azimuthal, _numeric_parameter(charge, "Z"), values)
    return float(result) if scalar else result


@overload
def hydrogen_orbital(
    n: SupportsIndex,
    ell: SupportsIndex,
    m: SupportsIndex,
    /,
    r: None = ...,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    Z: Any = ...,
    real: bool = ...,
    csphase: bool = ...,
) -> Expr: ...
@overload
def hydrogen_orbital(
    n: SupportsIndex,
    ell: SupportsIndex,
    m: SupportsIndex,
    /,
    r: ArrayLike,
    th: ArrayLike | None = ...,
    phi: ArrayLike | None = ...,
    *,
    theta: ArrayLike | None = ...,
    Z: Any = ...,
    real: bool = ...,
    csphase: bool = ...,
) -> Any: ...
def hydrogen_orbital(
    n: SupportsIndex,
    ell: SupportsIndex,
    m: SupportsIndex,
    /,
    r: ArrayLike | None = None,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    Z: Any = 1,
    real: bool = False,
    csphase: bool = False,
) -> Any:
    """
    Wave function ``ψ_nlm = R_nl(r) Y_l^m(θ, φ)`` of a hydrogen-like atom.

    In atomic units, with :func:`hydrogen_radial` and the orthonormal harmonics of the
    library, so ``∫ |ψ|² d³x = 1``. ``ψ`` solves ``-Δψ/2 - Zψ/r = E_n ψ`` with
    :func:`hydrogen_energy` ``E_n = -Z²/(2n²)``. Without the Condon-Shortley phase
    this is ``(-1)^m`` times :func:`sympy.physics.hydrogen.Psi_nlm` (whose arguments
    are ``(n, l, m, r, phi, theta)``, azimuth first); ``csphase=True`` gives sympy's.

    With ``real=True`` the angular part is the real harmonic ``S_l^m``: the real
    orbitals of chemistry, ``p_x``, ``p_y``, ``p_z`` for ``l = 1`` and ``m = 1, -1, 0``
    and so on (:func:`orbital_label`), each a positive multiple of its Cartesian
    polynomial (``ψ_211`` real ``= x e^{-r/2} / (4 sqrt(2π))``).

    Args:
        n, l, m (int): Positional-only. The quantum numbers, ``n >= 1``,
            ``0 <= l < n``, ``|m| <= l``.
        r, th, phi (float, array-like, None): The evaluation points (broadcast
            together); all three or none (sympy expression in :data:`r`, θ, φ).
        theta: Keyword-only alias of ``th``.
        Z (int, sympy expression): Keyword-only. The nuclear charge (> 0).
        real (bool): Keyword-only. The real orbital ``R_nl S_l^m``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.

    Returns:
        A sympy expression, or a ``complex`` (``float`` if ``real``) or an array.

    Examples:
        >>> hydrogen_orbital(1, 0, 0)
        exp(-r)/sqrt(pi)
        >>> hydrogen_orbital(2, 1, 1, real=True)
        sqrt(2)*r*exp(-r/2)*sin(θ)*cos(φ)/(8*sqrt(pi))
        >>> round(hydrogen_orbital(2, 1, 0, 1.0, 0.0, 0.0).real, 12)
        0.06049268113
    """
    from .spherical_harmonics import spherical_harmonic

    principal, azimuthal, magnetic = _quantum_numbers(n, ell, m)
    charge = _positive(Z, "Z")
    real = _check_bool(real, "real")
    csphase = _check_bool(csphase, "csphase")
    points = _points(r, _resolve_theta(th, theta), phi, "r")
    if points is None:
        angular = spherical_harmonic(azimuthal, magnetic, real=real, csphase=csphase)
        radial = _radial_expr(principal, azimuthal, sympify(charge))
        return sympy.simplify(radial * angular)
    if np.any(points.first < 0):
        raise ValueError("r must be >= 0")
    radial_values = _radial_values(
        principal, azimuthal, _numeric_parameter(charge, "Z"), points.first
    )
    angular_values = spherical_harmonic(
        azimuthal, magnetic, points.th, points.phi, real=real, csphase=csphase
    )
    values = radial_values * np.asarray(angular_values)
    if points.scalar:
        return float(values) if real else complex(values)
    return values


def hydrogen_energy(n: SupportsIndex, /, *, Z: Any = 1) -> Expr:
    """
    Energy ``E_n = -Z²/(2n²)`` (hartree) of a hydrogen-like atom.

    Examples:
        >>> hydrogen_energy(2)
        -1/8
    """
    principal = as_int(n, "n")
    if principal < 1:
        raise ValueError(f"n must be >= 1, got {principal}")
    charge = sympify(_positive(Z, "Z"))
    return cast(Expr, -(charge**2) / (2 * Integer(principal) ** 2))


_LABELS: dict[tuple[int, int], str] = {
    (0, 0): "s",
    (1, -1): "py",
    (1, 0): "pz",
    (1, 1): "px",
    (2, -2): "dxy",
    (2, -1): "dyz",
    (2, 0): "dz2",
    (2, 1): "dxz",
    (2, 2): "dx2-y2",
    (3, -3): "fy(3x2-y2)",
    (3, -2): "fxyz",
    (3, -1): "fyz2",
    (3, 0): "fz3",
    (3, 1): "fxz2",
    (3, 2): "fz(x2-y2)",
    (3, 3): "fx(x2-3y2)",
}


def orbital_label(ell: SupportsIndex, m: SupportsIndex, /) -> str:
    """
    Chemistry name of the real orbital with angular part ``S_l^m`` (``l <= 3``).

    ``S_l^m`` is a positive multiple of the Cartesian polynomial in the name, divided
    by ``r^l``: ``p_x = S_1^1``, ``p_y = S_1^{-1}``, ``p_z = S_1^0``,
    ``d_xy = S_2^{-2}``, ``d_yz = S_2^{-1}``, ``d_z² = S_2^0`` (``∝ 3z² - r²``),
    ``d_xz = S_2^1``, ``d_x²-y² = S_2^2``, and for ``l = 3``: ``f_y(3x²-y²)``,
    ``f_xyz``, ``f_yz²`` (``∝ y(5z² - r²)``), ``f_z³`` (``∝ z(5z² - 3r²)``), ``f_xz²``,
    ``f_z(x²-y²)``, ``f_x(x²-3y²)`` for ``m = -3, ..., 3``.

    Examples:
        >>> orbital_label(1, 1), orbital_label(2, -2), orbital_label(3, 0)
        ('px', 'dxy', 'fz3')
    """
    degree = as_int(ell, "l")
    order = as_int(m, "m")
    if not 0 <= degree <= 3:
        raise ValueError(f"orbital labels are defined for 0 <= l <= 3, got {degree}")
    if abs(order) > degree:
        raise ValueError(f"m must satisfy |m| <= l = {degree}, got {order}")
    return _LABELS[(degree, order)]
