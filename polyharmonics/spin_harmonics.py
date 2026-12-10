"""Spin-weighted spherical harmonics ``ₛY_n^m`` and the spin operators ð and ð̄.

Convention
    The spin-weighted harmonics of this package are

    ``ₛY_n^m(θ, φ) = sqrt((2n+1)/(4π)) e^{imφ} d^n_{m,-s}(θ)
    = sqrt((2n+1)/(4π)) conj(D^n_{m,-s}(φ, θ, 0))``

    with the Wigner matrices ``d`` and ``D`` of :mod:`polyharmonics.rotations` (which
    are ``(-1)^{m'-m}`` times the standard Condon-Shortley ones). They are ``(-1)^m``
    times the harmonics of Goldberg et al. (1967) as written in most references (for
    example Wikipedia's "Spin-weighted spherical harmonics"):

    ``ₛY_n^m = (-1)^m ₛY_n^m|_Goldberg``

    exactly as the harmonics ``Y_n^m`` of this package are ``(-1)^m`` times the
    Condon-Shortley ones. In particular ``₀Y_n^m`` *is*
    :func:`~polyharmonics.spherical_harmonic` ``(n, m)`` (orthonormal, without the
    Condon-Shortley phase), and ``csphase=True`` gives the Goldberg harmonics
    (``₀Y_n^m`` is then ``scipy.special.sph_harm_y``). The default therefore flips
    the sign of the odd-m harmonics with respect to Goldberg's and to the tables of
    gravitational-wave codes such as LALSuite (for example ``₋₂Y_2^1 = sqrt(5/(16π))
    sin θ (1 + cos θ) e^{iφ}`` there): use ``csphase=True`` to reproduce them. For
    every spin weight
    ``|s| <= n`` the functions ``ₛY_n^m`` (``|m| <= n``) are orthonormal on the unit
    sphere, and

    ``conj(ₛY_n^m) = (-1)^{m+s} ₋ₛY_n^{-m}``.

    They vanish identically when ``|s| > n`` or ``|m| > n`` (this is what the spin
    operators produce at the end of the ladder, see below), so those indices return
    ``0`` instead of raising.

Spin operators
    With the convention of Newman and Penrose (1966), for a quantity ``η`` of spin
    weight ``s``,

    ``ð η = -(sin θ)^s (∂_θ + i/sin θ ∂_φ) [(sin θ)^{-s} η]``

    ``ð̄ η = -(sin θ)^{-s} (∂_θ - i/sin θ ∂_φ) [(sin θ)^s η]``

    (:func:`eth`, :func:`eth_bar`), and on the harmonics

    ``ð ₛY_n^m = +sqrt((n-s)(n+s+1)) ₛ₊₁Y_n^m``,
    ``ð̄ ₛY_n^m = -sqrt((n+s)(n-s+1)) ₛ₋₁Y_n^m``,

    so ``ð̄ ð ₛY_n^m = -(n-s)(n+s+1) ₛY_n^m``. Both relations hold with either value
    of ``csphase`` (the phase depends only on m).

Numerical method
    ``s = 0`` is delegated to :func:`~polyharmonics.spherical_harmonic`. For ``s != 0``
    the Wigner ``d^n_{m,-s}(θ)`` comes from the stable eigen-decomposition of
    :func:`polyharmonics.rotations.wigner_small_d` (Trapani-Navaza), evaluated in chunks
    of points so that its ``points x (2n+1)`` intermediate stays bounded; its error is
    absolute, about ``n·1e-16`` times ``sqrt((2n+1)/(4π))``. The small values that lie
    beyond every zero of ``d`` (the evanescent regions towards the poles) are then
    recomputed by the three-term recurrence in the degree at fixed orders, started at
    ``max(|m|, |s|)`` from the single-term closed form, with a separate binary exponent
    when the values would underflow, and kept where the sign changes of the recurrence
    (a Sturm sequence) confirm the region. There the result is accurate in *relative*
    terms (about ``1e-14`` at ``n = 300``) even for values such as ``1e-200``, and at
    ``θ = 0`` the zeros are exact (at ``math.pi``, which is not π, the values are tiny
    but correct). In the oscillatory region the error stays absolute: close to a zero
    of ``d`` the relative error grows as the value shrinks, as for any floating-point
    evaluation. Memory is linear in the number of points. The alternating Goldberg sum
    is never evaluated in floating point. Symbolic expressions are built exactly (sympy
    ``Rational`` and ``sqrt``) from Wigner's explicit sum, written in ``sin θ`` and
    ``cos θ``.
"""

from __future__ import annotations

import math
from typing import Any, SupportsIndex, cast, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Basic,
    Expr,
    I,
    Integer,
    Poly,
    Rational,
    Symbol,
    cos,
    cot,
    diff,
    exp,
    pi,
    sin,
    sqrt,
    sympify,
)

from ._validation import as_degree, as_int, as_points
from .conventions import check_csphase
from .rotations import wigner_small_d
from .spherical_harmonics import spherical_harmonic
from .symbols import phi as PHI
from .symbols import th as TH

__all__ = ["spin_weighted_harmonic", "spin_weighted_spherical_harmonic", "eth", "eth_bar"]


# --- validation -------------------------------------------------------------------------


def _resolve_theta(th: Any, theta: Any) -> Any:
    if theta is not None:
        if th is not None:
            raise TypeError("th and theta are aliases: pass only one of them")
        return theta
    return th


def _check_indices(s: object, n: object, m: object) -> tuple[int, int, int]:
    s_ = as_int(s, "s")
    n_ = as_degree(n)
    m_ = as_int(m, "m")
    return s_, n_, m_


# --- exact construction -----------------------------------------------------------------


def _symbolic(s: int, n: int, m: int, csphase: bool) -> Expr:
    """Exact ``ₛY_n^m`` in ``θ`` and ``φ`` (``|s|, |m| <= n``, ``s != 0``).

    Wigner's sum for ``d^n_{m,-s}(θ)`` (library sign ``(-1)^k``) has the terms
    ``cos(θ/2)^a sin(θ/2)^b`` with ``a + b = 2n`` and ``a ≡ b ≡ m + s (mod 2)``, so
    each one is ``sin(θ)^e (1 + cos θ)^p (1 - cos θ)^q / 2^n`` with ``e = (m+s) mod 2``.
    The common powers of ``1 ± cos θ`` are factored out (pairs of them become
    ``sin(θ)^2``) and the remaining polynomial in ``cos θ`` is made primitive.
    """
    x = Symbol("x")
    e = (m + s) % 2
    k_min = max(0, -s - m)
    k_max = min(n - s, n - m)
    # Exponents of (1 + x) and (1 - x) of the term k (after taking out sin^e).
    p_of = {k: (2 * n - s - m - 2 * k - e) // 2 for k in range(k_min, k_max + 1)}
    q_of = {k: (m + s + 2 * k - e) // 2 for k in range(k_min, k_max + 1)}
    p_min = p_of[k_max]
    q_min = q_of[k_min]
    total = Integer(0)
    for k in range(k_min, k_max + 1):
        denominator = (
            math.factorial(n - s - k)
            * math.factorial(k)
            * math.factorial(m + s + k)
            * math.factorial(n - m - k)
        )
        sign = -1 if k % 2 else 1
        total += (
            Rational(sign, denominator)
            * (1 + x) ** (p_of[k] - p_min)
            * (1 - x) ** (q_of[k] - q_min)
        )
    content, primitive = Poly(total, x).primitive()
    if primitive.LC() < 0:
        content, primitive = -content, -primitive
    pairs = min(p_min, q_min)
    root = (
        (2 * n + 1)
        * math.factorial(n + m)
        * math.factorial(n - m)
        * math.factorial(n - s)
        * math.factorial(n + s)
    )
    sign = -1 if csphase and m % 2 else 1
    factor = sign * content * sqrt(Integer(root)) / (Integer(2) ** (n + 1) * sqrt(pi))
    c = cos(TH)
    return cast(
        Expr,
        factor
        * sin(TH) ** (e + 2 * pairs)
        * (1 + c) ** (p_min - pairs)
        * (1 - c) ** (q_min - pairs)
        * primitive.as_expr().subs(x, c)
        * exp(I * m * PHI),
    )


# --- numeric kernel ---------------------------------------------------------------------

# Below this binary exponent the starting value of the recurrence may lose precision
# to subnormals (or underflow to 0): the values then carry a separate exponent.
_PLAIN_MIN_EXPONENT = -900
# The mantissas of the extended recurrence are kept within 2^(+-_RESCALE).
_RESCALE = 400
# Values of the eigen-decomposition of rotations (absolute error ~ n·1e-16) below
# _SMALL in the classically forbidden region, or below _TINY anywhere, are recomputed
# with the recurrence, which is accurate in relative terms outside the oscillatory
# region.
_SMALL = 1e-2
_TINY = 1e-5
# Elements of the (points x (2n+1)) intermediate of rotations.wigner_small_d per chunk.
_CHUNK_ELEMENTS = 1 << 18


def _sqrt_ratio(numerator: int, denominator: int) -> tuple[float, int]:
    """``sqrt(numerator / denominator)`` as ``(mantissa, exponent)``, for integers of
    any size (no overflow), accurate to a few ulp."""
    shift = numerator.bit_length() - denominator.bit_length() - 106
    if shift >= 0:
        quotient = numerator // (denominator << shift)
    else:
        quotient = (numerator << -shift) // denominator
    mantissa, exponent = math.frexp(float(quotient))
    exponent += shift
    if exponent % 2:
        mantissa, exponent = mantissa * 2.0, exponent - 1
    return math.sqrt(mantissa), exponent // 2


def _power(base: np.ndarray, power: int) -> tuple[np.ndarray, np.ndarray]:
    """``base**power`` as mantissas and int64 binary exponents (``power >= 0``)."""
    if power == 0:
        return np.ones(base.shape), np.zeros(base.shape, dtype=np.int64)
    mantissa, exponent = np.frexp(base)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = power * np.log2(np.abs(mantissa))
        whole = np.floor(t)
        value = np.exp2(t - whole)
    if power % 2:
        value = np.where(mantissa < 0, -value, value)
    value = np.where(mantissa == 0, 0.0, value)
    whole = np.where(np.isfinite(whole), whole, 0.0)
    return value, power * exponent.astype(np.int64) + whole.astype(np.int64)


def _d_recurrence(
    n: int, mp: int, mm: int, beta: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """``d^n_{mp,mm}(β)`` (library convention) by the three-term recurrence in degree.

    The recurrence starts at ``j0 = max(|mp|, |mm|) >= 1``, where Wigner's sum has the
    single term ``± sqrt(rational) cos(β/2)^a sin(β/2)^b``, and runs with the orders
    fixed:

    ``j sqrt(((j+1)²-mp²)((j+1)²-mm²)) d^{j+1} = (2j+1)(j(j+1) cos β - mp mm) d^j
    - (j+1) sqrt((j²-mp²)(j²-mm²)) d^{j-1}``

    (the phase ``(-1)^{mp-mm}`` between the library's ``d`` and the Condon-Shortley one
    does not depend on ``j``). It needs ``O(len(β))`` memory. When the starting value
    is below about ``2^-900`` the values carry a separate binary exponent, so the
    result keeps its relative precision until the final conversion to float.

    Returns:
        The values and a mask of the points outside the oscillatory region. ``d^j`` is
        a fixed factor times a Jacobi polynomial ``P_{j-j0}^{(a,b)}(cos β)`` whose
        sequence is a Sturm sequence: the number of sign changes of ``d^{j0}, ...,
        d^n`` counts the zeros on one side of ``cos β``. With no change, or ``n - j0``
        changes, the point lies beyond every zero, where the recurrence computes the
        dominant solution and is accurate in relative terms.
    """
    j0 = max(abs(mp), abs(mm))
    k = max(0, mm - mp)
    a = 2 * j0 + mm - mp - 2 * k  # power of cos(β/2)
    b = mp - mm + 2 * k  # power of sin(β/2)
    f = math.factorial
    coef_mant, coef_exp = _sqrt_ratio(
        f(j0 + mp) * f(j0 - mp) * f(j0 + mm) * f(j0 - mm),
        (f(j0 + mm - k) * f(k) * f(mp - mm + k) * f(j0 - mp - k)) ** 2,
    )
    if k % 2:
        coef_mant = -coef_mant
    with np.errstate(invalid="ignore"):  # infinite angles give NaN
        c, s = np.cos(beta / 2), np.sin(beta / 2)
    c_mant, c_exp = _power(c, a)
    s_mant, s_exp = _power(s, b)
    mant = coef_mant * c_mant * s_mant
    exp = coef_exp + c_exp + s_exp
    extended = coef_exp > 900 or bool(np.any((exp < _PLAIN_MIN_EXPONENT) & (mant != 0)))
    if extended:
        mant, shift = np.frexp(mant)
        exp = exp + shift
    else:
        with np.errstate(invalid="ignore"):
            mant = math.ldexp(coef_mant, coef_exp) * c**a * s**b
    # cos β = 1 - 2 sin²(β/2) = 2 cos²(β/2) - 1, whichever keeps 1 ∓ cos β accurate:
    # near the poles the values depend on n² (1 ∓ cos β), which cos β itself rounds.
    north = np.abs(s) <= np.abs(c)
    w = np.where(north, -2.0 * s * s, 2.0 * c * c)
    pole = np.where(north, 1.0, -1.0)
    changes = np.zeros(beta.shape, dtype=np.int64)
    prev = np.zeros(beta.shape)
    cur = mant
    for j in range(j0, n):
        jp = j + 1
        denominator = j * math.sqrt((jp * jp - mp * mp) * (jp * jp - mm * mm))
        alpha = (2 * j + 1) * j * jp
        offset = -(2 * j + 1) * mp * mm
        gamma = jp * math.sqrt((j * j - mp * mp) * (j * j - mm * mm)) / denominator
        # (alpha cos β + offset) / denominator, with alpha ± offset exact integers.
        factor = ((alpha * pole + offset) + alpha * w) / denominator
        prev, cur = cur, factor * cur - gamma * prev
        # Signs, not products (which may underflow). A zero d^j is followed by a value
        # of the opposite sign: count it once.
        changes += (cur != 0) & (prev != 0) & (np.signbit(cur) != np.signbit(prev))
        changes += (cur == 0) & (prev != 0)
        if extended:
            size = np.maximum(np.abs(cur), np.abs(prev))
            rescale = (size > 2.0**_RESCALE) | ((size < 2.0**-_RESCALE) & (size > 0))
            if rescale.any():
                shift = np.where(rescale, np.frexp(size)[1], 0).astype(np.int32)
                cur, prev = np.ldexp(cur, -shift), np.ldexp(prev, -shift)
                exp = exp + shift
    if extended:
        cur = np.ldexp(cur, np.clip(exp, -(2**30), 2**30).astype(np.int32))
    outside = (changes == 0) | (changes == n - j0)
    return np.asarray(cur, dtype=float), outside


def _spin_d(n: int, mp: int, mm: int, beta: np.ndarray) -> np.ndarray:
    """``d^n_{mp,mm}(β)`` for a 1-D array of angles, ``max(|mp|, |mm|) >= 1``.

    The eigen-decomposition of :func:`polyharmonics.rotations.wigner_small_d`
    (absolute error about ``n·1e-16``) is evaluated in chunks, so that its
    ``points x (2n+1)`` intermediate stays bounded. The points where it is small and
    that may lie beyond every zero of ``d`` go through :func:`_d_recurrence` (relative
    accuracy, extended exponent), whose value is kept where its Sturm count confirms
    it. The semiclassical test ``(n+1/2)² sin²β < mp² + mm² - 2 mp mm cos β``
    (classically forbidden region, where ``d`` decays exponentially) keeps the
    ordinary O(1) values of the oscillatory region out of the ``O(n)`` Python loop.
    """
    values = np.empty(beta.shape)
    chunk = max(1, _CHUNK_ELEMENTS // (2 * n + 1))
    with np.errstate(invalid="ignore"):  # infinite angles give NaN
        for i in range(0, beta.size, chunk):
            values[i : i + chunk] = wigner_small_d(n, mp, mm, beta[i : i + chunk])
    size = np.abs(values)  # NaN fails every comparison below
    with np.errstate(invalid="ignore"):
        bound = mp * mp + mm * mm - 2 * mp * mm * np.cos(beta)
        forbidden = ((n + 0.5) * np.sin(beta)) ** 2 < bound
    small = ((size < _SMALL) & forbidden) | (size < _TINY)
    if small.any():
        refined, outside = _d_recurrence(n, mp, mm, beta[small])
        values[small] = np.where(outside, refined, values[small])
    return values


# --- public functions -------------------------------------------------------------------


# The symbolic overload comes first and the scalar one before the array one, as in
# polyharmonics.rotations: a sympy argument (typed ``Any``) then matches several
# overloads with different return types and mypy infers ``Any`` for it.
@overload
def spin_weighted_harmonic(
    s: SupportsIndex,
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    csphase: bool = ...,
) -> Expr: ...
@overload
def spin_weighted_harmonic(
    s: SupportsIndex,
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: float = ...,
    phi: float = ...,
    *,
    theta: float | None = ...,
    csphase: bool = ...,
) -> complex: ...
@overload
def spin_weighted_harmonic(
    s: SupportsIndex,
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike | None = ...,
    phi: ArrayLike | None = ...,
    *,
    theta: ArrayLike | None = ...,
    csphase: bool = ...,
) -> complex | NDArray[np.complex128]: ...
def spin_weighted_harmonic(
    s: SupportsIndex,
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: Any = None,
    phi: Any = None,
    *,
    theta: Any = None,
    csphase: bool = False,
) -> Any:
    """
    Spin-weighted spherical harmonic ``ₛY_n^m(θ, φ)``.

    ``ₛY_n^m(θ, φ) = sqrt((2n+1)/(4π)) e^{imφ} d^n_{m,-s}(θ)``, with the Wigner ``d``
    of :func:`~polyharmonics.rotations.wigner_small_d`. This is ``(-1)^m`` times the
    harmonic of Goldberg et al. (1967), so that ``₀Y_n^m`` is exactly
    :func:`~polyharmonics.spherical_harmonic` ``(n, m)`` (see :mod:`the module
    <polyharmonics.spin_harmonics>` for the conventions and the spin operators
    :func:`eth` and :func:`eth_bar`). The harmonics are orthonormal on the sphere for
    each fixed ``s`` and satisfy ``conj(ₛY_n^m) = (-1)^{m+s} ₋ₛY_n^{-m}``.

    Args:
        s (int): Positional-only. The spin weight, any integer.
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer.
        th (float, array-like, sympy expression, None): The polar angle θ in radians.
        phi (float, array-like, sympy expression, None): The azimuthal angle φ in
            radians. ``th`` and ``phi`` must both be given (and broadcastable against
            each other) or both be None, in which case the symbolic expression is
            returned. If either of them is a sympy object (``sympy.pi / 3``, a
            symbol...) the symbolic expression is evaluated exactly at them.
        theta (float, array-like, sympy expression, None): Keyword-only alias of
            ``th``. Passing both ``th`` and ``theta`` raises ``TypeError``.
        csphase (bool): Keyword-only. If True, multiply by ``(-1)^m``: the result is
            then the harmonic of Goldberg et al., as tabulated by gravitational-wave
            codes such as LALSuite (and ``₀Y_n^m`` is ``scipy.special.sph_harm_y``).
            The default differs from them by the sign of the odd-m harmonics.

    Returns:
        A sympy expression in ``θ`` and ``φ`` if no angles are given (or the angles
        are sympy objects), a ``complex`` if both angles are numbers, or a complex
        ``numpy.ndarray`` with the broadcast shape of the angles. The harmonic is 0
        when ``|s| > n`` or ``|m| > n`` (the ladder of :func:`eth` and :func:`eth_bar`
        ends there): ``Integer(0)``, ``0j`` or an array of zeros.

    Raises:
        TypeError: if ``s``, ``n`` or ``m`` are not integers, or both ``th`` and
            ``theta`` are given.
        ValueError: if ``n < 0``, only one of the angles is given, or the angles do
            not broadcast.

    Examples:
        >>> spin_weighted_harmonic(0, 1, 1) == spherical_harmonic(1, 1)
        True
        >>> spin_weighted_harmonic(1, 1, 0)
        sqrt(6)*sin(θ)/(4*sqrt(pi))
        >>> spin_weighted_harmonic(-2, 2, 2)
        sqrt(5)*(cos(θ) + 1)**2*exp(2*I*φ)/(8*sqrt(pi))
        >>> spin_weighted_harmonic(2, 2, 2)
        sqrt(5)*(1 - cos(θ))**2*exp(2*I*φ)/(8*sqrt(pi))
        >>> spin_weighted_harmonic(1, 2, 1, csphase=True)
        -sqrt(5)*(1 - cos(θ))*(2*cos(θ) + 1)*exp(I*φ)/(4*sqrt(pi))
        >>> spin_weighted_harmonic(3, 2, 0)
        0
        >>> spin_weighted_harmonic(-2, 2, 2, th=0.0, phi=0.0)
        (0.6307831305050401+0j)
        >>> from sympy import pi
        >>> spin_weighted_harmonic(1, 1, 0, th=pi / 2, phi=0)
        sqrt(6)/(4*sqrt(pi))
    """
    th = _resolve_theta(th, theta)
    s_, n_, m_ = _check_indices(s, n, m)
    csphase = check_csphase(csphase)
    if (th is None) != (phi is None):
        raise ValueError("th (or theta) and phi must both be provided or both be None")
    vanishes = abs(s_) > n_ or abs(m_) > n_

    if th is None or isinstance(th, Basic) or isinstance(phi, Basic):
        if vanishes:
            expr: Expr = Integer(0)
        elif s_ == 0:
            expr = spherical_harmonic(n_, m_, csphase=csphase)
        else:
            expr = _symbolic(s_, n_, m_, csphase)
        if th is None:
            return expr
        if np.ndim(th) != 0 or np.ndim(phi) != 0:
            raise TypeError("sympy angles must be scalars")
        return expr.subs({TH: sympify(th), PHI: sympify(phi)})

    th_values, th_scalar = as_points(th, "th")
    phi_values, phi_scalar = as_points(phi, "phi")
    try:
        t, p = np.broadcast_arrays(
            np.asarray(th_values, dtype=float), np.asarray(phi_values, dtype=float)
        )
    except ValueError:
        raise ValueError(
            f"th and phi must have broadcastable shapes, got {np.shape(th_values)} "
            f"and {np.shape(phi_values)}"
        ) from None
    scalar = th_scalar and phi_scalar
    if vanishes:
        values = np.zeros(t.shape, dtype=complex)
    elif s_ == 0:
        values = np.asarray(
            spherical_harmonic(n_, m_, th=t, phi=p, csphase=csphase), dtype=complex
        )
    else:
        d = _spin_d(n_, m_, -s_, t.ravel()).reshape(t.shape)
        scale = math.sqrt((2 * n_ + 1) / (4 * math.pi))
        if csphase and m_ % 2:
            scale = -scale
        values = scale * d * np.exp(1j * m_ * p)
    return complex(values) if scalar else values


def _spin_operator(f: object, s: object, direction: int) -> Expr:
    s_ = as_int(s, "s")
    expr = sympify(f)
    if not isinstance(expr, Expr):
        raise TypeError(f"f must be a sympy expression, got {f!r}")
    return cast(
        Expr,
        -(
            diff(expr, TH)
            + direction * I / sin(TH) * diff(expr, PHI)
            - direction * s_ * cot(TH) * expr
        ),
    )


def eth(f: Expr | complex, s: SupportsIndex, /) -> Expr:
    """
    Spin-raising operator ``ð`` applied to a quantity ``f`` of spin weight ``s``.

    ``ð f = -(sin θ)^s (∂_θ + i/sin θ ∂_φ) [(sin θ)^{-s} f]
    = -(∂_θ f + i/sin θ ∂_φ f - s cot θ f)`` (Newman and Penrose, 1966). The result
    has spin weight ``s + 1``, and on the harmonics of :func:`spin_weighted_harmonic`

    ``ð ₛY_n^m = sqrt((n-s)(n+s+1)) ₛ₊₁Y_n^m``

    (which is 0 for ``s = n``).

    Args:
        f (sympy expression): Positional-only. A function of the symbols ``θ`` and
            ``φ`` of :mod:`polyharmonics.symbols`.
        s (int): Positional-only. The spin weight of ``f``.

    Returns:
        The sympy expression ``ð f``, not simplified (use ``sympy.simplify``).

    Examples:
        >>> from sympy import simplify, sqrt
        >>> Y = spin_weighted_harmonic(0, 1, 0)
        >>> eth(Y, 0)
        sqrt(3)*sin(θ)/(2*sqrt(pi))
        >>> simplify(eth(Y, 0) - sqrt(2) * spin_weighted_harmonic(1, 1, 0))
        0
    """
    return _spin_operator(f, s, 1)


def eth_bar(f: Expr | complex, s: SupportsIndex, /) -> Expr:
    """
    Spin-lowering operator ``ð̄`` applied to a quantity ``f`` of spin weight ``s``.

    ``ð̄ f = -(sin θ)^{-s} (∂_θ - i/sin θ ∂_φ) [(sin θ)^s f]
    = -(∂_θ f - i/sin θ ∂_φ f + s cot θ f)`` (Newman and Penrose, 1966). The result
    has spin weight ``s - 1``, and on the harmonics of :func:`spin_weighted_harmonic`

    ``ð̄ ₛY_n^m = -sqrt((n+s)(n-s+1)) ₛ₋₁Y_n^m``

    (which is 0 for ``s = -n``).

    Args:
        f (sympy expression): Positional-only. A function of the symbols ``θ`` and
            ``φ`` of :mod:`polyharmonics.symbols`.
        s (int): Positional-only. The spin weight of ``f``.

    Returns:
        The sympy expression ``ð̄ f``, not simplified (use ``sympy.simplify``).

    Examples:
        >>> from sympy import simplify, sqrt
        >>> Y = spin_weighted_harmonic(0, 1, 0)
        >>> eth_bar(Y, 0)
        sqrt(3)*sin(θ)/(2*sqrt(pi))
        >>> simplify(eth_bar(Y, 0) + sqrt(2) * spin_weighted_harmonic(-1, 1, 0))
        0
    """
    return _spin_operator(f, s, -1)


#: Alias of :func:`spin_weighted_harmonic` (the name used in the roadmap and by other
#: libraries).
spin_weighted_spherical_harmonic = spin_weighted_harmonic
