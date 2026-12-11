"""Jacobi polynomials ``P_n^(α,β)`` and the Legendre functions built from them.

* :func:`jacobi`: the Jacobi polynomial ``P_n^(α,β)(x)``, symbolic (exact for rational
  parameters, symbolic parameters allowed) or numeric (stable three-term recurrence).
* :func:`jacobi_norm_squared`: ``h_n = ∫ (1-x)^α (1+x)^β P_n^(α,β)(x)^2 dx`` over
  ``[-1, 1]``.
* :func:`jacobi_roots`: Gauss-Jacobi nodes and weights (Golub-Welsch).
* :func:`legendre_rodrigues`: ``P_n`` from Rodrigues' formula (a didactic variant of
  :func:`~polyharmonics.legendre`).
* :func:`associated_legendre_jacobi`: ``P_n^m`` through the Jacobi polynomial
  ``P_{n-m}^(m,m)``.

Conventions (DLMF 18.3): ``P_n^(α,β)(1) = binomial(n+α, n)``, positive leading
coefficient, and ``P_n^(0,0) = P_n``. The polynomial is defined for *every* α and β (its
coefficients are polynomials in them); orthogonality with the weight
``(1-x)^α (1+x)^β`` on ``[-1, 1]`` needs ``α, β > -1``.

The identity ``P_n^m(x) = (n+m)!/(2^m n!) (1-x^2)^(m/2) P_{n-m}^(m,m)(x)`` (DLMF 18.9.15
applied ``m`` times to ``P_n = P_n^(0,0)``) carries no Condon-Shortley phase, which is the
convention of the library.
"""

from __future__ import annotations

import decimal
import math
import numbers
from fractions import Fraction
from typing import Any, Callable, Literal, SupportsFloat, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Add,
    Basic,
    Expr,
    Float,
    Integer,
    Poly,
    Rational,
    cos,
    expand,
    factorial,
    gamma,
    sin,
    sqrt,
    sympify,
)

from . import _numeric
from ._mp import _LOCK, locked_workdps
from ._validation import as_degree, as_int, as_points
from .conventions import check_polar
from .symbols import th, x

__all__ = [
    "PolyNorm",
    "jacobi",
    "jacobi_norm_squared",
    "jacobi_roots",
    "jacobi_weight",
    "legendre_rodrigues",
    "associated_legendre_jacobi",
]

#: Normalization of the classical orthogonal polynomials: ``"standard"`` (DLMF 18.3) or
#: ``"orthonormal"`` (unit norm with respect to the weight of the family).
PolyNorm = Literal["standard", "orthonormal"]
_POLY_NORMS: tuple[str, ...] = ("standard", "orthonormal")

#: Options of ``expand`` that distribute products but keep powers such as
#: ``(1 - x**2)**(3/2)`` or ``(1 - x**2)**2`` as factors.
_EXPAND_FACTOR = dict(
    deep=True, mul=True, multinomial=False, power_exp=False, power_base=False, log=False
)

#: A real parameter: a number (int, float, ``Fraction``, ``Decimal``, numeric string,
#: sympy number) or a sympy expression (symbolic parameter).
Parameter = SupportsFloat | str


# ---------------------------------------------------------------------------------------
# Validation of the options and parameters.


def check_poly_normalization(normalization: object) -> PolyNorm:
    """Validate the ``normalization`` option of the orthogonal polynomials."""
    if not isinstance(normalization, str) or normalization not in _POLY_NORMS:
        raise ValueError(
            "normalization must be one of "
            f"{', '.join(map(repr, _POLY_NORMS))}, got {normalization!r}"
        )
    return normalization  # type: ignore[return-value]


def as_parameter(value: object, name: str) -> Expr:
    """Convert a real parameter (α, β, λ) to an exact sympy number or expression.

    Floats are converted to the rational number with the same shortest decimal
    representation (``0.1`` becomes ``1/10``, ``0.5`` becomes ``1/2``; sympy ``Float``
    likewise, from its printed digits), so that the
    symbolic polynomial is exact; pass a ``Rational`` (or a string such as ``"1/3"``)
    for values that are not short decimals. Sympy expressions with free symbols are
    kept as they are (symbolic parameters).
    """
    message = f"{name} must be a real number or a sympy expression, got {value!r}"
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(message)
    if isinstance(value, (int, np.integer)):
        return Integer(int(value))
    if isinstance(value, Fraction):
        return Rational(value.numerator, value.denominator)
    if isinstance(value, (float, np.floating)):
        if not math.isfinite(value):
            raise ValueError(f"{name} must be finite, got {value!r}")
        return Rational(repr(float(value)))
    if isinstance(value, decimal.Decimal):
        if not value.is_finite():
            raise ValueError(f"{name} must be finite, got {value!r}")
        return Rational(str(value))
    if isinstance(value, str):
        try:
            return Rational(value.strip())
        except (TypeError, ValueError):
            raise TypeError(message) from None
    if isinstance(value, Basic):
        expr = sympify(value)
        if not isinstance(expr, Expr):
            raise TypeError(message)
        if expr.is_number:
            if expr.is_real is not True or not expr.is_finite:
                raise TypeError(message)
            if isinstance(expr, Float):  # like a Python float: its decimal digits
                return Rational(str(expr))
        elif expr.is_real is False:
            raise TypeError(message)
        return expr
    if isinstance(value, numbers.Real):
        return as_parameter(float(value), name)
    raise TypeError(message)


def float_parameter(value: Expr, name: str) -> float:
    """The float value of a parameter returned by :func:`as_parameter`.

    Raises TypeError for symbolic parameters and ValueError for numbers outside the
    float range.
    """
    if not value.is_number:
        raise TypeError(
            f"{name} must be a number for numeric evaluation (at=...), got {value}"
        )
    try:
        result = float(value)
    except OverflowError:
        result = math.inf
    if not math.isfinite(result):
        raise ValueError(f"{name} is too large for numeric evaluation (at=...)")
    return result


def _check_orthonormal_range(value: Expr, bound: Rational, name: str) -> None:
    """Orthonormalization needs ``value > bound`` (checked when ``value`` is a number)."""
    if value.is_number and not value > bound:
        raise ValueError(
            f"normalization='orthonormal' needs {name} > {bound}, got {name} = {value}"
        )


# ---------------------------------------------------------------------------------------
# Symbolic polynomials.


def _rising(z: Expr, k: int) -> Expr:
    """Pochhammer symbol ``(z)_k = z (z+1) ... (z+k-1)`` (a polynomial in ``z``)."""
    result: Expr = Integer(1)
    for i in range(k):
        result *= z + i
    return result


def _assemble(coefficients: list[Expr], variable: Expr = x) -> Expr:
    """``sum(c_j x^j)``, with the coefficients expanded (polynomials in the parameters)."""
    return Add(*[expand(c) * variable**j for j, c in enumerate(coefficients)])


def _jacobi_coefficients(n: int, alpha: Expr, beta: Expr) -> list[Expr]:
    """Monomial coefficients of ``P_n^(α,β)(x)`` (lowest degree first).

    From the explicit sum (DLMF 18.5.8)
    ``P_n = Σ_l (n+α+β+1)_l (α+l+1)_{n-l} / (l! (n-l)!) ((x-1)/2)^l``, whose coefficients
    are polynomials in α and β, so it is valid for every value of the parameters.
    """
    c = [
        _rising(n + alpha + beta + 1, ell)
        * _rising(alpha + ell + 1, n - ell)
        / (factorial(ell) * factorial(n - ell))
        / Integer(2) ** ell
        for ell in range(n + 1)
    ]
    # ((x - 1))^l = Σ_j binomial(l, j) x^j (-1)^(l-j)
    coefficients: list[Expr] = []
    for j in range(n + 1):
        total: Expr = Integer(0)
        for ell in range(j, n + 1):
            total += c[ell] * math.comb(ell, j) * (-1) ** (ell - j)
        coefficients.append(total)
    return coefficients


def jacobi_exp(n: int, alpha: Expr, beta: Expr) -> Expr:
    """Symbolic ``P_n^(α,β)(x)`` from its explicit expression as a finite sum."""
    return _assemble(_jacobi_coefficients(n, alpha, beta))


def _jacobi_norm_squared(n: int, alpha: Expr, beta: Expr) -> Expr:
    """Exact ``h_n`` of the Jacobi polynomials (DLMF 18.3, table 18.3.1)."""
    if n == 0:
        # The general formula has (2n+α+β+1) Γ(n+α+β+1) = 0 Γ(0) at α+β = -1.
        return (
            Integer(2) ** (alpha + beta + 1)
            * gamma(alpha + 1)
            * gamma(beta + 1)
            / gamma(alpha + beta + 2)
        )
    return (
        Integer(2) ** (alpha + beta + 1)
        / (2 * n + alpha + beta + 1)
        * gamma(n + alpha + 1)
        * gamma(n + beta + 1)
        / (gamma(n + alpha + beta + 1) * factorial(n))
    )


def _scale(polynomial: Expr, factor: Expr) -> Expr:
    """Multiply every term of a polynomial in ``x`` by ``factor`` (no global expand)."""
    return Add(*[factor * term for term in Add.make_args(polynomial)])


# ---------------------------------------------------------------------------------------
# Numeric three-term recurrences with an extended exponent range.

# Rescale the recurrence before a step that could take the accumulated growth past
# 2**_GROWTH, and at least every _MAX_STEPS steps.
_GROWTH = 900.0
_MAX_STEPS = 64

#: Parameters larger than this in magnitude are evaluated with the explicit sum in
#: mpmath: the coefficients of the recurrences grow like their cube.
_HUGE_PARAMETER = 1e100

#: Largest estimated error (relative to the size of the polynomial) accepted from the
#: plain recurrence of the non-classical Jacobi polynomials; above it the explicit sum
#: is evaluated in mpmath (see :func:`needs_explicit_sum`).
_RECURRENCE_TOLERANCE = 1e-10

#: ``coefficients(k) -> (A_k, B_k, C_k, D_k, E_k)`` of the recurrence
#: ``p_k = ((A_k x + B_k) p_{k-1} - C_k p_{k-2}) / D_k`` with ``p_{-1} = 0``, where
#: ``E_k = A_k + B_k - C_k - D_k`` is given in a closed form free of cancellation.
Coefficients = Callable[[int], tuple[float, float, float, float, float]]

#: Exact coefficients of a polynomial: ``Fraction`` for rational parameters, mpmath
#: numbers (at the working precision) otherwise.
ExactCoefficients = Callable[[], list]


def _rescale(
    p: np.ndarray, delta: np.ndarray, exp: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Divide ``p`` and ``delta`` by a common power of 2 (exact) and record it."""
    _, s = np.frexp(np.maximum(np.abs(p), np.abs(delta)))
    return np.ldexp(p, -s), np.ldexp(delta, -s), exp + s


def scaled_recurrence(
    n: int,
    x: np.ndarray,
    p0: tuple[float, int],
    coefficients: Coefficients,
    difference: bool = True,
    first: Callable[[np.ndarray], np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """``p_n(x)`` of a three-term recurrence as ``mantissa * 2**exponent``.

    With ``difference`` (for the classical, orthogonal parameters) the recurrence is
    run on the differences ``δ_k = p_k - p_{k-1}``:
    ``δ_k = ((A_k (x-1) + E_k) p_{k-1} + C_k δ_{k-1}) / D_k`` and
    ``p_k = p_{k-1} + δ_k`` (``δ_0 = p_0``). Near ``x = 1``, where the plain recurrence
    accumulates rounding errors linearly in ``k`` (double characteristic root), this form
    stays accurate (it is the scheme of ``scipy.special.eval_gegenbauer``); use it for
    ``x >= 0`` and the parity of the family for ``x < 0``. Otherwise the plain
    recurrence is used (``δ`` then holds ``p_{k-1}``).

    ``first(x)``, if given, is ``p_1 / p_0`` computed directly in a form free of
    cancellation; the recurrence then starts at ``k = 2`` with ``δ_1 = p_1 - p_0``. (The
    first difference step forms ``p_1 = p_0 + δ_1``, which cancels when ``p_1`` is much
    smaller than ``p_0``, as for small Gegenbauer parameters.)

    The coefficients are divided by ``D_k`` before use, and ``p`` and ``δ`` are jointly
    rescaled by a power of 2 (which keeps their ratio exact) before any step whose
    growth bound could reach the float range, so nothing overflows or underflows in
    between: the result only becomes 0 or inf when it is converted to float at the very
    end.
    """
    shape = x.shape
    p = np.full(shape, p0[0])
    exp = np.full(shape, p0[1], dtype=np.int64)
    with np.errstate(all="ignore"):
        xm1 = x - 1.0
        if difference:
            delta = p.copy()
            dmax = float(np.max(np.abs(xm1), initial=1.0))
        else:
            delta = np.zeros(shape)
            dmax = float(np.max(np.abs(x), initial=1.0))
        start = 1
        if first is not None and n >= 1:
            p1 = p * first(x)
            delta = p1 - p if difference else p
            p = p1
            p, delta, exp = _rescale(p, delta, exp)
            start = 2
        growth, steps = 0.0, 0
        for k in range(start, n + 1):
            a, b, c, d, e = coefficients(k)
            a, b, c, e = a / d, b / d, c / d, e / d
            if difference:
                bound = 1.0 + abs(a) * dmax + abs(e) + abs(c)
            else:
                bound = abs(a) * dmax + abs(b) + abs(c)
            step = math.log2(bound) if bound > 1.0 else 0.0
            if growth + step > _GROWTH or steps >= _MAX_STEPS or not math.isfinite(step):
                p, delta, exp = _rescale(p, delta, exp)
                growth, steps = 0.0, 0
            if difference:
                delta = (a * xm1 + e) * p + c * delta
                p = p + delta
            else:
                p, delta = (a * x + b) * p - c * delta, p
            growth += step
            steps += 1
    return p, exp


def with_parity(
    x: np.ndarray,
    positive: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]],
    negative: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]],
    sign: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate ``positive(x)`` for ``x >= 0`` and ``sign * negative(-x)`` for ``x < 0``."""
    mant = np.empty(x.shape)
    exp = np.empty(x.shape, dtype=np.int64)
    neg = x < 0
    pos = ~neg
    if np.any(pos):
        mant[pos], exp[pos] = positive(x[pos])
    if np.any(neg):
        m, e = negative(-x[neg])
        mant[neg], exp[neg] = sign * m, e
    return mant, exp


def _mp_frexp(value: object) -> tuple[float, int]:
    """``(mantissa, exponent)`` of an mpmath number (any size)."""
    from mpmath import mp

    mant, exp = mp.frexp(value)
    return float(mant), int(exp)


# ---------------------------------------------------------------------------------------
# Exact coefficients and the explicit sums in mpmath.


def as_fraction(value: Expr) -> Fraction | None:
    """``value`` as a ``Fraction`` if it is a sympy rational number, else None."""
    if isinstance(value, Rational):  # Integer included
        return Fraction(int(value.p), int(value.q))
    return None


def to_mpf(value: object) -> Any:
    """An exact number (``Fraction``, sympy number, mpmath number) as an mpmath number at
    the working precision (rationals are divided in mpmath, not rounded to float)."""
    from mpmath import mp

    if isinstance(value, Fraction):
        return mp.mpf(value.numerator) / value.denominator
    if isinstance(value, Basic):
        if isinstance(value, Rational):
            return mp.mpf(int(value.p)) / int(value.q)
        return mp.mpf(str(value.evalf(mp.dps + 10)))
    return mp.mpf(value)


def parameter_values(*values: Expr) -> tuple[list[Any], Any]:
    """The parameters as Fractions (all rational) or mpmath numbers, and the unit."""
    from mpmath import mp

    fractions = [as_fraction(v) for v in values]
    if all(f is not None for f in fractions):
        return fractions, Fraction(1)
    return [to_mpf(v) for v in values], mp.mpf(1)


def _jacobi_t_coefficients(n: int, a: Expr, b: Expr) -> list:
    """Coefficients ``c_l`` of ``P_n^(α,β) = Σ c_l t^l`` with ``t = (x-1)/2``.

    From the explicit sum (DLMF 18.5.8),
    ``c_l = (n+α+β+1)_l (α+l+1)_{n-l} / (l! (n-l)!)``: exact ``Fraction`` for rational
    parameters (exact zeros included), mpmath numbers at the working precision
    otherwise.
    """
    (av, bv), one = parameter_values(a, b)
    suffix = [one] * (n + 1)  # suffix[l] = (α+l+1)_{n-l} = Π_{i=l+1}^{n} (α+i)
    for ell in range(n - 1, -1, -1):
        suffix[ell] = suffix[ell + 1] * (av + ell + 1)
    coefficients = []
    rising = one
    for ell in range(n + 1):
        coefficients.append(
            rising * suffix[ell] / (math.factorial(ell) * math.factorial(n - ell))
        )
        rising = rising * (n + av + bv + 1 + ell)
    return coefficients


def mp_polyval_scaled(
    build: ExactCoefficients, x: np.ndarray, shift: float, scale: float
) -> tuple[np.ndarray, np.ndarray]:
    """``Σ c_j u^j`` with ``u = (x + shift) * scale`` at finite points, in mpmath.

    ``build()`` returns the exact coefficients (lowest degree first) at the working
    precision. Horner's scheme starts with ``30 + 0.6 * degree`` digits (enough for a
    cancellation of ``4^degree``); points where the result is not at least ``10^-22``
    times ``Σ |c_j| |u|^j`` times ``10^dps`` are recomputed with twice the digits, so
    every value is accurate whatever the cancellation (a true zero stops at a cap).
    """
    from mpmath import mp

    flat = x.ravel()
    mant = np.zeros(flat.shape)
    exp = np.zeros(flat.shape, dtype=np.int64)
    pending = list(range(flat.size))
    with _LOCK:
        with locked_workdps(30):
            degree = len(build()) - 1
        dps = 30 + (3 * degree) // 5
        cap = 4 * dps + 200
        while pending:
            with locked_workdps(dps):
                c = [to_mpf(value) for value in build()]
                abs_c = [abs(value) for value in c]
                tol = mp.mpf(10) ** (22 - dps)
                retry = []
                for i in pending:
                    u = (mp.mpf(float(flat[i])) + shift) * scale
                    au = abs(u)
                    result, size = c[-1], abs_c[-1]
                    for j in range(degree - 1, -1, -1):
                        result = result * u + c[j]
                        size = size * au + abs_c[j]
                    if abs(result) >= size * tol or dps >= cap:
                        mant[i], exp[i] = _mp_frexp(result)
                    else:
                        retry.append(i)
            pending = retry
            dps = min(2 * dps, cap)
    return mant.reshape(x.shape), exp.reshape(x.shape)


def rising_sign(z: Expr, n: int) -> int:
    """Sign of ``(z)_n = z (z+1) ... (z+n-1)`` for an exact number ``z``: 1, -1 or 0."""
    f = as_fraction(z)
    if f is not None and f.denominator == 1 and -(n - 1) <= f <= 0:
        return 0
    value = f if f is not None else float(z)  # irrational z: no factor vanishes
    negatives = min(n, max(0, math.ceil(-value)))
    return -1 if negatives % 2 else 1


def limits_at_infinity(
    build: ExactCoefficients, x: np.ndarray, leading: tuple[int, int]
) -> tuple[np.ndarray, np.ndarray]:
    """Values of ``Σ c_j u^j`` at non-finite ``x``, where ``u`` has the sign of ``x``.

    ``leading = (sign, n)`` gives the sign of the coefficient of ``u^n`` (from its
    factors, without building the coefficients). The limit is set by the highest
    nonzero coefficient ``c_d``: ``sign(c_d) sign(x)^d inf``, or the constant ``c_0``
    when ``d = 0``. Only when the leading coefficient vanishes (the degree drops for
    special parameters) are the exact coefficients built. ``nan`` stays ``nan``.
    """

    lead, degree = leading
    constant = (0.5, 1)  # the constant 1 (degree 0)
    if lead == 0:
        with locked_workdps(30):
            coefficients = [to_mpf(value) for value in build()]
            degree = max((j for j, c in enumerate(coefficients) if c != 0), default=-1)
            if degree <= 0:
                constant = _mp_frexp(coefficients[0]) if degree == 0 else (0.0, 0)
            else:
                lead = 1 if coefficients[degree] > 0 else -1
    mant = np.full(x.shape, np.nan)
    exp = np.zeros(x.shape, dtype=np.int64)
    infinite = np.isinf(x)
    if degree <= 0:
        mant[infinite], exp[infinite] = constant
    else:
        mant[infinite] = lead * np.sign(x[infinite]) ** degree * np.inf
    return mant, exp


def evaluate_scaled(
    x: np.ndarray,
    finite: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]],
    build: ExactCoefficients,
    leading: tuple[int, int],
) -> tuple[np.ndarray, np.ndarray]:
    """``finite(x)`` at the finite points and the limits of the polynomial elsewhere
    (see :func:`limits_at_infinity` for ``build`` and ``leading``)."""
    ok = np.isfinite(x)
    if np.all(ok):
        return finite(x)
    mant = np.empty(x.shape)
    exp = np.zeros(x.shape, dtype=np.int64)
    if np.any(ok):
        mant[ok], exp[ok] = finite(x[ok])
    mant[~ok], exp[~ok] = limits_at_infinity(build, x[~ok], leading)
    return mant, exp


# ---------------------------------------------------------------------------------------
# Numeric Jacobi polynomials.


def _jacobi_recurrence(a: Expr, b: Expr) -> Coefficients:
    """Coefficients of the standard recurrence of ``P_k^(α,β)`` (DLMF 18.9.2).

    The integer part of every factor is added last (``(k-1) + α``, not ``k + α - 1``),
    and ``1 + α``, ``1 + β`` are rounded from the exact parameters, so that factors
    that are small, such as ``1 + α`` for α close to -1, keep their relative accuracy.
    """
    a1, b1 = float(a + 1), float(b + 1)
    a, b = float(a), float(b)
    s = a + b

    def coefficients(k: int) -> tuple[float, float, float, float, float]:
        if k == 1:
            return s + 2, a - b, 0.0, 2.0, 2 * a
        return (
            ((2 * k - 1) + s) * ((2 * k) + s) * ((2 * k - 2) + s),
            ((2 * k - 1) + s) * (a - b) * s,
            2 * ((k - 2) + a1) * ((k - 2) + b1) * ((2 * k) + s),
            2 * k * (k + s) * ((2 * k - 2) + s),
            2 * a * (a * ((2 * k - 1) + s) - b),
        )

    return coefficients


def needs_explicit_sum(n: int, a: Expr, b: Expr) -> bool:
    """Whether ``P_n^(α,β)`` must be evaluated with the explicit sum in mpmath.

    The plain recurrence (non-classical parameters, ``α <= -1`` or ``β <= -1``) is
    replaced by the explicit sum when its estimated error relative to the size of the
    polynomial, ``30 eps n F_end F_D``, exceeds :data:`_RECURRENCE_TOLERANCE`, where:

    * ``F_end = n^max(0, -1 - min(α, β) - max(α, β, -1/2))`` is the growth of rounding
      errors near the endpoint of the most negative parameter, where ``P_n`` is the
      minimal solution of the recurrence (at ``x = -1``, ``P_n ~ n^β`` while the other
      solution grows like ``n^(-1-β)``), relative to ``max |P_n| ~ n^max(α, β, -1/2)``
      on ``[-1, 1]``.
    * ``F_D = |α+β-j|^-z`` accounts for the divisor ``2k (k+α+β) (2k+α+β-2)``
      (``k >= 2``), which vanishes when ``α+β`` is an integer ``j <= -2`` (``z`` factors
      for ``k <= n``: at ``k = -j`` and, for even ``j``, at ``k = 1 - j/2``); the
      recurrence breaks down at ``α+β = j`` and loses digits near it.

    The estimate was calibrated against mpmath (it errs on the safe side). The exact
    ``α+β`` is used (a float sum such as ``-2.3 + 0.3`` would miss an integer).
    Parameters larger than :data:`_HUGE_PARAMETER` also use the sum.
    """
    af, bf = float(a), float(b)
    if max(abs(af), abs(bf)) > _HUGE_PARAMETER:
        return True
    if bool(a > -1) and bool(b > -1):
        return False  # classical: difference scheme, α+β > -2
    s = a + b
    j = round(float(s))
    zeros = ([-j] + ([1 - j // 2] if j % 2 == 0 else [])) if j <= -2 else []
    z = sum(1 for k in zeros if 2 <= k <= n)
    log_n = math.log10(max(n, 1))
    log_error = math.log10(30 * 2.2e-16) + log_n
    log_error += max(0.0, -1 - min(af, bf) - max(af, bf, -0.5)) * log_n
    if z:
        distance = abs(float(s - j))
        if distance == 0:
            return True
        log_error -= z * math.log10(distance)
    return log_error > math.log10(_RECURRENCE_TOLERANCE)


def jacobi_orthonormal_coefficients(
    n: int, a: float, b: float
) -> tuple[np.ndarray, np.ndarray]:
    """Recurrence coefficients of the orthonormal Jacobi polynomials (``α, β > -1``).

    Returns ``(diag, off)`` with ``diag[k] = a_k`` (``k = 0..n-1``) and
    ``off[k] = b_k`` (``k = 0..n``, ``b_0 = 0``) such that
    ``x p_k = b_{k+1} p_{k+1} + a_k p_k + b_k p_{k-1}`` (the Jacobi matrix).
    """
    s = a + b
    diag = np.empty(n)
    off = np.zeros(n + 1)
    for k in range(n):
        if k == 0:
            diag[k] = (b - a) / (s + 2)  # the general formula is 0/0 at α+β = 0
        else:
            diag[k] = (b * b - a * a) / ((2 * k + s) * (2 * k + s + 2))
    for k in range(1, n + 1):
        if k == 1:
            # The general formula has the factor (1+α+β)/(1+α+β), 0/0 at α+β = -1.
            off[k] = math.sqrt(4 * (1 + a) * (1 + b) / ((2 + s) ** 2 * (3 + s)))
        else:
            t = 2 * k + s
            off[k] = math.sqrt(4 * k * (k + a) * (k + b) * (k + s) / (t * t * (t * t - 1)))
    return diag, off


def _jacobi_inv_sqrt_h(n: int, a: Expr | float, b: Expr | float) -> tuple[float, int]:
    """``1/sqrt(h_n)`` as ``(mantissa, exponent)``, computed in mpmath (any size)."""
    from mpmath import mp

    with locked_workdps(30):
        av, bv = to_mpf(a), to_mpf(b)
        if n == 0:
            h = (
                mp.power(2, av + bv + 1)
                * mp.gamma(av + 1)
                * mp.gamma(bv + 1)
                / mp.gamma(av + bv + 2)
            )
        else:
            h = mp.exp(
                (av + bv + 1) * mp.log(2)
                - mp.log(2 * n + av + bv + 1)
                + mp.loggamma(n + av + 1)
                + mp.loggamma(n + bv + 1)
                - mp.loggamma(n + av + bv + 1)
                - mp.loggamma(n + 1)
            )
        return _mp_frexp(1 / mp.sqrt(h))


def jacobi_standard_scaled(
    n: int, a: Expr, b: Expr, x: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Standard ``P_n^(α,β)(x)`` (exact numeric parameters) as ``mant * 2**exp``.

    Uses ``P_n^(α,β)(-x) = (-1)^n P_n^(β,α)(x)`` for ``x < 0``, the explicit sum in
    mpmath where the recurrence breaks down (:func:`needs_explicit_sum`), and the
    limits ``±inf`` (or the constant) at ``x = ±inf``.
    """

    def build() -> list:
        return _jacobi_t_coefficients(n, a, b)

    # Leading coefficient (n+α+β+1)_n / n! in powers of t = (x-1)/2.
    leading = (rising_sign(n + a + b + 1, n), n)
    if needs_explicit_sum(n, a, b):
        return evaluate_scaled(
            x, lambda pts: mp_polyval_scaled(build, pts, -1.0, 0.5), build, leading
        )

    classical = bool(a > -1) and bool(b > -1)

    def run(p: Expr, q: Expr) -> Callable[[np.ndarray], tuple[np.ndarray, np.ndarray]]:
        p1, s2 = float(p + 1), float(p + q + 2)
        coefficients = _jacobi_recurrence(p, q)

        def first(t: np.ndarray) -> np.ndarray:
            # P_1 = (α+1) + (α+β+2)(x-1)/2, accurate also for α near -1 at x = 1.
            return p1 + s2 * (t - 1) / 2

        return lambda points: scaled_recurrence(
            n, points, (0.5, 1), coefficients, classical, first
        )

    def finite(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return with_parity(points, run(a, b), run(b, a), (-1) ** n)

    return evaluate_scaled(x, finite, build, leading)


def jacobi_orthonormal_scaled(
    n: int, a: Expr, b: Expr, x: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Orthonormal ``P_n^(α,β)(x) / sqrt(h_n)`` (``α, β > -1``) as ``mant * 2**exp``."""
    mant, exp = jacobi_standard_scaled(n, a, b, x)
    f_mant, f_exp = _jacobi_inv_sqrt_h(n, a, b)
    return mant * f_mant, exp + f_exp


def to_float(mant: np.ndarray, exp: np.ndarray) -> np.ndarray:
    """Apply the binary exponent (0 or inf only when the true value is out of range)."""
    return _numeric._to_float(mant, exp)


# ---------------------------------------------------------------------------------------
# Public functions.


@overload
def jacobi(
    n: SupportsIndex,
    alpha: Parameter,
    beta: Parameter,
    /,
    *,
    at: None = ...,
    polar: bool = ...,
    normalization: PolyNorm = ...,
) -> Expr: ...
@overload
def jacobi(
    n: SupportsIndex,
    alpha: Parameter,
    beta: Parameter,
    /,
    *,
    at: float,
    polar: bool = ...,
    normalization: PolyNorm = ...,
) -> float: ...
@overload
def jacobi(
    n: SupportsIndex,
    alpha: Parameter,
    beta: Parameter,
    /,
    *,
    at: ArrayLike,
    polar: bool = ...,
    normalization: PolyNorm = ...,
) -> float | NDArray[np.float64]: ...
def jacobi(
    n: SupportsIndex,
    alpha: Parameter,
    beta: Parameter,
    /,
    *,
    at: ArrayLike | None = None,
    polar: bool = False,
    normalization: PolyNorm = "standard",
) -> Expr | float | NDArray[np.float64]:
    """
    Jacobi polynomial ``P_n^(α,β)(x)``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        alpha, beta: Positional-only. The parameters α and β: numbers (exact for
            ints, ``Rational``, ``Fraction`` and strings such as ``"1/3"``; a float is
            read as its shortest decimal representation, ``0.1`` is ``1/10``) or sympy
            expressions (symbolic parameters, only without ``at``).
        at (float, array-like, None): Keyword-only. The point(s) where the polynomial
            is evaluated (θ in radians if ``polar``). If None (default) the symbolic
            expression is returned.
        polar (bool): Keyword-only. If True, use ``x = cos θ``: the expression is in
            ``θ`` and ``at`` holds angles.
        normalization (str): Keyword-only. ``"standard"`` (default, DLMF 18.3:
            ``P_n^(α,β)(1) = binomial(n+α, n)``) or ``"orthonormal"``
            (``P_n^(α,β) / sqrt(h_n)``, unit norm with respect to the weight
            ``(1-x)^α (1+x)^β`` on ``[-1, 1]``; needs ``α, β > -1``).

    Returns:
        A sympy expression in ``x`` (or ``θ``) if ``at`` is None, a ``float`` if ``at``
        is a number, or a float ``numpy.ndarray`` with the shape of ``at``.

    The symbolic polynomial comes from the explicit sum (DLMF 18.5.8), valid for every α
    and β. Numeric values come from the three-term recurrence (DLMF 18.9.2) in floating
    point with an extended exponent range, so they only overflow when the true value
    does. For ``α, β > -1`` it runs on the differences ``P_k - P_{k-1}`` (with
    ``P_n^(α,β)(-x) = (-1)^n P_n^(β,α)(x)`` for ``x < 0``), which keeps it accurate
    also near ``x = ±1`` and for large degrees. Otherwise the plain recurrence is used
    when its estimated error is below ``1e-10`` times the largest values of the
    polynomial in ``[-1, 1]``. It is not when a parameter is very negative (near that
    endpoint ``P_n`` is the minimal solution of the recurrence and rounding errors grow
    like a power of ``n``) or when ``α+β`` is close to an integer ``<= -2`` (where the
    recurrence breaks down; decided from the exact parameters), nor for parameters
    larger than ``1e100``: then the explicit sum is evaluated instead, in mpmath with
    exact coefficients and as many digits as its cancellation needs (accurate, but slow
    for large arrays and degrees). At ``x = ±inf`` the result is the limit of the
    polynomial. The orthonormal values are the standard ones times ``1/sqrt(h_n)``,
    computed in mpmath.

    ``P_n^(0,0)`` is the Legendre polynomial ``P_n``, and the Gegenbauer polynomials
    are ``C_n^λ = (2λ)_n / (λ+1/2)_n P_n^(λ-1/2, λ-1/2)``.

    Examples:
        >>> jacobi(1, 1, 0)
        3*x/2 + 1/2
        >>> jacobi(2, 0, 0)
        3*x**2/2 - 1/2
        >>> jacobi(3, "3/2", "1/2")
        7*x**3 + 21*x**2/8 - 21*x/8 - 7/16
        >>> jacobi(3, 1.5, 0.5, at=0.3)
        -0.79975
        >>> jacobi(0, 0, 0, normalization="orthonormal")
        sqrt(2)/2
        >>> jacobi(1, 1, 0, polar=True)
        3*cos(θ)/2 + 1/2
        >>> from sympy import Symbol
        >>> jacobi(1, Symbol("a"), Symbol("b"))
        a/2 - b/2 + x*(a/2 + b/2 + 1)
    """
    n = as_degree(n)
    a = as_parameter(alpha, "alpha")
    b = as_parameter(beta, "beta")
    polar = check_polar(polar)
    normalization = check_poly_normalization(normalization)
    orthonormal = normalization == "orthonormal"
    if orthonormal:
        _check_orthonormal_range(a, Integer(-1), "alpha")
        _check_orthonormal_range(b, Integer(-1), "beta")
    if at is None:
        pol = jacobi_exp(n, a, b)
        if orthonormal:
            pol = _scale(pol, 1 / sqrt(_jacobi_norm_squared(n, a, b)))
        return pol.subs(x, cos(th)) if polar else pol
    float_parameter(a, "alpha")
    float_parameter(b, "beta")
    points, is_scalar = as_points(at, "at")
    xv = np.asarray(points, dtype=float)
    if polar:
        xv = np.cos(xv)
    if orthonormal:
        values = to_float(*jacobi_orthonormal_scaled(n, a, b, xv))
    else:
        values = to_float(*jacobi_standard_scaled(n, a, b, xv))
    return float(values) if is_scalar else values


@overload
def jacobi_weight(alpha: Parameter, beta: Parameter, /, *, at: None = ...) -> Expr: ...
@overload
def jacobi_weight(alpha: Parameter, beta: Parameter, /, *, at: float) -> float: ...
@overload
def jacobi_weight(
    alpha: Parameter, beta: Parameter, /, *, at: ArrayLike
) -> float | NDArray[np.float64]: ...
def jacobi_weight(
    alpha: Parameter, beta: Parameter, /, *, at: ArrayLike | None = None
) -> Expr | float | NDArray[np.float64]:
    """
    Weight ``(1-x)^α (1+x)^β`` of the Jacobi polynomials on ``[-1, 1]``.

    Args:
        alpha, beta: Positional-only. The parameters (as in :func:`jacobi`).
        at (float, array-like, None): Keyword-only. The point(s) in ``[-1, 1]`` where
            the weight is evaluated. If None (default) the symbolic expression is
            returned.

    Examples:
        >>> jacobi_weight(1, 0)
        1 - x
        >>> jacobi_weight("1/2", "1/2")
        sqrt(1 - x)*sqrt(x + 1)
        >>> jacobi_weight(1, 2, at=0.5)
        1.125
    """
    a = as_parameter(alpha, "alpha")
    b = as_parameter(beta, "beta")
    if at is None:
        return (1 - x) ** a * (1 + x) ** b
    af, bf = float_parameter(a, "alpha"), float_parameter(b, "beta")
    points, is_scalar = as_points(at, "at")
    xv = np.asarray(points, dtype=float)
    if np.any(np.abs(xv) > 1):
        raise ValueError("the points in at must lie in [-1, 1]")
    with np.errstate(divide="ignore"):
        values = np.power(1 - xv, af) * np.power(1 + xv, bf)
    return float(values) if is_scalar else values


def jacobi_norm_squared(n: SupportsIndex, alpha: Parameter, beta: Parameter, /) -> Expr:
    """
    Squared norm ``h_n = ∫_{-1}^{1} (1-x)^α (1+x)^β P_n^(α,β)(x)^2 dx`` (exact).

    Valid for ``α, β > -1`` (checked when the parameters are numbers).

    Examples:
        >>> jacobi_norm_squared(2, 0, 0)
        2/5
        >>> jacobi_norm_squared(0, "-1/2", "-1/2")
        pi
    """
    n = as_degree(n)
    a = as_parameter(alpha, "alpha")
    b = as_parameter(beta, "beta")
    _check_orthonormal_range(a, Integer(-1), "alpha")
    _check_orthonormal_range(b, Integer(-1), "beta")
    return _jacobi_norm_squared(n, a, b)


def jacobi_roots(
    n: SupportsIndex, alpha: Parameter, beta: Parameter, /
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """
    Gauss-Jacobi quadrature: the ``n`` zeros of ``P_n^(α,β)`` and their weights.

    ``Σ w_i f(x_i)`` approximates ``∫_{-1}^{1} (1-x)^α (1+x)^β f(x) dx`` and is exact
    for polynomials of degree ``<= 2n-1``. The nodes are the eigenvalues of the
    symmetric Jacobi matrix (Golub-Welsch); the weights are ``1 / Σ_k p_k(x_i)^2``
    with the orthonormal polynomials ``p_k`` (Christoffel numbers). Needs
    ``α, β > -1`` and ``n >= 1``.

    Returns:
        ``(nodes, weights)``: two float arrays of length ``n``, nodes increasing.

    Examples:
        >>> nodes, weights = jacobi_roots(2, 0, 0)
        >>> nodes
        array([-0.57735027,  0.57735027])
        >>> weights
        array([1., 1.])
    """
    n = as_int(n, "n")
    if n < 1:
        raise ValueError(f"n must be greater than or equal to 1, got {n}")
    a = as_parameter(alpha, "alpha")
    b = as_parameter(beta, "beta")
    _check_orthonormal_range(a, Integer(-1), "alpha")
    _check_orthonormal_range(b, Integer(-1), "beta")
    af, bf = float_parameter(a, "alpha"), float_parameter(b, "beta")
    return gauss_jacobi(n, af, bf)


def _orthonormal_sweep(
    nodes: np.ndarray, diag: np.ndarray, off: np.ndarray, n: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``(Σ_{k<n} q_k^2, q_n, q_n')`` at ``nodes``, with ``q_k = sqrt(h_0) p_k``."""
    q_prev, q_curr = np.zeros_like(nodes), np.ones_like(nodes)
    d_prev, d_curr = np.zeros_like(nodes), np.zeros_like(nodes)
    total = np.ones_like(nodes)
    with np.errstate(all="ignore"):
        for k in range(1, n + 1):
            shift = nodes - diag[k - 1]
            q_prev, q_curr = q_curr, (shift * q_curr - off[k - 1] * q_prev) / off[k]
            d_prev, d_curr = (
                d_curr,
                (shift * d_curr + q_prev - off[k - 1] * d_prev) / off[k],
            )
            if k < n:
                total += q_curr * q_curr
    return total, q_curr, d_curr


def gauss_jacobi(
    n: int, a: float, b: float
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Golub-Welsch nodes and Christoffel weights for floats ``α, β > -1``.

    The eigenvalues of the Jacobi matrix are refined with one Newton step on ``p_n``,
    and the weights are the Christoffel numbers ``1 / Σ_{k<n} p_k(x_i)^2``.
    """
    diag, off = jacobi_orthonormal_coefficients(n, a, b)
    matrix = np.diag(diag) + np.diag(off[1:n], 1) + np.diag(off[1:n], -1)
    nodes = np.linalg.eigvalsh(matrix)
    _, q_n, dq_n = _orthonormal_sweep(nodes, diag, off, n)
    with np.errstate(all="ignore"):
        step = q_n / dq_n
    nodes = np.where(np.isfinite(step), nodes - step, nodes)
    total, _, _ = _orthonormal_sweep(nodes, diag, off, n)
    mant, exp = _jacobi_inv_sqrt_h(0, a, b)
    h0 = math.ldexp(1.0 / (mant * mant), -2 * exp)
    return nodes, h0 / total


def legendre_rodrigues(n: SupportsIndex, /, *, polar: bool = False) -> Expr:
    """
    Legendre polynomial ``P_n`` from Rodrigues' formula.

    ``P_n(x) = 1/(2^n n!) d^n/dx^n (x^2 - 1)^n``. A didactic variant of
    :func:`~polyharmonics.legendre`: it returns exactly the same expression.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        polar (bool): Keyword-only. If True, use ``x = cos θ``.

    Examples:
        >>> legendre_rodrigues(3)
        5*x**3/2 - 3*x/2
        >>> legendre_rodrigues(1, polar=True)
        cos(θ)
    """
    n = as_degree(n)
    polar = check_polar(polar)
    # The n-th derivative on the polynomial representation: the same expression as
    # sympy.diff of the expanded power, much faster for large n.
    derivative = Poly((x**2 - 1) ** n, x).diff((x, n)).as_expr()
    pol = expand(derivative / (2**n * factorial(n)))
    return pol.subs(x, cos(th)) if polar else pol


@overload
def associated_legendre_jacobi(
    n: SupportsIndex, m: SupportsIndex, /, *, at: None = ..., polar: bool = ...
) -> Expr: ...
@overload
def associated_legendre_jacobi(
    n: SupportsIndex, m: SupportsIndex, /, *, at: float, polar: bool = ...
) -> float: ...
@overload
def associated_legendre_jacobi(
    n: SupportsIndex, m: SupportsIndex, /, *, at: ArrayLike, polar: bool = ...
) -> float | NDArray[np.float64]: ...
def associated_legendre_jacobi(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    at: ArrayLike | None = None,
    polar: bool = False,
) -> Expr | float | NDArray[np.float64]:
    """
    Associated Legendre function ``P_n^m`` through a Jacobi polynomial.

    For ``0 <= m <= n``,
    ``P_n^m(x) = (n+m)!/(2^m n!) (1-x^2)^(m/2) P_{n-m}^(m,m)(x)``, *without* the
    Condon-Shortley phase, so it agrees with
    :func:`~polyharmonics.associated_legendre` (default options); negative orders use
    ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m`` and ``P_n^m = 0`` for ``|m| > n``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, an integer.
        at (float, array-like, None): Keyword-only. The point(s) where the function is
            evaluated (``x`` in ``[-1, 1]`` when ``m != 0``, or θ in radians if
            ``polar``). If None (default) the symbolic expression is returned.
        polar (bool): Keyword-only. If True, use ``x = cos θ`` and
            ``sqrt(1-x^2) = sin θ`` (with its sign).

    Returns:
        A sympy expression in ``x`` (or ``θ``) if ``at`` is None, a ``float`` if
        ``at`` is a number, or a float ``numpy.ndarray`` with the shape of ``at``.

    Examples:
        >>> associated_legendre_jacobi(2, 1)
        3*x*sqrt(1 - x**2)
        >>> associated_legendre_jacobi(2, -1)
        -x*sqrt(1 - x**2)/2
        >>> associated_legendre_jacobi(3, 2, at=0.5)
        5.625
        >>> associated_legendre_jacobi(1, 1, polar=True)
        sin(θ)
    """
    n = as_degree(n)
    m = as_int(m, "m")
    polar = check_polar(polar)
    a = abs(m)
    # Constant of the identity as an exact fraction: (n+a)!/(2^a n!) for m >= 0, and
    # (-1)^a (n-a)!/(2^a n!) for m < 0.
    if m >= 0:
        num, den = math.perm(n + a, a), 2**a
    elif a <= n:
        num, den = (-1) ** a, 2**a * math.perm(n, a)
    else:
        num, den = 0, 1
    if at is None:
        if a > n:
            return Integer(0)
        q = expand(Rational(num, den) * jacobi_exp(n - a, Integer(a), Integer(a)))
        # The same forms as associated_legendre: sin(θ)^a Q(cos θ) in polar
        # coordinates; in x, (1-x^2)^(a/2) kept as a factor of every term of Q when
        # a >= 2 and n/a < 8 (its recursion in n), the full expansion otherwise.
        if polar:
            return sin(th) ** a * q.subs(x, cos(th))
        if a >= 2 and n < 8 * a:
            return expand((1 - x**2) ** Rational(a, 2) * q, **_EXPAND_FACTOR)
        return expand((1 - x**2) ** Rational(a, 2) * q)
    points, is_scalar = as_points(at, "at")
    points = np.asarray(points, dtype=float)
    if polar:
        xv, sv = np.cos(points), np.sin(points)
    else:
        if a != 0 and np.any(np.abs(points) > 1):
            raise ValueError(
                "the points in at must lie in [-1, 1] when m != 0 "
                "(use polar=True to pass angles)"
            )
        xv = points
        sv = _numeric.sin_from_cos(points)
    if a > n:
        values = np.zeros(points.shape)
    else:
        mant, exp = jacobi_standard_scaled(n - a, Integer(a), Integer(a), xv)
        s_mant, s_exp = np.frexp(sv)
        for _ in range(a):
            mant, e = np.frexp(mant * s_mant)
            exp = exp + e + s_exp
        c_mant, c_exp = _fraction_frexp(num, den)
        values = to_float(mant * c_mant, exp + c_exp)
    return float(values) if is_scalar else values


def _fraction_frexp(num: int, den: int) -> tuple[float, int]:
    """``num/den`` (exact integers of any size) as a correctly rounded ``(mant, exp)``."""
    shift = num.bit_length() - den.bit_length() if num else 0
    if shift >= 0:
        value = Fraction(num, den << shift)
    else:
        value = Fraction(num << -shift, den)
    mant, exp = math.frexp(float(value))
    return mant, exp + shift
