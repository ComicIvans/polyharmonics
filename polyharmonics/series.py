"""Legendre, associated Legendre and Laplace series of a given function.

Legendre series
    A function ``f`` on ``[-1, 1]`` (or on any interval ``[a, b]``, mapped affinely onto
    ``[-1, 1]``) is expanded as ``f = Σ a_n P_n`` with

        ``a_n = (2n+1)/2 ∫_{-1}^{1} f P_n dx``.

    :func:`legendre_series` returns the truncated series ``Σ_{n<=N} a_n P_n`` as a
    :class:`LegendreSeries`: its exact coefficients (sympy) or floating-point ones
    (Gauss-Legendre quadrature), its value (Clenshaw's algorithm), the partial sums, the
    sympy expression, the L² error of every partial sum (Parseval's identity) and the
    data of a convergence plot.

Associated Legendre series
    For a fixed order ``m``, :func:`associated_legendre_series` expands ``f`` in the
    functions ``P_n^m`` (``n >= |m|``) of this package (without the Condon-Shortley
    phase), which are orthogonal on ``[-1, 1]`` with
    ``∫ (P_n^m)² dx = 2/(2n+1) (n+m)!/(n-m)!`` for either sign of ``m``, so

        ``a_n = (2n+1)/2 (n-m)!/(n+m)! ∫_{-1}^{1} f P_n^m dx``.

Laplace series
    :func:`laplace_series` expands ``f(θ, φ)`` on the unit sphere in the orthonormal
    spherical harmonics of this package, ``f = Σ f_nm Y_n^m`` with
    ``f_nm = ∫ f conj(Y_n^m) dΩ`` (or in the real harmonics ``S_n^m`` with
    ``real=True``), and returns a :class:`LaplaceSeries`.

Exact integration
    ``method="exact"`` integrates with sympy, using closed forms whenever it can (they
    are instantaneous at any degree): the function is split at the breakpoints of
    ``Abs``, ``sign``, ``Heaviside``, ``Max``, ``Min`` and ``Piecewise`` (with
    polynomial conditions), and every piece is integrated in closed form if it is a sum
    of terms ``q(x)`` (polynomial), ``q(x) e^{αx+β}`` (``sin``, ``cos``, ``sinh`` and
    ``cosh`` of linear arguments included, with any symbolic α), ``q(x) (c + d x)^s``
    or ``q(x) (1 - x²)^s``. Breakpoints may be irrational (``Heaviside(x - pi/4)``).
    Other terms go to :func:`sympy.integrate`, which may be slow (minutes) or fail: a
    ``ValueError`` then suggests ``method="quadrature"``.

    ``timeout=seconds`` limits the time given to :func:`sympy.integrate` (the closed
    forms are always tried first, in the calling process): the slow integration then
    runs in a separate process, which is stopped when the time runs out. Starting that
    process (which imports sympy and polyharmonics again) takes a few seconds, which
    do not count towards the limit. The process is started with multiprocessing's
    ``spawn`` method, which imports the caller's main module again: a script that uses
    ``timeout=`` must protect its main code with ``if __name__ == "__main__":``
    (otherwise its top-level code runs again in the child process).
    ``method="auto"`` is exact integration with the quadrature as a backup: when sympy
    cannot integrate ``f`` (or runs out of time), the series is computed by quadrature
    instead, with a :class:`UserWarning`.

    On the sphere the integral in φ is a Fourier coefficient: a trigonometric
    polynomial in φ (``cos φ``, ``sin 2φ``, ``e^{3iφ}``...) is read off directly, and
    the integral in θ becomes an associated Legendre integral in ``x = cos θ``.
    Conditions on θ (``Heaviside(th - pi/3)``, a polar cap) become conditions on
    ``x`` (``x < 1/2``).

Precision
    Exact coefficients are turned into floats with 40 correct significant digits,
    raising the working precision as needed (closed forms such as those of ``e^x``
    cancel catastrophically at high degree). The L² errors of an exact series come
    from Parseval's identity: the last one, ``||f||² - Σ_{k<=N} |a_k|² ||P_k||²``, is
    evaluated with as many digits as its cancellation needs, and the others add the
    (positive) terms of degree ``n < k <= N`` to it. When ``||f||²`` has no closed
    form it is integrated numerically (:func:`mpmath.quad`, 40 digits, refined up to
    120 on the interval; 20 digits on the sphere if ``f`` is not a trigonometric
    polynomial in φ): errors below that resolution are reported as 0. For large
    orders ``|m|`` the series is evaluated from its coefficients in the orthonormal
    basis (computed exactly), so ``a_n`` outside the float range do not matter.

Quadrature
    ``method="quadrature"`` takes a sympy expression or any vectorized callable. The
    Legendre coefficients use :func:`~polyharmonics.quadrature.gauss_legendre`
    (optionally composite, split at ``breakpoints``: a function with a kink or a jump
    at a known point is then integrated exactly if it is piecewise polynomial). The
    Laplace coefficients use a Gauss-Legendre grid in ``cos θ`` times equispaced
    azimuths, exact for band-limited functions. The L² errors of a quadrature series
    are computed on the quadrature nodes (a discrete norm): they are accurate when the
    rule integrates ``|f|²`` accurately.

Classic expansions (see the examples of the functions):

* ``|x| = 1/2 + 5/8 P_2 - 3/16 P_4 + ...``, with
  ``a_{2k} = (-1)^{k+1} (4k+1) (2k-2)! / (2^{2k} (k-1)! (k+1)!)``.
* ``sign(x) = 3/2 P_1 - 7/8 P_3 + ...``, with
  ``a_{2k+1} = (-1)^k (4k+3) (2k)! / (2^{2k+1} k! (k+1)!)``.
* The generating function ``1/sqrt(1 - 2xt + t²) = Σ t^n P_n(x)``.
* ``e^x``, with ``a_n = (2n+1) sqrt(π/2) I_{n+1/2}(1)``.
* The plane wave (Rayleigh) ``e^{i kr cos θ} = Σ i^n (2n+1) j_n(kr) P_n(cos θ)``.

References: Arfken, Weber & Harris, *Mathematical Methods for Physicists* (7th ed.),
§15.1-15.5; Boyd, *Chebyshev and Fourier Spectral Methods* (2nd ed.), ch. 2; DLMF
18.18 and 10.60.7.
"""

from __future__ import annotations

import math
import numbers
import queue as _queue
import warnings
from functools import lru_cache
from typing import Any, Callable, Iterator, Literal, NamedTuple, Sequence, cast, overload

import numpy as np
import sympy
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Abs,
    Add,
    Basic,
    Dummy,
    Expr,
    Float,
    Heaviside,
    I,
    Integer,
    Integral,
    Max,
    Min,
    Mul,
    Piecewise,
    Poly,
    Pow,
    Symbol,
    acos,
    conjugate,
    cos,
    cosh,
    exp,
    expand,
    expand_trig,
    gamma,
    lambdify,
    log,
    pi,
    sign,
    sin,
    sinh,
    sympify,
)

from ._mp import locked_workdps
from ._validation import as_int, as_points
from .conventions import (
    _check_flag,
    harmonic_normalization,
    legendre_normalization,
    log_legendre_normalization,
)
from .legendre_polynomials import legendre
from .quadrature import gauss_legendre
from .symbols import phi as PHI
from .symbols import th as TH
from .symbols import x as X

__all__ = [
    "SeriesMethod",
    "SeriesConvergence",
    "LegendreSeries",
    "LaplaceSeries",
    "legendre_series",
    "associated_legendre_series",
    "laplace_series",
]

#: Methods of the series functions.
SeriesMethod = Literal["exact", "quadrature", "auto"]
_METHODS = ("exact", "quadrature", "auto")
#: Integration variable of the exact kernels (``x`` mapped onto ``[-1, 1]``).
_T = Dummy("t", real=True)
#: Correct significant digits of the floats obtained from exact values (closed forms
#: such as those of ``e^x`` cancel catastrophically when evaluated term by term).
_DPS = 40
#: Largest working precision (digits) of :func:`_evalf` and of the Parseval sums.
_MAX_DPS = 700
#: Largest precision (digits) of a numerically integrated norm on an interval.
_MAX_QUAD_DPS = 120
#: Precision (digits) of a numerically integrated norm on the sphere (2D quadrature).
_SPHERE_QUAD_DPS = 20
_SQRT_2PI = math.sqrt(2.0 * math.pi)


# --- precision --------------------------------------------------------------------------


def _evalf(value: Expr, dps: int = _DPS) -> Expr:
    """``value`` as a sympy (complex) float with ``dps`` correct significant digits.

    The working precision is raised (up to :data:`_MAX_DPS` digits plus a margin)
    until sympy certifies the digits; a value it cannot tell from zero (an exact zero
    that does not simplify) is returned as computed at the highest precision.
    """
    value = sympify(value)
    if value.is_Rational:
        return Float(value, dps)
    maxn = max(100, 2 * dps)
    while True:
        try:
            return sympy.N(value, dps, maxn=maxn, strict=True)
        except sympy.core.evalf.PrecisionExhausted:
            if maxn >= 8 * _MAX_DPS:
                return sympy.N(value, dps, maxn=maxn)
            maxn *= 4


def _to_mp(value: Expr, dps: int) -> Any:
    """``value`` as an :class:`mpmath.mpc` with ``dps`` correct digits (in the current
    mpmath context)."""
    import mpmath

    v = _evalf(value, dps)
    re, im = v.as_real_imag()
    prec = int(dps * 3.33) + 16
    return mpmath.mpc(re._to_mpmath(prec), im._to_mpmath(prec))


def _float_dps(value: Expr) -> float:
    """Digits of a numerically computed value (``inf`` for an exact one)."""
    if isinstance(value, Float):
        import mpmath

        return float(mpmath.libmp.prec_to_dps(value._prec))
    return math.inf


def _parseval_errors(
    norm_at: Callable[[int], Expr], parts: Sequence[Sequence[tuple[Expr, Expr]]]
) -> NDArray[np.float64]:
    """L² errors ``||f - S_n||`` of the partial sums from Parseval's identity.

    Args:
        norm_at: ``dps -> ||f||²`` (exact, or a :class:`~sympy.Float` with ``dps``
            digits if computed numerically).
        parts: ``parts[n]`` lists the pairs ``(w, c)`` with
            ``||S_n - S_{n-1}||² = Σ w |c|²`` (``w > 0`` exact).

    The last error ``||f||² - Σ_all w |c|²`` cancels: it is evaluated with increasing
    precision until it has :data:`_DPS` digits (0 if it is still unresolved at the
    largest precision, or at the resolution of a numeric norm). The others add the
    positive terms of the higher degrees to it, without cancellation.
    """
    import mpmath

    norm2 = sympify(norm_at(_DPS))
    if norm2.free_symbols:
        _to_number(norm2)  # raises the free-parameter error
    flat = [pair for part in parts for pair in part]
    if norm2.is_Rational and all(w.is_Rational and c.is_Rational for w, c in flat):
        remaining = norm2
        out = []
        for part in parts:
            remaining -= sum((w * c * c for w, c in part), Integer(0))
            out.append(math.sqrt(max(float(remaining), 0.0)))
        return np.array(out)

    def total(dps: int) -> Any:
        return mpmath.fsum(w * abs(c) ** 2 for wc in flat for w, c in [_mp_pair(wc, dps)])

    with locked_workdps(_DPS + 10):
        sizes = [
            mpmath.fsum(w * abs(c) ** 2 for wc in part for w, c in [_mp_pair(wc, _DPS)])
            for part in parts
        ]
    norm_dps = _float_dps(norm2)
    dps = _DPS
    while True:
        with locked_workdps(dps + 10):
            norm_value = _to_mp(norm2, dps + 10).real
            last = norm_value - total(dps + 10)
            resolved = min(dps, norm_dps)
            if last > abs(norm_value) * mpmath.mpf(10) ** (-(resolved - 10)):
                break
        if norm_dps < math.inf:  # numeric norm: refine it if possible
            target = int(min(max(2 * norm_dps, dps), _MAX_QUAD_DPS))
            if target <= norm_dps:
                last = mpmath.mpf(0)
                break
            norm2 = sympify(norm_at(target))
            new_dps = _float_dps(norm2)
            if new_dps <= norm_dps:
                last = mpmath.mpf(0)
                break
            norm_dps = new_dps
            dps = max(dps, int(norm_dps))
        else:
            if dps >= _MAX_DPS:
                last = mpmath.mpf(0)
                break
            dps = min(2 * dps, _MAX_DPS)
    with locked_workdps(_DPS + 10):
        squares = [mpmath.mpf(0)] * len(parts)
        squares[-1] = last
        for n in range(len(parts) - 2, -1, -1):
            squares[n] = squares[n + 1] + sizes[n + 1]
        return np.array([float(mpmath.sqrt(v)) for v in squares])


def _mp_pair(pair: tuple[Expr, Expr], dps: int) -> tuple[Any, Any]:
    w, c = pair
    return _to_mp(w, dps).real, _to_mp(c, dps)


# --- exact integration ------------------------------------------------------------------


class _Unsupported(Exception):
    """The closed-form integrator does not handle an expression."""


class _NotIntegrable(ValueError):
    """sympy could not compute a series exactly (``method="auto"`` falls back)."""


def _is_linear(expr: Expr, t: Symbol) -> bool:
    return bool(expr.is_polynomial(t)) and sympy.degree(expr, t) <= 1


def _trig_to_exp(expr: Expr, t: Symbol) -> Expr:
    """Rewrite ``sin``, ``cos``, ``sinh`` and ``cosh`` of linear arguments in ``t`` as
    exponentials."""
    return expr.replace(
        lambda e: (
            isinstance(e, (sin, cos, sinh, cosh)) and e.has(t) and _is_linear(e.args[0], t)
        ),
        lambda e: e.rewrite(exp),
    )


_PIECEWISE_HEADS = (Abs, sign, Heaviside, Max, Min)
_Relational = sympy.core.relational.Relational


def _to_piecewise(expr: Expr, t: Symbol) -> Expr:
    """``expr`` with the ``Abs``, ``sign``, ``Heaviside``, ``Max`` and ``Min`` that
    depend on ``t`` rewritten as ``Piecewise``."""
    return expr.replace(
        lambda e: isinstance(e, _PIECEWISE_HEADS) and e.has(t),
        lambda e: e.rewrite(Piecewise),
    )


def _real_roots_in(d: Expr, t: Symbol, lo: Expr, hi: Expr) -> list[Expr]:
    """The real roots of the polynomial ``d`` (numeric coefficients) in ``(lo, hi)``.

    Roots may be irrational (``pi/4``, ``sqrt(2)/2``). Raises :class:`_Unsupported` if
    they cannot be found or compared with the endpoints.
    """
    try:
        poly = Poly(d, t)
        if poly.degree() == 1:
            c1, c0 = poly.all_coeffs()
            roots = [sympy.simplify(-c0 / c1)]
        else:
            try:
                roots = list(poly.real_roots())
            except (NotImplementedError, sympy.PolynomialError, sympy.DomainError):
                roots = [
                    r
                    for r in sympy.solve(poly.as_expr(), t)
                    if abs(complex(sympy.N(r, 30)).imag) < 1e-25
                ]
                roots = [sympy.re(r) for r in roots]
        return [r for r in roots if bool(r > lo) and bool(r < hi)]
    except (NotImplementedError, TypeError, sympy.PolynomialError, sympy.DomainError):
        raise _Unsupported from None


def _breakpoints(expr: Expr, t: Symbol, lo: Expr, hi: Expr, strict: bool) -> list[Expr]:
    """Sorted breakpoints in ``(lo, hi)`` of the piecewise functions of ``expr`` in ``t``.

    If ``strict``, a condition that is not a polynomial inequality in ``t`` alone raises
    :class:`_Unsupported`; otherwise it is ignored.
    """
    pw = _to_piecewise(expr, t)
    points: list[Expr] = []
    for piece in pw.atoms(Piecewise):
        if not piece.has(t):
            continue
        for _, condition in piece.args:
            for relation in sympify(condition).atoms(_Relational):
                d = relation.lhs - relation.rhs
                if not d.has(t):
                    continue
                if d.free_symbols != {t} or not d.is_polynomial(t):
                    if strict:
                        raise _Unsupported
                    continue
                try:
                    roots = _real_roots_in(d, t, lo, hi)
                except _Unsupported:
                    if strict:
                        raise
                    continue
                for root in roots:
                    if all(abs(sympy.N(root - p, 50)) > 1e-40 for p in points):
                        points.append(root)
    return sorted(points, key=lambda r: sympy.N(r, 50))


def _split_piecewise(
    expr: Expr, t: Symbol, lo: Expr, hi: Expr
) -> list[tuple[Expr, Expr, Expr]]:
    """Split ``[lo, hi]`` at the breakpoints of ``expr`` and resolve its pieces.

    Returns a list of ``(a, b, smooth_expression)``. Raises :class:`_Unsupported` if a
    condition is not a polynomial inequality in ``t`` with numeric coefficients.
    """
    if not expr.has(Piecewise, *_PIECEWISE_HEADS):
        return [(lo, hi, expr)]
    pw = _to_piecewise(expr, t)
    if not any(p.has(t) for p in pw.atoms(Piecewise)):
        return [(lo, hi, expr)]
    edges = [lo, *_breakpoints(pw, t, lo, hi, strict=True), hi]

    def resolve(mid: Expr) -> Callable[[Piecewise], Expr]:
        def pick(p: Piecewise) -> Expr:
            for value, condition in p.args:
                truth = sympify(condition).subs(t, mid)
                if truth is sympy.true:
                    return value
                if truth is not sympy.false:
                    raise _Unsupported
            raise _Unsupported

        return pick

    result = []
    for a, b in zip(edges[:-1], edges[1:], strict=False):
        mid = (a + b) / 2
        smooth = pw.replace(lambda e: isinstance(e, Piecewise) and e.has(t), resolve(mid))
        result.append((a, b, smooth))
    return result


def _poly_moments(q: Expr, t: Symbol, lo: Expr, hi: Expr, K: int) -> list[Expr]:
    out = []
    for k in range(K + 1):
        antiderivative = Poly(q * t**k, t).integrate()
        out.append(antiderivative.eval(hi) - antiderivative.eval(lo))
    return out


def _exp_moments(q: Expr, alpha: Expr, t: Symbol, lo: Expr, hi: Expr, K: int) -> list[Expr]:
    """``∫ q t^k e^{αt}``: ``e^{αt} Σ_j (-1)^j (q t^k)^{(j)} / α^{j+1}``."""
    out = []
    for k in range(K + 1):
        p = Poly(q * t**k, t)
        total_hi: Expr = Integer(0)
        total_lo: Expr = Integer(0)
        sign_j = 1
        j = 0
        while not p.is_zero:
            total_hi += sign_j * p.eval(hi) / alpha ** (j + 1)
            total_lo += sign_j * p.eval(lo) / alpha ** (j + 1)
            p = p.diff(t)
            sign_j = -sign_j
            j += 1
        out.append(exp(alpha * hi) * total_hi - exp(alpha * lo) * total_lo)
    return out


def _linear_power_moments(
    q: Expr, base: Expr, power: Expr, t: Symbol, lo: Expr, hi: Expr, K: int
) -> list[Expr]:
    """``∫ q t^k (c + d t)^s`` by the substitution ``u = c + d t``."""
    d = base.coeff(t, 1)
    c = expand(base - d * t)
    u_lo, u_hi = c + d * lo, c + d * hi
    if not (u_lo.is_nonnegative and u_hi.is_nonnegative):
        raise _Unsupported
    u = Dummy("u", positive=True)
    out = []
    for k in range(K + 1):
        total: Expr = Integer(0)
        poly = Poly(expand((q * t**k).subs(t, (u - c) / d)), u)
        for (j,), coeff in poly.terms():
            e = j + power + 1
            if e == 0:
                if u_lo == 0:
                    raise _Unsupported
                total += coeff * (log(u_hi) - log(u_lo)) / d
            else:
                if (e.is_negative or e.is_zero) and (u_lo == 0 or u_hi == 0):
                    raise _Unsupported
                total += coeff * (u_hi**e - u_lo**e) / (e * d)
        out.append(total)
    return out


def _beta_moments(
    q: Expr, power: Expr, t: Symbol, lo: Expr, hi: Expr, K: int
) -> list[Expr]:
    """``∫ q t^k (1 - t²)^s`` on ``[-1, 1]``, ``[0, 1]`` or ``[-1, 0]`` (Beta function)."""
    if not (power.is_number and power > -1):
        raise _Unsupported
    if (lo, hi) == (-1, 1):
        part = "full"
    elif (lo, hi) == (0, 1):
        part = "upper"
    elif (lo, hi) == (-1, 0):
        part = "lower"
    else:
        raise _Unsupported

    def monomial(j: int) -> Expr:
        half = gamma(Integer(j + 1) / 2) * gamma(power + 1)
        half /= 2 * gamma(Integer(j + 1) / 2 + power + 1)  # ∫_0^1
        if part == "upper":
            return half
        if part == "lower":
            return (-1) ** j * half
        return 2 * half if j % 2 == 0 else Integer(0)

    out = []
    for k in range(K + 1):
        poly = Poly(q * t**k, t)
        out.append(Add(*(coeff * monomial(j) for (j,), coeff in poly.terms())))
    return out


def _fallback_moments(
    term: Expr, t: Symbol, lo: Expr, hi: Expr, K: int, fallback: bool = True
) -> list[Expr]:
    if not fallback:
        raise _Unsupported
    out = []
    for k in range(K + 1):
        value = sympy.integrate(term * t**k, (t, lo, hi), conds="none")
        if value.has(Integral):
            raise _Unsupported
        if value.has(sympy.oo, -sympy.oo, sympy.zoo, sympy.nan):
            raise ValueError("the integral diverges")
        out.append(value)
    return out


def _term_moments(
    term: Expr, t: Symbol, lo: Expr, hi: Expr, K: int, fallback: bool = True
) -> list[Expr]:
    """``∫_lo^hi term t^k dt`` for ``k = 0..K`` (one term of an expanded sum).

    Terms without a closed form go to :func:`sympy.integrate` (slow) if ``fallback``;
    otherwise :class:`_Unsupported` is raised.
    """
    const: Expr = Integer(1)
    poly: Expr = Integer(1)
    exponent: Expr = Integer(0)
    powers: list[Pow] = []
    for factor in Mul.make_args(term):
        if not factor.has(t):
            const *= factor
        elif factor.is_polynomial(t):
            poly *= factor
        elif isinstance(factor, exp) and _is_linear(factor.args[0], t):
            exponent += factor.args[0]
        elif (
            isinstance(factor, Pow)
            and not factor.exp.has(t)
            and factor.base.is_polynomial(t)
        ):
            powers.append(factor)
        else:
            return _fallback_moments(term, t, lo, hi, K, fallback)
    try:
        if exponent.has(t):
            if powers:
                raise _Unsupported
            alpha = exponent.coeff(t, 1)
            beta = expand(exponent - alpha * t)
            values = _exp_moments(poly, alpha, t, lo, hi, K)
            return [const * exp(beta) * v for v in values]
        const *= exp(exponent)
        if not powers:
            return [const * v for v in _poly_moments(poly, t, lo, hi, K)]
        if len(powers) > 1:
            raise _Unsupported
        base, power = powers[0].base, powers[0].exp
        if sympy.degree(base, t) == 1:
            values = _linear_power_moments(poly, base, power, t, lo, hi, K)
        elif expand(base - (1 - t**2)) == 0:
            values = _beta_moments(poly, power, t, lo, hi, K)
        elif expand(base - (t**2 - 1)) == 0 and power.is_integer:
            values = _beta_moments(poly * (-1) ** power, power, t, lo, hi, K)
        else:
            raise _Unsupported
        return [const * v for v in values]
    except _Unsupported:
        return _fallback_moments(term, t, lo, hi, K, fallback)


def _moments(
    expr: Expr, t: Symbol, lo: Expr, hi: Expr, K: int, fallback: bool = True
) -> list[Expr]:
    """``∫_lo^hi expr t^k dt`` for ``k = 0..K``, exactly.

    Raises:
        _Unsupported: If sympy cannot evaluate an integral (or, without ``fallback``,
            if an integral has no closed form handled here).
    """
    expr = sympify(expr)
    if not expr.has(t):
        return [expr * (hi ** (k + 1) - lo ** (k + 1)) / (k + 1) for k in range(K + 1)]
    try:
        pieces = _split_piecewise(expr, t, lo, hi)
    except _Unsupported:
        return _fallback_moments(expr, t, lo, hi, K, fallback)
    total: list[Expr] = [Integer(0)] * (K + 1)
    for a, b, smooth in pieces:
        smooth = expand(_trig_to_exp(smooth, t))
        for term in Add.make_args(smooth):
            values = _term_moments(term, t, a, b, K, fallback)
            total = [s + v for s, v in zip(total, values, strict=False)]
    return total


def _tidy(value: Expr) -> Expr:
    """Expand a coefficient and write ``e^{ia}`` (real ``a``) as ``cos a + i sin a``."""
    value = expand(value)
    if value.has(exp):
        value = value.replace(
            lambda e: isinstance(e, exp) and (e.args[0] / I).is_real is True,
            lambda e: cos(e.args[0] / I) + I * sin(e.args[0] / I),
        )
        value = expand(value)
    return value


def _is_singular(value: Expr) -> bool:
    """Whether a substituted value is undefined (``nan``, ``zoo``, ``±oo``)."""
    value = sympify(value)
    return value is sympy.nan or bool(value.has(sympy.nan, sympy.zoo, sympy.oo, -sympy.oo))


def _rationalize(expr: Expr) -> Expr:
    """Replace the floats of ``expr`` by the rationals they display (``2.5 -> 5/2``).

    Exact integration of an expression with floats would run in 15-digit arithmetic
    and lose the high-degree coefficients to cancellation.
    """
    if expr.has(Float):
        return sympy.nsimplify(expr, rational=True)
    return expr


def _rational_substitution(args: tuple[Any, ...]) -> tuple[Any, ...]:
    """The arguments of ``subs`` with their float values rationalized.

    Substituting a float in a closed form such as ``c cos(k)/k**15`` would evaluate it
    at once in 15-digit arithmetic, losing the high-degree coefficients.
    """

    def value(v: Any) -> Any:
        return _rationalize(sympify(v)) if isinstance(v, (float, Basic)) else v

    def pairs(items: Any) -> Any:
        if isinstance(items, dict):
            return {k: value(v) for k, v in items.items()}
        return [(k, value(v)) for k, v in items]

    if len(args) == 2:
        return (args[0], value(args[1]))
    if len(args) == 1:
        return (pairs(args[0]),)
    return args


def _reason(error: Exception) -> str:
    """The message of a :class:`_NotIntegrable` without its advice."""
    return str(error).split("; use", 1)[0]


def _not_integrable(what: str) -> _NotIntegrable:
    return _NotIntegrable(
        f"sympy could not compute {what} exactly; use method='quadrature' (or give a "
        "simpler expression)"
    )


def _free_parameters(expr: Expr, variables: set[Symbol]) -> None:
    others = expr.free_symbols - variables
    if others:
        raise ValueError(
            "the norm of f has free parameters "
            f"({', '.join(sorted(map(str, others)))}) and no closed form here: "
            "substitute numeric values with .subs() first"
        )


def _interval_norm2(g: Expr, dps: int = _DPS) -> Expr:
    """``∫_{-1}^{1} |g|² dt`` for ``g`` in ``_T``.

    In closed form when the integrator of this module handles ``|g|²`` (never through
    the slow :func:`sympy.integrate`); otherwise a :class:`~sympy.Float` computed with
    :func:`mpmath.quad` at ``dps`` digits, split at the breakpoints of ``g``.

    Raises:
        ValueError: If ``|g|²`` has no closed form and ``g`` has free parameters, or if
            the integral is not finite.
    """
    import mpmath

    square = expand(g * conjugate(g))
    if not square.has(conjugate):
        try:
            value = _moments(square, _T, Integer(-1), Integer(1), 0, fallback=False)[0]
            return _tidy(value)
        except _Unsupported:
            pass
    _free_parameters(g, {_T})
    try:
        pieces = _split_piecewise(g, _T, Integer(-1), Integer(1))
    except _Unsupported:
        pieces = [(Integer(-1), Integer(1), g)]
    with locked_workdps(dps + 5):
        total = mpmath.mpf(0)
        for a, b, smooth in pieces:
            function = lambdify(_T, smooth, modules="mpmath")
            edges = [_to_mp(a, dps + 5).real, _to_mp(b, dps + 5).real]
            total += mpmath.quad(lambda t, g=function: abs(g(t)) ** 2, edges)
        if not mpmath.isfinite(total):
            raise ValueError("the L² norm of f is not finite")
        return Float(total, dps)


def _sphere_norm2(expr: Expr, dps: int = _DPS) -> Expr:
    """``∫ |f|² dΩ``, exactly when possible.

    A trigonometric polynomial in φ is reduced to its Fourier modes,
    ``2π Σ_k ∫_{-1}^{1} |c_k|² dx`` with ``x = cos θ`` (each integral by
    :func:`_interval_norm2`, split at its breakpoints). Otherwise :func:`mpmath.quad`
    in ``(x, φ)`` (:data:`_SPHERE_QUAD_DPS` digits), split at the breakpoints in ``x``
    and in φ that are polynomial conditions.
    """
    import mpmath

    square = expand(expr * conjugate(expr))
    if not square.has(conjugate):
        try:
            return _tidy(_sphere_integral(square, fallback=False))
        except (_Unsupported, ValueError):
            pass
    _free_parameters(expr, {TH, PHI})
    try:
        modes = _laurent_modes(expr)
    except _Unsupported:
        modes = None
    if modes is not None:
        total = Add(*(_interval_norm2(_theta_to_x(c), dps) for c in modes.values()))
        value = _tidy(2 * pi * total)
        return Float(_evalf(value, dps), dps) if value.has(Float) else value
    g = _theta_to_x(expr)
    x_edges = [Integer(-1), *_breakpoints(g, _T, Integer(-1), Integer(1), False), 1]
    p_edges = [Integer(0), *_breakpoints(g, PHI, Integer(0), 2 * pi, False), 2 * pi]
    function = lambdify((_T, PHI), g, modules="mpmath")
    work = _SPHERE_QUAD_DPS
    with locked_workdps(work + 5):
        total = mpmath.quad(
            lambda t, p: abs(function(t, p)) ** 2,
            [_to_mp(e, work + 5).real for e in x_edges],
            [_to_mp(e, work + 5).real for e in p_edges],
        )
        if not mpmath.isfinite(total):
            raise ValueError("the L² norm of f is not finite")
        return Float(total, work)


# --- polynomial factors -----------------------------------------------------------------


@lru_cache(maxsize=4096)
def _assoc_factor(n: int, m: int) -> tuple[Expr, ...]:
    """Coefficients (by increasing power of x) of ``D`` in ``P_n^m = (1-x²)^{|m|/2} D``.

    ``P_n^m = (1-x²)^{m/2} d^m P_n/dx^m`` for ``m >= 0`` (no Condon-Shortley phase) and
    ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``.
    """
    a = abs(m)
    poly = Poly(legendre(n), X).diff((X, a)) if a else Poly(legendre(n), X)
    coeffs = list(reversed(poly.all_coeffs())) if not poly.is_zero else [Integer(0)]
    if m < 0:
        factor = (-1) ** a * sympy.factorial(n - a) / sympy.factorial(n + a)
        coeffs = [factor * c for c in coeffs]
    return tuple(coeffs)


def _project(moments: Sequence[Expr], n: int, m: int) -> Expr:
    """``∫ g P_n^m`` from the moments ``∫ g (1-x²)^{|m|/2} x^k``."""
    coeffs = _assoc_factor(n, m)
    return Add(*(c * moments[k] for k, c in enumerate(coeffs) if c != 0))


# --- numerics ---------------------------------------------------------------------------


def _orthonormal_columns(
    a: int, N: int, t: np.ndarray, s: np.ndarray
) -> Iterator[np.ndarray]:
    """``P̃_n^a(t)`` for ``n = a..N`` (``a >= 0``), orthonormal on ``[-1, 1]``.

    ``P̃_n^a = sqrt((2n+1)/2 (n-a)!/(n+a)!) P_n^a`` (no Condon-Shortley phase), with
    ``s = sqrt(1 - t²)``. The values are kept as mantissa and binary exponent during
    the recurrence, so the seed ``∝ s^a`` does not underflow for large orders.
    """
    s_mant, s_exp = np.frexp(s)
    mant = np.full(t.shape, 1.0 / math.sqrt(2.0))
    exp2 = np.zeros(t.shape, dtype=np.int64)
    for k in range(1, a + 1):
        mant, e = np.frexp(mant * (math.sqrt((2 * k + 1) / (2 * k)) * s_mant))
        exp2 += e + s_exp

    def to_float(values: np.ndarray) -> np.ndarray:
        with np.errstate(all="ignore"):
            return np.ldexp(values, np.clip(exp2, -16384, 16384).astype(np.int32))

    yield to_float(mant)
    if N == a:
        return
    prev, curr = mant, math.sqrt(2 * a + 3) * t * mant
    yield to_float(curr)
    for ell in range(a + 2, N + 1):
        alpha = math.sqrt((4 * ell * ell - 1) / (ell * ell - a * a))
        beta = math.sqrt(((ell - 1) ** 2 - a * a) / (4 * (ell - 1) ** 2 - 1))
        prev, curr = curr, alpha * (t * curr - beta * prev)
        _, e = np.frexp(np.maximum(np.abs(prev), np.abs(curr)))
        e = np.where(np.maximum(np.abs(prev), np.abs(curr)) > 0, e, 0)
        prev, curr = np.ldexp(prev, -e), np.ldexp(curr, -e)
        exp2 = exp2 + e
        yield to_float(curr)


def _to_number(value: Expr) -> complex:
    if isinstance(value, Basic):
        if value.free_symbols:
            raise ValueError(
                "the coefficients have free parameters "
                f"({', '.join(sorted(map(str, value.free_symbols)))}): substitute "
                "numeric values with .subs() first"
            )
        return complex(_evalf(value))
    return complex(value)


def _as_array(values: list[complex]) -> np.ndarray:
    arr = np.array(values, dtype=complex)
    if arr.size and np.all(arr.imag == 0):
        return arr.real.copy()
    return arr


def _check_timeout(timeout: object, method: str) -> float | None:
    if timeout is None:
        return None
    if method == "quadrature":
        raise ValueError("timeout is only used by method='exact' or 'auto'")
    if isinstance(timeout, bool) or not isinstance(timeout, numbers.Real):
        raise TypeError(f"timeout must be a number of seconds or None, got {timeout!r}")
    seconds = float(timeout)
    if not seconds > 0:
        raise ValueError(f"timeout must be positive, got {timeout}")
    return seconds


def _check_method(method: object) -> str:
    if method not in _METHODS:
        raise ValueError(
            f"method must be one of {', '.join(map(repr, _METHODS))}, got {method!r}"
        )
    return str(method)


def _check_nonnegative(value: object, name: str) -> int:
    value = as_int(value, name)
    if value < 0:
        raise ValueError(f"{name} must be greater than or equal to 0, got {value}")
    return value


def _sympify_function(f: object) -> Expr | None:
    """``f`` as a sympy expression, or None for a (non-sympy) callable."""
    if isinstance(f, Basic):
        return f
    if isinstance(f, numbers.Number) and not isinstance(f, bool):
        return sympify(f)
    if callable(f):
        return None
    raise TypeError(f"f must be a sympy expression, a number or a callable, got {f!r}")


def _numeric_values(function: Callable[..., Any], *points: np.ndarray) -> np.ndarray:
    with np.errstate(all="ignore"):
        values = np.asarray(function(*points))
    shape = np.broadcast_shapes(*(p.shape for p in points))
    values = np.broadcast_to(values, shape)
    if values.dtype.kind not in "iufc":
        raise TypeError("f must return real or complex numbers")
    values = values.astype(complex if values.dtype.kind == "c" else float)
    if not np.all(np.isfinite(values)):
        raise ValueError("f is not finite at some quadrature node")
    return values


# --- convergence data -------------------------------------------------------------------


class SeriesConvergence(NamedTuple):
    """Data of a convergence plot of a series.

    Attributes:
        degrees (ndarray): The truncation degrees ``0, 1, ..., N``.
        coefficients (ndarray): The size of the terms of each degree: ``|a_n|``
            (Legendre series, in the norm of ``P_n^m``: ``|a_n| ||P_n^m||``) or
            ``sqrt(Σ_m |f_nm|²)`` (Laplace series).
        l2_errors (ndarray): The L² error of the partial sum of each degree.
    """

    degrees: NDArray[np.int64]
    coefficients: NDArray[np.float64]
    l2_errors: NDArray[np.float64]

    def _tail(self, tail: float, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        if not 0 < tail <= 1:
            raise ValueError(f"tail must be in (0, 1], got {tail}")
        start = int(len(self.degrees) * (1 - tail))
        n = self.degrees[start:].astype(float)
        v = values[start:]
        keep = (n > 0) & (v > 1e-300)
        if np.count_nonzero(keep) < 2:
            raise ValueError("not enough nonzero errors to estimate a rate")
        return n[keep], v[keep]

    def algebraic_order(self, tail: float = 0.5) -> float:
        """Order ``p`` of an algebraic decay ``error ≈ C N^{-p}``.

        Least-squares fit of ``log(error)`` against ``log(N)`` over the last ``tail``
        fraction of the degrees (``N >= 1``, nonzero errors).

        Examples:
            >>> from polyharmonics.symbols import x
            >>> from sympy import Abs
            >>> data = legendre_series(Abs(x), 40).convergence()
            >>> abs(data.algebraic_order() - 1.5) < 0.2  # the L² error decays like N^(-3/2)
            True
        """
        n, v = self._tail(tail, self.l2_errors)
        slope = np.polyfit(np.log(n), np.log(v), 1)[0]
        return float(-slope)

    def geometric_rate(self, tail: float = 0.5) -> float:
        """Ratio ``ρ`` of a geometric decay ``error ≈ C ρ^N`` (least squares)."""
        n, v = self._tail(tail, self.l2_errors)
        slope = np.polyfit(n, np.log(v), 1)[0]
        return float(np.exp(slope))


# --- Legendre series --------------------------------------------------------------------


class LegendreSeries:
    """A truncated (associated) Legendre series ``Σ_{n=|m|}^{N} a_n P_n^m``.

    Returned by :func:`legendre_series` (``m = 0``, the Legendre polynomials, on any
    interval) and :func:`associated_legendre_series`. Calling it evaluates the series.

    Attributes:
        coefficients: The coefficients ``a_0, ..., a_N`` (``a_n = 0`` for ``n < |m|``):
            a tuple of sympy expressions for an exact series, a read-only float (or
            complex) array for a quadrature series.
        m (int): The order (0 for a Legendre series).
        interval (tuple): The interval ``(a, b)`` (``(-1, 1)`` unless mapped).
        variable (Symbol): The variable of :meth:`to_expr`.
        function: The expanded function (sympy expression or callable).
        method (str): ``"exact"`` or ``"quadrature"``.
    """

    def __init__(
        self,
        coefficients: Sequence[Any] | np.ndarray,
        *,
        m: int = 0,
        interval: tuple[Any, Any] = (-1, 1),
        variable: Symbol = X,
        function: Any = None,
        method: str = "exact",
        _samples: tuple[np.ndarray, ...] | None = None,
        _norm2: Any = None,
        _norm_g: Expr | None = None,
        _b: np.ndarray | None = None,
    ) -> None:
        if isinstance(coefficients, np.ndarray):
            coeffs = coefficients.copy()
            coeffs.flags.writeable = False
            self.coefficients: tuple[Expr, ...] | NDArray[Any] = coeffs
        else:
            self.coefficients = tuple(sympify(c) for c in coefficients)
        self.m = int(m)
        self.interval = (sympify(interval[0]), sympify(interval[1]))
        self.variable = variable
        self.function = function
        self.method = method
        self._samples = _samples
        self._norm2 = _norm2
        self._norm_g = _norm_g  # f in t ∈ [-1, 1]; ||f||² is computed on demand
        self._numeric: np.ndarray | None = None
        # coefficients in the orthonormal basis P̃_k^{|m|}, k = |m|..N (O(1) numbers)
        self._b: np.ndarray | None = None
        if _b is not None:
            self._b = np.array(_b)
            self._b.flags.writeable = False

    # -- basic properties

    @property
    def degree(self) -> int:
        """The truncation degree ``N``."""
        return len(self.coefficients) - 1

    @property
    def is_exact(self) -> bool:
        """Whether the coefficients are exact sympy expressions."""
        return isinstance(self.coefficients, tuple)

    def __len__(self) -> int:
        return len(self.coefficients)

    def __repr__(self) -> str:
        kind = "Legendre" if self.m == 0 else f"associated Legendre (m={self.m})"
        a, b = self.interval
        where = "" if (a, b) == (-1, 1) else f" on [{a}, {b}]"
        return f"<{kind} series of degree {self.degree}{where}, {self.method}>"

    def numeric_coefficients(self) -> NDArray[Any]:
        """The coefficients as a float (or complex) array.

        Exact coefficients are evaluated with 40 correct significant digits before
        rounding. The array is read-only. For large orders ``|m|`` the coefficients
        may lie outside the float range (``0`` or ``inf``); the evaluation of the
        series does not use them.
        """
        if self._numeric is None:
            if self.is_exact:
                numeric = _as_array([_to_number(c) for c in self.coefficients])
            else:
                numeric = np.array(self.coefficients)
            numeric.flags.writeable = False
            self._numeric = numeric
        return self._numeric

    def _scale(self) -> float:
        a, b = self.interval
        return float((b - a) / 2)

    def _ortho(self) -> np.ndarray:
        """The coefficients ``b_k`` in the orthonormal basis ``P̃_k^{|m|}``.

        ``b_k = a_k σ / N_k^m`` (``σ = (-1)^m`` for ``m < 0``) with the orthonormal
        factor ``N_k^m``; computed exactly for an exact series, so they stay in the
        float range for any order.
        """
        if self._b is None:
            a = abs(self.m)
            sigma = (-1) ** a if self.m < 0 else 1
            if self.is_exact:
                values = []
                for k in range(a, self.degree + 1):
                    c = cast(Expr, self.coefficients[k])
                    if c == 0:
                        values.append(0j)
                    else:
                        norm = legendre_normalization(k, self.m, "orthonormal")
                        values.append(_to_number(c * sigma / norm))
                b = _as_array(values) if values else np.zeros(0)
            else:
                coeffs = self.numeric_coefficients()
                b = np.zeros(max(self.degree - a + 1, 0), dtype=coeffs.dtype)
                for k in range(a, self.degree + 1):
                    if coeffs[k] != 0:
                        norm = legendre_normalization(k, self.m, "orthonormal", exact=False)
                        b[k - a] = coeffs[k] * sigma / norm
            b.flags.writeable = False
            self._b = b
        return self._b

    def _to_t(self, at: Any) -> tuple[np.ndarray, bool]:
        values, scalar = as_points(at, "at")
        a, b = (float(v) for v in self.interval)
        t = (2.0 * np.asarray(values, dtype=float) - a - b) / (b - a)
        if self.m != 0 and np.any(np.abs(t) > 1):
            raise ValueError("at must lie in [-1, 1] for an associated Legendre series")
        return t, scalar

    def _orthonormal_coefficients(self, n: int) -> np.ndarray:
        """Coefficients ``b_k`` in the basis ``P̃_k^{|m|}`` (``k = |m|..n``)."""
        return self._ortho()[: max(n - abs(self.m) + 1, 0)]

    def _finish(self, values: np.ndarray, scalar: bool) -> Any:
        if scalar:
            value = values.item() if np.ndim(values) == 0 else values.reshape(-1)[0]
            return complex(value) if np.iscomplexobj(values) else float(value)
        return values

    # -- evaluation

    @overload
    def __call__(self, at: float, /, *, polar: bool = ...) -> float | complex: ...
    @overload
    def __call__(self, at: ArrayLike, /, *, polar: bool = ...) -> NDArray[Any]: ...
    def __call__(self, at: Any, /, *, polar: bool = False) -> Any:
        """Evaluate the series at ``at`` (Clenshaw's algorithm for ``m = 0``).

        Args:
            at (float, array-like): Positional-only. The point(s), in the interval of
                the series (or the polar angle θ if ``polar``, for the interval
                ``[-1, 1]``).
            polar (bool): Keyword-only. ``at`` is θ and ``x = cos θ``.

        Returns:
            A float (complex for complex coefficients) or an array.
        """
        if _check_flag(polar, "polar"):
            values, scalar = as_points(at, "at")
            at = np.cos(values)
            if scalar:
                at = float(at)
        t, scalar = self._to_t(at)
        coeffs = self.numeric_coefficients()
        if self.m == 0:
            # Clenshaw for P_{k+1} = (2k+1)/(k+1) x P_k - k/(k+1) P_{k-1}
            dtype = np.result_type(coeffs.dtype, float)
            y1 = np.zeros(t.shape, dtype=dtype)
            y2 = np.zeros(t.shape, dtype=dtype)
            for k in range(self.degree, -1, -1):
                alpha = (2 * k + 1) / (k + 1)
                beta = (k + 1) / (k + 2)
                y1, y2 = coeffs[k] + alpha * t * y1 - beta * y2, y1
            return self._finish(y1, scalar)
        if self.degree < abs(self.m):
            return self._finish(np.zeros(t.shape), scalar)
        total = self._column_sums(t, self.degree)[-1]
        return self._finish(total, scalar)

    def _column_sums(self, t: np.ndarray, n: int) -> list[np.ndarray]:
        """Partial sums ``S_{|m|}, ..., S_n`` at ``t`` (normalized forward recurrence)."""
        a = abs(self.m)
        if n < a:
            return []
        b = self._orthonormal_coefficients(n)
        s = np.sqrt(np.clip(1.0 - t * t, 0.0, None))
        total = np.zeros(t.shape, dtype=np.result_type(b.dtype, float))
        sums = []
        for k, column in zip(
            range(a, n + 1), _orthonormal_columns(a, n, t, s), strict=False
        ):
            if b[k - a] != 0:
                total = total + b[k - a] * column
            sums.append(total)
        return sums

    def partial_sums(self, at: ArrayLike, /, *, polar: bool = False) -> NDArray[Any]:
        """Values of all the partial sums ``S_0, ..., S_N`` at the points.

        Returns:
            An array of shape ``(N + 1, *shape)``; row ``n`` is ``Σ_{k<=n} a_k P_k^m``
            (zero for ``n < |m|``).

        Examples:
            >>> from sympy import Abs
            >>> from polyharmonics.symbols import x
            >>> s = legendre_series(Abs(x), 4)
            >>> s.partial_sums([0.0, 1.0])[[0, 2, 4]].round(5).tolist()
            [[0.5, 0.5], [0.1875, 1.125], [0.11719, 0.9375]]
        """
        if _check_flag(polar, "polar"):
            values, _ = as_points(at, "at")
            at = np.cos(values)
        t, _ = self._to_t(at)
        a = abs(self.m)
        sums = self._column_sums(t, self.degree)
        zero = np.zeros_like(sums[0]) if sums else np.zeros(t.shape)
        return np.stack(([zero] * min(a, self.degree + 1)) + sums)

    def partial_sum(self, n: int) -> LegendreSeries:
        """The series truncated at degree ``n`` (``0 <= n <= N``)."""
        n = _check_nonnegative(n, "n")
        if n > self.degree:
            raise ValueError(f"n must be at most the degree {self.degree}, got {n}")
        coeffs: Any = (
            self.coefficients[: n + 1]
            if self.is_exact
            else np.asarray(self.coefficients)[: n + 1]
        )
        b = None if self._b is None else self._b[: max(n - abs(self.m) + 1, 0)]
        return LegendreSeries(
            coeffs,
            m=self.m,
            interval=self.interval,
            variable=self.variable,
            function=self.function,
            method=self.method,
            _samples=self._samples,
            _norm2=self._norm2,
            _norm_g=self._norm_g,
            _b=b,
        )

    def subs(self, *args: Any, **kwargs: Any) -> LegendreSeries:
        """Substitute values of free parameters (as :meth:`sympy.Basic.subs`).

        Examples:
            >>> from sympy import I, Symbol, exp
            >>> from polyharmonics.symbols import x
            >>> k = Symbol("k", positive=True)
            >>> wave = legendre_series(exp(I * k * x), 3)
            >>> wave.coefficients[0]
            sin(k)/k
            >>> round(abs(wave.subs(k, 2)(0.3) - complex(exp(0.6j))), 3)
            0.013

        Float values are replaced by the rationals they display (``2.5 -> 5/2``), so
        the coefficients stay exact. At a removable singularity of the closed forms
        (``sin(k)/k`` at ``k = 0``) the series is recomputed from the substituted
        function:

            >>> wave.subs(k, 0).coefficients
            (1, 0, 0, 0)
        """
        if not self.is_exact:
            raise TypeError("only exact series have symbolic coefficients")
        args = _rational_substitution(args)
        function = self.function
        if isinstance(function, Basic):
            function = function.subs(*args, **kwargs)
        coefficients = [
            _tidy(cast(Expr, c).subs(*args, **kwargs)) for c in self.coefficients
        ]
        if any(_is_singular(c) for c in coefficients):
            if not isinstance(function, Basic):
                raise ValueError("the substitution makes the coefficients undefined")
            a, b = self.interval
            return _exact_series(
                _rationalize(function), self.m, self.degree, a, b, self.variable, None
            )
        norm2 = self._norm2.subs(*args, **kwargs) if self._norm2 is not None else None
        if norm2 is not None and _is_singular(norm2):
            norm2 = None
        norm_g = self._norm_g.subs(*args, **kwargs) if self._norm_g is not None else None
        return LegendreSeries(
            coefficients,
            m=self.m,
            interval=self.interval,
            variable=self.variable,
            function=function,
            method=self.method,
            _norm2=norm2,
            _norm_g=norm_g,
        )

    def to_expr(self, n: int | None = None, *, polar: bool = False) -> Expr:
        """The partial sum ``Σ_{k<=n} a_k P_k^m`` as a sympy expression.

        Args:
            n (int, None): The truncation degree (default: the degree of the series).
            polar (bool): Keyword-only. Write it in θ with ``x = cos θ`` (interval
                ``[-1, 1]`` only).

        Examples:
            >>> from polyharmonics.symbols import x
            >>> legendre_series(x**3, 3).to_expr().expand()
            x**3
        """
        n = self.degree if n is None else _check_nonnegative(n, "n")
        polar = _check_flag(polar, "polar")
        if n > self.degree:
            raise ValueError(f"n must be at most the degree {self.degree}, got {n}")
        a, b = self.interval
        var = self.variable
        mapped = (2 * var - a - b) / (b - a)
        terms = []
        for k in range(abs(self.m), n + 1):
            c = _as_sympy(self.coefficients[k])
            if c == 0:
                continue
            if self.m == 0:
                basis = legendre(k)
            else:
                basis = Add(
                    *(
                        coeff * X**j
                        for j, coeff in enumerate(_assoc_factor(k, self.m))
                        if coeff != 0
                    )
                )
                if self.m % 2:
                    basis *= sympy.sqrt(1 - X**2) ** abs(self.m)
                else:
                    basis *= (1 - X**2) ** (abs(self.m) // 2)
            terms.append(c * basis.subs(X, mapped))
        result = Add(*terms)
        if polar:
            if (a, b) != (-1, 1):
                raise ValueError("polar=True needs the interval [-1, 1]")
            result = result.subs(var, cos(TH))
        return result

    # -- errors

    def _norm2_at(self, dps: int) -> Expr:
        """``||f||²`` on the interval: exact (cached), or numeric with ``dps`` digits."""
        if self._norm2 is not None and not (
            isinstance(self._norm2, Float) and _float_dps(self._norm2) < dps
        ):
            return cast(Expr, self._norm2)
        if self._norm_g is None:
            raise ValueError("the norm of f is not available")
        a, b = self.interval
        value = _interval_norm2(self._norm_g, dps)
        norm2 = Float(value * (b - a) / 2, dps) if isinstance(value, Float) else None
        if norm2 is None:
            norm2 = _tidy((b - a) / 2 * value)
        self._norm2 = norm2
        return norm2

    def l2_errors(self) -> NDArray[np.float64]:
        """The L² errors ``||f - S_n||`` of the partial sums ``n = 0, ..., N``.

        The norm is ``||g||² = ∫_a^b |g|² dx`` on the interval of the series. Exact
        series use Parseval's identity
        ``||f - S_n||² = ||f||² - Σ_{k<=n} |a_k|² ||P_k^m||²``: ``||f||²`` is computed
        exactly when possible, and the cancellation of the last error is resolved by
        raising the precision (see the module documentation); errors below the
        resolution of a numerically integrated ``||f||²`` are reported as 0.
        Quadrature series compute the residual on the quadrature nodes.

        Examples:
            >>> from sympy import Abs
            >>> from polyharmonics.symbols import x
            >>> errors = legendre_series(Abs(x), 4).l2_errors()
            >>> [round(1 / e**2) for e in errors]  # ||f - S_n||² = 1/6, 1/6, 1/96, ...
            [6, 6, 96, 96, 384]
        """
        scale = self._scale()
        a = abs(self.m)
        if not self.is_exact:
            assert self._samples is not None
            t, w, values, *rest = self._samples
            # sin θ of the nodes when they were placed in θ (exact near the poles)
            s = rest[0] if rest else np.sqrt(np.clip(1.0 - t * t, 0.0, None))
            b = self._orthonormal_coefficients(self.degree)
            residual = values.astype(np.result_type(values.dtype, b.dtype))
            errors = []
            base = float(np.sqrt(scale * np.sum(w * np.abs(residual) ** 2)))
            errors.extend([base] * a)
            for k, column in zip(
                range(a, self.degree + 1),
                _orthonormal_columns(a, self.degree, t, s),
                strict=False,
            ):
                residual = residual - b[k - a] * column
                errors.append(float(np.sqrt(scale * np.sum(w * np.abs(residual) ** 2))))
            return np.array(errors)
        exact_scale = (self.interval[1] - self.interval[0]) / 2
        parts: list[list[tuple[Expr, Expr]]] = []
        for k in range(self.degree + 1):
            c = cast(Expr, self.coefficients[k])
            if k < a or c == 0:
                parts.append([])
                continue
            h = 1 / legendre_normalization(k, self.m, "orthonormal") ** 2
            parts.append([(sympify(exact_scale * h), c)])
        return _parseval_errors(self._norm2_at, parts)

    def l2_error(self, n: int | None = None) -> float:
        """The L² error ``||f - S_n||`` of the partial sum of degree ``n`` (default N)."""
        n = self.degree if n is None else _check_nonnegative(n, "n")
        if n > self.degree:
            raise ValueError(f"n must be at most the degree {self.degree}, got {n}")
        return float(self.l2_errors()[n])

    def max_error(self, n: int | None = None, *, samples: int = 2001) -> float:
        """Maximum of ``|f - S_n|`` on ``samples`` equispaced points of the interval.

        Examples:
            >>> from sympy import exp
            >>> from polyharmonics.symbols import x
            >>> legendre_series(exp(x), 12).max_error() < 1e-12
            True
        """
        n = self.degree if n is None else _check_nonnegative(n, "n")
        samples = as_int(samples, "samples")
        if samples < 2:
            raise ValueError("samples must be at least 2")
        a, b = (float(v) for v in self.interval)
        points = np.linspace(a, b, samples)
        function = _callable(self.function, self.variable)
        values = _numeric_values(function, points)
        approx = self.partial_sum(n)(points)
        return float(np.max(np.abs(values - approx)))

    def convergence(self) -> SeriesConvergence:
        """Data of a convergence plot: degrees, size of the terms and L² errors."""
        a = abs(self.m)
        sizes = np.zeros(self.degree + 1)
        b = np.abs(self._ortho())
        sizes[a : a + b.size] = b * math.sqrt(self._scale())
        return SeriesConvergence(np.arange(self.degree + 1), sizes, self.l2_errors())


def _as_sympy(value: Any) -> Expr:
    """A coefficient as a sympy number (floats become :class:`~sympy.Float`)."""
    if isinstance(value, Basic):
        return value
    z = complex(value)
    return Float(z.real) + I * Float(z.imag) if z.imag else Float(z.real)


def _callable(function: Any, var: Symbol) -> Callable[..., Any]:
    if isinstance(function, Basic):
        others = function.free_symbols - {var}
        if others:
            raise ValueError(
                f"f has free parameters ({', '.join(sorted(map(str, others)))}): give "
                "them numeric values"
            )
        return lambdify(var, function, modules="numpy")
    if callable(function):
        return function
    raise TypeError("the series has no numeric function to compare with")


def _legendre_variable(expr: Expr, var: Symbol | None) -> tuple[Expr, Symbol]:
    """The expansion variable of ``expr`` and ``expr`` written in it.

    An expression in θ (and not in x) is rewritten in ``x = cos θ``.
    """
    if var is not None:
        if not isinstance(var, Symbol):
            raise TypeError(f"var must be a sympy Symbol, got {var!r}")
        return expr, var
    free = expr.free_symbols
    if X in free or not free:
        return expr, X
    if TH in free:
        return _theta_to(expr, X), X
    if len(free) == 1:
        (symbol,) = free
        return expr, symbol
    raise ValueError(
        f"f has several free symbols ({', '.join(sorted(map(str, free)))}) and none "
        "is polyharmonics.symbols.x: pass the variable as var="
    )


def _check_interval(interval: Any) -> tuple[Expr, Expr]:
    try:
        lo, hi = interval
    except (TypeError, ValueError):
        raise TypeError("interval must be a pair (a, b)") from None
    a, b = sympify(lo), sympify(hi)
    if not (a.is_number and b.is_number and a.is_finite and b.is_finite):
        raise ValueError("interval must have finite numeric endpoints")
    if not bool(a < b):
        raise ValueError(f"interval must satisfy a < b, got ({a}, {b})")
    return a, b


def _gauss_panels(edges: Sequence[float], order: int) -> tuple[np.ndarray, np.ndarray]:
    nodes, weights = gauss_legendre(order)
    xs, ws = [], []
    for c, d in zip(edges[:-1], edges[1:], strict=False):
        xs.append((c + d) / 2 + (d - c) / 2 * nodes)
        ws.append((d - c) / 2 * weights)
    return np.concatenate(xs), np.concatenate(ws)


def _theta_panels(
    cuts: Sequence[float], order: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Gauss-Legendre in θ (``x = cos θ``) on ``[-1, 1]``: ``(x, dx weights, sin θ)``.

    ``∫_{-1}^{1} F dx = ∫_0^π F(cos θ) sin θ dθ``: the integrands of the odd orders,
    ``f P_n^m`` with a factor ``sqrt(1 - x²) = sin θ``, and ``|f - S_n|²`` are smooth in
    θ, so the rule converges spectrally for smooth ``f`` (the breakpoints ``cuts`` in
    ``x`` become panels in θ).
    """
    edges = sorted([0.0, *(math.acos(c) for c in cuts), math.pi])
    angles, weights = _gauss_panels(edges, order)
    sines = np.sin(angles)
    return np.cos(angles), weights * sines, sines


def _series(
    f: object,
    m: int,
    N: int,
    method: object,
    interval: object,
    var: Symbol | None,
    quad_order: int | None,
    breakpoints: Sequence[Any],
    timeout: float | None,
) -> LegendreSeries:
    N = _check_nonnegative(N, "N")
    method = _check_method(method)
    timeout = _check_timeout(timeout, method)
    a, b = _check_interval(interval)
    if abs(m) > N:
        raise ValueError(f"|m| must be at most N, got m={m} and N={N}")
    expr = _sympify_function(f)
    variable = X if var is None else var
    if expr is not None:
        expr, variable = _legendre_variable(expr, var)
    if method == "quadrature":
        return _quadrature_series(
            f if expr is None else expr, expr, m, N, a, b, variable, quad_order, breakpoints
        )
    if expr is None:
        raise TypeError(f"method={method!r} needs a sympy expression; use 'quadrature'")
    if method == "exact":
        if breakpoints:
            raise ValueError("breakpoints is only used by method='quadrature' or 'auto'")
        if quad_order is not None:
            raise ValueError("quad_order is only used by method='quadrature' or 'auto'")
        return _exact_series(_rationalize(expr), m, N, a, b, variable, timeout)
    try:  # method == "auto"
        return _exact_series(_rationalize(expr), m, N, a, b, variable, timeout)
    except _NotIntegrable as error:
        cuts = list(breakpoints)
        if not cuts:
            try:
                cuts = [float(p) for p in _breakpoints(expr, variable, a, b, False)]
            except (_Unsupported, TypeError, ValueError):
                cuts = []
        try:
            series = _quadrature_series(expr, expr, m, N, a, b, variable, quad_order, cuts)
        except (TypeError, ValueError):
            raise error from None
        warnings.warn(
            f"{_reason(error)}; the series was computed with method='quadrature'",
            UserWarning,
            stacklevel=3,
        )
        return series


def _legendre_coefficients(
    expr: Expr, m: int, N: int, a: Expr, b: Expr, variable: Symbol, fallback: bool
) -> list[Expr]:
    """Exact coefficients ``a_0..a_N`` (raises :class:`_Unsupported`)."""
    g = expr.subs(variable, (a + b) / 2 + (b - a) / 2 * _T)
    a_abs = abs(m)
    if a_abs % 2:
        integrand = g * sympy.sqrt(1 - _T**2) ** a_abs
    else:
        integrand = g * (1 - _T**2) ** (a_abs // 2)
    moments = _moments(integrand, _T, Integer(-1), Integer(1), N - a_abs, fallback)
    coefficients: list[Expr] = [Integer(0)] * (N + 1)
    for n in range(a_abs, N + 1):
        norm2 = legendre_normalization(n, m, "orthonormal") ** 2
        coefficients[n] = _tidy(norm2 * _project(moments, n, m))
    return coefficients


def _exact_worker(results: Any, kind: str, payload: tuple[Any, ...]) -> None:
    """Target of the process that runs a slow exact integration (``timeout``)."""
    # The modules (and the payload) are loaded: the time limit starts now.
    results.put(("ready", None))
    try:
        function: Callable[..., Any] = (
            _legendre_coefficients if kind == "legendre" else _laplace_coefficients
        )
        value = function(*payload, fallback=True)
        results.put(("ok", value))
    except _Unsupported:
        results.put(("unsupported", None))
    except Exception as error:  # noqa: BLE001 - re-raised in the parent
        results.put(("error", repr(error) if not isinstance(error, ValueError) else error))


#: Seconds allowed to the worker process of ``timeout=`` to start (import its modules).
_STARTUP_LIMIT = 120.0


def _run_with_timeout(kind: str, payload: tuple[Any, ...], timeout: float) -> Any:
    """Run :func:`_exact_worker` in a new process; stop it after ``timeout`` seconds.

    Raises:
        _Unsupported: If sympy cannot integrate.
        _NotIntegrable: If the time runs out.
    """
    import multiprocessing

    context = multiprocessing.get_context("spawn")
    results = context.Queue()
    process = context.Process(
        target=_exact_worker, args=(results, kind, payload), daemon=True
    )
    process.start()
    try:
        # The child imports sympy and polyharmonics first (a few seconds): the time
        # limit only counts from its "ready" message.
        waited = 0.0
        while True:
            try:
                status, value = results.get(timeout=0.5)
                break
            except _queue.Empty:
                waited += 0.5
                if not process.is_alive() or waited > _STARTUP_LIMIT:
                    raise RuntimeError(
                        "the process for the exact integration with timeout= did not "
                        f"start (exit code {process.exitcode}); a script that uses "
                        "timeout= must protect its main code with "
                        "`if __name__ == '__main__':`, as multiprocessing's 'spawn' "
                        "start method requires"
                    ) from None
        if status == "ready":
            status, value = results.get(timeout=timeout)
    except _queue.Empty:
        raise _NotIntegrable(
            f"sympy could not compute the series exactly within the time limit of "
            f"{timeout:g} s; use method='quadrature' (or a larger timeout)"
        ) from None
    finally:
        if process.is_alive():
            process.terminate()
        process.join()
        results.close()
    if status == "unsupported":
        raise _Unsupported
    if status == "error":
        if isinstance(value, Exception):
            raise value
        raise RuntimeError(f"the exact integration failed: {value}")
    return value


def _exact_series(
    expr: Expr,
    m: int,
    N: int,
    a: Expr,
    b: Expr,
    variable: Symbol,
    timeout: float | None,
) -> LegendreSeries:
    g = expr.subs(variable, (a + b) / 2 + (b - a) / 2 * _T)
    try:
        coefficients = _legendre_coefficients(
            expr, m, N, a, b, variable, fallback=timeout is None
        )
    except _Unsupported:
        if timeout is None:
            raise _not_integrable("the coefficients") from None
        try:
            coefficients = _run_with_timeout(
                "legendre", (expr, m, N, a, b, variable), timeout
            )
        except _Unsupported:
            raise _not_integrable("the coefficients") from None
    return LegendreSeries(
        coefficients,
        m=m,
        interval=(a, b),
        variable=variable,
        function=expr,
        method="exact",
        _norm_g=g,
    )


def _quadrature_series(
    f: object,
    expr: Expr | None,
    m: int,
    N: int,
    a: Expr,
    b: Expr,
    variable: Symbol,
    quad_order: int | None,
    breakpoints: Sequence[Any],
) -> LegendreSeries:
    order = 2 * N + 32 if quad_order is None else as_int(quad_order, "quad_order")
    if order < 1:
        raise ValueError(f"quad_order must be at least 1, got {order}")
    function = _callable(expr if expr is not None else f, variable)
    af, bf = float(a), float(b)
    cuts = sorted(float(c) for c in breakpoints)
    if any(not af < c < bf for c in cuts) or len(set(cuts)) != len(cuts):
        raise ValueError("breakpoints must be distinct points inside the interval")
    a_abs = abs(m)
    samples: tuple[np.ndarray, ...]
    if a_abs % 2:
        # Odd orders (interval [-1, 1]): P_n^m = sqrt(1 - x²) × a polynomial, which
        # Gauss-Legendre in x integrates only algebraically when f is smooth (and
        # Gauss-Chebyshev only when f has no factor sqrt(1 - x²) itself). In θ the
        # integrand is smooth in both cases: Gauss-Legendre panels in θ.
        t, wt, s = _theta_panels(cuts, order)
        values = _numeric_values(function, t)
        samples = (t, wt, values, s)
    else:
        xs, wx = _gauss_panels([af, *cuts, bf], order)
        values = _numeric_values(function, xs)
        t = (2.0 * xs - af - bf) / (bf - af)
        wt = wx * 2.0 / (bf - af)
        s = np.sqrt(np.clip(1.0 - t * t, 0.0, None))
        samples = (t, wt, values)
    sigma = (-1) ** a_abs if m < 0 else 1
    coefficients = np.zeros(N + 1, dtype=values.dtype)
    ortho = np.zeros(N - a_abs + 1, dtype=values.dtype)
    for n, column in zip(
        range(a_abs, N + 1), _orthonormal_columns(a_abs, N, t, s), strict=False
    ):
        b_n = np.sum(wt * values * column)
        ortho[n - a_abs] = b_n
        norm = legendre_normalization(n, m, "orthonormal", exact=False)
        if 0 < norm < math.inf:
            coefficients[n] = sigma * norm * b_n
        elif b_n != 0:  # a_n = σ N_n^m b_n, which may lie outside the float range
            log_size = log_legendre_normalization(n, m, "orthonormal") + math.log(abs(b_n))
            with np.errstate(over="ignore", under="ignore"):
                coefficients[n] = sigma * (b_n / abs(b_n)) * np.exp(log_size)
    return LegendreSeries(
        coefficients,
        m=m,
        interval=(a, b),
        variable=variable,
        function=f,
        method="quadrature",
        _samples=samples,
        _b=ortho,
    )


def legendre_series(
    f: Any,
    /,
    N: int,
    *,
    method: SeriesMethod = "exact",
    interval: tuple[Any, Any] = (-1, 1),
    var: Symbol | None = None,
    quad_order: int | None = None,
    breakpoints: Sequence[Any] = (),
    timeout: float | None = None,
) -> LegendreSeries:
    """
    Legendre series ``Σ_{n<=N} a_n P_n`` of a function, ``a_n = (2n+1)/2 ∫ f P_n``.

    On an interval ``[a, b]`` the polynomials are ``P_n((2x - a - b)/(b - a))``.

    Args:
        f: Positional-only. A sympy expression in ``x`` (:data:`polyharmonics.symbols.x`,
            or the variable given as ``var``; an expression in θ alone is rewritten
            with ``x = cos θ``), a number, or (``method="quadrature"`` only) a
            vectorized callable ``f(x)``. With ``method="exact"`` other free symbols
            are parameters of the coefficients, and floats are replaced by the
            rationals they display (``2.5 -> 5/2``).
        N (int): The truncation degree (>= 0).
        method (str): Keyword-only. ``"exact"`` (default; sympy integration),
            ``"quadrature"`` (Gauss-Legendre) or ``"auto"`` (exact, or quadrature with
            a :class:`UserWarning` if sympy cannot integrate ``f`` or runs out of
            time; the breakpoints of ``Abs``, ``Heaviside``... are then used).
        interval (tuple): Keyword-only. The interval ``(a, b)`` (default ``(-1, 1)``).
        var (Symbol, None): Keyword-only. The variable of ``f`` (default ``x``, or the
            only free symbol of ``f``).
        quad_order (int, None): Keyword-only. Number of Gauss-Legendre nodes per panel
            (default ``2N + 32``); a polynomial ``f`` of degree ``d`` is integrated
            exactly if ``quad_order > (N + d)/2``. For the odd orders of
            :func:`associated_legendre_series`, whose ``P_n^m`` carry a factor
            ``sqrt(1 - x²)``, the nodes are Gauss-Legendre (panels) in θ
            (``x = cos θ``): the integrands are smooth in θ, so the coefficients and
            the L² errors converge spectrally for smooth ``f`` (with or without a
            factor ``sqrt(1 - x²)``), and a polynomial ``f`` of degree ``d`` is
            integrated to rounding error once ``quad_order`` exceeds about
            ``N + d + 10`` (the default suffices for ``d <= N + 20``).
        breakpoints (sequence): Keyword-only. Points inside the interval where ``f``
            has a kink or a jump; the quadrature is composite, split at them.
        timeout (float, None): Keyword-only. Seconds allowed to :func:`sympy.integrate`
            for the terms without a closed form (``method="exact"`` or ``"auto"``):
            it then runs in a separate process (started with ``spawn``: a script must
            protect its main code with ``if __name__ == "__main__":``; the start-up
            time of the process is not counted). ``None`` (default): no limit.

    Returns:
        A :class:`LegendreSeries`.

    Raises:
        ValueError: If sympy cannot integrate ``f`` or runs out of time (use
            ``method="quadrature"`` or ``"auto"``), or for invalid arguments.

    Examples:
        >>> from sympy import Abs, Rational, exp, sign, sqrt
        >>> from polyharmonics.symbols import x
        >>> legendre_series(Abs(x), 6).coefficients
        (1/2, 0, 5/8, 0, -3/16, 0, 13/128)
        >>> legendre_series(sign(x), 5).coefficients
        (0, 3/2, 0, -7/8, 0, 11/16)

        The generating function ``1/sqrt(1 - 2xt + t²)`` with ``t = 1/2`` has the
        coefficients ``t^n``:

        >>> t = Rational(1, 2)
        >>> legendre_series(1 / sqrt(1 - 2 * x * t + t**2), 5).coefficients
        (1, 1/2, 1/4, 1/8, 1/16, 1/32)

        Exponential and plane wave (Rayleigh: ``a_n = i^n (2n+1) j_n(kr)``):

        >>> legendre_series(exp(x), 1).coefficients
        (-exp(-1)/2 + E/2, 3*exp(-1))
        >>> from sympy import I
        >>> legendre_series(exp(I * x), 1).coefficients
        (sin(1), -3*I*cos(1) + 3*I*sin(1))
        >>> from sympy import expand_func, jn
        >>> expand_func(3 * I * jn(1, 1))  # i^1 (2·1+1) j_1(1)
        3*I*(-cos(1) + sin(1))

        Quadrature and evaluation:

        >>> s = legendre_series(lambda v: np.exp(v), 12, method="quadrature")
        >>> bool(abs(s(0.5) - np.exp(0.5)) < 1e-13)
        True
        >>> legendre_series(x**2, 2, interval=(0, 2)).coefficients
        (4/3, 2, 2/3)
    """
    return _series(f, 0, N, method, interval, var, quad_order, breakpoints, timeout)


def associated_legendre_series(
    f: Any,
    m: int,
    /,
    N: int,
    *,
    method: SeriesMethod = "exact",
    var: Symbol | None = None,
    quad_order: int | None = None,
    breakpoints: Sequence[Any] = (),
    timeout: float | None = None,
) -> LegendreSeries:
    """
    Series ``Σ_{n=|m|}^{N} a_n P_n^m`` of a function on ``[-1, 1]`` at a fixed order.

    The ``P_n^m`` are those of :func:`~polyharmonics.associated_legendre` (no
    Condon-Shortley phase, ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``) and

        ``a_n = (2n+1)/2 (n-m)!/(n+m)! ∫_{-1}^{1} f P_n^m dx``.

    Args:
        f: Positional-only. A sympy expression in ``x`` (or in θ alone, rewritten with
            ``x = cos θ``), a number or (``method="quadrature"``) a callable ``f(x)``.
        m (int): Positional-only. The order (``|m| <= N``; negative orders allowed).
        N (int): The truncation degree.
        method, var, quad_order, breakpoints, timeout: As in :func:`legendre_series`.

    Returns:
        A :class:`LegendreSeries` with ``m`` set (``a_n = 0`` for ``n < |m|``).

    Examples:
        >>> from sympy import sqrt
        >>> from polyharmonics.symbols import x
        >>> associated_legendre_series(sqrt(1 - x**2), 1, 3).coefficients
        (0, 1, 0, 0)
        >>> associated_legendre_series(1 - x**2, 2, 4).coefficients
        (0, 0, 1/3, 0, 0)
        >>> s = associated_legendre_series(x * sqrt(1 - x**2), 1, 4, method="quadrature")
        >>> np.round(s.coefficients, 12).tolist()
        [0.0, 0.0, 0.333333333333, 0.0, 0.0]
    """
    m = as_int(m, "m")
    return _series(f, m, N, method, (-1, 1), var, quad_order, breakpoints, timeout)


# --- Laplace series ---------------------------------------------------------------------


def _laurent_modes(expr: Expr) -> dict[int, Expr]:
    """All the Fourier modes ``c_k(θ)`` of a trigonometric polynomial in φ.

    ``f = Σ_k c_k e^{ikφ}``; raises :class:`_Unsupported` if ``f`` is not one.
    """
    if not expr.has(PHI):
        return {0: expr}
    z = Dummy("z", positive=True)
    laurent = expand(_trig_to_exp(expr, PHI).subs(PHI, -I * log(z)))
    modes: dict[int, Expr] = {}
    for term in Add.make_args(laurent):
        coeff, power = term.as_coeff_exponent(z)
        if coeff.has(z) or not power.is_integer:
            raise _Unsupported
        k = int(power)
        modes[k] = modes.get(k, Integer(0)) + coeff
    return {k: v for k, v in modes.items() if v != 0}


def _fourier_modes(expr: Expr, L: int, fallback: bool = True) -> dict[int, Expr]:
    """``c_k(θ)`` with ``∫_0^{2π} f e^{-ikφ} dφ = 2π c_k`` for ``|k| <= L``.

    Raises :class:`_Unsupported` if an integral cannot be computed.
    """
    try:
        return {k: v for k, v in _laurent_modes(expr).items() if abs(k) <= L}
    except _Unsupported:
        pass
    modes = {}
    for k in range(-L, L + 1):
        integrand = expr * exp(-I * k * PHI)
        value = _moments(integrand, PHI, Integer(0), 2 * pi, 0, fallback)[0]
        value = _tidy(value / (2 * pi))
        if value != 0:
            modes[k] = value
    return modes


def _theta_side(relation: Any, var: Symbol) -> Any:
    """A condition linear in θ, written in ``var = cos θ`` (``θ ∈ [0, π]``).

    ``sign(sθ - sc) = sign(s) sign(cos c - cos θ)`` on ``[0, π]``, where cos decreases.
    Other conditions are returned unchanged.
    """
    d = expand(relation.lhs - relation.rhs)
    if d.free_symbols != {TH} or not _is_linear(d, TH):
        return relation
    s = d.coeff(TH, 1)
    c = -(d - s * TH) / s
    if not (s.is_number and c.is_number and c.is_real):
        return relation
    if bool(c <= 0):
        side: Expr = s
    elif bool(c >= pi):
        side = -s
    else:
        side = s * (cos(c) - var)
    return relation.func(side, 0)


def _theta_to(expr: Expr, var: Symbol) -> Expr:
    """``expr`` (in θ) written in ``var = cos θ``, conditions on θ included.

    Conditions linear in θ (``Heaviside(th - pi/3)``) become conditions on ``var``;
    the others are left to the later splitting in ``var`` (``Abs(cos(th))`` becomes
    ``Abs(var)``). ``sin θ >= 0`` on ``[0, π]``: ``|sin θ| = sin θ`` and
    ``sign(sin θ) = Heaviside(sin θ) = 1`` (almost everywhere).
    """
    if expr.has(Piecewise, *_PIECEWISE_HEADS):
        expr = expr.subs({Abs(sin(TH)): sin(TH), sign(sin(TH)): 1, Heaviside(sin(TH)): 1})
        expr = _to_piecewise(expr, TH).replace(
            lambda e: isinstance(e, _Relational) and e.has(TH),
            lambda e: _theta_side(e, var),
        )
    return expand_trig(expr).subs(TH, acos(var))


def _theta_to_x(expr: Expr) -> Expr:
    return _theta_to(expr, _T)


def _sphere_integral(expr: Expr, fallback: bool = True) -> Expr:
    """``∫ expr dΩ`` exactly."""
    modes = _fourier_modes(expr, 0, fallback)  # raises _Unsupported
    if 0 not in modes:
        return Integer(0)
    g = _theta_to_x(modes[0])
    return 2 * pi * _moments(g, _T, Integer(-1), Integer(1), 0, fallback)[0]


def _real_from_complex(c: dict[tuple[int, int], Any], n: int, m: int, exact: bool) -> Any:
    """Coefficient of ``S_n^m`` from those of the complex harmonics."""
    root2 = sympy.sqrt(2) if exact else math.sqrt(2.0)
    if m == 0:
        return c[(n, 0)]
    a = abs(m)
    sign_a = (-1) ** a
    if m > 0:
        return (c[(n, m)] + sign_a * c[(n, -m)]) / root2
    unit = I if exact else 1j
    return (sign_a * c[(n, m)] - c[(n, a)]) / (root2 * unit)


class LaplaceSeries:
    """A truncated Laplace series ``Σ_{n<=L} Σ_m f_nm Y_n^m`` on the unit sphere.

    Returned by :func:`laplace_series`. The harmonics are the orthonormal ``Y_n^m`` of
    :func:`~polyharmonics.spherical_harmonic` (or ``S_n^m`` of
    :func:`~polyharmonics.real_spherical_harmonic` if ``real``). Calling it evaluates
    the series with :func:`~polyharmonics.synthesize`.

    Attributes:
        coefficients (dict): ``{(n, m): f_nm}`` for every ``n <= L`` and ``|m| <= n``
            (sympy expressions for an exact series, Python numbers otherwise).
        degree (int): The truncation degree ``L``.
        real (bool): Whether the basis is the real harmonics.
        function: The expanded function.
        method (str): ``"exact"`` or ``"quadrature"``.
    """

    def __init__(
        self,
        coefficients: dict[tuple[int, int], Any],
        *,
        degree: int,
        real: bool,
        function: Any,
        method: str,
        _norm2: Any = None,
        _samples: tuple[np.ndarray, ...] | None = None,
    ) -> None:
        self.coefficients = dict(coefficients)
        self.degree = int(degree)
        self.real = bool(real)
        self.function = function
        self.method = method
        self._norm2 = _norm2
        self._norm2_final = False
        self._samples = _samples

    @property
    def is_exact(self) -> bool:
        """Whether the coefficients are exact sympy expressions."""
        return self.method == "exact"

    def __repr__(self) -> str:
        kind = "real" if self.real else "complex"
        return f"<Laplace series ({kind}) of degree {self.degree}, {self.method}>"

    def packed(self) -> NDArray[Any]:
        """The coefficients in packed layout (``n*n + n + m``), float or complex.

        This is the layout of :func:`~polyharmonics.synthesize` and
        :func:`~polyharmonics.convert_coefficients`.
        """
        values = [
            _to_number(self.coefficients[(n, m)])
            for n in range(self.degree + 1)
            for m in range(-n, n + 1)
        ]
        return _as_array(values)

    @overload
    def __call__(self, th: float, phi: float, *, theta: None = ...) -> float | complex: ...
    @overload
    def __call__(self, th: None = ..., *, phi: float, theta: float) -> float | complex: ...
    @overload
    def __call__(
        self, th: ArrayLike, phi: ArrayLike, *, theta: None = ...
    ) -> NDArray[Any]: ...
    @overload
    def __call__(
        self, th: None = ..., *, phi: ArrayLike, theta: ArrayLike
    ) -> NDArray[Any]: ...
    def __call__(self, th: Any = None, phi: Any = None, *, theta: Any = None) -> Any:
        """Evaluate the series at ``(θ, φ)`` (broadcast arrays or scalars).

        Args:
            th (float, array-like): The polar angle θ in radians.
            phi (float, array-like): The azimuth φ in radians.
            theta (float, array-like): Keyword-only alias of ``th`` (passing both is a
                ``TypeError``).

        Returns:
            A float (complex for a complex series) for scalar angles, else an array.

        Examples:
            >>> from sympy import cos
            >>> from polyharmonics.symbols import th
            >>> s = laplace_series(cos(th), 1)
            >>> round(s(0.5, 0.0).real, 12), round(s(theta=0.5, phi=0.0).real, 12)
            (0.87758256189, 0.87758256189)
        """
        from .all_degrees import synthesize

        if th is None and theta is None:
            raise TypeError("the angles th (or theta) and phi are required")
        if phi is None:
            raise TypeError("the azimuth phi is required")
        return synthesize(self.packed(), th, phi, theta=theta, real=self.real)

    def to_expr(self, n: int | None = None) -> Expr:
        """The partial sum of degree ``n`` (default L) as a sympy expression in θ, φ.

        Examples:
            >>> from sympy import cos, simplify
            >>> from polyharmonics.symbols import th
            >>> simplify(laplace_series(cos(th) ** 2, 2).to_expr())
            cos(θ)**2
        """
        from .spherical_harmonics import real_spherical_harmonic, spherical_harmonic

        n = self.degree if n is None else _check_nonnegative(n, "n")
        terms = []
        for (k, m), c in self.coefficients.items():
            if k > n:
                continue
            c = _as_sympy(c)
            if c == 0:
                continue
            basis = real_spherical_harmonic(k, m) if self.real else spherical_harmonic(k, m)
            terms.append(c * basis)
        return Add(*terms)

    def partial_sum(self, n: int) -> LaplaceSeries:
        """The series truncated at degree ``n``."""
        n = _check_nonnegative(n, "n")
        if n > self.degree:
            raise ValueError(f"n must be at most the degree {self.degree}, got {n}")
        coeffs = {k: v for k, v in self.coefficients.items() if k[0] <= n}
        return LaplaceSeries(
            coeffs,
            degree=n,
            real=self.real,
            function=self.function,
            method=self.method,
            _norm2=self._norm2,
            _samples=self._samples,
        )

    def subs(self, *args: Any, **kwargs: Any) -> LaplaceSeries:
        """Substitute values of free parameters of an exact series.

        As :meth:`LegendreSeries.subs` (float values are rationalized; at a removable
        singularity of the closed forms the series is recomputed from the substituted
        function).
        """
        if not self.is_exact:
            raise TypeError("only exact series have symbolic coefficients")
        args = _rational_substitution(args)
        function = self.function
        if isinstance(function, Basic):
            function = function.subs(*args, **kwargs)
        coefficients = {
            k: _tidy(v.subs(*args, **kwargs)) for k, v in self.coefficients.items()
        }
        if any(_is_singular(v) for v in coefficients.values()):
            if not isinstance(function, Basic):
                raise ValueError("the substitution makes the coefficients undefined")
            return _exact_laplace(_rationalize(function), self.degree, self.real, None)
        norm2 = None if self._norm2 is None else self._norm2.subs(*args, **kwargs)
        if norm2 is not None and _is_singular(norm2):
            norm2 = None
        return LaplaceSeries(
            coefficients,
            degree=self.degree,
            real=self.real,
            function=function,
            method=self.method,
            _norm2=norm2,
        )

    def power_spectrum(self) -> NDArray[np.float64]:
        """``S_n = Σ_m |f_nm|²`` for ``n = 0..L``."""
        packed = np.abs(self.packed()) ** 2
        return np.array(
            [packed[n * n : (n + 1) ** 2].sum() for n in range(self.degree + 1)]
        )

    def l2_errors(self) -> NDArray[np.float64]:
        """The L² errors ``||f - S_n||`` (over the sphere) for ``n = 0..L``.

        Exact series use Parseval's identity, with ``||f||²`` computed exactly when
        possible and the cancellation of the last error resolved by raising the
        precision (see the module documentation; errors below the resolution of a
        numerically integrated ``||f||²`` are reported as 0). Quadrature series
        compute the residual on the grid.

        Examples:
            >>> from sympy import Abs, cos
            >>> from polyharmonics.symbols import th
            >>> import math
            >>> errors = laplace_series(Abs(cos(th)), 4).l2_errors()
            >>> [round(2 * math.pi / e**2) for e in errors]  # 2π times those of |x|
            [6, 6, 96, 96, 384]
        """
        if not self.is_exact:
            return self._grid_errors()
        one = Integer(1)
        parts = [
            [
                (one, sympify(self.coefficients[(n, m)]))
                for m in range(-n, n + 1)
                if self.coefficients[(n, m)] != 0
            ]
            for n in range(self.degree + 1)
        ]
        return _parseval_errors(self._norm2_at, parts)

    def _norm2_at(self, dps: int) -> Expr:
        """``||f||²`` on the sphere: exact (cached), or numeric with ``dps`` digits."""
        if self._norm2 is not None and (
            self._norm2_final
            or not isinstance(self._norm2, Float)
            or _float_dps(self._norm2) >= dps
        ):
            return cast(Expr, self._norm2)
        if not isinstance(self.function, Basic):
            raise ValueError("the norm of f is not available")
        norm2 = _sphere_norm2(self.function, dps)
        # the 2D quadrature has a fixed precision: do not recompute it
        self._norm2_final = isinstance(norm2, Float) and _float_dps(norm2) < dps
        self._norm2 = norm2
        return norm2

    def _grid_errors(self) -> NDArray[np.float64]:
        assert self._samples is not None
        xj, wj, phis, values, complex_packed = self._samples
        L = self.degree
        n_phi = phis.size
        residual = values.astype(complex)
        weights = wj[:, None] * (2.0 * math.pi / n_phi)
        sj = np.sqrt(np.clip(1.0 - xj * xj, 0.0, None))
        # contributions[n] = Σ_m f_nm Y_n^m on the grid, built order by order
        contrib = np.zeros((L + 1, xj.size, n_phi), dtype=complex)
        for m in range(-L, L + 1):
            a = abs(m)
            sigma = (-1) ** a if m < 0 else 1
            phase = np.exp(1j * m * phis) / _SQRT_2PI
            for n, column in zip(
                range(a, L + 1), _orthonormal_columns(a, L, xj, sj), strict=False
            ):
                c = complex_packed[n * n + n + m]
                if c != 0:
                    contrib[n] += sigma * c * np.outer(column, phase)
        errors = []
        for n in range(L + 1):
            residual = residual - contrib[n]
            errors.append(math.sqrt(float(np.sum(weights * np.abs(residual) ** 2))))
        return np.array(errors)

    def l2_error(self, n: int | None = None) -> float:
        """The L² error of the partial sum of degree ``n`` (default L)."""
        n = self.degree if n is None else _check_nonnegative(n, "n")
        if n > self.degree:
            raise ValueError(f"n must be at most the degree {self.degree}, got {n}")
        return float(self.l2_errors()[n])

    def convergence(self) -> SeriesConvergence:
        """Data of a convergence plot: degrees, ``sqrt(S_n)`` and L² errors."""
        return SeriesConvergence(
            np.arange(self.degree + 1),
            np.sqrt(self.power_spectrum()),
            self.l2_errors(),
        )


def laplace_series(
    f: Any,
    /,
    L: int,
    *,
    real: bool = False,
    method: SeriesMethod = "exact",
    quad_degree: int | None = None,
    timeout: float | None = None,
) -> LaplaceSeries:
    """
    Laplace series ``Σ_{n<=L} Σ_m f_nm Y_n^m`` of a function on the unit sphere.

    ``f_nm = ∫ f conj(Y_n^m) dΩ`` with the orthonormal harmonics of
    :func:`~polyharmonics.spherical_harmonic` (``Y_lib = (-1)^m`` scipy's
    ``sph_harm_y``), or ``f_nm = ∫ f S_n^m dΩ`` with the real harmonics of
    :func:`~polyharmonics.real_spherical_harmonic` if ``real``.

    Args:
        f: Positional-only. A sympy expression in θ and φ
            (:data:`polyharmonics.symbols.th`, :data:`~polyharmonics.symbols.phi`), a
            number, or (``method="quadrature"``) a vectorized callable
            ``f(theta, phi)``. With ``method="exact"`` other free symbols are
            parameters, and floats are replaced by the rationals they display.
        L (int): The truncation degree (>= 0).
        real (bool): Keyword-only. Expand in the real harmonics ``S_n^m``.
        method (str): Keyword-only. ``"exact"`` (default), ``"quadrature"`` or
            ``"auto"`` (exact, or quadrature with a :class:`UserWarning` if sympy
            cannot integrate ``f`` or runs out of time).
        quad_degree (int, None): Keyword-only. Degree of exactness of the quadrature
            grid (default ``2L + 32``): the coefficients of a band-limited ``f`` of
            degree ``<= quad_degree - L`` are exact up to rounding.
        timeout (float, None): Keyword-only. Seconds allowed to :func:`sympy.integrate`
            (``method="exact"`` or ``"auto"``), as in :func:`legendre_series`.

    Returns:
        A :class:`LaplaceSeries`.

    Raises:
        ValueError: If sympy cannot integrate ``f`` or runs out of time (use
            ``method="quadrature"`` or ``"auto"``), or for invalid arguments.

    Examples:
        >>> from sympy import cos, sin, sqrt, pi, simplify
        >>> from polyharmonics.symbols import th, phi
        >>> s = laplace_series(cos(th), 1)
        >>> s.coefficients[(1, 0)]
        2*sqrt(3)*sqrt(pi)/3
        >>> s = laplace_series(sin(th) * cos(phi), 1)
        >>> s.coefficients[(1, 1)], s.coefficients[(1, -1)]
        (sqrt(6)*sqrt(pi)/3, -sqrt(6)*sqrt(pi)/3)
        >>> laplace_series(sin(th) * cos(phi), 1, real=True).coefficients[(1, 1)]
        2*sqrt(3)*sqrt(pi)/3
        >>> q = laplace_series(lambda t, p: np.cos(t), 2, method="quadrature")
        >>> bool(abs(q.coefficients[(1, 0)] - 2 * np.sqrt(np.pi / 3)) < 1e-13)
        True

        A polar cap (the condition on θ becomes ``cos θ < 1/2``):

        >>> from sympy import Heaviside
        >>> laplace_series(Heaviside(th - pi / 3), 1).coefficients[(1, 0)]
        -3*sqrt(3)*sqrt(pi)/8
    """
    from .conventions import check_real

    L = _check_nonnegative(L, "L")
    real = check_real(real)
    expr = _sympify_function(f)
    method = cast(SeriesMethod, _check_method(method))
    timeout = _check_timeout(timeout, method)
    if method == "quadrature":
        return _quadrature_laplace(f, expr, L, real, quad_degree)
    if expr is None:
        raise TypeError(f"method={method!r} needs a sympy expression; use 'quadrature'")
    if method == "exact":
        if quad_degree is not None:
            raise ValueError("quad_degree is only used by method='quadrature' or 'auto'")
        return _exact_laplace(_rationalize(expr), L, real, timeout)
    try:  # method == "auto"
        return _exact_laplace(_rationalize(expr), L, real, timeout)
    except _NotIntegrable as error:
        try:
            series = _quadrature_laplace(expr, expr, L, real, quad_degree)
        except (TypeError, ValueError):
            raise error from None
        warnings.warn(
            f"{_reason(error)}; the series was computed with method='quadrature'",
            UserWarning,
            stacklevel=2,
        )
        return series


def _laplace_coefficients(
    expr: Expr, L: int, fallback: bool
) -> dict[tuple[int, int], Expr]:
    """Exact complex coefficients ``f_nm`` (raises :class:`_Unsupported`)."""
    modes = _fourier_modes(expr, L, fallback)
    complex_coeffs: dict[tuple[int, int], Expr] = {
        (n, m): Integer(0) for n in range(L + 1) for m in range(-n, n + 1)
    }
    for m, mode in modes.items():
        a = abs(m)
        g = _theta_to_x(mode)
        if a % 2:
            integrand = g * sympy.sqrt(1 - _T**2) ** a
        else:
            integrand = g * (1 - _T**2) ** (a // 2)
        moments = _moments(integrand, _T, Integer(-1), Integer(1), L - a, fallback)
        for n in range(a, L + 1):
            factor = 2 * pi * harmonic_normalization(n, m, "orthonormal")
            complex_coeffs[(n, m)] = _tidy(factor * _project(moments, n, m))
    return complex_coeffs


def _exact_laplace(expr: Expr, L: int, real: bool, timeout: float | None) -> LaplaceSeries:
    try:
        complex_coeffs = _laplace_coefficients(expr, L, fallback=timeout is None)
    except _Unsupported:
        if timeout is None:
            raise _not_integrable("the coefficients") from None
        try:
            complex_coeffs = _run_with_timeout("laplace", (expr, L), timeout)
        except _Unsupported:
            raise _not_integrable("the coefficients") from None
    if real:
        coeffs = {
            (n, m): _tidy(_real_from_complex(complex_coeffs, n, m, True))
            for (n, m) in complex_coeffs
        }
    else:
        coeffs = complex_coeffs
    return LaplaceSeries(coeffs, degree=L, real=real, function=expr, method="exact")


def _quadrature_laplace(
    f: Any, expr: Expr | None, L: int, real: bool, quad_degree: int | None
) -> LaplaceSeries:
    degree = 2 * L + 32 if quad_degree is None else as_int(quad_degree, "quad_degree")
    if degree < 2 * L:
        raise ValueError(f"quad_degree must be at least 2L = {2 * L}, got {degree}")
    if expr is not None:
        others = expr.free_symbols - {TH, PHI}
        if others:
            raise ValueError(
                f"f has free parameters ({', '.join(sorted(map(str, others)))}): give "
                "them numeric values"
            )
        function: Callable[..., Any] = lambdify((TH, PHI), expr, modules="numpy")
    else:
        function = f
    n_theta = degree // 2 + 1
    n_phi = degree + 1
    xj, wj = gauss_legendre(n_theta)
    thetas = np.arccos(xj)
    phis = 2.0 * math.pi * np.arange(n_phi) / n_phi
    values = _numeric_values(function, thetas[:, None], phis[None, :])
    orders = np.arange(-L, L + 1)
    # G[j, m] = ∫ f(θ_j, φ) e^{-imφ} dφ (trapezoidal rule, exact for trig polynomials)
    fourier = values @ np.exp(-1j * np.outer(phis, orders)) * (2.0 * math.pi / n_phi)
    sj = np.sqrt(np.clip(1.0 - xj * xj, 0.0, None))
    packed = np.zeros((L + 1) ** 2, dtype=complex)
    for m in range(-L, L + 1):
        a = abs(m)
        sigma = (-1) ** a if m < 0 else 1
        g = wj * fourier[:, m + L]
        for n, column in zip(
            range(a, L + 1), _orthonormal_columns(a, L, xj, sj), strict=False
        ):
            packed[n * n + n + m] = sigma * np.sum(g * column) / _SQRT_2PI
    complex_coeffs = {
        (n, m): complex(packed[n * n + n + m])
        for n in range(L + 1)
        for m in range(-n, n + 1)
    }
    if real:
        coeffs: dict[tuple[int, int], Any] = {}
        for n, m in complex_coeffs:
            value = complex(_real_from_complex(complex_coeffs, n, m, False))
            coeffs[(n, m)] = value.real if values.dtype.kind != "c" else value
    else:
        coeffs = complex_coeffs
    return LaplaceSeries(
        coeffs,
        degree=L,
        real=real,
        function=f,
        method="quadrature",
        _samples=(xj, wj, phis, values, packed),
    )
