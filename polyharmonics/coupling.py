"""Angular momentum coupling coefficients: Wigner 3j and 6j, Clebsch-Gordan and Gaunt.

The functions of this module compute, exactly or in floating point,

* :func:`wigner_3j` and :func:`wigner_6j`, the Wigner 3j and 6j symbols,
* :func:`clebsch_gordan`, the Clebsch-Gordan coefficients ``<j1 m1 j2 m2 | J M>``,
* :func:`gaunt`, the integral of three (complex or real) spherical harmonics,
* :func:`product_expansion`, the expansion of ``Y_n1^m1 Y_n2^m2`` (or of a product of
  two real harmonics) in spherical harmonics, and
* :func:`linearize_legendre`, the expansion of ``P_n1 P_n2`` in Legendre polynomials
  (Adams-Neumann formula).

Exactness and stability
    The 3j and 6j symbols are evaluated with the Racah formulas, whose alternating sums
    of large factorials lose every digit in floating point for large ``j``. Here the sums
    are always computed **exactly** with Python integers, so the result is
    ``q sqrt(r)`` with ``q`` and ``r`` rational. With ``exact=True`` (default) it is
    returned as a sympy number (``Rational * sqrt(squarefree integer)``, times
    ``1/sqrt(pi)`` for Gaunt coefficients); with ``exact=False`` it is rounded once to the
    nearest float (about 1 ulp, whatever the size of ``j``; a few ulps for the Gaunt
    coefficients, which are divided by a float ``sqrt(pi)``), without forming sympy
    objects.

Cost
    The exact sums make the cost grow faster than ``j²``, also with ``exact=False``
    (the float is rounded from the exact value; there is no separate floating-point
    algorithm). Measured for ``wigner_3j(j, j, j, 0, 0, 0)`` with ``exact=False``: a
    few milliseconds for ``j`` in the hundreds, about 0.2 s at ``j = 3000`` and 2 s at
    ``j = 10^4`` (growing roughly like ``j^2.1``: minutes at ``j = 10^5``); the exact
    sympy result
    (``exact=True``), which also factors the radicand into primes, costs about 1 s at
    ``j = 3000`` and 1.5 minutes at ``j = 10^4``. For many symbols with ``j`` in the
    thousands or more, a floating-point recurrence over a whole family of symbols
    (Schulten and Gordon 1975) is much faster.

Arguments
    ``j`` and ``m`` of :func:`wigner_3j`, :func:`wigner_6j` and :func:`clebsch_gordan`
    may be integers or half-integers: ``int`` (or numpy integers), ``fractions.Fraction``,
    sympy ``Rational`` (``S(1)/2``) or a float that is exactly a half-integer (``0.5``).
    A 0-d numpy array is read as the scalar it holds. A negative ``j`` or a value that is
    not a multiple of 1/2 raises ``ValueError``, and so does a ``j`` (or degree) above
    ``2**29 - 1``: the exact factorials would exceed the range of ``math.factorial``
    (the cost is prohibitive long before, at ``j`` of some ten thousands).
    Arguments that violate a selection rule (``|m| > j``, ``j - m`` not an integer,
    ``m1 + m2 + m3 != 0``, the triangle inequality, ``j1 + j2 + j3`` not an integer)
    give 0. Degrees and orders of the spherical harmonics are integers.

Phase conventions
    The 3j and 6j symbols and the Clebsch-Gordan coefficients are the standard ones
    (Edmonds 1957, DLMF 34; equal to those of ``sympy.physics.wigner``). The spherical
    harmonics are those of :func:`~polyharmonics.spherical_harmonic` (no Condon-Shortley
    phase, ``Y_lib = (-1)^m Y_CS``):

    * The complex Gaunt coefficient ``∫ Y_l1^m1 Y_l2^m2 Y_l3^m3 dΩ`` vanishes unless
      ``m1 + m2 + m3 = 0``, so the factor ``(-1)^(m1+m2+m3)`` between the two
      conventions is 1: it is the same number with and without the Condon-Shortley phase
      (and equal to ``sympy.physics.wigner.gaunt``). For the same reason the coefficients
      of :func:`product_expansion` do not depend on the phase.
    * Coupled-basis sums do depend on it: ``Σ <l1 m1 l2 m2 | L M> Y_l1^m1 Y_l2^m2`` with
      the library's ``Y`` is ``(-1)^M`` times the same sum with the Condon-Shortley ones.
    * The real harmonics ``S`` of :func:`~polyharmonics.real_spherical_harmonic` carry no
      ``(-1)^m``. sympy's ``real_gaunt`` uses ``Z_l^m = (-1)^m S_l^m``; since a real Gaunt
      coefficient vanishes unless ``m1 + m2 + m3`` is even, the values coincide.
      ``gaunt(..., real=True, csphase=True)`` integrates ``(-1)^m S_l^m`` instead, which
      is the same up to the sign ``(-1)^(m1+m2+m3)``, that is, also the same number.

References:
    A. R. Edmonds, *Angular Momentum in Quantum Mechanics*, 1957; DLMF 34
    (https://dlmf.nist.gov/34); K. Schulten and R. G. Gordon, J. Math. Phys. 16 (1975)
    1961; H. H. H. Homeier and E. O. Steinborn, J. Mol. Struct.
    368 (1996) 31; J. C. Adams, Proc. R. Soc. Lond. 27 (1878) 63.
"""

from __future__ import annotations

import bisect
import math
import numbers
import operator
from fractions import Fraction
from typing import Any, Callable, Literal, SupportsIndex, Union, overload

import numpy as np
from sympy import Basic, Expr, Float, Integer, Rational, S, pi, sqrt

from ._validation import as_int
from .conventions import check_csphase, check_real

__all__ = [
    "wigner_3j",
    "wigner_6j",
    "clebsch_gordan",
    "gaunt",
    "product_expansion",
    "linearize_legendre",
    "spherical_harmonic_product",
    "legendre_product",
]

#: An integer or half-integer angular momentum quantum number. sympy numbers are also
#: accepted at run time (sympy is untyped, so they need no entry here).
Spin = Union[SupportsIndex, float, Fraction, np.floating[Any]]

#: Largest accepted ``j`` (and degree ``l``). The Racah sums need ``n!`` for ``n`` up to
#: ``j1 + j2 + j4 + j5 + 1``, and ``math.factorial`` refuses ``n >= 2**31``. The cost is
#: prohibitive long before this bound (seconds for ``j`` of some thousands).
_MAX_J = 2**29 - 1

_SQRT_PI = math.sqrt(math.pi)


# ---------------------------------------------------------------------------------------
# Validation.


def _check_bool(value: object, name: str) -> bool:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a bool, got {value!r}")
    return bool(value)


def _twice(value: object, name: str) -> int:
    """Return ``2 * value`` as an int, for an integer or half-integer ``value``."""
    if isinstance(value, np.ndarray):
        if value.ndim != 0:
            raise TypeError(
                f"{name} must be an integer or a half-integer, got an array of shape "
                f"{value.shape}"
            )
        value = value.item()  # 0-d array: same rules as the scalar it holds
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer or a half-integer, got a bool")
    frac: Fraction
    try:
        return 2 * operator.index(value)  # type: ignore[arg-type]
    except TypeError:
        pass
    if isinstance(value, Rational):  # sympy Rational (Integer has __index__)
        frac = Fraction(int(value.p), int(value.q))
    elif isinstance(value, Float):
        frac = Fraction(float(value))
    elif isinstance(value, numbers.Rational):
        frac = Fraction(int(value.numerator), int(value.denominator))
    elif isinstance(value, numbers.Real) and not isinstance(value, Basic):
        f = float(value)
        if not math.isfinite(f):
            raise ValueError(f"{name} must be an integer or a half-integer, got {value!r}")
        frac = Fraction(f)
    else:
        raise TypeError(f"{name} must be an integer or a half-integer, got {value!r}")
    twice = 2 * frac
    if twice.denominator != 1:
        raise ValueError(f"{name} must be an integer or a half-integer, got {value!r}")
    return int(twice)


def _twice_j(value: object, name: str) -> int:
    tj = _twice(value, name)
    if tj < 0:
        raise ValueError(f"{name} must be greater than or equal to 0, got {value!r}")
    if tj > 2 * _MAX_J:
        raise ValueError(f"{name} must be at most {_MAX_J} (2**29 - 1), got {value!r}")
    return tj


def _as_l(value: object, name: str) -> int:
    lv = as_int(value, name)
    if lv < 0:
        raise ValueError(f"{name} must be greater than or equal to 0, got {lv}")
    if lv > _MAX_J:
        raise ValueError(f"{name} must be at most {_MAX_J} (2**29 - 1), got {lv}")
    return lv


# ---------------------------------------------------------------------------------------
# Exact numbers of the form q * sqrt(r), q and r rational.

_primes_cache: list[int] = []
_primes_limit = 1


def _primes_upto(n: int) -> list[int]:
    """The primes ``<= n`` (sieve of Eratosthenes, cached)."""
    global _primes_cache, _primes_limit
    if n > _primes_limit:
        limit = max(n, 2 * _primes_limit, 1024)
        sieve = bytearray([1]) * (limit + 1)
        sieve[0:2] = b"\x00\x00"
        for p in range(2, math.isqrt(limit) + 1):
            if sieve[p]:
                sieve[p * p :: p] = bytes(len(range(p * p, limit + 1, p)))
        _primes_cache = [i for i, flag in enumerate(sieve) if flag]
        _primes_limit = limit
    if n == _primes_limit:
        return _primes_cache
    return _primes_cache[: bisect.bisect_right(_primes_cache, n)]


def _factorial_exponent(n: int, p: int) -> int:
    """Exponent of the prime ``p`` in ``n!`` (Legendre's formula)."""
    e = 0
    while n:
        n //= p
        e += n
    return e


def _add_int_exponents(exps: dict[int, int], k: int, sign: int) -> None:
    """Add ``sign`` times the prime exponents of the positive integer ``k``."""
    p = 2
    while p * p <= k:
        while k % p == 0:
            exps[p] = exps.get(p, 0) + sign
            k //= p
        p += 1
    if k > 1:
        exps[k] = exps.get(k, 0) + sign


class _Surd:
    """``coef * sqrt(R)`` with ``R = Π fnum! Π inum / (Π fden! Π iden)`` (all >= 0)."""

    __slots__ = ("coef", "fnum", "fden", "inum", "iden")

    def __init__(
        self,
        coef: Fraction,
        fnum: tuple[int, ...] = (),
        fden: tuple[int, ...] = (),
        inum: tuple[int, ...] = (),
        iden: tuple[int, ...] = (),
    ) -> None:
        self.coef = coef
        self.fnum = fnum
        self.fden = fden
        self.inum = inum
        self.iden = iden

    def __mul__(self, other: _Surd) -> _Surd:
        return _Surd(
            self.coef * other.coef,
            self.fnum + other.fnum,
            self.fden + other.fden,
            self.inum + other.inum,
            self.iden + other.iden,
        )

    def is_zero(self) -> bool:
        return self.coef == 0

    def canonical(self) -> tuple[Fraction, int]:
        """``(c, u)`` with ``self = c sqrt(u)``, ``u`` a squarefree positive integer."""
        if self.coef == 0:
            return Fraction(0), 1
        exps: dict[int, int] = {}
        top = max(self.fnum + self.fden, default=0)
        for p in _primes_upto(top):
            e = sum(_factorial_exponent(n, p) for n in self.fnum if n >= p)
            e -= sum(_factorial_exponent(n, p) for n in self.fden if n >= p)
            if e:
                exps[p] = e
        for k in self.inum:
            _add_int_exponents(exps, k, 1)
        for k in self.iden:
            _add_int_exponents(exps, k, -1)
        num, den, u = 1, 1, 1
        for p, e in exps.items():
            half, odd = divmod(e, 2)  # floor division: also right for e < 0
            if half > 0:
                num *= p**half
            elif half < 0:
                den *= p ** (-half)
            if odd:
                u *= p
        return self.coef * Fraction(num, den), u

    def radicand(self) -> Fraction:
        num = math.prod(math.factorial(n) for n in self.fnum) * math.prod(self.inum)
        den = math.prod(math.factorial(n) for n in self.fden) * math.prod(self.iden)
        return Fraction(num, den)

    def to_float(self) -> float:
        """The value rounded to a float (error of about 1 ulp)."""
        if self.coef == 0:
            return 0.0
        square = self.coef * self.coef * self.radicand()
        value = _sqrt_fraction(square)
        return value if self.coef > 0 else -value

    def to_sympy(self) -> Expr:
        c, u = self.canonical()
        return _sympy_surd(c, u)


def _sympy_surd(c: Fraction, u: int) -> Expr:
    if c == 0:
        return S.Zero
    value = Rational(c.numerator, c.denominator)
    return value if u == 1 else value * sqrt(Integer(u))


def _sqrt_fraction(q: Fraction) -> float:
    """``sqrt(q)`` for a positive rational ``q``, rounded from 64+ exact bits."""
    n, d = q.numerator, q.denominator
    s = (d.bit_length() - n.bit_length() + 132) // 2
    r = math.isqrt((n << (2 * s)) // d) if s >= 0 else math.isqrt(n // (d << (-2 * s)))
    return math.ldexp(float(r), -s)


def _hyper_sum(kmin: int, kmax: int, ratio: Callable[[int], tuple[int, int]]) -> Fraction:
    """``Σ_{k=kmin}^{kmax} t_k / t_kmin`` with ``t_{k+1}/t_k = p/q = ratio(k)``.

    Horner's scheme with unreduced integers: every operation is exact.
    """
    num, den = 1, 1
    for k in range(kmax - 1, kmin - 1, -1):
        p, q = ratio(k)
        num, den = q * den + p * num, q * den
    return Fraction(num, den)


# ---------------------------------------------------------------------------------------
# Racah formulas on doubled arguments.


def _sign(e: int) -> int:
    return -1 if e % 2 else 1


def _three_j(t1: int, t2: int, t3: int, u1: int, u2: int, u3: int) -> _Surd:
    """3j symbol from the doubled arguments ``tk = 2 jk``, ``uk = 2 mk``."""
    zero = _Surd(Fraction(0))
    if u1 + u2 + u3 != 0:
        return zero
    if any(abs(u) > t for t, u in ((t1, u1), (t2, u2), (t3, u3))):
        return zero
    if any((t - u) % 2 for t, u in ((t1, u1), (t2, u2), (t3, u3))):
        return zero
    if (t1 + t2 + t3) % 2:
        return zero
    a, b, c = (t1 + t2 - t3) // 2, (t1 - t2 + t3) // 2, (-t1 + t2 + t3) // 2
    if a < 0 or b < 0 or c < 0:
        return zero
    j1m, j1p = (t1 - u1) // 2, (t1 + u1) // 2
    j2m, j2p = (t2 - u2) // 2, (t2 + u2) // 2
    j3m, j3p = (t3 - u3) // 2, (t3 + u3) // 2
    big = (t1 + t2 + t3) // 2 + 1
    # sum_k (-1)^k / [k! (k-b1)! (k-b2)! (c1-k)! (c2-k)! (c3-k)!]
    b1 = (t1 + u2 - t3) // 2  # j1 + m2 - j3
    b2 = (t2 - u1 - t3) // 2  # j2 - m1 - j3
    c1, c2, c3 = a, j1m, j2p
    kmin, kmax = max(0, b1, b2), min(c1, c2, c3)
    if kmin > kmax:
        return zero

    def ratio(k: int) -> tuple[int, int]:
        return -(c1 - k) * (c2 - k) * (c3 - k), (k + 1) * (k + 1 - b1) * (k + 1 - b2)

    first = math.prod(
        math.factorial(v) for v in (kmin, kmin - b1, kmin - b2, c1 - kmin, c2 - kmin)
    ) * math.factorial(c3 - kmin)
    total = _hyper_sum(kmin, kmax, ratio) / first
    total *= _sign(kmin + (t1 - t2 - u3) // 2)
    return _Surd(total, (a, b, c, j1m, j1p, j2m, j2p, j3m, j3p), (big,))


def _triangle(ta: int, tb: int, tc: int) -> bool:
    return (ta + tb + tc) % 2 == 0 and abs(ta - tb) <= tc <= ta + tb


def _delta(ta: int, tb: int, tc: int) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Factorials of the triangle coefficient Δ(a, b, c)² (doubled arguments)."""
    return (
        ((ta + tb - tc) // 2, (ta - tb + tc) // 2, (-ta + tb + tc) // 2),
        ((ta + tb + tc) // 2 + 1,),
    )


def _six_j(t1: int, t2: int, t3: int, t4: int, t5: int, t6: int) -> _Surd:
    """6j symbol {j1 j2 j3; j4 j5 j6} from doubled arguments."""
    triads = ((t1, t2, t3), (t1, t5, t6), (t4, t2, t6), (t4, t5, t3))
    if not all(_triangle(*tri) for tri in triads):
        return _Surd(Fraction(0))
    alphas = [sum(tri) // 2 for tri in triads]
    betas = [(t1 + t2 + t4 + t5) // 2, (t2 + t3 + t5 + t6) // 2, (t3 + t1 + t6 + t4) // 2]
    kmin, kmax = max(alphas), min(betas)
    if kmin > kmax:
        return _Surd(Fraction(0))

    def ratio(k: int) -> tuple[int, int]:
        p = -(k + 2) * math.prod(bt - k for bt in betas)
        return p, math.prod(k + 1 - al for al in alphas)

    first = Fraction(
        math.factorial(kmin + 1),
        math.prod(math.factorial(kmin - al) for al in alphas)
        * math.prod(math.factorial(bt - kmin) for bt in betas),
    )
    total = _hyper_sum(kmin, kmax, ratio) * first * _sign(kmin)
    fnum: tuple[int, ...] = ()
    fden: tuple[int, ...] = ()
    for tri in triads:
        n, d = _delta(*tri)
        fnum += n
        fden += d
    return _Surd(total, fnum, fden)


def _finish(value: _Surd, exact: bool) -> Expr | float:
    return value.to_sympy() if exact else value.to_float()


# ---------------------------------------------------------------------------------------
# Public functions: 3j, 6j, Clebsch-Gordan.


@overload
def wigner_3j(
    j1: Spin,
    j2: Spin,
    j3: Spin,
    m1: Spin,
    m2: Spin,
    m3: Spin,
    /,
    *,
    exact: Literal[True] = ...,
) -> Expr: ...
@overload
def wigner_3j(
    j1: Spin,
    j2: Spin,
    j3: Spin,
    m1: Spin,
    m2: Spin,
    m3: Spin,
    /,
    *,
    exact: Literal[False],
) -> float: ...
@overload
def wigner_3j(
    j1: Spin, j2: Spin, j3: Spin, m1: Spin, m2: Spin, m3: Spin, /, *, exact: bool
) -> Expr | float: ...
def wigner_3j(
    j1: Spin, j2: Spin, j3: Spin, m1: Spin, m2: Spin, m3: Spin, /, *, exact: bool = True
) -> Expr | float:
    """
    Wigner 3j symbol ``(j1 j2 j3; m1 m2 m3)``.

    Computed with the Racah formula (DLMF 34.2.4) in exact integer arithmetic:

    ``(-1)^(j1-j2-m3) Δ(j1 j2 j3) sqrt(Π (jk+mk)! (jk-mk)!) Σ_k (-1)^k / [k! (j3-j2+k+m1)!
    (j3-j1+k-m2)! (j1+j2-j3-k)! (j1-k-m1)! (j2-k+m2)!]``.

    Args:
        j1, j2, j3 (int, half-integer): Positional-only. Non-negative integers or
            half-integers (``Fraction(1, 2)``, ``sympy.S(1)/2`` or ``0.5``).
        m1, m2, m3 (int, half-integer): Positional-only. The projections.
        exact (bool): Keyword-only. If True (default), return an exact sympy number
            ``Rational * sqrt(integer)``; if False, a float (rounded once from the
            exact value, accurate for any ``j``, at the cost of the exact sum: about
            2 s at ``j = 10^4``, see "Cost" in the module documentation).

    Returns:
        A sympy number, or a float if ``exact=False``. Zero when a selection rule is
        violated (``m1 + m2 + m3 != 0``, ``|mk| > jk``, ``jk - mk`` not an integer,
        the triangle inequality or ``j1 + j2 + j3`` not an integer).

    Raises:
        ValueError: if a ``j`` is negative or above ``2**29 - 1``, or an argument is not a
            multiple of 1/2.
        TypeError: if an argument is not a number (or is a bool or a non-scalar array).

    Examples:
        >>> wigner_3j(1, 1, 0, 0, 0, 0)
        -sqrt(3)/3
        >>> wigner_3j(2, 6, 4, 0, 0, 0)
        sqrt(715)/143
        >>> from fractions import Fraction
        >>> half = Fraction(1, 2)
        >>> wigner_3j(half, half, 1, half, -half, 0)
        sqrt(6)/6
        >>> wigner_3j(1, 1, 1, 1, 1, 1)
        0
        >>> wigner_3j(1000, 1000, 1000, 0, 0, 0, exact=False)
        0.000605958124383
    """
    tj = [_twice_j(v, n) for v, n in ((j1, "j1"), (j2, "j2"), (j3, "j3"))]
    tm = [_twice(v, n) for v, n in ((m1, "m1"), (m2, "m2"), (m3, "m3"))]
    exact = _check_bool(exact, "exact")
    return _finish(_three_j(*tj, *tm), exact)


@overload
def wigner_6j(
    j1: Spin,
    j2: Spin,
    j3: Spin,
    j4: Spin,
    j5: Spin,
    j6: Spin,
    /,
    *,
    exact: Literal[True] = ...,
) -> Expr: ...
@overload
def wigner_6j(
    j1: Spin,
    j2: Spin,
    j3: Spin,
    j4: Spin,
    j5: Spin,
    j6: Spin,
    /,
    *,
    exact: Literal[False],
) -> float: ...
@overload
def wigner_6j(
    j1: Spin, j2: Spin, j3: Spin, j4: Spin, j5: Spin, j6: Spin, /, *, exact: bool
) -> Expr | float: ...
def wigner_6j(
    j1: Spin, j2: Spin, j3: Spin, j4: Spin, j5: Spin, j6: Spin, /, *, exact: bool = True
) -> Expr | float:
    """
    Wigner 6j symbol ``{j1 j2 j3; j4 j5 j6}``.

    Computed with the Racah formula (DLMF 34.4.2) in exact integer arithmetic:
    ``Δ(j1 j2 j3) Δ(j1 j5 j6) Δ(j4 j2 j6) Δ(j4 j5 j3) Σ_t (-1)^t (t+1)! / [Π_i (t-α_i)!
    Π_k (β_k-t)!]`` with ``α`` the sums of the four triads and ``β`` the sums
    ``j1+j2+j4+j5``, ``j2+j3+j5+j6``, ``j3+j1+j6+j4``.

    Args:
        j1, j2, j3, j4, j5, j6 (int, half-integer): Positional-only. Non-negative
            integers or half-integers.
        exact (bool): Keyword-only. If True (default), return an exact sympy number;
            if False, a float (rounded from the exact value; see "Cost" in the module
            documentation for large ``j``).

    Returns:
        A sympy number, or a float if ``exact=False``. Zero unless each of the triads
        ``(j1, j2, j3)``, ``(j1, j5, j6)``, ``(j4, j2, j6)`` and ``(j4, j5, j3)``
        satisfies the triangle inequality and has an integer sum.

    Raises:
        ValueError: if a ``j`` is negative or above ``2**29 - 1``, or is not a multiple
            of 1/2.
        TypeError: if an argument is not a number (or is a bool or a non-scalar array).

    Examples:
        >>> wigner_6j(1, 1, 1, 1, 1, 1)
        1/6
        >>> wigner_6j(3, 3, 3, 3, 3, 3)
        -1/14
        >>> wigner_6j(5, 5, 5, 5, 5, 5)
        1/52
        >>> wigner_6j(1, 1, 1, 1, 1, 3)
        0
    """
    t = [_twice_j(v, f"j{i}") for i, v in enumerate((j1, j2, j3, j4, j5, j6), start=1)]
    exact = _check_bool(exact, "exact")
    return _finish(_six_j(*t), exact)


def _clebsch_gordan(t1: int, u1: int, t2: int, u2: int, tj: int, um: int) -> _Surd:
    value = _three_j(t1, t2, tj, u1, u2, -um)
    if value.is_zero():
        return value
    value.coef *= _sign((t1 - t2 + um) // 2)
    value.inum += (tj + 1,)
    return value


@overload
def clebsch_gordan(
    j1: Spin,
    m1: Spin,
    j2: Spin,
    m2: Spin,
    J: Spin,
    M: Spin,
    /,
    *,
    exact: Literal[True] = ...,
) -> Expr: ...
@overload
def clebsch_gordan(
    j1: Spin,
    m1: Spin,
    j2: Spin,
    m2: Spin,
    J: Spin,
    M: Spin,
    /,
    *,
    exact: Literal[False],
) -> float: ...
@overload
def clebsch_gordan(
    j1: Spin, m1: Spin, j2: Spin, m2: Spin, J: Spin, M: Spin, /, *, exact: bool
) -> Expr | float: ...
def clebsch_gordan(
    j1: Spin, m1: Spin, j2: Spin, m2: Spin, J: Spin, M: Spin, /, *, exact: bool = True
) -> Expr | float:
    """
    Clebsch-Gordan coefficient ``<j1 m1 j2 m2 | J M>``.

    ``<j1 m1 j2 m2 | J M> = (-1)^(j1-j2+M) sqrt(2J+1) (j1 j2 J; m1 m2 -M)``, in the
    Condon-Shortley phase convention of angular momentum theory (the coefficient
    ``<j1 j1 j2 (J-j1) | J J>`` is positive). Note the argument order, which follows the
    bra-ket notation: ``sympy.physics.wigner.clebsch_gordan(j1, j2, J, m1, m2, M)`` is
    ``clebsch_gordan(j1, m1, j2, m2, J, M)``.

    The coefficients couple *angular momentum states*. When they are used with the
    spherical harmonics of this package, which have no Condon-Shortley phase
    (``Y_lib = (-1)^m Y_CS``), the coupled combination
    ``Σ <l1 m1 l2 m2 | L M> Y_l1^m1 Y_l2^m2`` is ``(-1)^M`` times the one built from the
    Condon-Shortley harmonics.

    Args:
        j1, m1, j2, m2, J, M (int, half-integer): Positional-only. The angular momenta
            (non-negative) and their projections.
        exact (bool): Keyword-only. If True (default), return an exact sympy number;
            if False, a float (rounded from the exact value; see "Cost" in the module
            documentation for large ``j``).

    Returns:
        A sympy number, or a float if ``exact=False``. Zero when a selection rule is
        violated (``m1 + m2 != M``, ``|m| > j``, the triangle inequality...).

    Raises:
        ValueError: if a ``j`` is negative or above ``2**29 - 1``, or an argument is not a
            multiple of 1/2.
        TypeError: if an argument is not a number (or is a bool or a non-scalar array).

    Examples:
        >>> from sympy import S
        >>> clebsch_gordan(S(1)/2, S(1)/2, S(1)/2, -S(1)/2, 1, 0)
        sqrt(2)/2
        >>> clebsch_gordan(S(1)/2, S(1)/2, S(1)/2, -S(1)/2, 0, 0)
        sqrt(2)/2
        >>> clebsch_gordan(1, 1, 1, -1, 2, 0)
        sqrt(6)/6
        >>> clebsch_gordan(1, 0, 1, 0, 1, 0)
        0
    """
    t1, t2, tj = _twice_j(j1, "j1"), _twice_j(j2, "j2"), _twice_j(J, "J")
    u1, u2, um = _twice(m1, "m1"), _twice(m2, "m2"), _twice(M, "M")
    exact = _check_bool(exact, "exact")
    return _finish(_clebsch_gordan(t1, u1, t2, u2, tj, um), exact)


# ---------------------------------------------------------------------------------------
# Gaunt coefficients.


def _complex_gaunt(l1: int, l2: int, l3: int, m1: int, m2: int, m3: int) -> _Surd:
    """``∫ Y_l1^m1 Y_l2^m2 Y_l3^m3 dΩ`` times ``sqrt(π)`` (the ``1/sqrt(π)`` is apart)."""
    zero = _Surd(Fraction(0))
    if (l1 + l2 + l3) % 2 or m1 + m2 + m3 != 0:
        return zero
    if abs(m1) > l1 or abs(m2) > l2 or abs(m3) > l3:
        return zero
    if not abs(l1 - l2) <= l3 <= l1 + l2:
        return zero
    w0 = _three_j(2 * l1, 2 * l2, 2 * l3, 0, 0, 0)
    wm = _three_j(2 * l1, 2 * l2, 2 * l3, 2 * m1, 2 * m2, 2 * m3)
    if wm.is_zero():
        return zero
    value = w0 * wm
    value.inum += (2 * l1 + 1, 2 * l2 + 1, 2 * l3 + 1)
    value.iden += (4,)
    return value


def _real_to_complex(m: int) -> list[tuple[int, int, int]]:
    """``S^m = 2^(-1/2 if m else 0) Σ (re + i im) Y^μ`` as ``[(μ, re, im), ...]``.

    ``S^m = (Y^m + (-1)^m Y^-m)/sqrt2`` (m > 0), ``Y^0`` (m = 0) and
    ``S^m = (-i Y^|m| + i (-1)^m Y^-|m|)/sqrt2`` (m < 0), with the library's ``Y``.
    """
    if m == 0:
        return [(0, 1, 0)]
    a, s = abs(m), _sign(m)
    if m > 0:
        return [(a, 1, 0), (-a, s, 0)]
    return [(a, 0, -1), (-a, 0, s)]


def _real_gaunt_terms(
    l1: int, l2: int, l3: int, m1: int, m2: int, m3: int
) -> list[tuple[int, int, _Surd]]:
    """Nonzero terms ``(re, im, G)`` of ``Σ U1 U2 U3 G(μ1, μ2, μ3)`` (no ``2^(-k/2)``)."""
    terms = []
    for mu1, r1, i1 in _real_to_complex(m1):
        for mu2, r2, i2 in _real_to_complex(m2):
            mu3 = -mu1 - mu2
            for mu, r3, i3 in _real_to_complex(m3):
                if mu != mu3:
                    continue
                re12, im12 = r1 * r2 - i1 * i2, r1 * i2 + i1 * r2
                re, im = re12 * r3 - im12 * i3, re12 * i3 + im12 * r3
                g = _complex_gaunt(l1, l2, l3, mu1, mu2, mu3)
                if not g.is_zero():
                    terms.append((re, im, g))
    return terms


def _real_gaunt(
    l1: int, l2: int, l3: int, m1: int, m2: int, m3: int, exact: bool
) -> Expr | float:
    k = sum(1 for m in (m1, m2, m3) if m != 0)
    terms = _real_gaunt_terms(l1, l2, l3, m1, m2, m3)
    if not exact:
        total = sum(complex(re, im) * g.to_float() for re, im, g in terms)
        return complex(total).real * 2.0 ** (-k / 2) / _SQRT_PI
    groups: dict[int, list[Fraction]] = {}
    for re, im, g in terms:
        c, u = g.canonical()
        acc = groups.setdefault(u, [Fraction(0), Fraction(0)])
        acc[0] += re * c
        acc[1] += im * c
    result: Expr = S.Zero
    for u, (re_c, im_c) in groups.items():
        if im_c != 0:  # pragma: no cover - the integrand is real
            raise AssertionError("real Gaunt coefficient with an imaginary part")
        if re_c == 0:
            continue
        # re_c sqrt(u) 2^(-k/2), with u squarefree.
        c, v = re_c / 2 ** (k // 2), u
        if k % 2:
            c, v = c / 2, 2 * v
            if v % 4 == 0:
                c, v = c * 2, v // 4
        result += _sympy_surd(c, v)
    return result / sqrt(pi)


@overload
def gaunt(
    l1: SupportsIndex,
    l2: SupportsIndex,
    l3: SupportsIndex,
    m1: SupportsIndex,
    m2: SupportsIndex,
    m3: SupportsIndex,
    /,
    *,
    exact: Literal[True] = ...,
    csphase: bool = ...,
    real: bool = ...,
    conjugate_third: bool = ...,
) -> Expr: ...
@overload
def gaunt(
    l1: SupportsIndex,
    l2: SupportsIndex,
    l3: SupportsIndex,
    m1: SupportsIndex,
    m2: SupportsIndex,
    m3: SupportsIndex,
    /,
    *,
    exact: Literal[False],
    csphase: bool = ...,
    real: bool = ...,
    conjugate_third: bool = ...,
) -> float: ...
@overload
def gaunt(
    l1: SupportsIndex,
    l2: SupportsIndex,
    l3: SupportsIndex,
    m1: SupportsIndex,
    m2: SupportsIndex,
    m3: SupportsIndex,
    /,
    *,
    exact: bool,
    csphase: bool = ...,
    real: bool = ...,
    conjugate_third: bool = ...,
) -> Expr | float: ...
def gaunt(
    l1: SupportsIndex,
    l2: SupportsIndex,
    l3: SupportsIndex,
    m1: SupportsIndex,
    m2: SupportsIndex,
    m3: SupportsIndex,
    /,
    *,
    exact: bool = True,
    csphase: bool = False,
    real: bool = False,
    conjugate_third: bool = False,
) -> Expr | float:
    """
    Gaunt coefficient: the integral of three spherical harmonics over the unit sphere.

    By default the complex Gaunt coefficient

    ``∫ Y_l1^m1 Y_l2^m2 Y_l3^m3 dΩ = sqrt((2l1+1)(2l2+1)(2l3+1)/(4π))
    (l1 l2 l3; 0 0 0) (l1 l2 l3; m1 m2 m3)``

    with the orthonormal harmonics of :func:`~polyharmonics.spherical_harmonic` (no
    complex conjugate). It vanishes unless ``m1 + m2 + m3 = 0``, ``l1 + l2 + l3`` is even
    and ``(l1, l2, l3)`` satisfies the triangle inequality. Because ``m1 + m2 + m3 = 0``,
    the Condon-Shortley phase ``(-1)^(m1+m2+m3)`` cancels: the value is the same with the
    library's harmonics and with the Condon-Shortley ones (``csphase`` has no effect),
    and equals ``sympy.physics.wigner.gaunt``.

    With ``conjugate_third=True`` the third harmonic is conjugated:
    ``∫ Y_l1^m1 Y_l2^m2 conj(Y_l3^m3) dΩ``, the coefficient of ``Y_l3^m3`` in the
    expansion of ``Y_l1^m1 Y_l2^m2``. Since ``conj(Y_l^m) = (-1)^m Y_l^-m``, it is
    ``(-1)^m3 gaunt(l1, l2, l3, m1, m2, -m3)`` and vanishes unless ``m1 + m2 = m3``; it
    does not depend on the Condon-Shortley phase either.

    With ``real=True`` it is the real Gaunt coefficient ``∫ S_l1^m1 S_l2^m2 S_l3^m3 dΩ`` of
    the orthonormal real harmonics of :func:`~polyharmonics.real_spherical_harmonic`
    (``sqrt(2) Re Y_l^m``, ``Y_l^0``, ``sqrt(2) Im Y_l^|m|``), obtained from the complex
    coefficients through the unitary change of basis (Homeier and Steinborn 1996). It
    vanishes unless ``|m3|`` is ``|m1| + |m2|`` or ``||m1| - |m2||`` (in some order) and
    an even number of the orders are negative. With ``csphase=True`` the harmonics
    ``(-1)^m S_l^m`` are integrated instead (a factor ``(-1)^(m1+m2+m3)``, which is
    always 1 for a nonzero value). The value equals
    ``sympy.physics.wigner.real_gaunt``. The real harmonics are real, so
    ``conjugate_third`` has no effect.

    Args:
        l1, l2, l3 (int): Positional-only. The degrees (non-negative integers).
        m1, m2, m3 (int): Positional-only. The orders (``|mk| > lk`` gives 0).
        exact (bool): Keyword-only. If True (default), return an exact sympy number
            ``Rational * sqrt(integer) / sqrt(pi)``; if False, a float (rounded from
            the exact value; see "Cost" in the module documentation for large
            degrees).
        csphase (bool): Keyword-only. Integrate the harmonics with the Condon-Shortley
            phase ``(-1)^m``. Default False. It never changes the value (see above).
        real (bool): Keyword-only. If True, integrate real harmonics. Default False.
        conjugate_third (bool): Keyword-only. If True, conjugate the third harmonic.
            Default False.

    Returns:
        A sympy number, or a float if ``exact=False``.

    Raises:
        ValueError: if a degree is negative or above ``2**29 - 1``.
        TypeError: if a degree or order is not an integer, or an option is not a bool.

    Examples:
        >>> gaunt(1, 0, 1, 1, 0, -1)
        -1/(2*sqrt(pi))
        >>> gaunt(1, 0, 1, 1, 0, 1, conjugate_third=True)
        1/(2*sqrt(pi))
        >>> gaunt(1, 1, 2, 0, 0, 0)
        sqrt(5)/(5*sqrt(pi))
        >>> gaunt(1, 1, 2, 1, 1, -2)
        sqrt(30)/(10*sqrt(pi))
        >>> gaunt(1, 1, 1, 0, 0, 0)
        0
        >>> gaunt(1, 1, 2, 1, -1, 0, real=True)
        0
        >>> gaunt(1, 1, 2, 1, 1, 0, real=True)
        -sqrt(5)/(10*sqrt(pi))
        >>> gaunt(1, 1, 2, -1, 1, -2, real=True)
        sqrt(15)/(10*sqrt(pi))
        >>> gaunt(10, 10, 20, 0, 0, 0, exact=False)
        0.229099268339113
    """
    ls = [_as_l(v, n) for v, n in ((l1, "l1"), (l2, "l2"), (l3, "l3"))]
    ms = [as_int(v, n) for v, n in ((m1, "m1"), (m2, "m2"), (m3, "m3"))]
    exact = _check_bool(exact, "exact")
    csphase = check_csphase(csphase)
    real = check_real(real)
    conjugate_third = _check_bool(conjugate_third, "conjugate_third")
    if real:
        value = _real_gaunt(ls[0], ls[1], ls[2], ms[0], ms[1], ms[2], exact)
        if csphase and sum(ms) % 2:  # pragma: no cover - the value is 0 then
            value = -value
        return value
    if conjugate_third:
        g = _complex_gaunt(ls[0], ls[1], ls[2], ms[0], ms[1], -ms[2])
        g.coef *= _sign(ms[2])
    else:
        g = _complex_gaunt(*ls, *ms)
    if exact:
        return g.to_sympy() / sqrt(pi)
    return g.to_float() / _SQRT_PI


# ---------------------------------------------------------------------------------------
# Products of spherical harmonics and of Legendre polynomials.


@overload
def product_expansion(
    n1: SupportsIndex,
    m1: SupportsIndex,
    n2: SupportsIndex,
    m2: SupportsIndex,
    /,
    *,
    real: bool = ...,
    exact: Literal[True] = ...,
) -> dict[tuple[int, int], Expr]: ...
@overload
def product_expansion(
    n1: SupportsIndex,
    m1: SupportsIndex,
    n2: SupportsIndex,
    m2: SupportsIndex,
    /,
    *,
    real: bool = ...,
    exact: Literal[False],
) -> dict[tuple[int, int], float]: ...
@overload
def product_expansion(
    n1: SupportsIndex,
    m1: SupportsIndex,
    n2: SupportsIndex,
    m2: SupportsIndex,
    /,
    *,
    real: bool = ...,
    exact: bool,
) -> dict[tuple[int, int], Expr] | dict[tuple[int, int], float]: ...
def product_expansion(
    n1: SupportsIndex,
    m1: SupportsIndex,
    n2: SupportsIndex,
    m2: SupportsIndex,
    /,
    *,
    real: bool = False,
    exact: bool = True,
) -> dict[tuple[int, int], Expr] | dict[tuple[int, int], float]:
    """
    Expansion of a product of two spherical harmonics in spherical harmonics.

    ``Y_n1^m1 Y_n2^m2 = Σ_L c_L Y_L^M`` with ``M = m1 + m2``, ``L`` from ``|n1 - n2|``
    to ``n1 + n2`` in steps of 2 (``|M| <= L``) and

    ``c_L = ∫ Y_n1^m1 Y_n2^m2 conj(Y_L^M) dΩ = gaunt(n1, n2, L, m1, m2, M,
    conjugate_third=True)``,

    for the orthonormal harmonics of :func:`~polyharmonics.spherical_harmonic`. The
    coefficients are the same with the Condon-Shortley harmonics (the phases
    ``(-1)^(m1+m2)`` and ``(-1)^M`` cancel). With ``real=True`` the product
    ``S_n1^m1 S_n2^m2`` of real harmonics is expanded in real harmonics ``S_L^M``,
    with the coefficients ``gaunt(n1, n2, L, m1, m2, M, real=True)`` (up to two orders
    ``M`` per degree).

    The result can be passed to :func:`~polyharmonics.synthesize` (with ``real=True``
    for real harmonics) to evaluate the series.

    Args:
        n1, m1, n2, m2 (int): Positional-only. Degrees (non-negative) and orders of the
            two factors.
        real (bool): Keyword-only. Expand a product of real harmonics. Default False.
        exact (bool): Keyword-only. If True (default) the coefficients are exact sympy
            numbers; if False, floats.

    Returns:
        A dict ``{(L, M): c}`` with the nonzero coefficients, sorted by ``(L, M)``
        (empty if a factor is identically 0, that is ``|m1| > n1`` or ``|m2| > n2``).

    Raises:
        ValueError: if a degree is negative or above ``2**29 - 1``.
        TypeError: if a degree or order is not an integer, or an option is not a bool.

    Examples:
        >>> product_expansion(1, 0, 1, 0)
        {(0, 0): 1/(2*sqrt(pi)), (2, 0): sqrt(5)/(5*sqrt(pi))}
        >>> product_expansion(1, 1, 1, -1)
        {(0, 0): -1/(2*sqrt(pi)), (2, 0): sqrt(5)/(10*sqrt(pi))}
        >>> c = product_expansion(1, 1, 1, 1, real=True)
        >>> list(c)
        [(0, 0), (2, 0), (2, 2)]
        >>> c[(2, 2)]
        sqrt(15)/(10*sqrt(pi))
    """
    a1, a2 = _as_l(n1, "n1"), _as_l(n2, "n2")
    b1, b2 = as_int(m1, "m1"), as_int(m2, "m2")
    real = check_real(real)
    exact = _check_bool(exact, "exact")
    out: dict[tuple[int, int], Expr | float] = {}
    if abs(b1) > a1 or abs(b2) > a2:
        return out
    degrees = range(abs(a1 - a2), a1 + a2 + 1, 2)
    if real:
        orders = sorted(
            {abs(b1) + abs(b2), -(abs(b1) + abs(b2))}
            | {abs(abs(b1) - abs(b2)), -abs(abs(b1) - abs(b2))}
        )
        for big_l in degrees:
            for big_m in orders:
                if abs(big_m) > big_l:
                    continue
                c = _real_gaunt(a1, a2, big_l, b1, b2, big_m, exact)
                if c != 0:
                    out[(big_l, big_m)] = c
        return out
    big_m = b1 + b2
    sign = _sign(big_m)
    for big_l in degrees:
        if abs(big_m) > big_l:
            continue
        g = _complex_gaunt(a1, a2, big_l, b1, b2, -big_m)
        if g.is_zero():
            continue
        g.coef *= sign
        out[(big_l, big_m)] = g.to_sympy() / sqrt(pi) if exact else g.to_float() / _SQRT_PI
    return out


def _adams(k: int) -> int:
    """Numerator of Adams' ``A(k) = (2k-1)!!/k! = binomial(2k, k)/2^k``."""
    return math.comb(2 * k, k)


@overload
def linearize_legendre(
    n1: SupportsIndex, n2: SupportsIndex, /, *, exact: Literal[True] = ...
) -> dict[int, Expr]: ...
@overload
def linearize_legendre(
    n1: SupportsIndex, n2: SupportsIndex, /, *, exact: Literal[False]
) -> dict[int, float]: ...
@overload
def linearize_legendre(
    n1: SupportsIndex, n2: SupportsIndex, /, *, exact: bool
) -> dict[int, Expr] | dict[int, float]: ...
def linearize_legendre(
    n1: SupportsIndex, n2: SupportsIndex, /, *, exact: bool = True
) -> dict[int, Expr] | dict[int, float]:
    """
    Linearization of a product of Legendre polynomials (Adams-Neumann formula).

    ``P_n1(x) P_n2(x) = Σ_L a_L P_L(x)``, ``L = n1 + n2 - 2r`` for
    ``r = 0, ..., min(n1, n2)``, with

    ``a_L = A(n1-r) A(r) A(n2-r) / A(n1+n2-r) (2L+1) / (2n1+2n2-2r+1)``,
    ``A(k) = (2k-1)!!/k!``

    (J. C. Adams 1878). Equivalently ``a_L = (2L+1) (n1 n2 L; 0 0 0)²``. All the
    coefficients are positive and they add up to 1 (the value at ``x = 1``).

    Args:
        n1, n2 (int): Positional-only. The degrees (non-negative integers).
        exact (bool): Keyword-only. If True (default) the coefficients are sympy
            ``Rational`` numbers; if False, floats.

    Returns:
        A dict ``{L: a_L}`` sorted by increasing ``L``.

    Raises:
        ValueError: if a degree is negative or above ``2**29 - 1``.
        TypeError: if a degree is not an integer or ``exact`` is not a bool.

    Examples:
        >>> linearize_legendre(1, 1)
        {0: 1/3, 2: 2/3}
        >>> linearize_legendre(2, 3)
        {1: 9/35, 3: 4/15, 5: 10/21}
    """
    a, b = _as_l(n1, "n1"), _as_l(n2, "n2")
    exact = _check_bool(exact, "exact")
    out: dict[int, Expr | float] = {}
    for r in range(min(a, b), -1, -1):
        big_l = a + b - 2 * r
        coef = Fraction(
            _adams(a - r) * _adams(r) * _adams(b - r) * (2 * big_l + 1),
            _adams(a + b - r) * (2 * a + 2 * b - 2 * r + 1),
        )
        # A(k) = C(2k,k)/2^k: the powers of 2 are 2^-(a-r+r+b-r) / 2^-(a+b-r) = 1.
        out[big_l] = Rational(coef.numerator, coef.denominator) if exact else float(coef)
    return out


#: Alias of :func:`product_expansion`: the expansion of ``Y_n1^m1 Y_n2^m2``.
spherical_harmonic_product = product_expansion
#: Alias of :func:`linearize_legendre`: the expansion of ``P_n1 P_n2``.
legendre_product = linearize_legendre
