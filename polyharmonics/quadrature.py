"""Quadrature on ``[-1, 1]`` and on the sphere, and orthogonality checks.

Gauss-Legendre
    :func:`gauss_legendre` returns the ``n`` nodes (the zeros of ``P_n``) and weights
    ``w_i = 2 / ((1 - x_i²) P_n'(x_i)²)`` of the rule that integrates exactly every
    polynomial of degree ``<= 2n - 1`` on ``[-1, 1]``. The default ``method="newton"``
    runs Newton's method on the library's own three-term recurrence, in the polar angle
    and on all the nodes at once, from Tricomi's asymptotic initial guesses; the nodes
    are within a few ulps of the exact zeros (checked against mpmath) for ``n`` up to
    several thousand, and the weights within about 2e-14 (relative): more accurate than
    ``scipy.special.roots_legendre``, whose weights are off by about 1e-8 for
    ``n = 1000``. ``method="exact"`` returns sympy numbers (radicals for ``n <= 5``,
    :class:`~sympy.polys.rootoftools.ComplexRootOf` beyond) and ``dps`` refines the
    nodes with mpmath to any precision.

Rules on the sphere
    A rule is a :class:`SphereQuadrature`: the polar angles θ, the azimuths φ and the
    weights (summing to 4π) of ``∫ f dΩ ≈ Σ w_i f(θ_i, φ_i)``, together with its
    ``degree``: every spherical polynomial of degree ``<= degree`` (every spherical
    harmonic ``Y_n^m`` with ``n <= degree``) is integrated exactly, up to rounding. A
    product of two harmonics of degrees ``n1`` and ``n2`` has degree ``n1 + n2``, so the
    inner products of all the harmonics of degree ``<= L`` need ``degree >= 2L``.

    :func:`sphere_grid` builds the tensor-product grids (2-D meshgrids) used for
    spherical harmonic transforms and :func:`sphere_quadrature` returns any rule as flat
    arrays of points:

    * ``"gl"``: ``(⌊d/2⌋+1)(d+1)`` points for degree ``d``; Gauss-Legendre nodes in
      ``cos θ`` times equispaced azimuths.
    * ``"dh"``: ``(2⌊d/2⌋+2)²`` points; the equiangular grid of Driscoll and Healy
      (north pole included).
    * ``"equiangular"``: ``(d+1)²`` points; Fejér's midpoint rule in θ (no point at
      the poles) times equispaced azimuths.
    * ``"lebedev"``: about ``(d+1)²/3`` points; the octahedral-symmetric rules of
      Lebedev and Laikov.
    * ``"fibonacci"``: ``npoints`` points (default ``(d+1)²``) with equal weights;
      *not* exact for any degree above 0.
    * ``"montecarlo"``: ``npoints`` uniformly distributed random points (seeded) with
      equal weights; *not* exact, error ``O(N^{-1/2})``.

Lebedev rules
    The rules of orders (degrees) 3, 5, ..., 31 are generated here from the
    Lebedev-Laikov generator tables (the orbits of the octahedral group: the 6 vertices,
    12 edge midpoints and 8 face centres of the octahedron and the 24- and 48-point
    orbits ``(l, l, m)``, ``(p, q, 0)`` and ``(r, s, t)``), so they need no optional
    dependency. The higher orders 35, 41, ..., 131 come from
    ``scipy.integrate.lebedev_rule`` (SciPy >= 1.15).
    The rules of orders 13, 25 and 27 have some negative weights, as published.

Inner products and orthogonality
    :func:`inner_product` computes ``<f, g> = ∫ conj(f) g dΩ`` (antilinear in the first
    argument, as :func:`numpy.vdot`), :func:`gram_matrix` the matrix of inner products
    of all the harmonics of degree ``<= L`` (the identity for the orthonormal ones) and
    :func:`check_orthogonality` compares it with its analytic value and returns an
    :class:`OrthogonalityReport`. :func:`quadrature_benchmark` tabulates the number of
    points and the error of each rule.

References: Golub & Welsch 1969; Tricomi 1950 and DLMF 18.16; Driscoll & Healy 1994
(Adv. Appl. Math. 15); Lebedev & Laikov 1999 (Doklady Math. 59); Swinbank & Purser
2006 (Fibonacci grids).
"""

from __future__ import annotations

import csv
import io
import math
import os
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import permutations, product
from typing import (
    Any,
    Callable,
    Iterator,
    Literal,
    NamedTuple,
    Sequence,
    SupportsIndex,
    TextIO,
    get_args,
    overload,
)

import numpy as np
from numpy.typing import NDArray

from ._mp import locked_workdps
from ._validation import as_bool, as_int
from .conventions import Norm, check_csphase, check_normalization, check_real

__all__ = [
    "GridKind",
    "SphereRule",
    "SphereQuadrature",
    "OrthogonalityReport",
    "BenchmarkRow",
    "QuadratureBenchmark",
    "gauss_legendre",
    "lebedev_orders",
    "sphere_grid",
    "sphere_quadrature",
    "inner_product",
    "gram_matrix",
    "check_orthogonality",
    "quadrature_benchmark",
]

#: Tensor-product grids of :func:`sphere_grid`.
GridKind = Literal["gl", "dh", "equiangular"]
#: Rules of :func:`sphere_quadrature`.
SphereRule = Literal["gl", "dh", "equiangular", "lebedev", "fibonacci", "montecarlo"]
_GRID_KINDS: tuple[str, ...] = get_args(GridKind)
_RULES: tuple[str, ...] = get_args(SphereRule)
_METHODS = ("newton", "exact", "scipy")
_FOUR_PI = 4.0 * math.pi
#: Relative Newton correction below which the iteration (quadratic) has converged.
_NEWTON_RTOL = 1e-10
#: Largest L whose unnormalized Gram matrix fits in float64: its largest entry is
#: 4π/(2L+1) (2L)!, about 5e305 for L = 85, and 172! overflows.
_UNNORMALIZED_MAX_L = 85


# --- Gauss-Legendre ---------------------------------------------------------------------


def _legendre_u(n: int, u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``P_n(x)`` and ``D_n = P_n(x) - P_{n-1}(x)`` as functions of ``u = 1 - x``.

    Bonnet's recurrence ``k P_k = (2k-1) x P_{k-1} - (k-1) P_{k-2}`` written for the
    differences (Reinsch's modification): ``k D_k = (k-1) D_{k-1} - (2k-1) u P_{k-1}``.
    With ``u = 2 sin²(θ/2)`` computed from θ it keeps full relative accuracy near
    ``x = 1``, where ``1 - x`` would cancel.
    """
    p = np.ones_like(u)
    d = -u
    p = p + d  # P_1 = 1 - u
    for k in range(2, n + 1):
        d = ((k - 1) * d - (2 * k - 1) * u * p) / k
        p = p + d
    return p, d


def _legendre_x(n: int, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``P_n(x)`` and ``P_{n-1}(x)`` by Bonnet's recurrence."""
    prev, curr = np.ones_like(x), x.copy()
    for k in range(2, n + 1):
        prev, curr = curr, ((2 * k - 1) * x * curr - (k - 1) * prev) / k
    return curr, prev


def _stieltjes(n: int, psi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """``f(ψ) ∝ P_n(sin ψ)`` and ``f'(ψ)`` from Stieltjes' series (for ``|ψ| < π/3``).

    ``P_n(cos θ) = M_n Σ_m C_m cos((n+m+1/2)θ - (m+1/2)π/2) / (2 sin θ)^(m+1/2)`` with
    ``C_0 = 1`` and ``C_m = C_{m-1} (m-1/2)² / (m (n+m+1/2))``, convergent for
    ``π/6 < θ < 5π/6``. With ``θ = π/2 - ψ`` the cosine is ``± cos((n+m+1/2)ψ)`` for
    even ``n`` and ``± sin((n+m+1/2)ψ)`` for odd ``n``; the constant factor ``± M_n`` is
    dropped (it does not move the zeros). The arguments ``(n+m+1/2) ψ`` are formed
    exactly as a sum of two doubles (Dekker's product), so ``f`` has an absolute error
    of a few eps and the zeros keep their relative accuracy near ``x = 0`` (Hale &
    Townsend 2013 use the same series for the interior nodes).
    """
    s = 2.0 * np.cos(psi)
    tan = np.tan(psi)
    # Dekker's split ψ = hi + lo with a 26-bit hi: (n+m+1/2) has at most 26 bits for
    # n < 2^24, so (n+m+1/2) hi and (n+m+1/2) lo are exact.
    t = 134217729.0 * psi
    hi = t - (t - psi)
    lo = psi - hi
    f = np.zeros_like(psi)
    df = np.zeros_like(psi)
    coef = 1.0
    power = 1.0 / np.sqrt(s)  # s^-(m+1/2)
    for m in range(1000):
        freq = n + m + 0.5
        arg = freq * psi
        err = (freq * hi - arg) + freq * lo  # freq ψ = arg + err exactly
        sin_a, cos_a = np.sin(arg), np.cos(arg)
        if n % 2:
            g, dg = sin_a + cos_a * err, cos_a
        else:
            g, dg = cos_a - sin_a * err, -sin_a
        f += coef * g * power
        df += coef * (freq * dg + (m + 0.5) * tan * g) * power
        coef *= (m + 0.5) ** 2 / ((m + 1) * (n + m + 1.5))
        power = power / s
        if coef * float(np.max(power)) < 2.0**-64:
            break
    return f, df


def _stieltjes_polish(n: int, x: np.ndarray) -> np.ndarray:
    """Newton's method in ``ψ = asin x`` on Stieltjes' series for nodes ``0 < x < 0.75``."""
    psi = np.arcsin(x)
    for _ in range(10):
        f, df = _stieltjes(n, psi)
        step = f / df
        psi = psi - step
        if np.max(np.abs(step) / psi) <= _NEWTON_RTOL:
            break
    f, df = _stieltjes(n, psi)
    # last correction in x itself: sin ψ + cos ψ δψ (no rounding of ψ + δψ)
    return np.sin(psi) - np.cos(psi) * (f / df)


@lru_cache(maxsize=64)
def _gl_newton(n: int) -> tuple[np.ndarray, np.ndarray]:
    """Nodes (ascending) and weights of the ``n``-point Gauss-Legendre rule (float64)."""
    if n == 1:
        return np.zeros(1), np.full(1, 2.0)
    half = n // 2
    k = np.arange(1, half + 1, dtype=float)
    # Tricomi's initial guesses (DLMF 18.16.6 and the next term of the expansion)
    theta = math.pi * (k - 0.25) / (n + 0.5)
    sin2 = np.sin(theta) ** 2
    x0 = (1.0 - (n - 1) / (8.0 * n**3) - (39.0 - 28.0 / sin2) / (384.0 * n**4)) * np.cos(
        theta
    )
    theta = np.arccos(np.clip(x0, -1.0, 1.0))
    # Newton's method on f(θ) = P_n(cos θ): f'(θ) = -n (P_{n-1} - x P_n) / sin θ and
    # P_{n-1} - x P_n = u P_n - D_n (no cancellation near the poles).
    # The convergence is quadratic (rel_{k+1} ~ rel_k²), so the step that brings the
    # relative correction below 1e-10 already lands at rounding level. A tolerance of a
    # few eps would never be met for some large n: there the correction of the node
    # nearest the pole stalls at ~2 eps (rounding noise of the recurrence).
    for _ in range(100):
        u = 2.0 * np.sin(0.5 * theta) ** 2
        p, d = _legendre_u(n, u)
        delta = p * np.sin(theta) / (n * (u * p - d))
        theta = theta + delta
        if np.max(np.abs(delta) / theta) <= _NEWTON_RTOL:
            break
    u = 2.0 * np.sin(0.5 * theta) ** 2
    p, d = _legendre_u(n, u)
    theta = theta + p * np.sin(theta) / (n * (u * p - d))  # final polishing step
    u = 2.0 * np.sin(0.5 * theta) ** 2
    p, d = _legendre_u(n, u)
    sin_t = np.sin(theta)
    nodes = np.cos(theta)
    weights = 2.0 * (sin_t / (n * (u * p - d))) ** 2
    # Away from the poles, cos θ has an absolute, not a relative, error of an ulp, and
    # the recurrence evaluates P_n with an absolute error of about eps sqrt(n), which
    # moves the nodes near x = 0 by several ulps (relative). Polish them in ψ = asin x
    # with Stieltjes' series instead, and use 1 - x² for their weights.
    central = nodes < 0.75
    if np.any(central):
        xc = _stieltjes_polish(n, nodes[central])
        pn, pm = _legendre_x(n, xc)
        nodes[central] = xc
        weights[central] = 2.0 * (1.0 - xc * xc) / (n * (pm - xc * pn)) ** 2
    if n % 2:
        _, pm = _legendre_x(n, np.zeros(1))
        mid_w = 2.0 / (n * pm) ** 2
        nodes_all = np.concatenate([-nodes, [0.0], nodes[::-1]])
        weights_all = np.concatenate([weights, mid_w, weights[::-1]])
    else:
        nodes_all = np.concatenate([-nodes, nodes[::-1]])
        weights_all = np.concatenate([weights, weights[::-1]])
    nodes_all.flags.writeable = False
    weights_all.flags.writeable = False
    return nodes_all, weights_all


def _gl_mpmath(n: int, dps: int) -> tuple[list[Any], list[Any]]:
    """Gauss-Legendre rule refined with mpmath to ``dps`` digits."""
    import mpmath

    seeds, _ = _gl_newton(n)
    nodes: list[Any] = []
    weights: list[Any] = []
    with locked_workdps(dps + 15):
        tol = mpmath.mpf(10) ** (-(dps + 8))
        for i in range((n + 1) // 2):
            xi = mpmath.mpf(float(seeds[n - 1 - i]))
            for _ in range(100):
                if n == 1:
                    pn, pm = xi, mpmath.mpf(1)
                else:
                    pm, pn = mpmath.mpf(1), xi
                    for k in range(2, n + 1):
                        pm, pn = pn, ((2 * k - 1) * xi * pn - (k - 1) * pm) / k
                dx = pn * (1 - xi * xi) / (n * (pm - xi * pn))
                xi -= dx
                if abs(dx) <= tol:
                    break
            if n == 1:
                pn, pm = xi, mpmath.mpf(1)
            else:
                pm, pn = mpmath.mpf(1), xi
                for k in range(2, n + 1):
                    pm, pn = pn, ((2 * k - 1) * xi * pn - (k - 1) * pm) / k
            nodes.append(xi)
            weights.append(2 * (1 - xi * xi) / (n * (pm - xi * pn)) ** 2)
    with locked_workdps(dps):
        if n % 2:
            nodes[-1] = mpmath.mpf(0)
        pos_nodes = [+v for v in nodes]
        pos_weights = [+v for v in weights]
        neg_nodes = [-v for v in pos_nodes]
    mirror = slice(None, None, -1) if n % 2 == 0 else slice(-2, None, -1)
    all_nodes = neg_nodes + pos_nodes[mirror]
    all_weights = pos_weights + pos_weights[mirror]
    return all_nodes, all_weights


@lru_cache(maxsize=16)
def _gl_exact(n: int) -> tuple[tuple[Any, ...], tuple[Any, ...]]:
    """Exact nodes and weights (sympy numbers)."""
    from sympy import Poly, invert, radsimp, real_roots, rem, roots, simplify

    from .legendre_polynomials import legendre
    from .symbols import x

    poly = Poly(legendre(n), x)
    # w(x) = 2 / ((1 - x²) P_n'(x)²) reduced modulo P_n to a polynomial W of degree < n
    # with rational coefficients (the denominator has no common root with P_n), so that
    # w_i = W(x_i) exactly.
    den = Poly((1 - x**2), x) * poly.diff(x) ** 2
    w_poly = rem(2 * invert(den, poly), poly)
    if n <= 5:
        nodes = sorted(roots(poly, multiple=True), key=lambda r: float(r))
        weights = [radsimp(simplify(w_poly.as_expr().subs(x, r))) for r in nodes]
    else:
        nodes = real_roots(poly)
        weights = [w_poly.as_expr().subs(x, r) for r in nodes]
    return tuple(nodes), tuple(weights)


def _gl_scipy(n: int) -> tuple[np.ndarray, np.ndarray]:
    try:
        from scipy.special import roots_legendre
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            'method="scipy" needs SciPy: pip install "polyharmonics[scipy]"'
        ) from exc
    nodes, weights = roots_legendre(n)
    return np.asarray(nodes, dtype=float), np.asarray(weights, dtype=float)


@overload
def gauss_legendre(
    n: SupportsIndex,
    /,
    *,
    method: Literal["newton", "scipy"] = ...,
    dps: None = ...,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
@overload
def gauss_legendre(
    n: SupportsIndex, /, *, method: Literal["exact"], dps: None = ...
) -> tuple[list[Any], list[Any]]: ...
@overload
def gauss_legendre(
    n: SupportsIndex, /, *, method: Literal["newton"] = ..., dps: int
) -> tuple[list[Any], list[Any]]: ...
@overload
def gauss_legendre(
    n: SupportsIndex, /, *, method: str = ..., dps: int | None = ...
) -> tuple[Any, Any]: ...
def gauss_legendre(
    n: SupportsIndex, /, *, method: str = "newton", dps: int | None = None
) -> tuple[Any, Any]:
    """
    Nodes and weights of the ``n``-point Gauss-Legendre quadrature on ``[-1, 1]``.

    ``Σ w_i p(x_i) = ∫_{-1}^{1} p(x) dx`` for every polynomial ``p`` of degree
    ``<= 2n - 1``. The nodes are the zeros of ``P_n`` in increasing order and the
    weights are ``w_i = 2 / ((1 - x_i²) P_n'(x_i)²)``.

    Args:
        n (int): Positional-only. The number of nodes (>= 1).
        method (str): Keyword-only.

            * ``"newton"`` (default): Newton's method on the three-term recurrence of
              ``P_n``, iterating in the polar angle θ (``x = cos θ``) from Tricomi's
              initial guesses, for all the nodes at once (O(n²) operations, about five
              passes of the recurrence; a few seconds for ``n = 20000``). The nodes with
              ``|x| < 0.75`` are then polished with Stieltjes' asymptotic series in
              ``ψ = asin x``, which keeps their relative accuracy near ``x = 0``. The
              nodes are symmetric (the middle one is exactly 0 for odd ``n``). Compared
              with mpmath, every node is within 1 ulp (relative) for ``n`` up to 5000
              and the weights within about 2e-14 (relative).
            * ``"exact"``: exact sympy numbers. Radicals for ``n <= 5`` and
              ``CRootOf`` objects (exact real algebraic numbers that evaluate to any
              precision with ``evalf``) for ``n > 5``; the weights are polynomials
              with rational coefficients in the nodes. Slow for large ``n``.
            * ``"scipy"``: ``scipy.special.roots_legendre`` (needs SciPy).
        dps (int, None): Keyword-only. With ``method="newton"``, refine the nodes with
            mpmath and return lists of ``mpmath.mpf`` correct to ``dps`` decimal
            digits. Do the arithmetic with them inside ``mpmath.workdps(dps)``: at the
            default mpmath precision (15 digits) the results are rounded to it.

    Returns:
        A tuple ``(nodes, weights)``: two float arrays of length ``n``, or two lists
        of sympy numbers (``method="exact"``) or of mpmath numbers (``dps``).

    Raises:
        ValueError: If ``n < 1``, ``method`` is unknown or ``dps`` is given with a
            method other than ``"newton"``.

    Examples:
        >>> nodes, weights = gauss_legendre(3)
        >>> nodes
        array([-0.77459667,  0.        ,  0.77459667])
        >>> weights
        array([0.55555556, 0.88888889, 0.55555556])
        >>> gauss_legendre(3, method="exact")
        ([-sqrt(15)/5, 0, sqrt(15)/5], [5/9, 8/9, 5/9])
        >>> x, w = gauss_legendre(10)
        >>> abs(float(w @ x**18) - 2 / 19) < 1e-15  # exact for degree <= 2n - 1 = 19
        True
        >>> import mpmath
        >>> nodes, weights = gauss_legendre(2, dps=30)
        >>> with mpmath.workdps(30):
        ...     bool(abs(nodes[1] - 1 / mpmath.sqrt(3)) < mpmath.mpf(10) ** -29)
        True
    """
    n = as_int(n, "n")
    if n < 1:
        raise ValueError(f"n must be at least 1, got {n}")
    if method not in _METHODS:
        raise ValueError(
            f"method must be one of {', '.join(map(repr, _METHODS))}, got {method!r}"
        )
    if dps is not None:
        dps = as_int(dps, "dps")
        if dps < 1:
            raise ValueError(f"dps must be at least 1, got {dps}")
        if method != "newton":
            raise ValueError('dps is only supported with method="newton"')
        return _gl_mpmath(n, dps)
    if method == "exact":
        nodes, weights = _gl_exact(n)
        return list(nodes), list(weights)
    if method == "scipy":
        return _gl_scipy(n)
    nodes_f, weights_f = _gl_newton(n)
    return nodes_f.copy(), weights_f.copy()


# --- Lebedev ----------------------------------------------------------------------------

# Generators of the Lebedev-Laikov rules of orders 3, ..., 31 (Lebedev & Laikov 1999;
# the same values as the C code of D. Laikov and ``scipy.integrate.lebedev_rule``). Each
# entry is (orbit, free coordinates, weight); the weights are already multiplied by 4π.
#   a1: (1, 0, 0) and its 6 images; a2: (1, 1, 0)/sqrt(2), 12 points;
#   a3: (1, 1, 1)/sqrt(3), 8 points; b: (l, l, m), 24 points; c: (p, q, 0), 24 points;
#   d: (r, s, t), 48 points (all the permutations and sign changes).
# fmt: off
_LEBEDEV_TABLE: dict[int, tuple[tuple[str, tuple[float, ...], float], ...]] = {
    3: (  # 6 points
        ("a1", (), 2.094395102393196),
    ),
    5: (  # 14 points
        ("a1", (), 0.8377580409572781),
        ("a3", (), 0.9424777960769379),
    ),
    7: (  # 26 points
        ("a1", (), 0.5983986006837702),
        ("a2", (), 0.4787188805470161),
        ("a3", (), 0.4039190554615448),
    ),
    9: (  # 38 points
        ("a1", (), 0.11967972013675403),
        ("a3", (), 0.4039190554615448),
        ("c", (0.8880738339771153, 0.4597008433809831), 0.35903916041026207),
    ),
    11: (  # 50 points
        ("a1", (), 0.1595729601823387),
        ("a2", (), 0.2836852625463799),
        ("a3", (), 0.2650718801466388),
        ("b", (0.3015113445777636, 0.9045340337332909), 0.2535056108973113),
    ),
    13: (  # 74 points
        ("a1", (), 0.006447392330599543),
        ("a2", (), 0.20865289186971622),
        ("a3", (), -0.37178913059528557),
        ("b", (0.4803844614152614, 0.7337993857053428), 0.3339664677183728),
        ("c", (0.9471562213625879, 0.3207726489807764), 0.2076237240608466),
    ),
    15: (  # 86 points
        ("a1", (), 0.14506632743848968),
        ("a3", (), 0.15009158815708187),
        ("b", (0.3696028464541502, 0.8525183117012676), 0.13961936079092707),
        ("b", (0.6943540066026664, 0.18906355288539498), 0.1492445168690702),
        ("c", (0.9273306571511725, 0.3742430390903412), 0.1484377866929852),
    ),
    17: (  # 110 points
        ("a1", (), 0.048107465851396594),
        ("a3", (), 0.12307173528167017),
        ("b", (0.1851156353447362, 0.9651240350865941), 0.1031917340883304),
        ("b", (0.3956894730559419, 0.8287699812525923), 0.12058024902852789),
        ("b", (0.6904210483822922, 0.21595729184584844), 0.1249450968725133),
        ("c", (0.8781589106040661, 0.4783690288121502), 0.12183091738552138),
    ),
    19: (  # 146 points
        ("a1", (), 0.007535190013117138),
        ("a2", (), 0.09265184700375431),
        ("a3", (), 0.09061000833610514),
        ("b", (0.1574676672039082, 0.9748886436771732), 0.09518264418191037),
        ("b", (0.4174961227965453, 0.8070898183595826), 0.08487112439121475),
        ("b", (0.6764410400114264, 0.2912988822095268), 0.08942676055004592),
        ("d", (0.8822700112603227, 0.4493328323269557, 0.1403553811713183),
         0.08785259467896815),
    ),
    21: (  # 170 points
        ("a1", (), 0.06967855090540039),
        ("a2", (), 0.0762946177193528),
        ("a3", (), 0.080219623085526),
        ("b", (0.2551252621114134, 0.9326425903126906), 0.06513636946550791),
        ("b", (0.431891069671941, 0.7917955593934921), 0.07793248373075363),
        ("b", (0.6743601460362766, 0.3007935951377015), 0.07939343745253054),
        ("c", (0.9652324219764484, 0.2613931360335988), 0.06882781368562169),
        ("d", (0.8544158046846588, 0.4990453161796037, 0.1446630744325115),
         0.0750009251580083),
    ),
    23: (  # 194 points
        ("a1", (), 0.022397550621038466),
        ("a2", (), 0.07184075893484736),
        ("a3", (), 0.07003719860124849),
        ("b", (0.1299335447650067, 0.9829723027072532), 0.05160728216651316),
        ("b", (0.2892465627575439, 0.9125090968674737), 0.06482032680351046),
        ("b", (0.4446933178717437, 0.7774932193147671), 0.069350927593711),
        ("b", (0.6712973442695226, 0.3141969941825863), 0.07048105416807013),
        ("c", (0.9383192181375916, 0.3457702197611283), 0.06348336993464156),
        ("d", (0.8360360154824589, 0.525118572443642, 0.159041710538353),
         0.06949515747104322),
    ),
    25: (  # 230 points
        ("a1", (), -0.6939954000094836),
        ("a3", (), 0.05592380005282849),
        ("b", (0.0403854405009766, 0.9983676839677275), 0.21671263449840283),
        ("b", (0.2520419490210201, 0.9343177788458117), 0.06344953354748638),
        ("b", (0.4492044687397611, 0.772289253148364), 0.056508971453371054),
        ("b", (0.6981906658447242, 0.1583022054634783), 0.049969016868749376),
        ("b", (0.658740524346096, 0.3634856849567271), 0.05530963179496933),
        ("c", (0.935022745880593, 0.3545877390518688), 0.06532087239116484),
        ("c", (0.8129136531733653, 0.5823842309715584), 0.05316935827641036),
        ("d", (0.8436365210688943, 0.4864661535886647, 0.2272181808998187),
         0.05900817004291968),
    ),
    27: (  # 266 points
        ("a1", (), -0.016509309755693702),
        ("a2", (), -0.03170154386474473),
        ("a3", (), 0.052613557585617844),
        ("b", (0.1012526248572414, 0.9896948074629054), 0.050857891039543995),
        ("b", (0.3277420654971629, 0.8860983449974991), 0.04518345242576233),
        ("b", (0.4647448726420539, 0.7536739392508157), 0.05167897791314545),
        ("b", (0.7039373391585475, 0.0945750764037131), 0.06679237068674557),
        ("b", (0.6620338663699974, 0.3513151285646334), 0.053484123945439596),
        ("c", (0.8506508083520399, 0.5257311121191337), 0.053150503760415385),
        ("d", (0.9392279297499158, 0.3233484542692899, 0.1153112011009701),
         0.051282280606568455),
        ("d", (0.8193433888191203, 0.5244939240922365, 0.2314790158712601),
         0.051163570728433076),
    ),
    29: (  # 302 points
        ("a1", (), 0.010739109397555787),
        ("a3", (), 0.04522786682091873),
        ("b", (0.09618308522614784, 0.9907056213794081), 0.029557378086976182),
        ("b", (0.2219645236294178, 0.9494543172264431), 0.0390682571589194),
        ("b", (0.3515640345570105, 0.8676436245440834), 0.04335131988095388),
        ("b", (0.4729054132581005, 0.7434520429875557), 0.04494651051683867),
        ("b", (0.7011766416089545, 0.12923867271051442), 0.04586782837866035),
        ("b", (0.6566329410219612, 0.37103417838482095), 0.04529953680846059),
        ("c", (0.964408914879206, 0.2644152887060663), 0.03747725210708425),
        ("c", (0.8203264198277593, 0.5718955891878961), 0.045249250350174325),
        ("d", (0.9024425295330004, 0.4127724083168531, 0.1233548532583327),
         0.0426290524077215),
        ("d", (0.8000727494073951, 0.5448677372580774, 0.2510034751770465),
         0.044881302269213164),
    ),
    31: (  # 350 points
        ("a1", (), 0.03778452231568862),
        ("a3", (), 0.038335318858294616),
        ("b", (0.1927533154878019, 0.9621290551360144), 0.03758592063240899),
        ("b", (0.3608302115520091, 0.860001812127547), 0.03420018485683569),
        ("b", (0.4794682625712025, 0.7349968505877456), 0.037770758815405106),
        ("b", (0.7068965463912316, 0.024383301669355525), 0.020371401211874047),
        ("b", (0.6930357961327123, 0.19850131122336542), 0.03747506154911825),
        ("b", (0.6498486161496169, 0.3941998886058389), 0.03812025862193428),
        ("c", (0.9811407828432572, 0.1932945013230339), 0.03779900890017291),
        ("c", (0.924966152698679, 0.3800494919899303), 0.03621583529945751),
        ("d", (0.9074658265305127, 0.37800918987448673, 0.1833434647041659),
         0.03559031656705768),
        ("d", (0.8280801506686862, 0.5521820743493993, 0.09684121455103957),
         0.03815175284444799),
        ("d", (0.7934537856582315, 0.5351230477182762, 0.2899558825499574),
         0.03717581834486352),
    ),
}
# fmt: on

_SCIPY_LEBEDEV_ORDERS: tuple[int, ...] = (
    35, 41, 47, 53, 59, 65, 71, 77, 83, 89, 95, 101, 107, 113, 119, 125, 131,
)  # fmt: skip


def lebedev_orders(*, include_scipy: bool = True) -> tuple[int, ...]:
    """
    Orders (degrees of exactness) of the available Lebedev rules.

    Args:
        include_scipy (bool): Keyword-only. Include the orders 35, ..., 131 provided
            by ``scipy.integrate.lebedev_rule`` (they need SciPy >= 1.15 when used).

    Examples:
        >>> lebedev_orders(include_scipy=False)
        (3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31)
    """
    builtin = tuple(_LEBEDEV_TABLE)
    include = as_bool(include_scipy, "include_scipy")
    return builtin + _SCIPY_LEBEDEV_ORDERS if include else builtin


def _orbit(code: str, coords: tuple[float, ...]) -> list[tuple[float, float, float]]:
    if code == "a1":
        base = (1.0, 0.0, 0.0)
    elif code == "a2":
        s = math.sqrt(0.5)
        base = (s, s, 0.0)
    elif code == "a3":
        s = 1.0 / math.sqrt(3.0)
        base = (s, s, s)
    elif code == "b":
        base = (coords[0], coords[0], coords[1])
    elif code == "c":
        base = (coords[0], coords[1], 0.0)
    else:
        base = (coords[0], coords[1], coords[2])
    points: set[tuple[float, float, float]] = set()
    for perm in set(permutations(base)):
        for signs in product((1.0, -1.0), repeat=3):
            points.add(
                (
                    signs[0] * perm[0] + 0.0,
                    signs[1] * perm[1] + 0.0,
                    signs[2] * perm[2] + 0.0,
                )
            )
    return sorted(points)


@lru_cache(maxsize=None)
def _lebedev_xyz(order: int) -> tuple[np.ndarray, np.ndarray]:
    """Cartesian points ``(N, 3)`` and weights (summing to 4π) of a Lebedev rule."""
    if order in _LEBEDEV_TABLE:
        xyz: list[tuple[float, float, float]] = []
        weights: list[float] = []
        for code, coords, weight in _LEBEDEV_TABLE[order]:
            orbit = _orbit(code, coords)
            xyz.extend(orbit)
            weights.extend([weight] * len(orbit))
        return np.array(xyz), np.array(weights)
    try:
        from scipy.integrate import lebedev_rule
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise ImportError(
            f"the Lebedev rule of order {order} needs SciPy >= 1.15 "
            '(pip install "polyharmonics[scipy]"); the orders up to 31 '
            "are built in"
        ) from exc
    points, w = lebedev_rule(order)
    return np.ascontiguousarray(np.asarray(points, dtype=float).T), np.asarray(
        w, dtype=float
    )


def _xyz_to_angles(xyz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    theta = np.arctan2(np.hypot(xyz[:, 0], xyz[:, 1]), xyz[:, 2])
    phi = np.mod(np.arctan2(xyz[:, 1], xyz[:, 0]), 2.0 * math.pi)
    return theta, phi


# --- rules on the sphere ----------------------------------------------------------------


@dataclass(frozen=True, eq=False)
class SphereQuadrature:
    """A quadrature rule on the unit sphere: ``∫ f dΩ ≈ Σ w_i f(θ_i, φ_i)``.

    Unpacks as ``theta, phi, weights = rule``. The three arrays have the same shape:
    2-D meshgrids (axis 0 is θ, axis 1 is φ) for :func:`sphere_grid` and 1-D arrays for
    :func:`sphere_quadrature` (see :meth:`ravel`).

    Attributes:
        theta (ndarray): Polar angles in ``[0, π]``.
        phi (ndarray): Azimuths in ``[0, 2π)``.
        weights (ndarray): Weights, summing to 4π.
        degree (int, None): Every spherical polynomial of degree ``<= degree`` is
            integrated exactly (up to rounding); None for rules that are not exact
            (``"fibonacci"``).
        rule (str): The name of the rule.
    """

    theta: NDArray[np.float64]
    phi: NDArray[np.float64]
    weights: NDArray[np.float64]
    degree: int | None
    rule: str

    def __iter__(self) -> Iterator[NDArray[np.float64]]:
        return iter((self.theta, self.phi, self.weights))

    @property
    def size(self) -> int:
        """The number of points."""
        return int(self.weights.size)

    @property
    def xyz(self) -> NDArray[np.float64]:
        """Cartesian coordinates of the points, shape ``(3, *shape)``."""
        sin_t = np.sin(self.theta)
        return np.stack(
            [sin_t * np.cos(self.phi), sin_t * np.sin(self.phi), np.cos(self.theta)]
        )

    def ravel(self) -> SphereQuadrature:
        """The same rule with flat (1-D) arrays."""
        return SphereQuadrature(
            self.theta.ravel(),
            self.phi.ravel(),
            self.weights.ravel(),
            self.degree,
            self.rule,
        )

    def integrate(self, f: Callable[[np.ndarray, np.ndarray], Any] | np.ndarray) -> Any:
        """``Σ w_i f(θ_i, φ_i)``.

        Args:
            f (callable, array): A vectorized function ``f(theta, phi)``, or its values
                at the points. Leading axes of the values (before the shape of the
                points) are kept, so several functions can be integrated at once.

        Returns:
            A float or complex number, or an array with the leading axes of the values.

        Examples:
            >>> import numpy as np
            >>> rule = sphere_quadrature(2)
            >>> round(rule.integrate(lambda t, p: np.cos(t) ** 2), 12)  # 4π/3
            4.18879020479
        """
        values = np.asarray(f(self.theta, self.phi) if callable(f) else f)
        nd = self.weights.ndim
        result = np.sum(values * self.weights, axis=tuple(range(-nd, 0)))
        return result.item() if np.ndim(result) == 0 else result


def _check_rule(rule: object, allowed: tuple[str, ...], name: str) -> str:
    if not isinstance(rule, str) or rule not in allowed:
        raise ValueError(
            f"{name} must be one of {', '.join(map(repr, allowed))}, got {rule!r}"
        )
    return rule


def _check_nonnegative(value: object, name: str) -> int:
    value = as_int(value, name)
    if value < 0:
        raise ValueError(f"{name} must be greater than or equal to 0, got {value}")
    return value


def _dh_theta_weights(n_theta: int) -> tuple[np.ndarray, np.ndarray]:
    """Driscoll-Healy nodes ``θ_j = π j / N`` and weights (``N = 2B`` even).

    ``w_j = (4/N) sin θ_j Σ_{k<B} sin((2k+1) θ_j) / (2k+1)`` (Driscoll & Healy 1994,
    with the normalization ``Σ_j w_j g(cos θ_j) = ∫_{-1}^{1} g``): exact for
    polynomials in ``cos θ`` of degree ``< N``.
    """
    bandwidth = n_theta // 2
    theta = math.pi * np.arange(n_theta) / n_theta
    odd = 2 * np.arange(bandwidth) + 1
    series = np.sin(np.outer(theta, odd)) @ (1.0 / odd)
    return theta, (4.0 / n_theta) * np.sin(theta) * series


def _fejer_theta_weights(n_theta: int) -> tuple[np.ndarray, np.ndarray]:
    """Fejér's first rule: midpoints ``θ_j = π (j + 1/2) / N`` and their weights.

    ``w_j = (2/N) (1 - 2 Σ_{1 <= k <= N/2} cos(2k θ_j) / (4k² - 1))``: exact for
    polynomials in ``cos θ`` of degree ``< N``.
    """
    theta = math.pi * (np.arange(n_theta) + 0.5) / n_theta
    k = np.arange(1, n_theta // 2 + 1)
    series = np.cos(2.0 * np.outer(theta, k)) @ (1.0 / (4.0 * k * k - 1.0))
    return theta, (2.0 / n_theta) * (1.0 - 2.0 * series)


def _product_grid(
    theta: np.ndarray, theta_weights: np.ndarray, n_phi: int, degree: int, rule: str
) -> SphereQuadrature:
    phi = 2.0 * math.pi * np.arange(n_phi) / n_phi
    th_grid, phi_grid = np.meshgrid(theta, phi, indexing="ij")
    weights = np.outer(theta_weights, np.full(n_phi, 2.0 * math.pi / n_phi))
    return SphereQuadrature(th_grid, phi_grid, weights, degree, rule)


def _grid_for_degree(degree: int, kind: str) -> SphereQuadrature:
    """Tensor-product grid of the given kind exact for spherical polynomials of
    degree ``<= degree`` (``degree + 1`` azimuths make ``e^{ikφ}``, ``|k| <= degree``,
    exact)."""
    if kind == "gl":
        n_theta = degree // 2 + 1  # 2 n_theta - 1 >= degree
        nodes, w = _gl_newton(n_theta)
        # θ increasing (from the north pole), so x = cos θ decreasing
        return _product_grid(
            np.arccos(nodes[::-1]), w[::-1].copy(), degree + 1, degree, kind
        )
    if kind == "dh":
        n_theta = 2 * (degree // 2 + 1)  # exact for degree < n_theta
        theta, w = _dh_theta_weights(n_theta)
        # N polar angles and N azimuths: exact up to degree N - 1 (>= degree)
        return _product_grid(theta, w, n_theta, n_theta - 1, kind)
    theta, w = _fejer_theta_weights(degree + 1)
    return _product_grid(theta, w, degree + 1, degree, kind)


def sphere_grid(L: SupportsIndex, /, *, kind: GridKind = "gl") -> SphereQuadrature:
    """
    Tensor-product quadrature grid that integrates products of harmonics of degree ≤ L.

    The rule integrates exactly every spherical polynomial of degree ``<= 2L``, hence
    the inner product of any two functions of degree ``<= L`` (for example all the
    ``Y_n^m`` with ``n <= L``):

    * ``"gl"`` (default): ``L + 1`` Gauss-Legendre nodes in ``cos θ`` times ``2L + 1``
      equispaced azimuths, ``(L+1)(2L+1)`` points.
    * ``"dh"``: the equiangular grid of Driscoll & Healy (1994) with ``N = 2L + 2``
      polar angles ``θ_j = π j / N`` (north pole included, south pole excluded) and
      ``N`` azimuths, with the Driscoll-Healy weights.
    * ``"equiangular"``: ``2L + 1`` polar angles at the midpoints
      ``θ_j = π (j + 1/2) / (2L + 1)`` (no point at the poles) with the weights of
      Fejér's first rule, times ``2L + 1`` azimuths.

    The azimuths are ``φ_k = 2π k / N_φ``.

    Args:
        L (int): Positional-only. The maximum degree of the two factors (>= 0).
        kind (str): Keyword-only. ``"gl"``, ``"dh"`` or ``"equiangular"``.

    Returns:
        A :class:`SphereQuadrature` with ``degree = 2L`` (``2L + 1`` for ``"dh"``,
        whose ``2L + 2`` points in θ and in φ are exact one degree further) whose
        arrays are meshgrids of shape ``(N_θ, N_φ)`` (axis 0 is θ, increasing from the
        north pole; axis 1 is φ). It unpacks as ``theta, phi, weights``; use
        ``.ravel()`` for flat arrays.

    Examples:
        >>> import numpy as np
        >>> from polyharmonics import spherical_harmonic
        >>> theta, phi, weights = sphere_grid(3)
        >>> theta.shape
        (4, 7)
        >>> float(weights.sum() / np.pi)
        4.0
        >>> y = spherical_harmonic(3, 2, theta, phi)
        >>> round(float(np.sum(weights * abs(y) ** 2)), 12)
        1.0
    """
    L = _check_nonnegative(L, "L")
    kind = _check_rule(kind, _GRID_KINDS, "kind")  # type: ignore[assignment]
    return _grid_for_degree(2 * L, kind)


def _fibonacci(npoints: int) -> SphereQuadrature:
    i = np.arange(npoints, dtype=float)
    z = 1.0 - (2.0 * i + 1.0) / npoints
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    phi = np.mod(2.0 * math.pi * i / golden, 2.0 * math.pi)
    theta = np.arccos(z)
    weights = np.full(npoints, _FOUR_PI / npoints)
    return SphereQuadrature(theta, phi, weights, None, "fibonacci")


def _montecarlo(npoints: int, seed: int) -> SphereQuadrature:
    rng = np.random.default_rng(seed)
    z = rng.uniform(-1.0, 1.0, npoints)
    phi = rng.uniform(0.0, 2.0 * math.pi, npoints)
    theta = np.arccos(z)
    weights = np.full(npoints, _FOUR_PI / npoints)
    return SphereQuadrature(theta, phi, weights, None, "montecarlo")


def sphere_quadrature(
    degree: SupportsIndex,
    /,
    *,
    rule: SphereRule = "gl",
    npoints: SupportsIndex | None = None,
    seed: SupportsIndex = 0,
) -> SphereQuadrature:
    """
    Quadrature rule on the sphere that integrates exactly spherical polynomials of
    degree ``<= degree``.

    Args:
        degree (int): Positional-only. The degree of exactness (>= 0): every ``Y_n^m``
            with ``n <= degree`` is integrated exactly, up to rounding. To integrate
            products of two harmonics of degree ``<= L`` use ``degree = 2L``.
        rule (str): Keyword-only.

            * ``"gl"`` (default): ``⌊degree/2⌋ + 1`` Gauss-Legendre nodes in ``cos θ``
              times ``degree + 1`` azimuths.
            * ``"dh"``: Driscoll-Healy grid of ``N × N`` points, ``N = 2⌊degree/2⌋ + 2``.
            * ``"equiangular"``: Fejér midpoint grid of ``(degree + 1)²`` points.
            * ``"lebedev"``: the Lebedev-Laikov rule of the smallest order
              ``>= max(degree, 3)``, with about ``(degree + 1)²/3`` points, two
              thirds of those of ``"gl"`` (orders above 31 need SciPy).
            * ``"fibonacci"``: ``npoints`` points of the Fibonacci (golden spiral)
              lattice ``z_i = 1 - (2i+1)/N``, ``φ_i = 2π i/ϕ`` with equal weights
              ``4π/N``. It is *not* exact for any degree > 0 (its error decreases
              roughly like ``1/N`` for smooth functions); ``degree`` only sets the
              default ``npoints = (degree + 1)²`` and the result has ``degree=None``.
            * ``"montecarlo"``: ``npoints`` (default ``(degree + 1)²``) independent
              uniformly distributed points with equal weights ``4π/N`` (a Monte Carlo
              estimate, error ``O(N^{-1/2})``); ``degree=None``.
        npoints (int, None): Keyword-only. The number of points of the
            ``"fibonacci"`` and ``"montecarlo"`` rules (not accepted by the others).
        seed (int): Keyword-only. Seed of :func:`numpy.random.default_rng` for
            ``"montecarlo"`` (default 0, so the points are reproducible); ignored by
            the other rules.

    Returns:
        A :class:`SphereQuadrature` with flat (1-D) arrays. Its ``degree`` is the actual
        degree of exactness of the rule (it may exceed the requested one) or None.

    Raises:
        ValueError: For a negative ``degree``, an unknown rule, ``npoints`` with a rule
            other than ``"fibonacci"`` or ``"montecarlo"``, or a Lebedev degree above
            131.
        ImportError: For a Lebedev order above 31 without SciPy.

    Examples:
        >>> rule = sphere_quadrature(17, rule="lebedev")
        >>> rule.size, rule.degree
        (110, 17)
        >>> theta, phi, weights = rule
        >>> round(float(weights.sum()), 12) == round(4 * 3.141592653589793, 12)
        True
        >>> sphere_quadrature(17).size  # Gauss-Legendre product rule
        162
    """
    degree = _check_nonnegative(degree, "degree")
    rule = _check_rule(rule, _RULES, "rule")  # type: ignore[assignment]
    seed = as_int(seed, "seed")
    if npoints is not None and rule not in ("fibonacci", "montecarlo"):
        raise ValueError('npoints is only accepted by rule="fibonacci" or "montecarlo"')
    if rule in ("fibonacci", "montecarlo"):
        count = (degree + 1) ** 2 if npoints is None else as_int(npoints, "npoints")
        if count < 1:
            raise ValueError(f"npoints must be at least 1, got {count}")
        return _fibonacci(count) if rule == "fibonacci" else _montecarlo(count, seed)
    if rule == "lebedev":
        orders = [o for o in lebedev_orders() if o >= degree]
        if not orders:
            raise ValueError(
                f"the Lebedev rules have degree <= {lebedev_orders()[-1]}, got {degree}"
            )
        order = orders[0]
        xyz, weights = _lebedev_xyz(order)
        theta, phi = _xyz_to_angles(xyz)
        return SphereQuadrature(theta, phi, weights.copy(), order, "lebedev")
    return _grid_for_degree(degree, rule).ravel()


def _resolve_rule(
    rule: SphereRule | SphereQuadrature, degree: int | None, what: str
) -> SphereQuadrature:
    if isinstance(rule, SphereQuadrature):
        return rule
    if degree is None:
        raise TypeError(f"{what} needs L when rule is not a SphereQuadrature")
    return sphere_quadrature(degree, rule=rule)


# --- inner products ---------------------------------------------------------------------


def inner_product(
    f: Callable[[np.ndarray, np.ndarray], Any],
    g: Callable[[np.ndarray, np.ndarray], Any],
    /,
    *,
    L: SupportsIndex | None = None,
    rule: SphereRule | SphereQuadrature = "gl",
) -> Any:
    """
    Inner product ``<f, g> = ∫ conj(f) g dΩ`` on the unit sphere, by quadrature.

    The integral is exact (up to rounding) when ``f`` and ``g`` are spherical
    polynomials of degree ``<= L`` (for example combinations of ``Y_n^m`` with
    ``n <= L``) and the rule is exact for degree ``2L``.

    Args:
        f (callable): Positional-only. A vectorized function ``f(theta, phi)``.
        g (callable): Positional-only. A vectorized function ``g(theta, phi)``.
        L (int, None): Keyword-only. The maximum degree of ``f`` and ``g``: the rule
            is ``sphere_quadrature(2 * L, rule=rule)``. Required unless ``rule`` is a
            :class:`SphereQuadrature`.
        rule (str, SphereQuadrature): Keyword-only. A rule name of
            :func:`sphere_quadrature` (default ``"gl"``) or a rule.

    Returns:
        A float (complex if either function is complex). If the functions return
        arrays with extra leading axes, an array of inner products.

    Examples:
        >>> from polyharmonics import spherical_harmonic
        >>> y21 = lambda t, p: spherical_harmonic(2, 1, t, p)
        >>> y31 = lambda t, p: spherical_harmonic(3, 1, t, p)
        >>> abs(inner_product(y21, y21, L=2) - 1) < 1e-14
        True
        >>> abs(inner_product(y21, y31, L=3)) < 1e-15
        True
    """
    degree = None if L is None else 2 * _check_nonnegative(L, "L")
    if isinstance(rule, SphereQuadrature) and L is not None:
        raise TypeError("give either L or a SphereQuadrature rule, not both")
    quad = _resolve_rule(rule, degree, "inner_product")
    fv = np.asarray(f(quad.theta, quad.phi))
    gv = np.asarray(g(quad.theta, quad.phi))
    return quad.integrate(np.conj(fv) * gv)


def _harmonics_at(
    L: int,
    quad: SphereQuadrature,
    real: bool,
    csphase: bool,
    normalization: Norm,
) -> np.ndarray:
    from .all_degrees import spherical_harmonic_all

    return spherical_harmonic_all(
        L,
        quad.theta.ravel(),
        quad.phi.ravel(),
        real=real,
        csphase=csphase,
        normalization=normalization,
    )


def _check_unnormalized_range(L: int, normalization: Norm, name: str) -> None:
    if normalization == "unnormalized" and L > _UNNORMALIZED_MAX_L:
        raise ValueError(
            f'{name}: normalization="unnormalized" overflows float64 for '
            f"L > {_UNNORMALIZED_MAX_L} (the squared norm of P_L^L grows like (2L)!); "
            f"got L={L}. Use another normalization."
        )


def gram_matrix(
    L: SupportsIndex,
    /,
    *,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    rule: SphereRule | SphereQuadrature = "gl",
) -> NDArray[Any]:
    """
    Gram matrix ``G[i, j] = <Y_i, Y_j> = ∫ conj(Y_i) Y_j dΩ`` of the spherical harmonics.

    The harmonics ``Y_n^m`` (or ``S_n^m`` with ``real=True``) with ``n <= L`` are in the
    packed order ``i = n*n + n + m`` of :func:`~polyharmonics.lm_index`. The integrals
    are computed by quadrature (exact for a rule of degree ``>= 2L``), so the result is
    the identity for the orthonormal harmonics up to rounding, and diagonal for the
    other normalizations (``4π``; ``4π/(2n+1)`` for ``"schmidt"``;
    ``4π/(2n+1) (n+m)!/(n-m)!`` for the unnormalized complex ones).

    Args:
        L (int): Positional-only. The maximum degree (>= 0).
        real (bool): Keyword-only. Real harmonics ``S_n^m``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase.
        normalization (Norm): Keyword-only. Default ``"orthonormal"``.
        rule (str, SphereQuadrature): Keyword-only. A rule name of
            :func:`sphere_quadrature`, built with degree ``2L`` (default ``"gl"``), or
            a rule.

    Returns:
        A ``(L+1)² × (L+1)²`` array, complex (Hermitian) or float (symmetric) with
        ``real=True``.

    Raises:
        ValueError: If ``L < 0``, or ``normalization="unnormalized"`` and ``L > 85``
            (the norms overflow float64), or the rule is invalid.

    Examples:
        >>> import numpy as np
        >>> g = gram_matrix(4)
        >>> g.shape
        (25, 25)
        >>> bool(np.allclose(g, np.eye(25), atol=1e-14))
        True
    """
    L = _check_nonnegative(L, "L")
    real = check_real(real)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    _check_unnormalized_range(L, normalization, "gram_matrix")
    quad = _resolve_rule(rule, 2 * L, "gram_matrix")
    y = _harmonics_at(L, quad, real, csphase, normalization)
    w = quad.weights.ravel()
    return (np.conj(y) * w) @ y.T


def _expected_diagonal(L: int, real: bool, normalization: Norm) -> np.ndarray:
    """``∫ |Y_n^m|² dΩ`` from the analytic formulas, in packed order."""
    diag = np.empty((L + 1) ** 2)
    for n in range(L + 1):
        for m in range(-n, n + 1):
            i = n * n + n + m
            if normalization == "orthonormal":
                diag[i] = 1.0
            elif normalization == "4pi":
                diag[i] = _FOUR_PI
            elif normalization == "schmidt":
                diag[i] = _FOUR_PI / (2 * n + 1)
            else:
                # ∫ P_n^m(x)² dx = 2/(2n+1) (n+m)!/(n-m)! (signed m for the complex
                # functions, with P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m); the real
                # ones carry cos(mφ) or sin(|m|φ) instead of e^{imφ}.
                k = m if not real else abs(m)
                ratio = math.exp(math.lgamma(n + k + 1) - math.lgamma(n - k + 1))
                azimuth = 2.0 * math.pi if (not real or m == 0) else math.pi
                diag[i] = azimuth * 2.0 / (2 * n + 1) * ratio
    return diag


@dataclass(frozen=True)
class OrthogonalityReport:
    """Result of :func:`check_orthogonality`.

    Attributes:
        L (int): The maximum degree.
        rule (str): The quadrature rule.
        npoints (int): Its number of points.
        max_diagonal_error (float): ``max_i |G_ii / D_ii - 1|``, the relative error
            of the norms ``D_ii`` (given by the analytic formulas).
        max_offdiagonal (float): ``max_{i≠j} |G_ij| / sqrt(D_ii D_jj)``.
        max_deviation (float): The larger of the two.
        tol (float): The tolerance.
        passed (bool): ``max_deviation <= tol``.

    ``bool(report)`` is ``passed`` and ``float(report)`` is ``max_deviation``.
    """

    L: int
    rule: str
    npoints: int
    max_diagonal_error: float
    max_offdiagonal: float
    tol: float
    max_deviation: float = field(init=False)
    passed: bool = field(init=False)

    def __post_init__(self) -> None:
        deviation = max(self.max_diagonal_error, self.max_offdiagonal)
        object.__setattr__(self, "max_deviation", deviation)
        object.__setattr__(self, "passed", bool(deviation <= self.tol))

    def __bool__(self) -> bool:
        return self.passed

    def __float__(self) -> float:
        return self.max_deviation

    def __str__(self) -> str:
        status = "passed" if self.passed else "FAILED"
        return (
            f"orthogonality up to L={self.L} with rule {self.rule!r} "
            f"({self.npoints} points): max diagonal error {self.max_diagonal_error:.3e}, "
            f"max off-diagonal {self.max_offdiagonal:.3e} "
            f"(tol {self.tol:.1e}): {status}"
        )


def check_orthogonality(
    L: SupportsIndex,
    /,
    *,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    rule: SphereRule | SphereQuadrature = "gl",
    tol: float = 1e-12,
) -> OrthogonalityReport:
    """
    Check the orthogonality of the spherical harmonics of degree ``<= L`` by quadrature.

    Computes :func:`gram_matrix` and compares it with its analytic value, the diagonal
    matrix ``D`` of the squared norms (see :func:`gram_matrix`). The errors are
    relative, ``|G_ij - D_ij| / sqrt(D_ii D_jj)``, so they are meaningful for the
    unnormalized harmonics too, whose norms grow like factorials (they overflow float64
    for ``L > 85``, which raises ValueError).

    Args:
        L (int): Positional-only. The maximum degree (>= 0).
        real (bool): Keyword-only. Real harmonics ``S_n^m``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase.
        normalization (Norm): Keyword-only. Default ``"orthonormal"``.
        rule (str, SphereQuadrature): Keyword-only. A rule name (built with degree
            ``2L``, default ``"gl"``) or a rule.
        tol (float): Keyword-only. Tolerance for ``passed`` (default 1e-12).

    Returns:
        An :class:`OrthogonalityReport`.

    Raises:
        ValueError: If ``L < 0``, or ``normalization="unnormalized"`` and ``L > 85``,
            or the rule is invalid.

    Examples:
        >>> report = check_orthogonality(10, rule="lebedev")
        >>> report.passed, report.npoints
        (True, 170)
        >>> report.max_deviation < 1e-13
        True
        >>> check_orthogonality(10, rule="fibonacci").passed  # not exact
        False
    """
    L = _check_nonnegative(L, "L")
    normalization = check_normalization(normalization)
    _check_unnormalized_range(L, normalization, "check_orthogonality")
    tol = float(tol)
    quad = _resolve_rule(rule, 2 * L, "check_orthogonality")
    gram = gram_matrix(
        L, real=real, csphase=csphase, normalization=normalization, rule=quad
    )
    diag = _expected_diagonal(L, real, normalization)
    scale = np.sqrt(diag)
    relative = np.abs(gram - np.diag(diag)) / np.outer(scale, scale)
    max_diag = float(np.max(np.diagonal(relative)))
    np.fill_diagonal(relative, 0.0)
    max_off = float(np.max(relative))
    return OrthogonalityReport(L, quad.rule, quad.size, max_diag, max_off, tol)


# --- benchmark --------------------------------------------------------------------------


class BenchmarkRow(NamedTuple):
    """One row of :class:`QuadratureBenchmark`."""

    #: The rule.
    rule: str
    #: The maximum degree of the harmonics whose products are integrated.
    L: int
    #: The degree of exactness of the rule (None if not exact, as ``"fibonacci"``).
    degree: int | None
    #: The number of points.
    npoints: int
    #: ``max |<Y_i, Y_j> - δ_ij|`` over the real orthonormal harmonics of degree <= L.
    max_error: float


@dataclass(frozen=True)
class QuadratureBenchmark:
    """Table returned by :func:`quadrature_benchmark` (rows sorted by rule, then L)."""

    rows: tuple[BenchmarkRow, ...]
    #: Rules skipped because they are unavailable (for example Lebedev above degree 31
    #: without SciPy), with the reason.
    skipped: dict[str, str] = field(default_factory=dict)

    def __iter__(self) -> Iterator[BenchmarkRow]:
        return iter(self.rows)

    def __len__(self) -> int:
        return len(self.rows)

    def by_rule(self) -> dict[str, list[BenchmarkRow]]:
        """The rows grouped by rule."""
        groups: dict[str, list[BenchmarkRow]] = {}
        for row in self.rows:
            groups.setdefault(row.rule, []).append(row)
        return groups

    def as_dicts(self) -> list[dict[str, Any]]:
        """The rows as dicts (for ``csv.DictWriter``, pandas...)."""
        return [row._asdict() for row in self.rows]

    def to_csv(self, file: str | os.PathLike[str] | TextIO | None = None) -> str:
        """Write the table as CSV to a path or text stream and return the text."""
        buffer = io.StringIO()
        writer = csv.writer(buffer, lineterminator="\n")
        writer.writerow(BenchmarkRow._fields)
        for row in self.rows:
            writer.writerow(
                [
                    row.rule,
                    row.L,
                    "" if row.degree is None else row.degree,
                    row.npoints,
                    f"{row.max_error:.6e}",
                ]
            )
        text = buffer.getvalue()
        if file is None:
            return text
        if isinstance(file, (str, os.PathLike)):
            with open(file, "w", encoding="utf-8", newline="") as handle:
                handle.write(text)
        else:
            file.write(text)
        return text

    def table(self) -> str:
        """A plain-text table."""
        header = f"{'rule':<12} {'L':>4} {'degree':>6} {'points':>7} {'max error':>11}"
        lines = [header, "-" * len(header)]
        for row in self.rows:
            degree = "-" if row.degree is None else str(row.degree)
            lines.append(
                f"{row.rule:<12} {row.L:>4} {degree:>6} {row.npoints:>7} "
                f"{row.max_error:>11.3e}"
            )
        return "\n".join(lines)

    def __str__(self) -> str:
        return self.table()


def quadrature_benchmark(
    max_degree: SupportsIndex,
    /,
    rules: Sequence[SphereRule] = ("gl", "dh", "lebedev", "fibonacci", "montecarlo"),
    *,
    degrees: Sequence[SupportsIndex] | None = None,
) -> QuadratureBenchmark:
    """
    Number of points and error of each quadrature rule on products of harmonics.

    For every rule and every ``L`` in ``degrees`` (default ``0, 1, ..., max_degree``)
    the rule ``sphere_quadrature(2 * L, rule=rule)`` integrates all the products
    ``S_i S_j`` of the real orthonormal harmonics of degree ``<= L``; the error is
    ``max |∫ S_i S_j dΩ - δ_ij|`` (see :func:`check_orthogonality`). The exact rules
    give errors of the order of the rounding, so the table compares their numbers of
    points; the Fibonacci lattice and the Monte Carlo points (``(2L + 1)²`` of each,
    with the default seed) show the slow decay of rules that are not exact.

    Args:
        max_degree (int): Positional-only. The largest ``L`` (>= 0).
        rules (sequence of str): The rules of :func:`sphere_quadrature`. A Lebedev rule
            is skipped when ``2L`` exceeds 131 (or 31 without SciPy); the reason is in
            ``skipped``.
        degrees (sequence of int, None): Keyword-only. The values of ``L`` (each
            ``<= max_degree``); default all of them.

    Returns:
        A :class:`QuadratureBenchmark` (iterable of :class:`BenchmarkRow`, with
        ``table()``, ``to_csv()``, ``by_rule()`` and ``as_dicts()``).

    Examples:
        >>> bench = quadrature_benchmark(6, rules=("gl", "lebedev"), degrees=(2, 6))
        >>> [(row.rule, row.L, row.npoints) for row in bench]
        [('gl', 2, 15), ('gl', 6, 91), ('lebedev', 2, 14), ('lebedev', 6, 74)]
        >>> max(row.max_error for row in bench) < 1e-13
        True
    """
    max_degree = _check_nonnegative(max_degree, "max_degree")
    if isinstance(rules, str):
        rules = (rules,)  # type: ignore[assignment]
    checked = [_check_rule(rule, _RULES, "rule") for rule in rules]
    if degrees is None:
        levels = list(range(max_degree + 1))
    else:
        levels = sorted({_check_nonnegative(d, "degrees") for d in degrees})
        if levels and levels[-1] > max_degree:
            raise ValueError(f"degrees must be <= max_degree = {max_degree}")
    rows: list[BenchmarkRow] = []
    skipped: dict[str, str] = {}
    for rule in checked:
        for L in levels:
            try:
                quad = sphere_quadrature(2 * L, rule=rule)  # type: ignore[arg-type]
            except (ImportError, ValueError) as exc:
                skipped[rule] = f"L >= {L}: {exc}"
                break
            report = check_orthogonality(L, real=True, rule=quad)
            rows.append(BenchmarkRow(rule, L, quad.degree, quad.size, report.max_deviation))
    return QuadratureBenchmark(tuple(rows), skipped)
