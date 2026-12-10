"""All degrees and orders up to ``L`` in a single sweep of the recurrence.

:func:`legendre_all`, :func:`associated_legendre_all` and :func:`spherical_harmonic_all`
return every function with ``0 <= n <= L`` (and ``|m| <= n``) at once. They run the
normalized recurrence of :mod:`polyharmonics._numeric` once, at a cost of O(L² N) for N
points instead of the O(L³ N) of calling the single-(n, m) functions in a loop, and
their values agree with those functions (same conventions, same keyword arguments).

Layouts
    The degree/order axes come first, followed by the broadcast shape of the points:

    ``"packed"`` (default)
        One axis of length ``(L+1)²``; ``(n, m)`` is at :func:`lm_index` ``(n, m) =
        n*n + n + m`` (``(0, 0), (1, -1), (1, 0), (1, 1), (2, -2), ...``), the layout of
        :func:`~polyharmonics.convert_coefficients` and :func:`synthesize`.
    ``"square"``
        Two axes ``(L+1, 2L+1)``; ``(n, m)`` is at ``[n, m + L]``. Entries with
        ``|m| > n`` are 0.
    ``"scipy"``
        Two axes ``(L+1, 2L+1)``; ``(n, m)`` is at ``[n, m]`` with negative ``m``
        wrapped at the end (``[n, m + 2L + 1]``), as in
        ``scipy.special.assoc_legendre_p_all`` and ``scipy.special.sph_harm_y_all``.
        Entries with ``|m| > n`` are 0. Note that ``assoc_legendre_p_all`` always has a
        leading derivative axis (of length 1 when ``diff_n=0``), while these functions
        only add it when ``diff_n > 0``: with ``csphase=True``,
        ``associated_legendre_all(L, at=x, layout="scipy", csphase=True)`` equals
        ``assoc_legendre_p_all(L, L, x)[0]``.

Derivatives
    With ``diff_n`` = 1 or 2 a leading axis of length ``diff_n + 1`` holds the value and
    its first ``diff_n`` derivatives (with respect to θ by default), computed in the
    same sweep with the stable identities of :func:`~polyharmonics.associated_legendre`
    (exact at the poles).

    SciPy lays the derivatives out differently. ``assoc_legendre_p_all(L, L, x,
    diff_n=k)`` also has a leading axis, but it differentiates with respect to x: it
    equals ``associated_legendre_all(L, at=x, layout="scipy", csphase=True, diff_n=k,
    wrt="x")``. ``sph_harm_y_all(L, L, θ, φ, diff_n=1)`` returns a tuple ``(Y, grad)``
    with a trailing axis ``grad[..., 0] = ∂Y/∂θ``, ``grad[..., 1] = ∂Y/∂φ`` (and a
    trailing 2x2 Hessian for ``diff_n=2``), while :func:`spherical_harmonic_all` only
    stacks the θ-derivatives on a leading axis (``∂Y/∂φ = i m Y``).

Memory
    The output has ``(L+1)²`` values per point: with ``L = 1000`` and ``10⁴`` points
    that is 80 GB in float64 (twice as much for complex harmonics). Split the points in
    chunks to bound the memory; the values of each point do not depend on the others.
    :func:`synthesize` sums a series degree by degree without storing all the values.

Range
    The numpy implementation keeps an extended exponent ("X-numbers", Fukushima 2012)
    for every order, so the normalized functions are accurate for any degree: for
    example ``P̄_3000^500`` at θ = 11.5° is about 0.962 (in the kernel normalization
    ``sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m``, so ``|Y_3000^500| ≈ 3.41`` with
    ``normalization="4pi"`` and ``P_3000^500 ≈ 2.41`` with ``"orthonormal"``) instead of
    underflowing to 0, although the seed ``sin^500 θ ≈ 1e-350`` is below the smallest
    float. The values agree with mpmath at 50 digits to about 1e-11. The
    unnormalized functions overflow float64 for ``n`` of about 150 and large ``m``:
    use ``normalization="orthonormal"`` for high degrees.

Array API (PyTorch, JAX, CuPy...)
    When the points are arrays of another library (detected with ``array_api_compat``,
    an optional dependency) or a non-numpy namespace is passed as ``xp``, a pure array
    API implementation is used instead, with the dtype and device of the input. It does
    not use the extended exponent, so its range is reduced (sectoral values below the
    smallest normal number of the dtype become 0), and it does not accept ``out``.
    The loops over the degrees run in Python (``jax.jit`` is not tested), and the check
    that ``at`` lies in ``[-1, 1]`` needs concrete values, so with traced arrays pass
    angles with ``polar=True``.

Symbolic results
    With ``at=None`` (or no angles) the functions return exact sympy expressions built
    incrementally (one recurrence per order): a list ``[P_0, ..., P_L]`` for
    :func:`legendre_all` and a ``dict`` ``{(n, m): expression}`` for the others, equal
    to the expressions of the single-(n, m) functions.
"""

from __future__ import annotations

import math
from typing import Any, Iterator, Literal, Mapping, SupportsIndex, get_args, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, Integer, Poly, Rational, cos, expand, factorial2

from . import _array_api, _numeric
from ._derivatives import (
    Kind,
    Wrt,
    check_diff_n,
    check_wrt,
    row_kernel_factors,
    symbolic_derivatives,
    theta_to_x,
    x_pole_limits,
)
from ._validation import as_int, as_points
from .associated_legendre_functions import _EXPAND, _assemble_symbolic, _polar
from .conventions import (
    Norm,
    _check_order,
    check_csphase,
    check_normalization,
    check_polar,
    check_real,
)
from .spherical_harmonics import _check_broadcast, _resolve_theta, _symbolic
from .symbols import th, x

__all__ = [
    "Layout",
    "legendre_all",
    "associated_legendre_all",
    "spherical_harmonic_all",
    "synthesize",
    "lm_index",
    "lm_from_index",
]

#: Layout of the degree/order axes of the ``*_all`` functions.
Layout = Literal["packed", "square", "scipy"]
_LAYOUTS: tuple[str, ...] = get_args(Layout)


# --- index helpers ----------------------------------------------------------------------


def lm_index(n: SupportsIndex, m: SupportsIndex, /) -> int:
    """Position of ``(n, m)`` in the packed layout: ``n*n + n + m``.

    Examples:
        >>> lm_index(0, 0), lm_index(1, -1), lm_index(2, 2)
        (0, 1, 8)
    """
    n_, m_ = _check_order(n, m)
    return n_ * n_ + n_ + m_


def lm_from_index(i: SupportsIndex, /) -> tuple[int, int]:
    """Inverse of :func:`lm_index`: the ``(n, m)`` stored at position ``i``.

    Examples:
        >>> lm_from_index(0), lm_from_index(4), lm_from_index(8)
        ((0, 0), (2, -2), (2, 2))
    """
    i_ = as_int(i, "i")
    if i_ < 0:
        raise ValueError(f"i must be greater than or equal to 0, got {i_}")
    n = math.isqrt(i_)
    return n, i_ - n * n - n


# --- validation and output helpers ------------------------------------------------------


def _check_degree(L: object) -> int:
    value = as_int(L, "L")
    if value < 0:
        raise ValueError(f"L must be greater than or equal to 0, got {value}")
    return value


def _check_layout(layout: object) -> Layout:
    if not isinstance(layout, str) or layout not in _LAYOUTS:
        raise ValueError(
            f"layout must be one of {', '.join(map(repr, _LAYOUTS))}, got {layout!r}"
        )
    return layout  # type: ignore[return-value]


def _full_shape(
    layout: Layout, L: int, shape: tuple[int, ...], diff_n: int
) -> tuple[int, ...]:
    base = ((L + 1) ** 2,) if layout == "packed" else (L + 1, 2 * L + 1)
    lead = (diff_n + 1,) if diff_n else ()
    return lead + base + shape


def _allocate(
    out: np.ndarray | None, shape: tuple[int, ...], dtype: type, layout: Layout
) -> np.ndarray:
    if out is None:
        return np.zeros(shape, dtype=dtype)
    if not isinstance(out, np.ndarray) or out.shape != shape or out.dtype != dtype:
        raise ValueError(
            f"out must be a numpy array of shape {shape} and dtype "
            f"{np.dtype(dtype).name}, got {getattr(out, 'shape', None)} and "
            f"{getattr(out, 'dtype', type(out).__name__)}"
        )
    if layout != "packed":
        out[...] = 0
    return out


def _write(target: np.ndarray, layout: Layout, L: int, n: int, row: np.ndarray) -> None:
    """Store the row ``m = -n..n`` of degree ``n``."""
    if layout == "packed":
        target[n * n : (n + 1) ** 2] = row
    elif layout == "square":
        target[n, L - n : L + n + 1] = row
    else:
        target[n, : n + 1] = row[n:]
        if n:
            target[n, -n:] = row[:n]


def _sweep(
    L: int,
    xv: np.ndarray,
    sv: np.ndarray,
    kind: Kind,
    normalization: Norm,
    csphase: bool,
    diff_n: int,
    wrt: Wrt,
    phases: tuple[np.ndarray, np.ndarray | None] | None,
) -> Iterator[tuple[int, list[np.ndarray]]]:
    """Yield ``(n, [F, dF, d²F][:diff_n + 1])`` with float rows ``m = -n..n``.

    ``phases`` is None (Legendre functions) or :func:`_phase_table`.
    """
    ndim = np.broadcast(xv, sv).ndim
    for n, (mant, exp) in enumerate(_numeric.kernel_rows(L, xv, sv)):
        col = (2 * n + 1,) + (1,) * ndim
        f_mant, f_exp = row_kernel_factors(n, kind, normalization, csphase)
        factor = (f_mant.reshape(col), f_exp.reshape(col))
        rows = [
            _numeric.to_float(m_, e_, factor)
            for m_, e_ in _numeric.row_theta_derivatives(n, mant, exp, diff_n)
        ]
        if wrt == "x" and diff_n:
            limits = x_pole_limits(n, np.arange(-n, n + 1), normalization, csphase)
            rows = theta_to_x(rows, xv, sv, limits)
        if phases is not None:
            first, second = phases
            lo, hi = L - n, L + n + 1
            if second is None:
                rows = [_numeric.times_trig(r, first[lo:hi]) for r in rows]
            else:
                rows = [_numeric.times_phase(r, first[lo:hi], second[lo:hi]) for r in rows]
        yield n, rows


def _phase_table(
    L: int, phi: np.ndarray, real: bool
) -> tuple[np.ndarray, np.ndarray | None]:
    """``(cos(mφ), sin(mφ))``, or ``(cos(mφ) / sin(|m|φ), None)`` if ``real``,
    for ``m = -L..L``.

    The complex phase is kept as two real tables and applied part by part
    (:func:`polyharmonics._numeric.times_phase`), so that unnormalized values that
    overflow to ``inf`` give no NaN where the exact factor is 0.
    """
    ms = np.arange(-L, L + 1).reshape((2 * L + 1,) + (1,) * phi.ndim)
    if not real:
        return np.cos(ms * phi), np.sin(ms * phi)
    return np.where(ms >= 0, np.cos(ms * phi), np.sin(-ms * phi)), None


# --- symbolic ---------------------------------------------------------------------------


def _symbolic_legendre(L: int, polar: bool) -> list[Expr]:
    pols: list[Expr] = [Integer(1)]
    if L >= 1:
        pols.append(x)
    for k in range(2, L + 1):
        pols.append(expand(((2 * k - 1) * x * pols[-1] - (k - 1) * pols[-2]) / k))
    if polar:
        return [p.subs(x, cos(th)) for p in pols]
    return pols


def _symbolic_assoc(
    L: int, polar: bool, csphase: bool, normalization: Norm
) -> dict[tuple[int, int], Expr]:
    """``{(n, m): P_n^m}`` from the recurrence in n for each order, with
    ``P_n^m = (1 - x^2)^(m/2) Q_n^m(x)``: ``Q_m^m = (2m-1)!!``,
    ``Q_{m+1}^m = (2m+1) x Q_m^m`` and
    ``(l-m+1) Q_{l+1}^m = (2l+1) x Q_l^m - (l+m) Q_{l-1}^m``."""
    px = Poly(x, x, domain="QQ")
    bases: dict[tuple[int, int], Expr] = {}
    for a in range(L + 1):
        q_prev = Poly(int(factorial2(2 * a - 1)), x, domain="QQ")
        column = [q_prev]
        if a + 1 <= L:
            column.append((2 * a + 1) * px * q_prev)
        for ell in range(a + 1, L):
            column.append(
                ((2 * ell + 1) * px * column[-1] - (ell + a) * column[-2])
                * Rational(1, ell - a + 1)
            )
        for offset, q in enumerate(column):
            q_expr = q.as_expr()
            if polar:
                bases[(a + offset, a)] = _polar(q_expr, a)
            elif a == 0:
                bases[(offset, 0)] = expand(q_expr)
            else:
                bases[(a + offset, a)] = expand(
                    (1 - x**2) ** Rational(a, 2) * q_expr, **_EXPAND
                )
    result: dict[tuple[int, int], Expr] = {}
    for n in range(L + 1):
        for m in range(-n, n + 1):
            result[(n, m)] = _assemble_symbolic(
                n, m, polar, csphase, normalization, bases[(n, abs(m))]
            )
    return result


# --- public functions -------------------------------------------------------------------


@overload
def legendre_all(
    L: SupportsIndex, /, *, at: None = ..., polar: bool = ..., xp: None = ...
) -> list[Expr]: ...
@overload
def legendre_all(
    L: SupportsIndex, /, *, at: ArrayLike, polar: bool = ..., xp: None = ...
) -> NDArray[np.float64]: ...
@overload
def legendre_all(
    L: SupportsIndex, /, *, at: Any = ..., polar: bool = ..., xp: Any = ...
) -> Any: ...
def legendre_all(
    L: SupportsIndex, /, *, at: Any = None, polar: bool = False, xp: Any = None
) -> Any:
    """
    Legendre polynomials ``P_0, ..., P_L``.

    Args:
        L (int): Positional-only. The maximum degree, an integer greater than or equal
            to 0.
        at (float, array-like, None): Keyword-only. The point(s) where the polynomials
            are evaluated. If None (default) the symbolic expressions are returned.
        polar (bool): Keyword-only. If True, use ``x = cos θ`` (``at`` is θ in radians
            and the expressions are in terms of θ).
        xp (namespace, None): Keyword-only. Array namespace for the array API path
            (see :mod:`polyharmonics.all_degrees`); None (default) detects it from
            ``at``. It is validated (``TypeError`` if it is not a namespace) but
            ignored for symbolic results.

    Returns:
        A list of ``L + 1`` sympy expressions if ``at`` is None, else an array of shape
        ``(L + 1, *shape)`` with ``P_n`` at index ``n`` (also for a scalar ``at``).

    Examples:
        >>> legendre_all(2)
        [1, x, 3*x**2/2 - 1/2]
        >>> legendre_all(3, at=0.5)
        array([ 1.    ,  0.5   , -0.125 , -0.4375])
        >>> legendre_all(2, at=[0.0, 1.0]).shape
        (3, 2)
    """
    L = _check_degree(L)
    polar = check_polar(polar)
    _array_api.check_xp(xp)
    if at is None:
        return _symbolic_legendre(L, polar)
    namespace = _array_api.resolve_namespace(xp, at)
    if namespace is not None:
        points = _array_api.as_real_array(at, namespace, "at")
        return _array_api.legendre_all(
            L, namespace.cos(points) if polar else points, namespace
        )
    values, _ = as_points(at, "at")
    points = np.asarray(values)
    return _numeric.legendre_p_rows(L, np.cos(points) if polar else points)


@overload
def associated_legendre_all(
    L: SupportsIndex,
    /,
    *,
    at: None = ...,
    polar: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    out: None = ...,
    diff_n: int = ...,
    wrt: Wrt = ...,
    xp: None = ...,
) -> dict[tuple[int, int], Any]: ...
@overload
def associated_legendre_all(
    L: SupportsIndex,
    /,
    *,
    at: ArrayLike,
    polar: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    out: NDArray[np.float64] | None = ...,
    diff_n: int = ...,
    wrt: Wrt = ...,
    xp: None = ...,
) -> NDArray[np.float64]: ...
@overload
def associated_legendre_all(
    L: SupportsIndex,
    /,
    *,
    at: Any = ...,
    polar: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    out: NDArray[np.float64] | None = ...,
    diff_n: int = ...,
    wrt: Wrt = ...,
    xp: Any = ...,
) -> Any: ...
def associated_legendre_all(
    L: SupportsIndex,
    /,
    *,
    at: Any = None,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm = "unnormalized",
    layout: Layout = "packed",
    out: NDArray[np.float64] | None = None,
    diff_n: int = 0,
    wrt: Wrt = "theta",
    xp: Any = None,
) -> Any:
    """
    Associated Legendre functions ``P_n^m`` for ``0 <= n <= L`` and ``-n <= m <= n``.

    The values are those of :func:`~polyharmonics.associated_legendre` with the same
    ``polar``, ``csphase``, ``normalization``, ``diff_n`` and ``wrt``, computed in one
    sweep of the recurrence (see :mod:`polyharmonics.all_degrees` for the layouts, the
    memory use and the range). With ``layout="scipy"`` and ``csphase=True`` they equal
    ``scipy.special.assoc_legendre_p_all(L, L, x, diff_n=diff_n)`` (without its leading
    axis when ``diff_n=0``; with ``wrt="x"`` for derivatives, since scipy differentiates
    with respect to x).

    Args:
        L (int): Positional-only. The maximum degree (>= 0).
        at (float, array-like, None): Keyword-only. The point(s): x in ``[-1, 1]``, or θ
            in radians if ``polar``. If None (default) the symbolic expressions are
            returned.
        polar (bool): Keyword-only. Use ``x = cos θ``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.
        normalization (Norm): Keyword-only. ``"unnormalized"`` (default),
            ``"orthonormal"``, ``"4pi"`` or ``"schmidt"``. The unnormalized values
            overflow for high degrees: prefer a normalized convention when L is large.
        layout (str): Keyword-only. ``"packed"`` (default), ``"square"`` or ``"scipy"``.
        out (numpy.ndarray, None): Keyword-only. Float64 array of the output shape to
            store the result in (numpy path only).
        diff_n (int): Keyword-only. 0 (default), 1 or 2: add a leading axis with the
            derivatives.
        wrt (str): Keyword-only. ``"theta"`` (default) or ``"x"``, the variable of the
            derivatives (see :func:`~polyharmonics.associated_legendre`).
        xp (namespace, None): Keyword-only. Array namespace (see
            :mod:`polyharmonics.all_degrees`); None detects it from ``at``. Ignored
            (but validated) for symbolic results.

    Returns:
        A float array of shape ``[diff_n + 1,] (L+1)², *shape`` (packed) or
        ``[diff_n + 1,] L+1, 2L+1, *shape`` (square and scipy layouts). With
        ``at=None``, a dict ``{(n, m): expression}`` (``{(n, m): (P, dP, ...)}`` if
        ``diff_n > 0``).

    Examples:
        >>> associated_legendre_all(1, at=0.5)
        array([ 1.       , -0.4330127,  0.5      ,  0.8660254])
        >>> associated_legendre_all(1, polar=True)
        {(0, 0): 1, (1, -1): -sin(θ)/2, (1, 0): cos(θ), (1, 1): sin(θ)}
        >>> associated_legendre_all(2, at=[0.1, 0.2], layout="scipy").shape
        (3, 5, 2)
        >>> p = associated_legendre_all(3000, polar=True, at=np.radians(11.5),
        ...                             normalization="orthonormal")
        >>> float(p[lm_index(3000, 500)])
        2.411353740
    """
    L = _check_degree(L)
    _array_api.check_xp(xp)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    layout = _check_layout(layout)
    diff_n = check_diff_n(diff_n)
    wrt = check_wrt(wrt)
    polar = check_polar(polar)
    if at is None:
        if out is not None:
            raise TypeError("out can only be used with numeric values (at is None)")
        result = _symbolic_assoc(L, polar, csphase, normalization)
        if diff_n == 0:
            return result
        return {
            key: symbolic_derivatives(value, polar, wrt, diff_n)
            for key, value in result.items()
        }
    namespace = _array_api.resolve_namespace(xp, at)
    if namespace is not None:
        if out is not None:
            raise TypeError("out is only supported by the numpy implementation")
        return _array_api.associated_legendre_all(
            L,
            at,
            namespace,
            polar=polar,
            csphase=csphase,
            normalization=normalization,
            layout=layout,
            diff_n=diff_n,
            wrt=wrt,
        )
    values, _ = as_points(at, "at")
    points = np.asarray(values)
    if polar:
        xv, sv = np.cos(points), np.sin(points)
    else:
        if (L >= 1 or diff_n) and np.any(np.abs(points) > 1):
            raise ValueError(
                "the points in at must lie in [-1, 1] (use polar=True to pass angles)"
            )
        xv = points
        sv = _numeric.sin_from_cos(points)
    result_array = _allocate(
        out, _full_shape(layout, L, points.shape, diff_n), np.float64, layout
    )
    for n, rows in _sweep(L, xv, sv, "legendre", normalization, csphase, diff_n, wrt, None):
        for k, row in enumerate(rows):
            _write(result_array[k] if diff_n else result_array, layout, L, n, row)
    return result_array


@overload
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    diff_n: int = ...,
    xp: None = ...,
) -> dict[tuple[int, int], Any]: ...
@overload
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    real: Literal[False] = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    diff_n: int = ...,
    xp: None = ...,
) -> NDArray[np.complex128]: ...
@overload
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    real: Literal[True],
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    diff_n: int = ...,
    xp: None = ...,
) -> NDArray[np.float64]: ...
@overload
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    real: Literal[False] = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    diff_n: int = ...,
    xp: None = ...,
) -> NDArray[np.complex128]: ...
@overload
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    real: Literal[True],
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    diff_n: int = ...,
    xp: None = ...,
) -> NDArray[np.float64]: ...
@overload
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: Any = ...,
    phi: Any = ...,
    *,
    theta: Any = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    layout: Layout = ...,
    diff_n: int = ...,
    xp: Any = ...,
) -> Any: ...
def spherical_harmonic_all(
    L: SupportsIndex,
    /,
    th: Any = None,
    phi: Any = None,
    *,
    theta: Any = None,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    layout: Layout = "packed",
    diff_n: int = 0,
    xp: Any = None,
) -> Any:
    """
    Spherical harmonics ``Y_n^m`` (or ``S_n^m``) for ``0 <= n <= L``, ``-n <= m <= n``.

    The values are those of :func:`~polyharmonics.spherical_harmonic` with the same
    ``real``, ``csphase``, ``normalization`` and ``diff_n`` (θ-derivatives only),
    computed in one sweep (see :mod:`polyharmonics.all_degrees`). With
    ``csphase=True`` and ``layout="scipy"`` the complex values equal
    ``scipy.special.sph_harm_y_all(L, L, th, phi)``. With ``diff_n=1``, scipy returns
    ``(Y, grad)`` with ``grad[..., 0] = ∂Y/∂θ`` and ``grad[..., 1] = ∂Y/∂φ``; here the
    result is the array ``[Y, ∂Y/∂θ]`` (``∂Y/∂φ = i m Y``; see
    :func:`~polyharmonics.surface_gradient` for the gradient on the sphere).

    Args:
        L (int): Positional-only. The maximum degree (>= 0).
        th (float, array-like, None): The polar angle θ in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians. ``th`` and
            ``phi`` must both be given (broadcastable) or both be None (symbolic).
        theta (float, array-like, None): Keyword-only alias of ``th``.
        real (bool): Keyword-only. Real harmonics ``S_n^m`` instead of the complex ones.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.
        normalization (Norm): Keyword-only. ``"orthonormal"`` (default), ``"4pi"``,
            ``"schmidt"`` or ``"unnormalized"``.
        layout (str): Keyword-only. ``"packed"`` (default), ``"square"`` or ``"scipy"``.
        diff_n (int): Keyword-only. 0 (default), 1 or 2: add a leading axis with
            ``Y``, ``∂Y/∂θ`` and ``∂²Y/∂θ²``.
        xp (namespace, None): Keyword-only. Array namespace; None detects it from the
            angles. Ignored (but validated) for symbolic results.

    Returns:
        A complex (float if ``real``) array of shape ``[diff_n + 1,] (L+1)², *shape``
        (packed) or ``[diff_n + 1,] L+1, 2L+1, *shape``, where ``shape`` is the
        broadcast shape of the angles. Without angles, a dict ``{(n, m): expression}``.

    Examples:
        >>> from polyharmonics import spherical_harmonic
        >>> y = spherical_harmonic_all(2, 0.3, 1.2)
        >>> y.shape
        (9,)
        >>> complex(y[lm_index(2, 1)]) == spherical_harmonic(2, 1, 0.3, 1.2)
        True
        >>> spherical_harmonic_all(1, real=True)[(1, -1)]
        sqrt(3)*sin(θ)*sin(φ)/(2*sqrt(pi))
    """
    th = _resolve_theta(th, theta)
    L = _check_degree(L)
    _array_api.check_xp(xp)
    real = check_real(real)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    layout = _check_layout(layout)
    diff_n = check_diff_n(diff_n)
    if (th is None) != (phi is None):
        raise ValueError("th (or theta) and phi must both be provided or both be None")
    if th is None:
        legendre = _symbolic_assoc(L, True, False, "unnormalized")
        result = {
            (n, m): _symbolic(
                n, m, csphase, normalization, real, lambda n_, k_: legendre[(n_, k_)]
            )
            for n in range(L + 1)
            for m in range(-n, n + 1)
        }
        if diff_n == 0:
            return result
        return {
            key: symbolic_derivatives(value, True, "theta", diff_n)
            for key, value in result.items()
        }
    namespace = _array_api.resolve_namespace(xp, th, phi)
    if namespace is not None:
        return _array_api.spherical_harmonic_all(
            L,
            th,
            phi,
            namespace,
            real=real,
            csphase=csphase,
            normalization=normalization,
            layout=layout,
            diff_n=diff_n,
        )
    th_values, _ = as_points(th, "th")
    phi_values, _ = as_points(phi, "phi")
    _check_broadcast(th_values, phi_values)
    th_arr, phi_arr = np.broadcast_arrays(np.asarray(th_values), np.asarray(phi_values))
    kind: Kind = "real" if real else "complex"
    result_array = np.zeros(
        _full_shape(layout, L, th_arr.shape, diff_n), dtype=float if real else complex
    )
    phases = _phase_table(L, phi_arr, real)
    sweep = _sweep(
        L,
        np.cos(th_arr),
        np.sin(th_arr),
        kind,
        normalization,
        csphase,
        diff_n,
        "theta",
        phases,
    )
    for n, rows in sweep:
        for k, row in enumerate(rows):
            _write(result_array[k] if diff_n else result_array, layout, L, n, row)
    return result_array


def _packed_coefficients(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
) -> np.ndarray:
    if isinstance(coeffs, Mapping):
        if not coeffs:
            raise ValueError("coeffs must not be empty")
        items = []
        for key, value in coeffs.items():
            if not isinstance(key, tuple) or len(key) != 2:
                raise TypeError(f"the keys must be (n, m) tuples, got {key!r}")
            items.append((_check_order(*key), complex(value)))  # type: ignore[arg-type]
        degree = max(n for (n, _), _ in items)
        is_complex = any(v.imag != 0 for _, v in items)
        packed = np.zeros((degree + 1) ** 2, dtype=complex if is_complex else float)
        for (n, m), value in items:
            packed[n * n + n + m] += value if is_complex else value.real
        return packed
    array = np.asarray(coeffs)
    if array.dtype.kind not in "iufc":
        raise TypeError("coeffs must be a numeric array or a {(n, m): c} mapping")
    if array.ndim != 1:
        raise ValueError(f"coeffs must be one-dimensional, got shape {array.shape}")
    size = array.shape[0]
    if size == 0 or math.isqrt(size) ** 2 != size:
        raise ValueError(f"the length of coeffs must be (L+1)^2, got {size}")
    return array.astype(complex if array.dtype.kind == "c" else float)


@overload
def synthesize(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    th: float,
    phi: float,
    *,
    theta: None = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> complex | float: ...
@overload
def synthesize(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    th: None = ...,
    *,
    phi: float,
    theta: float,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> complex | float: ...
@overload
def synthesize(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> complex | float | NDArray[np.complex128] | NDArray[np.float64]: ...
@overload
def synthesize(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> complex | float | NDArray[np.complex128] | NDArray[np.float64]: ...
def synthesize(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
) -> complex | float | NDArray[np.complex128] | NDArray[np.float64]:
    """
    Evaluate the spherical harmonic series ``f(θ, φ) = Σ c_nm Y_n^m(θ, φ)``.

    The harmonics are those of :func:`~polyharmonics.spherical_harmonic` (or of
    :func:`~polyharmonics.real_spherical_harmonic` if ``real``) in the given convention.
    The sum is accumulated degree by degree during the sweep of the recurrence, so the
    memory use is O(L N) instead of the O(L² N) of :func:`spherical_harmonic_all`.

    Args:
        coeffs: Positional-only. The coefficients, either a one-dimensional array in
            packed layout (``coeffs[n*n + n + m]``, length ``(L+1)²``) or a mapping
            ``{(n, m): c_nm}`` (sympy numbers are converted to floats).
        th (float, array-like): The polar angle θ in radians.
        phi (float, array-like): The azimuthal angle φ in radians. Both angles are
            required (``ValueError`` if one of them is missing).
        theta (float, array-like, None): Keyword-only alias of ``th``.
        real (bool): Keyword-only. Use the real harmonics ``S_n^m``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.
        normalization (Norm): Keyword-only. ``"orthonormal"`` (default), ``"4pi"``,
            ``"schmidt"`` or ``"unnormalized"``.

    Returns:
        A ``complex`` (``float`` for real harmonics with real coefficients) for scalar
        angles, or an array with the broadcast shape of the angles.

    Examples:
        >>> synthesize({(1, 0): 2.0}, 0.0, 0.0, real=True)
        0.97720502380584
        >>> synthesize([1.0, 0.0, 0.0, 0.0], th=1.0, phi=2.0)
        (0.28209479177387814+0j)
    """
    th = _resolve_theta(th, theta)
    real = check_real(real)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    if th is None or phi is None:
        # A missing angle is a ValueError, as in spherical_harmonic (where both None
        # gives the symbolic expression; synthesize has no symbolic form).
        raise ValueError("synthesize needs both angles: th (or theta) and phi")
    packed = _packed_coefficients(coeffs)
    L = math.isqrt(packed.shape[0]) - 1
    th_values, th_scalar = as_points(th, "th")
    phi_values, phi_scalar = as_points(phi, "phi")
    _check_broadcast(th_values, phi_values)
    th_arr, phi_arr = np.broadcast_arrays(np.asarray(th_values), np.asarray(phi_values))
    kind: Kind = "real" if real else "complex"
    is_real = real and packed.dtype.kind != "c"
    total = np.zeros(th_arr.shape, dtype=float if is_real else complex)
    phases = _phase_table(L, phi_arr, real)
    sweep = _sweep(
        L,
        np.cos(th_arr),
        np.sin(th_arr),
        kind,
        normalization,
        csphase,
        0,
        "theta",
        phases,
    )
    for n, (row,) in sweep:
        # Only the nonzero coefficients: 0 * inf (an unnormalized harmonic beyond the
        # float range) would give NaN.
        coefficients = packed[n * n : (n + 1) ** 2]
        used = np.flatnonzero(coefficients)
        if used.size:
            total = total + np.tensordot(coefficients[used], row[used], axes=(0, 0))
    if th_scalar and phi_scalar:
        return float(total) if is_real else complex(total)
    return total
