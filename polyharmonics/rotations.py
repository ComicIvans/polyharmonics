"""Rotations: Wigner ``d`` and ``D`` matrices and rotation of harmonic expansions.

Rotation convention
    A rotation is given by its z-y-z Euler angles ``(α, β, γ)`` and acts *actively* on
    the points of the sphere through the matrix

    ``R(α, β, γ) = R_z(α) R_y(β) R_z(γ)``

    (:func:`rotation_matrix`), where ``R_z(t)`` and ``R_y(t)`` are counterclockwise
    rotations by the angle ``t`` about the fixed z and y axes (right-hand rule). Read
    from right to left this is a rotation by ``γ`` about z, then by ``β`` about the
    fixed y axis, then by ``α`` about the fixed z axis; it is also the rotation by
    ``α`` about z followed by ``β`` about the new y' axis and ``γ`` about the new z''
    axis (intrinsic z-y'-z''). The rotation of a function is ``(R f)(r) = f(R⁻¹ r)``:
    the graph of ``f`` is carried along with the points.

Wigner matrices
    With the spherical harmonics ``Y_n^m`` of this package (without the
    Condon-Shortley phase), the matrices returned by :func:`wigner_D_matrix` satisfy,
    for every point ``r`` of the sphere,

    ``Y_n^m(R⁻¹ r) = Σ_{m'} Y_n^{m'}(r) D^n_{m'm}(α, β, γ)``

    and ``D^n_{m'm}(α, β, γ) = e^{-i m' α} d^n_{m'm}(β) e^{-i m γ}``. Since the
    harmonics of this package are ``(-1)^m`` times the Condon-Shortley ones, these
    matrices are

    ``D^n_{m'm} = (-1)^{m'-m} D^n_{m'm}|_CS``,  ``d^n_{m'm}(β) = (-1)^{m'-m}
    d^n_{m'm}(β)|_CS = d^n_{m'm}(-β)|_CS = d^n_{m m'}(β)|_CS``

    where ``D|_CS`` and ``d|_CS`` are the standard matrices of Wigner, Edmonds and
    Varshalovich, ``⟨n m'| e^{-iαJ_z} e^{-iβJ_y} e^{-iγJ_z} |n m⟩`` (those of
    ``sympy.physics.quantum.spin.Rotation.D`` and ``Rotation.d`` and of Wikipedia),
    which satisfy the same law with the Condon-Shortley harmonics (for example
    ``scipy.special.sph_harm_y``). Every function takes ``csphase=True`` to return
    those standard matrices instead. Both choices are unitary representations:
    ``D(R₁) D(R₂) = D(R₁ R₂)``.

    Matrices are indexed by ``m' + n`` (rows) and ``m + n`` (columns), that is with
    the orders in increasing order ``-n, ..., n``. Only integer degrees are supported
    (the half-integer representations do not act on spherical harmonics).

Real harmonics
    With ``real=True`` the matrices act on the real harmonics ``S_n^m`` of
    :func:`~polyharmonics.real_spherical_harmonic` in the same way,
    ``S_n^m(R⁻¹ r) = Σ_{m'} S_n^{m'}(r) D^n_{m'm}``, and are real orthogonal.

Rotation of expansions
    If ``f = Σ c_nm Y_n^m`` then ``f(R⁻¹ r) = Σ c'_nm Y_n^m(r)`` with
    ``c'_n = D^n c_n`` for every degree (:func:`rotate_coefficients`). The inverse
    rotation has the angles ``(-γ, -β, -α)``.

Numerical method
    The numeric ``d`` matrices are computed from the eigenvectors ``V`` of the real
    symmetric tridiagonal matrix of ``J_x`` (whose eigenvalues are the integers
    ``-n..n``): since ``J_y = U J_x U†`` with ``U = diag((-i)^m)``,
    ``d(β) = U V diag(e^{-ikβ}) Vᵀ U†``, which only needs ``cos(kβ)`` and
    ``sin(kβ)``. This is the method of Trapani and Navaza (2006), with
    ``V = d(π/2)`` up to the signs of its columns, and it is stable for any degree:
    the error is absolute, about ``n·1e-16``, so the matrices stay unitary to that
    accuracy. Entries much smaller than that (for instance ``d^n_{n,-n}(β) =
    sin^{2n}(β/2)`` for small β) are not computed with relative accuracy.

    The eigen-decomposition costs ``O(n³)`` operations (about a second at
    ``n = 1000``) and is cached: for all the degrees ``n <= 100``, and for the two
    most recently used degrees ``100 < n <= 1000`` (at most about 64 MB). A single
    entry (:func:`wigner_small_d`, :func:`wigner_D`) of a larger degree recomputes
    it on every call, so many entries of such a degree should be taken from one
    :func:`wigner_small_d_matrix` or :func:`wigner_D_matrix` instead.
"""

from __future__ import annotations

import math
from functools import lru_cache
from typing import Any, Literal, Mapping, SupportsIndex, cast, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import (
    Basic,
    Expr,
    I,
    Integer,
    Matrix,
    cos,
    exp,
    expand,
    factorial,
    simplify,
    sin,
    sqrt,
    sympify,
)

from ._validation import as_int, as_points
from .conventions import Norm, check_csphase, check_normalization, check_real

__all__ = [
    "rotation_matrix",
    "wigner_small_d",
    "wigner_small_d_matrix",
    "wigner_D",
    "wigner_D_matrix",
    "rotate_coefficients",
]

# Degrees whose J_x eigensystem is always cached (about 5 MB in all up to 100), and the
# bound of the small LRU cache of larger degrees (a (2j+1)^2 float64 matrix: 32 MB at
# j = 1000, so the two cached entries hold at most about 64 MB).
_CACHE_MAX_DEGREE = 100
_LARGE_CACHE_MAX_DEGREE = 1000
_LARGE_CACHE_SIZE = 2


# --- validation -------------------------------------------------------------------------


def _check_j(j: object) -> int:
    value = as_int(j, "j")
    if value < 0:
        raise ValueError(f"j must be greater than or equal to 0, got {value}")
    return value


def _check_orders(j: object, mp: object, m: object) -> tuple[int, int, int]:
    j_ = _check_j(j)
    mp_ = as_int(mp, "mp")
    m_ = as_int(m, "m")
    if abs(mp_) > j_ or abs(m_) > j_:
        raise ValueError(
            f"the orders must satisfy |mp| <= j and |m| <= j, got j={j_}, mp={mp_}, m={m_}"
        )
    return j_, mp_, m_


def _check_exact(exact: object) -> bool:
    if not isinstance(exact, (bool, np.bool_)):
        raise TypeError(f"exact must be a bool, got {exact!r}")
    return bool(exact)


def _is_symbolic(value: object) -> bool:
    return isinstance(value, Basic) and bool(value.free_symbols)


def _symbolic_mode(exact: bool, *angles: object) -> bool:
    """True if the result must be a sympy expression."""
    return exact or any(_is_symbolic(angle) for angle in angles)


def _as_sympy_angle(value: object, name: str) -> Expr:
    if isinstance(value, Basic):
        if not isinstance(value, Expr) or value.is_real is False:
            raise TypeError(f"{name} must be a real angle, got {value!r}")
        return value
    if isinstance(value, (bool, np.bool_)) or np.ndim(cast(Any, value)) != 0:
        raise TypeError(f"{name} must be a scalar real angle for exact results")
    angle, _ = as_points(value, name)
    return cast(Expr, sympify(value if isinstance(value, int) else angle))


def _as_angles(
    *named: tuple[object, str],
) -> tuple[list[np.ndarray], bool]:
    """Numeric angles broadcast together, and whether all of them were scalars."""
    values = []
    scalar = True
    for value, name in named:
        points, is_scalar = as_points(value, name)
        values.append(np.asarray(points, dtype=float))
        scalar = scalar and is_scalar
    try:
        arrays = np.broadcast_arrays(*values)
    except ValueError:
        shapes = ", ".join(str(v.shape) for v in values)
        raise ValueError(f"the angles cannot be broadcast together: {shapes}") from None
    return [np.asarray(a) for a in arrays], scalar


# --- rotation matrix --------------------------------------------------------------------


@overload
def rotation_matrix(alpha: float, beta: float, gamma: float, /) -> NDArray[np.float64]: ...
@overload
def rotation_matrix(
    alpha: ArrayLike | Expr, beta: ArrayLike | Expr, gamma: ArrayLike | Expr, /
) -> NDArray[np.float64] | Matrix: ...
def rotation_matrix(
    alpha: ArrayLike | Expr, beta: ArrayLike | Expr, gamma: ArrayLike | Expr, /
) -> NDArray[np.float64] | Matrix:
    """
    The 3x3 rotation matrix ``R_z(α) R_y(β) R_z(γ)`` of the z-y-z Euler angles.

    This is the active rotation of the points used by every function of
    :mod:`polyharmonics.rotations`: ``Y_n^m(R⁻¹ r) = Σ_{m'} Y_n^{m'}(r)
    D^n_{m'm}(α, β, γ)`` with the matrices of :func:`wigner_D_matrix`.

    Args:
        alpha (float, array-like, sympy expression): Positional-only. The first Euler
            angle, a rotation about the fixed z axis applied last.
        beta (float, array-like, sympy expression): Positional-only. The rotation
            about the fixed y axis.
        gamma (float, array-like, sympy expression): Positional-only. The rotation
            about the fixed z axis applied first.

    Returns:
        A ``(3, 3)`` numpy array, an array of shape ``(..., 3, 3)`` for array angles
        (broadcast together), or a sympy ``Matrix`` if an angle is symbolic.

    Examples:
        >>> import numpy as np
        >>> R = rotation_matrix(0.0, np.pi / 2, 0.0)  # the z axis goes to the x axis
        >>> np.round(R @ [0.0, 0.0, 1.0], 12) + 0.0
        array([1., 0., 0.])
        >>> from sympy import Symbol
        >>> rotation_matrix(Symbol("a"), 0, 0)
        Matrix([
        [cos(a), -sin(a), 0],
        [sin(a),  cos(a), 0],
        [     0,       0, 1]])
    """
    if _symbolic_mode(False, alpha, beta, gamma):
        a, b, g = (
            _as_sympy_angle(v, n)
            for v, n in ((alpha, "alpha"), (beta, "beta"), (gamma, "gamma"))
        )
        rz_a = Matrix([[cos(a), -sin(a), 0], [sin(a), cos(a), 0], [0, 0, 1]])
        ry_b = Matrix([[cos(b), 0, sin(b)], [0, 1, 0], [-sin(b), 0, cos(b)]])
        rz_g = Matrix([[cos(g), -sin(g), 0], [sin(g), cos(g), 0], [0, 0, 1]])
        return rz_a * ry_b * rz_g
    (a_, b_, g_), _ = _as_angles((alpha, "alpha"), (beta, "beta"), (gamma, "gamma"))
    ca, sa, cb, sb, cg, sg = (
        np.cos(a_),
        np.sin(a_),
        np.cos(b_),
        np.sin(b_),
        np.cos(g_),
        np.sin(g_),
    )
    rows = [
        [ca * cb * cg - sa * sg, -ca * cb * sg - sa * cg, ca * sb],
        [sa * cb * cg + ca * sg, -sa * cb * sg + ca * cg, sa * sb],
        [-sb * cg, sb * sg, cb],
    ]
    return np.stack([np.stack(row, axis=-1) for row in rows], axis=-2)


# --- numeric kernels --------------------------------------------------------------------


def _jx_eigensystem_uncached(j: int) -> tuple[np.ndarray, np.ndarray]:
    """Eigenvalues ``k`` (the integers ``-j..j``) and eigenvectors (columns) of ``J_x``.

    ``J_x`` is tridiagonal and persymmetric (it commutes with the reflection
    ``m -> -m``), so its eigenvectors are even or odd under the reflection and come
    from two symmetric tridiagonal problems of half the size.
    """
    if j == 0:
        values, vectors = np.zeros(1), np.ones((1, 1))
        values.setflags(write=False)
        vectors.setflags(write=False)
        return values, vectors
    size = 2 * j + 1
    m = np.arange(0, j)
    off = 0.5 * np.sqrt((j - m) * (j + m + 1.0))  # <m+1|J_x|m> for m = 0..j-1
    r = math.sqrt(0.5)
    vectors = np.zeros((size, size))
    # Even vectors: v[j] = y[0], v[j +- i] = y[i] / sqrt2.
    even = np.diag(off, 1) + np.diag(off, -1)
    even[0, 1] = even[1, 0] = math.sqrt(2.0) * off[0]
    even_values, even_vectors = np.linalg.eigh(even)
    vectors[j, : j + 1] = even_vectors[0]
    vectors[j + 1 :, : j + 1] = r * even_vectors[1:]
    vectors[:j, : j + 1] = r * even_vectors[1:][::-1]
    # Odd vectors: v[j] = 0, v[j +- i] = +-y[i-1] / sqrt2.
    odd = np.diag(off[1:], 1) + np.diag(off[1:], -1)
    odd_values, odd_vectors = np.linalg.eigh(odd)
    vectors[j + 1 :, j + 1 :] = r * odd_vectors
    vectors[:j, j + 1 :] = -r * odd_vectors[::-1]
    # The eigenvalues are integers: round away the rounding errors.
    values = np.rint(np.concatenate([even_values, odd_values]))
    values.setflags(write=False)
    vectors.setflags(write=False)
    return values, vectors


_jx_eigensystem_cached = lru_cache(maxsize=None)(_jx_eigensystem_uncached)
_jx_eigensystem_large = lru_cache(maxsize=_LARGE_CACHE_SIZE)(_jx_eigensystem_uncached)


def _jx_eigensystem(j: int) -> tuple[np.ndarray, np.ndarray]:
    """Cached :func:`_jx_eigensystem_uncached` (read-only arrays shared by callers)."""
    if j <= _CACHE_MAX_DEGREE:
        return _jx_eigensystem_cached(j)
    if j <= _LARGE_CACHE_MAX_DEGREE:
        return _jx_eigensystem_large(j)
    return _jx_eigensystem_uncached(j)


def _parity_signs(j: int, csphase: bool) -> tuple[np.ndarray, np.ndarray]:
    """Mask of even ``m' - m`` and the sign of each entry of ``d`` in terms of C or S.

    ``d_{m'm} = sign * (C if m' - m is even else S)`` with ``C = V diag(cos kβ) Vᵀ`` and
    ``S = V diag(sin kβ) Vᵀ``.
    """
    m = np.arange(-j, j + 1)
    diff = m[:, None] - m[None, :]
    even = diff % 2 == 0
    sign = np.where(np.floor_divide(diff, 2) % 2 == 0, 1.0, -1.0)
    if csphase:
        sign = np.where(even, sign, -sign)
    return even, sign


def _d_matrix_numeric(j: int, beta: np.ndarray, csphase: bool) -> np.ndarray:
    """``d^j(β)`` for an array of angles: shape ``beta.shape + (2j+1, 2j+1)``."""
    k, vectors = _jx_eigensystem(j)
    angle = beta[..., None] * k
    c = (vectors * np.cos(angle)[..., None, :]) @ vectors.T
    s = (vectors * np.sin(angle)[..., None, :]) @ vectors.T
    even, sign = _parity_signs(j, csphase)
    return np.asarray(sign * np.where(even, c, s))


def _d_entry_numeric(
    j: int, mp: int, m: int, beta: np.ndarray, csphase: bool
) -> np.ndarray:
    k, vectors = _jx_eigensystem(j)
    weights = vectors[mp + j] * vectors[m + j]
    diff = mp - m
    sign = 1.0 if (diff // 2) % 2 == 0 else -1.0
    if diff % 2:
        if csphase:
            sign = -sign
        return np.asarray(sign * (np.sin(beta[..., None] * k) @ weights))
    return np.asarray(sign * (np.cos(beta[..., None] * k) @ weights))


def _real_basis_parts(j: int) -> tuple[np.ndarray, np.ndarray]:
    """The two diagonals of the unitary ``U`` with ``S_j^m = Σ_k U[m, k] Y_j^k``.

    ``U`` only has the entries ``U[m, m] = diagonal[m]`` and ``U[m, -m] =
    antidiagonal[m]`` (indices from ``-j``; ``antidiagonal[0] = 0``):
    ``S^a = (Y^a + (-1)^a Y^-a)/sqrt2`` and ``S^-a = (Y^a - (-1)^a Y^-a)/(i sqrt2)``.
    """
    a = np.arange(-j, j + 1)
    sign = np.where(a % 2 == 0, 1.0, -1.0)
    r = math.sqrt(0.5)
    diagonal = np.where(a > 0, r, np.where(a < 0, 1j * sign * r, 1.0)).astype(complex)
    antidiagonal = np.where(a > 0, sign * r, np.where(a < 0, -1j * r, 0.0)).astype(complex)
    return diagonal, antidiagonal


def _D_matrix_numeric(
    j: int,
    alpha: np.ndarray,
    beta: np.ndarray,
    gamma: np.ndarray,
    real: bool,
    csphase: bool,
) -> np.ndarray:
    """Library (or CS) ``D^j``, complex or real basis: shape ``angles + (2j+1, 2j+1)``."""
    m = np.arange(-j, j + 1)
    d = _d_matrix_numeric(j, beta, csphase)
    left = np.exp(-1j * alpha[..., None] * m)
    right = np.exp(-1j * gamma[..., None] * m)
    D = left[..., :, None] * d * right[..., None, :]
    if not real:
        return np.asarray(D)
    # The real-basis matrix is conj(U) D Uᵀ, computed with the two diagonals of U. With
    # csphase both bases are (-1)^m times those without the phase, and U only mixes
    # the orders m and -m (of the same parity), so U is the same in both conventions.
    diagonal, antidiagonal = _real_basis_parts(j)
    rows = diagonal.conj()[:, None] * D + antidiagonal.conj()[:, None] * D[..., ::-1, :]
    result = rows * diagonal + rows[..., ::-1] * antidiagonal
    return np.asarray(result.real)


# --- exact kernels ----------------------------------------------------------------------


def _d_entry_exact(j: int, mp: int, m: int, beta: Expr, csphase: bool) -> Expr:
    """Wigner's explicit sum, with the sign of the library (or CS) convention."""
    c = cos(beta / 2)
    s = sin(beta / 2)
    root = sqrt(factorial(j + mp) * factorial(j - mp) * factorial(j + m) * factorial(j - m))
    total: Expr = Integer(0)
    for k in range(max(0, m - mp), min(j + m, j - mp) + 1):
        # CS: (-1)^(mp - m + k); library: (-1)^k.
        sign = -1 if (k + (mp - m if csphase else 0)) % 2 else 1
        denominator = (
            factorial(j + m - k)
            * factorial(k)
            * factorial(mp - m + k)
            * factorial(j - mp - k)
        )
        total += (
            sign
            * root
            / denominator
            * c ** (2 * j + m - mp - 2 * k)
            * s ** (mp - m + 2 * k)
        )
    if not beta.free_symbols:
        return cast(Expr, expand(total))
    return total


def _D_entry_exact(
    j: int, mp: int, m: int, alpha: Expr, beta: Expr, gamma: Expr, csphase: bool
) -> Expr:
    phase = exp(-I * (mp * alpha + m * gamma))
    return cast(Expr, phase * _d_entry_exact(j, mp, m, beta, csphase))


def _real_basis_exact(j: int) -> Matrix:
    u = Matrix.zeros(2 * j + 1, 2 * j + 1)
    u[j, j] = Integer(1)
    r = 1 / sqrt(2)
    for a in range(1, j + 1):
        sign = -1 if a % 2 else 1
        u[j + a, j + a] = r
        u[j + a, j - a] = sign * r
        u[j - a, j + a] = -I * r
        u[j - a, j - a] = I * sign * r
    return u


def _real_entry(value: Expr) -> Expr:
    """Simplify an entry of a real-basis matrix, which is real, to a form without ``I``."""
    result = expand(value.rewrite(cos), complex=False)
    if result.has(I):
        result = simplify(result)
    return cast(Expr, result)


# --- public functions -------------------------------------------------------------------


@overload
def wigner_small_d(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    beta: float,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> float: ...
@overload
def wigner_small_d(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    beta: ArrayLike,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def wigner_small_d(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    beta: float | Expr,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[True],
) -> Expr: ...
@overload
def wigner_small_d(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    beta: ArrayLike | Expr,
    /,
    *,
    csphase: bool = ...,
    exact: bool = ...,
) -> Expr | float | NDArray[np.float64]: ...
def wigner_small_d(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    beta: ArrayLike | Expr,
    /,
    *,
    csphase: bool = False,
    exact: bool = False,
) -> Expr | float | NDArray[np.float64]:
    """
    Wigner's small d function ``d^j_{m'm}(β)`` in the convention of this package.

    ``d^j_{m'm}(β) = D^j_{m'm}(0, β, 0)`` is the rotation matrix of the harmonics
    ``Y_j^m`` for a rotation by ``β`` about the y axis (see :mod:`the module
    <polyharmonics.rotations>` for the conventions). It equals ``(-1)^{m'-m}`` times
    the standard (Condon-Shortley) ``d``, which is returned with ``csphase=True``.

    Args:
        j (int): Positional-only. The degree, ``j >= 0``.
        mp (int): Positional-only. The row order ``m'``, ``|m'| <= j``.
        m (int): Positional-only. The column order ``m``, ``|m| <= j``.
        beta (float, array-like, sympy expression): Positional-only. The angle in
            radians. A sympy expression with free symbols gives a symbolic result.
        csphase (bool): Keyword-only. Return the standard ``d`` of the harmonics with
            the Condon-Shortley phase instead.
        exact (bool): Keyword-only. Return an exact sympy expression also for a
            numeric angle (``sympy.pi / 3`` for example; floats become sympy Floats).

    Returns:
        A ``float`` (or an array with the shape of ``beta``), or a sympy expression in
        ``cos(β/2)`` and ``sin(β/2)``.

    Raises:
        ValueError: if ``j < 0`` or ``|m'| > j`` or ``|m| > j``.

    Note:
        The numeric value needs the eigen-decomposition of ``J_x`` of degree ``j``,
        which costs ``O(j³)`` (about a second at ``j = 1000``). It is cached for
        ``j <= 100`` and for the last two degrees ``100 < j <= 1000``; above that it
        is recomputed on every call. To get many entries of a large degree, compute
        :func:`wigner_small_d_matrix` once (or pass an array of angles).

    Examples:
        >>> from sympy import Symbol, pi
        >>> b = Symbol("beta", real=True)
        >>> wigner_small_d(1, 1, 0, b)
        sqrt(2)*sin(beta/2)*cos(beta/2)
        >>> wigner_small_d(1, 1, 0, b, csphase=True)
        -sqrt(2)*sin(beta/2)*cos(beta/2)
        >>> wigner_small_d(2, 1, -1, pi / 3, exact=True)
        1/2
        >>> wigner_small_d(1, 1, 0, 0.5)
        0.339005049421
    """
    j_, mp_, m_ = _check_orders(j, mp, m)
    csphase = check_csphase(csphase)
    exact = _check_exact(exact)
    if _symbolic_mode(exact, beta):
        return _d_entry_exact(j_, mp_, m_, _as_sympy_angle(beta, "beta"), csphase)
    (b,), scalar = _as_angles((beta, "beta"))
    values = _d_entry_numeric(j_, mp_, m_, b, csphase)
    return float(values) if scalar else values


# The scalar overload comes first on purpose: a sympy argument (typed ``Any`` because
# sympy has no stubs) then matches several overloads with different return types, so
# mypy infers ``Any`` for it instead of the numeric ``NDArray`` (tested in
# tests/test_rotations.py).
@overload
def wigner_small_d_matrix(
    j: SupportsIndex,
    beta: float,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> NDArray[np.float64]: ...
@overload
def wigner_small_d_matrix(
    j: SupportsIndex,
    beta: ArrayLike,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> NDArray[np.float64]: ...
@overload
def wigner_small_d_matrix(
    j: SupportsIndex, beta: float | Expr, /, *, csphase: bool = ..., exact: Literal[True]
) -> Matrix: ...
@overload
def wigner_small_d_matrix(
    j: SupportsIndex, beta: ArrayLike | Expr, /, *, csphase: bool = ..., exact: bool = ...
) -> Matrix | NDArray[np.float64]: ...
def wigner_small_d_matrix(
    j: SupportsIndex,
    beta: ArrayLike | Expr,
    /,
    *,
    csphase: bool = False,
    exact: bool = False,
) -> Matrix | NDArray[np.float64]:
    """
    The matrix ``d^j(β)`` of :func:`wigner_small_d`, with entry ``[m' + j, m + j]``.

    The numeric matrix is computed for all the orders at once with the stable method
    described in :mod:`the module <polyharmonics.rotations>` (absolute error of about
    ``j·1e-16``, also for degrees in the hundreds or thousands).

    Args:
        j (int): Positional-only. The degree, ``j >= 0``.
        beta (float, array-like, sympy expression): Positional-only. The angle in
            radians. For an array of angles the result has shape
            ``beta.shape + (2j+1, 2j+1)``.
        csphase (bool): Keyword-only. Return the standard (Condon-Shortley) matrix.
        exact (bool): Keyword-only. Return an exact sympy ``Matrix`` also for a
            numeric angle.

    Returns:
        A real orthogonal ``numpy`` array, or a sympy ``Matrix``.

    Examples:
        >>> from sympy import pi
        >>> wigner_small_d_matrix(1, pi / 2, exact=True)
        Matrix([
        [      1/2, -sqrt(2)/2,        1/2],
        [sqrt(2)/2,          0, -sqrt(2)/2],
        [      1/2,  sqrt(2)/2,        1/2]])
        >>> import numpy as np
        >>> d = wigner_small_d_matrix(30, 1.2)
        >>> bool(np.allclose(d @ d.T, np.eye(61)))
        True
    """
    j_ = _check_j(j)
    csphase = check_csphase(csphase)
    exact = _check_exact(exact)
    if _symbolic_mode(exact, beta):
        b = _as_sympy_angle(beta, "beta")
        return Matrix(
            2 * j_ + 1,
            2 * j_ + 1,
            lambda r, c: _d_entry_exact(j_, r - j_, c - j_, b, csphase),
        )
    (b_,), _ = _as_angles((beta, "beta"))
    return _d_matrix_numeric(j_, b_, csphase)


@overload
def wigner_D(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    alpha: float,
    beta: float,
    gamma: float,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> complex: ...
@overload
def wigner_D(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    alpha: ArrayLike,
    beta: ArrayLike,
    gamma: ArrayLike,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> complex | NDArray[np.complex128]: ...
@overload
def wigner_D(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    alpha: float | Expr,
    beta: float | Expr,
    gamma: float | Expr,
    /,
    *,
    csphase: bool = ...,
    exact: Literal[True],
) -> Expr: ...
@overload
def wigner_D(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    alpha: ArrayLike | Expr,
    beta: ArrayLike | Expr,
    gamma: ArrayLike | Expr,
    /,
    *,
    csphase: bool = ...,
    exact: bool = ...,
) -> Expr | complex | NDArray[np.complex128]: ...
def wigner_D(
    j: SupportsIndex,
    mp: SupportsIndex,
    m: SupportsIndex,
    alpha: ArrayLike | Expr,
    beta: ArrayLike | Expr,
    gamma: ArrayLike | Expr,
    /,
    *,
    csphase: bool = False,
    exact: bool = False,
) -> Expr | complex | NDArray[np.complex128]:
    """
    Wigner's D function ``D^j_{m'm}(α, β, γ) = e^{-i m' α} d^j_{m'm}(β) e^{-i m γ}``.

    The z-y-z Euler angles describe the active rotation ``R = R_z(α) R_y(β) R_z(γ)``
    (:func:`rotation_matrix`), and the harmonics of this package transform as
    ``Y_j^m(R⁻¹ r) = Σ_{m'} Y_j^{m'}(r) D^j_{m'm}(α, β, γ)``. This ``D`` is
    ``(-1)^{m'-m}`` times the standard (Condon-Shortley) one of
    ``sympy.physics.quantum.spin.Rotation.D``, which is returned with
    ``csphase=True`` (and transforms the harmonics with the Condon-Shortley phase in
    the same way).

    Args:
        j (int): Positional-only. The degree, ``j >= 0``.
        mp (int): Positional-only. The row order ``m'``, ``|m'| <= j``.
        m (int): Positional-only. The column order ``m``, ``|m| <= j``.
        alpha, beta, gamma (float, array-like, sympy expression): Positional-only. The
            Euler angles in radians (arrays are broadcast together). A sympy
            expression with free symbols gives a symbolic result.
        csphase (bool): Keyword-only. Return the standard (Condon-Shortley) ``D``.
        exact (bool): Keyword-only. Return an exact sympy expression also for numeric
            angles.

    Returns:
        A ``complex`` (or a complex array with the broadcast shape of the angles), or a
        sympy expression.

    Raises:
        ValueError: if ``j < 0`` or ``|m'| > j`` or ``|m| > j``.

    Note:
        As for :func:`wigner_small_d`, the first numeric call at a degree ``j`` costs
        ``O(j³)`` (cached for ``j <= 100`` and the last two degrees
        ``100 < j <= 1000``). To get many entries of a large degree, compute
        :func:`wigner_D_matrix` once.

    Examples:
        >>> from sympy import symbols
        >>> a, b, g = symbols("alpha beta gamma", real=True)
        >>> wigner_D(1, 1, 0, a, b, g)
        sqrt(2)*exp(-I*alpha)*sin(beta/2)*cos(beta/2)
        >>> wigner_D(1, 1, 1, 0.3, 0.0, 0.2)
        (0.877582561890373-0.479425538604203j)
    """
    j_, mp_, m_ = _check_orders(j, mp, m)
    csphase = check_csphase(csphase)
    exact = _check_exact(exact)
    if _symbolic_mode(exact, alpha, beta, gamma):
        return _D_entry_exact(
            j_,
            mp_,
            m_,
            _as_sympy_angle(alpha, "alpha"),
            _as_sympy_angle(beta, "beta"),
            _as_sympy_angle(gamma, "gamma"),
            csphase,
        )
    (a_, b_, g_), scalar = _as_angles((alpha, "alpha"), (beta, "beta"), (gamma, "gamma"))
    d = _d_entry_numeric(j_, mp_, m_, b_, csphase)
    values = np.exp(-1j * (mp_ * a_ + m_ * g_)) * d
    return complex(values) if scalar else values


# As for wigner_small_d_matrix, the scalar overloads come first so that sympy
# arguments give ``Any``.
@overload
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: float,
    beta: float,
    gamma: float,
    /,
    *,
    real: Literal[False] = ...,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> NDArray[np.complex128]: ...
@overload
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: float,
    beta: float,
    gamma: float,
    /,
    *,
    real: Literal[True],
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> NDArray[np.float64]: ...
@overload
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: ArrayLike,
    beta: ArrayLike,
    gamma: ArrayLike,
    /,
    *,
    real: Literal[False] = ...,
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> NDArray[np.complex128]: ...
@overload
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: ArrayLike,
    beta: ArrayLike,
    gamma: ArrayLike,
    /,
    *,
    real: Literal[True],
    csphase: bool = ...,
    exact: Literal[False] = ...,
) -> NDArray[np.float64]: ...
@overload
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: float | Expr,
    beta: float | Expr,
    gamma: float | Expr,
    /,
    *,
    real: bool = ...,
    csphase: bool = ...,
    exact: Literal[True],
) -> Matrix: ...
@overload
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: ArrayLike | Expr,
    beta: ArrayLike | Expr,
    gamma: ArrayLike | Expr,
    /,
    *,
    real: bool = ...,
    csphase: bool = ...,
    exact: bool = ...,
) -> Matrix | NDArray[np.complex128] | NDArray[np.float64]: ...
def wigner_D_matrix(
    j: SupportsIndex,
    alpha: ArrayLike | Expr,
    beta: ArrayLike | Expr,
    gamma: ArrayLike | Expr,
    /,
    *,
    real: bool = False,
    csphase: bool = False,
    exact: bool = False,
) -> Matrix | NDArray[np.complex128] | NDArray[np.float64]:
    """
    The matrix ``D^j(α, β, γ)`` of :func:`wigner_D`, with entry ``[m' + j, m + j]``.

    It is unitary and a representation of the rotations: ``D(R₁) D(R₂) = D(R₁ R₂)``.
    With ``real=True`` it is the real orthogonal matrix of the same rotation in the
    basis of the real harmonics ``S_j^m`` of
    :func:`~polyharmonics.real_spherical_harmonic`:
    ``S_j^m(R⁻¹ r) = Σ_{m'} S_j^{m'}(r) D^j_{m'm}``, so the real coefficients of a
    rotated function are ``D^j`` times the original ones.

    Args:
        j (int): Positional-only. The degree, ``j >= 0``.
        alpha, beta, gamma (float, array-like, sympy expression): Positional-only. The
            z-y-z Euler angles in radians. For arrays (broadcast together) the result
            has shape ``angles.shape + (2j+1, 2j+1)``.
        real (bool): Keyword-only. Return the matrix in the basis of the real
            harmonics.
        csphase (bool): Keyword-only. Return the matrix of the harmonics with the
            Condon-Shortley phase (the standard D for complex harmonics).
        exact (bool): Keyword-only. Return an exact sympy ``Matrix`` also for numeric
            angles.

    Returns:
        A complex (real if ``real``) ``numpy`` array, or a sympy ``Matrix``.

    Examples:
        >>> import numpy as np
        >>> D = wigner_D_matrix(1, 0.0, np.pi / 2, 0.0, real=True)
        >>> np.round(D, 12) + 0.0  # rows and columns m = -1, 0, 1 (S ∝ y, z, x)
        array([[ 1.,  0.,  0.],
               [ 0.,  0., -1.],
               [ 0.,  1.,  0.]])
        >>> from sympy import Symbol
        >>> wigner_D_matrix(1, Symbol("a", real=True), 0, 0, real=True)
        Matrix([
        [ cos(a), 0, sin(a)],
        [      0, 1,      0],
        [-sin(a), 0, cos(a)]])
    """
    j_ = _check_j(j)
    real = check_real(real)
    csphase = check_csphase(csphase)
    exact = _check_exact(exact)
    if _symbolic_mode(exact, alpha, beta, gamma):
        a = _as_sympy_angle(alpha, "alpha")
        b = _as_sympy_angle(beta, "beta")
        g = _as_sympy_angle(gamma, "gamma")
        size = 2 * j_ + 1
        D = Matrix(
            size,
            size,
            lambda r, c: _D_entry_exact(j_, r - j_, c - j_, a, b, g, csphase),
        )
        if not real:
            return D
        u = _real_basis_exact(j_)
        product = u.conjugate() * D * u.T
        return Matrix(size, size, lambda r, c: _real_entry(product[r, c]))
    (a_, b_, g_), _ = _as_angles((alpha, "alpha"), (beta, "beta"), (gamma, "gamma"))
    return _D_matrix_numeric(j_, a_, b_, g_, real, csphase)


# --- rotation of coefficients -----------------------------------------------------------


def _pack(coeffs: Mapping[tuple[int, int], object]) -> tuple[np.ndarray, list[int]]:
    """Packed array and sorted degrees of a ``{(n, m): c}`` mapping."""
    if not coeffs:
        raise ValueError("coeffs must not be empty")
    items: list[tuple[int, int, complex]] = []
    for key, value in coeffs.items():
        if not isinstance(key, tuple) or len(key) != 2:
            raise TypeError(f"the keys must be (n, m) tuples, got {key!r}")
        n = as_int(key[0], "n")
        m = as_int(key[1], "m")
        if n < 0 or abs(m) > n:
            raise ValueError(f"the order must satisfy |m| <= n, got n={n}, m={m}")
        try:
            number = complex(cast(Any, value))
        except (TypeError, ValueError):
            raise TypeError(
                f"the coefficients must be numbers, got {value!r} for {key!r}"
            ) from None
        items.append((n, m, number))
    degree = max(n for n, _, _ in items)
    is_complex = any(v.imag != 0 for _, _, v in items)
    packed = np.zeros((degree + 1) ** 2, dtype=complex if is_complex else float)
    for n, m, v in items:
        packed[n * n + n + m] += v if is_complex else v.real
    return packed, sorted({n for n, _, _ in items})


@overload
def rotate_coefficients(
    coeffs: Mapping[tuple[int, int], object],
    /,
    alpha: float,
    beta: float,
    gamma: float,
    *,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    lmax: SupportsIndex | None = ...,
) -> dict[tuple[int, int], complex | float]: ...
@overload
def rotate_coefficients(
    coeffs: ArrayLike,
    /,
    alpha: float,
    beta: float,
    gamma: float,
    *,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    lmax: SupportsIndex | None = ...,
) -> NDArray[np.complex128] | NDArray[np.float64]: ...
def rotate_coefficients(
    coeffs: Mapping[tuple[int, int], object] | ArrayLike,
    /,
    alpha: float,
    beta: float,
    gamma: float,
    *,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    lmax: SupportsIndex | None = None,
) -> dict[tuple[int, int], complex | float] | NDArray[np.complex128] | NDArray[np.float64]:
    """
    Rotate a spherical harmonic expansion: the coefficients of ``f(R⁻¹ r)``.

    Given ``f = Σ c_nm Y_n^m``, return the coefficients ``c'_nm`` of the rotated
    function ``g(r) = f(R⁻¹ r)``, where ``R = R_z(α) R_y(β) R_z(γ)``
    (:func:`rotation_matrix`): ``c'_n = D^n(α, β, γ) c_n`` for every degree ``n``,
    with the matrices of :func:`wigner_D_matrix`. Rotations do not mix degrees, so
    the result is exact for any band-limited function, and the inverse rotation has
    the angles ``(-γ, -β, -α)``.

    Args:
        coeffs: Positional-only. Either an array whose first axis holds the
            coefficients in packed layout, ``coeffs[n*n + n + m]`` (length
            ``(L+1)^2``; further axes are rotated alike), or a mapping
            ``{(n, m): c_nm}`` of numbers.
        alpha, beta, gamma (float): The z-y-z Euler angles in radians.
        real (bool): Keyword-only. The coefficients are those of the real harmonics
            :func:`~polyharmonics.real_spherical_harmonic` (the rotation matrices are
            then real orthogonal).
        csphase (bool): Keyword-only. The harmonics include the Condon-Shortley phase.
        normalization (Norm): Keyword-only. The normalization of the harmonics. The
            normalized conventions differ by a constant factor per degree and need no
            conversion; ``"unnormalized"`` coefficients are converted to orthonormal
            ones and back (with :func:`~polyharmonics.convert_coefficients`), so their
            range is limited by the factorials.
        lmax (int, None): Keyword-only. The maximum degree of the result: higher
            degrees are dropped and missing ones are zero. Defaults to the degree of
            ``coeffs``.

    Returns:
        A ``numpy`` array in packed layout (complex for complex harmonics; real for
        real harmonics with real coefficients), or, for a mapping, a ``dict`` with
        every ``(n, m)`` of the degrees present in ``coeffs`` (up to ``lmax``).

    Examples:
        Rotating ``Y_1^0`` (∝ z) by 90° about the y axis gives a function ∝ x, which
        is ``(Y_1^1 - Y_1^{-1})/sqrt(2)`` with the harmonics of this package:

        >>> import numpy as np
        >>> c = rotate_coefficients({(1, 0): 1.0}, 0.0, np.pi / 2, 0.0)
        >>> {k: complex(np.round(v, 12)) for k, v in c.items()}
        {(1, -1): (-0.707106781187+0j), (1, 0): 0j, (1, 1): (0.707106781187+0j)}

        In the real basis (``S_1^1`` ∝ x):

        >>> np.round(rotate_coefficients([0.0, 0.0, 1.0, 0.0], 0.0, np.pi / 2, 0.0,
        ...                              real=True), 12) + 0.0
        array([0., 0., 0., 1.])
    """
    real = check_real(real)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    (a_, b_, g_), scalar = _as_angles((alpha, "alpha"), (beta, "beta"), (gamma, "gamma"))
    if not scalar:
        raise TypeError("the angles of rotate_coefficients must be scalars")
    is_mapping = isinstance(coeffs, Mapping)
    degrees: list[int] = []
    if is_mapping:
        packed, degrees = _pack(cast(Mapping[tuple[int, int], object], coeffs))
    else:
        packed = np.asarray(coeffs)
        if packed.dtype.kind not in "iufc":
            raise TypeError("coeffs must be a numeric array or a {(n, m): c} mapping")
        if packed.ndim == 0:
            raise ValueError("coeffs must have at least one dimension (the packed axis)")
        size = packed.shape[0]
        if size == 0 or math.isqrt(size) ** 2 != size:
            raise ValueError(
                f"the packed axis of coeffs must have length (L+1)^2, got {size}"
            )
        packed = packed.astype(complex if packed.dtype.kind == "c" else float)
    degree = math.isqrt(packed.shape[0]) - 1
    if lmax is None:
        out_degree = degree
    else:
        out_degree = as_int(lmax, "lmax")
        if out_degree < 0:
            raise ValueError(f"lmax must be greater than or equal to 0, got {out_degree}")

    # Work with orthonormal coefficients without the phase. The normalized conventions
    # only differ by a factor per degree, which commutes with the rotation, and the
    # Condon-Shortley phase is the conjugation D -> P D P with P = diag((-1)^m).
    convert = normalization == "unnormalized"
    if convert:
        from .conventions import convert_coefficients

        packed = np.asarray(
            convert_coefficients(
                packed,
                from_=(normalization, False),
                to=("orthonormal", False),
                real=real,
            )
        )

    out_dtype = float if real and packed.dtype.kind != "c" else complex
    trailing = packed.shape[1:]
    result = np.zeros(((out_degree + 1) ** 2,) + trailing, dtype=out_dtype)
    for n in range(min(degree, out_degree) + 1):
        block = packed[n * n : (n + 1) ** 2]
        if not np.any(block):
            continue
        matrix = _D_matrix_numeric(n, a_, b_, g_, real, csphase)
        result[n * n : (n + 1) ** 2] = np.tensordot(matrix, block, axes=(1, 0))

    if convert:
        from .conventions import convert_coefficients

        result = np.asarray(
            convert_coefficients(
                result,
                from_=("orthonormal", False),
                to=(normalization, False),
                real=real,
            )
        )

    if not is_mapping:
        return result
    output: dict[tuple[int, int], complex | float] = {}
    for n in degrees:
        if n > out_degree:
            continue
        for m in range(-n, n + 1):
            value = result[n * n + n + m]
            output[(n, m)] = complex(value) if out_dtype is complex else float(value)
    return output
