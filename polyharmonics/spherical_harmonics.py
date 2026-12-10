"""Complex and real spherical harmonics ``Y_n^m`` and ``S_n^m``."""

from __future__ import annotations

from typing import Any, Callable, Literal, SupportsIndex, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from sympy import Expr, I, Integer, cos, diff, exp, sin

from . import _disk_cache, _exact, _mp, _numeric
from ._derivatives import check_diff_n, kernel_factor, symbolic_derivatives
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
from .associated_legendre_functions import _scaled, associated_legendre
from .conventions import (
    Norm,
    _kernel_scale,
    check_csphase,
    check_normalization,
    check_real,
    csphase_factor,
    harmonic_normalization,
)
from .symbols import phi as PHI
from .symbols import th as TH

__all__ = ["spherical_harmonic", "real_spherical_harmonic", "surface_gradient"]


def _polar_legendre(n: int, m: int) -> Expr:
    return associated_legendre(n, m, polar=True)


def _symbolic(
    n: int,
    m: int,
    csphase: bool,
    normalization: Norm,
    real: bool,
    legendre: Callable[[int, int], Expr] = _polar_legendre,
) -> Expr:
    """Symbolic harmonic; ``legendre(n, m)`` gives the unnormalized polar ``P_n^m``."""
    if abs(m) > n:
        return Integer(0)
    sign = csphase_factor(m, csphase)
    if not real:
        factor = sign * harmonic_normalization(n, m, normalization)
        return factor * legendre(n, m) * exp(I * m * PHI)
    a = abs(m)
    factor = sign * harmonic_normalization(n, a, normalization, real=True)
    legendre_part = _scaled(factor, legendre(n, a))
    if m == 0:
        return legendre_part
    return legendre_part * (cos(m * PHI) if m > 0 else sin(a * PHI))


def _cached_symbolic(
    n: int, m: int, csphase: bool, normalization: Norm, real: bool
) -> Expr:
    """:func:`_symbolic` with the default ``legendre``, through the disk cache."""
    return _disk_cache.cached(
        "spherical_harmonic",
        (n, m, csphase, normalization, real),
        lambda: _symbolic(n, m, csphase, normalization, real),
    )


def _numeric_values(
    n: int,
    m: int,
    th: float | np.ndarray,
    phi: float | np.ndarray,
    csphase: bool,
    normalization: Norm,
    real: bool,
) -> np.ndarray:
    th, phi = np.broadcast_arrays(np.asarray(th, dtype=float), np.asarray(phi, dtype=float))
    a = abs(m)
    if a > n:
        return np.zeros(th.shape, dtype=float if real else complex)
    sign = csphase_factor(m, csphase)
    xv, sv = np.cos(th), np.sin(th)
    if normalization == "unnormalized":
        # P_n^m(cos θ) itself, with an extended exponent range (may overflow when the
        # true value does).
        legendre_part = sign * _numeric.assoc_legendre_p(n, a if real else m, xv, sv)
    else:
        if not real and m < 0 and a % 2:
            sign = -sign  # Y_n^{-a} = (-1)^a conj(Y_n^a)
        # The kernel is sqrt((2n+1)/(4π) (n-a)!/(n+a)!) P_n^a: rescale it by a constant.
        kind: Literal["real", "complex"] = "real" if real else "complex"
        scale = _kernel_scale(n, a, normalization, kind)
        legendre_part = _numeric.scaled_normalized_assoc_legendre(
            n, a, xv, sv, sign * scale
        )
    return _times_trig(legendre_part, m, phi, real)


def _times_trig(values: np.ndarray, m: int, phi: np.ndarray, real: bool) -> np.ndarray:
    """``values`` times ``e^{imφ}``, or ``cos(mφ)`` / ``sin(|m|φ)`` / 1 if ``real``.

    The parts are multiplied separately (:func:`polyharmonics._numeric.times_phase`), so
    an unnormalized value that overflows to ``inf`` gives no NaN where the exact
    trigonometric factor is 0.
    """
    if not real:
        return _numeric.times_phase(values, np.cos(m * phi), np.sin(m * phi))
    if m == 0:
        return values
    trig = np.cos(m * phi) if m > 0 else np.sin(-m * phi)
    return _numeric.times_trig(values, trig)


def _numeric_derivatives(
    n: int,
    m: int,
    th: float | np.ndarray,
    phi: float | np.ndarray,
    csphase: bool,
    normalization: Norm,
    real: bool,
    diff_n: int,
) -> list[np.ndarray]:
    """``[Y, dY/dθ, d²Y/dθ²][:diff_n + 1]`` from the stable θ-derivative identity."""
    th, phi = np.broadcast_arrays(np.asarray(th, dtype=float), np.asarray(phi, dtype=float))
    if abs(m) > n:
        return [
            np.zeros(th.shape, dtype=float if real else complex) for _ in range(diff_n + 1)
        ]
    factor, order = kernel_factor(
        n, m, "real" if real else "complex", normalization, csphase
    )
    kernels = _numeric.kernel_theta_derivatives(n, order, np.cos(th), np.sin(th), diff_n)
    return [
        _times_trig(_numeric.to_float(mant, exp, factor), m, phi, real)
        for mant, exp in kernels
    ]


def _numeric_gradient(
    n: int,
    m: int,
    th: float | np.ndarray,
    phi: float | np.ndarray,
    csphase: bool,
    normalization: Norm,
    real: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """``(dY/dθ, (1/sin θ) dY/dφ)``, with ``m P_n^m / sin θ`` from its stable identity."""
    th, phi = np.broadcast_arrays(np.asarray(th, dtype=float), np.asarray(phi, dtype=float))
    dtype = float if real else complex
    if abs(m) > n:
        return np.zeros(th.shape, dtype=dtype), np.zeros(th.shape, dtype=dtype)
    factor, order = kernel_factor(
        n, m, "real" if real else "complex", normalization, csphase
    )
    xv, sv = np.cos(th), np.sin(th)
    _, d1 = _numeric.kernel_theta_derivatives(n, order, xv, sv, 1)
    d_theta = _numeric.to_float(*d1, factor)
    m_over_sin = _numeric.to_float(*_numeric.kernel_m_over_sin(n, order, xv, sv), factor)
    times_trig = _numeric.times_trig
    if not real:
        cos_part, sin_part = np.cos(m * phi), np.sin(m * phi)
        # i e^{imφ} = -sin(mφ) + i cos(mφ)
        return (
            _numeric.times_phase(d_theta, cos_part, sin_part),
            _numeric.times_phase(m_over_sin, -sin_part, cos_part),
        )
    if m == 0:
        return d_theta, np.zeros(th.shape)
    a = abs(m)
    if m > 0:
        return times_trig(d_theta, np.cos(a * phi)), times_trig(
            -m_over_sin, np.sin(a * phi)
        )
    return times_trig(d_theta, np.sin(a * phi)), times_trig(m_over_sin, np.cos(a * phi))


def _resolve_theta(th: ArrayLike | None, theta: ArrayLike | None) -> ArrayLike | None:
    if theta is not None:
        if th is not None:
            raise TypeError("th and theta are aliases: pass only one of them")
        return theta
    return th


def _evaluate(
    n: SupportsIndex,
    m: SupportsIndex,
    th: Any,
    phi: Any,
    theta: Any,
    csphase: bool,
    normalization: Norm,
    real: bool,
    diff_n: int = 0,
    backend: Backend = "numpy",
    dps: int | None = None,
    verify: float | Literal[False] = False,
) -> Any:
    th = _resolve_theta(th, theta)
    n = as_degree(n)
    m = as_int(m, "m")
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    real = check_real(real)
    diff_n = check_diff_n(diff_n)
    backend = check_backend(backend)
    tolerance = check_verify(verify, backend)
    dps = check_dps(dps, backend, tolerance)
    if (th is None) != (phi is None):
        raise ValueError("th (or theta) and phi must both be provided or both be None")
    if th is None:
        if backend == "mpmath" or tolerance is not None:
            raise ValueError("backend='mpmath' and verify need the angles th and phi")
        key = (n, m, csphase, normalization, real)
        if diff_n == 0:
            return _cached_symbolic(*key)
        return _disk_cache.cached(
            "spherical_harmonic_diff",
            (*key, diff_n),
            lambda: symbolic_derivatives(_cached_symbolic(*key), True, "theta", diff_n),
        )

    if backend == "mpmath":
        if diff_n:
            raise ValueError(
                "derivatives (diff_n > 0) are not available with backend='mpmath'"
            )
        with _mp.precision(dps, n) as out_dps:
            mp_th, _ = as_mp_points(th, "th")
            mp_phi, _ = as_mp_points(phi, "phi")
            _check_broadcast(mp_th, mp_phi)
            mp_values = map_points(
                lambda t, p: _mp.harmonic_point(n, m, t, p, csphase, normalization, real)[
                    0
                ],
                mp_th,
                mp_phi,
            )
            return round_result(mp_values, out_dps)
    if backend == "sympy":
        exact_th, _ = as_sympy_points(th, "th")
        exact_phi, _ = as_sympy_points(phi, "phi")
        _check_broadcast(exact_th, exact_phi)
        if diff_n:
            expressions = symbolic_derivatives(
                _symbolic(n, m, csphase, normalization, real), True, "theta", diff_n
            )
            return tuple(
                map_points(lambda t, p, e=e: e.subs({TH: t, PHI: p}), exact_th, exact_phi)
                for e in expressions
            )
        return map_points(
            lambda t, p: _exact.harmonic(n, m, t, p, csphase, normalization, real),
            exact_th,
            exact_phi,
        )

    th_values, th_scalar = as_points(th, "th")
    phi_values, phi_scalar = as_points(phi, "phi")
    _check_broadcast(th_values, phi_values)
    if diff_n == 0:
        values = _numeric_values(n, m, th_values, phi_values, csphase, normalization, real)
    else:
        results = _numeric_derivatives(
            n, m, th_values, phi_values, csphase, normalization, real, diff_n
        )
        values = results[0]
    if tolerance is not None:
        _mp.verify(
            values,
            (th_values, phi_values),
            lambda t, p: _mp.harmonic_point(n, m, t, p, csphase, normalization, real),
            tolerance,
            dps,
            n,
            f"{'real_' if real else ''}spherical_harmonic({n}, {m})",
            stacklevel=4,
        )
    if diff_n == 0:
        return _finish(values, th_scalar and phi_scalar, real)
    return tuple(_finish(r, th_scalar and phi_scalar, real) for r in results)


def _check_broadcast(th: float | np.ndarray, phi: float | np.ndarray) -> None:
    try:
        np.broadcast_shapes(np.shape(th), np.shape(phi))
    except ValueError:
        raise ValueError(
            f"th and phi must have broadcastable shapes, got {np.shape(th)} "
            f"and {np.shape(phi)}"
        ) from None


def _finish(values: np.ndarray, scalar: bool, real: bool) -> Any:
    if scalar:
        return float(values) if real else complex(values)
    return values


@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: bool = ...,
    diff_n: Literal[0] = ...,
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> Expr: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: bool = ...,
    diff_n: Literal[1, 2],
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> tuple[Expr, ...]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: float,
    phi: float,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[False] = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> complex: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: float,
    theta: float,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[False] = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> complex: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: float,
    phi: float,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[True],
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: float,
    theta: float,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[True],
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[False] = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> complex | NDArray[np.complex128]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[False] = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> complex | NDArray[np.complex128]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[True],
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: Literal[True],
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: bool = ...,
    diff_n: Literal[1, 2],
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> tuple[complex | float | NDArray[np.complex128] | NDArray[np.float64], ...]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: bool = ...,
    diff_n: Literal[1, 2],
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> tuple[complex | float | NDArray[np.complex128] | NDArray[np.float64], ...]: ...
@overload
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike | None = ...,
    phi: ArrayLike | None = ...,
    *,
    theta: ArrayLike | None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    real: bool = ...,
    diff_n: int = ...,
    backend: Backend = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> Any: ...
def spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    real: bool = False,
    diff_n: int = 0,
    backend: Backend = "numpy",
    dps: int | None = None,
    verify: float | Literal[False] = False,
) -> Any:
    """
    Complex spherical harmonic ``Y_n^m(θ, φ)``, or the real one ``S_n^m(θ, φ)``.

    By default ``Y_n^m(θ, φ) = sqrt((2n+1)/(4π) (n-m)!/(n+m)!) P_n^m(cos θ) e^{imφ}``,
    where ``P_n^m`` is the associated Legendre function of this package (**without**
    the Condon-Shortley phase, so ``Y_n^m`` differs from ``scipy.special.sph_harm_y``
    by ``(-1)^m`` for every m). The functions are orthonormal on the unit sphere and
    satisfy ``Y_n^{-m} = (-1)^m conj(Y_n^m)`` (in every normalization except
    ``"unnormalized"``, where the factor ``(n-m)!/(n+m)!`` of ``P_n^{-m}`` remains).

    With ``real=True`` the real (tesseral) harmonic ``S_n^m`` is returned instead; see
    :func:`real_spherical_harmonic`.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer; ``Y_n^m = 0`` when
            ``|m| > n``.
        th (float, array-like, None): The polar angle θ (colatitude) in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians.
            ``th`` and ``phi`` must both be given (and broadcastable against each
            other) or both be None, in which case the symbolic expression is returned.
        theta (float, array-like, None): Keyword-only alias of ``th``. Passing both
            ``th`` and ``theta`` raises ``TypeError``.
        csphase (bool): Keyword-only. If True, multiply by the Condon-Shortley phase
            ``(-1)^m`` (for every m): the result is then ``sph_harm_y`` of scipy.
        normalization (str): Keyword-only. ``"orthonormal"`` (default), ``"4pi"``
            (``sqrt(4π)`` times the orthonormal one, ``∫|Y|^2 dΩ = 4π``), ``"schmidt"``
            (``sqrt(4π/(2n+1))`` times the orthonormal one) or ``"unnormalized"``
            (``P_n^m(cos θ) e^{imφ}``). See :mod:`polyharmonics.conventions`.
        real (bool): Keyword-only. If True, return the real spherical harmonic.
        diff_n (int): Keyword-only. 0 (default), 1 or 2. If positive, return the tuple
            ``(Y, dY/dθ, d²Y/dθ²)`` truncated to ``diff_n + 1`` items.
        backend (str): Keyword-only. How the angles are evaluated: ``"numpy"``
            (default, floats), ``"mpmath"`` (arbitrary precision, ``dps`` digits; returns
            ``mpc``, ``mpf`` if ``real``, or object arrays of them) or ``"sympy"``
            (exact sympy numbers, or object arrays of them). The accepted angles are
            those of :func:`~polyharmonics.associated_legendre` with the same backend
            (for example ``sympy.pi / 3``, ``"0.1"`` or ``Fraction(1, 3)``).
        dps (int, None): Keyword-only. Decimal digits of the ``"mpmath"`` backend
            (None: the current ``mpmath.mp.dps``), or of the reference of ``verify``
            (None: 30).
        verify (float, False): Keyword-only. With the numpy backend, re-evaluate (a
            sample of at most 64 of) the points in mpmath and issue a
            :class:`~polyharmonics.warnings.PrecisionWarning` if the relative deviation
            exceeds this tolerance (only the values are checked, not the derivatives).

    Returns:
        A sympy expression in ``θ`` and ``φ`` if no angles are given, a ``complex``
        (``float`` if ``real``) if both angles are numbers, or a complex (float)
        ``numpy.ndarray`` with the broadcast shape of the angles. The symbols are real,
        so ``sympy.re``, ``sympy.im`` and ``sympy.conjugate`` simplify the expression.
        With ``diff_n > 0``, a tuple of ``diff_n + 1`` of them.

    Derivatives. Only θ-derivatives are returned (``∂Y/∂φ = i m Y`` for the complex
    harmonics, and ``∂S_n^m/∂φ = -m S_n^{-m}`` for the real ones). This differs from
    ``scipy.special.sph_harm_y(n, m, θ, φ, diff_n=1)``, which returns
    ``(Y, grad)`` with ``grad[..., 0] = ∂Y/∂θ`` and ``grad[..., 1] = ∂Y/∂φ`` (and a
    trailing ``(2, 2)`` Hessian for ``diff_n=2``), and includes the Condon-Shortley
    phase. The numeric derivatives use the identity
    ``dP_n^m/dθ = 1/2 [(n+m)(n-m+1) P_n^{m-1} - P_n^{m+1}]`` (no Condon-Shortley
    phase): they are exact at the poles. See also :func:`surface_gradient`.

    Numeric values come from a normalized recurrence: they are accurate and do not
    overflow for high degrees, in every normalization except ``"unnormalized"``, whose
    values can be beyond the float range.

    Examples:
        >>> spherical_harmonic(0, 0)
        1/(2*sqrt(pi))
        >>> spherical_harmonic(1, 0)
        sqrt(3)*cos(θ)/(2*sqrt(pi))
        >>> spherical_harmonic(0, 0, th=0, phi=0)
        (0.28209479177387814+0j)
        >>> spherical_harmonic(1, 0, theta=0, phi=0)
        (0.4886025119029199+0j)
        >>> spherical_harmonic(1, 1, csphase=True)
        -sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
        >>> spherical_harmonic(1, 1, normalization="schmidt")
        sqrt(2)*exp(I*φ)*sin(θ)/2
        >>> spherical_harmonic(1, 1, real=True)
        sqrt(3)*sin(θ)*cos(φ)/(2*sqrt(pi))
        >>> spherical_harmonic(1, 0, diff_n=1)
        (sqrt(3)*cos(θ)/(2*sqrt(pi)), -sqrt(3)*sin(θ)/(2*sqrt(pi)))
        >>> spherical_harmonic(1, 0, th=0.5, phi=0.0, diff_n=1)
        ((0.428789044141836+0j), (-0.234248522432424+0j))
        >>> from sympy import pi
        >>> spherical_harmonic(1, 1, th=pi / 2, phi=pi, backend="sympy")
        -sqrt(6)/(4*sqrt(pi))
    """
    return _evaluate(
        n, m, th, phi, theta, csphase, normalization, real, diff_n, backend, dps, verify
    )


@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> Expr: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[1, 2],
    backend: Backend = ...,
    dps: None = ...,
    verify: Literal[False] = ...,
) -> tuple[Expr, ...]: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: float,
    phi: float,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: float,
    theta: float,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[0] = ...,
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> float | NDArray[np.float64]: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[1, 2],
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> tuple[float | NDArray[np.float64], ...]: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: Literal[1, 2],
    backend: Literal["numpy"] = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> tuple[float | NDArray[np.float64], ...]: ...
@overload
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike | None = ...,
    phi: ArrayLike | None = ...,
    *,
    theta: ArrayLike | None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    diff_n: int = ...,
    backend: Backend = ...,
    dps: int | None = ...,
    verify: float | Literal[False] = ...,
) -> Any: ...
def real_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    diff_n: int = 0,
    backend: Backend = "numpy",
    dps: int | None = None,
    verify: float | Literal[False] = False,
) -> Any:
    """
    Real (tesseral) spherical harmonic ``S_n^m(θ, φ)``.

    With the complex harmonics ``Y_n^m`` of :func:`spherical_harmonic`, the orthonormal
    real harmonics are

    * ``S_n^m = sqrt(2) Re Y_n^m = sqrt(2) N P_n^m(cos θ) cos(mφ)`` for ``m > 0``,
    * ``S_n^0 = Y_n^0``,
    * ``S_n^m = sqrt(2) Im Y_n^{|m|} = sqrt(2) N P_n^{|m|}(cos θ) sin(|m|φ)`` for
      ``m < 0``,

    with ``N = sqrt((2n+1)/(4π) (n-|m|)!/(n+|m|)!)`` and no extra ``(-1)^m`` (the
    ``P_n^m`` of this package has no Condon-Shortley phase). They are real, orthonormal
    on the unit sphere and positive-signed in the usual sense of computer graphics:
    ``S_1^1``, ``S_1^-1`` and ``S_1^0`` are proportional to ``x``, ``y`` and ``z``.

    The symbolic expressions are built directly from ``cos(mφ)`` and ``sin(|m|φ)``
    (there is no imaginary unit), and the numeric values do not use complex arithmetic.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer; ``S_n^m = 0`` when
            ``|m| > n``.
        th (float, array-like, None): The polar angle θ (colatitude) in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians. ``th`` and
            ``phi`` must both be given (and broadcastable) or both be None, in which
            case the symbolic expression is returned.
        theta (float, array-like, None): Keyword-only alias of ``th``.
        csphase (bool): Keyword-only. If True, multiply by ``(-1)^m``, as pyshtools does
            with ``csphase=-1``. Default False.
        normalization (str): Keyword-only. ``"orthonormal"`` (default); ``"4pi"`` and
            ``"schmidt"`` are the geodesy and geomagnetism harmonics,
            ``sqrt((2-δ_m0)(2n+1)(n-|m|)!/(n+|m|)!) P_n^{|m|}(cos θ) cos(mφ)`` (or
            ``sin(|m|φ)``) without and with the ``2n+1`` respectively, that is
            ``sqrt(4π)`` and ``sqrt(4π/(2n+1))`` times the orthonormal ones;
            ``"unnormalized"`` is ``P_n^{|m|}(cos θ) cos(mφ)`` (or ``sin(|m|φ)``),
            without ``sqrt(2)``. See :mod:`polyharmonics.conventions`.
        diff_n (int): Keyword-only. 0 (default), 1 or 2. If positive, return the tuple
            ``(S, dS/dθ, d²S/dθ²)`` truncated to ``diff_n + 1`` items (see
            :func:`spherical_harmonic`).
        backend (str): Keyword-only. How the angles are evaluated: ``"numpy"``
            (default, floats), ``"mpmath"`` (arbitrary precision, ``dps`` digits; returns
            ``mpf`` or object arrays of them) or ``"sympy"`` (exact sympy numbers, or
            object arrays of them). The accepted angles are those of
            :func:`~polyharmonics.associated_legendre` with the same backend (for
            example ``sympy.pi / 3``, ``"0.1"`` or ``Fraction(1, 3)``).
        dps (int, None): Keyword-only. Decimal digits of the ``"mpmath"`` backend
            (None: the current ``mpmath.mp.dps``), or of the reference of ``verify``
            (None: 30).
        verify (float, False): Keyword-only. With the numpy backend, re-evaluate (a
            sample of at most 64 of) the points in mpmath and issue a
            :class:`~polyharmonics.warnings.PrecisionWarning` if the relative deviation
            exceeds this tolerance (only the values are checked, not the derivatives).

    Returns:
        A sympy expression in ``θ`` and ``φ`` if no angles are given, a ``float`` if
        both angles are numbers, or a float ``numpy.ndarray`` with the broadcast shape
        of the angles. With ``diff_n > 0``, a tuple of ``diff_n + 1`` of them.

    Examples:
        >>> real_spherical_harmonic(1, 1)
        sqrt(3)*sin(θ)*cos(φ)/(2*sqrt(pi))
        >>> real_spherical_harmonic(2, -2)
        sqrt(15)*sin(θ)**2*sin(2*φ)/(4*sqrt(pi))
        >>> real_spherical_harmonic(2, 1, normalization="4pi")
        sqrt(15)*sin(θ)*cos(θ)*cos(φ)
        >>> real_spherical_harmonic(1, 1, th=1.0, phi=0.5)
        0.3608135392488673
        >>> from mpmath import nstr
        >>> nstr(real_spherical_harmonic(1, 1, 1.0, 0.5, backend="mpmath", dps=25), 25)
        '0.360813539248867171818213'
    """
    return _evaluate(
        n, m, th, phi, theta, csphase, normalization, True, diff_n, backend, dps, verify
    )


@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    phi: None = ...,
    *,
    theta: None = ...,
    real: bool = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[Expr, Expr]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: float,
    phi: float,
    *,
    theta: None = ...,
    real: Literal[False] = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[complex, complex]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: float,
    phi: float,
    *,
    theta: None = ...,
    real: Literal[True],
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[float, float]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: float,
    theta: float,
    real: Literal[False] = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[complex, complex]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: float,
    theta: float,
    real: Literal[True],
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[float, float]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    real: Literal[False] = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[complex | NDArray[np.complex128], complex | NDArray[np.complex128]]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    real: Literal[True],
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[float | NDArray[np.float64], float | NDArray[np.float64]]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    real: Literal[False] = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[complex | NDArray[np.complex128], complex | NDArray[np.complex128]]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    real: Literal[True],
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[float | NDArray[np.float64], float | NDArray[np.float64]]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike,
    phi: ArrayLike,
    *,
    theta: None = ...,
    real: bool,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[complex | float | NDArray[Any], complex | float | NDArray[Any]]: ...
@overload
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: None = ...,
    *,
    phi: ArrayLike,
    theta: ArrayLike,
    real: bool,
    csphase: bool = ...,
    normalization: Norm = ...,
) -> tuple[complex | float | NDArray[Any], complex | float | NDArray[Any]]: ...
def surface_gradient(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    *,
    theta: ArrayLike | None = None,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
) -> tuple[Any, Any]:
    """
    Surface gradient of a spherical harmonic: ``(∂Y/∂θ, (1/sin θ) ∂Y/∂φ)``.

    These are the components of ``∇_S Y`` along the unit vectors ``e_θ`` and ``e_φ``.
    For the complex harmonics the second one is ``i m Y / sin θ``; for the real ones
    (``real=True``) it is ``-m S_n^{-m} / sin θ``.

    Numeric values never divide by ``sin θ``: ``∂Y/∂θ`` comes from
    ``dP_n^m/dθ = 1/2 [(n+m)(n-m+1) P_n^{m-1} - P_n^{m+1}]`` and ``m P_n^m / sin θ``
    from ``m P_n^m / sin θ = 1/2 [P_{n-1}^{m+1} + (n+m-1)(n+m) P_{n-1}^{m-1}]`` (both
    without the Condon-Shortley phase, so with the opposite sign to the usual ones),
    so the values at the poles ``θ = 0, π`` are exact and finite. The symbolic result
    is ``(sympy.diff(Y, θ), sympy.diff(Y, φ) / sin(θ))``.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer (zero gradient if ``|m| > n``).
        th (float, array-like, None): The polar angle θ in radians.
        phi (float, array-like, None): The azimuthal angle φ in radians. ``th`` and
            ``phi`` must both be given or both be None (symbolic result).
        theta (float, array-like, None): Keyword-only alias of ``th``.
        real (bool): Keyword-only. Gradient of the real harmonic ``S_n^m``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.
        normalization (str): Keyword-only. As in :func:`spherical_harmonic`.

    Returns:
        A pair of sympy expressions, of ``complex`` (``float`` if ``real``) numbers or
        of arrays with the broadcast shape of the angles.

    Examples:
        >>> surface_gradient(1, 1)
        (sqrt(6)*exp(I*φ)*cos(θ)/(4*sqrt(pi)), sqrt(6)*I*exp(I*φ)/(4*sqrt(pi)))
        >>> surface_gradient(1, 1, th=0.0, phi=0.0)
        ((0.345494149471335+0j), 0.345494149471335j)
        >>> surface_gradient(1, -1, th=0.0, phi=0.0, real=True)
        (0.0, 0.488602511903)
    """
    th = _resolve_theta(th, theta)
    n = as_degree(n)
    m = as_int(m, "m")
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    real = check_real(real)
    if (th is None) != (phi is None):
        raise ValueError("th (or theta) and phi must both be provided or both be None")
    if th is None:
        key = (n, m, csphase, normalization, real)

        def gradient() -> tuple[Expr, Expr]:
            expr = _cached_symbolic(*key)
            return diff(expr, TH), diff(expr, PHI) / sin(TH)

        return _disk_cache.cached("surface_gradient", key, gradient)
    th_values, th_scalar = as_points(th, "th")
    phi_values, phi_scalar = as_points(phi, "phi")
    _check_broadcast(th_values, phi_values)
    d_theta, d_phi = _numeric_gradient(
        n, m, th_values, phi_values, csphase, normalization, real
    )
    scalar = th_scalar and phi_scalar
    return _finish(d_theta, scalar, real), _finish(d_phi, scalar, real)
