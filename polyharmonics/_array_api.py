"""Pure array API implementation of the all-degrees functions (B13).

Used when the inputs belong to an array library other than numpy (PyTorch, JAX, CuPy...)
or when an explicit non-numpy namespace is passed as ``xp``. It runs the same
normalized recurrences as :mod:`polyharmonics._numeric`, written only with functions of
the `array API standard <https://data-apis.org/array-api/>`_ and without in-place
updates, so it also works with immutable arrays (JAX).

Unlike the numpy path it uses plain floating point numbers instead of the extended
exponent ("X-numbers"), so its range is reduced: a sectoral seed
``∝ sin(θ)^m`` underflows to 0 once it is below the smallest normal number of the
dtype (about ``1e-308`` in float64 and ``1e-38`` in float32). For example, in float64
the orders ``m ≳ 700 / |log10 sin θ|`` are returned as 0. The factorial factor of the
unnormalized functions is applied in steps of powers of two that fit in the dtype, so
they only overflow (to ``±inf``) when their value does, and their exact zeros stay 0.

``array_api_compat`` (``pip install array-api-compat``) is only needed to detect the
namespace of the inputs automatically; it is imported lazily.
"""

from __future__ import annotations

import math
import numbers
from typing import Any

import numpy as np

from . import _numeric
from ._derivatives import Kind, Wrt, row_kernel_factors, x_pole_limits
from .conventions import Norm

__all__ = ["check_xp", "resolve_namespace"]

# Functions of the namespace used by this module (a sample is enough to reject a wrong
# value early, with a clear message).
_REQUIRED = ("asarray", "cos", "sin", "sqrt", "where", "concat", "stack", "zeros")


def check_xp(xp: object) -> None:
    """Raise ``TypeError`` unless ``xp`` is None, numpy or an array API namespace."""
    if xp is None or xp is np:
        return
    if isinstance(xp, (str, bytes)) or not all(
        callable(getattr(xp, name, None)) for name in _REQUIRED
    ):
        raise TypeError(
            "xp must be None, numpy or an array API namespace (such as "
            f"array_api_compat.numpy or array_api_strict), got {xp!r}"
        )


def resolve_namespace(xp: Any, *values: object) -> Any | None:
    """Return the array namespace to use, or None for the numpy fast path.

    An explicit ``xp`` wins: ``numpy`` itself selects the fast path, any other
    namespace (``array_api_compat.numpy`` and ``array_api_strict`` included) the generic
    one. Otherwise the namespace of the inputs is used when they are arrays of a library
    other than numpy.
    """
    check_xp(xp)
    if xp is not None:
        return None if xp is np else xp
    for value in values:
        if value is None or isinstance(
            value, (np.ndarray, np.generic, numbers.Number, list, tuple, str, bytes)
        ):
            continue
        namespace = _namespace_of(value)
        if namespace is not None:
            return namespace
    return None


def _namespace_of(value: object) -> Any | None:
    try:
        import array_api_compat
    except ImportError:  # pragma: no cover - depends on the environment
        getter = getattr(value, "__array_namespace__", None)
        return getter() if callable(getter) else None
    if not array_api_compat.is_array_api_obj(value):
        return None
    namespace = array_api_compat.array_namespace(value)
    return None if array_api_compat.is_numpy_namespace(namespace) else namespace


def _device(array: Any) -> Any:
    try:
        import array_api_compat

        return array_api_compat.device(array)
    except ImportError:  # pragma: no cover - depends on the environment
        return getattr(array, "device", None)


class _Context:
    """Namespace, dtype and device of a computation."""

    def __init__(self, xp: Any, like: Any):
        self.xp = xp
        self.dtype = like.dtype
        self.device = _device(like)
        self.shape = tuple(like.shape)
        self.cdtype = xp.complex64 if like.dtype == xp.float32 else xp.complex128

    def asarray(self, values: Any) -> Any:
        values = np.asarray(values, dtype=float)
        try:
            return self.xp.asarray(values, dtype=self.dtype, device=self.device)
        except (TypeError, ValueError):  # pragma: no cover - libraries without buffers
            array = self.xp.asarray(values.tolist(), dtype=self.dtype, device=self.device)
            return self.xp.reshape(array, values.shape)

    def column(self, values: Any) -> Any:
        """A 1-d vector as a column broadcasting against ``(k, *shape)``."""
        values = np.asarray(values, dtype=float)
        return self.xp.reshape(
            self.asarray(values), (values.size,) + (1,) * len(self.shape)
        )

    def times_power_of_two(self, values: Any, exponents: np.ndarray) -> Any:
        """``values * 2**exponents`` (one exponent per leading index).

        The power is applied in factors that are finite and normal in the dtype, so a
        product is ``inf`` (or 0) only if its true value is beyond the range, and zeros
        stay zeros (a single ``inf`` factor would give ``inf * 0 = nan``).
        """
        info = np.finfo(np.float32 if self.dtype == self.xp.float32 else np.float64)
        step = int(info.maxexp) - 2
        remaining = np.asarray(exponents, dtype=np.int64)
        with np.errstate(over="ignore", under="ignore"):
            while np.any(remaining != 0):
                chunk = np.clip(remaining, -step, step)
                # int32: numpy 1.x on Windows has no ldexp loop for int64 exponents
                power = np.ldexp(1.0, chunk.astype(np.int32))
                values = values * self.column(power)
                remaining = remaining - chunk
        return values

    def zeros(self, lead: tuple[int, ...], complex_: bool = False) -> Any:
        dtype = self.cdtype if complex_ else self.dtype
        return self.xp.zeros(lead + self.shape, dtype=dtype, device=self.device)


def as_real_array(value: object, xp: Any, name: str) -> Any:
    """Convert to a real floating array of the namespace (integers become float64)."""
    array = xp.asarray(value)
    if xp.isdtype(array.dtype, "real floating"):
        return array
    if xp.isdtype(array.dtype, "integral"):
        return xp.astype(array, xp.float64)
    raise TypeError(f"{name} must be a real number or an array of real numbers")


def legendre_all(L: int, x: Any, xp: Any) -> Any:
    """``P_0(x), ..., P_L(x)`` stacked on a leading axis."""
    rows = [xp.ones_like(x)]
    if L >= 1:
        rows.append(x)
    for k in range(2, L + 1):
        rows.append(((2 * k - 1) * x * rows[-1] - (k - 1) * rows[-2]) / k)
    return xp.stack(rows, axis=0)


def _kernel_rows(L: int, x: Any, s: Any, ctx: _Context) -> list[Any]:
    """Rows ``P̄_n^m``, ``m = 0..n``, of the signed kernel (plain floating point)."""
    xp = ctx.xp
    curr = ctx.zeros((1,)) + 1.0 / math.sqrt(4.0 * math.pi)
    rows = [curr]
    prev = curr
    for n in range(1, L + 1):
        last = curr[n - 1, ...]
        parts = []
        if n >= 2:
            ms = np.arange(n - 1, dtype=float)
            a = ctx.column(np.sqrt((4.0 * n * n - 1.0) / (n * n - ms * ms)))
            b = ctx.column(
                np.sqrt(((n - 1.0) ** 2 - ms * ms) / (4.0 * (n - 1.0) ** 2 - 1.0))
            )
            parts.append(a * (x * curr[: n - 1, ...] - b * prev[: n - 1, ...]))
        parts.append(xp.expand_dims(math.sqrt(2 * n + 1) * x * last, axis=0))
        parts.append(xp.expand_dims(math.sqrt((2 * n + 1) / (2 * n)) * s * last, axis=0))
        prev, curr = curr, xp.concat(parts, axis=0)
        rows.append(curr)
    return rows


def _signed(row: Any, n: int, pad: int, ctx: _Context) -> Any:
    """Row ``m = 0..n`` extended to ``m = -n-pad..n+pad`` (``P̄^{-m} = (-1)^m P̄^m``)."""
    xp = ctx.xp
    parts = [ctx.zeros((pad,))] if pad else []
    if n:
        signs = np.where(np.arange(n, 0, -1) % 2 == 1, -1.0, 1.0)
        parts.append(ctx.column(signs) * xp.flip(row[1:, ...], axis=0))
    parts.append(row)
    if pad:
        parts.append(ctx.zeros((pad,)))
    return xp.concat(parts, axis=0)


def _theta_derivatives(row: Any, n: int, diff_n: int, ctx: _Context) -> list[Any]:
    if diff_n == 0:
        return [_signed(row, n, 0, ctx)]
    size = 2 * n + 1
    full = _signed(row, n, 2, ctx)
    result = [full[2 : 2 + size, ...]]
    for coefs in _numeric.stencil_coefficients(n, np.arange(-n, n + 1), diff_n):
        total = ctx.zeros((size,))
        for j, c in enumerate(coefs):
            if np.any(c != 0):
                total = total + ctx.column(c) * full[j : j + size, ...]
        result.append(total)
    return result


def _assemble(rows: list[Any], L: int, layout: str, ctx: _Context, complex_: bool) -> Any:
    xp = ctx.xp
    if layout == "packed":
        return xp.concat(rows, axis=0)
    width = 2 * L + 1
    padded = []
    for n, row in enumerate(rows):
        gap = ctx.zeros((width - (2 * n + 1),), complex_)
        if layout == "square":
            half = ctx.zeros((L - n,), complex_)
            padded.append(xp.concat([half, row, half], axis=0))
        else:  # scipy: m = 0..n first, negative m wrapped at the end
            padded.append(xp.concat([row[n:, ...], gap, row[:n, ...]], axis=0))
    return xp.stack(padded, axis=0)


def _sweep(
    L: int,
    x: Any,
    s: Any,
    ctx: _Context,
    kind: Kind,
    normalization: Norm,
    csphase: bool,
    diff_n: int,
    wrt: Wrt,
) -> list[list[Any]]:
    """Per degree, the list ``[F, dF, d²F][:diff_n + 1]`` of rows ``m = -n..n``."""
    result = []
    for n, row in enumerate(_kernel_rows(L, x, s, ctx)):
        f_mant, f_exp = row_kernel_factors(n, kind, normalization, csphase)
        mantissas = ctx.column(f_mant)
        values = [
            ctx.times_power_of_two(mantissas * v, f_exp)
            for v in _theta_derivatives(row, n, diff_n, ctx)
        ]
        if wrt == "x" and diff_n:
            values = _theta_to_x(values, n, x, s, ctx, normalization, csphase)
        result.append(values)
    return result


def _theta_to_x(
    values: list[Any],
    n: int,
    x: Any,
    s: Any,
    ctx: _Context,
    normalization: Norm,
    csphase: bool,
) -> list[Any]:
    xp = ctx.xp
    lim1, lim2, sigma = (
        ctx.column(v)
        for v in x_pole_limits(n, np.arange(-n, n + 1), normalization, csphase)
    )
    plus, minus = x == 1.0, x == -1.0
    with np.errstate(all="ignore"):
        d1 = -values[1] / s
        result = [values[0], xp.where(plus, lim1, xp.where(minus, -sigma * lim1, d1))]
        if len(values) > 2:
            d2 = (values[2] - x * values[1] / s) / (s * s)
            result.append(xp.where(plus, lim2, xp.where(minus, sigma * lim2, d2)))
    return result


def _stack_derivatives(
    per_degree: list[list[Any]], L: int, layout: str, ctx: _Context, complex_: bool
) -> Any:
    count = len(per_degree[0])
    blocks = [
        _assemble([rows[k] for rows in per_degree], L, layout, ctx, complex_)
        for k in range(count)
    ]
    return blocks[0] if count == 1 else ctx.xp.stack(blocks, axis=0)


def associated_legendre_all(
    L: int,
    at: object,
    xp: Any,
    *,
    polar: bool,
    csphase: bool,
    normalization: Norm,
    layout: str,
    diff_n: int,
    wrt: Wrt,
) -> Any:
    points = as_real_array(at, xp, "at")
    if polar:
        x, s = xp.cos(points), xp.sin(points)
    else:
        if (L >= 1 or diff_n) and bool(xp.any(xp.abs(points) > 1)):
            raise ValueError(
                "the points in at must lie in [-1, 1] (use polar=True to pass angles)"
            )
        x = points
        # (1 - x)(1 + x) does not cancel near x = ±1, unlike 1 - x^2.
        s = xp.sqrt(xp.clip((1.0 - x) * (1.0 + x), 0.0, None))
    ctx = _Context(xp, x)
    per_degree = _sweep(L, x, s, ctx, "legendre", normalization, csphase, diff_n, wrt)
    return _stack_derivatives(per_degree, L, layout, ctx, False)


def spherical_harmonic_all(
    L: int,
    th: object,
    phi: object,
    xp: Any,
    *,
    real: bool,
    csphase: bool,
    normalization: Norm,
    layout: str,
    diff_n: int,
) -> Any:
    th_a, phi_a = xp.broadcast_arrays(
        as_real_array(th, xp, "th"), as_real_array(phi, xp, "phi")
    )
    x, s = xp.cos(th_a), xp.sin(th_a)
    ctx = _Context(xp, x)
    kind: Kind = "real" if real else "complex"
    per_degree = _sweep(L, x, s, ctx, kind, normalization, csphase, diff_n, "theta")
    # Phase tables for m = -L..L, applied part by part (see _times_trig).
    ms = ctx.column(np.arange(-L, L + 1))
    angles = ms * xp.expand_dims(phi_a, axis=0)
    if real:
        negative = ctx.column(np.arange(-L, L + 1) < 0)
        trig = xp.where(negative != 0, xp.sin(-angles), xp.cos(angles))
    else:
        cosines, sines = xp.cos(angles), xp.sin(angles)
    for n, values in enumerate(per_degree):
        lo, hi = L - n, L + n + 1
        if real:
            per_degree[n] = [_times_trig(v, trig[lo:hi, ...], xp) for v in values]
        else:
            per_degree[n] = [
                xp.astype(_times_trig(v, cosines[lo:hi, ...], xp), ctx.cdtype)
                + xp.astype(_times_trig(v, sines[lo:hi, ...], xp), ctx.cdtype) * 1j
                for v in values
            ]
    return _stack_derivatives(per_degree, L, layout, ctx, not real)


def _times_trig(values: Any, trig: Any, xp: Any) -> Any:
    """``values * trig``, with 0 where ``trig == 0`` also when ``values`` is ``±inf``."""
    with np.errstate(invalid="ignore"):
        product = values * trig
    return xp.where((trig == 0) & xp.isinf(values), xp.zeros_like(product), product)
