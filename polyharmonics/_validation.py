"""Input validation shared by the public functions."""

from __future__ import annotations

import decimal
import numbers
import operator
from typing import Any, Callable, Literal

import numpy as np


def as_int(value: object, name: str) -> int:
    """Return ``value`` as a Python int, accepting any integral type (int, numpy ints...).

    Floats (even integral ones like ``2.0``), strings and booleans are rejected so that
    a mistake such as ``legendre(2.7)`` does not silently become ``legendre(2)``.
    """
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be an integer, got a bool")
    try:
        return operator.index(value)  # type: ignore[arg-type]
    except TypeError:
        raise TypeError(f"{name} must be an integer, got {value!r}") from None


def as_bool(value: object, name: str) -> bool:
    """A flag: a ``bool`` or ``numpy.bool_`` (``TypeError`` otherwise, so that a
    truthy string such as ``"no"`` is not silently taken as True)."""
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be a bool, got {value!r}")
    return bool(value)


def as_degree(n: object) -> int:
    """Validate the degree ``n`` (an integer greater than or equal to 0)."""
    n = as_int(n, "n")
    if n < 0:
        raise ValueError(f"n must be greater than or equal to 0, got {n}")
    return n


def _is_sympy_real(value: object) -> bool:
    """True for real sympy numbers such as ``pi``, ``pi/4`` or ``sqrt(2)/2``."""
    return (
        getattr(value, "is_number", False) is True
        and getattr(value, "is_real", False) is True
        and hasattr(value, "evalf")
    )


def as_points(value: object, name: str) -> tuple[float | np.ndarray, bool]:
    """Convert evaluation points to ``float`` (scalar) or a float ``ndarray``.

    Returns:
        A tuple ``(points, is_scalar)``.

    Raises:
        TypeError: if the value is not a real number or an array-like of real numbers.
    """
    # Built only on error: the repr of a large array is expensive.
    message = f"{name} must be a real number or an array of real numbers"
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(message)
    if isinstance(value, numbers.Real) or _is_sympy_real(value):
        return float(value), True  # type: ignore[arg-type]
    if isinstance(value, (numbers.Complex, str, bytes)):
        raise TypeError(message)
    try:
        arr = np.asarray(value)
    except (TypeError, ValueError):
        raise TypeError(message) from None
    if arr.dtype.kind == "O":
        # e.g. Decimal, or lists mixing Python and sympy numbers: real, non-bool only.
        if not all(
            (isinstance(v, (numbers.Real, decimal.Decimal)) or _is_sympy_real(v))
            and not isinstance(v, (bool, np.bool_))
            for v in arr.flat
        ):
            raise TypeError(message)
        arr = np.array([float(v) for v in arr.flat]).reshape(arr.shape)
    elif arr.dtype.kind not in "iuf":
        # Rejects bool, complex, string, bytes, datetime... arrays instead of casting them.
        raise TypeError(message)
    arr = arr.astype(float)
    if arr.ndim == 0:
        return float(arr), True
    return arr, False


def _is_sympy_number(value: object) -> bool:
    """True for (possibly complex) sympy numbers such as ``2 + I`` or ``sqrt(2)/2``."""
    return getattr(value, "is_number", False) is True and hasattr(value, "evalf")


def as_complex_points(value: object, name: str) -> tuple[complex | np.ndarray, bool]:
    """Like :func:`as_points`, but accept complex numbers and return complex values.

    Real inputs get a ``+0.0`` imaginary part (the upper side of a branch cut on the
    real axis).

    Returns:
        A tuple ``(points, is_scalar)``.
    """
    message = f"{name} must be a number or an array of numbers"
    if isinstance(value, (bool, np.bool_)):
        raise TypeError(message)
    if isinstance(value, numbers.Complex) or _is_sympy_number(value):
        return complex(value), True  # type: ignore[call-overload]
    if isinstance(value, (str, bytes)):
        raise TypeError(message)
    try:
        arr = np.asarray(value)
    except (TypeError, ValueError):
        raise TypeError(message) from None
    if arr.dtype.kind == "O":
        if not all(
            (isinstance(v, (numbers.Complex, decimal.Decimal)) or _is_sympy_number(v))
            and not isinstance(v, (bool, np.bool_))
            for v in arr.flat
        ):
            raise TypeError(message)
        arr = np.array([complex(v) for v in arr.flat]).reshape(arr.shape)
    elif arr.dtype.kind not in "iufc":
        raise TypeError(message)
    arr = arr.astype(complex)
    if arr.ndim == 0:
        return complex(arr), True
    return arr, False


# ---------------------------------------------------------------------------------------
# Backends (numpy, mpmath, sympy) and their options.

#: Evaluation backend of the numeric values.
Backend = Literal["numpy", "mpmath", "sympy"]
BACKENDS: tuple[str, ...] = ("numpy", "mpmath", "sympy")


def check_backend(backend: object) -> Backend:
    """Validate the ``backend`` option."""
    if not isinstance(backend, str) or backend not in BACKENDS:
        raise ValueError(
            f"backend must be one of {', '.join(map(repr, BACKENDS))}, got {backend!r}"
        )
    return backend  # type: ignore[return-value]


def check_verify(verify: object, backend: Backend) -> float | None:
    """Validate ``verify`` (False or a positive tolerance); return the tolerance or None."""
    if verify is False or (isinstance(verify, np.bool_) and not verify):
        return None
    if isinstance(verify, (bool, np.bool_)) or not isinstance(
        verify, (numbers.Real, decimal.Decimal)
    ):
        raise TypeError(f"verify must be False or a positive tolerance, got {verify!r}")
    tolerance = float(verify)
    if not tolerance > 0 or not np.isfinite(tolerance):
        raise ValueError(f"verify must be a positive, finite tolerance, got {verify!r}")
    if backend != "numpy":
        raise ValueError("verify only applies to backend='numpy'")
    return tolerance


def check_dps(dps: object, backend: Backend, verify: float | None) -> int | None:
    """Validate ``dps`` (decimal digits of the mpmath evaluation, or None)."""
    if dps is None:
        return None
    digits = as_int(dps, "dps")
    if digits < 1:
        raise ValueError(f"dps must be a positive integer, got {digits}")
    if backend == "sympy" or (backend == "numpy" and verify is None):
        raise ValueError(
            "dps only applies to backend='mpmath' or to the reference of verify"
        )
    return digits


def check_branch_cut(branch_cut: object) -> Literal[2, 3]:
    """Validate the ``branch_cut`` option (2 or 3).

    Like the other integer options (``diff_n``): ``TypeError`` if it is not an integer
    (bools included), ``ValueError`` for other integers.
    """
    if isinstance(branch_cut, (bool, np.bool_)) or not isinstance(
        branch_cut, (int, np.integer)
    ):
        raise TypeError(f"branch_cut must be 2 or 3, got {branch_cut!r}")
    if branch_cut not in (2, 3):
        raise ValueError(f"branch_cut must be 2 or 3, got {branch_cut!r}")
    return 2 if branch_cut == 2 else 3


def _map_points(
    value: object, convert: Callable[[object], Any], message: str
) -> tuple[Any, bool]:
    """Apply ``convert`` to a scalar or to every item of an array-like."""
    try:
        arr = np.array(value, dtype=object)
    except (TypeError, ValueError):
        raise TypeError(message) from None
    if arr.ndim == 0:
        return convert(arr.item()), True
    out = np.empty(arr.shape, dtype=object)
    for index, item in np.ndenumerate(arr):
        out[index] = convert(item)
    return out, False


def as_mp_points(value: object, name: str, allow_complex: bool = False) -> tuple[Any, bool]:
    """Convert evaluation points to mpmath numbers at the *current* mpmath precision.

    Call it inside :func:`polyharmonics._mp.precision`: strings, ``Decimal``,
    ``Fraction`` and sympy numbers are converted at the working precision (floats are
    converted exactly).
    Accepted items: int, float, ``Fraction``, ``Decimal``, numeric strings, ``mpf``,
    real sympy numbers and numpy numbers; with ``allow_complex`` also complex Python,
    numpy, mpmath and sympy numbers.

    Returns:
        ``(points, is_scalar)``: an ``mpf``/``mpc`` or an object ``ndarray`` of them.
    """
    from fractions import Fraction

    from mpmath import mp

    kind = "a number" if allow_complex else "a real number"
    message = f"{name} must be {kind} or an array of them"

    def convert(v: object) -> Any:
        if v is None or isinstance(v, (bool, np.bool_)):
            raise TypeError(message)
        if isinstance(v, mp.mpf):
            return mp.mpf(v)
        if isinstance(v, mp.mpc):
            if not allow_complex:
                raise TypeError(message)
            return mp.mpc(v)
        if isinstance(v, (int, np.integer)):
            return mp.mpf(int(v))
        if isinstance(v, Fraction):
            return mp.mpf(v.numerator) / v.denominator
        if isinstance(v, decimal.Decimal):
            return mp.mpf(str(v))
        if isinstance(v, str):
            try:
                result = mp.mpmathify(v.strip())
            except (TypeError, ValueError):
                raise TypeError(message) from None
            if isinstance(result, mp.mpc) and not allow_complex:
                raise TypeError(message)
            return result
        if _is_sympy_number(v):
            if getattr(v, "is_Rational", False):
                return mp.mpf(v.p) / v.q  # type: ignore[attr-defined]
            if not allow_complex and v.is_real is not True:  # type: ignore[attr-defined]
                raise TypeError(message)
            re, im = v.evalf(mp.dps + 5).as_real_imag()  # type: ignore[attr-defined]
            if not allow_complex:
                return mp.mpf(str(re))
            return mp.mpc(mp.mpf(str(re)), mp.mpf(str(im)))
        if isinstance(v, (numbers.Real, np.floating)):
            return mp.mpf(float(v))
        if isinstance(v, (numbers.Complex, np.complexfloating)):
            if not allow_complex:
                raise TypeError(message)
            c = complex(v)
            return mp.mpc(c.real, c.imag)
        raise TypeError(message)

    return _map_points(value, convert, message)


def as_sympy_points(
    value: object, name: str, allow_complex: bool = False
) -> tuple[Any, bool]:
    """Convert evaluation points to exact sympy numbers.

    Floats are converted *exactly* (``0.5`` is ``1/2``, but ``0.1`` is the rational
    value of the binary float): pass ``Rational(1, 10)``, ``Fraction``, ``Decimal`` or
    the string ``"0.1"`` for exact decimal values. Accepted items: int, float,
    ``Fraction``, ``Decimal``, rational strings (``"1/3"``, ``"0.25"``), ``mpf``, real
    sympy numbers (``pi/4``, ``sqrt(2)/2``...) and numpy numbers; with
    ``allow_complex`` also complex numbers.

    Returns:
        ``(points, is_scalar)``: a sympy number or an object ``ndarray`` of them.
    """
    from fractions import Fraction

    from mpmath import mp
    from sympy import I, Integer, Rational, sympify

    kind = "a number" if allow_complex else "a real number"
    message = f"{name} must be {kind} or an array of them"

    def real(v: object) -> Any:
        if isinstance(v, (int, np.integer)):
            return Integer(int(v))
        if isinstance(v, Fraction):
            return Rational(v.numerator, v.denominator)
        if isinstance(v, (decimal.Decimal, str)):
            try:
                return Rational(str(v).strip())
            except (TypeError, ValueError):
                raise TypeError(message) from None
        if isinstance(v, mp.mpf):
            if not mp.isfinite(v):
                raise TypeError(message)
            man, exp = v.man_exp
            return Integer(man) * Integer(2) ** exp
        if isinstance(v, (float, np.floating)):
            if not np.isfinite(v):
                raise TypeError(message)
            return Rational(float(v))
        return None

    def convert(v: object) -> Any:
        if v is None or isinstance(v, (bool, np.bool_)):
            raise TypeError(message)
        result = real(v)
        if result is not None:
            return result
        if _is_sympy_number(v):
            v = sympify(v)
            if not allow_complex and v.is_real is not True:  # type: ignore[attr-defined]
                raise TypeError(message)
            return v
        if allow_complex:
            if isinstance(v, mp.mpc):
                return real(v.real) + I * real(v.imag)
            if isinstance(v, (complex, np.complexfloating)):
                return real(float(v.real)) + I * real(float(v.imag))
        raise TypeError(message)

    return _map_points(value, convert, message)
