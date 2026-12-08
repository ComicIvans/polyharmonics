"""Input validation shared by the public functions."""

from __future__ import annotations

import decimal
import numbers
import operator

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
