"""Compile sympy expressions once into fast numpy functions."""

from __future__ import annotations

from functools import lru_cache
from typing import Callable

import numpy as np
from sympy import Expr, Symbol, lambdify


@lru_cache(maxsize=256)
def _compiled(expr: Expr, args: tuple[Symbol, ...]) -> Callable:
    return lambdify(args, expr, modules="numpy")


def evaluate(expr: Expr, args: tuple[Symbol, ...], *values):
    """Evaluate ``expr`` at ``values`` (scalars or arrays).

    A scalar input gives a Python ``float``; array inputs give a float ``ndarray`` with
    the broadcast shape of the inputs.
    """
    scalar = all(np.ndim(v) == 0 for v in values)
    arrays = [np.asarray(v, dtype=float) for v in values]
    shape = np.broadcast_shapes(*(a.shape for a in arrays))
    with np.errstate(divide="ignore", invalid="ignore"):
        result = np.asarray(_compiled(expr, args)(*arrays), dtype=float)
    result = np.broadcast_to(result, shape).copy()
    return float(result) if scalar else result
