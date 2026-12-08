"""Code that runs inside the benchmark worker process.

This module must stay lightweight: under the ``spawn`` start method (Windows, macOS) the
worker imports it, so it only depends on the polyharmonics core (sympy and numpy) and
never on the command line interface, matplotlib or rich.

A job is ``(target, args, repeat)`` where ``target`` is ``"module:function"``. Before
each timed call every cache is cleared, so that the methods are measured from scratch
and in any order; the time is measured inside the worker with
:func:`time.perf_counter`, so process start-up and communication are never timed.
"""

from __future__ import annotations

import importlib
import math
import multiprocessing
import multiprocessing.connection
import os
import signal
import threading
import warnings
from collections.abc import Callable
from multiprocessing.connection import Connection
from time import perf_counter
from typing import Any


def _legendre_up_to(fun: Callable[..., Any], n: int, x: float | None, **kwargs: Any) -> Any:
    value = None
    for i in range(n + 1):
        value = fun(i, eval=x, **kwargs)
    return value


# Legendre polynomials: every method calculates P_0, ..., P_n.


def legendre_def_store(n: int, x: float | None) -> Any:
    from polyharmonics.legendre_polynomials import legendre_def

    return _legendre_up_to(legendre_def, n, x, store=True)


def legendre_def_no_store(n: int, x: float | None) -> Any:
    from polyharmonics.legendre_polynomials import legendre_def

    return _legendre_up_to(legendre_def, n, x, store=False)


def legendre_rec_store(n: int, x: float | None) -> Any:
    from polyharmonics.legendre_polynomials import legendre_rec

    return _legendre_up_to(legendre_rec, n, x, store=True)


def legendre_rec_no_store(n: int, x: float | None) -> Any:
    from polyharmonics.legendre_polynomials import legendre_rec

    return _legendre_up_to(legendre_rec, n, x, store=False)


def legendre_expression(n: int, x: float | None) -> Any:
    from polyharmonics.legendre_polynomials import legendre_exp

    return _legendre_up_to(legendre_exp, n, x)


def legendre_default(n: int, x: float | None) -> Any:
    from polyharmonics import legendre

    return _legendre_up_to(legendre, n, x)


# Associated Legendre functions P_n^m.


def associated_def_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_def

    return associated_legendre_def(n, m, eval=x, store=True)


def associated_def_no_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_def

    return associated_legendre_def(n, m, eval=x, store=False)


def associated_rec_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_rec

    return associated_legendre_rec(n, m, eval=x, store=True)


def associated_rec_no_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_rec

    return associated_legendre_rec(n, m, eval=x, store=False)


def associated_rec_alt(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_rec_alt

    return associated_legendre_rec_alt(n, m, eval=x)


def associated_default(n: int, m: int, x: float | None) -> Any:
    from polyharmonics import associated_legendre

    return associated_legendre(n, m, eval=x)


# Spherical harmonics Y_n^m.


def spherical_default(n: int, m: int, th: float | None, phi: float | None) -> Any:
    from polyharmonics import spherical_harmonic

    return spherical_harmonic(n, m, th=th, phi=phi)


def resolve(target: str) -> Callable[..., Any]:
    """``"package.module:function"`` -> the function."""
    module, _, name = target.partition(":")
    return getattr(importlib.import_module(module), name)


def reset_caches() -> None:
    """Forget every cached expression (polyharmonics stores, lambdify and sympy caches)."""
    from sympy.core.cache import clear_cache as clear_sympy_cache

    import polyharmonics

    polyharmonics.clear_cache()
    clear_sympy_cache()


def as_number(value: Any) -> float | complex | None:
    """The numeric result to send back (symbolic results are not sent)."""
    if isinstance(value, bool) or not isinstance(value, (int, float, complex)):
        return None
    return value if isinstance(value, complex) else float(value)


def run_job(target: str, args: tuple[Any, ...], repeat: int) -> tuple[float, Any]:
    """Run a job ``repeat`` times and return the best time and the last result."""
    fun = resolve(target)
    best = math.inf
    value = None
    for _ in range(repeat):
        reset_caches()
        start = perf_counter()
        value = fun(*args)
        best = min(best, perf_counter() - start)
    return best, as_number(value)


def _warm_up() -> None:
    """Import everything the methods use, so that the first measurement is fair."""
    from polyharmonics import associated_legendre, legendre, spherical_harmonic
    from polyharmonics.legendre_polynomials import legendre_def

    legendre(3, eval=0.5)
    legendre_def(3, eval=0.5)
    associated_legendre(3, 1, eval=0.5)
    spherical_harmonic(2, 1, th=0.5, phi=0.5)
    reset_caches()


def _exit_with_parent() -> None:  # pragma: no cover - needs the parent to be killed
    """Stop the worker as soon as the parent process disappears (even if killed)."""
    parent = multiprocessing.parent_process()
    if parent is not None:
        multiprocessing.connection.wait([parent.sentinel])
        os._exit(1)


def _send(conn: Connection, message: tuple[Any, Any, Any]) -> bool:
    try:
        conn.send(message)
    except OSError:  # pragma: no cover - the parent has gone away
        return False
    return True


def worker_main(conn: Connection) -> None:
    """Entry point of the worker process: answer jobs until told to stop."""
    # Ctrl+C is handled by the parent process, which stops the worker.
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    # Overflow to inf/nan is a valid outcome of the benchmarked methods: keep the shared
    # console free of RuntimeWarnings.
    warnings.simplefilter("ignore", RuntimeWarning)
    threading.Thread(target=_exit_with_parent, daemon=True).start()
    try:
        _warm_up()
    except Exception as exc:  # pragma: no cover - broken installation
        _send(conn, ("error", f"{type(exc).__name__}: {exc}", None))
        return
    if not _send(conn, ("ready", None, None)):  # pragma: no cover
        return
    while True:
        try:
            job = conn.recv()
        except (EOFError, OSError):
            return
        if job is None:
            return
        target, args, repeat = job
        try:
            elapsed, value = run_job(target, args, repeat)
        except Exception as exc:
            sent = _send(conn, ("error", f"{type(exc).__name__}: {exc}", None))
        else:
            sent = _send(conn, ("ok", elapsed, value))
        if not sent:  # pragma: no cover
            return
