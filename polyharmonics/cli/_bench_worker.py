"""Code that runs inside the benchmark worker process.

This module must stay lightweight: under the ``spawn`` start method (Windows, macOS) the
worker imports it, so it only depends on the polyharmonics core (sympy and numpy) and
never on the command line interface, matplotlib or rich.

A job is ``(target, args, repeat)`` or ``(target, args, repeat, options)`` where
``target`` is ``"module:function"``. The time is measured inside the worker with
:func:`time.perf_counter`, so process start-up and communication are never timed. The
options select how the job is run:

* default (symbolic benchmarks): every cache is cleared before each timed call, so that
  the methods are measured from scratch and in any order. With ``size`` the reply also
  carries the size of the resulting expression (number of nodes of its tree).
* ``prepared`` (numeric benchmarks): the target is a factory that returns a callable
  without arguments; building it (and its untimed warm-up) is not measured and the
  caches are kept, so the best of ``repeat`` calls is the steady-state time.
* ``memory``: the call runs once under :mod:`tracemalloc` and the reply carries the
  peak of the memory allocated during the call and the memory still held after it
  (e.g. the growth of the symbolic caches). Time and memory are never measured in the
  same call, because tracing slows the allocations down.

The reply is ``(status, payload, value, extra)``: ``payload`` is the best time in
seconds (the peak in bytes for ``memory`` jobs) or the error message, ``value`` the
numeric result (if any) and ``extra`` a dict with the optional measurements.
"""

from __future__ import annotations

import importlib
import math
import multiprocessing
import multiprocessing.connection
import os
import signal
import threading
import tracemalloc
import warnings
from collections.abc import Callable
from multiprocessing.connection import Connection
from time import perf_counter
from typing import Any


def _legendre_up_to(fun: Callable[..., Any], n: int, x: float | None, **kwargs: Any) -> Any:
    value = None
    for i in range(n + 1):
        value = fun(i, at=x, **kwargs)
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

    return associated_legendre_def(n, m, at=x, store=True)


def associated_def_no_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_def

    return associated_legendre_def(n, m, at=x, store=False)


def associated_rec_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_rec

    return associated_legendre_rec(n, m, at=x, store=True)


def associated_rec_no_store(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_rec

    return associated_legendre_rec(n, m, at=x, store=False)


def associated_rec_alt(n: int, m: int, x: float | None) -> Any:
    from polyharmonics.associated_legendre_functions import associated_legendre_rec_alt

    return associated_legendre_rec_alt(n, m, at=x)


def associated_default(n: int, m: int, x: float | None) -> Any:
    from polyharmonics import associated_legendre

    return associated_legendre(n, m, at=x)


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


def expression_size(value: Any) -> int | None:
    """Number of nodes of a sympy expression (summed over a list), or None."""
    from sympy import Basic, preorder_traversal

    if isinstance(value, (list, tuple)):
        sizes = [expression_size(item) for item in value]
        return None if any(s is None for s in sizes) else sum(s or 0 for s in sizes)
    if isinstance(value, Basic):
        return sum(1 for _ in preorder_traversal(value))
    return None


def run_job(
    target: str, args: tuple[Any, ...], repeat: int, *, size: bool = False
) -> tuple[float, Any, dict[str, Any]]:
    """Run a job ``repeat`` times and return the best time, the last result and extras."""
    fun = resolve(target)
    best = math.inf
    value = None
    for _ in range(repeat):
        reset_caches()
        start = perf_counter()
        value = fun(*args)
        best = min(best, perf_counter() - start)
    extra: dict[str, Any] = {}
    if size:
        extra["size"] = expression_size(value)
    return best, as_number(value), extra


def run_prepared(target: str, args: tuple[Any, ...], repeat: int) -> float:
    """Build the callable of a numeric job (untimed) and return its best time."""
    call = resolve(target)(*args)
    best = math.inf
    for _ in range(repeat):
        start = perf_counter()
        call()
        best = min(best, perf_counter() - start)
    return best


def run_memory(target: str, args: tuple[Any, ...], prepared: bool) -> dict[str, int]:
    """Peak and retained memory (bytes) of one call, measured with tracemalloc."""
    if prepared:
        call = resolve(target)(*args)
    else:
        fun = resolve(target)
        reset_caches()

        def call() -> Any:
            return fun(*args)

    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        tracemalloc.reset_peak()
        value = call()
        peak = tracemalloc.get_traced_memory()[1]
        del value
        retained = tracemalloc.get_traced_memory()[0] - before
    finally:
        tracemalloc.stop()
    return {"peak": max(peak - before, 0), "retained": max(retained, 0)}


def execute(job: tuple[Any, ...]) -> tuple[str, Any, Any, dict[str, Any]]:
    """Run a job and build the reply (exceptions become ``"error"`` replies)."""
    target, args, repeat = job[:3]
    options: dict[str, Any] = job[3] if len(job) > 3 and job[3] else {}
    try:
        if options.get("memory"):
            extra = run_memory(target, args, bool(options.get("prepared")))
            return "ok", extra["peak"], None, extra
        if options.get("prepared"):
            return "ok", run_prepared(target, args, repeat), None, {}
        elapsed, value, extra = run_job(
            target, args, repeat, size=bool(options.get("size"))
        )
        return "ok", elapsed, value, extra
    except MemoryError:
        return "error", "MemoryError: not enough memory", None, {}
    except Exception as exc:
        return "error", f"{type(exc).__name__}: {exc}", None, {}


# Numeric benchmarks (``benchmark numeric``): the subjects compute the same values.
#
# Points: x uniform in [-1, 1] (Legendre functions) or θ uniform in [0, π] and φ in
# [0, 2π) (spherical harmonics), from numpy's default generator with the given seed.
# The "all" and "loop" modes return arrays in scipy's layout: index [n, m] with the
# negative orders at the end (index 2L + 1 + m).


def numeric_points(function: str, count: int, seed: int) -> tuple[Any, ...]:
    """The random points of a numeric benchmark: ``(x,)`` or ``(θ, φ)``."""
    import numpy as np

    rng = np.random.default_rng(seed)
    if function == "spherical-harmonic":
        return rng.uniform(0.0, math.pi, count), rng.uniform(0.0, 2 * math.pi, count)
    return (rng.uniform(-1.0, 1.0, count),)


def _scipy_special() -> Any:
    import scipy.special

    return scipy.special


def _single(
    function: str, subject: str, normalization: Any, points: tuple[Any, ...]
) -> Callable[[int, int], Any]:
    """``f(n, m)``: the values of one function at the points, as the subject returns."""
    if subject == "scipy":
        sp = _scipy_special()
        norm = normalization == "orthonormal"
        if function == "legendre":
            return lambda n, m: sp.legendre_p(n, points[0])[0]
        if function == "associated-legendre":
            return lambda n, m: sp.assoc_legendre_p(n, m, points[0], norm=norm)[0]
        return lambda n, m: sp.sph_harm_y(n, m, points[0], points[1])
    from polyharmonics import associated_legendre, legendre, spherical_harmonic

    backend: Any = "mpmath" if subject == "mpmath" else "numpy"
    if function == "legendre":
        return lambda n, m: legendre(n, at=points[0], backend=backend)
    if function == "associated-legendre":
        return lambda n, m: associated_legendre(
            n, m, at=points[0], normalization=normalization, backend=backend
        )
    return lambda n, m: spherical_harmonic(n, m, points[0], points[1], backend=backend)


def _all(
    function: str, subject: str, normalization: Any, points: tuple[Any, ...]
) -> Callable[[int], Any]:
    """``f(L)``: every degree (and order) up to L in one call, in scipy's layout."""
    if subject == "scipy":
        sp = _scipy_special()
        norm = normalization == "orthonormal"
        if function == "legendre":
            return lambda L: sp.legendre_p_all(L, points[0])[0]
        if function == "associated-legendre":
            return lambda L: sp.assoc_legendre_p_all(L, L, points[0], norm=norm)[0]
        return lambda L: sp.sph_harm_y_all(L, L, points[0], points[1])
    if subject != "polyharmonics":
        raise ValueError(f"{subject} has no function for every degree")
    from polyharmonics.all_degrees import (
        associated_legendre_all,
        legendre_all,
        spherical_harmonic_all,
    )

    if function == "legendre":
        return lambda L: legendre_all(L, at=points[0])
    if function == "associated-legendre":
        return lambda L: associated_legendre_all(
            L, at=points[0], normalization=normalization, layout="scipy"
        )
    return lambda L: spherical_harmonic_all(L, points[0], points[1], layout="scipy")


def _loop(
    function: str, subject: str, normalization: str, points: tuple[Any, ...]
) -> Callable[[int], Any]:
    """``f(L)``: every degree (and order) up to L, one call per function."""
    import numpy as np

    if subject != "polyharmonics" and subject != "scipy":
        raise ValueError(f"the loop mode is not available for {subject}")
    single = _single(function, subject, normalization, points)
    count = points[0].shape
    dtype = complex if function == "spherical-harmonic" else float

    def loop(L: int) -> Any:
        if function == "legendre":
            out = np.empty((L + 1, *count))
            for n in range(L + 1):
                out[n] = single(n, 0)
            return out
        out = np.zeros((L + 1, 2 * L + 1, *count), dtype=dtype)
        for n in range(L + 1):
            for m in range(-n, n + 1):
                out[n, m] = single(n, m)
        return out

    return loop


def numeric_prepare(
    function: str,
    mode: str,
    subject: str,
    L: int,
    m: int,
    count: int,
    normalization: str,
    seed: int,
) -> Callable[[], Any]:
    """Factory of a numeric job: the call to time, after an untimed warm-up.

    The warm-up evaluates a tiny case of the same subject, function and mode, so that
    imports and first-call initializations are never part of the measurement.
    """
    if mode == "single":
        if subject != "mpmath":  # the mpmath warm-up would be as slow as the job
            _single(function, subject, normalization, numeric_points(function, 2, 1))(
                1, min(m, 1) if m >= 0 else max(m, -1)
            )
        single = _single(
            function, subject, normalization, numeric_points(function, count, seed)
        )
        return lambda: single(L, m)
    build = _all if mode == "all" else _loop
    build(function, subject, normalization, numeric_points(function, 2, 1))(2)
    run = build(function, subject, normalization, numeric_points(function, count, seed))
    return lambda: run(L)


def accuracy_entries(function: str, mode: str, L: int, m: int) -> list[tuple[int, int]]:
    """The (n, m) entries whose accuracy is measured (a sample for the whole range)."""
    if function == "legendre":
        candidates = [(L, 0)] if mode == "single" else [(L, 0), (L // 2, 0), (1, 0)]
    elif mode == "single":
        candidates = [(L, m)]
    else:
        candidates = [(L, 0), (L, L // 2), (L, L), (L, -(L // 2)), (L // 2, L // 4)]
    entries: list[tuple[int, int]] = []
    for n, k in candidates:
        if 0 <= n <= L and (n, k) not in entries:
            entries.append((n, k))
    return entries


#: Points used to measure the accuracy (the first ones of the benchmark points).
ACCURACY_POINTS = 8
#: Decimal digits of the mpmath reference values.
ACCURACY_DPS = 30


def numeric_accuracy(
    function: str,
    mode: str,
    subject: str,
    L: int,
    m: int,
    count: int,
    normalization: str,
    seed: int,
) -> float:
    """Largest error in ulps (local scale) of a sample of the values, against mpmath.

    The reference comes from :func:`polyharmonics.accuracy.reference_values` (an
    independent mpmath evaluation). scipy's values carry the Condon-Shortley phase, so
    for scipy the reference is multiplied by ``(-1)^m`` (exactly) instead of correcting
    the float values. The error is measured in ulps of the local size of the function,
    so that its zeros do not give infinite errors.

    Points are classified as in :func:`polyharmonics.accuracy.accuracy_table`: a
    reference beyond the float range is not an error when the result is the infinity
    of the right sign (overflow) or the closest tiny float (underflow), and those
    points are left out.

    Returns:
        The largest error in ulps; ``inf`` if a result is infinite where the reference
        is finite (or of the wrong sign) and ``nan`` if any result is ``nan``.
    """
    import numpy as np

    from polyharmonics.accuracy import _classify, reference_values

    points = tuple(p[:ACCURACY_POINTS] for p in numeric_points(function, count, seed))
    entries = accuracy_entries(function, mode, L, m)
    if mode == "all":
        table = np.asarray(_all(function, subject, normalization, points)(L))
        values = [table[n] if function == "legendre" else table[n, k] for n, k in entries]
    else:  # single and loop: the loop evaluates every entry with the single function
        single = _single(function, subject, normalization, points)
        values = [single(n, k) for n, k in entries]
    name = function.replace("-", "_")
    worst = 0.0
    found_nan = False
    for (n, k), value in zip(entries, values, strict=True):
        dtype = complex if function == "spherical-harmonic" else float
        computed = np.asarray(np.asarray(value).tolist(), dtype=dtype).reshape(-1)
        if function == "spherical-harmonic":
            ref, scale = reference_values(
                name, n, k, points[0], points[1], dps=ACCURACY_DPS, scale=True
            )
        elif function == "associated-legendre":
            ref, scale = reference_values(
                name, n, k, at=points[0], normalization=normalization,
                dps=ACCURACY_DPS, scale=True,
            )  # fmt: skip
        else:
            ref, scale = reference_values(
                name, n, at=points[0], dps=ACCURACY_DPS, scale=True
            )
        if subject == "scipy" and k % 2:
            ref = -ref
        refs, scales = np.asarray(ref).reshape(-1), np.asarray(scale).reshape(-1)
        for f, r, d in zip(computed.tolist(), refs, scales, strict=True):
            f = complex(f)
            if math.isnan(f.real) or math.isnan(f.imag):
                found_nan = True
                continue
            status, _, ulps, _ = _classify(f, r, d, "local")
            if status in ("ok", "nonfinite"):  # overflow and underflow are not errors
                worst = max(worst, ulps)
    return math.nan if found_nan else worst


def _warm_up() -> None:
    """Import everything the methods use, so that the first measurement is fair."""
    from polyharmonics import associated_legendre, legendre, spherical_harmonic
    from polyharmonics.legendre_polynomials import legendre_def

    legendre(3, at=0.5)
    legendre_def(3, at=0.5)
    associated_legendre(3, 1, at=0.5)
    spherical_harmonic(2, 1, th=0.5, phi=0.5)
    reset_caches()


def _exit_with_parent() -> None:  # pragma: no cover - needs the parent to be killed
    """Stop the worker as soon as the parent process disappears (even if killed)."""
    parent = multiprocessing.parent_process()
    if parent is not None:
        multiprocessing.connection.wait([parent.sentinel])
        os._exit(1)


def _send(conn: Connection, message: tuple[Any, ...]) -> bool:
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
        _send(conn, ("error", f"{type(exc).__name__}: {exc}", None, {}))
        return
    if not _send(conn, ("ready", None, None, {})):  # pragma: no cover
        return
    while True:
        try:
            job = conn.recv()
        except (EOFError, OSError):
            return
        if job is None:
            return
        if not _send(conn, execute(job)):  # pragma: no cover
            return
