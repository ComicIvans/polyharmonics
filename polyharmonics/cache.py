"""Caches of symbolic results: in memory and (opt-in) on disk.

The symbolic paths keep intermediate expressions in memory (see
:func:`clear_cache`). In addition, the final symbolic results of
:func:`~polyharmonics.legendre`, :func:`~polyharmonics.associated_legendre`,
:func:`~polyharmonics.spherical_harmonic`,
:func:`~polyharmonics.real_spherical_harmonic` and
:func:`~polyharmonics.surface_gradient` (called without evaluation points) can be
kept in a persistent disk cache, so that they are not recomputed by every new process
(scripts, the command line, benchmarks run in subprocesses).

The disk cache is **disabled by default**. Enable it with :func:`enable_disk_cache` or
with the environment variable ``POLYHARMONICS_DISK_CACHE``: ``1`` (or ``true``,
``yes``, ``on``) uses the default directory, an absolute path (``~`` is expanded) is
used as the directory, and ``0``, ``false``, ``no``, ``off`` or an empty value keep it
disabled. Any other value (a relative path, a mistyped flag such as ``2``) keeps it
disabled and issues a :class:`RuntimeWarning`. The default directory is
``platformdirs.user_cache_dir("polyharmonics", appauthor=False)`` (``pip install
"polyharmonics[cache]"``), or ``~/.cache/polyharmonics`` without platformdirs.
Directories are made absolute when they are set, so a later :func:`os.chdir` does not
move the cache.

Entries are keyed by the storage format, the polyharmonics and sympy versions, the
function and its arguments, so upgrading either library never serves stale results.
They are JSON files that are decoded node by node from an allowlist of sympy classes:
nothing is unpickled or evaluated, so no cache file can run code. A SHA-256 checksum
detects accidental corruption (such entries are ignored and removed), but it is not a
protection against deliberate tampering: whoever can write to the cache directory can
change the results it serves. Keep the directory writable only by its user (the
default per-user directory is). Writes are atomic (temporary file and
:func:`os.replace`), and every I/O error is ignored, so the cache never makes a
computation fail.

An editable (development) install keeps its version number when the code changes:
call ``clear_cache(disk=True)`` after editing the symbolic code.
"""

from __future__ import annotations

import os
from dataclasses import dataclass
from pathlib import Path

from . import _disk_cache

__all__ = [
    "CacheInfo",
    "cache_info",
    "clear_cache",
    "disable_disk_cache",
    "enable_disk_cache",
]


@dataclass(frozen=True)
class CacheInfo:
    """State of the caches, as returned by :func:`cache_info`.

    Attributes:
        disk_enabled: Whether the disk cache is in use.
        disk_path: Directory of the disk cache (the one that would be used if it is
            disabled).
        disk_entries: Entries of the current format and library versions.
        disk_bytes: Size in bytes of those entries.
        disk_stale_entries: Entries written by other versions (never read; removed by
            ``clear_cache(disk=True)``).
        hits: Results served by the disk cache layer in this process.
        misses: Results computed because they were not in the disk cache.
        writes: Entries written in this process.
        errors: Unreadable, corrupted or unwritable entries met in this process.
        memory_entries: Expressions held in memory by the symbolic methods and by the
            disk cache layer.
    """

    disk_enabled: bool
    disk_path: Path
    disk_entries: int
    disk_bytes: int
    disk_stale_entries: int
    hits: int
    misses: int
    writes: int
    errors: int
    memory_entries: int


def enable_disk_cache(path: str | os.PathLike[str] | None = None) -> Path:
    """Enable the persistent disk cache of symbolic results.

    Args:
        path (str, path-like, None): The cache directory, created if needed; a
            relative path is taken relative to the current directory and made
            absolute. If None (default), the directory in use before (one given
            earlier to this function or by ``POLYHARMONICS_DISK_CACHE``), else
            ``platformdirs.user_cache_dir("polyharmonics", appauthor=False)`` (or
            ``~/.cache/polyharmonics`` without platformdirs); this is the
            ``disk_path`` reported by :func:`cache_info`.

    Returns:
        The cache directory, as an absolute path.

    Raises:
        ValueError: If ``path`` is an empty string.

    The setting applies to the current process and takes precedence over the
    environment variable ``POLYHARMONICS_DISK_CACHE``. The cache directory should be
    writable only by its user: see the module documentation.

    Examples:
        >>> import tempfile
        >>> from polyharmonics import legendre
        >>> from polyharmonics.cache import cache_info, disable_disk_cache
        >>> with tempfile.TemporaryDirectory() as folder:
        ...     _ = enable_disk_cache(folder)
        ...     first = legendre(7)  # computed and written
        ...     clear_cache()  # forget what is in memory
        ...     legendre(7) == first  # read from the disk
        ...     cache_info().disk_entries
        ...     disable_disk_cache()
        True
        1
    """
    return _disk_cache.enable(path)


def disable_disk_cache() -> None:
    """Disable the persistent disk cache (its files are kept).

    The setting applies to the current process and takes precedence over the
    environment variable ``POLYHARMONICS_DISK_CACHE``.

    Examples:
        >>> disable_disk_cache()
        >>> cache_info().disk_enabled
        False
    """
    _disk_cache.disable()


def clear_cache(*, memory: bool = True, disk: bool = False) -> None:
    """Free the cached symbolic results.

    Args:
        memory (bool): Keyword-only. Forget the expressions kept in memory by the
            symbolic methods (default True).
        disk (bool): Keyword-only. Remove the entries of the disk cache, of every
            version, from its directory (default False). Only files named like cache
            entries are removed; this works even if the disk cache is disabled.

    Examples:
        >>> clear_cache()
        >>> cache_info().memory_entries
        0
    """
    from ._validation import as_bool

    memory, disk = as_bool(memory, "memory"), as_bool(disk, "disk")
    if memory:
        from ._lambdify import _compiled
        from .associated_legendre_functions import ass_legendre_store
        from .legendre_polynomials import legendre_store

        legendre_store.reset()
        ass_legendre_store.reset()
        _compiled.cache_clear()
        _disk_cache.clear_memory()
    if disk:
        _disk_cache.clear_disk()


def _memory_entries() -> int:
    import sys

    count = _disk_cache.stats()["memory"]
    legendre_module = sys.modules.get("polyharmonics.legendre_polynomials")
    if legendre_module is not None:
        store = legendre_module.legendre_store
        count += len(store.definition) - 2 + len(store.recursion) - 2
    associated_module = sys.modules.get("polyharmonics.associated_legendre_functions")
    if associated_module is not None:
        a_store = associated_module.ass_legendre_store
        count += sum(map(len, a_store.definition.values()))
        count += sum(map(len, a_store.recursion.values()))
    lambdify_module = sys.modules.get("polyharmonics._lambdify")
    if lambdify_module is not None:
        count += lambdify_module._compiled.cache_info().currsize
    return count


def cache_info() -> CacheInfo:
    """Report the state of the caches (see :class:`CacheInfo`).

    Examples:
        >>> disable_disk_cache()
        >>> info = cache_info()
        >>> info.disk_enabled, info.hits >= 0
        (False, True)
    """
    entries, size, stale = _disk_cache.disk_usage()
    stats = _disk_cache.stats()
    return CacheInfo(
        disk_enabled=_disk_cache.is_enabled(),
        disk_path=_disk_cache.configured_path(),
        disk_entries=entries,
        disk_bytes=size,
        disk_stale_entries=stale,
        hits=stats["hits"],
        misses=stats["misses"],
        writes=stats["writes"],
        errors=stats["errors"],
        memory_entries=_memory_entries(),
    )
