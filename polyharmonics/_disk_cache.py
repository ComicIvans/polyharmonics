"""Opt-in persistent (on-disk) cache of symbolic results.

This private module holds the machinery behind :mod:`polyharmonics.cache`. The public
symbolic entry points (``legendre``, ``associated_legendre``, ``spherical_harmonic``,
``real_spherical_harmonic`` and ``surface_gradient`` with no evaluation points) route
their result through :func:`cached`. While the disk cache is disabled (the default)
:func:`cached` only checks a boolean and calls the function, so the behaviour is
exactly that of the uncached library.

Storage format
--------------
Each entry is a small JSON file ``ph-<sha256 of the key>.json`` inside a subdirectory
named after the format and the library versions (``v1-ph0.9.0-sympy1.14.0``). The file
holds the full key, a SHA-256 checksum and the expression encoded as a JSON tree of
allowlisted sympy nodes (``Add``, ``Mul``, ``Pow``, integers and rationals written in
hexadecimal, a few named constants and functions, real symbols and tuples).

Security
--------
Nothing is unpickled and nothing is evaluated: decoding parses JSON and rebuilds the
expression node by node from the allowlist, so no cache file, however crafted, can run
code. Integers are stored in hexadecimal, which also avoids Python's limit on the
conversion of long decimal strings.

The checksum is not keyed and lives in the same file: it detects accidental
corruption (truncated or garbled files, which are ignored and removed), not deliberate
tampering. Anyone who can write to the cache directory can store a different
expression with a matching checksum, and it will be served. Keep the cache directory
writable only by its user (the default per-user directory is); do not point the cache
at a shared or world-writable directory.

Invalidation
------------
The key includes :data:`FORMAT`, the polyharmonics and sympy versions, the function name
and its (validated) arguments. Upgrading either library therefore starts a new,
empty subdirectory; the old ones are removed by ``clear_cache(disk=True)``. An editable
install does not change its version when the code is edited: clear the disk cache
after editing the symbolic code.

Concurrency
-----------
Entries are written to a temporary file in the same directory and moved into place
with :func:`os.replace`, which is atomic, so concurrent readers never see a partial
entry. Every I/O error (for example a ``PermissionError`` on Windows while another
process reads the entry) is swallowed: a cache failure never makes a computation fail.
"""

from __future__ import annotations

import functools
import hashlib
import json
import operator
import os
import re
import tempfile
import threading
import warnings
from collections import OrderedDict
from pathlib import Path
from typing import Any, Callable, TypeVar

from ._symbolic import SYMBOLIC_LOCK

__all__ = [
    "ENV_VAR",
    "FORMAT",
    "cached",
    "cache_dir",
    "configured_path",
    "default_cache_dir",
    "disable",
    "enable",
    "is_enabled",
]

#: Version of the storage format: bump it whenever the encoding (or the meaning of the
#: cached results) changes, so that old entries are no longer read.
FORMAT = 1
#: Environment variable that enables the disk cache: ``1``/``true``/``yes``/``on`` for
#: the default directory, an absolute path (``~`` is expanded) for another directory;
#: ``0``/``false``/``no``/``off`` or empty to leave it disabled. Any other value (a
#: relative path, a mistyped flag such as ``2`` or ``y``) leaves the cache disabled and
#: issues a :class:`RuntimeWarning`, so that no directory is created in the current
#: working directory by mistake.
ENV_VAR = "POLYHARMONICS_DISK_CACHE"

_TRUE = {"1", "true", "yes", "on"}
_FALSE = {"", "0", "false", "no", "off"}
_ENTRY_RE = re.compile(r"^ph-[0-9a-f]{64}\.json$")
_TEMP_RE = re.compile(r"^ph-.*\.tmp$")
_SUBDIR_RE = re.compile(r"^v\d+-ph.+-sympy.+$")
_MEMORY_SIZE = 512

T = TypeVar("T")


class _State:
    """Process-wide configuration and statistics of the disk cache."""

    def __init__(self) -> None:
        self.lock = threading.RLock()
        self.reset()

    def reset(self) -> None:
        with self.lock:
            # None: not configured yet (the environment variable is read on first use)
            self.enabled: bool | None = None
            self.path: Path | None = None
            self.memory: OrderedDict[str, Any] = OrderedDict()
            self.hits = 0
            self.misses = 0
            self.writes = 0
            self.errors = 0


_state = _State()


# --------------------------------------------------------------------------- location


def default_cache_dir() -> Path:
    """Default directory: ``platformdirs.user_cache_dir("polyharmonics", appauthor=False)``.

    Without platformdirs (extra ``cache``): ``$XDG_CACHE_HOME/polyharmonics`` (if that
    variable holds an absolute path) or ``~/.cache/polyharmonics``.
    """
    try:
        import platformdirs
    except ImportError:
        xdg = os.environ.get("XDG_CACHE_HOME", "")
        # the XDG specification says that relative values must be ignored
        base = Path(xdg) if xdg and Path(xdg).is_absolute() else Path.home() / ".cache"
        return base / "polyharmonics"
    return Path(platformdirs.user_cache_dir("polyharmonics", appauthor=False))


def _absolute(path: str | os.PathLike[str]) -> Path:
    """``path`` with ``~`` expanded, made absolute against the current directory.

    :func:`os.path.abspath` is used rather than :meth:`Path.resolve`: it does not touch
    the filesystem nor rewrite symlinks, junctions or short names.
    """
    return Path(os.path.abspath(Path(path).expanduser()))


def _from_env() -> tuple[bool, Path | None, str | None]:
    """``(enabled, directory or None for the default, warning message or None)``."""
    value = os.environ.get(ENV_VAR, "").strip()
    if value.lower() in _FALSE:
        return False, None, None
    if value.lower() in _TRUE:
        return True, None, None
    path = Path(value).expanduser()
    if not path.is_absolute():
        return (
            False,
            None,
            f"{ENV_VAR}={value!r} is neither a flag (1/true/yes/on, 0/false/no/off) "
            "nor an absolute path; the disk cache stays disabled",
        )
    return True, _absolute(path), None


def _configure() -> bool:
    """Resolve the configuration from the environment the first time it is needed."""
    message = None
    with _state.lock:
        if _state.enabled is None:
            _state.enabled, _state.path, message = _from_env()
        enabled = _state.enabled
    if message is not None:  # warn after the state is set: a raising filter is harmless
        warnings.warn(message, RuntimeWarning, stacklevel=3)
    return enabled


def is_enabled() -> bool:
    """Whether results are read from and written to the disk cache."""
    enabled = _state.enabled
    return _configure() if enabled is None else enabled


def configured_path() -> Path:
    """The cache directory in use (or that would be used if the cache were enabled)."""
    _configure()
    return _state.path if _state.path is not None else default_cache_dir()


def enable(path: str | os.PathLike[str] | None = None) -> Path:
    """Enable the disk cache in ``path``, made absolute; return the directory.

    With ``path=None`` the directory is :func:`configured_path`: the one given earlier
    to :func:`enable` or by the environment variable, else :func:`default_cache_dir`.
    An empty path raises :class:`ValueError` (it would mean the current directory).
    """
    if path is not None:
        if not os.fspath(path).strip():
            raise ValueError("the cache directory must not be an empty path")
        root = _absolute(path)
    else:
        try:
            _configure()
        except Warning:  # a warning filter set to "error": the state is set anyway
            pass
        root = configured_path()
    root.mkdir(parents=True, exist_ok=True)
    with _state.lock:
        _state.enabled = True
        if path is not None:
            _state.path = root
        _state.memory.clear()
    return root


def disable() -> None:
    """Disable the disk cache (its files are kept)."""
    with _state.lock:
        _configure()  # keep the directory given by the environment variable, if any
        _state.enabled = False
        _state.memory.clear()


# ---------------------------------------------------------------------------- keys


@functools.cache
def _versions() -> tuple[str, str]:
    import sympy

    from . import __version__

    return str(__version__), str(sympy.__version__)


def _subdir_name() -> str:
    ph_version, sympy_version = _versions()
    name = f"v{FORMAT}-ph{ph_version}-sympy{sympy_version}"
    return re.sub(r"[^A-Za-z0-9._+-]", "_", name)


def cache_dir() -> Path:
    """Directory of the entries of the current format and library versions."""
    return configured_path() / _subdir_name()


def _key(function: str, args: tuple[Any, ...]) -> dict[str, Any]:
    ph_version, sympy_version = _versions()
    return {
        "format": FORMAT,
        "polyharmonics": ph_version,
        "sympy": sympy_version,
        "function": function,
        "args": list(args),
    }


def _dumps(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True)


def _digest(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


# ------------------------------------------------------------------------ encoding


class _Unsupported(Exception):
    """The expression contains a node the safe encoding does not cover."""


@functools.cache
def _functions() -> dict[str, Any]:
    import sympy

    return {
        name: getattr(sympy, name)
        for name in (
            "sin",
            "cos",
            "tan",
            "exp",
            "log",
            "Abs",
            "sign",
            "conjugate",
            "re",
            "im",
        )
    }


@functools.cache
def _constants() -> dict[str, Any]:
    from sympy import S

    return {
        "I": S.ImaginaryUnit,
        "pi": S.Pi,
        "E": S.Exp1,
        "oo": S.Infinity,
        "-oo": S.NegativeInfinity,
        "zoo": S.ComplexInfinity,
        "nan": S.NaN,
    }


def _encode(obj: Any) -> Any:
    """JSON tree of a sympy expression (or a tuple of them)."""
    from sympy import Add, Basic, Mul, Pow, Symbol
    from sympy.core.function import AppliedUndef

    if isinstance(obj, tuple):
        return ["t", [_encode(item) for item in obj]]
    if not isinstance(obj, Basic):
        raise _Unsupported(type(obj).__name__)
    if obj.is_Integer:
        return ["i", format(int(obj), "x")]
    if obj.is_Rational:
        return ["q", format(int(obj.p), "x"), format(int(obj.q), "x")]
    for name, constant in _constants().items():
        if obj is constant:
            return ["c", name]
    if type(obj) is Symbol:
        assumptions = obj._assumptions_orig
        if not all(isinstance(v, bool) for v in assumptions.values()):
            raise _Unsupported("symbol assumptions")
        return ["s", obj.name, dict(sorted(assumptions.items()))]
    if type(obj) is Add:
        return ["+", [_encode(a) for a in obj.args]]
    if type(obj) is Mul:
        return ["*", [_encode(a) for a in obj.args]]
    if type(obj) is Pow:
        return ["^", _encode(obj.base), _encode(obj.exp)]
    name = type(obj).__name__
    if not isinstance(obj, AppliedUndef) and _functions().get(name) is type(obj):
        return ["f", name, [_encode(a) for a in obj.args]]
    raise _Unsupported(name)


def _decode(tree: Any) -> Any:
    """Inverse of :func:`_encode`; any malformed input raises (no code is executed)."""
    from sympy import Add, Integer, Mul, Pow, Rational, Symbol

    tag = tree[0]
    if tag == "i" and len(tree) == 2:
        return Integer(int(_hex(tree[1]), 16))
    if tag == "q" and len(tree) == 3:
        return Rational(int(_hex(tree[1]), 16), int(_hex(tree[2]), 16))
    if tag == "c" and len(tree) == 2:
        return _constants()[tree[1]]
    if tag == "s" and len(tree) == 3:
        name, assumptions = tree[1], tree[2]
        if not isinstance(name, str) or not isinstance(assumptions, dict):
            raise ValueError("malformed symbol")
        if not all(isinstance(v, bool) for v in assumptions.values()):
            raise ValueError("malformed symbol assumptions")
        return Symbol(name, **assumptions)
    if tag == "t" and len(tree) == 2:
        return tuple(_decode(item) for item in _items(tree[1]))
    if tag == "+" and len(tree) == 2:
        return Add._from_args([_decode(a) for a in _items(tree[1])])
    if tag == "*" and len(tree) == 2:
        return Mul._from_args([_decode(a) for a in _items(tree[1])])
    if tag == "^" and len(tree) == 3:
        return Pow(_decode(tree[1]), _decode(tree[2]), evaluate=False)
    if tag == "f" and len(tree) == 3:
        function = _functions()[tree[1]]
        return function(*[_decode(a) for a in _items(tree[2])], evaluate=False)
    raise ValueError(f"unknown node {tag!r}")


def _hex(value: Any) -> str:
    if not isinstance(value, str) or not re.fullmatch(r"-?[0-9a-f]+", value):
        raise ValueError("malformed integer")
    return value


def _items(value: Any) -> list[Any]:
    if not isinstance(value, list):
        raise ValueError("malformed node list")
    return value


# ---------------------------------------------------------------------------- I/O


def _remember(name: str, value: Any) -> None:
    with _state.lock:
        _state.memory[name] = value
        _state.memory.move_to_end(name)
        while len(_state.memory) > _MEMORY_SIZE:
            _state.memory.popitem(last=False)


def _count(field: str) -> None:
    with _state.lock:
        setattr(_state, field, getattr(_state, field) + 1)


def _remove(path: Path) -> None:
    try:
        path.unlink()
    except OSError:
        pass


def _load(path: Path, key: dict[str, Any]) -> tuple[bool, Any]:
    """``(True, value)`` for a valid entry, ``(False, None)`` otherwise."""
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        return False, None
    except OSError:
        _count("errors")
        return False, None
    try:
        data = json.loads(text)
        if data["key"] != key:
            raise ValueError("key mismatch")
        tree = data["value"]
        if data["checksum"] != _digest(_dumps(tree)):
            raise ValueError("checksum mismatch")
        return True, _decode(tree)
    except Exception:  # corrupted or tampered entry: ignore it and drop the file
        _count("errors")
        _remove(path)
        return False, None


def _store(directory: Path, path: Path, key: dict[str, Any], value: Any) -> None:
    try:
        tree = _encode(value)
        # Write only what reads back identical (structural equality).
        if _decode(tree) != value:
            raise _Unsupported("round trip")
    except (_Unsupported, RecursionError):
        return
    text = _dumps({"key": key, "checksum": _digest(_dumps(tree)), "value": tree})
    temp = None
    try:
        directory.mkdir(parents=True, exist_ok=True)
        fd, temp = tempfile.mkstemp(prefix="ph-", suffix=".tmp", dir=directory)
        with os.fdopen(fd, "w", encoding="utf-8") as file:
            file.write(text)
        os.replace(temp, path)
        temp = None
        _count("writes")
    except OSError:
        _count("errors")
    finally:
        if temp is not None:
            _remove(Path(temp))


def _plain(value: Any) -> bool | int | str:
    """A key argument as a plain JSON value (numpy scalars included)."""
    if isinstance(value, str):
        return str(value)
    if isinstance(value, (bool, _np_bool_types())):
        return bool(value)
    return operator.index(value)


@functools.cache
def _np_bool_types() -> tuple[type, ...]:
    try:
        import numpy as np
    except ImportError:  # pragma: no cover - numpy is a core dependency
        return ()
    return (np.bool_,)


def cached(function: str, args: tuple[Any, ...], compute: Callable[[], T]) -> T:
    """``compute()``, read from / written to the disk cache when it is enabled.

    ``function`` and ``args`` (JSON values: ints, bools, strings) identify the result;
    the arguments must already be validated and normalized. The computation (and the
    write of its result) holds :data:`polyharmonics._symbolic.SYMBOLIC_LOCK`, so that
    the symbolic results are computed one at a time (see :mod:`polyharmonics._symbolic`).
    """
    with SYMBOLIC_LOCK:
        return _cached(function, args, compute)


def _cached(function: str, args: tuple[Any, ...], compute: Callable[[], T]) -> T:
    try:
        enabled = _state.enabled or (_state.enabled is None and _configure())
    except Exception:  # e.g. the configuration warning turned into an error
        enabled = False
    if not enabled:
        return compute()
    try:
        key = _key(function, tuple(map(_plain, args)))
        name = _digest(_dumps(key))
        with _state.lock:
            if name in _state.memory:
                _state.memory.move_to_end(name)
                _state.hits += 1
                return _state.memory[name]
        directory = cache_dir()
        path = directory / f"ph-{name}.json"
        found, value = _load(path, key)
    except Exception:  # never let the cache make a computation fail
        _count("errors")
        return compute()
    if found:
        _count("hits")
        _remember(name, value)
        return value
    _count("misses")
    result = compute()
    _store(directory, path, key, result)
    _remember(name, result)
    return result


# ----------------------------------------------------------------- maintenance


def _entry_dirs(root: Path) -> list[Path]:
    try:
        return [p for p in root.iterdir() if p.is_dir() and _SUBDIR_RE.match(p.name)]
    except OSError:
        return []


def disk_usage() -> tuple[int, int, int]:
    """``(entries, bytes, stale entries)`` in the configured directory."""
    current = _subdir_name()
    entries = size = stale = 0
    for directory in _entry_dirs(configured_path()):
        try:
            files = [f for f in directory.iterdir() if _ENTRY_RE.match(f.name)]
        except OSError:
            continue
        for file in files:
            try:
                file_size = file.stat().st_size
            except OSError:
                continue
            if directory.name == current:
                entries += 1
                size += file_size
            else:
                stale += 1
    return entries, size, stale


def clear_disk() -> int:
    """Remove the entries (of every version) and leftover temporary files.

    Only files named like cache entries, inside subdirectories named like cache
    subdirectories, are removed, so pointing the cache at a directory that holds other
    files is harmless. Returns the number of files removed.
    """
    removed = 0
    for directory in _entry_dirs(configured_path()):
        try:
            files = list(directory.iterdir())
        except OSError:
            continue
        for file in files:
            if _ENTRY_RE.match(file.name) or _TEMP_RE.match(file.name):
                try:
                    file.unlink()
                    removed += 1
                except OSError:
                    pass
        try:
            directory.rmdir()  # only succeeds if it is now empty
        except OSError:
            pass
    clear_memory()
    return removed


def clear_memory() -> None:
    """Forget the results kept in memory by the disk cache layer."""
    with _state.lock:
        _state.memory.clear()


def stats() -> dict[str, int]:
    """Hit, miss, write and error counters (since the last reset) and memory size."""
    with _state.lock:
        return {
            "hits": _state.hits,
            "misses": _state.misses,
            "writes": _state.writes,
            "errors": _state.errors,
            "memory": len(_state.memory),
        }


def reset_stats() -> None:
    with _state.lock:
        _state.hits = _state.misses = _state.writes = _state.errors = 0


def _reset() -> None:
    """Back to the initial state (configuration re-read from the environment)."""
    _state.reset()
