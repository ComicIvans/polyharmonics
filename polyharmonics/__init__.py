"""Orthogonal polynomials on the unit sphere.

Legendre polynomials, associated Legendre functions and spherical harmonics, both as
exact symbolic expressions (sympy) and as fast, accurate numeric values (numpy).

The public names are imported lazily (PEP 562), so ``import polyharmonics`` and the
command line start quickly; sympy is only loaded when a function is first used.
"""

from __future__ import annotations

from importlib import import_module
from importlib import metadata as importlib_metadata
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from . import symbols
    from .associated_legendre_functions import associated_legendre
    from .legendre_polynomials import legendre
    from .spherical_harmonics import spherical_harmonic
    from .symbols import phi, th, x

# public name -> (module, attribute); attribute None means the module itself
_LAZY: dict[str, tuple[str, str | None]] = {
    "legendre": (".legendre_polynomials", "legendre"),
    "associated_legendre": (".associated_legendre_functions", "associated_legendre"),
    "spherical_harmonic": (".spherical_harmonics", "spherical_harmonic"),
    "symbols": (".symbols", None),
    "x": (".symbols", "x"),
    "th": (".symbols", "th"),
    "phi": (".symbols", "phi"),
}


def __getattr__(name: str) -> Any:
    try:
        module_name, attribute = _LAZY[name]
    except KeyError:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from None
    module = import_module(module_name, __name__)
    value = module if attribute is None else getattr(module, attribute)
    globals()[name] = value  # cache: later lookups do not go through __getattr__
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(_LAZY))


def clear_cache() -> None:
    """Free the expressions cached by the symbolic methods."""
    from ._lambdify import _compiled
    from .associated_legendre_functions import ass_legendre_store
    from .legendre_polynomials import legendre_store

    legendre_store.reset()
    ass_legendre_store.reset()
    _compiled.cache_clear()


def get_version() -> str:
    try:
        return importlib_metadata.version(__name__)
    except importlib_metadata.PackageNotFoundError:  # pragma: no cover
        return "unknown"


__version__: str = get_version()

__all__ = [
    "legendre",
    "associated_legendre",
    "spherical_harmonic",
    "clear_cache",
    "symbols",
    "x",
    "th",
    "phi",
    "__version__",
]
