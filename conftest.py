"""Pytest configuration shared by the test suite and the doctests."""

import importlib.util
import os
from pathlib import Path

import pytest

# Typer forces a colour terminal when GITHUB_ACTIONS, FORCE_COLOR or PY_COLORS is set
# (read once, when typer.rich_utils is imported). The ANSI codes then split the messages
# that the CLI tests look for, so the tests run as on a plain, uncoloured terminal.
# POLYHARMONICS_DISK_CACHE would make every test (and every pytest-xdist worker) read and
# write the user's real disk cache; the library reads it lazily, so removing it here
# leaves the cache disabled, as by default. The cache tests set it themselves.
for _variable in ("GITHUB_ACTIONS", "FORCE_COLOR", "PY_COLORS", "POLYHARMONICS_DISK_CACHE"):
    os.environ.pop(_variable, None)

_ROOT = Path(__file__).resolve().parent


@pytest.fixture(autouse=True)
def _restore_mpmath_precision():
    """Give mpmath's global precision back after every test (and doctest).

    A test that sets ``mpmath.mp.dps`` would otherwise change the precision of every
    later test of the same process, which depends on the order of the tests and, with
    pytest-xdist, on how they are distributed among the workers.
    """
    import mpmath

    prec = mpmath.mp.prec
    yield
    mpmath.mp.prec = prec


@pytest.fixture(autouse=True)
def _reseed_module_rng(request):
    """Reseed a test module's shared ``RNG`` from the test's id before every test.

    Many test files draw their random points from one module-level generator. The values
    a test gets then depend on which tests ran before it in the same process, which with
    pytest-xdist changes from run to run. A seed derived from the test id gives every test
    the same points whatever the order or the distribution among the workers.
    """
    module = getattr(request, "module", None)
    rng = getattr(module, "RNG", None)
    if rng is not None and type(rng).__name__ == "Generator":
        import zlib

        import numpy as np

        module.RNG = np.random.default_rng(zlib.crc32(request.node.nodeid.encode()))
    yield


@pytest.fixture
def mypy_cache_dir() -> Path:
    """mypy's cache directory for the tests that type-check a snippet with mypy.

    mypy's SQLite cache does not support concurrent runs (a locked database makes mypy
    fail), so each pytest-xdist worker gets its own directory inside ``.mypy_cache``.
    """
    cache = _ROOT / ".mypy_cache"
    worker = os.environ.get("PYTEST_XDIST_WORKER")
    return cache if worker is None else cache / f"pytest-xdist-{worker}"


def _missing(*modules: str) -> bool:
    return any(importlib.util.find_spec(module) is None for module in modules)


# Modules whose docstring examples need optional extras: without them, skip collecting
# those modules for doctests instead of failing (their test files skip themselves).
collect_ignore_glob = []
# The command line needs the "cli" extra.
if _missing("typer", "rich"):
    collect_ignore_glob.append("polyharmonics/cli/*")
# Plots need the "plot" extra (matplotlib; Pillow comes with it).
if _missing("matplotlib"):
    collect_ignore_glob.append("polyharmonics/plotting.py")
# The notebook explorer needs the "jupyter" extra (ipywidgets) and matplotlib.
if _missing("ipywidgets", "matplotlib"):
    collect_ignore_glob.append("polyharmonics/widgets.py")
