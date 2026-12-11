"""The lazy top-level exports of ``polyharmonics`` (PEP 562)."""

import subprocess
import sys
import types

import pytest

import polyharmonics

# Scripts run in fresh interpreters. "fresh" imports only the package: it first records
# the heavy modules that were imported (laziness) and then checks the submodule
# attributes, which import them. "shadow" imports two submodules before the package.
_SCRIPTS = {
    "fresh": (
        "import sys, polyharmonics\n"
        "heavy = ('numpy', 'sympy', 'scipy', 'matplotlib', 'plotly', 'ipywidgets', "
        "'pandas', 'platformdirs', 'mpmath')\n"
        "print(sorted({m.split('.')[0] for m in sys.modules} & set(heavy)))\n"
        "import polyharmonics as p\n"
        "names = ('legendre_polynomials', 'associated_legendre_functions',\n"
        "         'spherical_harmonics', 'warnings')\n"
        "print(all(n in dir(p) for n in names),\n"
        "      [getattr(p, n).__name__ for n in names])"
    ),
    "shadow": (
        "import polyharmonics.hyperspherical, polyharmonics.zernike_polynomials\n"
        "import polyharmonics as p\n"
        "from polyharmonics import legendre_q\n"
        "print(all(callable(f) and not isinstance(f, type(p)) for f in "
        "(p.gegenbauer, p.jacobi, p.zernike, legendre_q)))"
    ),
}


@pytest.fixture(scope="module")
def fresh_output() -> dict[str, tuple[int, list[str], str]]:
    """``(returncode, stdout lines, stderr)`` of each script of ``_SCRIPTS``, run
    concurrently."""
    processes = {
        name: subprocess.Popen(
            [sys.executable, "-c", code],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        for name, code in _SCRIPTS.items()
    }
    output = {}
    for name, process in processes.items():
        stdout, stderr = process.communicate()
        output[name] = (process.returncode, stdout.strip().splitlines(), stderr)
    return output


def _lines(fresh_output, name: str) -> list[str]:
    returncode, lines, stderr = fresh_output[name]
    assert returncode == 0, stderr
    return lines


def test_every_lazy_name_resolves():
    for name, (_, attribute) in polyharmonics._LAZY.items():
        value = getattr(polyharmonics, name)
        assert value is not None, name
        # A function is never shadowed by a submodule of the same name.
        assert (attribute is None) == isinstance(value, types.ModuleType), name


def test_all_and_dir():
    assert set(polyharmonics.__all__) - {"__version__"} <= set(polyharmonics._LAZY)
    assert set(polyharmonics._LAZY) <= set(dir(polyharmonics))
    assert len(polyharmonics.__all__) == len(set(polyharmonics.__all__))


def test_functions_are_not_shadowed_by_submodules(fresh_output):
    # Importing a module that imports another one first must not replace the function
    # exported under the same name (the modules have different names from the functions).
    assert _lines(fresh_output, "shadow") == ["True"]


def test_import_is_lazy(fresh_output):
    assert _lines(fresh_output, "fresh")[0] == "[]"


def test_aliases():
    p = polyharmonics
    assert p.spin_weighted_spherical_harmonic is p.spin_weighted_harmonic
    assert p.spherical_harmonic_product is p.product_expansion
    assert p.legendre_product is p.linearize_legendre
    assert p.hyperspherical.sphere_area is p.hyperspherical.surface_area
    assert p.clear_cache is p.cache.clear_cache


def test_core_submodules_are_attributes_in_a_fresh_interpreter(fresh_output):
    # The package docstring promises that every submodule is an attribute, whatever
    # was imported before.
    assert _lines(fresh_output, "fresh")[1] == (
        "True ['polyharmonics.legendre_polynomials', "
        "'polyharmonics.associated_legendre_functions', "
        "'polyharmonics.spherical_harmonics', 'polyharmonics.warnings']"
    )
