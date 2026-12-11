"""Static return types of the public overloads, checked with mypy.

The runtime types are tested in the other files; this one checks that the typed
overloads promise the same types (scalar -> float/complex, array -> NDArray), so that
annotated user code such as ``z: complex = associated_legendre(3, 1, at=2.0,
branch_cut=3)`` type-checks.
"""

from __future__ import annotations

import textwrap
from pathlib import Path

import pytest

mypy_api = pytest.importorskip("mypy.api")

ROOT = Path(__file__).resolve().parents[1]

SNIPPET = textwrap.dedent(
    """
    from typing import Any, assert_type

    import numpy as np
    from numpy.typing import NDArray

    from polyharmonics import (
        associated_legendre,
        real_spherical_harmonic,
        spherical_harmonic,
        spherical_harmonic_all,
        surface_gradient,
    )

    assert_type(associated_legendre(3, 1, at=0.5), float)
    assert_type(associated_legendre(3, 1, at=2.0, branch_cut=3), complex)
    assert_type(associated_legendre(3, 1, at=0.5j, branch_cut=3), complex)
    assert_type(
        associated_legendre(3, 1, at=[2.0, 3.0], branch_cut=3),
        complex | NDArray[np.complex128],
    )
    assert_type(spherical_harmonic(2, 1, 0.3, 0.4), complex)
    assert_type(spherical_harmonic(2, 1, 0.3, 0.4, real=True), float)
    assert_type(
        spherical_harmonic(2, 1, [0.3], [0.4], real=True),
        float | NDArray[np.float64],
    )
    assert_type(real_spherical_harmonic(2, 1, 0.3, 0.4), float)
    assert_type(spherical_harmonic_all(2, 0.3, 0.4), NDArray[np.complex128])
    assert_type(spherical_harmonic_all(2, 0.3, 0.4, real=True), NDArray[np.float64])
    assert_type(surface_gradient(2, 1, 0.3, 0.4), tuple[complex, complex])
    assert_type(surface_gradient(2, 1, 0.3, 0.4, real=True), tuple[float, float])

    z: complex = associated_legendre(3, 1, at=2.0, branch_cut=3)


    def with_a_bool_flag(real: bool, angles: NDArray[np.float64]) -> None:
        # a plain bool (not a Literal) must match an overload
        surface_gradient(3, 1, 0.1, 0.2, real=real)
        surface_gradient(3, 1, angles, angles, real=real)
        surface_gradient(3, 1, phi=0.2, theta=0.1, real=real)
        surface_gradient(3, 1, real=real)
    """
)


def test_overloads_give_precise_return_types(tmp_path, mypy_cache_dir):
    source = tmp_path / "typed_user_code.py"
    source.write_text(SNIPPET, encoding="utf-8")
    stdout, stderr, status = mypy_api.run(
        [
            "--config-file",
            str(ROOT / "pyproject.toml"),
            "--cache-dir",
            str(mypy_cache_dir),
            "--no-error-summary",
            "--hide-error-context",
            str(source),
        ]
    )
    assert status == 0, stdout + stderr
