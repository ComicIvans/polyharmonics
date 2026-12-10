"""Tests for the array API path of the all-degrees functions (B13).

The generic implementation is exercised through ``array_api_compat.numpy`` (a non-numpy
namespace object wrapping numpy) and, when installed, ``array_api_strict``, PyTorch and
JAX. Its results are compared with the numpy fast path, which is independent code (it
uses extended-exponent arithmetic). A monkeypatched numpy kernel proves which path ran.
"""

import numpy as np
import pytest

from polyharmonics import (
    _numeric,
    associated_legendre_all,
    legendre_all,
    lm_index,
    spherical_harmonic_all,
)
from polyharmonics._array_api import resolve_namespace
from polyharmonics.conventions import NORMALIZATIONS

aac = pytest.importorskip("array_api_compat")
anp = pytest.importorskip("array_api_compat.numpy")

TH = np.array([0.0, 0.3, 1.1, 2.0, np.pi, -0.6])
PHI = np.array([0.2, 1.0, 2.5, 4.0, 5.5, 0.9])
X = np.array([-1.0, -0.4, 0.0, 0.35, 0.8, 1.0])


@pytest.fixture
def no_fast_path(monkeypatch):
    """Make the numpy kernels unusable, so only the generic path can succeed."""

    def fail(*args, **kwargs):
        raise AssertionError("the numpy fast path was used")

    monkeypatch.setattr(_numeric, "kernel_rows", fail)
    monkeypatch.setattr(_numeric, "legendre_p_rows", fail)


def to_numpy(array):
    return np.asarray(array)


def test_resolve_namespace():
    assert resolve_namespace(None, np.ones(3), 0.5, [1.0]) is None
    assert resolve_namespace(np, anp.asarray([1.0])) is None
    assert resolve_namespace(anp, 0.5) is anp
    assert resolve_namespace(None, None) is None


@pytest.mark.parametrize("polar", [False, True])
def test_legendre_all_generic(no_fast_path, polar):
    points = TH if polar else X
    got = legendre_all(30, at=anp.asarray(points), polar=polar, xp=anp)
    assert got.shape == (31, points.size)


def test_legendre_all_generic_matches_numpy():
    ref = legendre_all(30, at=X)
    got = legendre_all(30, at=X.tolist(), xp=anp)
    np.testing.assert_allclose(to_numpy(got), ref, rtol=1e-13, atol=1e-14)


@pytest.mark.parametrize("normalization", NORMALIZATIONS)
@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("layout", ["packed", "square", "scipy"])
def test_associated_all_generic_matches_numpy(normalization, csphase, layout):
    L = 12
    kwargs = dict(normalization=normalization, csphase=csphase, layout=layout)
    ref = associated_legendre_all(L, at=X, **kwargs)
    got = associated_legendre_all(L, at=anp.asarray(X), xp=anp, **kwargs)
    assert got.shape == ref.shape
    np.testing.assert_allclose(to_numpy(got), ref, rtol=1e-12, atol=1e-13)


@pytest.mark.parametrize("wrt", ["theta", "x"])
@pytest.mark.parametrize("polar", [False, True])
def test_associated_all_generic_derivatives(wrt, polar):
    L = 9
    points = TH if polar else X
    kwargs = dict(polar=polar, diff_n=2, wrt=wrt, normalization="orthonormal")
    ref = associated_legendre_all(L, at=points, **kwargs)
    got = to_numpy(associated_legendre_all(L, at=anp.asarray(points), xp=anp, **kwargs))
    assert got.shape == ref.shape
    np.testing.assert_array_equal(np.isinf(got), np.isinf(ref))
    finite = np.isfinite(ref)
    np.testing.assert_allclose(got[finite], ref[finite], rtol=1e-11, atol=1e-11)


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("normalization", NORMALIZATIONS)
def test_spherical_all_generic_matches_numpy(real, normalization):
    L = 10
    kwargs = dict(real=real, normalization=normalization, csphase=True)
    ref = spherical_harmonic_all(L, TH, PHI, diff_n=1, **kwargs)
    got = spherical_harmonic_all(
        L, anp.asarray(TH), anp.asarray(PHI), diff_n=1, xp=anp, **kwargs
    )
    assert got.dtype == ref.dtype
    np.testing.assert_allclose(to_numpy(got), ref, rtol=1e-12, atol=1e-13)


def test_spherical_all_generic_runs_without_numpy_kernel(no_fast_path):
    got = spherical_harmonic_all(
        4, anp.asarray(TH), anp.asarray(PHI), xp=anp, layout="square"
    )
    assert got.shape == (5, 9, TH.size)
    got = associated_legendre_all(4, at=anp.asarray(X), xp=anp, diff_n=1, wrt="x")
    assert got.shape == (2, 25, X.size)


def test_numpy_input_uses_fast_path(monkeypatch):
    import polyharmonics._array_api as generic

    def fail(*args, **kwargs):
        raise AssertionError("the generic path was used")

    monkeypatch.setattr(generic, "associated_legendre_all", fail)
    monkeypatch.setattr(generic, "spherical_harmonic_all", fail)
    associated_legendre_all(3, at=X)
    associated_legendre_all(3, at=X, xp=np)
    spherical_harmonic_all(3, TH, PHI)


def test_float32_is_preserved():
    x32 = anp.asarray(X, dtype=anp.float32)
    got = associated_legendre_all(6, at=x32, xp=anp, normalization="orthonormal")
    assert got.dtype == anp.float32
    ref = associated_legendre_all(6, at=X, normalization="orthonormal")
    np.testing.assert_allclose(to_numpy(got), ref, rtol=2e-5, atol=2e-6)
    th32, phi32 = anp.asarray(TH, dtype=anp.float32), anp.asarray(PHI, dtype=anp.float32)
    y = spherical_harmonic_all(6, th32, phi32, xp=anp)
    assert y.dtype == anp.complex64


def test_reduced_range_of_generic_path():
    """Documented limitation: without the extended exponent the sectoral seed
    sin^500(11.5°) ≈ 1e-350 underflows, while the numpy path keeps P̄_3000^500."""
    th = np.radians(11.5)
    fast = associated_legendre_all(3000, at=th, polar=True, normalization="orthonormal")
    generic = associated_legendre_all(
        3000, at=anp.asarray(th), polar=True, normalization="orthonormal", xp=anp
    )
    assert fast[lm_index(3000, 500)] == pytest.approx(2.4113537408, rel=1e-9)
    assert float(generic[lm_index(3000, 500)]) == 0.0
    # Where the values are in range both agree.
    np.testing.assert_allclose(
        to_numpy(generic[lm_index(3000, 0) : lm_index(3000, 50)]),
        fast[lm_index(3000, 0) : lm_index(3000, 50)],
        rtol=1e-9,
        atol=1e-12,
    )


def test_generic_errors():
    with pytest.raises(TypeError, match="out"):
        associated_legendre_all(2, at=anp.asarray(X), xp=anp, out=np.zeros((9, 6)))
    with pytest.raises(ValueError):
        associated_legendre_all(2, at=anp.asarray([1.5]), xp=anp)
    with pytest.raises(TypeError):
        associated_legendre_all(2, at=anp.asarray([1 + 1j]), xp=anp)


def test_array_api_strict():
    xps = pytest.importorskip("array_api_strict")
    ref = spherical_harmonic_all(5, TH, PHI, diff_n=2)
    got = spherical_harmonic_all(5, xps.asarray(TH), xps.asarray(PHI), diff_n=2)
    np.testing.assert_allclose(np.asarray(got), ref, rtol=1e-12, atol=1e-13)


def test_torch():
    torch = pytest.importorskip("torch")
    th = torch.tensor(TH, dtype=torch.float64)
    phi = torch.tensor(PHI, dtype=torch.float64)
    got = spherical_harmonic_all(5, th, phi)
    assert isinstance(got, torch.Tensor)
    np.testing.assert_allclose(got.numpy(), spherical_harmonic_all(5, TH, PHI), atol=1e-12)


def test_jax():
    jnp = pytest.importorskip("jax.numpy")
    got = associated_legendre_all(5, at=jnp.asarray(X, dtype=jnp.float32))
    np.testing.assert_allclose(
        np.asarray(got), associated_legendre_all(5, at=X), rtol=1e-4, atol=1e-4
    )


def test_unnormalized_exact_zeros_and_overflow_match_numpy():
    # The factorial factor is applied in finite steps: exact zeros (poles, parity zeros)
    # stay 0 instead of inf * 0 = NaN, and only true overflows are inf.
    import warnings

    points = np.array([1.0, 0.0, -1.0, 0.5])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = to_numpy(
            associated_legendre_all(
                200, at=anp.asarray(points), xp=anp, normalization="unnormalized"
            )
        )
    ref = associated_legendre_all(200, at=points, normalization="unnormalized")
    assert not np.any(np.isnan(got)) and np.any(np.isinf(ref))
    np.testing.assert_array_equal(got == 0, ref == 0)
    np.testing.assert_array_equal(np.isinf(got), np.isinf(ref))
    finite = np.isfinite(ref) & (ref != 0)
    # (subnormal values only agree to their absolute resolution)
    np.testing.assert_allclose(got[finite], ref[finite], rtol=1e-11, atol=1e-300)


@pytest.mark.parametrize("real", [False, True])
def test_unnormalized_harmonics_overflow_match_numpy(real):
    th_values = np.array([0.0, np.pi / 2, 1.0])
    phi_values = np.zeros(3)
    got = to_numpy(
        spherical_harmonic_all(
            200,
            anp.asarray(th_values),
            anp.asarray(phi_values),
            xp=anp,
            real=real,
            normalization="unnormalized",
        )
    )
    ref = spherical_harmonic_all(
        200, th_values, phi_values, real=real, normalization="unnormalized"
    )
    assert not np.any(np.isnan(got)) and not np.any(np.isnan(ref))
    np.testing.assert_array_equal(got == 0, ref == 0)
    np.testing.assert_array_equal(np.isinf(got), np.isinf(ref))
    finite = np.isfinite(ref) & (ref != 0)
    # (subnormal values only agree to their absolute resolution)
    np.testing.assert_allclose(got[finite], ref[finite], rtol=1e-11, atol=1e-300)
