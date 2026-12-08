"""Property-based tests (hypothesis) of mathematical identities.

``derandomize=True`` and ``database=None`` keep the runs reproducible and avoid writing a
``.hypothesis`` directory.
"""

import math
from functools import cache

import numpy as np
import pytest
import scipy.special as sp
import sympy
from hypothesis import given, settings
from hypothesis import strategies as st
from hypothesis.extra import numpy as hnp

from polyharmonics import associated_legendre, legendre, spherical_harmonic
from polyharmonics.symbols import phi, th, x

SETTINGS = settings(max_examples=40, deadline=None, derandomize=True, database=None)

unit = st.floats(min_value=-1.0, max_value=1.0, allow_nan=False)
angle = st.floats(min_value=-20.0, max_value=20.0, allow_nan=False)


@st.composite
def degree_and_order(draw, max_n):
    n = draw(st.integers(min_value=0, max_value=max_n))
    m = draw(st.integers(min_value=-n, max_value=n))
    return n, m


@SETTINGS
@given(n=st.integers(min_value=0, max_value=400), xv=unit)
def test_legendre_bounded(n, xv):
    """``|P_n(x)| <= 1`` on [-1, 1]."""
    assert abs(legendre(n, eval=xv)) <= 1.0 + 1e-13


@SETTINGS
@given(n=st.integers(min_value=0, max_value=400), xv=unit)
def test_legendre_parity(n, xv):
    assert legendre(n, eval=-xv) == pytest.approx(
        (-1) ** n * legendre(n, eval=xv), abs=1e-14
    )


@SETTINGS
@given(nm=degree_and_order(120), xv=unit)
def test_associated_legendre_parity(nm, xv):
    """``P_n^m(-x) = (-1)^(n+m) P_n^m(x)``."""
    n, m = nm
    left = associated_legendre(n, m, eval=-xv)
    right = (-1) ** (n + m) * associated_legendre(n, m, eval=xv)
    assert left == pytest.approx(right, rel=1e-12, abs=1e-300)


@SETTINGS
@given(nm=degree_and_order(120), t=st.floats(min_value=0.05, max_value=math.pi - 0.05))
def test_associated_legendre_polar_matches_cartesian(nm, t):
    """For θ in (0, π), ``P_n^m(cos θ)`` in polar and Cartesian coordinates agree.

    Near the poles sqrt(1 - cos(θ)^2) is ill-conditioned, so they are left out.
    """
    n, m = nm
    polar = associated_legendre(n, m, polar=True, eval=t)
    cart = associated_legendre(n, m, eval=math.cos(t))
    # cos(θ) and sin(θ) are rounded differently in both paths: compare against the
    # size of the fully normalized function, sqrt((n+m)!/(n-m)!).
    scale = math.exp(0.5 * (math.lgamma(n + m + 1) - math.lgamma(n - m + 1)))
    assert polar == pytest.approx(cart, rel=1e-9, abs=1e-12 * scale * (n + 1) ** 2)


@SETTINGS
@given(n=st.integers(min_value=0, max_value=100), t=angle, p=angle)
def test_unsold_theorem(n, t, p):
    """Addition theorem: ``sum_m |Y_n^m(θ, φ)|^2 = (2n+1)/(4π)`` for every angle."""
    total = sum(abs(spherical_harmonic(n, m, th=t, phi=p)) ** 2 for m in range(-n, n + 1))
    assert total == pytest.approx((2 * n + 1) / (4 * math.pi), rel=1e-12)


@SETTINGS
@given(n=st.integers(min_value=0, max_value=60), t=angle, p=angle)
def test_unsold_theorem_vectorized(n, t, p):
    """The same identity evaluated with arrays of angles."""
    ts = t + np.linspace(0, 3, 7)[:, None]
    ps = p + np.linspace(0, 5, 5)[None, :]
    total = sum(
        np.abs(spherical_harmonic(n, m, th=ts, phi=ps)) ** 2 for m in range(-n, n + 1)
    )
    np.testing.assert_allclose(total, (2 * n + 1) / (4 * math.pi), rtol=1e-12)


@SETTINGS
@given(nm=degree_and_order(80), t=angle, p=angle)
def test_spherical_harmonic_conjugate_symmetry(nm, t, p):
    """``Y_n^{-m} = (-1)^m conj(Y_n^m)``."""
    n, m = nm
    left = spherical_harmonic(n, -m, th=t, phi=p)
    right = (-1) ** m * spherical_harmonic(n, m, th=t, phi=p).conjugate()
    assert left == pytest.approx(right, rel=1e-12, abs=1e-15)


@SETTINGS
@given(nm=degree_and_order(60), xv=unit)
def test_associated_legendre_matches_scipy(nm, xv):
    """Independent reference: ``P_n^m = (-1)^m scipy.special.lpmv(m, n, x)``."""
    n, m = nm
    ref = (-1) ** m * float(sp.lpmv(m, n, xv))
    scale = math.exp(0.5 * (math.lgamma(n + abs(m) + 1) - math.lgamma(n - abs(m) + 1)))
    if m < 0:
        scale = 1 / scale
    got = associated_legendre(n, m, eval=xv)
    assert got == pytest.approx(ref, rel=1e-10, abs=1e-12 * scale)


@SETTINGS
@given(
    values=hnp.arrays(
        np.float64,
        hnp.array_shapes(min_dims=0, max_dims=3, min_side=0, max_side=4),
        elements=st.floats(-1, 1),
    ),
    nm=degree_and_order(10),
)
def test_output_shape_matches_input(values, nm):
    n, m = nm
    for got in (
        legendre(n, eval=values),
        legendre(n, polar=True, eval=values),
        associated_legendre(n, m, eval=values),
        associated_legendre(n, m, polar=True, eval=values),
        spherical_harmonic(n, m, th=values, phi=values),
    ):
        if values.ndim == 0:
            assert isinstance(got, (float, complex))
        else:
            assert isinstance(got, np.ndarray)
            assert got.shape == values.shape


@cache
def _lambdified(n, m, polar):
    sym = th if polar else x
    expr = associated_legendre(n, m, polar=polar)
    return sympy.lambdify(sym, expr, "math")


@SETTINGS
@given(n=st.integers(min_value=0, max_value=12), xv=st.floats(-3, 3))
def test_legendre_symbolic_matches_numeric(n, xv):
    sym = float(legendre(n).subs(x, sympy.Float(xv, 30)))
    assert legendre(n, eval=xv) == pytest.approx(sym, rel=1e-12, abs=1e-13)


@SETTINGS
@given(nm=degree_and_order(7), xv=unit)
def test_associated_legendre_symbolic_matches_numeric(nm, xv):
    n, m = nm
    sym = float(sympy.sympify(associated_legendre(n, m)).subs(x, sympy.Float(xv, 30)))
    num = associated_legendre(n, m, eval=xv)
    assert num == pytest.approx(sym, rel=1e-11, abs=1e-12)


@SETTINGS
@given(nm=degree_and_order(7), t=angle)
def test_associated_legendre_polar_symbolic_matches_numeric(nm, t):
    """Holds for every real θ, not only θ in [0, π] (sin θ keeps its sign)."""
    n, m = nm
    sym = _lambdified(n, m, True)(t)
    num = associated_legendre(n, m, polar=True, eval=t)
    assert num == pytest.approx(float(sym), rel=1e-11, abs=1e-12)


@SETTINGS
@given(nm=degree_and_order(5), t=angle, p=angle)
def test_spherical_harmonic_symbolic_matches_numeric(nm, t, p):
    n, m = nm
    expr = spherical_harmonic(n, m)
    sym = complex(expr.subs({th: sympy.Float(t, 30), phi: sympy.Float(p, 30)}))
    num = spherical_harmonic(n, m, th=t, phi=p)
    assert num == pytest.approx(sym, rel=1e-11, abs=1e-12)
