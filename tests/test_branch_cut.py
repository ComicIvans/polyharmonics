"""Associated Legendre functions of type 3 (Hobson), ``branch_cut=3`` (feature B6).

References: ``scipy.special.assoc_legendre_p(..., branch_cut=3)`` and
``mpmath.legenp(..., type=3)``, which both equal the functions of this package without
``csphase`` (no phase correction for type 3), the Ferrers functions (type 2) through
``P(x + i0) [type 3] = i^m P(x) [type 2]``, and exact sympy values.
"""

from __future__ import annotations

import math
import warnings

import mpmath
import numpy as np
import pytest
import scipy.special as sp
import sympy
from mpmath import mp
from sympy import Rational, sqrt

from polyharmonics import PrecisionWarning, associated_legendre
from polyharmonics.symbols import x

NORMS = ["unnormalized", "orthonormal", "4pi", "schmidt"]
POINTS = np.array(
    [
        2.5,
        1.0001,
        7.0,
        -1.3,
        -4.0,
        0.5 + 0.2j,
        -0.5 - 1j,
        3j,
        -2 + 0.5j,
        1 - 1e-3j,
        0.3,
        -0.8,
    ]
)


def hobson(n, m, z, **kwargs):
    return associated_legendre(n, m, at=z, branch_cut=3, **kwargs)


@pytest.mark.parametrize("n", [0, 1, 2, 5, 12, 20])
def test_against_scipy(n):
    z = POINTS.astype(complex)
    for m in range(-n - 1, n + 2):
        for norm in (False, True):
            normalization = "orthonormal" if norm else "unnormalized"
            ref = sp.assoc_legendre_p(n, m, z, branch_cut=3, norm=norm)
            values = hobson(n, m, POINTS, normalization=normalization)
            assert values.dtype == np.complex128
            scale = np.maximum(np.abs(ref), 1e-300)
            assert np.all(np.abs(values - ref) / scale < 1e-11), (n, m, norm)


@pytest.mark.parametrize(
    "n, m, z",
    [
        (3, 1, "2.5"),
        (4, 3, "-2.5"),
        (30, 5, "-0.3"),
        (30, -5, "0.3"),
        (60, 17, ("0.4", "1.7")),
        (60, -17, ("-1.2", "-0.1")),
        (45, 0, ("1.1", "0")),
        (100, 40, "1.05"),
    ],
)
def test_against_mpmath_legenp(n, m, z):
    with mp.workdps(40):
        zm = mpmath.mpc(*z) if isinstance(z, tuple) else mpmath.mpf(z)
        ref = mpmath.legenp(n, m, zm, type=3)
    point = complex(*map(float, z)) if isinstance(z, tuple) else float(z)
    value = hobson(n, m, point)
    assert isinstance(value, complex)
    with mp.workdps(40):
        zf = mpmath.mpmathify(point)
        ref_f = mpmath.legenp(n, m, zf, type=3)  # at the same binary point
        assert abs(value - ref_f) / abs(ref_f) < 1e-12
    # The mpmath backend reaches the full precision.
    value = hobson(n, m, zm, backend="mpmath", dps=30)
    assert isinstance(value, mpmath.mpc)
    with mp.workdps(40):
        assert abs(value - ref) / abs(ref) < 1e-28


def test_relation_with_type_2_on_the_cut():
    """``P(x + i0) [type 3] = i^m P(x) [type 2]`` for every m, in every convention."""
    xs = np.linspace(-0.97, 0.97, 9)
    for n in (0, 3, 8, 15):
        for m in range(-n, n + 1):
            for normalization in NORMS:
                for csphase in (False, True):
                    kw = dict(normalization=normalization, csphase=csphase)
                    t2 = associated_legendre(n, m, at=xs, **kw)
                    t3 = hobson(n, m, xs, **kw)
                    np.testing.assert_allclose(t3, 1j**m * t2, rtol=1e-12, atol=1e-14)
                    # The lower side x - i0 gives (-i)^m instead.
                    lower = hobson(n, m, np.conj(xs.astype(complex)), **kw)
                    np.testing.assert_allclose(
                        lower, (-1j) ** m * t2, rtol=1e-12, atol=1e-14
                    )


def test_negative_orders_and_csphase():
    z = np.array([1.7, -3.0 + 1j, 0.2 + 0.1j])
    for n in (4, 9):
        for m in range(1, n + 1):
            ratio = math.factorial(n - m) / math.factorial(n + m)
            np.testing.assert_allclose(
                hobson(n, -m, z), ratio * hobson(n, m, z), rtol=1e-13
            )
            for normalization in ("orthonormal", "4pi", "schmidt"):
                np.testing.assert_allclose(
                    hobson(n, -m, z, normalization=normalization),
                    hobson(n, m, z, normalization=normalization),
                    rtol=1e-13,
                )
            np.testing.assert_allclose(
                hobson(n, m, z, csphase=True), (-1) ** m * hobson(n, m, z), rtol=1e-15
            )
    np.testing.assert_array_equal(hobson(3, 4, z), np.zeros(3, dtype=complex))


def test_symbolic_expressions():
    assert associated_legendre(2, 1, branch_cut=3) == 3 * x * sqrt(x - 1) * sqrt(x + 1)
    assert associated_legendre(2, 2, branch_cut=3) == 3 * x**2 - 3
    assert associated_legendre(3, 0, branch_cut=3) == associated_legendre(3, 0)
    assert associated_legendre(2, -2, branch_cut=3) == (x**2 - 1) / 8
    assert associated_legendre(2, 3, branch_cut=3) == 0
    expr = associated_legendre(1, 1, branch_cut=3, csphase=True, normalization="4pi")
    assert expr == -sqrt(3) * sqrt(x - 1) * sqrt(x + 1)  # sqrt(2 * 3 * 1/2)


@pytest.mark.parametrize("normalization", NORMS)
def test_symbolic_matches_numeric_everywhere(normalization):
    """Also for Re z < 0, where sqrt(x**2 - 1) would have the opposite sign."""
    zs = [2.5, -2.5, 0.5 + 0.2j, -0.5 - 1j, -2 + 0.5j, 0.3, -0.6]
    for n, m in [(3, 1), (4, -3), (5, 2), (6, 5), (7, -6), (12, 9)]:
        expr = associated_legendre(n, m, branch_cut=3, normalization=normalization)
        for z in zs:
            exact = complex(sympy.N(expr.subs(x, sympy.nsimplify(z)), 30))
            value = hobson(n, m, z, normalization=normalization)
            assert abs(value - exact) <= 1e-12 * abs(exact), (n, m, z)


def test_sympy_backend_is_exact():
    value = associated_legendre(2, 1, at=Rational(5, 2), branch_cut=3, backend="sympy")
    assert value == 15 * sqrt(21) / 4
    value = associated_legendre(3, 2, at=2 + sympy.I, branch_cut=3, backend="sympy")
    ref = complex(sp.assoc_legendre_p(3, 2, 2 + 1j, branch_cut=3).item())
    assert abs(complex(sympy.N(value)) - ref) < 1e-12 * abs(ref)
    value = associated_legendre(3, 1, at="3/10", branch_cut=3, backend="sympy")
    assert (
        sympy.simplify(
            value - sympy.I * associated_legendre(3, 1, at="3/10", backend="sympy")
        )
        == 0
    )


def test_extended_exponent_range():
    # Large seeds (2m-1)!! w^m and large degrees: no intermediate overflow.
    for n, m, z, normalization in [
        (150, 150, 1.2, "orthonormal"),
        (700, 0, 1.5, "unnormalized"),
        (400, 120, 1.0 + 0.5j, "schmidt"),
        (3, 2, 1e100, "unnormalized"),
    ]:
        value = hobson(n, m, z, normalization=normalization)
        ref = hobson(
            n, m, complex(z), normalization=normalization, backend="mpmath", dps=30
        )
        assert np.isfinite(value)
        with mp.workdps(30):
            assert abs(value - ref) / abs(ref) < 1e-11
    # True values beyond the float range overflow to inf.
    assert np.isinf(hobson(1000, 2, 2.5).real)


def test_types_and_validation():
    assert isinstance(hobson(2, 1, 2), complex)
    assert isinstance(hobson(2, 1, sympy.Rational(5, 2)), complex)
    assert hobson(2, 1, [[2.0], [3.0]]).shape == (2, 1)
    with pytest.raises(TypeError):
        associated_legendre(2, 1, at=2 + 1j)  # complex needs branch_cut=3
    with pytest.raises(ValueError):
        associated_legendre(2, 1, at=2.0)  # |x| > 1 needs branch_cut=3
    for bad in (1, 4, np.int64(5)):
        with pytest.raises(ValueError):
            associated_legendre(2, 1, at=2.0, branch_cut=bad)
    # Not an integer: TypeError, as for diff_n.
    for bad in (True, np.True_, "3", 2.5, 3.0, None):
        with pytest.raises(TypeError):
            associated_legendre(2, 1, at=2.0, branch_cut=bad)
    assert associated_legendre(2, 1, at=2.0, branch_cut=np.int64(3)) == associated_legendre(
        2, 1, at=2.0, branch_cut=3
    )
    with pytest.raises(ValueError):
        associated_legendre(2, 1, polar=True, at=0.5, branch_cut=3)
    with pytest.raises(ValueError):
        associated_legendre(2, 1, at=2.0, branch_cut=3, diff_n=1)
    with pytest.raises(ValueError):
        associated_legendre(2, 1, branch_cut=3, diff_n=1)
    with pytest.raises(TypeError):
        associated_legendre(2, 1, at="2", branch_cut=3)
    with pytest.raises(TypeError):
        associated_legendre(2, 1, at=[2.0, "x"], branch_cut=3)


def test_verify_type_3():
    with warnings.catch_warnings():
        warnings.simplefilter("error", PrecisionWarning)
        hobson(300, 5, np.array([2.5, 0.3 + 1j, -1.5, 0.2]), verify=1e-10)
    with pytest.warns(PrecisionWarning):
        hobson(300, 5, 0.3 + 1j, verify=1e-19)


def test_non_finite_and_huge_points():
    # Non-finite points give NaN without warnings; huge |z| overflows to inf, not NaN.
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for m in (0, 2, -1, 3):
            n = 40 if m == 3 else 3
            values = associated_legendre(
                n, m, at=[np.inf, complex(np.inf, 1.0), np.nan], branch_cut=3
            )
            assert np.all(np.isnan(values))
            huge = associated_legendre(n, m, at=1e300 + 1e300j, branch_cut=3)
            assert not np.isnan(huge.real) and not np.isnan(huge.imag)
            assert np.isinf(abs(huge))
        # The rescaling does not change finite results with large |z|.
        z = 1e150 + 2e150j
        assert associated_legendre(1, 0, at=z, branch_cut=3) == pytest.approx(z, rel=1e-15)
        got = associated_legendre(2, 1, at=z, branch_cut=3, normalization="orthonormal")
        with mp.workdps(30):
            ref = mpmath.legenp(2, 1, mpmath.mpc(z), type=3) * mpmath.sqrt(
                mpmath.mpf(5) / 2 / 6
            )
        assert abs(got - complex(ref)) <= 1e-14 * abs(complex(ref))
