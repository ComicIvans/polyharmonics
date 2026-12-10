"""Tests of polyharmonics.accuracy: the references, the error measures and the tables.

The reference of the module is checked against independent values: sympy's exact
Legendre functions (with the Condon-Shortley phase removed), ``mpmath.legenp``,
``mpmath.legendre`` and ``mpmath.spherharm`` (times ``(-1)^m``) and closed forms.
"""

from __future__ import annotations

import csv
import io
import math

import mpmath
import numpy as np
import pytest
import sympy
from mpmath import mp

from polyharmonics import legendre
from polyharmonics.accuracy import (
    AccuracyRow,
    AccuracyTable,
    accuracy_table,
    default_points,
    reference_values,
    ulp_error,
)


def _sym(expr):
    """A sympy number (exact or not) as an mpf with 80 digits."""
    with mp.workdps(80):
        return mpmath.mpf(sympy.Float(sympy.N(expr, 80), 80)._mpf_)


def _close(value, expected, digits=40):
    """``value`` (mpf/mpc) agrees with ``expected`` to ``digits`` significant digits."""
    with mp.workdps(digits + 20):
        expected = mpmath.mpmathify(expected)
        tol = mpmath.mpf(10) ** (-digits) * max(abs(expected), mpmath.mpf(10) ** -300)
        return abs(value - expected) <= tol


# --------------------------------------------------------------------------------------
# The reference
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("n", [0, 1, 2, 3, 7, 25, 60])
@pytest.mark.parametrize("x", [-1.0, -0.73, 0.0, 0.3, 0.999, 1.0])
def test_reference_legendre_exact(n, x):
    exact = sympy.legendre(n, sympy.Rational(x))  # exact value at the float x
    ref = reference_values("legendre", n, at=x, dps=60)[()]
    assert _close(ref, _sym(exact), 55)


@pytest.mark.parametrize(
    "n, m", [(1, 1), (2, 1), (2, -1), (5, 3), (7, -2), (10, 10), (12, -12), (30, 7)]
)
@pytest.mark.parametrize("x", [-0.9, -0.25, 0.5, 0.875])
def test_reference_associated_legendre_sympy(n, m, x):
    # sympy's assoc_legendre includes the Condon-Shortley phase (-1)^m. Its negative
    # orders are evaluated in floating point, so they are written with the definition
    # P_n^{-a} = (-1)^a (n-a)!/(n+a)! P_n^a.
    a = abs(m)
    exact = (-1) ** a * sympy.assoc_legendre(n, a, sympy.Rational(x))
    if m < 0:
        exact *= (-1) ** a * sympy.factorial(n - a) / sympy.factorial(n + a)
    ref = reference_values(
        "associated_legendre", n, m, at=x, normalization="unnormalized", dps=50
    )[()]
    assert _close(ref, _sym(exact), 45)


@pytest.mark.parametrize("n, m", [(5, 2), (12, -3), (40, 7), (40, -40)])
@pytest.mark.parametrize("x", [0.3, -0.6])
def test_reference_associated_legendre_mpmath(n, m, x):
    with mp.workdps(50):
        expected = (-1) ** m * mpmath.legenp(n, m, mp.mpf(x), type=2)
    ref = reference_values(
        "associated_legendre", n, m, at=x, normalization="unnormalized", dps=50
    )[()]
    assert _close(ref, expected, 40)


def test_reference_negative_order_value():
    ref = reference_values(
        "associated_legendre", 2, -1, at=0.5, normalization="unnormalized"
    )[()]
    # P_2^{-1}(x) = -(1/6) 3x sqrt(1-x^2) without the Condon-Shortley phase.
    with mp.workdps(60):
        expected = -mpmath.sqrt(3) / 8
    assert _close(ref, expected, 45)


def test_reference_normalizations():
    n, m, x = 9, 4, 0.35
    p = (-1) ** m * sympy.assoc_legendre(n, m, sympy.Rational(x))
    r = sympy.factorial(n - m) / sympy.factorial(n + m)
    expected = {
        "unnormalized": p,
        "orthonormal": sympy.sqrt(sympy.Rational(2 * n + 1, 2) * r) * p,
        "4pi": sympy.sqrt(2 * (2 * n + 1) * r) * p,
        "schmidt": sympy.sqrt(2 * r) * p,
    }
    for norm, value in expected.items():
        ref = reference_values("associated_legendre", n, m, at=x, normalization=norm)[()]
        assert _close(ref, _sym(value), 45), norm
    # m = 0: the 4pi and Schmidt factors have no 2.
    p0 = sympy.legendre(n, sympy.Rational(x))
    ref = reference_values("associated_legendre", n, 0, at=x, normalization="4pi")[()]
    assert _close(ref, _sym(sympy.sqrt(2 * n + 1) * p0), 45)
    # The default normalization is orthonormal.
    default = reference_values("associated_legendre", n, m, at=x)[()]
    assert _close(default, _sym(expected["orthonormal"]), 45)


@pytest.mark.parametrize("n, m", [(0, 0), (3, 2), (8, -5), (20, 13), (20, -20)])
def test_reference_spherical_harmonic_mpmath(n, m):
    th, ph = 0.7, 1.9
    with mp.workdps(50):
        expected = (-1) ** m * mpmath.spherharm(n, m, mp.mpf(th), mp.mpf(ph))
    ref = reference_values("spherical_harmonic", n, m, th, ph, dps=50)[()]
    assert _close(ref, expected, 40)


def test_reference_spherical_harmonic_normalizations():
    n, m, th, ph = 6, -3, 1.1, 0.4
    with mp.workdps(50):
        y = (-1) ** m * mpmath.spherharm(n, m, mp.mpf(th), mp.mpf(ph))
        r = mpmath.factorial(n - m) / mpmath.factorial(n + m)
        expected = {
            "4pi": mpmath.sqrt(4 * mpmath.pi) * y,
            "schmidt": mpmath.sqrt(4 * mpmath.pi / (2 * n + 1)) * y,
            "unnormalized": y / mpmath.sqrt((2 * n + 1) / (4 * mpmath.pi) * r),
        }
    for norm, value in expected.items():
        ref = reference_values("spherical_harmonic", n, m, th, ph, normalization=norm)
        assert _close(ref[()], value, 40), norm


def test_reference_polar_and_near_pole():
    th = 0.9
    with mp.workdps(50):
        expected = -mpmath.legenp(5, 3, mpmath.cos(mp.mpf(th)), type=2)
    ref = reference_values(
        "associated_legendre", 5, 3, at=th, polar=True, normalization="unnormalized"
    )[()]
    assert _close(ref, expected, 40)
    # P_3^{-3}(cos θ) = -(1/720) P_3^3 = -15 sin^3 θ / 720 next to the pole.
    for th in (1e-7, 1e-3, math.pi - 1e-6):
        ref = reference_values(
            "associated_legendre", 3, -3, at=th, polar=True, normalization="unnormalized"
        )[()]
        with mp.workdps(60):
            closed = -(mpmath.sin(mp.mpf(th)) ** 3) / 48
        assert _close(ref, closed, 40)


def test_reference_high_degree():
    for x in (0.5, -0.999999995):
        with mp.workdps(60):
            expected = mpmath.legendre(1000, mp.mpf(x))
        ref = reference_values("legendre", 1000, at=x, dps=50)[()]
        assert _close(ref, expected, 45)
    # Orthonormal P_1000^500 at x = 0.3 against mpmath (the hypergeometric series is
    # accurate here, if slow).
    with mp.workdps(60):
        r = mpmath.factorial(500) / mpmath.factorial(1500)
        expected = mpmath.sqrt(mpmath.mpf(2001) / 2 * r) * mpmath.legenp(
            1000, 500, mp.mpf(0.3), type=2
        )
    ref = reference_values("associated_legendre", 1000, 500, at=0.3, dps=50)[()]
    assert _close(ref, expected, 40)


def test_reference_exact_zeros():
    assert reference_values("legendre", 3, at=0.0)[()] == 0
    assert reference_values("legendre", 0, at=0.0)[()] == 1
    for m in (1, -2, 5):
        for x in (-1.0, 1.0):
            assert reference_values("associated_legendre", 5, m, at=x)[()] == 0
    assert reference_values("spherical_harmonic", 1, 1, 0.0, 0.0)[()] == 0
    # |m| > n is 0.
    assert reference_values("associated_legendre", 2, 3, at=0.5)[()] == 0


def test_reference_shapes_and_scale():
    values, sizes = reference_values(
        "spherical_harmonic", 4, 2, [[0.1], [0.5]], [0.0, 1.0, 2.0], scale=True
    )
    assert values.shape == sizes.shape == (2, 3)
    assert all(isinstance(v, mpmath.mpc) for v in values.flat)
    assert all(s >= abs(v) for v, s in zip(values.flat, sizes.flat, strict=True))
    # The local size does not vanish at a zero of the function.
    value, size = reference_values("legendre", 3, at=0.0, scale=True)
    assert value[()] == 0 and size[()] > 0.1


def test_reference_validation():
    with pytest.raises(ValueError, match="function"):
        reference_values("bessel", 2, at=0.5)
    with pytest.raises(ValueError, match="dps"):
        reference_values("legendre", 2, at=0.5, dps=10)
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        reference_values("associated_legendre", 2, 1, at=1.5)
    with pytest.raises(ValueError, match="normalization"):
        reference_values("associated_legendre", 2, 1, at=0.5, normalization="full")
    with pytest.raises(TypeError, match="phi"):
        reference_values("spherical_harmonic", 2, 1, 0.5)


# --------------------------------------------------------------------------------------
# ulp_error
# --------------------------------------------------------------------------------------


def test_ulp_error_basics():
    assert ulp_error(1.0 + 2**-52, 1.0) == 1.0
    assert ulp_error(1.0, 1.0) == 0.0
    # 0.1 is 5.55e-18 below 1/10 and spacing(0.1) = 1.39e-17: 0.4 ulp.
    with mp.workdps(40):
        tenth = mp.mpf(1) / 10
    assert ulp_error(0.1, tenth) == pytest.approx(0.4, abs=1e-3)
    values = ulp_error(np.array([1.0, 2.0 + 2**-51]), np.array([1.0, 2.0]))
    assert isinstance(values, np.ndarray)
    np.testing.assert_array_equal(values, [0.0, 1.0])
    assert math.isnan(ulp_error(math.nan, 1.0))
    assert ulp_error(math.inf, 1.0) == math.inf
    assert ulp_error(1e-17, 0.0, scale=1.0) == pytest.approx(1e-17 / 2**-52)
    assert ulp_error(1j + 2**-52, 1j) == 1.0


# --------------------------------------------------------------------------------------
# accuracy_table
# --------------------------------------------------------------------------------------


def test_table_high_degree_library_accuracy():
    orders = (0, 1, 3, 250, 500, 999, 1000, -7)
    table = accuracy_table(
        "associated_legendre", degrees=(1000,), orders=orders, compare=("polyharmonics",)
    )
    assert [row.m for row in table] == sorted(orders)
    for row in table:
        assert row.normalization == "orthonormal"
        assert row.nonfinite == 0
        assert row.compared + row.underflow == row.points
        # The worst points are next to x = ±1 (forward recurrence of 1000 steps).
        assert row.max_rel_error < 1e-11, row
        assert row.median_ulp_error < 300, row
    by_m = {row.m: row for row in table}
    # sin^1000 θ underflows next to the poles: classified, not counted as errors.
    assert by_m[1000].underflow > 0
    assert by_m[1000].log10_range[0] < -308


def test_table_spherical_harmonics_and_mpmath_candidate():
    th = np.array([0.0, 1e-3, 0.4, 1.3, 2.9])
    table = accuracy_table(
        "spherical_harmonic",
        degrees=(0, 7, 300),
        orders=(0, 3, -7),
        points=(th, 0.8),
        normalization="4pi",
        compare=("polyharmonics", "polyharmonics-mpmath"),
    )
    assert {row.candidate for row in table} == {"polyharmonics", "polyharmonics-mpmath"}
    for row in table:
        assert row.points == 5 and row.nonfinite == 0
        if row.candidate == "polyharmonics-mpmath":
            # Each component is correctly rounded (0.5 ulp); the modulus of the
            # complex error is at most sqrt(2)/2 ulp of the size.
            assert row.max_ulp_error <= 0.72, row
        else:
            assert row.max_rel_error < 1e-12, row
    assert table[0].worst_point is not None and len(table[0].worst_point) == 2


def test_table_overflow_and_underflow_unnormalized():
    table = accuracy_table(
        "associated_legendre",
        degrees=(200,),
        orders=(200, -200),
        points=[0.0, 0.5, -0.3],
        normalization="unnormalized",
        compare=("polyharmonics",),
    )
    big, small = table[1], table[0]
    assert big.m == 200 and small.m == -200
    # (2n-1)!! sin^n θ ~ 1e375 at x = 0 is beyond float64; its inverse below.
    assert big.overflow == 3 and big.nonfinite == 0 and big.compared == 0
    assert math.isnan(big.max_rel_error)
    assert small.underflow == 3 and small.nonfinite == 0
    assert big.log10_range[1] > 308 and small.log10_range[0] < -308


def test_table_metrics_and_custom_candidates():
    def noisy(n, x):
        return legendre(n, at=x) + 1e-17

    def broken(n, x):
        return np.full(np.shape(x), np.nan)

    points = [-0.5, 0.0, 0.5]
    local = accuracy_table(
        "legendre",
        degrees=(3,),
        points=points,
        compare=(("noisy", noisy), ("broken", broken)),
    )
    pointwise = accuracy_table(
        "legendre",
        degrees=(3,),
        points=points,
        metric="pointwise",
        compare=[("noisy", noisy)],
    )
    assert local[0].candidate == "noisy" and local[0].max_rel_error < 1e-15
    assert pointwise[0].max_rel_error == math.inf  # P_3(0) = 0 exactly
    assert pointwise[0].worst_point == 0.0
    assert local[1].nonfinite == 3 and local[1].max_ulp_error == math.inf
    assert pointwise.metric == "pointwise"


def test_table_orders_and_polar():
    table = accuracy_table(
        "associated_legendre",
        degrees=(3,),
        orders="all",
        points=[0.2, 1.0, 2.5],
        polar=True,
        compare=("polyharmonics",),
    )
    assert [row.m for row in table] == [-3, -2, -1, 0, 1, 2, 3]
    assert all(row.max_ulp_error < 16 for row in table)
    table = accuracy_table(
        "associated_legendre",
        degrees=(0, 4),
        orders=lambda n: range(n + 1),
        points=[0.1],
        compare=("polyharmonics",),
    )
    assert [(row.n, row.m) for row in table] == [(0, 0)] + [(4, m) for m in range(5)]
    # Legendre ignores the orders and the normalization.
    table = accuracy_table(
        "P", degrees=(2,), orders=(1, 2), points=[0.3], compare=("polyharmonics",)
    )
    assert [(row.m, row.normalization) for row in table] == [(0, None)]


def test_table_scipy():
    pytest.importorskip("scipy")
    table = accuracy_table("legendre", degrees=(5, 50), compare=("scipy",))
    assert [row.candidate for row in table] == ["scipy", "scipy"]
    assert all(row.max_rel_error < 1e-12 for row in table)
    table = accuracy_table(
        "spherical_harmonic",
        degrees=(4,),
        orders=(-2, 3),
        points=([0.3, 1.2], [0.5, 2.0]),
        normalization="schmidt",
        compare=("scipy", "polyharmonics"),
    )
    assert [row.candidate for row in table] == ["scipy", "polyharmonics"] * 2
    assert all(row.max_rel_error < 1e-13 for row in table)
    default = accuracy_table("legendre", degrees=(2,), points=[0.5])
    assert [row.candidate for row in default] == ["polyharmonics", "scipy"]


def test_table_markdown_and_csv(tmp_path):
    table = accuracy_table(
        "associated_legendre",
        degrees=(2, 3),
        orders=(1,),
        points=[-0.4, 0.6],
        compare=("polyharmonics",),
    )
    assert isinstance(table, AccuracyTable) and isinstance(table, list)
    assert all(isinstance(row, AccuracyRow) for row in table)
    lines = table.to_markdown().splitlines()
    assert lines[0] == (
        "| candidate | n | m | compared | max rel | median rel | max ulp | median ulp "
        "| underflow | max log10 err | overflow | nonfinite |"
    )
    assert lines[1] == "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"
    assert len(lines) == 2 + len(table)
    assert lines[2].startswith("| polyharmonics | 2 | 1 | 2 | ")
    assert lines[2].endswith(" | 0 | - | 0 | 0 |")
    empty = AccuracyTable(
        [table[0].__class__(**{**table[0].__dict__, "max_rel_error": math.nan})]
    )
    assert "| - |" in empty.to_markdown()

    path = tmp_path / "accuracy.csv"
    text = table.to_csv(path)
    assert path.read_text(encoding="utf-8") == text
    rows = list(csv.DictReader(io.StringIO(text)))
    assert len(rows) == 2
    assert rows[0]["function"] == "associated_legendre" and rows[0]["n"] == "2"
    assert float(rows[1]["max_ulp_error"]) == table[1].max_ulp_error
    assert ";" in rows[0]["log10_range"]
    assert "rows=2" in repr(table)


def test_default_points():
    x = default_points("legendre")
    assert x.ndim == 1 and np.all(np.abs(x) <= 1) and {-1.0, 0.0, 1.0} <= set(x)
    theta = default_points("associated_legendre", polar=True)
    assert theta.min() == 0.0 and theta.max() == np.pi
    th, ph = default_points("spherical_harmonic")
    assert th.shape == ph.shape and set(ph.flat) == {0.3, 2.0}


def test_table_validation():
    with pytest.raises(ValueError, match="function"):
        accuracy_table("zernike")
    with pytest.raises(ValueError, match="metric"):
        accuracy_table("legendre", metric="relative", compare=("polyharmonics",))
    with pytest.raises(ValueError, match="candidate"):
        accuracy_table("legendre", compare=("boost",))
    with pytest.raises(ValueError, match=r"\[-1, 1\]"):
        accuracy_table("legendre", points=[2.0], compare=("polyharmonics",))
    with pytest.raises(ValueError, match="pair"):
        accuracy_table(
            "spherical_harmonic", points=[0.1, 0.2, 0.3], compare=("polyharmonics",)
        )
    with pytest.raises(ValueError, match="degrees"):
        accuracy_table("legendre", degrees=(-1,), compare=("polyharmonics",))
    with pytest.raises(ValueError, match="orders"):
        accuracy_table("associated_legendre", orders="most", compare=("polyharmonics",))
    with pytest.raises(TypeError, match="polar"):
        accuracy_table("legendre", polar=1, compare=("polyharmonics",))
    with pytest.raises(ValueError, match="finite"):
        accuracy_table("legendre", points=[np.nan], polar=True, compare=("polyharmonics",))


# --------------------------------------------------------------------------------------
# Regression tests of the review
# --------------------------------------------------------------------------------------


def test_non_integer_degrees_and_orders_are_rejected():
    with pytest.raises(TypeError, match="n must be an integer"):
        reference_values("legendre", 2.5, at=0.3)
    with pytest.raises(TypeError, match="m must be an integer"):
        reference_values("associated_legendre", 3, 1.5, at=0.3)
    with pytest.raises(TypeError, match="degrees"):
        accuracy_table("legendre", degrees=(2.7,), points=[0.3], compare=("polyharmonics",))
    with pytest.raises(TypeError, match="orders"):
        accuracy_table(
            "associated_legendre",
            degrees=(2,),
            orders=(1.9,),
            points=[0.3],
            compare=("polyharmonics",),
        )
    # numpy integers are integers.
    table = accuracy_table(
        "associated_legendre",
        degrees=(np.int64(2),),
        orders=(np.int32(1),),
        points=[0.3],
        compare=("polyharmonics",),
    )
    assert [(row.n, row.m) for row in table] == [(2, 1)]


def test_reference_points_are_validated():
    with pytest.raises(TypeError, match="at="):
        reference_values("legendre", 2)
    with pytest.raises(ValueError, match="finite"):
        reference_values("legendre", 2, at=[0.1, math.nan])
    with pytest.raises(ValueError, match="finite"):
        reference_values("associated_legendre", 2, 1, at=math.inf, polar=True)
    with pytest.raises(ValueError, match="finite"):
        reference_values("spherical_harmonic", 2, 1, 0.3, math.nan)
    with pytest.raises(TypeError, match="at"):
        reference_values("legendre", 2, at=True)
    with pytest.raises(TypeError, match="at"):
        reference_values("legendre", 2, at=0.5 + 1j)


def test_subnormal_result_with_the_wrong_sign_is_an_error():
    # P̄_1000^1000(x) ~ 7.5e-309 and 3.0e-309 (subnormal) at these points.
    from polyharmonics import associated_legendre

    x = np.array([0.87105263, 0.87130326])
    with mp.workdps(30):
        # Closed form P_n^n(x) = (2n-1)!! (1 - x^2)^(n/2) (no Condon-Shortley phase).
        expected = [
            mpmath.sqrt(mpmath.mpf(2001) / 2 / mpmath.factorial(2000))
            * mpmath.fac2(1999)
            * (1 - mpmath.mpf(float(v)) ** 2) ** 500
            for v in x
        ]
    assert all(1e-310 < e < 2.2e-308 for e in expected)
    refs = reference_values("associated_legendre", 1000, 1000, at=x, dps=25)
    assert all(_close(r, e, 20) for r, e in zip(refs, expected, strict=True))

    def flipped(n, m, at):
        return -associated_legendre(n, m, at=at, normalization="orthonormal")

    table = accuracy_table(
        "associated_legendre",
        degrees=(1000,),
        orders=(1000,),
        points=x,
        compare=("polyharmonics", ("flipped", flipped)),
    )
    good, bad = table
    assert good.underflow == 2 and good.compared == 0
    assert good.max_log10_error < 1e-3
    assert bad.underflow == 0 and bad.compared == 2
    assert bad.max_rel_error == pytest.approx(2.0)
    assert bad.max_ulp_error > 1e15
    row = table.to_markdown().splitlines()[2]
    assert row.startswith("| polyharmonics | 1000 | 1000 | 0 | - |")
    assert " | 2 | 0 | 0 | 0 |" in row  # underflow, max log10 err, overflow, nonfinite


def test_harmonic_point_forms_and_polar():
    def table_for(points, polar=False):
        return accuracy_table(
            "spherical_harmonic",
            degrees=(2,),
            orders=(1,),
            points=points,
            polar=polar,
            compare=("polyharmonics",),
        )

    assert table_for((0.3, 1.2))[0].points == 1
    assert table_for(([0.3, 1.2], 0.5))[0].points == 2
    assert table_for([[0.3, 1.2], [0.5, 0.7]])[0].points == 2
    pair = table_for(np.array([[0.1, 0.2], [0.3, 0.4]]))
    assert pair[0].points == 2 and pair[0].worst_point in {(0.1, 0.3), (0.2, 0.4)}
    for ambiguous in ([0.3, 1.2], np.array([0.3, 1.2]), [0.1, 0.2, 0.3], (1, 2, 3)):
        with pytest.raises(ValueError, match="pair"):
            table_for(ambiguous)
    # The harmonics always take angles, whatever polar says.
    assert table_for((0.3, 1.2)).polar is True
    assert table_for((0.3, 1.2), polar=True).polar is True


def test_scipy_angles_outside_the_range_warn():
    pytest.importorskip("scipy")
    with pytest.warns(UserWarning, match=r"outside \[0, π\]"):
        accuracy_table(
            "associated_legendre",
            degrees=(4,),
            orders=(1,),
            points=[-0.5, 4.0],
            polar=True,
            compare=("scipy",),
        )
    with pytest.warns(UserWarning, match="sin"):
        accuracy_table(
            "spherical_harmonic",
            degrees=(3,),
            orders=(1,),
            points=([-0.5, 1.0], 0.3),
            compare=("scipy",),
        )
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        accuracy_table(
            "associated_legendre",
            degrees=(4,),
            orders=(1,),
            points=[-0.5, 4.0],
            polar=True,
            compare=("polyharmonics",),
        )


def test_no_process_wide_coefficient_caches():
    from polyharmonics import accuracy

    for name in ("_rodrigues_coefficients", "_fixed_coefficients", "_start_bits"):
        assert not hasattr(getattr(accuracy, name), "cache_info"), name


def test_overloads():
    import typing

    assert len(typing.get_overloads(ulp_error)) >= 2
    assert len(typing.get_overloads(reference_values)) >= 2
