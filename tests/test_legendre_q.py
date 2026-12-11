"""Tests of the Legendre functions of the second kind (``legendre_second_kind`` module).

The references are independent of the implementation: mpmath's ``legenq`` (hypergeometric
series), scipy's ``lqn``/``lqmn``, closed forms (Christoffel's formula for ``W_{n-1}``),
the Legendre differential equation, the Wronskian with ``P_n^m``, recurrences that the
implementation does not use and the known behaviour at ``x = ±1`` and at infinity.
"""

from __future__ import annotations

import math

import mpmath
import numpy as np
import pytest
from sympy import (
    Integer,
    Rational,
    cancel,
    diff,
    expand,
    harmonic,
    log,
    simplify,
)
from sympy import legendre as sympy_legendre

import polyharmonics.legendre_second_kind as legendre_q_module
from polyharmonics import associated_legendre, legendre
from polyharmonics.legendre_second_kind import (
    associated_legendre_q,
    check_wronskian,
    legendre_q,
)
from polyharmonics.symbols import th, x

# Working precision of the mpmath references (set locally, not globally, so that the
# rest of the test session keeps mpmath's default precision).
DPS = 20


def mp_q2(n, m, xv):
    """Ferrers ``Q_n^m`` of this package (no Condon-Shortley phase), from mpmath."""
    with mpmath.workdps(DPS):
        return (-1) ** m * complex(mpmath.legenq(n, m, mpmath.mpf(xv), type=2)).real


def mp_q3(n, m, z):
    """Hobson ``Q_n^m``, from mpmath (no phase correction needed)."""
    with mpmath.workdps(DPS):
        return complex(mpmath.legenq(n, m, mpmath.mpc(z), type=3))


# ---------------------------------------------------------------------------------------
# Symbolic expressions.


def christoffel_w(n):
    """``W_{n-1} = Σ_k (2n-4k-1)/((2k+1)(n-k)) P_{n-2k-1}`` (Christoffel)."""
    return sum(
        (
            Rational(2 * n - 4 * k - 1, (2 * k + 1) * (n - k))
            * sympy_legendre(n - 2 * k - 1, x)
            for k in range((n - 1) // 2 + 1)
        ),
        Integer(0),
    )


def test_low_degrees_symbolic():
    q0 = log((1 + x) / (1 - x)) / 2
    assert legendre_q(0) == q0
    assert expand(legendre_q(1) - (x * q0 - 1)) == 0
    assert expand(legendre_q(2) - (sympy_legendre(2, x) * q0 - 3 * x / 2)) == 0


@pytest.mark.parametrize("n", [1, 2, 3, 6, 9])
def test_closed_form_matches_christoffel(n):
    """``Q_n = P_n Q_0 - W_{n-1}`` with two independent formulas for ``W_{n-1}``."""
    q0 = log((1 + x) / (1 - x)) / 2
    w = expand(sympy_legendre(n, x) * q0 - legendre_q(n))
    assert expand(w - christoffel_w(n)) == 0
    sum_form = sum(
        (sympy_legendre(k - 1, x) * sympy_legendre(n - k, x) / k for k in range(1, n + 1)),
        Integer(0),
    )
    assert expand(w - sum_form) == 0


def ode_residual(expr, n, m, variable=x):
    """Residual of the associated Legendre equation for ``expr(x)``."""
    return (
        (1 - variable**2) * diff(expr, variable, 2)
        - 2 * variable * diff(expr, variable)
        + (n * (n + 1) - Integer(m) ** 2 / (1 - variable**2)) * expr
    )


@pytest.mark.parametrize("n, m", [(0, 0), (2, 0), (3, 1), (2, 2), (1, 3), (4, -2)])
@pytest.mark.parametrize("branch_cut, point", [(2, Rational(1, 3)), (3, Integer(3))])
def test_symbolic_solves_legendre_equation(n, m, branch_cut, point):
    expr = associated_legendre_q(n, m, branch_cut=branch_cut)
    residual = ode_residual(expr, n, m).subs(x, point).evalf(40)
    assert abs(complex(residual)) < 1e-30


@pytest.mark.parametrize("n, m", [(0, 0), (1, 1), (3, 2), (2, 1)])
def test_symbolic_wronskian_type2(n, m):
    """``P Q' - P' Q = (n+m)!/(n-m)!/(1 - x^2)`` exactly (the logarithms cancel)."""
    p = associated_legendre(n, m)
    q = associated_legendre_q(n, m)
    wronskian = expand(p * diff(q, x) - diff(p, x) * q)
    target = Integer(math.factorial(n + m) // math.factorial(n - m)) / (1 - x**2)
    assert simplify(cancel(wronskian - target)) == 0


@pytest.mark.parametrize("n, m", [(0, 0), (2, 0), (2, 1), (1, 3), (3, -2), (4, 4)])
@pytest.mark.parametrize("xv", [0.3, -0.8])
def test_symbolic_matches_numeric_type2(n, m, xv):
    expr = associated_legendre_q(n, m)
    assert float(expr.subs(x, xv).evalf(30)) == pytest.approx(
        associated_legendre_q(n, m, at=xv), rel=1e-12
    )
    polar_expr = associated_legendre_q(n, m, polar=True)
    theta = math.acos(xv)
    assert float(polar_expr.subs(th, theta).evalf(30)) == pytest.approx(
        associated_legendre_q(n, m, at=xv), rel=1e-12
    )


@pytest.mark.parametrize("n, m", [(0, 0), (2, 0), (2, 1), (1, 3), (3, -2), (3, 3)])
@pytest.mark.parametrize(
    "point", [Integer(3), Rational(-5, 2), Rational(1, 2), Rational(-1, 3)]
)
def test_symbolic_matches_numeric_type3(n, m, point):
    """Also on the cut, where both must give the value at ``x + i0``."""
    expr = associated_legendre_q(n, m, branch_cut=3)
    exact = complex(expr.subs(x, point).evalf(30))
    numeric = associated_legendre_q(n, m, at=float(point), branch_cut=3)
    assert abs(exact - numeric) <= 1e-12 * abs(exact)


def test_symbolic_forms():
    assert str(associated_legendre_q(0, 1, polar=True)) == "1/sin(θ)"
    assert associated_legendre_q(2, 3) == 8 / (1 - x**2) ** Rational(3, 2)
    # Q_n^m != 0 for m > n, unlike P_n^m.
    assert associated_legendre_q(0, 2) != 0
    assert (
        expand(associated_legendre_q(2, 1, csphase=True) + associated_legendre_q(2, 1)) == 0
    )


# ---------------------------------------------------------------------------------------
# Numeric values against mpmath and scipy.


@pytest.mark.parametrize("n", [0, 1, 4, 25])
@pytest.mark.parametrize("m", [0, 1, 3, 6, -1])
def test_type2_against_mpmath(n, m):
    if m < -n:
        pytest.skip("undefined")
    points = [0.3, -0.77, 0.999, -0.9999999]
    values = associated_legendre_q(n, m, at=points)
    for xv, value in zip(points, values, strict=True):
        ref = mp_q2(n, m, xv)
        scale = abs(ref)
        if abs(m) <= n:
            # |P_n^m(-x)| = |P_n^m(x)|: mpmath is far slower (and less accurate) near
            # x = -1 than near x = 1, so the scale is taken at |x|.
            with mpmath.workdps(DPS):
                scale += abs(float(mpmath.legenp(n, m, abs(xv), type=2)))
        assert abs(value - ref) <= 1e-13 * scale


@pytest.mark.parametrize("n", [0, 1, 3, 20])
@pytest.mark.parametrize("m", [0, 1, 4, -1])
def test_type3_against_mpmath(n, m):
    if m < -n:
        pytest.skip("undefined")
    points = [2.0, 1.001, -3.0, 2 + 1j, -1.2 - 0.5j, 0.2 + 0.01j, 5j, 0.5, -0.3]
    values = associated_legendre_q(n, m, at=points, branch_cut=3)
    assert values.dtype == complex
    for z, value in zip(points, values, strict=True):
        ref = mp_q3(n, m, z)
        assert abs(value - ref) <= 1e-13 * abs(ref)


def test_against_scipy():
    special = pytest.importorskip("scipy.special")
    if not hasattr(special, "lqmn") or not hasattr(special, "lqn"):
        pytest.skip("scipy.special.lqn/lqmn not available")
    q, dq = special.lqn(8, 0.37)
    assert np.allclose([legendre_q(k, at=0.37) for k in range(9)], q, rtol=1e-13)
    # lqmn includes the Condon-Shortley phase for type 2: Q_1^1(0.5) changes sign.
    qm, _ = special.lqmn(5, 6, 0.37)
    for n in range(7):
        for m in range(6):
            ref = (-1) ** m * qm[m, n]
            assert associated_legendre_q(n, m, at=0.37) == pytest.approx(ref, rel=1e-12)
            assert associated_legendre_q(n, m, at=0.37, csphase=True) == pytest.approx(
                qm[m, n], rel=1e-12
            )
    assert associated_legendre_q(1, 1, at=0.5) == pytest.approx(
        -special.lqmn(1, 1, 0.5)[0][1, 1], rel=1e-14
    )
    # Type 3 (|z| > 1 and complex): no phase.
    for z in (2.5, 1.5 + 0.7j):
        qm, _ = special.lqmn(4, 5, z)
        for n in range(6):
            for m in range(5):
                value = associated_legendre_q(n, m, at=z, branch_cut=3)
                assert abs(value - qm[m, n]) <= 1e-13 * abs(qm[m, n])


# ---------------------------------------------------------------------------------------
# Identities.


def central_difference(f, z, h=1e-5):
    return (f(z + h) - f(z - h)) / (2 * h)


@pytest.mark.parametrize("n, m", [(0, 0), (2, 0), (2, 1), (5, 3), (7, 7)])
def test_numeric_wronskian(n, m):
    """Type 2: ``(n+m)!/(n-m)!/(1-x^2)``; type 3: ``(-1)^m`` times the same in z."""
    ratio = math.factorial(n + m) / math.factorial(n - m)
    for xv in (0.2, -0.6):
        p = associated_legendre(n, m, at=xv)
        dp = central_difference(lambda t: associated_legendre(n, m, at=t), xv)
        q = associated_legendre_q(n, m, at=xv)
        dq = central_difference(lambda t: associated_legendre_q(n, m, at=t), xv)
        assert (p * dq - dp * q) * (1 - xv**2) == pytest.approx(ratio, rel=1e-8)
    for z in (2.0, 1.5 + 0.5j):
        p = associated_legendre(n, m, at=z, branch_cut=3)
        dp = central_difference(lambda t: associated_legendre(n, m, at=t, branch_cut=3), z)
        q = associated_legendre_q(n, m, at=z, branch_cut=3)
        dq = central_difference(
            lambda t: associated_legendre_q(n, m, at=t, branch_cut=3), z
        )
        wronskian = (p * dq - dp * q) * (1 - z**2)
        assert abs(wronskian - (-1) ** m * ratio) <= 1e-8 * ratio


@pytest.mark.parametrize("m", [0, 1, 2, 5])
def test_degree_recurrence(m):
    """``(n-m+1) Q_{n+1}^m = (2n+1) x Q_n^m - (n+m) Q_{n-1}^m`` (the implementation
    recurs in m at fixed n), on the cut, near it and where Q is minimal."""
    points2 = np.array([0.1, -0.5, 0.95])
    points3 = np.array([0.4 + 0j, 1.0005, 1.3 + 0.2j, 4.0, -7.0 + 2j])
    for n in (6, 30):
        for branch_cut, xv in ((2, points2), (3, points3)):
            q = [
                associated_legendre_q(k, m, at=xv, branch_cut=branch_cut)
                for k in (n - 1, n, n + 1)
            ]
            lhs = (n - m + 1) * q[2]
            rhs = (2 * n + 1) * xv * q[1] - (n + m) * q[0]
            scale = (2 * n + 1) * np.abs(xv * q[1]) + (n + m) * np.abs(q[0])
            assert np.all(np.abs(lhs - rhs) <= 1e-12 * scale)


@pytest.mark.parametrize("n, m", [(3, 1), (4, 2), (6, 0)])
def test_negative_orders(n, m):
    factor = math.factorial(n - m) / math.factorial(n + m)
    xv, z = 0.35, 1.7 - 0.4j
    assert associated_legendre_q(n, -m, at=xv) == pytest.approx(
        (-1) ** m * factor * associated_legendre_q(n, m, at=xv), rel=1e-13
    )
    q3 = associated_legendre_q(n, -m, at=z, branch_cut=3)
    assert abs(
        q3 - factor * associated_legendre_q(n, m, at=z, branch_cut=3)
    ) <= 1e-13 * abs(q3)
    assert q3 == pytest.approx(mp_q3(n, -m, z), rel=1e-12)


@pytest.mark.parametrize("n, m", [(0, 0), (3, 0), (2, 1), (4, 3), (1, 2), (5, -2)])
def test_parity_type2(n, m):
    xv = np.array([0.15, 0.6, 0.93])
    assert np.allclose(
        associated_legendre_q(n, m, at=-xv),
        (-1) ** (n + m + 1) * associated_legendre_q(n, m, at=xv),
        rtol=1e-13,
        atol=0,
    )


@pytest.mark.parametrize("n, m", [(0, 0), (2, 0), (3, 1), (2, 2), (1, 3), (4, -3)])
def test_cut_relation(n, m):
    """``Q_n^m(x + i0) [type 3] = i^m (Q_n^m(x) - iπ/2 P_n^m(x)) [type 2]``."""
    xv = np.array([-0.7, 0.0, 0.45])
    upper = associated_legendre_q(n, m, at=xv, branch_cut=3)
    expected = 1j**m * (
        associated_legendre_q(n, m, at=xv) - 0.5j * np.pi * associated_legendre(n, m, at=xv)
    )
    assert np.allclose(upper, expected, rtol=1e-13, atol=1e-15)
    if m == 0:
        lower = legendre_q(n, at=np.array([complex(v, -0.0) for v in xv]), branch_cut=3)
        assert np.allclose(lower, np.conj(upper), rtol=1e-13, atol=1e-15)


# ---------------------------------------------------------------------------------------
# Singularities, decay at infinity and numerical regimes.


@pytest.mark.parametrize("n", [0, 1, 2, 5])
def test_logarithmic_singularity(n):
    """``Q_n(x) - P_n(x) atanh(x) = -W_{n-1}(x)``, which tends to ``-H_n`` as
    ``x -> 1`` and to ``(-1)^n H_n`` as ``x -> -1`` (the logarithms cancel)."""
    w = christoffel_w(n)
    for xv in (1 - 1e-12, 1 - 1e-6, -1 + 1e-12, -1 + 1e-6, 0.99):
        value = legendre_q(n, at=xv) - legendre(n, at=xv) * math.atanh(xv)
        assert value == pytest.approx(-float(w.subs(x, xv)), abs=1e-9 * (n + 1) ** 2)
    h = float(harmonic(n))
    assert legendre_q(n, at=1 - 1e-12) - legendre(n, at=1 - 1e-12) * math.atanh(
        1 - 1e-12
    ) == pytest.approx(-h, abs=1e-8 * (n + 1) ** 2)
    assert legendre_q(n, at=-1 + 1e-12) - legendre(n, at=-1 + 1e-12) * math.atanh(
        -1 + 1e-12
    ) == pytest.approx((-1) ** n * h, abs=1e-8 * (n + 1) ** 2)


@pytest.mark.parametrize("n", [0, 1, 2, 3])
@pytest.mark.parametrize("m", [0, 1, 2, 3, -1])
def test_pole_values(n, m):
    """At ``x = ±1``: infinities with the sign of the nearby values (from mpmath)."""
    if m < -n:
        pytest.skip("undefined")
    values = associated_legendre_q(n, m, at=[1.0, -1.0])
    for value, near in zip(values, (1 - 1e-9, -1 + 1e-9), strict=True):
        assert np.isinf(value)
        assert np.sign(value) == np.sign(mp_q2(n, m, near))
    assert np.isinf(associated_legendre_q(n, m, polar=True, at=0.0))
    values3 = associated_legendre_q(n, m, at=[1.0, -1.0], branch_cut=3)
    for value, near in zip(values3, (1 + 1e-9, -1 - 1e-9), strict=True):
        assert np.isinf(value.real) and value.imag == 0
        assert np.sign(value.real) == np.sign(mp_q3(n, m, near).real)


@pytest.mark.parametrize(
    "n, z", [(40, 10.0), (50, 10.0), (100, 1.001), (200, 3.0), (30, 1e8), (60, 0.5 + 3j)]
)
def test_minimal_decay(n, z):
    """Off the cut ``Q_n`` is minimal; values down to 1e-258 must be accurate."""
    value = legendre_q(n, at=z, branch_cut=3)
    ref = mp_q3(n, 0, z)
    assert abs(value - ref) <= 1e-13 * abs(ref)


def test_underflow_gives_zero_not_nan():
    values = legendre_q(500, at=[1e10, 2 + 3j, 1e300], branch_cut=3)
    assert np.all(values == 0)
    # Order recurrence on scaled values: no spurious overflow for Q^{-m} with large m.
    # Q_200^150(1.05) ~ 1e+500 overflows, but Q_200^-150(1.05) ~ 5.8e-298 does not.
    value = associated_legendre_q(200, -150, at=1.05, branch_cut=3)
    assert np.isfinite(value) and value != 0
    assert value == pytest.approx(mp_q3(200, -150, 1.05), rel=1e-11)


def test_high_degree_type2():
    xs = np.linspace(-0.999, 0.999, 7)
    values = legendre_q(1000, at=xs)
    for xv, value in zip(xs, values, strict=True):
        ref = mp_q2(1000, 0, xv)
        with mpmath.workdps(DPS):
            env = abs(ref) + abs(float(mpmath.legendre(1000, xv)))
        assert abs(value - ref) <= 1e-12 * env


@pytest.mark.parametrize("theta", [1e-9, 1e-7, 1e-5, math.pi - 1e-9, math.pi - 1e-5, -1e-8])
@pytest.mark.parametrize("n, m", [(3, 0), (3, 1), (3, 2), (10, 3), (2, 5), (4, -2)])
def test_polar_near_poles(theta, n, m):
    """With ``polar=True`` the values stay accurate where ``cos θ`` rounds to ±1.

    The reference is mpmath at ``cos θ`` of the exact float θ (not 1 - cos θ from
    double precision, which cancels)."""
    with mpmath.workdps(40):
        ref = (-1) ** m * float(
            mpmath.re(mpmath.legenq(n, m, mpmath.cos(mpmath.mpf(theta)), type=2))
        )
    if math.sin(theta) < 0 and m % 2:
        ref = -ref  # sqrt(1 - x^2) is taken as sin θ, negative here
    value = associated_legendre_q(n, m, polar=True, at=theta)
    assert value == pytest.approx(ref, rel=1e-13)
    array = associated_legendre_q(n, m, polar=True, at=np.array([theta, 1.0]))
    assert array[0] == value


def test_polar_pole_angles():
    """0 and ``math.pi`` (within rounding of π) are the poles; tiny θ is not."""
    values = associated_legendre_q(3, 1, polar=True, at=[0.0, math.pi])
    assert values[0] == np.inf and values[1] == -np.inf
    assert legendre_q(2, polar=True, at=math.pi) == -np.inf
    # Q_3^1 = 1/sin θ + O(θ log θ) is finite at θ = 1e-300, although sin^2 θ
    # underflows (Q_0' = 1/sin^2 θ is never formed).
    assert associated_legendre_q(3, 1, polar=True, at=1e-300) == pytest.approx(
        1e300, rel=1e-12
    )
    # Q_n - P_n atanh(x) -> -H_n at x = 1, with atanh(cos θ) = -log tan(θ/2).
    assert legendre_q(3, polar=True, at=1e-300) == pytest.approx(
        -math.log(0.5e-300) - 11 / 6, rel=1e-14
    )


def test_type3_overflow_has_no_nan():
    """An overflowing part does not turn the other part into nan."""
    value = associated_legendre_q(150, 150, at=0.5 + 1e-3j, branch_cut=3)
    # mpmath (40 digits): -1.2824e+315 - 1.2601e+314j, both parts overflow.
    assert value.real == -np.inf and value.imag == -np.inf
    value = associated_legendre_q(150, 154, at=-1e-3j, branch_cut=3)
    # mpmath (40 digits): -1.8855e+261 + 2.2455e+310j: only the imaginary part
    # overflows; the real part is finite and accurate relative to the modulus.
    assert value.imag == np.inf
    assert np.isfinite(value.real) and abs(value.real) < 1e-14 * 2.2455e310


@pytest.mark.parametrize("m", [-1, 0, 2, 5])
def test_infinite_argument(m):
    """``Q_n^m(z) ~ z^(-n-1)`` for every order: the limit at infinity is 0."""
    points = [np.inf, -np.inf, complex(0, np.inf), complex(-np.inf, 1.0), 3.0]
    values = associated_legendre_q(3, m, at=points, branch_cut=3)
    assert np.all(values[:4] == 0)
    assert abs(values[4] - mp_q3(3, m, 3.0)) <= 1e-13 * abs(mp_q3(3, m, 3.0))
    assert associated_legendre_q(3, m, at=np.inf, branch_cut=3) == 0
    assert np.isnan(associated_legendre_q(3, m, at=complex(np.nan, 0), branch_cut=3))


# ---------------------------------------------------------------------------------------
# Construction methods and Wronskian checker.


@pytest.mark.parametrize("n", [1, 2, 5, 8])
def test_method_exp_matches_christoffel(n):
    """``method="exp"`` (explicit sum for ``W_{n-1}``) against Christoffel's formula."""
    q0 = log((1 + x) / (1 - x)) / 2
    w = expand(sympy_legendre(n, x) * q0 - legendre_q(n, method="exp"))
    assert expand(w - christoffel_w(n)) == 0


@pytest.mark.parametrize(
    "n, m, branch_cut, polar",
    [
        (0, 0, 2, False),
        (4, 0, 2, False),
        (5, 2, 2, True),
        (3, -2, 2, False),
        (2, 4, 3, False),
        (6, 1, 3, False),
    ],
)
def test_methods_agree(n, m, branch_cut, polar):
    rec = associated_legendre_q(n, m, branch_cut=branch_cut, polar=polar, method="rec")
    exp = associated_legendre_q(n, m, branch_cut=branch_cut, polar=polar, method="exp")
    assert rec == exp
    point = 0.3 if branch_cut == 2 else 2.5
    assert associated_legendre_q(
        n, m, at=point, branch_cut=branch_cut, method="exp"
    ) == associated_legendre_q(n, m, at=point, branch_cut=branch_cut)


@pytest.mark.parametrize(
    "n, m, branch_cut", [(0, 0, 2), (3, 0, 2), (4, 2, 2), (3, -1, 2), (2, 1, 3), (4, -2, 3)]
)
def test_check_wronskian(n, m, branch_cut):
    assert check_wronskian(n, m, branch_cut=branch_cut) is True


def test_check_wronskian_detects_errors(monkeypatch):
    original = legendre_q_module.associated_legendre_q

    def scaled(*args, **kwargs):
        return 2 * original(*args, **kwargs)

    monkeypatch.setattr(legendre_q_module, "associated_legendre_q", scaled)
    assert check_wronskian(2, 1) is False
    with pytest.raises(ValueError, match="-n <= m <= n"):
        check_wronskian(2, 3)


# ---------------------------------------------------------------------------------------
# API.


def test_return_types_and_shapes():
    assert isinstance(legendre_q(3, at=0.2), float)
    assert isinstance(legendre_q(3, at=2, branch_cut=3), complex)
    grid = np.full((2, 3), 0.25)
    assert legendre_q(3, at=grid).shape == (2, 3)
    assert associated_legendre_q(3, 2, at=grid + 1, branch_cut=3).shape == (2, 3)
    assert associated_legendre_q(2, 1, polar=True, at=np.pi / 3) == pytest.approx(
        associated_legendre_q(2, 1, at=0.5), rel=1e-14
    )


def test_errors():
    with pytest.raises(ValueError, match="m < -n"):
        associated_legendre_q(1, -2)
    with pytest.raises(ValueError, match="m < -n"):
        associated_legendre_q(1, -2, at=2.0, branch_cut=3)
    with pytest.raises(ValueError, match="branch_cut=3"):
        legendre_q(2, at=1.5)
    with pytest.raises(ValueError):
        legendre_q(2, polar=True, branch_cut=3)
    with pytest.raises(ValueError):
        legendre_q(-1)
    with pytest.raises(TypeError):
        legendre_q(2.0)  # type: ignore[call-overload]
    with pytest.raises(TypeError):
        associated_legendre_q(2, 1, csphase=1)  # type: ignore[call-overload]
    with pytest.raises(ValueError):
        legendre_q(2, branch_cut=1)  # type: ignore[call-overload]
    with pytest.raises(TypeError):
        legendre_q(2, at=1j)
    with pytest.raises(ValueError, match="method"):
        legendre_q(2, method="explicit")  # type: ignore[call-overload]
