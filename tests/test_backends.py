"""Tests of the mpmath and sympy backends and of ``verify`` (feature M8).

References are independent of the library: ``mpmath.legendre``, ``mpmath.legenp`` and
``mpmath.spherharm`` (hypergeometric series, multiplied by ``(-1)^m`` because they
include the Condon-Shortley phase), sympy's ``assoc_legendre`` and ``Ynm``, and exact
rational arithmetic.
"""

from __future__ import annotations

import sys
import warnings
from decimal import Decimal
from fractions import Fraction

import mpmath
import numpy as np
import pytest
import sympy
from mpmath import mp
from sympy import Rational, pi

from polyharmonics import (
    PrecisionWarning,
    _numeric,
    associated_legendre,
    legendre,
    real_spherical_harmonic,
    spherical_harmonic,
)
from polyharmonics.symbols import phi, th, x

NORMS = ["unnormalized", "orthonormal", "4pi", "schmidt"]


def rel(a, b):
    """Relative difference of two mpmath numbers, at a precision high enough for both."""
    with mp.workdps(120):
        return abs(mpmath.mpmathify(a) - mpmath.mpmathify(b)) / abs(mpmath.mpmathify(b))


# ---------------------------------------------------------------------------------------
# mpmath backend


def test_legendre_mpmath_high_degree():
    for xs in ("0.3", "-0.71", "0.999", "1.5"):
        with mp.workdps(80):
            ref = mpmath.legendre(1000, mpmath.mpf(xs))
        value = legendre(1000, at=xs, backend="mpmath", dps=50)
        assert isinstance(value, mpmath.mpf)
        assert rel(value, ref) < 1e-48


@pytest.mark.parametrize(
    "m, xs",
    [(m, xs) for m in (0, 1, 3, 17) for xs in ("0.3", "0.71", "0.999")] + [(200, "0.3")],
)
def test_associated_legendre_mpmath_n1000(m, xs):
    with mp.workdps(80):
        ref = (-1) ** m * mpmath.legenp(1000, m, mpmath.mpf(xs), type=2, maxprec=40000)
    value = associated_legendre(1000, m, at=xs, backend="mpmath", dps=50)
    assert isinstance(value, mpmath.mpf)
    assert rel(value, ref) < 1e-48


def test_associated_legendre_mpmath_negative_order_and_polar():
    n, m = 40, 7
    with mp.workdps(60):
        x0 = mpmath.cos(mpmath.mpf("0.6"))
        positive = (-1) ** m * mpmath.legenp(n, m, x0, type=2)
        ratio = mpmath.factorial(n - m) / mpmath.factorial(n + m)
        negative = (-1) ** m * ratio * positive
    value = associated_legendre(n, -m, polar=True, at="0.6", backend="mpmath", dps=40)
    assert rel(value, negative) < 1e-38
    value = associated_legendre(n, m, polar=True, at="0.6", backend="mpmath", dps=40)
    assert rel(value, positive) < 1e-38


@pytest.mark.parametrize("normalization", NORMS)
@pytest.mark.parametrize("csphase", [False, True])
def test_mpmath_matches_numpy_in_every_convention(normalization, csphase):
    points = np.array([-0.93, -0.2, 0.15, 0.6, 0.97])
    for n, m in [(0, 0), (5, 0), (6, 3), (6, -3), (30, -12), (30, 29)]:
        expected = associated_legendre(
            n, m, at=points, csphase=csphase, normalization=normalization
        )
        values = associated_legendre(
            n,
            m,
            at=points,
            csphase=csphase,
            normalization=normalization,
            backend="mpmath",
            dps=30,
        )
        assert values.dtype == object and values.shape == points.shape
        np.testing.assert_allclose(values.astype(float), expected, rtol=1e-12, atol=0)


def test_spherical_harmonic_mpmath_against_spherharm():
    for n, m in [(60, 7), (60, -7), (60, 0), (25, -25)]:
        with mp.workdps(70):
            th0, phi0 = mpmath.mpf("0.4"), mpmath.mpf("1.1")
            ref = (-1) ** m * mpmath.spherharm(n, m, th0, phi0)
        value = spherical_harmonic(n, m, "0.4", "1.1", backend="mpmath", dps=50)
        assert isinstance(value, mpmath.mpc)
        assert rel(value, ref) < 1e-48


def test_real_spherical_harmonic_mpmath():
    with mp.workdps(60):
        th0, phi0 = mpmath.mpf("1.3"), mpmath.mpf("-2.2")
        sqrt2 = mpmath.sqrt(2)
        y = {m: (-1) ** m * mpmath.spherharm(20, m, th0, phi0) for m in (0, 5)}
        refs = {5: sqrt2 * y[5].real, -5: sqrt2 * y[5].imag, 0: y[0].real}
    for m, ref in refs.items():
        value = real_spherical_harmonic(20, m, "1.3", "-2.2", backend="mpmath", dps=45)
        assert isinstance(value, mpmath.mpf)
        assert rel(value, ref) < 1e-43
        value = spherical_harmonic(20, m, "1.3", "-2.2", backend="mpmath", real=True)
        assert rel(value, ref) < 1e-13  # default dps: the current mp.dps (15)


@pytest.mark.parametrize("normalization", NORMS)
def test_harmonics_mpmath_matches_numpy(normalization):
    th_v = np.array([[0.0], [0.7], [np.pi]])
    phi_v = np.array([0.3, -1.9])
    for n, m in [(4, 0), (9, 4), (9, -4), (9, -3)]:
        for real in (False, True):
            expected = spherical_harmonic(
                n, m, th_v, phi_v, normalization=normalization, real=real, csphase=True
            )
            values = spherical_harmonic(
                n,
                m,
                th_v,
                phi_v,
                normalization=normalization,
                real=real,
                csphase=True,
                backend="mpmath",
                dps=25,
            )
            assert values.shape == (3, 2)
            got = values.astype(float if real else complex)
            np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-15)


def test_mpmath_inputs_keep_their_precision():
    with mp.workdps(50):
        tenth = mpmath.mpf(1) / 10
        third = mpmath.mpf(1) / 3
        root = mpmath.sqrt(2) / 2
    for value in ("0.1", Decimal("0.1"), Rational(1, 10)):
        assert rel(legendre(1, at=value, backend="mpmath", dps=50), tenth) < 1e-49
    for value in (Fraction(1, 3), Rational(1, 3), mpmath.mpf(1) / 3):
        got = legendre(1, at=value, backend="mpmath", dps=15)
        assert rel(got, third) < 1e-14
    got = legendre(1, polar=True, at=pi / 4, backend="mpmath", dps=50)
    assert rel(got, root) < 1e-49
    # A float is converted exactly (its binary value), not as the decimal 0.1.
    got = legendre(1, at=0.1, backend="mpmath", dps=50)
    assert got == mpmath.mpf(0.1)


def test_mpmath_does_not_change_the_global_precision():
    before = mp.dps
    legendre(50, at="0.3", backend="mpmath", dps=80)
    associated_legendre(5, 2, at=[0.1, 0.2], backend="mpmath", dps=40)
    spherical_harmonic(3, 1, 0.1, 0.2, backend="mpmath", dps=40)
    with pytest.raises(TypeError):
        legendre(3, at="abc", backend="mpmath", dps=60)
    with pytest.raises(ValueError):
        associated_legendre(3, 1, at="1.5", backend="mpmath", dps=60)
    assert mp.dps == before


def test_mpmath_result_is_rounded_to_dps():
    value = legendre(7, at="0.3", backend="mpmath", dps=20)
    assert value.context.prec >= mp.prec  # an ordinary mpf
    with mp.workdps(40):
        exact = mpmath.legendre(7, mpmath.mpf("0.3"))
        assert abs(value - exact) / abs(exact) < mpmath.mpf(10) ** -19
        # Rounded: it is representable with the bits of 20 digits.
        with mp.workdps(20):
            assert +value == value


def test_mpmath_default_dps_follows_the_context():
    with mp.workdps(40):
        value = legendre(3, at="0.1", backend="mpmath")
        assert value == mpmath.mpf("-0.1475")
        assert mp.dps == 40


def test_mpmath_arrays_and_zeros():
    values = associated_legendre(3, 5, at=[0.1, 0.2], backend="mpmath")
    assert values.dtype == object and list(values) == [0, 0]
    values = spherical_harmonic(2, 3, [0.1, 0.2], 0.0, backend="mpmath")
    assert all(isinstance(v, mpmath.mpc) and v == 0 for v in values)


# ---------------------------------------------------------------------------------------
# sympy backend (exact)


def test_legendre_sympy_exact():
    assert legendre(2, at=0.5, backend="sympy") == Rational(-1, 8)
    assert legendre(3, at="1/3", backend="sympy") == Rational(-11, 27)
    assert legendre(1, at="0.1", backend="sympy") == Rational(1, 10)
    assert legendre(1, at=Decimal("0.25"), backend="sympy") == Rational(1, 4)
    # Floats are converted exactly.
    assert legendre(1, at=0.1, backend="sympy") == Rational(0.1)
    assert legendre(2, polar=True, at=pi / 3, backend="sympy") == Rational(-1, 8)
    values = legendre(4, at=[Rational(1, 2), sympy.sqrt(2) / 2], backend="sympy")
    assert values.dtype == object
    for v, x0 in zip(values, [Rational(1, 2), sympy.sqrt(2) / 2], strict=True):
        assert sympy.simplify(v - sympy.legendre(4, x0)) == 0


@pytest.mark.parametrize("csphase", [False, True])
def test_associated_legendre_sympy_against_sympy(csphase):
    for n, m in [(4, 2), (5, 3), (5, -3), (7, 0), (2, 3)]:
        for x0 in (Rational(1, 3), Rational(-3, 7), sympy.sqrt(3) / 2):
            value = associated_legendre(n, m, at=x0, backend="sympy", csphase=csphase)
            # sympy's assoc_legendre includes the Condon-Shortley phase.
            ref = sympy.assoc_legendre(n, m, x0) if abs(m) <= n else 0
            if not csphase:
                ref = (-1) ** m * ref
            assert sympy.simplify(value - ref) == 0


@pytest.mark.parametrize("normalization", NORMS)
def test_associated_legendre_sympy_matches_symbolic(normalization):
    for n, m in [(4, 1), (5, -2), (3, 0)]:
        expr = associated_legendre(n, m, polar=True, normalization=normalization)
        for t0 in (pi / 6, Rational(1, 3)):
            value = associated_legendre(
                n, m, polar=True, at=t0, normalization=normalization, backend="sympy"
            )
            assert sympy.simplify(value - expr.subs(th, t0)) == 0


def test_sympy_backend_is_an_independent_exact_reference():
    """Exact rational recurrence (sympy backend) against the mpmath backend."""
    exact = associated_legendre(60, 3, at=Rational(1, 3), backend="sympy")
    assert exact.is_number
    with mp.workdps(70):
        exact_mp = mpmath.mpf(sympy.N(exact, 70))
    value = associated_legendre(60, 3, at=Fraction(1, 3), backend="mpmath", dps=50)
    assert rel(value, exact_mp) < 1e-48


def test_spherical_harmonic_sympy_against_ynm():
    for n, m in [(3, -2), (3, 1), (2, 0), (4, -3)]:
        t0, p0 = pi / 3, pi / 4
        value = spherical_harmonic(n, m, t0, p0, backend="sympy")
        ref = (-1) ** m * sympy.Ynm(n, m, t0, p0).expand(func=True)
        assert sympy.N(value - ref, 40) == 0 or abs(sympy.N(value - ref, 40)) < 1e-35
    value = real_spherical_harmonic(1, 1, pi / 2, 0, backend="sympy")
    assert value == sympy.sqrt(3) / (2 * sympy.sqrt(pi))
    value = real_spherical_harmonic(2, -2, pi / 2, pi / 4, backend="sympy")
    assert sympy.simplify(value - sympy.sqrt(15) / (4 * sympy.sqrt(pi))) == 0


def test_sympy_backend_derivatives():
    values = associated_legendre(
        2, 1, at="1/2", backend="sympy", diff_n=1, wrt="x", normalization="orthonormal"
    )
    expr = associated_legendre(2, 1, normalization="orthonormal")
    assert values[0] == expr.subs(x, Rational(1, 2))
    assert sympy.simplify(values[1] - sympy.diff(expr, x).subs(x, Rational(1, 2))) == 0
    y, dy = spherical_harmonic(2, 1, pi / 3, 0, backend="sympy", diff_n=1)
    ref = spherical_harmonic(2, 1)
    assert sympy.simplify(dy - sympy.diff(ref, th).subs({th: pi / 3, phi: 0})) == 0


# ---------------------------------------------------------------------------------------
# verify


def test_verify_accepts_accurate_results():
    points = np.linspace(-1, 1, 2001)  # includes values close to the zeros
    with warnings.catch_warnings():
        warnings.simplefilter("error", PrecisionWarning)
        legendre(1000, at=points, verify=1e-10)
        associated_legendre(1000, 3, at=points, verify=1e-10)
        associated_legendre(
            700, -40, polar=True, at=np.linspace(0, np.pi, 301), verify=1e-10
        )
        associated_legendre(5, 7, at=0.3, verify=1e-10)  # identically zero
        spherical_harmonic(200, 17, np.linspace(0, 3, 50), 1.3, verify=1e-10)
        real_spherical_harmonic(200, -17, np.linspace(0, 3, 50), 1.3, verify=1e-10)
        associated_legendre(40, 3, at=0.2, diff_n=2, verify=1e-10)


def test_verify_warns_beyond_the_tolerance():
    assert issubclass(PrecisionWarning, RuntimeWarning)
    with pytest.warns(PrecisionWarning, match=r"associated_legendre\(1000, 3\)"):
        associated_legendre(1000, 3, at=0.3, verify=1e-18, dps=40)
    with pytest.warns(PrecisionWarning, match="legendre"):
        legendre(1000, at=[0.3, 0.4], verify=1e-18)
    with pytest.warns(PrecisionWarning, match="spherical_harmonic"):
        spherical_harmonic(100, 3, 0.4, 0.1, verify=1e-18)


def test_verify_detects_a_wrong_result(monkeypatch):
    original = _numeric.legendre_p
    monkeypatch.setattr(_numeric, "legendre_p", lambda n, x: original(n, x) * (1 + 1e-7))
    with pytest.warns(PrecisionWarning, match="e-08"):
        legendre(30, at=np.linspace(-1, 1, 1000), verify=1e-9)


def test_verify_accepts_overflow_and_underflow_of_the_true_value():
    with warnings.catch_warnings():
        warnings.simplefilter("error", PrecisionWarning)
        # The true values are beyond the float range: inf and 0 are the best floats.
        assert np.isinf(associated_legendre(400, 200, at=0.5, verify=1e-10))
        tiny = associated_legendre(
            700, 300, polar=True, at=1e-3, normalization="orthonormal", verify=1e-10
        )
        assert tiny == 0.0


def test_verify_detects_a_wrong_overflow(monkeypatch):
    monkeypatch.setattr(_numeric, "legendre_p", lambda n, x: np.full(np.shape(x), np.inf))
    with pytest.warns(PrecisionWarning, match="inf"):
        legendre(3, at=0.5, verify=1e-10)


# ---------------------------------------------------------------------------------------
# Validation


@pytest.mark.parametrize(
    "kwargs, error",
    [
        (dict(at=0.5, backend="scipy"), ValueError),
        (dict(at=0.5, backend=None), ValueError),
        (dict(at=0.5, dps=30), ValueError),  # numpy without verify
        (dict(at=0.5, backend="sympy", dps=30), ValueError),
        (dict(at=0.5, backend="mpmath", dps=0), ValueError),
        (dict(at=0.5, backend="mpmath", dps=1.5), TypeError),
        (dict(at=0.5, verify=True), TypeError),
        (dict(at=0.5, verify="1e-8"), TypeError),
        (dict(at=0.5, verify=-1.0), ValueError),
        (dict(at=0.5, verify=float("nan")), ValueError),
        (dict(at=0.5, backend="mpmath", verify=1e-8), ValueError),
        (dict(backend="mpmath"), ValueError),
        (dict(verify=1e-8), ValueError),
        (dict(at=True, backend="mpmath"), TypeError),
        (dict(at="abc", backend="mpmath"), TypeError),
        (dict(at="abc", backend="sympy"), TypeError),
        (dict(at=[0.5, None], backend="mpmath"), TypeError),
        (dict(at=0.5 + 1j, backend="mpmath"), TypeError),
        (dict(at=0.5 + 1j, backend="sympy"), TypeError),
        (dict(at="1+2j", backend="mpmath"), TypeError),
        (dict(at=sympy.I, backend="sympy"), TypeError),
        (dict(at=float("inf"), backend="sympy"), TypeError),
        (dict(at=1.5, backend="mpmath"), ValueError),
        (dict(at="3/2", backend="sympy"), ValueError),
        (dict(at=0.5, backend="mpmath", diff_n=1), ValueError),
    ],
)
def test_backend_validation(kwargs, error):
    with pytest.raises(error):
        associated_legendre(3, 1, **kwargs)


def test_backend_validation_harmonics_and_legendre():
    with pytest.raises(ValueError):
        spherical_harmonic(2, 1, backend="mpmath")
    with pytest.raises(ValueError):
        spherical_harmonic(2, 1, verify=1e-8)
    with pytest.raises(ValueError):
        spherical_harmonic(2, 1, 0.1, 0.2, backend="mpmath", diff_n=1)
    with pytest.raises(TypeError):
        spherical_harmonic(2, 1, 0.1 + 1j, 0.2, backend="mpmath")
    with pytest.raises(ValueError):
        spherical_harmonic(2, 1, [0.1, 0.2], [0.1, 0.2, 0.3], backend="sympy")
    with pytest.raises(ValueError):
        legendre(2, backend="mpmath")
    with pytest.raises(ValueError):
        legendre(2, at=0.5, backend="mpmath", verify=1e-3)
    # Legendre polynomials have no interval restriction.
    assert legendre(2, at="3/2", backend="sympy") == Rational(23, 8)
    # Symbolic results ignore the backend.
    assert legendre(2, backend="sympy") == legendre(2)


# ---------------------------------------------------------------------------------------
# Thread safety: mpmath has one global context, so the sections that raise its precision
# are serialized; concurrent calls must neither leak their precision nor see another's.


def test_mpmath_backend_is_thread_safe():
    from concurrent.futures import ThreadPoolExecutor

    jobs = [(50 if k % 2 else 20, k % 5) for k in range(30)]
    points = ["0.3", "-0.71", "0.05"]

    def run(job):
        dps, m = job
        return associated_legendre(40, m, at=points, backend="mpmath", dps=dps)

    serial = [run(job) for job in jobs]
    before = mp.dps
    interval = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)  # switch threads often, to make interleaving likely
    try:
        with ThreadPoolExecutor(max_workers=8) as pool:
            parallel = list(pool.map(run, jobs))
    finally:
        sys.setswitchinterval(interval)
    assert mp.dps == before
    for (dps, m), got, ref in zip(jobs, parallel, serial, strict=True):
        assert list(got) == list(ref), (dps, m)

    # The serial results have the requested accuracy (independent reference). Still
    # mpmath's hypergeometric series, evaluated at |x| through the exact reflection
    # P_n^m(-x) = (-1)^(n+m) P_n^m(x): at x = -0.71 the series converges very slowly.
    def reference(m, p):
        x = mpmath.mpf(p)
        sign = (-1) ** (40 + m) if x < 0 else 1
        return sign * mpmath.legenp(40, m, abs(x)) * (-1) ** m

    for (dps, m), got in list(zip(jobs, serial, strict=True))[:10]:
        with mp.workdps(dps + 10):
            exact = [reference(m, p) for p in points]
        assert all(
            rel(g, e) < mpmath.mpf(10) ** (2 - dps) for g, e in zip(got, exact, strict=True)
        )


def test_verify_is_thread_safe():
    from concurrent.futures import ThreadPoolExecutor

    th_values = np.linspace(0.1, 3.0, 40)

    def run(dps):
        with warnings.catch_warnings():
            warnings.simplefilter("error", PrecisionWarning)
            return spherical_harmonic(60, 3, th_values, 0.2, verify=1e-10, dps=dps)

    before = mp.dps
    interval = sys.getswitchinterval()
    sys.setswitchinterval(1e-6)
    try:
        with ThreadPoolExecutor(max_workers=8) as pool:
            results = list(pool.map(run, [30, 80] * 12))
    finally:
        sys.setswitchinterval(interval)
    assert mp.dps == before
    for got in results:
        np.testing.assert_array_equal(got, results[0])
