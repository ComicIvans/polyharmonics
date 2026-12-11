"""Tests for the phase and normalization conventions (``polyharmonics.conventions``).

Covers the normalization factors, the ``csphase`` and ``normalization`` options of
``associated_legendre`` and ``spherical_harmonic``, and ``convert_coefficients``.

The references are independent of the library: hand-written factorial formulas,
``scipy.special`` (``lpmv``, ``assoc_legendre_p``, ``sph_harm_y``; they include the
Condon-Shortley phase), mpmath at high precision, exact sympy integrals and Gauss-Legendre
quadrature.
"""

import math
import warnings
from functools import cache
from itertools import product

import mpmath
import numpy as np
import pytest
import scipy
import scipy.special as sp
import sympy
from sympy import Integer, Rational, lambdify, pi, sqrt

from polyharmonics import (
    associated_legendre,
    convert_coefficients,
    real_spherical_harmonic,
    spherical_harmonic,
)
from polyharmonics.conventions import (
    NORMALIZATIONS,
    csphase_factor,
    harmonic_normalization,
    legendre_normalization,
    log_harmonic_normalization,
    log_legendre_normalization,
)
from polyharmonics.symbols import phi, th, x

RNG = np.random.default_rng(20261209)
SCIPY_VERSION = tuple(int(part) for part in scipy.__version__.split(".")[:2])
X_IN = np.concatenate([np.linspace(-1, 1, 41), RNG.uniform(-1, 1, 10)])
TH_IN = np.concatenate([np.linspace(0, np.pi, 31), RNG.uniform(0, np.pi, 10)])
PHI_IN = RNG.uniform(0, 2 * np.pi, TH_IN.size)
SMALL_NM = [(n, m) for n in range(7) for m in range(-n, n + 1)]
CONVENTIONS = list(product(NORMALIZATIONS, (False, True)))


def ratio(n, m):
    """``(n-m)!/(n+m)!`` with the signed m, as an exact fraction."""
    return sympy.Rational(math.factorial(n - m), math.factorial(n + m))


def ref_legendre_factor(n, m, norm):
    """Hand-written table of the module documentation (sympy, exact)."""
    delta = 2 if m != 0 else 1
    return {
        "unnormalized": Integer(1),
        "orthonormal": sqrt(Rational(2 * n + 1, 2) * ratio(n, m)),
        "4pi": sqrt(delta * (2 * n + 1) * ratio(n, m)),
        "schmidt": sqrt(delta * ratio(n, m)),
    }[norm]


def ref_harmonic_factor(n, m, norm, real):
    delta = 2 if m != 0 and real else 1
    mm = abs(m) if real else m
    return {
        "unnormalized": Integer(1),
        "orthonormal": sqrt(delta * (2 * n + 1) * ratio(n, mm) / (4 * pi)),
        "4pi": sqrt(delta * (2 * n + 1) * ratio(n, mm)),
        "schmidt": sqrt(delta * ratio(n, mm)),
    }[norm]


def assert_close_scaled(got, ref, rtol, msg=""):
    scale = float(np.max(np.abs(ref), initial=0.0))
    np.testing.assert_allclose(got, ref, rtol=rtol, atol=rtol * scale, err_msg=msg)


# --- Factors -------------------------------------------------------------------------


@pytest.mark.parametrize("norm", NORMALIZATIONS)
@pytest.mark.parametrize("n,m", SMALL_NM)
def test_legendre_factor_table(n, m, norm):
    exact = legendre_normalization(n, m, norm)
    ref = ref_legendre_factor(n, m, norm)
    assert sympy.simplify(exact - ref) == 0
    assert math.isclose(
        legendre_normalization(n, m, norm, exact=False), float(ref), rel_tol=1e-15
    )
    assert math.isclose(
        log_legendre_normalization(n, m, norm),
        math.log(float(ref)),
        rel_tol=1e-13,
        abs_tol=1e-14,
    )


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("norm", NORMALIZATIONS)
@pytest.mark.parametrize("n,m", SMALL_NM)
def test_harmonic_factor_table(n, m, norm, real):
    exact = harmonic_normalization(n, m, norm, real=real)
    ref = ref_harmonic_factor(n, m, norm, real)
    assert sympy.simplify(exact - ref) == 0
    assert math.isclose(
        harmonic_normalization(n, m, norm, real=real, exact=False),
        float(ref),
        rel_tol=1e-15,
    )
    assert math.isclose(
        log_harmonic_normalization(n, m, norm, real=real),
        math.log(float(ref)),
        rel_tol=1e-13,
        abs_tol=1e-14,
    )


def test_factor_relations():
    """4π and Schmidt complex harmonics are sqrt(4π) and sqrt(4π/(2n+1)) times Y."""
    for n, m in SMALL_NM:
        for real in (False, True):
            ortho = harmonic_normalization(n, m, "orthonormal", real=real)
            four_pi = harmonic_normalization(n, m, "4pi", real=real)
            schmidt = harmonic_normalization(n, m, "schmidt", real=real)
            assert sympy.simplify(four_pi / ortho - sqrt(4 * pi)) == 0
            assert sympy.simplify(schmidt / ortho - sqrt(4 * pi / (2 * n + 1))) == 0


@pytest.mark.parametrize("n,m", [(2000, 1000), (2000, -1000), (300, 300), (300, -300)])
@pytest.mark.parametrize("norm", ["orthonormal", "4pi", "schmidt"])
def test_high_degree_factors_against_mpmath(n, m, norm):
    mpmath.mp.dps = 30
    delta = 2 if m != 0 else 1
    r = mpmath.factorial(n - m) / mpmath.factorial(n + m)
    ref = {
        "orthonormal": mpmath.sqrt(mpmath.mpf(2 * n + 1) / 2 * r),
        "4pi": mpmath.sqrt(delta * (2 * n + 1) * r),
        "schmidt": mpmath.sqrt(delta * r),
    }[norm]
    log_ref = float(mpmath.log(ref))
    assert math.isclose(log_legendre_normalization(n, m, norm), log_ref, rel_tol=1e-14)
    value = legendre_normalization(n, m, norm, exact=False)
    if abs(log_ref) < 700:
        assert math.isclose(value, float(ref), rel_tol=1e-13)
    else:
        assert value == (math.inf if log_ref > 0 else 0.0)


def test_csphase_factor():
    assert [csphase_factor(m) for m in range(-3, 4)] == [-1, 1, -1, 1, -1, 1, -1]
    assert all(csphase_factor(m, csphase=False) == 1 for m in range(-3, 4))


def test_validation():
    with pytest.raises(ValueError, match="normalization"):
        associated_legendre(2, 1, normalization="ortho")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="normalization"):
        spherical_harmonic(2, 1, normalization="Orthonormal")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="normalization"):
        real_spherical_harmonic(2, 1, normalization=None)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="csphase"):
        associated_legendre(2, 1, csphase=1)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="csphase"):
        spherical_harmonic(2, 1, 0.1, 0.2, csphase="yes")  # type: ignore[call-overload]
    with pytest.raises(TypeError, match="real"):
        spherical_harmonic(2, 1, real=1)  # type: ignore[call-overload]
    with pytest.raises(ValueError, match="m"):
        legendre_normalization(2, 3, "orthonormal")
    with pytest.raises(TypeError):
        harmonic_normalization(2.0, 1, "orthonormal")  # type: ignore[arg-type]


# --- Associated Legendre functions ---------------------------------------------------


def scipy_legendre(n, m, xv, norm):
    """Reference from scipy, Condon-Shortley phase included (csphase=True)."""
    xv = np.asarray(xv, dtype=float)
    if norm == "unnormalized":
        return sp.lpmv(m, n, xv)
    orthonormal = np.reshape(sp.assoc_legendre_p(n, m, xv, norm=True), xv.shape)
    if SCIPY_VERSION < (1, 18):
        # SciPy 1.15-1.17 return unnormalized values at x = ±1 with norm=True: use the
        # exact ones, 0 for m != 0 and (±1)^n sqrt((2n+1)/2) for m = 0.
        ends = np.abs(xv) == 1
        exact = math.sqrt((2 * n + 1) / 2) if m == 0 else 0.0
        orthonormal = np.where(ends, exact * np.sign(xv) ** n, orthonormal)
    delta = 2 if m != 0 else 1
    factor = {
        "orthonormal": 1.0,
        "4pi": math.sqrt(2 * delta),
        "schmidt": math.sqrt(2 * delta / (2 * n + 1)),
    }[norm]
    return factor * orthonormal


@pytest.mark.parametrize("norm", NORMALIZATIONS)
@pytest.mark.parametrize("n", [0, 1, 2, 5, 12, 30])
def test_legendre_csphase_matches_scipy(n, norm):
    for m in range(-n, n + 1):
        ref = scipy_legendre(n, m, X_IN, norm)
        got = associated_legendre(n, m, at=X_IN, csphase=True, normalization=norm)
        assert_close_scaled(got, ref, 1e-12, f"n={n} m={m}")
        without = associated_legendre(n, m, at=X_IN, normalization=norm)
        np.testing.assert_array_equal(without, (-1) ** m * got)


def test_legendre_csphase_matches_assoc_legendre_p_unnormalized():
    for n in range(8):
        for m in range(-n, n + 1):
            ref = np.reshape(sp.assoc_legendre_p(n, m, X_IN), X_IN.shape)
            got = associated_legendre(n, m, at=X_IN, csphase=True)
            assert_close_scaled(got, ref, 1e-13, f"n={n} m={m}")


@cache
def lambdified_legendre(n, m, polar, csphase, norm):
    expr = associated_legendre(n, m, polar=polar, csphase=csphase, normalization=norm)
    return expr, lambdify(th if polar else x, expr, "numpy")


@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("norm", NORMALIZATIONS)
@pytest.mark.parametrize("polar", [False, True])
def test_legendre_symbolic_matches_numeric(polar, norm, csphase):
    points = TH_IN if polar else X_IN
    for n, m in SMALL_NM:
        expr, fun = lambdified_legendre(n, m, polar, csphase, norm)
        ref = np.broadcast_to(fun(points), points.shape)
        got = associated_legendre(
            n, m, polar=polar, at=points, csphase=csphase, normalization=norm
        )
        assert_close_scaled(got, ref, 1e-13, f"n={n} m={m}")
        if polar:
            # sin(θ)^|m| times a polynomial in cos θ: no sqrt or Abs.
            assert not expr.has(sympy.Abs) and not expr.has(sympy.sqrt(1 - x**2))


@pytest.mark.parametrize("norm", ["orthonormal", "4pi", "schmidt"])
def test_normalized_negative_order(norm):
    """Normalized functions satisfy P_n^{-m} = (-1)^m P_n^m."""
    for n, m in SMALL_NM:
        if m <= 0:
            continue
        pos = associated_legendre(n, m, normalization=norm)
        neg = associated_legendre(n, -m, normalization=norm)
        assert sympy.expand(neg - (-1) ** m * pos) == 0
        np.testing.assert_allclose(
            associated_legendre(n, -m, at=X_IN, normalization=norm),
            (-1) ** m * associated_legendre(n, m, at=X_IN, normalization=norm),
            rtol=1e-15,
            atol=1e-15,
        )


@pytest.mark.parametrize("n,m", [(0, 0), (1, 1), (2, -1), (3, 2), (4, 0), (4, -3)])
def test_orthonormal_legendre_exact_integral(n, m):
    """Exact sympy integral: the orthonormal functions have unit norm on [-1, 1]."""
    expr = associated_legendre(n, m, normalization="orthonormal")
    assert sympy.simplify(sympy.integrate(expr**2, (x, -1, 1))) == 1


@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_legendre_orthogonality_quadrature(norm):
    """Gram matrices for fixed m by Gauss-Legendre quadrature (exact for these degrees)."""
    L = 12
    nodes, weights = np.polynomial.legendre.leggauss(L + 2)
    for m in range(-L, L + 1):
        degrees = range(abs(m), L + 1)
        values = np.array(
            [associated_legendre(n, m, at=nodes, normalization=norm) for n in degrees]
        )
        gram = (values * weights) @ values.T
        delta = 2 if m != 0 else 1
        expected = []
        for n in degrees:
            expected.append(
                {
                    "unnormalized": 2 / (2 * n + 1) / float(ratio(n, m)),
                    "orthonormal": 1.0,
                    "4pi": 2.0 * delta,
                    "schmidt": 2.0 * delta / (2 * n + 1),
                }[norm]
            )
        assert_close_scaled(gram, np.diag(expected), 1e-12, f"m={m}")


def mp_normalized_legendre(n, m, p, norm):
    """Normalized ``P_n^m(p)`` with mpmath (no Condon-Shortley phase, signed m)."""
    a = abs(m)
    delta = 2 if m != 0 else 1
    r = mpmath.factorial(n - a) / mpmath.factorial(n + a)
    c = {"orthonormal": mpmath.mpf(2 * n + 1) / 2, "4pi": delta * (2 * n + 1)}
    factor = mpmath.sqrt(c.get(norm, delta) * r)
    sign = (-1) ** a if m < 0 else 1
    return sign * factor * _mp_unnormalized_legendre(n, a, p, mpmath.mp.dps)


@cache
def _mp_unnormalized_legendre(n, a, p, dps):
    """``P_n^a(p)`` (``a >= 0``, no Condon-Shortley phase) with mpmath at ``dps`` digits.

    Independent of the normalization: cached, so that the (slow, at high degree) mpmath
    evaluation is shared by the parametrizations over the normalizations.
    """
    with mpmath.workdps(dps):
        p = mpmath.mpf(p)
        s = mpmath.sqrt(1 - p * p)
        if a >= n - 1:
            # Closed forms P_n^n = (2n-1)!! s^n and P_n^{n-1} = (2n-1)!! x s^{n-1}.
            return mpmath.fac2(2 * n - 1) * s ** (n - 1) * (s if a == n else p)
        # mpmath's legenp includes the Condon-Shortley phase.
        return mpmath.legenp(n, a, p, type=2) * (-1) ** a


@pytest.mark.parametrize("norm", ["orthonormal", "4pi", "schmidt"])
@pytest.mark.parametrize(
    "n,m", [(400, 0), (1000, 500), (1000, -999), (1500, 1500), (2000, -2000), (2000, 3)]
)
def test_high_degree_normalized_legendre(n, m, norm):
    """High degrees against mpmath (the unnormalized values are beyond the float range)."""
    mpmath.mp.dps = 30
    points = [-0.83, -0.3, 0.05, 0.71]
    got = associated_legendre(n, m, at=points, normalization=norm)
    ref = np.array([float(mp_normalized_legendre(n, m, p, norm)) for p in points])
    assert_close_scaled(got, ref, 1e-10)


# --- Complex spherical harmonics -----------------------------------------------------


def scipy_y(n, m, theta, azimuth, norm):
    """``sph_harm_y`` (with the Condon-Shortley phase) in the given normalization."""
    y = sp.sph_harm_y(n, m, theta, azimuth)
    if norm == "orthonormal":
        return y
    if norm == "4pi":
        return math.sqrt(4 * math.pi) * y
    if norm == "schmidt":
        return math.sqrt(4 * math.pi / (2 * n + 1)) * y
    return sp.lpmv(m, n, np.cos(theta)) * np.exp(1j * m * azimuth)


@pytest.mark.parametrize("norm", NORMALIZATIONS)
@pytest.mark.parametrize("n", [0, 1, 3, 8, 20])
def test_harmonic_csphase_matches_scipy(n, norm):
    for m in range(-n, n + 1):
        ref = scipy_y(n, m, TH_IN, PHI_IN, norm)
        got = spherical_harmonic(n, m, TH_IN, PHI_IN, csphase=True, normalization=norm)
        assert_close_scaled(got, ref, 1e-12, f"n={n} m={m}")
        without = spherical_harmonic(n, m, TH_IN, PHI_IN, normalization=norm)
        assert_close_scaled(without, (-1) ** m * ref, 1e-12, f"n={n} m={m}")


def test_default_orthonormal_matches_previous_kernel_bitwise():
    """The default (orthonormal, no phase) values are those of the previous kernel."""
    from polyharmonics._numeric import spherical_harmonic_y

    for n, m in SMALL_NM + [(60, 17), (61, -30), (300, 299), (1999, -5)]:
        new = spherical_harmonic(n, m, TH_IN, PHI_IN, normalization="orthonormal")
        np.testing.assert_array_equal(new, spherical_harmonic_y(n, m, TH_IN, PHI_IN))


@cache
def lambdified_y(n, m, csphase, norm, real):
    expr = spherical_harmonic(n, m, csphase=csphase, normalization=norm, real=real)
    return lambdify((th, phi), expr, "numpy")


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("csphase", [False, True])
@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_harmonic_symbolic_matches_numeric(norm, csphase, real):
    for n, m in SMALL_NM:
        fun = lambdified_y(n, m, csphase, norm, real)
        ref = np.broadcast_to(fun(TH_IN, PHI_IN), TH_IN.shape)
        got = spherical_harmonic(
            n, m, TH_IN, PHI_IN, csphase=csphase, normalization=norm, real=real
        )
        assert_close_scaled(got, ref, 1e-13, f"n={n} m={m}")


@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_harmonic_conjugation_symmetry(norm):
    """``Y_n^{-m} = (-1)^m conj(Y_n^m)``, times ``(n-m)!/(n+m)!`` if unnormalized."""
    for n, m in SMALL_NM:
        extra = float(ratio(n, m)) if norm == "unnormalized" else 1.0
        np.testing.assert_allclose(
            spherical_harmonic(n, -m, TH_IN, PHI_IN, normalization=norm),
            (-1) ** m
            * extra
            * np.conj(spherical_harmonic(n, m, TH_IN, PHI_IN, normalization=norm)),
            rtol=1e-14,
            atol=1e-14,
        )


def sphere_quadrature(L):
    """Nodes and weights exact for products of harmonics of degree <= L."""
    xs, wx = np.polynomial.legendre.leggauss(L + 1)
    n_phi = 2 * L + 2
    phis = 2 * np.pi * np.arange(n_phi) / n_phi
    theta, azimuth = np.meshgrid(np.arccos(xs), phis, indexing="ij")
    weights = np.outer(wx, np.full(n_phi, 2 * np.pi / n_phi))
    return theta.ravel(), azimuth.ravel(), weights.ravel()


@pytest.mark.parametrize("norm", NORMALIZATIONS)
def test_complex_gram_matrix(norm):
    L = 6
    theta, azimuth, weights = sphere_quadrature(L)
    nm = [(n, m) for n in range(L + 1) for m in range(-n, n + 1)]
    basis = np.array(
        [spherical_harmonic(n, m, theta, azimuth, normalization=norm) for n, m in nm]
    )
    gram = (basis * weights) @ basis.conj().T
    expected = [
        {
            "orthonormal": 1.0,
            "4pi": 4 * math.pi,
            "schmidt": 4 * math.pi / (2 * n + 1),
            "unnormalized": 4 * math.pi / (2 * n + 1) / float(ratio(n, m)),
        }[norm]
        for n, m in nm
    ]
    assert_close_scaled(gram, np.diag(expected), 1e-12)


# --- Coefficient conversion ----------------------------------------------------------


@cache
def basis_matrix(L, norm, csphase, real):
    theta = np.concatenate([TH_IN, [0.3, 2.9]])
    azimuth = np.concatenate([PHI_IN, [5.9, 0.2]])
    return np.array(
        [
            spherical_harmonic(
                n, m, theta, azimuth, csphase=csphase, normalization=norm, real=real
            )
            for n in range(L + 1)
            for m in range(-n, n + 1)
        ]
    ).T


@pytest.mark.parametrize("real", [False, True])
def test_convert_preserves_the_function(real):
    """``Σ c F_from = Σ c' F_to`` for every pair of conventions."""
    L = 5
    size = (L + 1) ** 2
    coeffs = RNG.normal(size=size) + (0 if real else 1j * RNG.normal(size=size))
    for source, target in product(CONVENTIONS, CONVENTIONS):
        converted = convert_coefficients(coeffs, from_=source, to=target, real=real)
        f_from = basis_matrix(L, *source, real) @ coeffs
        f_to = basis_matrix(L, *target, real) @ converted
        assert_close_scaled(f_to, f_from, 1e-12, f"{source} -> {target}")
        back = convert_coefficients(converted, from_=target, to=source, real=real)
        np.testing.assert_allclose(back, coeffs, rtol=1e-13)


def test_convert_real_and_complex_factors_differ():
    """The unnormalized real harmonics have no sqrt(2): using the complex factors fails."""
    c = np.zeros(9)
    c[2 * 2 + 2 + 1] = 1.0  # (n, m) = (2, 1)
    real = convert_coefficients(
        c, from_=("orthonormal", False), to=("unnormalized", False), real=True
    )
    cplx = convert_coefficients(c, from_=("orthonormal", False), to=("unnormalized", False))
    assert math.isclose(real[7] / cplx[7], math.sqrt(2), rel_tol=1e-15)


def test_convert_dict_and_exact():
    coeffs = {(0, 0): Integer(2), (2, -1): Integer(1), (3, 3): Rational(1, 3)}
    out = convert_coefficients(coeffs, from_=("orthonormal", False), to=("schmidt", True))
    assert set(out) == set(coeffs)
    # c' = c N_orthonormal / N_schmidt (-1)^m = c sqrt((2n+1)/(4π)) (-1)^m
    for (n, m), c in coeffs.items():
        expected = c * sqrt(Rational(2 * n + 1, 4) / pi) * (-1) ** m
        assert sympy.simplify(out[(n, m)] - expected) == 0
    # Numbers are converted in floating point.
    floats = convert_coefficients(
        {(2, -1): 1.0, (1, 0): 2 + 1j}, from_=("orthonormal", False), to=("schmidt", True)
    )
    assert math.isclose(floats[(2, -1)], -math.sqrt(5 / (4 * math.pi)), rel_tol=1e-15)
    assert np.isclose(floats[(1, 0)], (2 + 1j) * math.sqrt(3 / (4 * math.pi)), rtol=1e-15)
    # The exact path agrees with the float one through the symbolic functions.
    f_from = sum(c * spherical_harmonic(n, m) for (n, m), c in coeffs.items())
    f_to = sum(
        c * spherical_harmonic(n, m, csphase=True, normalization="schmidt")
        for (n, m), c in out.items()
    )
    assert sympy.simplify(sympy.expand(f_from - f_to)) == 0


def test_convert_layout_and_dtypes():
    L = 3
    size = (L + 1) ** 2
    coeffs = RNG.normal(size=(size, 2, 3))
    out = convert_coefficients(coeffs, from_=("4pi", False), to=("orthonormal", True))
    assert out.shape == coeffs.shape and out.dtype == np.float64
    for n in range(L + 1):
        for m in range(-n, n + 1):
            k = n * n + n + m
            np.testing.assert_allclose(
                out[k], coeffs[k] * math.sqrt(4 * math.pi) * (-1) ** m, rtol=1e-15
            )
    ints = convert_coefficients([1, 0, 0, 0], from_=("4pi", False), to=("4pi", True))
    assert ints.dtype == np.float64
    cplx = convert_coefficients(
        np.ones(4, dtype=complex), from_=("4pi", False), to=("4pi", False)
    )
    assert cplx.dtype == np.complex128


def test_convert_high_degree_is_accurate():
    L = 150
    size = (L + 1) ** 2
    ones = np.ones(size)
    out = convert_coefficients(ones, from_=("orthonormal", False), to=("4pi", False))
    np.testing.assert_allclose(out, 1 / math.sqrt(4 * math.pi), rtol=1e-15)
    out = convert_coefficients(ones, from_=("schmidt", False), to=("orthonormal", False))
    degrees = np.repeat(np.arange(L + 1), 2 * np.arange(L + 1) + 1)
    np.testing.assert_allclose(out, np.sqrt(4 * np.pi / (2 * degrees + 1)), rtol=1e-14)
    unnorm = convert_coefficients(
        ones, from_=("orthonormal", False), to=("unnormalized", False)
    )
    assert np.all(np.isfinite(unnorm) | (unnorm == np.inf) | (unnorm == -np.inf))
    assert not np.any(np.isnan(unnorm))


def test_convert_errors():
    conv = ("orthonormal", False)
    with pytest.raises(ValueError, match="length"):
        convert_coefficients(np.ones(5), from_=conv, to=conv)
    with pytest.raises(ValueError, match="length"):
        convert_coefficients(np.ones(0), from_=conv, to=conv)
    with pytest.raises(ValueError, match="dimension"):
        convert_coefficients(np.float64(1.0), from_=conv, to=conv)
    with pytest.raises(TypeError):
        convert_coefficients(np.array(["a"] * 4), from_=conv, to=conv)
    with pytest.raises(ValueError, match="m"):
        convert_coefficients({(1, 2): 1.0}, from_=conv, to=conv)
    with pytest.raises(TypeError, match="keys"):
        convert_coefficients({1: 1.0}, from_=conv, to=conv)  # type: ignore[dict-item]
    with pytest.raises(TypeError, match="from_"):
        convert_coefficients(np.ones(4), from_="orthonormal", to=conv)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="normalization"):
        convert_coefficients(np.ones(4), from_=conv, to=("ortho", False))  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="csphase"):
        convert_coefficients(np.ones(4), from_=conv, to=("4pi", 1))  # type: ignore[arg-type]


def test_convert_keeps_zeros_beyond_the_float_range():
    # The factors to and from "unnormalized" overflow at high degree: zero coefficients
    # must stay 0 (not 0 * inf = NaN), and nothing may warn.
    L = 180  # sqrt(360!) ~ 1e382
    c = np.zeros((L + 1) ** 2)
    c[0] = 1.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for source, target in [
            ("unnormalized", "orthonormal"),
            ("orthonormal", "unnormalized"),
        ]:
            got = convert_coefficients(c, from_=(source, False), to=(target, False))
            assert not np.any(np.isnan(got))
            assert np.count_nonzero(got) == 1
            assert got[0] == pytest.approx(
                math.sqrt(4 * math.pi)
                if source == "unnormalized"
                else 1 / math.sqrt(4 * math.pi)
            )
        complex_c = c.astype(complex)
        got = convert_coefficients(
            complex_c, from_=("unnormalized", True), to=("4pi", False), real=True
        )
        assert not np.any(np.isnan(got)) and np.count_nonzero(got) == 1
        result = convert_coefficients(
            {(0, 0): 1.0, (300, 300): 0.0, (300, -300): 0, (300, 1): 0j, (300, 0): 0.0},
            from_=("unnormalized", False),
            to=("orthonormal", False),
        )
    assert result[(300, 300)] == 0 and result[(300, -300)] == 0 and result[(300, 1)] == 0
    assert not any(np.isnan(complex(v)) for v in result.values())
    # A NaN coefficient is still reported as NaN.
    c[5] = np.nan
    assert np.isnan(
        convert_coefficients(c, from_=("orthonormal", False), to=("4pi", False))[5]
    )


@pytest.mark.parametrize("n,m", [(200, 100), (200, -100), (170, 85), (250, -120)])
def test_float_factors_beyond_the_float_range_are_correctly_rounded(n, m):
    # (n+|m|)!/(n-|m|)! is beyond the float range, but the factors are not: they must
    # be accurate to a few ulps (no logarithms).
    with mpmath.workdps(50):
        r = mpmath.factorial(n - m) / mpmath.factorial(n + m)
        ortho = mpmath.sqrt(mpmath.mpf(2 * n + 1) / 2 * r)
        harmonic = mpmath.sqrt(mpmath.mpf(2 * n + 1) / (4 * mpmath.pi) * r)
        inverse = 1 / harmonic
        assert (
            abs(legendre_normalization(n, m, "orthonormal", exact=False) / ortho - 1)
            < 1e-15
        )
        assert (
            abs(harmonic_normalization(n, m, "orthonormal", exact=False) / harmonic - 1)
            < 1e-15
        )
        size = (n + 1) ** 2
        e = np.zeros(size)
        e[n * n + n + m] = 1.0
        got = convert_coefficients(
            e, from_=("unnormalized", False), to=("orthonormal", False)
        )
        assert abs(got[n * n + n + m] / inverse - 1) < 1e-15
        got = convert_coefficients(
            e, from_=("orthonormal", False), to=("unnormalized", False)
        )
        assert abs(got[n * n + n + m] / harmonic - 1) < 1e-15


@pytest.mark.parametrize("n,m,x", [(200, 100, 0.3), (200, -100, 0.3), (170, -100, 0.5)])
def test_unnormalized_values_beyond_the_float_range_of_the_factor(n, m, x):
    # The factor 1/N_n^m of the unnormalized functions comes from an integer beyond the
    # float range: it must not add more error than the (normalized) recurrence.
    with mpmath.workdps(40):
        ref = mpmath.legenp(n, m, mpmath.mpf(x)) * (-1) ** m
        got = associated_legendre(n, m, at=x)
        assert abs(got / ref - 1) < 5e-15
