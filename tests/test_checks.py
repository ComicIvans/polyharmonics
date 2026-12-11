"""Tests of polyharmonics.checks: the identity catalogue, the self-check and reports.

The identities themselves are written in ``checks.py`` from their definitions; here we
check that every one holds for the library, that a deliberately broken function is
detected (so that the checks really discriminate), and the report formatting.
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest
import sympy

from polyharmonics import (
    associated_legendre_functions,
    checks,
    legendre_polynomials,
    spherical_harmonics,
)
from polyharmonics.checks import (
    IdentityResult,
    SelfcheckReport,
    check_identity,
    compare_with_mpmath,
    compare_with_scipy,
    describe_identity,
    list_identities,
    selfcheck,
)
from polyharmonics.symbols import x as x_sym

REQUIRED = {
    "legendre_recurrence",
    "legendre_orthogonality",
    "legendre_rodrigues",
    "alf_recurrence_degree",
    "alf_recurrence_order",
    "alf_negative_order",
    "alf_derivative",
    "alf_pole_identity",
    "sh_conjugation",
    "sh_addition_theorem",
    "sh_unsold",
    "sh_orthonormality",
    "sh_laplacian",
    "real_sh_orthonormality",
    "normalization_conversions",
    "csphase_relation",
}


# --------------------------------------------------------------------------------------
# The catalogue
# --------------------------------------------------------------------------------------


def test_catalogue_contains_required_identities():
    names = list_identities()
    assert REQUIRED <= set(names)
    assert len(names) == len(set(names))
    for name in names:
        assert isinstance(describe_identity(name), str) and describe_identity(name)


@pytest.mark.parametrize("name", list_identities())
def test_identity_holds_numerically(name):
    result = check_identity(name, n_max=6, points=10)
    assert isinstance(result, IdentityResult)
    assert result.name == name and result.mode == "numeric"
    assert result.passed, str(result)
    assert bool(result) is True
    assert 0.0 <= result.max_error <= result.tol
    assert result.n_max <= 6 and result.elapsed >= 0.0


@pytest.mark.parametrize("name", list_identities())
def test_identity_holds_symbolically(name):
    result = check_identity(name, mode="symbolic", n_max=2)
    assert result.passed, str(result)
    assert result.max_error == 0.0 and result.tol == 0.0
    assert "exact identities verified" in result.details


def test_explicit_points_including_poles():
    theta = np.array([0.0, 0.3, 1.0, 2.0, math.pi])
    for name in ("alf_pole_identity", "sh_laplacian", "alf_derivative", "sh_unsold"):
        result = check_identity(name, n_max=8, points=theta)
        assert result.passed, str(result)


def test_larger_degree_numeric():
    for name in ("alf_recurrence_degree", "sh_addition_theorem", "sh_orthonormality"):
        assert check_identity(name, n_max=20, points=8).passed


def test_n_max_cap_is_reported():
    result = check_identity("alf_derivative_fd", n_max=12, points=6)
    assert result.passed
    assert result.n_max == 8
    assert "capped" in result.details


def test_seed_reproducible():
    a = check_identity("alf_recurrence_order", n_max=5, seed=3)
    b = check_identity("alf_recurrence_order", n_max=5, seed=3)
    assert a.max_error == b.max_error


# --------------------------------------------------------------------------------------
# Broken functions are detected
# --------------------------------------------------------------------------------------


def _scale(value, factor):
    if isinstance(value, tuple):
        return tuple(factor * v for v in value)
    return factor * value


def test_wrong_negative_order_sign_detected(monkeypatch):
    original = associated_legendre_functions.associated_legendre

    def broken(n, m, /, **kw):
        value = original(n, m, **kw)
        return _scale(value, -1) if m < 0 and m % 2 else value

    monkeypatch.setattr(associated_legendre_functions, "associated_legendre", broken)
    numeric = check_identity("alf_negative_order", n_max=4)
    symbolic = check_identity("alf_negative_order", mode="symbolic", n_max=2)
    assert not numeric.passed and numeric.max_error > 0.5
    assert not symbolic.passed and symbolic.max_error > 0
    assert "first at" in symbolic.details
    # an identity that does not involve negative orders is not affected
    assert check_identity("alf_sectoral", n_max=4).passed


def test_perturbed_legendre_detected(monkeypatch):
    original = legendre_polynomials.legendre

    def broken(n, /, **kw):
        value = original(n, **kw)
        if n != 3:
            return value
        at = kw.get("at")
        if at is None:
            return value + sympy.Rational(1, 10**9) * x_sym**3
        z = np.cos(at) if kw.get("polar") else np.asarray(at, dtype=float)
        return value + 1e-9 * z**3

    monkeypatch.setattr(legendre_polynomials, "legendre", broken)
    for mode in ("numeric", "symbolic"):
        for name in ("legendre_recurrence", "legendre_rodrigues"):
            result = check_identity(name, mode=mode, n_max=4)
            assert not result.passed, (name, mode)
    numeric = check_identity("legendre_recurrence", n_max=4)
    assert "n=" in numeric.details and 1e-11 < numeric.max_error < 1e-6


def test_wrong_derivative_detected(monkeypatch):
    original = associated_legendre_functions.associated_legendre

    def broken(n, m, /, **kw):
        value = original(n, m, **kw)
        if kw.get("diff_n", 0) >= 1 and n == 3:
            return (value[0], 1.001 * value[1], *value[2:])
        return value

    monkeypatch.setattr(associated_legendre_functions, "associated_legendre", broken)
    assert not check_identity("alf_derivative", n_max=4).passed
    assert not check_identity("alf_derivative", mode="symbolic", n_max=3).passed


def test_exception_is_reported_as_failure(monkeypatch):
    def broken(*args, **kw):
        raise RuntimeError("boom")

    monkeypatch.setattr(spherical_harmonics, "spherical_harmonic", broken)
    result = check_identity("sh_unsold", n_max=3)
    assert result.passed is False
    assert result.max_error == math.inf
    assert "RuntimeError" in result.details and "boom" in result.details
    report = selfcheck(identities=["sh_unsold", "legendre_recurrence"], scipy=False)
    assert report.failed == 2 and report.passed == 2
    assert report.exit_code == 1 and not report


def test_condon_shortley_phase_detected_by_scipy(monkeypatch):
    pytest.importorskip("scipy.special")
    original = spherical_harmonics.spherical_harmonic

    def with_cs_phase(n, m, /, *args, **kw):
        return _scale(original(n, m, *args, **kw), (-1) ** m)

    monkeypatch.setattr(spherical_harmonics, "spherical_harmonic", with_cs_phase)
    results = {r.name: r for r in compare_with_scipy(n_max=4, points=8)}
    assert not results["scipy:spherical_harmonic"].passed
    assert results["scipy:legendre"].passed
    assert results["scipy:associated_legendre"].passed
    # the phase cancels in Y conj(Y): the addition theorem does not see it ...
    assert check_identity("sh_addition_theorem", n_max=4).passed
    # ... but the normalization identities (written with associated_legendre) do
    assert not check_identity("normalization_conversions", n_max=4).passed


# --------------------------------------------------------------------------------------
# Cross-checks with scipy and mpmath
# --------------------------------------------------------------------------------------


def test_compare_with_scipy():
    pytest.importorskip("scipy.special")
    results = compare_with_scipy(n_max=15, points=10)
    assert [r.name for r in results] == [
        "scipy:legendre",
        "scipy:associated_legendre",
        "scipy:spherical_harmonic",
        "scipy:real_spherical_harmonic",
    ]
    for r in results:
        assert r.mode == "scipy" and r.passed, str(r)


def test_scipy_reference_corrects_old_normalized_endpoints(monkeypatch):
    # SciPy 1.15-1.17 return unnormalized values at x = ±1 with norm=True (P_0^0 = 1
    # instead of 1/sqrt2); the reference then uses the exact endpoint values.
    from polyharmonics import checks

    class OldScipy:
        @staticmethod
        def assoc_legendre_p(n, m, x, norm=False):
            x = np.asarray(x, dtype=float)
            out = np.full(x.shape, 0.25)
            out[np.abs(x) == 1] = 1.0  # the unnormalized value, as the old versions
            return out

    x = np.array([-1.0, -0.5, 0.0, 1.0])
    monkeypatch.setattr(checks, "_scipy_version", lambda: (1, 17))
    for n, m in [(0, 0), (3, 0), (4, 0), (3, 2)]:
        got = checks._scipy_normalized_alf(OldScipy, n, m, x)
        exact = math.sqrt((2 * n + 1) / 2) if m == 0 else 0.0
        assert got[0] == exact * (-1) ** n and got[-1] == exact
        assert got[1] == got[2] == 0.25
    monkeypatch.setattr(checks, "_scipy_version", lambda: (1, 18))
    assert checks._scipy_normalized_alf(OldScipy, 0, 0, x)[0] == 1.0


def test_scipy_import_error_names_the_scipy_extra(monkeypatch):
    import sys

    from polyharmonics import accuracy, checks, quadrature

    # bypass the cache of the Lebedev rules (an earlier test may have built order 35)
    monkeypatch.setattr(quadrature, "_lebedev_xyz", quadrature._lebedev_xyz.__wrapped__)
    monkeypatch.setitem(sys.modules, "scipy", None)
    monkeypatch.setitem(sys.modules, "scipy.special", None)
    monkeypatch.setitem(sys.modules, "scipy.integrate", None)
    with pytest.raises(ImportError, match=r"polyharmonics\[scipy\]"):
        checks._scipy_special()
    with pytest.raises(ImportError, match=r"polyharmonics\[scipy\]"):
        accuracy._import_scipy_special()
    with pytest.raises(ImportError, match=r"polyharmonics\[scipy\]"):
        quadrature.gauss_legendre(5, method="scipy")
    with pytest.raises(ImportError, match=r"polyharmonics\[scipy\]"):
        quadrature.sphere_quadrature(35, rule="lebedev")


def test_compare_with_scipy_validation():
    pytest.importorskip("scipy.special")
    with pytest.raises(ValueError, match="normalization"):
        compare_with_scipy(n_max=2, normalizations=["bogus"])
    with pytest.raises(ValueError, match="n_max"):
        compare_with_scipy(n_max=-1)


def test_compare_with_mpmath():
    results = compare_with_mpmath(n_max=4, points=3)
    assert len(results) == 3
    for r in results:
        assert r.mode == "mpmath" and r.passed, str(r)


# --------------------------------------------------------------------------------------
# selfcheck and the report
# --------------------------------------------------------------------------------------


def test_selfcheck_quick_passes():
    seen = []
    report = selfcheck(callback=seen.append)
    assert isinstance(report, SelfcheckReport)
    assert report.failed == 0, str(report)
    assert report.passed == len(report) == len(seen)
    assert bool(report) and report.exit_code == 0
    assert report.quick
    modes = {r.mode for r in report}
    assert {"numeric", "symbolic"} <= modes
    names = {r.name for r in report}
    assert set(list_identities()) <= names
    for key in ("python", "numpy", "sympy", "mpmath", "polyharmonics", "scipy"):
        assert key in report.environment


def test_selfcheck_options():
    only_symbolic = selfcheck(
        identities=["legendre_recurrence", "sh_conjugation"], numeric=False, scipy=False
    )
    assert [r.mode for r in only_symbolic] == ["symbolic", "symbolic"]
    report = selfcheck(
        identities=["legendre_recurrence"], symbolic=False, n_max=5, scipy=False
    )
    assert len(report) == 1 and report.results[0].n_max == 5
    deep = selfcheck(identities=[], scipy=False, deep=True, n_max=3)
    assert [r.mode for r in deep] == ["mpmath"] * 3 and deep


def test_selfcheck_validation():
    with pytest.raises(ValueError, match="unknown identity"):
        selfcheck(identities=["nope"])
    with pytest.raises(ValueError, match="scipy"):
        selfcheck(identities=[], scipy="yes")  # type: ignore[arg-type]


def _report() -> SelfcheckReport:
    results = (
        IdentityResult(
            "legendre_recurrence", "numeric", 2.5e-16, 1e-12, True, "ok", 10, 0.01
        ),
        IdentityResult("sh_unsold", "symbolic", 0.0, 0.0, True, "4 exact", 3, 0.2),
        IdentityResult(
            "alf_negative_order", "numeric", math.inf, 1e-12, False, "raised X", 5
        ),
        IdentityResult("scipy:legendre", "scipy", math.nan, 1e-12, False, "nan", 5, 0.0),
    )
    return SelfcheckReport(results, 1.234, {"python": "3.x", "numpy": "2.x"}, quick=False)


def test_report_counts_and_protocols():
    report = _report()
    assert report.passed == 2 and report.failed == 2 and len(report) == 4
    assert [r.name for r in report.failures] == ["alf_negative_order", "scipy:legendre"]
    assert report.exit_code == 1 and not report
    assert list(report) == list(report.results)
    assert report.summary() == "2 passed, 2 failed in 1.23 s (full mode)"


def test_report_str_table():
    text = str(_report())
    lines = text.splitlines()
    assert lines[0].split() == [
        "identity",
        "mode",
        "n_max",
        "max",
        "error",
        "tol",
        "time",
        "(s)",
        "status",
    ]
    assert set(lines[1].replace(" ", "")) == {"-"}
    assert any(
        "legendre_recurrence" in ln and "2.50e-16" in ln and ln.endswith("ok")
        for ln in lines
    )
    assert any(
        "alf_negative_order" in ln and "inf" in ln and ln.endswith("FAIL") for ln in lines
    )
    assert "2 passed, 2 failed" in text
    assert "FAILED alf_negative_order [numeric]: raised X" in text
    assert "environment: python 3.x, numpy 2.x" in text


def test_report_markdown():
    md = _report().to_markdown()
    assert md.startswith(
        "| identity | mode | n_max | max error | tol | time (s) | status |"
    )
    assert (
        "| `legendre_recurrence` | numeric | 10 | 2.50e-16 | 1.00e-12 | 0.01 | ok |" in md
    )
    assert "**FAIL**" in md
    assert "**2 passed, 2 failed in 1.23 s (full mode)**" in md
    assert "- `alf_negative_order` (numeric): raised X" in md
    assert "| numpy | 2.x |" in md


def test_report_to_dict_is_json():
    data = _report().to_dict()
    text = json.dumps(data)
    back = json.loads(text)
    assert back["passed"] == 2 and back["failed"] == 2 and back["quick"] is False
    assert back["results"][2]["max_error"] == "inf"
    assert back["results"][3]["max_error"] == "nan"
    assert back["results"][0]["max_error"] == pytest.approx(2.5e-16)


def test_identity_result_str():
    ok = IdentityResult("sh_unsold", "numeric", 1e-15, 1e-12, True, "worst at n=3", 5, 0.1)
    assert str(ok) == (
        "sh_unsold [numeric, n <= 5]: max error 1.00e-15 (tol 1.00e-12) passed"
        " - worst at n=3"
    )
    bad = IdentityResult("sh_unsold", "symbolic", 0.5, 0.0, False)
    assert "FAILED" in str(bad) and not bad


# --------------------------------------------------------------------------------------
# Input validation
# --------------------------------------------------------------------------------------


def test_check_identity_validation():
    with pytest.raises(ValueError, match="unknown identity"):
        check_identity("not_an_identity")
    with pytest.raises(ValueError, match="mode"):
        check_identity("sh_unsold", mode="exact")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="n_max"):
        check_identity("sh_unsold", n_max=-1)
    with pytest.raises(TypeError):
        check_identity("sh_unsold", n_max=2.5)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="tol"):
        check_identity("sh_unsold", tol=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="tol"):
        check_identity("sh_unsold", tol=-1.0)
    with pytest.raises(ValueError, match="points"):
        check_identity("sh_unsold", points=0)
    with pytest.raises(TypeError, match="bool"):
        check_identity("sh_unsold", points=True)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="bool"):
        check_identity("sh_unsold", points=[True, False])
    with pytest.raises(ValueError, match="away from the poles"):
        check_identity("alf_derivative_fd", points=[0.0, math.pi])
    with pytest.raises(ValueError, match="polar angles"):
        check_identity("sh_unsold", points=[0.5, 4.0])
    with pytest.raises(ValueError):
        describe_identity("nope")


def test_user_tolerance():
    strict = check_identity("sh_addition_theorem", n_max=10, tol=0.0)
    assert strict.tol == 0.0 and not strict.passed  # rounding errors are not zero
    loose = check_identity("sh_addition_theorem", n_max=10, tol=1e-8)
    assert loose.passed and loose.tol == 1e-8


# --------------------------------------------------------------------------------------
# Regressions: small values, few points, large degrees, poles, empty runs
# --------------------------------------------------------------------------------------


def _flush_small(value, threshold=5e-13):
    """Zero the array values below ``threshold`` times the largest (a lost tail).

    The default is below the tolerance 1e-12, so a measure relative to the largest
    value cannot see the loss.
    """
    if isinstance(value, tuple):
        return tuple(_flush_small(v, threshold) for v in value)
    if isinstance(value, np.ndarray) and value.dtype.kind in "fc" and value.size > 1:
        value = value.copy()
        value[np.abs(value) < threshold * np.max(np.abs(value))] = 0
    return value


def _patch_flush(monkeypatch):
    alf = associated_legendre_functions.associated_legendre
    sh = spherical_harmonics.spherical_harmonic
    monkeypatch.setattr(
        associated_legendre_functions,
        "associated_legendre",
        lambda *a, **k: _flush_small(alf(*a, **k)),
    )
    monkeypatch.setattr(
        spherical_harmonics, "spherical_harmonic", lambda *a, **k: _flush_small(sh(*a, **k))
    )


def test_lost_small_values_detected(monkeypatch):
    # an underflow-like regression: values near the poles, far below the peak, become 0;
    # the global max-over-points measure cannot see it, the pointwise tail check does
    _patch_flush(monkeypatch)
    for name in ("alf_sectoral", "evaluation_consistency"):
        result = check_identity(name, n_max=20)
        assert not result.passed and result.max_error > 1e-3, str(result)


def test_lost_small_values_detected_by_scipy(monkeypatch):
    pytest.importorskip("scipy.special")
    _patch_flush(monkeypatch)
    # One normalization: the detection is the pointwise tail check, the same for all
    # four (test_compare_with_scipy covers them), and a failure here implies a failure
    # of the comparison over every normalization (the worst case over a superset).
    results = {
        r.name: r
        for r in compare_with_scipy(n_max=20, points=4, normalizations=("orthonormal",))
    }
    assert not results["scipy:associated_legendre"].passed
    assert not results["scipy:spherical_harmonic"].passed
    assert results["scipy:legendre"].passed


def test_default_points_include_near_pole_angles():
    theta = checks._theta_points(None, np.random.default_rng(0))
    assert theta.size == 16
    assert list(theta[:5]) == [0.0, math.pi, 0.05, 0.2, math.pi - 0.1]
    assert checks._theta_points(1, np.random.default_rng(0)).size == 6


def test_single_point_near_a_root_is_not_a_false_failure():
    # the measure is relative to the size of the function, not to its value at the
    # (few) points: near a root that would be an ill-conditioned pointwise error
    nodes = np.polynomial.legendre.leggauss(40)[0]
    theta = float(np.arccos(nodes[7])) + 1e-9
    assert check_identity("legendre_rodrigues", n_max=40, points=[theta]).passed


def test_single_point_near_a_root_scipy():
    # Degree 20 (each degree up to n_max is compared): a measure relative to the values
    # at the given point alone would still fail here (errors ~1e-8), as at degree 40.
    pytest.importorskip("scipy.special")
    nodes = np.polynomial.legendre.leggauss(20)[0]
    theta = float(np.arccos(nodes[7])) + 1e-9
    results = compare_with_scipy(n_max=20, points=[theta], normalizations=("orthonormal",))
    assert all(results), [str(r) for r in results]


def test_few_points_scipy():
    pytest.importorskip("scipy.special")
    for seed in range(2):
        results = compare_with_scipy(
            n_max=20, points=1, seed=seed, normalizations=("orthonormal",)
        )
        assert all(results), [str(r) for r in results]


def test_normalization_factors_at_large_degree():
    # (n+m)! exceeds the float range from n + m = 171; the factors themselves do not
    mpmath = pytest.importorskip("mpmath")
    with mpmath.workdps(40):
        for n in (86, 120, 150):
            for m in (-n, -n + 3, 0, n // 2, n):
                r = mpmath.factorial(n - m) / mpmath.factorial(n + m)
                ortho = mpmath.sqrt((2 * n + 1) * r / (4 * mpmath.pi))
                got = checks._harmonic_factor(n, m, "orthonormal")
                if ortho > 1e308:
                    assert got == math.inf
                else:
                    assert got == pytest.approx(float(ortho), rel=1e-15)
                a = abs(m)
                ra = mpmath.factorial(n - a) / mpmath.factorial(n + a)
                schmidt = mpmath.sqrt((1 if m == 0 else 2) * ra)
                got = checks._real_factor(n, m, "schmidt")
                assert got == pytest.approx(float(schmidt), rel=1e-15)
                assert checks._factor(
                    "legendre", n, m, "4pi", relative_to="orthonormal"
                ) == pytest.approx(2.0 if m else math.sqrt(2.0), rel=1e-15)


def test_scipy_reference_at_large_degree():
    special = pytest.importorskip("scipy.special")
    theta = np.array([0.3, 1.2, 2.0])
    phi = np.array([0.1, 2.0, 4.0])
    for function in (
        "associated_legendre",
        "spherical_harmonic",
        "real_spherical_harmonic",
    ):
        for norm in ("orthonormal", "4pi", "schmidt"):
            ref, env, _ = checks._scipy_reference(
                special, function, 90, -90, theta, phi, norm
            )
            assert np.all(np.isfinite(ref)) and np.all(env > 0)
            if function == "associated_legendre":
                got = associated_legendre_functions.associated_legendre(
                    90, -90, at=theta, polar=True, normalization=norm
                )
            elif function == "spherical_harmonic":
                got = spherical_harmonics.spherical_harmonic(
                    90, -90, theta, phi, normalization=norm
                )
            else:
                got = spherical_harmonics.real_spherical_harmonic(
                    90, -90, theta, phi, normalization=norm
                )
            np.testing.assert_allclose(got, ref, rtol=1e-12)


def test_scipy_failure_is_not_a_library_failure(monkeypatch):
    special = pytest.importorskip("scipy.special")

    def broken(*args, **kw):
        raise FloatingPointError("reference bug")

    monkeypatch.setattr(special, "sph_harm_y", broken)
    with pytest.raises(FloatingPointError, match="reference bug"):
        compare_with_scipy(n_max=2, points=3)


def test_library_crash_in_scipy_comparison(monkeypatch):
    pytest.importorskip("scipy.special")

    def broken(*args, **kw):
        raise RuntimeError("boom")

    monkeypatch.setattr(spherical_harmonics, "spherical_harmonic", broken)
    results = {r.name: r for r in compare_with_scipy(n_max=2, points=3)}
    bad = results["scipy:spherical_harmonic"]
    assert not bad.passed and bad.max_error == math.inf and "boom" in bad.details
    assert results["scipy:associated_legendre"].passed


def test_mpmath_at_the_poles():
    # mpmath.legenp is singular at x = +-1 for m != 0; the known values are used there
    results = compare_with_mpmath(n_max=3, points=[0.0, math.pi, 1.0])
    assert all(results), [str(r) for r in results]


def test_validation_of_empty_runs():
    with pytest.raises(ValueError, match="n_max"):
        compare_with_mpmath(n_max=-3)
    with pytest.raises(TypeError, match="bool"):
        compare_with_mpmath(points=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="nothing to check"):
        selfcheck(numeric=False, symbolic=False, scipy=False)
    with pytest.raises(ValueError, match="nothing to check"):
        selfcheck(identities=[], scipy=False)
