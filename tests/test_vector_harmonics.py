"""Tests of polyharmonics.vector_harmonics (vector spherical harmonics)."""

from __future__ import annotations

import inspect
import math

import numpy as np
import pytest
from sympy import Matrix
from sympy import lambdify as sympy_lambdify

from polyharmonics.quadrature import sphere_quadrature
from polyharmonics.spherical_harmonics import spherical_harmonic
from polyharmonics.symbols import phi as PHI
from polyharmonics.symbols import th as TH
from polyharmonics.vector_harmonics import (
    surface_curl,
    surface_divergence,
    vector_harmonic_squared_norm,
    vector_spherical_harmonic,
)

# Most of the time of lambdify goes into writing the expression into the docstring of
# the function it returns: skip it where sympy allows (docstring_limit, sympy >= 1.13).
_NO_DOCSTRING = (
    {"docstring_limit": 0}
    if "docstring_limit" in inspect.signature(sympy_lambdify).parameters
    else {}
)


def lambdify(args, expr, modules):
    """``sympy.lambdify`` without the docstring of the generated function."""
    return sympy_lambdify(args, expr, modules, **_NO_DOCSTRING)


def VSH(n, m, *angles, kind="Y", **options):
    """Test shorthand: ``kind`` (required by the public function) defaults to "Y"."""
    return vector_spherical_harmonic(n, m, kind, *angles, **options)


RNG = np.random.default_rng(12345)
# Interior points (away from the poles, where 1/sin θ references are fine).
TH_IN = RNG.uniform(0.2, math.pi - 0.2, 40)
PHI_IN = RNG.uniform(0.0, 2 * math.pi, 40)


def _rhat(th, phi):
    return np.stack(
        [np.sin(th) * np.cos(phi), np.sin(th) * np.sin(phi), np.cos(th) * np.ones_like(phi)]
    )


def _gram(fields, rule):
    """Gram matrix ``∫ F_i · conj(F_j) dΩ`` of a list of (3, N) arrays."""
    stack = np.stack(fields)  # (k, 3, N)
    return np.einsum("icn,jcn,n->ij", stack, np.conj(stack), rule.weights)


# --------------------------------------------------------------------------- #
# Orthogonality
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("normalization", ["orthonormal", "unit"])
def test_gram_matrix_y_psi_phi(real, normalization):
    L = 5
    rule = sphere_quadrature(2 * L + 2)
    fields, expected = [], []
    for kind in ("Y", "Psi", "Phi"):
        for n in range(L + 1):
            for m in range(-n, n + 1):
                fields.append(
                    VSH(
                        n,
                        m,
                        rule.theta,
                        rule.phi,
                        kind=kind,
                        basis="cartesian",
                        normalization=normalization,
                        real=real,
                    )
                )
                if kind == "Y":
                    expected.append(1.0)
                elif n == 0:
                    expected.append(0.0)
                else:
                    expected.append(1.0 if normalization == "unit" else n * (n + 1.0))
    gram = _gram(fields, rule)
    np.testing.assert_allclose(gram, np.diag(expected), atol=1e-12)


def test_psi_phi_not_pointwise_orthogonal_but_orthogonal_on_sphere():
    # Ψ·conj(Φ) is not zero pointwise for complex fields; only its integral vanishes.
    rule = sphere_quadrature(10)
    psi = VSH(3, 2, rule.theta, rule.phi, kind="Psi", basis="cartesian")
    phi_f = VSH(3, 2, rule.theta, rule.phi, kind="Phi", basis="cartesian")
    pointwise = np.sum(psi * np.conj(phi_f), axis=0)
    assert np.max(np.abs(pointwise)) > 0.1
    assert abs(rule.integrate(pointwise)) < 1e-12


def test_hill_v_w_x_orthonormal():
    L = 4
    rule = sphere_quadrature(2 * L + 2)
    fields = []
    for n in range(L + 1):
        for m in range(-n, n + 1):
            for kind in ("V", "W", "Phi"):
                if n == 0 and kind != "V":
                    continue
                fields.append(
                    VSH(
                        n,
                        m,
                        rule.theta,
                        rule.phi,
                        kind=kind,
                        basis="cartesian",
                        normalization="unit",
                    )
                )
    gram = _gram(fields, rule)
    np.testing.assert_allclose(gram, np.eye(len(fields)), atol=1e-12)


@pytest.mark.parametrize("kind", ["Y", "Psi", "Phi", "V", "W"])
@pytest.mark.parametrize("normalization", ["orthonormal", "unit"])
def test_squared_norm_helper_matches_quadrature(kind, normalization):
    rule = sphere_quadrature(14)
    for n in range(5):
        for m in (-n, 0, n):
            f = VSH(n, m, rule.theta, rule.phi, kind=kind, normalization=normalization)
            value = rule.integrate(np.sum(np.abs(f) ** 2, axis=0))
            expected = float(
                vector_harmonic_squared_norm(n, kind=kind, normalization=normalization)
            )
            assert value == pytest.approx(expected, abs=1e-12)


# --------------------------------------------------------------------------- #
# Independent references
# --------------------------------------------------------------------------- #


def test_psi_against_scipy_gradient():
    special = pytest.importorskip("scipy.special")
    for n in range(9):
        for m in range(-n, n + 1):
            _, grad = special.sph_harm_y(n, m, TH_IN, PHI_IN, diff_n=1)
            sign = (-1) ** m  # library Y = (-1)^m scipy Y
            psi = VSH(n, m, TH_IN, PHI_IN, kind="Psi")
            np.testing.assert_allclose(psi[0], 0, atol=0)
            np.testing.assert_allclose(psi[1], sign * grad[..., 0], atol=1e-12, rtol=1e-11)
            np.testing.assert_allclose(
                psi[2], sign * grad[..., 1] / np.sin(TH_IN), atol=1e-12, rtol=1e-11
            )
            # Barrera et al. use the Condon-Shortley harmonics: csphase=True.
            barrera = VSH(n, m, TH_IN, PHI_IN, kind="Psi", csphase=True)
            np.testing.assert_allclose(barrera[1], grad[..., 0], atol=1e-12, rtol=1e-11)


def test_closed_forms_degree_one():
    c = math.sqrt(3 / (4 * math.pi))
    th, ph = TH_IN, PHI_IN
    rhat = _rhat(th, ph)
    zhat = np.array([0.0, 0.0, 1.0])[:, None]
    # Ψ_1^0 = c (ẑ - cos θ r̂), Φ_1^0 = r̂ × Ψ_1^0 = c ẑ × r̂ ... = -c sin θ e_φ.
    psi10 = VSH(1, 0, th, ph, kind="Psi", basis="cartesian", real=True)
    np.testing.assert_allclose(psi10, c * (zhat - np.cos(th) * rhat), atol=1e-14)
    phi10 = VSH(1, 0, th, ph, kind="Phi", basis="cartesian", real=True)
    e_phi = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)])
    np.testing.assert_allclose(phi10, -c * np.sin(th) * e_phi, atol=1e-14)
    # Real S_1^1 = c x, so Ψ = c (x̂ - x r̂) and Φ = r̂ × x̂ c.
    xhat = np.array([1.0, 0.0, 0.0])[:, None]
    psi11 = VSH(1, 1, th, ph, kind="Psi", basis="cartesian", real=True)
    np.testing.assert_allclose(psi11, c * (xhat - rhat[0] * rhat), atol=1e-14)
    phi11 = VSH(1, 1, th, ph, kind="Phi", basis="cartesian", real=True)
    np.testing.assert_allclose(
        phi11, c * np.cross(rhat, np.broadcast_to(xhat, rhat.shape), axis=0), atol=1e-14
    )


@pytest.mark.parametrize("n", [1, 2, 5, 12, 30])
def test_vector_unsold_theorem(n):
    # Σ_m |Ψ_n^m|² = Σ_m |Φ_n^m|² = n(n+1)(2n+1)/(4π), also at the poles.
    th = np.concatenate([[0.0, math.pi], TH_IN])
    ph = np.concatenate([[0.3, 1.7], PHI_IN])
    expected = n * (n + 1) * (2 * n + 1) / (4 * math.pi)
    for kind in ("Psi", "Phi"):
        total = sum(
            np.sum(np.abs(VSH(n, m, th, ph, kind=kind)) ** 2, axis=0)
            for m in range(-n, n + 1)
        )
        np.testing.assert_allclose(total, expected, rtol=1e-12)


def test_solid_harmonic_gradients_give_hill_v_w():
    # ∇(r^n Y) = sqrt(n(2n+1)) r^{n-1} W and ∇(r^{-n-1} Y) = sqrt((n+1)(2n+1)) r^{-n-2} V,
    # with the gradients taken by central differences in Cartesian coordinates.
    h = 1e-5
    pts = _rhat(TH_IN[:10], PHI_IN[:10]) * 1.3  # r = 1.3

    def solid(n, m, xyz, power):
        r = np.linalg.norm(xyz, axis=0)
        th = np.arccos(np.clip(xyz[2] / r, -1, 1))
        ph = np.arctan2(xyz[1], xyz[0])
        return r**power * spherical_harmonic(n, m, th, ph)

    r = 1.3
    for n, m in [(1, 0), (2, 1), (3, -2), (4, 4)]:
        for kind, power, scale in [
            ("W", n, math.sqrt(n * (2 * n + 1)) * r ** (n - 1)),
            ("V", -n - 1, math.sqrt((n + 1) * (2 * n + 1)) * r ** (-n - 2)),
        ]:
            grad = np.empty((3, pts.shape[1]), dtype=complex)
            for axis in range(3):
                step = np.zeros((3, 1))
                step[axis] = h
                grad[axis] = (
                    solid(n, m, pts + step, power) - solid(n, m, pts - step, power)
                ) / (2 * h)
            field = VSH(n, m, TH_IN[:10], PHI_IN[:10], kind=kind, basis="cartesian")
            np.testing.assert_allclose(grad, scale * field, atol=1e-8)


# --------------------------------------------------------------------------- #
# Relations between the fields
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("real", [False, True])
def test_phi_is_rhat_cross_psi(real):
    rhat = _rhat(TH_IN, PHI_IN)
    for n, m in [(1, 1), (3, -2), (6, 4), (10, -7)]:
        psi = VSH(n, m, TH_IN, PHI_IN, kind="Psi", basis="cartesian", real=real)
        phi_f = VSH(n, m, TH_IN, PHI_IN, kind="Phi", basis="cartesian", real=real)
        np.testing.assert_allclose(phi_f, np.cross(rhat, psi, axis=0), atol=1e-13)
        # Tangential and the same length.
        np.testing.assert_allclose(np.sum(rhat * psi, axis=0), 0, atol=1e-13)
        np.testing.assert_allclose(
            np.linalg.norm(phi_f, axis=0), np.linalg.norm(psi, axis=0), atol=1e-13
        )


def test_y_is_radial():
    y = VSH(4, 3, TH_IN, PHI_IN, kind="Y", basis="cartesian")
    scalar = spherical_harmonic(4, 3, TH_IN, PHI_IN)
    np.testing.assert_allclose(y, scalar * _rhat(TH_IN, PHI_IN), atol=1e-14)


@pytest.mark.parametrize("kind", ["Y", "Psi", "Phi", "V", "W"])
def test_negative_order_conjugation(kind):
    for n in range(1, 6):
        for m in range(1, n + 1):
            pos = VSH(n, m, TH_IN, PHI_IN, kind=kind, basis="cartesian")
            neg = VSH(n, -m, TH_IN, PHI_IN, kind=kind, basis="cartesian")
            np.testing.assert_allclose(neg, (-1) ** m * np.conj(pos), atol=1e-13)


def test_csphase_and_unit_scaling():
    for n, m in [(2, 1), (3, -3), (5, 2)]:
        base = VSH(n, m, TH_IN, PHI_IN, kind="Phi")
        cs = VSH(n, m, TH_IN, PHI_IN, kind="Phi", csphase=True)
        unit = VSH(n, m, TH_IN, PHI_IN, kind="Phi", normalization="unit")
        np.testing.assert_allclose(cs, (-1) ** m * base, atol=1e-14)
        np.testing.assert_allclose(unit * math.sqrt(n * (n + 1)), base, atol=1e-13)


def test_real_fields_from_real_harmonics():
    # The real fields are the combinations sqrt2 Re / sqrt2 Im of the complex ones.
    for n, m in [(2, 1), (3, -2), (4, 0)]:
        a = abs(m)
        real_field = VSH(n, m, TH_IN, PHI_IN, kind="Psi", real=True)
        complex_field = VSH(n, a, TH_IN, PHI_IN, kind="Psi")
        if m > 0:
            ref = math.sqrt(2) * complex_field.real
        elif m < 0:
            ref = math.sqrt(2) * complex_field.imag
        else:
            ref = complex_field.real
        assert real_field.dtype == np.float64
        np.testing.assert_allclose(real_field, ref, atol=1e-13)


# --------------------------------------------------------------------------- #
# Poles, degenerate degrees, shapes
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("pole", [0.0, math.pi])
@pytest.mark.parametrize("kind", ["Y", "Psi", "Phi", "V", "W"])
def test_poles_single_valued_and_finite(pole, kind):
    phis = np.linspace(0.0, 2 * math.pi, 7, endpoint=False)
    for n in range(7):
        for m in range(-n, n + 1):
            field = VSH(n, m, pole, phis, kind=kind, basis="cartesian")
            assert np.all(np.isfinite(field))
            np.testing.assert_allclose(
                field, np.broadcast_to(field[:, :1], field.shape), atol=1e-13
            )
            if kind in ("Psi", "Phi") and abs(m) != 1:
                np.testing.assert_allclose(field, 0, atol=1e-13)


def test_pole_value_degree_one():
    # Ψ_1^1 at the north pole: from Y_1^1 = sqrt(3/8π) sin θ e^{iφ} (no CS phase),
    # r∇Y = sqrt(3/8π) (x̂ + iŷ) at θ = 0.
    c = math.sqrt(3 / (8 * math.pi))
    psi = VSH(1, 1, 0.0, 1.234, kind="Psi", basis="cartesian")
    np.testing.assert_allclose(psi, c * np.array([1, 1j, 0]), atol=1e-15)
    psi_south = VSH(1, 1, math.pi, 1.234, kind="Psi", basis="cartesian")
    np.testing.assert_allclose(psi_south, c * np.array([1, 1j, 0]), atol=1e-15)


@pytest.mark.parametrize("normalization", ["orthonormal", "unit"])
def test_degree_zero_and_out_of_range(normalization):
    for kind in ("Psi", "Phi", "W"):
        f = VSH(0, 0, TH_IN, PHI_IN, kind=kind, normalization=normalization)
        assert np.all(f == 0)
        sym = VSH(0, 0, kind=kind, normalization=normalization)
        assert sym == Matrix([0, 0, 0])
    v00 = VSH(0, 0, TH_IN, PHI_IN, kind="V", basis="cartesian")
    y00 = 1 / (2 * math.sqrt(math.pi))
    np.testing.assert_allclose(v00, -y00 * _rhat(TH_IN, PHI_IN), atol=1e-15)
    for kind in ("Y", "Psi", "Phi", "V", "W"):
        assert np.all(VSH(2, 3, TH_IN, PHI_IN, kind=kind, normalization=normalization) == 0)
        assert VSH(2, -3, kind=kind) == Matrix([0, 0, 0])


def test_shapes_and_dtypes():
    scalar = VSH(2, 1, 0.5, 0.25, kind="Psi")
    assert scalar.shape == (3,) and scalar.dtype == np.complex128
    th = np.linspace(0, math.pi, 4)[:, None]
    ph = np.linspace(0, 2 * math.pi, 5)[None, :]
    grid = VSH(3, -1, th, ph, kind="Phi", basis="cartesian", real=True)
    assert grid.shape == (3, 4, 5) and grid.dtype == np.float64
    alias = VSH(3, -1, theta=th, phi=ph, kind="Phi", basis="cartesian", real=True)
    np.testing.assert_array_equal(alias, grid)


# --------------------------------------------------------------------------- #
# Symbolic paths
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("basis", ["spherical", "cartesian"])
@pytest.mark.parametrize("real", [False, True])
def test_symbolic_matches_numeric(basis, real):
    th, ph = TH_IN[:8], PHI_IN[:8]
    for kind in ("Y", "Psi", "Phi", "V", "W"):
        for n in range(4):
            for m in range(-n, n + 1):
                expr = VSH(n, m, kind=kind, basis=basis, real=real, normalization="unit")
                assert isinstance(expr, Matrix) and expr.shape == (3, 1)
                f = lambdify((TH, PHI), list(expr), "numpy")
                sym_vals = np.array(
                    [
                        np.broadcast_to(np.asarray(v, dtype=complex), th.shape)
                        for v in f(th, ph)
                    ]
                )
                num = VSH(
                    n, m, th, ph, kind=kind, basis=basis, real=real, normalization="unit"
                )
                np.testing.assert_allclose(sym_vals, num, atol=1e-13)


def test_symbolic_divergence_and_curl_identities():
    th, ph = TH_IN[:8], PHI_IN[:8]

    def evaluate(expr):
        return np.broadcast_to(
            np.asarray(lambdify((TH, PHI), expr, "numpy")(th, ph), dtype=complex), th.shape
        )

    for n in range(4):
        for m in range(-n, n + 1):
            y = evaluate(VSH(n, m)[0])
            psi = VSH(n, m, kind="Psi")
            phi_f = VSH(n, m, kind="Phi")
            lam = -n * (n + 1)
            np.testing.assert_allclose(
                evaluate(surface_divergence(psi)), lam * y, atol=1e-12
            )
            np.testing.assert_allclose(evaluate(surface_divergence(phi_f)), 0, atol=1e-12)
            np.testing.assert_allclose(evaluate(surface_curl(phi_f)), lam * y, atol=1e-12)
            np.testing.assert_allclose(evaluate(surface_curl(psi)), 0, atol=1e-12)
            # Tangential 2-tuples are accepted too.
            np.testing.assert_allclose(
                evaluate(surface_divergence((psi[1], psi[2]))), lam * y, atol=1e-12
            )


@pytest.mark.parametrize("n,m", [(7, 3), (9, -5)])
def test_numeric_divergence_by_finite_differences(n, m):
    # ∇_S·Ψ = -n(n+1) Y and r̂·(∇_S×Φ) = -n(n+1) Y, by central differences of the
    # numeric spherical components.
    h = 1e-5
    th, ph = TH_IN, PHI_IN
    y = spherical_harmonic(n, m, th, ph)

    def comp(kind, i, t, p):
        return VSH(n, m, t, p, kind=kind)[i]

    div_psi = (
        np.sin(th + h) * comp("Psi", 1, th + h, ph)
        - np.sin(th - h) * comp("Psi", 1, th - h, ph)
    ) / (2 * h) + (comp("Psi", 2, th, ph + h) - comp("Psi", 2, th, ph - h)) / (2 * h)
    div_psi /= np.sin(th)
    np.testing.assert_allclose(div_psi, -n * (n + 1) * y, atol=1e-7)
    curl_phi = (
        np.sin(th + h) * comp("Phi", 2, th + h, ph)
        - np.sin(th - h) * comp("Phi", 2, th - h, ph)
    ) / (2 * h) - (comp("Phi", 1, th, ph + h) - comp("Phi", 1, th, ph - h)) / (2 * h)
    curl_phi /= np.sin(th)
    np.testing.assert_allclose(curl_phi, -n * (n + 1) * y, atol=1e-7)


# --------------------------------------------------------------------------- #
# Validation
# --------------------------------------------------------------------------- #


def test_validation_errors():
    with pytest.raises(ValueError, match="kind"):
        VSH(1, 0, kind="X")
    with pytest.raises(ValueError, match="basis"):
        VSH(1, 0, basis="polar")
    with pytest.raises(ValueError, match="normalization"):
        VSH(1, 0, normalization="schmidt")
    with pytest.raises(TypeError):
        VSH(1, 0, 0.1, 0.2, theta=0.1)
    with pytest.raises(ValueError, match="both"):
        VSH(1, 0, 0.1)
    with pytest.raises(ValueError):
        VSH(-1, 0)
    with pytest.raises(TypeError):
        VSH(1.0, 0)
    with pytest.raises(TypeError):
        VSH(1, 0, real=1)
    with pytest.raises(ValueError, match="broadcastable"):
        VSH(1, 0, [0.1, 0.2], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError, match="components"):
        surface_divergence([TH])
    with pytest.raises(ValueError, match="kind"):
        vector_harmonic_squared_norm(1, kind="Q")


# --------------------------------------------------------------------------- #
# Public signature (roadmap B2: ``vector_spherical_harmonic(n, m, /, kind, th, phi)``)
# --------------------------------------------------------------------------- #


def test_signature_kind_is_required_and_precedes_the_angles():
    import inspect

    import polyharmonics.vector_harmonics as vh

    assert not hasattr(vh, "vector_spherical_harmonics")
    params = inspect.signature(vector_spherical_harmonic).parameters
    names = list(params)
    assert names[:5] == ["n", "m", "kind", "th", "phi"]
    assert params["n"].kind is inspect.Parameter.POSITIONAL_ONLY
    assert params["m"].kind is inspect.Parameter.POSITIONAL_ONLY
    assert params["kind"].kind is inspect.Parameter.POSITIONAL_OR_KEYWORD
    assert params["kind"].default is inspect.Parameter.empty
    with pytest.raises(TypeError):
        vector_spherical_harmonic(1, 0)  # kind is required
    # Positional and keyword kind give the same field, symbolic and numeric.
    assert vector_spherical_harmonic(2, 1, "Phi") == vector_spherical_harmonic(
        2, 1, kind="Phi"
    )
    np.testing.assert_array_equal(
        vector_spherical_harmonic(2, 1, "Psi", TH_IN, PHI_IN),
        vector_spherical_harmonic(2, 1, kind="Psi", th=TH_IN, phi=PHI_IN),
    )
    np.testing.assert_array_equal(
        vector_spherical_harmonic(2, 1, "Psi", theta=TH_IN, phi=PHI_IN),
        vector_spherical_harmonic(2, 1, "Psi", TH_IN, PHI_IN),
    )


def test_symbolic_field_unpacks_like_a_tuple():
    # The roadmap sketches a 3-tuple; the 3x1 Matrix unpacks the same way.
    f_r, f_t, f_p = vector_spherical_harmonic(1, 0, "Psi")
    assert f_r == 0 and f_p == 0
    t = 0.7
    expected = -math.sqrt(3 / (4 * math.pi)) * math.sin(t)  # dY_1^0/dθ
    assert abs(float(f_t.subs(TH, t)) - expected) < 1e-14
    assert len(tuple(vector_spherical_harmonic(3, -2, "W", basis="cartesian"))) == 3
