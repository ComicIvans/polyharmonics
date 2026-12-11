"""Tests of polyharmonics.applications (angular momentum, boundary value problems,
multipoles, plane waves and hydrogen-like orbitals).

The references are independent of the implementation: sympy's own ``Ynm`` (with the
Condon-Shortley phase) and ``sympy.physics.quantum.spin`` for the angular momentum,
``sympy.physics.hydrogen`` for the orbitals, scipy's ``sph_harm_y`` for the multipole
moments in Jackson's convention, closed-form harmonic functions (``1/|x - x0|``), the
Laplacian written out in spherical coordinates, finite differences, direct Coulomb
sums and ``exp(i k·x)``.
"""

from __future__ import annotations

import cmath
import math
import sys

import numpy as np
import pytest
import sympy
from sympy import Ynm, cos, exp, lambdify, sin, sqrt
from sympy.physics.hydrogen import Psi_nlm, R_nl
from sympy.physics.quantum.constants import hbar
from sympy.physics.quantum.represent import represent
from sympy.physics.quantum.spin import Jminus, Jplus, Jx, Jy, Jz

from polyharmonics import real_spherical_harmonic, spherical_harmonic
from polyharmonics.applications import (
    _spherical_jn,
    angular_momentum,
    angular_momentum_matrix,
    dirichlet_ball,
    heat_sphere,
    hydrogen_energy,
    hydrogen_orbital,
    hydrogen_radial,
    inverse_distance_expansion,
    k,
    ladder_coefficient,
    laplace_beltrami,
    multipole_moments,
    multipole_potential,
    orbital_label,
    phi_p,
    plane_wave_expansion,
    poisson_integral,
    r,
    r_p,
    t,
    th_p,
)
from polyharmonics.expansion import SHCoeffs
from polyharmonics.harmonic_polynomials import X, Y, Z, solid_harmonic
from polyharmonics.quadrature import sphere_quadrature
from polyharmonics.symbols import phi, th

RNG = np.random.default_rng(20261210)
# Random angles away from the poles (cot θ is singular there).
ANGLES = [
    (float(a), float(b))
    for a, b in zip(RNG.uniform(0.3, 2.8, 4), RNG.uniform(0, 6.2, 4), strict=True)
]


def _values(expr, points=ANGLES):
    """Numeric values of a sympy expression in θ and φ at the angle pairs."""
    pts = np.array(points)
    function = lambdify((th, phi), expr, "numpy")
    return np.asarray(function(pts[:, 0], pts[:, 1]), dtype=complex) * np.ones(len(pts))


def _spherical_laplacian(u):
    """The Laplacian in spherical coordinates (r, θ, φ), written out."""
    return (
        sympy.diff(r**2 * sympy.diff(u, r), r) / r**2
        + sympy.diff(sin(th) * sympy.diff(u, th), th) / (r**2 * sin(th))
        + sympy.diff(u, phi, 2) / (r**2 * sin(th) ** 2)
    )


def _surface_laplacian(u):
    return (
        sympy.diff(sin(th) * sympy.diff(u, th), th) / sin(th)
        + sympy.diff(u, phi, 2) / sin(th) ** 2
    )


# --- angular momentum -------------------------------------------------------------------


@pytest.mark.parametrize("n", [1, 2, 3])
def test_ladder_operators_on_sympy_condon_shortley_harmonics(n):
    """The operators reproduce the textbook (+sqrt) constants on sympy's Ynm."""
    for m in range(-n, n + 1):
        y_cs = Ynm(n, m, th, phi).expand(func=True)
        for op, step in (("L+", 1), ("L-", -1)):
            if abs(m + step) > n:
                continue
            target = Ynm(n, m + step, th, phi).expand(func=True)
            expected = sympy.sqrt((n - step * m) * (n + step * m + 1))
            got = angular_momentum(y_cs, op, simplify=False)
            np.testing.assert_allclose(
                _values(got), complex(expected) * _values(target), atol=1e-12
            )


@pytest.mark.parametrize("n", [1, 2, 3])
def test_ladder_operators_on_library_harmonics_have_minus_sign(n):
    for m in range(-n, n + 1):
        y = spherical_harmonic(n, m)
        for op, step in (("L+", 1), ("L-", -1)):
            got = angular_momentum(y, op, simplify=False)
            if abs(m + step) > n:
                np.testing.assert_allclose(_values(got), 0, atol=1e-12)
                continue
            c = ladder_coefficient(n, m, op)
            assert c == -sympy.sqrt((n - step * m) * (n + step * m + 1))
            assert ladder_coefficient(n, m, op, csphase=True) == -c
            target = spherical_harmonic(n, m + step)
            np.testing.assert_allclose(
                _values(got), complex(c) * _values(target), atol=1e-12
            )
            # The csphase=True harmonics are scipy's/sympy's: + sign.
            got_cs = angular_momentum(spherical_harmonic(n, m, csphase=True), op)
            target_cs = spherical_harmonic(n, m + step, csphase=True)
            np.testing.assert_allclose(
                _values(got_cs), -complex(c) * _values(target_cs), atol=1e-12
            )


def test_simplified_ladder_results_are_exact():
    assert (
        sympy.simplify(
            angular_momentum(spherical_harmonic(2, 1), "L+") + 2 * spherical_harmonic(2, 2)
        )
        == 0
    )
    result = angular_momentum(spherical_harmonic(3, -1), "L-")
    assert sympy.simplify(result + sqrt(10) * spherical_harmonic(3, -2)) == 0
    assert angular_momentum(spherical_harmonic(1, 0), "L+") == -sqrt(
        2
    ) * spherical_harmonic(1, 1)


@pytest.mark.parametrize(("n", "m"), [(0, 0), (1, -1), (2, 1), (3, 3), (4, -2)])
def test_lz_l2_and_laplace_beltrami_eigenvalues(n, m):
    y = spherical_harmonic(n, m)
    assert sympy.simplify(angular_momentum(y, "Lz") - m * y) == 0
    assert sympy.simplify(angular_momentum(y, "L2") - n * (n + 1) * y) == 0
    assert sympy.simplify(laplace_beltrami(y) + n * (n + 1) * y) == 0
    real = real_spherical_harmonic(n, m)
    assert sympy.simplify(angular_momentum(real, "L2") - n * (n + 1) * real) == 0


def test_operators_on_a_generic_function():
    f = exp(cos(th)) * sin(phi) + cos(th) ** 3 * sin(th) * cos(2 * phi)
    # Δ_S written out independently.
    np.testing.assert_allclose(
        _values(laplace_beltrami(f, simplify=False)),
        _values(_surface_laplacian(f)),
        atol=1e-12,
    )
    lx = angular_momentum(f, "Lx", simplify=False)
    ly = angular_momentum(f, "Ly", simplify=False)
    lp = angular_momentum(f, "L+", simplify=False)
    lm = angular_momentum(f, "L-", simplify=False)
    np.testing.assert_allclose(_values(lx), _values((lp + lm) / 2), atol=1e-12)
    np.testing.assert_allclose(_values(ly), _values((lp - lm) / (2 * sympy.I)), atol=1e-12)

    # L² = Lx² + Ly² + Lz² and [Lx, Ly] = i Lz as differential operators.
    def op(g, name):
        return angular_momentum(g, name, simplify=False)

    total = op(lx, "Lx") + op(ly, "Ly") + op(op(f, "Lz"), "Lz")
    np.testing.assert_allclose(_values(total), _values(op(f, "L2")), atol=1e-10)
    commutator = op(ly, "Lx") - op(lx, "Ly")
    np.testing.assert_allclose(
        _values(commutator), _values(sympy.I * op(f, "Lz")), atol=1e-10
    )


def test_x_is_read_as_cos_theta():
    from polyharmonics.symbols import x

    assert sympy.simplify(laplace_beltrami(x) + 2 * cos(th)) == 0


def _sympy_spin_matrix(operator, n):
    matrix = represent(operator, basis=Jz, j=n).subs(hbar, 1)
    # sympy lists m = n..-n; the library m = -n..n.
    return matrix[::-1, ::-1]


@pytest.mark.parametrize("n", [1, 2, 3])
def test_angular_momentum_matrices_against_sympy_quantum_spin(n):
    signs = sympy.diag(*[(-1) ** m for m in range(-n, n + 1)])
    for name, operator in (
        ("L+", Jplus),
        ("L-", Jminus),
        ("Lx", Jx),
        ("Ly", Jy),
        ("Lz", Jz),
    ):
        cs = sympy.simplify(_sympy_spin_matrix(operator, n))
        assert sympy.simplify(
            angular_momentum_matrix(n, name, csphase=True) - cs
        ) == sympy.zeros(2 * n + 1)
        lib = signs * cs * signs
        assert sympy.simplify(angular_momentum_matrix(n, name) - lib) == sympy.zeros(
            2 * n + 1
        )
    for csphase in (False, True):
        lx, ly, lz, l2 = (
            angular_momentum_matrix(n, op, csphase=csphase)
            for op in ("Lx", "Ly", "Lz", "L2")
        )
        assert sympy.simplify(lx * ly - ly * lx - sympy.I * lz).is_zero_matrix
        assert sympy.simplify(lx**2 + ly**2 + lz**2 - l2).is_zero_matrix


def test_matrix_elements_match_the_operator_on_harmonics():
    n = 2
    matrix = angular_momentum_matrix(n, "Lx")
    for j, m in enumerate(range(-n, n + 1)):
        got = angular_momentum(spherical_harmonic(n, m), "Lx", simplify=False)
        expected = sum(
            matrix[i, j] * spherical_harmonic(n, mi)
            for i, mi in enumerate(range(-n, n + 1))
        )
        np.testing.assert_allclose(_values(got), _values(expected), atol=1e-12)


@pytest.mark.parametrize("op", ["Lz", "Lx", "Ly", "L+", "L-", "L2"])
@pytest.mark.parametrize("real", [False, True])
def test_operators_on_coefficients(op, real):
    rng = np.random.default_rng(7)
    L = 3
    values = rng.integers(-3, 4, (L + 1) ** 2) + 1j * rng.integers(-3, 4, (L + 1) ** 2)
    if real:
        values = values.real
    coeffs = SHCoeffs(values, real=real)
    expr = sum(
        int(values[n * n + n + m].real) * spherical_harmonic(n, m, real=real)
        + (
            0
            if real
            else sympy.I * int(values[n * n + n + m].imag) * spherical_harmonic(n, m)
        )
        for n in range(L + 1)
        for m in range(-n, n + 1)
    )
    got = angular_momentum(coeffs, op)
    assert isinstance(got, SHCoeffs)
    assert got.real == real
    reference = _values(angular_momentum(expr, op, simplify=False))
    points = np.array(ANGLES)
    np.testing.assert_allclose(got(points[:, 0], points[:, 1]), reference, atol=1e-10)
    beltrami = laplace_beltrami(coeffs)
    np.testing.assert_allclose(
        beltrami(points[:, 0], points[:, 1]),
        _values(_surface_laplacian(expr)),
        atol=1e-10,
    )


def test_angular_momentum_validation():
    with pytest.raises(ValueError, match="op"):
        angular_momentum(cos(th), "Lw")
    with pytest.raises(ValueError, match="op"):
        ladder_coefficient(1, 0, "Lz")
    with pytest.raises(TypeError):
        angular_momentum(cos(th), "Lz", simplify=1)
    with pytest.raises(TypeError):
        angular_momentum(object(), "Lz")
    assert ladder_coefficient(1, 3) == 0
    assert ladder_coefficient(2, -2, "L-") == 0


# --- Dirichlet and heat problems --------------------------------------------------------


def test_dirichlet_interior_and_exterior_symbolic():
    f = cos(th) ** 2 + sin(th) * cos(phi) - sin(th) ** 2 * sin(2 * phi) / 3
    a = sympy.Rational(3, 2)
    solutions = {}
    for region in ("interior", "exterior"):
        for real in (False, True):
            u = dirichlet_ball(f, 2, a=a, region=region, real=real)
            solutions[region, real] = u
            assert u.free_symbols <= {r, th, phi}
            laplacian = lambdify((r, th, phi), _spherical_laplacian(u), "numpy")
            for radius in (0.7, 1.9):
                pts = np.array(ANGLES)
                np.testing.assert_allclose(
                    laplacian(radius, pts[:, 0], pts[:, 1]), 0, atol=1e-12
                )
            np.testing.assert_allclose(_values(u.subs(r, a)), _values(f), atol=1e-13)
    exterior = solutions["exterior", False]  # dirichlet_ball(f, 2, a=a, region="exterior")
    assert sympy.limit(exterior.subs({th: 1, phi: 2}), r, sympy.oo) == 0
    assert dirichlet_ball(cos(th), 1, real=True) == r * cos(th)
    real = dirichlet_ball(f, 2, real=True)
    assert sympy.simplify(_spherical_laplacian(real)) == 0


def test_dirichlet_symbolic_radius():
    a = sympy.Symbol("a", positive=True)
    u = dirichlet_ball(cos(th), 1, a=a, region="exterior", real=True)
    assert sympy.simplify(u - a**2 * cos(th) / r**2) == 0


def _point_charge(x0):
    x0 = np.asarray(x0, dtype=float)

    def potential(radius, theta, azimuth):
        x = np.stack(
            [
                radius * np.sin(theta) * np.cos(azimuth),
                radius * np.sin(theta) * np.sin(azimuth),
                radius * np.cos(theta),
            ],
            axis=-1,
        )
        return 1 / np.linalg.norm(x - x0, axis=-1)

    return potential


def test_dirichlet_numeric_matches_harmonic_closed_form():
    """1/|x - x0| is harmonic away from x0: its boundary values give it back."""
    a = 1.5
    radii = np.array([0.0, 0.4, 0.9, 1.2])
    theta = np.array([0.3, 1.0, 2.0, 2.9])
    azimuth = np.array([0.1, 2.0, 4.0, 5.5])
    outside = _point_charge([1.0, 2.0, 3.5])  # |x0| ≈ 4.2 > a
    g = lambda tt, pp: outside(a, tt, pp)  # noqa: E731
    u = dirichlet_ball(g, 40, a=a, r=radii, th=theta, phi=azimuth)
    np.testing.assert_allclose(u.real, outside(radii, theta, azimuth), rtol=1e-11)
    np.testing.assert_allclose(u.imag, 0, atol=1e-12)
    u_real = dirichlet_ball(g, 40, a=a, real=True, r=radii, theta=theta, phi=azimuth)
    assert u_real.dtype == float
    np.testing.assert_allclose(u_real, outside(radii, theta, azimuth), rtol=1e-11)
    poisson = poisson_integral(g, radii, theta, azimuth, a=a)
    np.testing.assert_allclose(poisson, outside(radii, theta, azimuth), rtol=1e-9)

    inside = _point_charge([0.2, -0.3, 0.4])
    h = lambda tt, pp: inside(a, tt, pp)  # noqa: E731
    far = np.array([1.5, 2.0, 5.0, 40.0])
    u = dirichlet_ball(
        h, 40, a=a, region="exterior", real=True, r=far, th=theta, phi=azimuth
    )
    np.testing.assert_allclose(u, inside(far, theta, azimuth), rtol=1e-11)
    poisson = poisson_integral(h, far[1:], theta[1:], azimuth[1:], a=a, region="exterior")
    np.testing.assert_allclose(poisson, inside(far[1:], theta[1:], azimuth[1:]), rtol=1e-9)


def test_dirichlet_numeric_laplacian_by_finite_differences():
    f = lambda tt, pp: np.exp(np.cos(tt)) * np.sin(tt) * np.cos(pp)  # noqa: E731

    def u_cartesian(x):
        radius = np.linalg.norm(x, axis=-1)
        theta = np.arctan2(np.hypot(x[..., 0], x[..., 1]), x[..., 2])
        azimuth = np.arctan2(x[..., 1], x[..., 0])
        return dirichlet_ball(f, 20, real=True, r=radius, th=theta, phi=azimuth)

    x0 = np.array([0.2, -0.3, 0.25])
    h = 1e-3
    laplacian = -6 * u_cartesian(x0)
    for axis in range(3):
        step = np.zeros(3)
        step[axis] = h
        laplacian += u_cartesian(x0 + step) + u_cartesian(x0 - step)
    assert abs(laplacian / h**2) < 1e-5


def test_dirichlet_against_zonal_poisson_kernel():
    from polyharmonics.zonal import poisson_kernel

    f = cos(th) ** 3 + sin(th) * sin(phi)
    radius, theta, azimuth = 0.6, 1.1, 0.7
    rule = sphere_quadrature(60)
    xi = np.array(
        [
            math.sin(theta) * math.cos(azimuth),
            math.sin(theta) * math.sin(azimuth),
            math.cos(theta),
        ]
    )
    eta = np.stack(
        [
            np.sin(rule.theta) * np.cos(rule.phi),
            np.sin(rule.theta) * np.sin(rule.phi),
            np.cos(rule.theta),
        ],
        axis=-1,
    )
    samples = lambdify((th, phi), f, "numpy")(rule.theta, rule.phi)
    reference = np.sum(rule.weights * poisson_kernel(radius, at=eta @ xi) * samples)
    got = dirichlet_ball(f, 3, real=True, r=radius, th=theta, phi=azimuth)
    assert got == pytest.approx(reference, rel=1e-12)
    symbolic = dirichlet_ball(f, 3).subs({r: radius, th: theta, phi: azimuth})
    assert complex(symbolic) == pytest.approx(reference, rel=1e-12)


def test_dirichlet_accepts_coefficients():
    c = SHCoeffs({(0, 0): 1.0, (2, 1): 0.5j, (2, -1): 0.5j})
    by_coeffs = dirichlet_ball(c, 2, r=0.5, th=1.0, phi=2.0)
    by_dict = dirichlet_ball(
        {(0, 0): 1, (2, 1): sympy.I / 2, (2, -1): sympy.I / 2}, 2, r=0.5, th=1.0, phi=2.0
    )
    expected = c.convert().array[0] * 0.28209479177387814 + 0.25 * 0.5j * (
        spherical_harmonic(2, 1, 1.0, 2.0) + spherical_harmonic(2, -1, 1.0, 2.0)
    )
    assert by_coeffs == pytest.approx(expected, rel=1e-13)
    assert by_dict == pytest.approx(expected, rel=1e-13)
    expr = dirichlet_ball({(1, 0): 2}, 1)
    assert sympy.simplify(expr - 2 * r * spherical_harmonic(1, 0)) == 0


def test_heat_equation_symbolic_residual_and_initial_value():
    f = cos(th) ** 2 + sin(th) ** 2 * cos(2 * phi)
    kappa, a = sympy.Rational(1, 3), 2
    u = heat_sphere(f, 2, diffusivity=kappa, a=a, real=True)
    assert u.free_symbols <= {t, th, phi}
    residual = sympy.diff(u, t) - kappa / a**2 * _surface_laplacian(u)
    assert sympy.simplify(residual) == 0
    assert sympy.simplify(u.subs(t, 0) - f) == 0
    # The mean (n = 0) is conserved: ∫ u dΩ / 4π = 1/3.
    assert sympy.limit(u.subs({th: 0.7, phi: 0.2}), t, sympy.oo) == pytest.approx(1 / 3)


def test_heat_equation_against_zonal_heat_kernel():
    from polyharmonics.zonal import heat_kernel

    time, theta, azimuth = 0.05, 1.2, 0.4
    rule = sphere_quadrature(120)
    xi = np.array(
        [
            math.sin(theta) * math.cos(azimuth),
            math.sin(theta) * math.sin(azimuth),
            math.cos(theta),
        ]
    )
    eta = np.stack(
        [
            np.sin(rule.theta) * np.cos(rule.phi),
            np.sin(rule.theta) * np.sin(rule.phi),
            np.cos(rule.theta),
        ],
        axis=-1,
    )
    smooth = lambda tt, pp: np.exp(np.sin(tt) * np.cos(pp))  # noqa: E731
    reference = np.sum(
        rule.weights * heat_kernel(time, at=eta @ xi) * smooth(rule.theta, rule.phi)
    )
    got = heat_sphere(smooth, 30, t=time, th=theta, phi=azimuth, real=True)
    assert got == pytest.approx(reference, rel=1e-10)
    # diffusivity and radius only rescale time.
    scaled = heat_sphere(smooth, 30, t=4 * time, a=2.0, th=theta, phi=azimuth, real=True)
    assert scaled == pytest.approx(got, rel=1e-12)


def test_boundary_problem_validation():
    with pytest.raises(ValueError, match="interior"):
        dirichlet_ball(cos(th), 1, r=2.0, th=0.0, phi=0.0)
    with pytest.raises(ValueError, match="exterior"):
        dirichlet_ball(cos(th), 1, region="exterior", r=0.5, th=0.0, phi=0.0)
    with pytest.raises(ValueError, match="region"):
        dirichlet_ball(cos(th), 1, region="inside")
    with pytest.raises(ValueError, match="none of them"):
        dirichlet_ball(cos(th), 1, r=0.5, th=0.0)
    with pytest.raises(TypeError, match="aliases"):
        dirichlet_ball(cos(th), 1, r=0.5, th=0.0, theta=0.0, phi=0.0)
    with pytest.raises(ValueError, match="positive"):
        dirichlet_ball(cos(th), 1, a=-1)
    with pytest.raises(TypeError, match="numeric"):
        dirichlet_ball(cos(th), 1, a=sympy.Symbol("a"), r=0.5, th=0.0, phi=0.0)
    with pytest.raises(ValueError, match="t must be"):
        heat_sphere(cos(th), 1, t=-1.0, th=0.0, phi=0.0)
    with pytest.raises(ValueError, match="Poisson"):
        poisson_integral(lambda tt, pp: tt, 1.0, 0.0, 0.0)
    with pytest.raises(TypeError, match="substitute"):
        dirichlet_ball(sympy.Symbol("c") * cos(th), 1, r=0.5, th=0.0, phi=0.0)


# --- multipoles -------------------------------------------------------------------------


def test_dipole_moments_in_the_library_convention():
    charges = [(2, (1, -2, 3)), (-2, (0, 0, 0))]  # p = (2, -4, 6)
    px, py, pz = 2, -4, 6
    q = multipole_moments(charges, 1)
    assert q[(0, 0)] == 0
    assert sympy.simplify(q[(1, 0)] - sqrt(3 / (4 * sympy.pi)) * pz) == 0
    assert sympy.simplify(q[(1, 1)] - sqrt(3 / (8 * sympy.pi)) * (px - sympy.I * py)) == 0
    assert sympy.simplify(q[(1, -1)] + sqrt(3 / (8 * sympy.pi)) * (px + sympy.I * py)) == 0
    real = multipole_moments(charges, 1, real=True)
    assert sympy.simplify(real[(1, 1)] - sqrt(3 / (4 * sympy.pi)) * px) == 0
    assert sympy.simplify(real[(1, -1)] - sqrt(3 / (4 * sympy.pi)) * py) == 0
    assert sympy.simplify(real[(1, 0)] - sqrt(3 / (4 * sympy.pi)) * pz) == 0


def test_moments_against_jackson_with_scipy():
    special = pytest.importorskip("scipy.special")
    rng = np.random.default_rng(3)
    xyz = rng.normal(size=(5, 3))
    qs = rng.normal(size=5)
    radius = np.linalg.norm(xyz, axis=1)
    polar = np.arccos(xyz[:, 2] / radius)
    azimuth = np.arctan2(xyz[:, 1], xyz[:, 0])
    got = multipole_moments(np.column_stack([qs, xyz]), 4)
    for n in range(5):
        for m in range(-n, n + 1):
            jackson = np.sum(
                qs * radius**n * np.conj(special.sph_harm_y(n, m, polar, azimuth))
            )
            assert got[(n, m)] == pytest.approx((-1) ** m * jackson, abs=1e-12)
            assert got[(n, -m)] == pytest.approx(
                (-1) ** m * np.conj(got[(n, m)]), abs=1e-12
            )


def test_exact_and_numeric_moments_agree():
    d = sympy.Symbol("d", positive=True)
    exact = multipole_moments([(1, (0, 0, d)), (-1, (0, 0, -d))], 3)
    assert exact[(1, 0)] == sqrt(3) * d / sqrt(sympy.pi)
    assert exact[(2, 0)] == 0
    assert sympy.simplify(exact[(3, 0)] - 2 * d**3 * sqrt(7 / (4 * sympy.pi))) == 0
    charges = [(1, (1, 2, 0)), (sympy.Rational(-1, 2), (0, -1, 1)), (3, (2, 0, -1))]
    numeric_charges = [(float(q), tuple(map(float, x))) for q, x in charges]
    for region in ("exterior", "interior"):
        for real in (False, True):
            a = multipole_moments(charges, 3, real=real, region=region)
            b = multipole_moments(numeric_charges, 3, real=real, region=region)
            for key, value in a.items():
                assert complex(value) == pytest.approx(b[key], abs=1e-12)


def test_potential_converges_to_coulomb_sum():
    rng = np.random.default_rng(11)
    xyz = rng.uniform(-0.5, 0.5, (6, 3))
    qs = rng.normal(size=6)
    charges = np.column_stack([qs, xyz])
    rmax = np.max(np.linalg.norm(xyz, axis=1))
    point = np.array([1.2, -0.8, 1.9])
    radius = np.linalg.norm(point)
    theta = math.acos(point[2] / radius)
    azimuth = math.atan2(point[1], point[0])
    direct = float(np.sum(qs / np.linalg.norm(point - xyz, axis=1)))
    for nmax in (2, 5, 10, 20):
        for real in (False, True):
            q = multipole_moments(charges, nmax, real=real)
            value = multipole_potential(q, radius, theta, azimuth, real=real)
            bound = np.sum(np.abs(qs)) / (radius - rmax) * (rmax / radius) ** (nmax + 1)
            assert abs(value - direct) <= bound
            assert abs(np.imag(value)) < 1e-14
    # SI units: k = 1/(4π ε0).
    q = multipole_moments(charges, 20)
    k_e = 8.9875517923e9
    assert multipole_potential(
        q, radius, theta, azimuth, coulomb=k_e
    ).real == pytest.approx(k_e * direct, rel=1e-12)


def test_interior_expansion_matches_coulomb_sum():
    charges = [(1.0, (2.0, 0.5, 0.0)), (-2.0, (0.0, -1.5, 1.5)), (0.5, (0.0, 0.0, -3.0))]
    point = np.array([0.1, 0.3, -0.2])
    radius = np.linalg.norm(point)
    theta = math.acos(point[2] / radius)
    azimuth = math.atan2(point[1], point[0])
    direct = sum(q / np.linalg.norm(point - np.array(x)) for q, x in charges)
    q = multipole_moments(charges, 30, region="interior")
    value = multipole_potential(q, radius, theta, azimuth, region="interior")
    assert value.real == pytest.approx(direct, rel=1e-13)


def test_symbolic_potential_of_point_charge_is_the_legendre_series():
    a = sympy.Symbol("a", positive=True)
    potential = multipole_potential(multipole_moments([(1, (0, 0, a))], 4))
    expected = sum(a**n / r ** (n + 1) * sympy.legendre(n, cos(th)) for n in range(5))
    assert sympy.simplify(potential - expected) == 0
    dipole = multipole_potential(multipole_moments([(1, (0, 0, 1)), (-1, (0, 0, -1))], 1))
    assert sympy.simplify(dipole - 2 * cos(th) / r**2) == 0


def test_dipole_field_by_finite_differences():
    p = np.array([0.3, -1.2, 0.7])
    # ±1 at ±p/2: the degree-1 moments are those of the point dipole p.
    q = multipole_moments([(1.0, tuple(p / 2)), (-1.0, tuple(-p / 2))], 1, real=True)
    assert q[(0, 0)] == pytest.approx(0.0)

    def potential(x):
        radius = np.linalg.norm(x)
        return multipole_potential(
            q, radius, math.acos(x[2] / radius), math.atan2(x[1], x[0]), real=True
        )

    x0 = np.array([1.3, 0.4, -0.9])
    radius = np.linalg.norm(x0)
    unit = x0 / radius
    h = 1e-5
    field = -np.array(
        [(potential(x0 + h * e) - potential(x0 - h * e)) / (2 * h) for e in np.eye(3)]
    )
    expected = (3 * np.dot(p, unit) * unit - p) / radius**3
    np.testing.assert_allclose(field, expected, rtol=1e-7)


def test_density_moments():
    R = sympy.Rational(3, 2)
    uniform = multipole_moments(sympy.Integer(1), 2, radius=R)
    total_charge = sympy.Rational(4, 3) * sympy.pi * R**3
    assert sympy.simplify(uniform[(0, 0)] - total_charge / sqrt(4 * sympy.pi)) == 0
    assert all(uniform[(n, m)] == 0 for n in (1, 2) for m in range(-n, n + 1))
    potential = multipole_potential(uniform)
    assert sympy.simplify(potential - total_charge / r) == 0
    # ρ = r cos θ: q_10 = ∫ ρ r Y_10 d³x by direct integration.
    rho = r * cos(th)
    moments = multipole_moments(rho, 1, radius=R)
    direct = sympy.integrate(
        rho * r * spherical_harmonic(1, 0) * r**2 * sin(th),
        (r, 0, R),
        (th, 0, sympy.pi),
        (phi, 0, 2 * sympy.pi),
    )
    assert sympy.simplify(moments[(1, 0)] - direct) == 0
    assert moments[(1, 1)] == 0 and moments[(0, 0)] == 0


def test_multipole_validation():
    with pytest.raises(ValueError, match="pair"):
        multipole_moments([(1, (0, 0))], 1)
    with pytest.raises(ValueError, match="empty"):
        multipole_moments([], 1)
    with pytest.raises(ValueError, match="origin"):
        multipole_moments([(1, (0, 0, 0))], 1, region="interior")
    with pytest.raises(ValueError, match="radius"):
        multipole_moments(r * cos(th), 1)
    with pytest.raises(TypeError, match="radius"):
        multipole_moments([(1, (0, 0, 1))], 1, radius=2)
    with pytest.raises(ValueError, match="shape"):
        multipole_moments(np.zeros((2, 3)), 1)
    with pytest.raises(TypeError, match="mapping"):
        multipole_potential({})


# --- 1/|x - x'| and plane waves ---------------------------------------------------------


def test_inverse_distance_numeric_forms():
    rng = np.random.default_rng(5)
    x1 = rng.normal(size=(6, 3)) * 2
    x2 = rng.normal(size=(6, 3)) * 0.4
    exact = 1 / np.linalg.norm(x1 - x2, axis=1)
    for form in ("legendre", "harmonics"):
        got = inverse_distance_expansion(60, x1, x2, form=form)
        ratio = np.minimum(
            np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1)
        ) / np.maximum(np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1))
        mask = ratio < 0.6
        np.testing.assert_allclose(got[mask], exact[mask], rtol=1e-11)
        # Symmetric in the two points.
        np.testing.assert_allclose(
            inverse_distance_expansion(60, x2, x1, form=form), got, rtol=1e-12
        )
    np.testing.assert_allclose(
        inverse_distance_expansion(7, x1, x2, form="legendre"),
        inverse_distance_expansion(7, x1, x2, form="harmonics"),
        rtol=1e-12,
    )
    assert isinstance(inverse_distance_expansion(3, [0, 0, 1.0], [0.1, 0, 0]), float)
    assert inverse_distance_expansion(5, [0, 0, 1.0], [0, 0, 0]) == pytest.approx(1.0)


def test_inverse_distance_symbolic_forms_agree():
    legendre_form = inverse_distance_expansion(3)
    harmonic_form = inverse_distance_expansion(3, form="harmonics")
    values = {r: 2.0, th: 0.7, phi: 1.9, r_p: 0.5, th_p: 2.1, phi_p: -0.4}
    a = complex(legendre_form.subs(values))
    b = complex(harmonic_form.subs(values))
    assert a == pytest.approx(b, rel=1e-13)
    numeric = inverse_distance_expansion(
        3,
        [
            2.0 * math.sin(0.7) * math.cos(1.9),
            2.0 * math.sin(0.7) * math.sin(1.9),
            2.0 * math.cos(0.7),
        ],
        [
            0.5 * math.sin(2.1) * math.cos(-0.4),
            0.5 * math.sin(2.1) * math.sin(-0.4),
            0.5 * math.cos(2.1),
        ],
    )
    assert a.real == pytest.approx(numeric, rel=1e-13)


def test_plane_wave_numeric_matches_exponential():
    rng = np.random.default_rng(9)
    radius = rng.uniform(0, 3, 8)
    theta = rng.uniform(0, math.pi, 8)
    azimuth = rng.uniform(0, 2 * math.pi, 8)
    th_k, phi_k, wave = 0.8, 2.3, 1.7
    k_vec = wave * np.array(
        [math.sin(th_k) * math.cos(phi_k), math.sin(th_k) * math.sin(phi_k), math.cos(th_k)]
    )
    x = np.stack(
        [
            radius * np.sin(theta) * np.cos(azimuth),
            radius * np.sin(theta) * np.sin(azimuth),
            radius * np.cos(theta),
        ],
        axis=-1,
    )
    exact = np.exp(1j * x @ k_vec)
    for form in ("harmonics", "legendre"):
        got = plane_wave_expansion(
            30, (th_k, phi_k), wavenumber=wave, form=form, r=radius, th=theta, phi=azimuth
        )
        np.testing.assert_allclose(got, exact, atol=1e-12)
    along_z = plane_wave_expansion(30, wavenumber=wave, r=radius, th=theta, phi=azimuth)
    np.testing.assert_allclose(
        along_z, np.exp(1j * wave * radius * np.cos(theta)), atol=1e-12
    )
    scalar = plane_wave_expansion(30, wavenumber=wave, r=1.0, th=0.0, phi=0.0)
    assert isinstance(scalar, complex)
    assert scalar == pytest.approx(cmath.exp(1j * wave), abs=1e-12)


def test_plane_wave_symbolic():
    Q = sympy.Rational
    expr = plane_wave_expansion(12, form="legendre")
    assert expr.free_symbols == {k, r, th}
    exact = sympy.expand_func(expr).subs({k: Q(13, 10), r: Q(9, 10), th: Q(3, 5)})
    value = complex(sympy.N(exact, 30))
    assert value == pytest.approx(cmath.exp(1.3j * 0.9 * math.cos(0.6)), abs=1e-12)
    # Degree 8 at kr = 2/5: the truncation error (~3e-12) is far below the tolerance
    # and the top term weighs about as much in a - b as the degree-12 one at kr = 8/5.
    direction = (sympy.pi / 3, sympy.pi / 4)
    directed = plane_wave_expansion(8, direction, wavenumber=2)
    legendre_form = plane_wave_expansion(8, direction, wavenumber=2, form="legendre")
    values = {r: Q(1, 5), th: Q(6, 5), phi: Q(3, 10)}
    a = complex(sympy.N(sympy.expand_func(directed).subs(values), 30))
    b = complex(sympy.N(sympy.expand_func(legendre_form).subs(values), 30))
    cos_gamma = math.cos(1.2) * math.cos(math.pi / 3) + math.sin(1.2) * math.sin(
        math.pi / 3
    ) * math.cos(0.3 - math.pi / 4)
    assert a == pytest.approx(b, abs=1e-14)
    assert a == pytest.approx(cmath.exp(2j * 0.2 * cos_gamma), abs=1e-9)


def test_spherical_bessel_fallback_without_scipy(monkeypatch):
    special = pytest.importorskip("scipy.special")
    z = np.array([0.0, 0.5, 3.0, 12.0, 40.0])
    expected = np.array([special.spherical_jn(n, z) for n in range(9)])
    np.testing.assert_allclose(_spherical_jn(8, z), expected, rtol=1e-13, atol=1e-300)
    monkeypatch.setitem(sys.modules, "scipy.special", None)
    fallback = _spherical_jn(8, z)
    np.testing.assert_allclose(fallback, expected, rtol=1e-12, atol=1e-300)
    value = plane_wave_expansion(25, wavenumber=1.0, r=2.0, th=0.4, phi=0.0)
    assert value == pytest.approx(cmath.exp(2j * math.cos(0.4)), abs=1e-12)


def test_plane_wave_validation():
    with pytest.raises(TypeError, match="wavenumber"):
        plane_wave_expansion(3, r=1.0, th=0.0, phi=0.0)
    with pytest.raises(ValueError, match="k_dir"):
        plane_wave_expansion(3, (1.0,))
    with pytest.raises(ValueError, match="form"):
        plane_wave_expansion(3, form="bessel")
    with pytest.raises(ValueError, match="both points"):
        inverse_distance_expansion(3, [0, 0, 1])


# --- hydrogen-like atoms ----------------------------------------------------------------


@pytest.mark.parametrize(("n", "l"), [(1, 0), (2, 0), (2, 1), (3, 1), (3, 2), (4, 3)])
def test_radial_function_matches_sympy(n, l):  # noqa: E741
    for charge in (1, 3):
        reference = R_nl(n, l, r, charge)
        assert sympy.simplify(hydrogen_radial(n, l, Z=charge) - reference) == 0
        radii = np.array([0.0, 0.3, 1.0, 4.0, 15.0])
        expected = lambdify(r, reference, "numpy")(radii) * np.ones_like(radii)
        np.testing.assert_allclose(
            hydrogen_radial(n, l, radii, Z=charge), expected, rtol=1e-12, atol=1e-300
        )


def test_radial_function_high_n_numeric():
    radii = np.linspace(0.1, 120, 7)
    for n, l in ((8, 3), (12, 0), (15, 7)):  # noqa: E741
        expected = np.array(
            [float(sympy.N(R_nl(n, l, sympy.Float(v, 30), 1), 25)) for v in radii]
        )
        np.testing.assert_allclose(
            hydrogen_radial(n, l, radii), expected, rtol=1e-10, atol=1e-300
        )


@pytest.mark.parametrize(("n", "l"), [(2, 1), (3, 2), (4, 3)])
def test_orbital_matches_sympy_with_phase(n, l):  # noqa: E741
    radius, theta, azimuth = 1.3, 0.9, 2.2
    for m in range(-l, l + 1):
        reference = complex(Psi_nlm(n, l, m, radius, azimuth, theta).evalf(20))
        got = hydrogen_orbital(n, l, m, radius, theta, azimuth)
        assert got == pytest.approx((-1) ** m * reference, rel=1e-12)
        cs = hydrogen_orbital(n, l, m, radius, theta, azimuth, csphase=True)
        assert cs == pytest.approx(reference, rel=1e-12)
        symbolic = hydrogen_orbital(n, l, m)
        value = complex(symbolic.subs({r: radius, th: theta, phi: azimuth}).evalf(20))
        assert value == pytest.approx((-1) ** m * reference, rel=1e-12)


@pytest.mark.parametrize(("n", "l", "m"), [(1, 0, 0), (2, 1, -1), (3, 2, 1), (3, 1, 0)])
def test_orbital_solves_schrodinger(n, l, m):  # noqa: E741
    Z = 2
    psi = hydrogen_orbital(n, l, m, Z=Z)
    residual = -_spherical_laplacian(psi) / 2 - Z * psi / r - hydrogen_energy(n, Z=Z) * psi
    assert sympy.simplify(residual) == 0


def test_orbital_normalization_by_quadrature():
    nodes, weights = np.polynomial.laguerre.laggauss(60)
    rule = sphere_quadrature(12)
    for n, ell, m, real in (
        (1, 0, 0, False),
        (3, 2, -1, False),
        (4, 3, 2, True),
        (5, 1, 1, True),
    ):  # noqa: E741
        # ∫_0^∞ f(r) dr = ∫ e^{-s} (e^{s} f(s / c)) ds / c with c = 2Z/n.
        c = 2.0 / n
        radii = nodes / c
        psi = hydrogen_orbital(
            n, ell, m, radii[:, None], rule.theta[None, :], rule.phi[None, :], real=real
        )
        density = np.abs(psi) ** 2 * radii[:, None] ** 2
        integral = (
            np.sum(
                weights[:, None] * np.exp(nodes)[:, None] * density * rule.weights[None, :]
            )
            / c
        )
        assert integral == pytest.approx(1.0, rel=1e-10)
        if real:
            assert psi.dtype == float
    assert sympy.integrate(hydrogen_radial(3, 1) ** 2 * r**2, (r, 0, sympy.oo)) == 1


def test_real_orbitals_and_labels():
    x_coord = r * sin(th) * cos(phi)
    expected = x_coord * exp(-r / 2) / (4 * sqrt(2 * sympy.pi))
    assert sympy.simplify(hydrogen_orbital(2, 1, 1, real=True) - expected) == 0
    assert isinstance(hydrogen_orbital(2, 1, 1, 1.0, 0.5, 0.5, real=True), float)
    polynomials = {
        "s": sympy.Integer(1),
        "px": X,
        "py": Y,
        "pz": Z,
        "dxy": X * Y,
        "dyz": Y * Z,
        "dz2": 3 * Z**2 - (X**2 + Y**2 + Z**2),
        "dxz": X * Z,
        "dx2-y2": X**2 - Y**2,
        "fy(3x2-y2)": Y * (3 * X**2 - Y**2),
        "fxyz": X * Y * Z,
        "fyz2": Y * (5 * Z**2 - (X**2 + Y**2 + Z**2)),
        "fz3": Z * (5 * Z**2 - 3 * (X**2 + Y**2 + Z**2)),
        "fxz2": X * (5 * Z**2 - (X**2 + Y**2 + Z**2)),
        "fz(x2-y2)": Z * (X**2 - Y**2),
        "fx(x2-3y2)": X * (X**2 - 3 * Y**2),
    }
    for ell in range(4):
        for m in range(-ell, ell + 1):
            label = orbital_label(ell, m)
            ratio = sympy.cancel(
                solid_harmonic(ell, m, real=True, normalization="orthonormal")
                / polynomials[label]
            )
            assert ratio.is_number and ratio > 0, (ell, m, label, ratio)


def test_hydrogen_energy_and_validation():
    assert hydrogen_energy(1) == sympy.Rational(-1, 2)
    assert hydrogen_energy(3, Z=2) == sympy.Rational(-2, 9)
    with pytest.raises(ValueError, match="l must"):
        hydrogen_orbital(2, 2, 0)
    with pytest.raises(ValueError, match="m must"):
        hydrogen_orbital(3, 1, 2)
    with pytest.raises(ValueError, match="n must"):
        hydrogen_radial(0, 0)
    with pytest.raises(TypeError):
        hydrogen_radial(2.0, 0)
    with pytest.raises(ValueError, match="r must"):
        hydrogen_radial(1, 0, -1.0)
    with pytest.raises(ValueError, match="l <= 3"):
        orbital_label(4, 0)
    Zs = sympy.Symbol("Z", positive=True)
    assert (
        sympy.simplify(
            hydrogen_radial(1, 0, Z=Zs) - 2 * Zs ** sympy.Rational(3, 2) * exp(-Zs * r)
        )
        == 0
    )


# --- regressions --------------------------------------------------------------------------


def _no_floats(expr: sympy.Basic) -> bool:
    return not expr.atoms(sympy.Float)


def test_exact_moments_have_no_floats():
    # (-1)**m with a negative Python int is a float; the exact paths must stay exact.
    d = sympy.Symbol("d", positive=True)
    moments = multipole_moments([(1, (1, 2, 3))], 2)
    assert all(_no_floats(sympy.sympify(v)) for v in moments.values())
    # q_nm = conj(Y_n^m(θ0, φ0)) r0^n with Y_lib = (-1)^m Y_sympy (sympy's Ynm has the
    # Condon-Shortley phase).
    x0, y0, z0 = 1, 2, 3
    r0 = sqrt(x0**2 + y0**2 + z0**2)
    th0, phi0 = sympy.acos(z0 / r0), sympy.atan2(y0, x0)
    for n, m in [(1, -1), (2, -1), (2, -2)]:
        reference = sympy.conjugate((-1) ** m * Ynm(n, m, th0, phi0).expand(func=True))
        assert complex(moments[(n, m)]) == pytest.approx(
            complex((reference * r0**n).evalf(30)), rel=1e-14
        )
    dipole = multipole_moments([(1, (d, 0, 0))], 1)
    assert _no_floats(dipole[(1, -1)])
    assert sympy.simplify(dipole[(1, -1)] + sqrt(6) * d / (4 * sqrt(sympy.pi))) == 0
    potential = multipole_potential(multipole_moments([(1, (1, 2, -1)), (1, (0, 1, 2))], 2))
    assert _no_floats(potential)


def test_exact_expansions_have_no_floats():
    assert _no_floats(inverse_distance_expansion(1, form="harmonics"))
    assert _no_floats(inverse_distance_expansion(2, form="harmonics"))
    assert _no_floats(plane_wave_expansion(1, (sympy.pi / 3, 0)))


def test_interior_potential_of_exact_moments():
    # Used to crash in _tidy (PolynomialDivisionFailed from Float coefficients).
    charges = [(1, (1, 2, -1)), (1, (0, 1, 2))]
    moments = multipole_moments(charges, 2, region="interior")
    potential = multipole_potential(moments, region="interior")
    assert _no_floats(potential)
    # Reference: the n <= 2 terms of the Legendre expansion of q/|x - x0| for r < r0.
    point = (0.3, 0.4, -0.2)
    radius = math.sqrt(sum(c * c for c in point))
    polar = math.acos(point[2] / radius)
    azimuth = math.atan2(point[1], point[0])
    expected = 0.0
    for q, x0 in charges:
        r0 = math.sqrt(sum(c * c for c in x0))
        cos_gamma = sum(a * b for a, b in zip(point, x0, strict=True)) / (radius * r0)
        expected += q * sum(
            radius**n / r0 ** (n + 1) * float(sympy.legendre(n, cos_gamma))
            for n in range(3)
        )
    value = complex(potential.subs({r: radius, th: polar, phi: azimuth}).evalf())
    assert value.real == pytest.approx(expected, rel=1e-12)
    assert abs(value.imag) < 1e-12


def test_float_coefficients_with_radicals():
    # sympy.rem raises PolynomialDivisionFailed (not a PolynomialError) on this input.
    expr = 0.3 * sqrt(6) * exp(sympy.I * phi) * sin(th) + 0.7 * sqrt(37) * cos(th) ** 2
    expected = 0.6 * sqrt(6) * exp(sympy.I * phi) * sin(th) + 0.7 * sqrt(37) * (
        6 * cos(th) ** 2 - 2
    )
    result = angular_momentum(expr, "L2")
    probe = {th: 0.7, phi: 0.4}
    assert complex(result.subs(probe).evalf()) == pytest.approx(
        complex(expected.subs(probe).evalf()), rel=1e-12
    )


def test_string_expressions_use_library_symbols():
    assert sympy.simplify(angular_momentum("cos(th)", "L2") - 2 * cos(th)) == 0
    assert sympy.simplify(angular_momentum("cos(theta)", "L2") - 2 * cos(th)) == 0
    lz = angular_momentum("sin(th)*exp(I*phi)", "Lz")
    assert sympy.simplify(lz - sin(th) * exp(sympy.I * phi)) == 0
    assert sympy.simplify(laplace_beltrami("x") + 2 * cos(th)) == 0


def test_radial_function_far_out():
    # The physical limit at r = inf is 0; far out the value must not be nan.
    import mpmath

    with np.errstate(all="raise"):
        assert hydrogen_radial(2, 0, np.inf) == 0.0
        values = hydrogen_radial(3, 2, [0.0, 1e3, 1e308, np.inf])
    assert values[0] == 0.0 and values[2] == 0.0 and values[3] == 0.0
    mpmath.mp.dps = 40

    def reference(n: int, ell: int, radius: float) -> float:
        rho = mpmath.mpf(2) * radius / n
        norm = mpmath.sqrt(
            (mpmath.mpf(2) / n) ** 3
            * mpmath.factorial(n - ell - 1)
            / (2 * n * mpmath.factorial(n + ell))
        )
        return float(
            norm
            * mpmath.exp(-rho / 2)
            * rho**ell
            * mpmath.laguerre(n - ell - 1, 2 * ell + 1, rho)
        )

    try:
        for n, ell, radius in [
            (3, 2, 1e3),
            (100, 0, 75000.0),
            (150, 3, 2000.0),
            (5, 1, 700.0),
        ]:
            expected = reference(n, ell, radius)
            assert expected != 0.0
            assert hydrogen_radial(n, ell, radius) == pytest.approx(expected, rel=1e-11)
    finally:
        mpmath.mp.dps = 15
    orbital = hydrogen_orbital(2, 1, 1, [np.inf, 1.0], 0.3, 0.2)
    assert orbital[0] == 0 and np.isfinite(orbital[1])


def test_operators_do_not_write_cot():
    # sympy < 1.13 lambdifies cot(θ)**2 as tan(θ)**(-1.0)**2 (= tan θ): the operators
    # write cos θ / sin θ instead, so their results evaluate correctly everywhere.
    f = exp(cos(th)) * sin(phi)
    for name in ("L+", "L-", "Lx", "Ly", "L2"):
        assert not angular_momentum(f, name, simplify=False).has(sympy.cot)


def test_angular_momentum_matrix_operator_by_keyword():
    assert angular_momentum_matrix(1, op="Lz") == angular_momentum_matrix(1, "Lz")
