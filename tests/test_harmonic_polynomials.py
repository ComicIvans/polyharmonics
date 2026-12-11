"""Tests of polyharmonics.harmonic_polynomials (harmonic polynomials, solid harmonics,
Fischer decomposition and Kelvin transform).

The references are independent of the implementation: Laplacians computed directly
with ``sympy.diff``, scipy's spherical harmonics and associated Legendre functions
(with the Condon-Shortley phase removed), published tables of the solid harmonics,
brute-force linear algebra for dimensions, Gauss quadrature on the sphere for the
projections, and exact identities.
"""

from __future__ import annotations

import inspect
import math

import numpy as np
import pytest
from sympy import (
    I,
    Matrix,
    Poly,
    Rational,
    Symbol,
    cancel,
    diff,
    expand,
    lambdify,
    pi,
    simplify,
    sqrt,
    symbols,
    together,
)

from polyharmonics import spherical_harmonic
from polyharmonics.harmonic_polynomials import (
    X,
    Y,
    Z,
    dim_harmonic,
    fischer_decomposition,
    harmonic_polynomial_basis,
    is_harmonic,
    kelvin_transform,
    laplacian,
    project_onto_harmonics,
    solid_harmonic,
)
from polyharmonics.symbols import th as TH
from polyharmonics.symbols import x as LEGENDRE_X

R2 = X**2 + Y**2 + Z**2
RNG = np.random.default_rng(20261209)


def direct_laplacian(expr, gens=(X, Y, Z)):
    return sum(diff(expr, g, 2) for g in gens)


def sphere_points(count=12):
    theta = RNG.uniform(0.05, math.pi - 0.05, count)
    phi = RNG.uniform(-math.pi, math.pi, count)
    xyz = (
        np.sin(theta) * np.cos(phi),
        np.sin(theta) * np.sin(phi),
        np.cos(theta),
    )
    return theta, phi, xyz


# Most of the time of lambdify goes into writing the expression into the docstring of
# the function it returns: skip it where sympy allows (docstring_limit, sympy >= 1.13).
_NO_DOCSTRING = (
    {"docstring_limit": 0}
    if "docstring_limit" in inspect.signature(lambdify).parameters
    else {}
)


def evaluate(expr, xyz):
    values = lambdify((X, Y, Z), expr, "numpy", **_NO_DOCSTRING)(*xyz)
    return np.broadcast_to(np.asarray(values, dtype=complex), xyz[0].shape)


def scipy_y(n, m, theta, phi):
    """Library-convention orthonormal Y from scipy (remove the Condon-Shortley phase)."""
    special = pytest.importorskip("scipy.special")
    return (-1) ** m * special.sph_harm_y(n, m, theta, phi)


# --------------------------------------------------------------------------------------
# Symbols
# --------------------------------------------------------------------------------------


def test_cartesian_symbols_are_real_and_distinct_from_legendre_x():
    assert all(s.is_real for s in (X, Y, Z))
    assert X != LEGENDRE_X
    assert len({X, Y, Z, LEGENDRE_X}) == 4


# --------------------------------------------------------------------------------------
# Regular solid harmonics
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("n", range(7))
def test_regular_is_harmonic_homogeneous_polynomial(n, real):
    for m in range(-n, n + 1):
        r = solid_harmonic(n, m, real=real)
        poly = Poly(r, X, Y, Z)
        assert poly.is_homogeneous and poly.total_degree() == n
        assert expand(direct_laplacian(r)) == 0
        if real:
            assert all(c.is_real for c in poly.coeffs())


@pytest.mark.parametrize("n", range(8))
def test_restriction_to_sphere_matches_scipy(n):
    theta, phi, xyz = sphere_points()
    for m in range(-n, n + 1):
        expected = scipy_y(n, m, theta, phi)
        got = evaluate(solid_harmonic(n, m, normalization="orthonormal"), xyz)
        np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-13)
        # csphase=True reproduces scipy directly.
        got_cs = evaluate(
            solid_harmonic(n, m, normalization="orthonormal", csphase=True), xyz
        )
        np.testing.assert_allclose(got_cs, (-1) ** m * expected, rtol=1e-12, atol=1e-13)
        # Racah: sqrt(4π/(2n+1)) times the orthonormal harmonic.
        racah = evaluate(solid_harmonic(n, m), xyz)
        np.testing.assert_allclose(
            racah, math.sqrt(4 * math.pi / (2 * n + 1)) * expected, rtol=1e-12, atol=1e-13
        )
        four_pi = evaluate(solid_harmonic(n, m, normalization="4pi"), xyz)
        np.testing.assert_allclose(
            four_pi, math.sqrt(4 * math.pi) * expected, rtol=1e-12, atol=1e-13
        )


@pytest.mark.parametrize("n", range(7))
def test_real_restriction_matches_scipy(n):
    theta, phi, xyz = sphere_points()
    for m in range(-n, n + 1):
        y = scipy_y(n, abs(m), theta, phi)
        if m > 0:
            expected = math.sqrt(2) * y.real
        elif m < 0:
            expected = math.sqrt(2) * y.imag
        else:
            expected = y.real
        got = evaluate(solid_harmonic(n, m, real=True, normalization="orthonormal"), xyz)
        np.testing.assert_allclose(got.real, expected, rtol=1e-12, atol=1e-13)
        np.testing.assert_allclose(got.imag, 0, atol=0)


@pytest.mark.parametrize("n", range(7))
def test_unnormalized_matches_scipy_assoc_legendre(n):
    special = pytest.importorskip("scipy.special")
    theta, phi, xyz = sphere_points()
    for m in range(-n, n + 1):
        legendre = (-1) ** m * np.reshape(
            special.assoc_legendre_p(n, m, np.cos(theta)), theta.shape
        )
        expected = legendre * np.exp(1j * m * phi)
        got = evaluate(solid_harmonic(n, m, normalization="unnormalized"), xyz)
        np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-12)


@pytest.mark.parametrize("real", [False, True])
def test_restriction_matches_library_spherical_harmonic(real):
    theta, phi, xyz = sphere_points()
    for n in range(5):
        for m in range(-n, n + 1):
            for norm in ("orthonormal", "schmidt", "unnormalized"):
                expected = spherical_harmonic(
                    n, m, theta, phi, real=real, normalization=norm, csphase=True
                )
                got = evaluate(
                    solid_harmonic(n, m, real=real, normalization=norm, csphase=True), xyz
                )
                np.testing.assert_allclose(got, expected, rtol=1e-12, atol=1e-13)


def test_published_racah_real_solid_harmonics():
    # Real regular solid harmonics C_l^m, S_l^m (Racah normalized, no Condon-Shortley
    # phase): Helgaker, Jørgensen & Olsen, Molecular Electronic-Structure Theory,
    # Table 6.3; also the "Solid harmonics" article of Wikipedia.
    table = {
        (0, 0): 1,
        (1, 1): X,
        (1, -1): Y,
        (1, 0): Z,
        (2, 0): (3 * Z**2 - R2) / 2,
        (2, 1): sqrt(3) * X * Z,
        (2, -1): sqrt(3) * Y * Z,
        (2, 2): sqrt(3) / 2 * (X**2 - Y**2),
        (2, -2): sqrt(3) * X * Y,
        (3, 0): Z * (5 * Z**2 - 3 * R2) / 2,
        (3, 1): sqrt(6) / 4 * X * (5 * Z**2 - R2),
        (3, -1): sqrt(6) / 4 * Y * (5 * Z**2 - R2),
        (3, 2): sqrt(15) / 2 * Z * (X**2 - Y**2),
        (3, -2): sqrt(15) * X * Y * Z,
        (3, 3): sqrt(10) / 4 * (X**3 - 3 * X * Y**2),
        (3, -3): sqrt(10) / 4 * (3 * X**2 * Y - Y**3),
    }
    for (n, m), expected in table.items():
        assert expand(solid_harmonic(n, m, real=True) - expected) == 0, (n, m)


def test_racah_complex_solid_harmonics():
    # Without the Condon-Shortley phase, from r^n P_n^m e^{imφ} by hand.
    assert expand(solid_harmonic(1, 1) - (X + I * Y) / sqrt(2)) == 0
    assert expand(solid_harmonic(1, -1) + (X - I * Y) / sqrt(2)) == 0
    assert expand(solid_harmonic(1, 1, csphase=True) + (X + I * Y) / sqrt(2)) == 0
    assert expand(solid_harmonic(2, 0) - (3 * Z**2 - R2) / 2) == 0
    assert expand(solid_harmonic(2, 2) - sqrt(6) / 4 * (X + I * Y) ** 2) == 0
    assert expand(solid_harmonic(2, -2) - sqrt(6) / 4 * (X - I * Y) ** 2) == 0
    # R_n^0(0, 0, 1) = P_n(1) = 1 in the Racah normalization.
    for n in range(10):
        assert solid_harmonic(n, 0).subs({X: 0, Y: 0, Z: 1}) == 1


def test_negative_order_symmetry():
    # Y_n^{-m} = (-1)^m conj(Y_n^m) for the normalized harmonics.
    for n in range(6):
        for m in range(1, n + 1):
            pos = solid_harmonic(n, m)
            neg = solid_harmonic(n, -m)
            assert expand(neg - (-1) ** m * pos.conjugate()) == 0


def test_custom_variables():
    u, v, w = symbols("u v w", real=True)
    r = solid_harmonic(2, 1, real=True, vars=(u, v, w))
    assert expand(r - sqrt(3) * u * w) == 0
    with pytest.raises(ValueError, match="3 symbols"):
        solid_harmonic(1, 0, vars=(u, v))


# --------------------------------------------------------------------------------------
# Irregular solid harmonics
# --------------------------------------------------------------------------------------


@pytest.mark.parametrize("n", range(4))
def test_irregular_is_harmonic_and_homogeneous(n):
    for m in range(-n, n + 1):
        irr = solid_harmonic(n, m, kind="irregular")
        # Exact rewriting as a single fraction (much cheaper than simplify): a zero
        # result proves that the Laplacian vanishes identically.
        assert cancel(together(direct_laplacian(irr))) == 0
        assert is_harmonic(irr)
        # Homogeneous of degree -n-1.
        _, _, xyz = sphere_points(5)
        point = tuple(2.5 * c for c in xyz)
        np.testing.assert_allclose(
            evaluate(irr, point), 2.5 ** (-n - 1) * evaluate(irr, xyz), rtol=1e-12
        )


@pytest.mark.parametrize("n", range(6))
def test_irregular_restriction_and_relation_to_regular(n):
    theta, phi, xyz = sphere_points()
    point = tuple(0.7 * c for c in xyz)
    for m in range(-n, n + 1):
        irr = solid_harmonic(n, m, kind="irregular", normalization="orthonormal")
        np.testing.assert_allclose(
            evaluate(irr, xyz), scipy_y(n, m, theta, phi), rtol=1e-12, atol=1e-13
        )
        reg = solid_harmonic(n, m)
        np.testing.assert_allclose(
            evaluate(solid_harmonic(n, m, kind="irregular"), point),
            evaluate(reg, point) / 0.7 ** (2 * n + 1),
            rtol=1e-12,
            atol=1e-13,
        )


# --------------------------------------------------------------------------------------
# Basis and dimension
# --------------------------------------------------------------------------------------


def monomials(n, gens):
    if len(gens) == 1:
        return [gens[0] ** n]
    return [
        gens[0] ** k * rest for k in range(n + 1) for rest in monomials(n - k, gens[1:])
    ]


def brute_force_dimension(n, d):
    """dim ker(Δ: P_n -> P_{n-2}) by linear algebra on monomial coefficients."""
    gens = symbols(f"t0:{d}", real=True)
    basis = monomials(n, gens)
    if n < 2:
        return len(basis)
    images = [Poly(direct_laplacian(b, gens), *gens) for b in basis]
    targets = monomials(n - 2, gens)
    keys = [Poly(t, *gens).monoms()[0] for t in targets]
    matrix = Matrix([[img.as_dict().get(k, 0) for img in images] for k in keys])
    return len(basis) - matrix.rank()


@pytest.mark.parametrize("d", [1, 2, 3, 4])
def test_dim_harmonic_matches_brute_force(d):
    for n in range(6):
        assert dim_harmonic(n, d) == brute_force_dimension(n, d)


def test_dim_harmonic_values_and_validation():
    assert [dim_harmonic(n) for n in range(6)] == [2 * n + 1 for n in range(6)]
    with pytest.raises(ValueError):
        dim_harmonic(-1)
    with pytest.raises(ValueError):
        dim_harmonic(2, 0)
    with pytest.raises(TypeError):
        dim_harmonic(2.0)


@pytest.mark.parametrize("real", [True, False])
@pytest.mark.parametrize("n", range(7))
def test_basis_dimension_and_independence(n, real):
    basis = harmonic_polynomial_basis(n, real=real)
    assert len(basis) == 2 * n + 1 == dim_harmonic(n)
    keys = Poly(sum(monomials(n, (X, Y, Z))), X, Y, Z).monoms()
    matrix = Matrix([[Poly(b, X, Y, Z).as_dict().get(k, 0) for k in keys] for b in basis])
    assert matrix.rank() == 2 * n + 1
    for b in basis:
        assert expand(direct_laplacian(b)) == 0


def test_orthonormal_real_basis_is_orthonormal_on_sphere():
    # Gauss-Legendre in cos θ times a uniform rule in φ (exact for degree <= 2*5).
    nodes, weights = np.polynomial.legendre.leggauss(12)
    phis = 2 * np.pi * np.arange(24) / 24
    ct, ph = np.meshgrid(nodes, phis, indexing="ij")
    st = np.sqrt(1 - ct**2)
    xyz = (st * np.cos(ph), st * np.sin(ph), ct)
    w = np.outer(weights, np.full(24, 2 * np.pi / 24))
    for n in range(5):
        values = [
            evaluate(b, xyz).real
            for b in harmonic_polynomial_basis(n, normalization="orthonormal")
        ]
        gram = np.array([[np.sum(w * a * b) for b in values] for a in values])
        np.testing.assert_allclose(gram, np.eye(2 * n + 1), atol=1e-12)


# --------------------------------------------------------------------------------------
# Laplacian and harmonicity
# --------------------------------------------------------------------------------------


def test_laplacian_and_is_harmonic():
    assert laplacian(X**2 * Y + Z**4) == 2 * Y + 12 * Z**2
    assert laplacian(5) == 0
    assert simplify(laplacian(1 / sqrt(R2))) == 0
    assert is_harmonic(X * Y * Z)
    assert is_harmonic(X**3 - 3 * X * Y**2)
    assert not is_harmonic(X**2)
    assert not is_harmonic(sqrt(R2))
    u, v = symbols("u v", real=True)
    assert is_harmonic(u**2 - v**2, vars=(u, v))
    assert not is_harmonic(u**2 + v**2, vars=(u, v))
    assert is_harmonic(
        u**2 - Symbol("w", real=True) ** 2, vars=(u, v, Symbol("w", real=True))
    )
    assert is_harmonic("x*y - z")


# --------------------------------------------------------------------------------------
# Fischer decomposition
# --------------------------------------------------------------------------------------


def reconstruct(pieces, gens=(X, Y, Z)):
    r2 = sum(g**2 for g in gens)
    return sum(r2**k * h for k, h in pieces.items())


def test_fischer_x_squared_example():
    pieces = fischer_decomposition(X**2)
    assert set(pieces) == {0, 1}
    assert expand(pieces[0] - (X**2 - R2 / 3)) == 0
    assert pieces[1] == Rational(1, 3)


def test_fischer_x_fourth_matches_legendre():
    # The top piece of x^4 is (8/35) r^4 P_4(x/r) (the zonal harmonic around the x axis).
    pieces = fischer_decomposition(X**4)
    expected = Rational(8, 35) * (35 * X**4 - 30 * X**2 * R2 + 3 * R2**2) / 8
    assert expand(pieces[0] - expected) == 0
    assert (
        expand(pieces[0] - (X**4 - Rational(6, 7) * X**2 * R2 + Rational(3, 35) * R2**2))
        == 0
    )
    assert pieces[2] == Rational(1, 5)


def random_polynomial(degree, gens, homogeneous):
    terms = [
        int(RNG.integers(-5, 6)) * mono
        for deg in ([degree] if homogeneous else range(degree + 1))
        for mono in monomials(deg, gens)
    ]
    return sum(terms)


@pytest.mark.parametrize("homogeneous", [True, False])
@pytest.mark.parametrize("degree", [0, 1, 2, 3, 5, 6])
def test_fischer_reconstructs_and_pieces_are_harmonic(degree, homogeneous):
    p = random_polynomial(degree, (X, Y, Z), homogeneous)
    pieces = fischer_decomposition(p)
    assert expand(reconstruct(pieces) - p) == 0
    for k, h in pieces.items():
        assert expand(direct_laplacian(h)) == 0
        if homogeneous:
            poly = Poly(h, X, Y, Z)
            assert poly.is_homogeneous and poly.total_degree() == degree - 2 * k


def test_fischer_uniqueness_on_known_decomposition():
    h0 = solid_harmonic(4, 3, real=True)
    h1 = X * Y - Z**2 / 2 + X**2 / 2  # harmonic, degree 2
    h3 = Rational(7, 3)
    p = expand(h0 + R2 * h1 + R2**3 * h3)
    pieces = fischer_decomposition(p)
    assert set(pieces) == {0, 1, 3}
    assert expand(pieces[0] - h0) == 0
    assert expand(pieces[1] - h1) == 0
    assert pieces[3] == h3


def test_fischer_symbolic_coefficients_and_other_dimensions():
    a = Symbol("a")
    pieces = fischer_decomposition(a * X**2 + X * Y)
    assert expand(reconstruct(pieces) - (a * X**2 + X * Y)) == 0
    assert simplify(pieces[1] - a / 3) == 0
    u, v = symbols("u v", real=True)
    pieces2 = fischer_decomposition(u**2, vars=(u, v))
    assert expand(pieces2[0] - (u**2 - v**2) / 2) == 0
    assert pieces2[1] == Rational(1, 2)
    gens4 = symbols("t0:4", real=True)
    p4 = random_polynomial(4, gens4, True)
    pieces4 = fischer_decomposition(p4, vars=gens4)
    assert expand(reconstruct(pieces4, gens4) - p4) == 0
    for h in pieces4.values():
        assert expand(direct_laplacian(h, gens4)) == 0


def test_fischer_edge_cases():
    assert fischer_decomposition(0) == {}
    assert fischer_decomposition(R2) == {1: 1}
    assert fischer_decomposition("x**2") == fischer_decomposition(X**2)
    with pytest.raises(ValueError, match="polynomial"):
        fischer_decomposition(1 / X)
    with pytest.raises(ValueError, match="polynomial"):
        fischer_decomposition(sqrt(R2))
    with pytest.raises(ValueError, match="Cartesian"):
        fischer_decomposition(LEGENDRE_X**2)
    with pytest.raises(ValueError, match="Cartesian"):
        fischer_decomposition(TH * X)
    with pytest.raises(TypeError):
        fischer_decomposition(True)
    with pytest.raises(TypeError):
        fischer_decomposition(X, vars=X)
    with pytest.raises(ValueError):
        fischer_decomposition(X, vars=(X, X))


# --------------------------------------------------------------------------------------
# Projection onto harmonics
# --------------------------------------------------------------------------------------


def test_projection_matches_quadrature_projection():
    pytest.importorskip("scipy.special")
    p = 3 * X**3 * Y - 2 * X * Z**2 + Y**2 + 4 * Z - 1
    nodes, weights = np.polynomial.legendre.leggauss(10)
    phis = 2 * np.pi * np.arange(20) / 20
    ct, ph = np.meshgrid(nodes, phis, indexing="ij")
    theta = np.arccos(ct)
    st = np.sin(theta)
    grid = (st * np.cos(ph), st * np.sin(ph), ct)
    w = np.outer(weights, np.full(20, 2 * np.pi / 20))
    p_grid = evaluate(p, grid)
    test_theta, test_phi, test_xyz = sphere_points()
    for n in range(6):
        expected = np.zeros(test_theta.shape, dtype=complex)
        for m in range(-n, n + 1):
            coeff = np.sum(w * p_grid * np.conj(scipy_y(n, m, theta, ph)))
            expected += coeff * scipy_y(n, m, test_theta, test_phi)
        got = evaluate(project_onto_harmonics(p, n), test_xyz)
        np.testing.assert_allclose(got, expected, atol=1e-12)


def test_projection_homogeneous_default_and_idempotence():
    assert expand(project_onto_harmonics(X**2) - (X**2 - R2 / 3)) == 0
    assert project_onto_harmonics(X**2, 0) == Rational(1, 3)
    assert project_onto_harmonics(X**2, 1) == 0
    assert project_onto_harmonics(X**2, 7) == 0
    assert project_onto_harmonics(0) == 0
    h = project_onto_harmonics(X**3 * Y + Z**4)
    assert expand(project_onto_harmonics(h) - h) == 0
    assert expand(direct_laplacian(h)) == 0
    with pytest.raises(ValueError, match="homogeneous"):
        project_onto_harmonics(X**2 + X)


# --------------------------------------------------------------------------------------
# Kelvin transform
# --------------------------------------------------------------------------------------


def test_kelvin_of_regular_is_irregular():
    _, _, xyz = sphere_points(6)
    point = tuple(1.3 * c for c in xyz)
    for n in range(5):
        for m in range(-n, n + 1):
            k = kelvin_transform(solid_harmonic(n, m))
            np.testing.assert_allclose(
                evaluate(k, point),
                evaluate(solid_harmonic(n, m, kind="irregular"), point),
                rtol=1e-12,
                atol=1e-14,
            )


def test_kelvin_involution_identity_on_sphere_and_harmonicity():
    _, _, xyz = sphere_points(6)
    point = tuple(0.6 * c for c in xyz)
    for f in (
        X**2 * Y + 3 * Z - 1,
        solid_harmonic(3, -2, kind="irregular"),
        X / (1 + Z**2),
    ):
        once = kelvin_transform(f)
        np.testing.assert_allclose(evaluate(once, xyz), evaluate(f, xyz), rtol=1e-12)
        twice = kelvin_transform(once)
        np.testing.assert_allclose(evaluate(twice, point), evaluate(f, point), rtol=1e-12)
    # Harmonic in, harmonic out (away from the origin).
    assert (
        simplify(direct_laplacian(kelvin_transform(X * Y - Z**2 + X**2 / 2 + Y**2 / 2)))
        == 0
    )
    u, v = symbols("u v", real=True)
    k2 = kelvin_transform(u**3 - 3 * u * v**2, vars=(u, v))
    assert simplify(direct_laplacian(k2, (u, v))) == 0
    # K[1] = 1/r in three dimensions.
    assert simplify(kelvin_transform(1) - 1 / sqrt(R2)) == 0
    assert simplify(kelvin_transform(Z) - Z / R2 ** Rational(3, 2)) == 0


# --------------------------------------------------------------------------------------
# Validation
# --------------------------------------------------------------------------------------


def test_solid_harmonic_validation():
    with pytest.raises(ValueError, match="m"):
        solid_harmonic(2, 3)
    with pytest.raises(ValueError):
        solid_harmonic(-1, 0)
    with pytest.raises(TypeError):
        solid_harmonic(2.0, 0)
    with pytest.raises(ValueError, match="kind"):
        solid_harmonic(2, 0, kind="outer")
    with pytest.raises(ValueError, match="normalization"):
        solid_harmonic(2, 0, normalization="ortho")
    with pytest.raises(TypeError):
        solid_harmonic(2, 0, real=1)
    with pytest.raises(TypeError):
        solid_harmonic(2, 0, csphase="no")
    assert solid_harmonic(0, 0, normalization="orthonormal") == 1 / (2 * sqrt(pi))
    assert solid_harmonic(np.int64(2), np.int32(0)) == solid_harmonic(2, 0)


def test_fischer_float_and_irrational_coefficients():
    # Floating-point coefficients: rounding noise in the division by |x|^2 is dropped.
    p = 0.37 * X**5 - 1.1 * X * Y**2 * Z**2 + 0.2
    pieces = fischer_decomposition(p)
    residual = Poly(expand(reconstruct(pieces) - p), X, Y, Z)
    assert max((abs(float(c)) for c in residual.coeffs()), default=0.0) < 1e-12
    for h in pieces.values():
        lap = Poly(expand(direct_laplacian(h)), X, Y, Z)
        assert max((abs(float(c)) for c in lap.coeffs()), default=0.0) < 1e-12
    projection = Poly(project_onto_harmonics(0.5 * X**3, 1), X, Y, Z)
    assert projection.monoms() == [(1, 0, 0)]
    assert projection.coeffs()[0] == pytest.approx(0.3, rel=1e-14)
    # Coefficients with pi and square roots stay exact.
    s = solid_harmonic(3, 2, normalization="orthonormal")
    assert fischer_decomposition(s) == {0: s}
    q = pi * X**2 + sqrt(2) * Z**3
    pieces = fischer_decomposition(q)
    assert expand(reconstruct(pieces) - q) == 0
    assert expand(pieces[1] - (pi / 3 + 3 * sqrt(2) * Z / 5)) == 0


# --------------------------------------------------------------------------------------
# Regressions from the review
# --------------------------------------------------------------------------------------


def test_foreign_xyz_symbols_are_rejected_not_taken_as_constants():
    from sympy.abc import x, y, z

    real_y = Symbol("y", real=True)
    for call in (
        lambda: is_harmonic(x**2),
        lambda: laplacian(x**2),
        lambda: fischer_decomposition(x**2 + y**2),
        lambda: project_onto_harmonics(z**2),
        lambda: kelvin_transform(x),
        lambda: is_harmonic(real_y**2),
        lambda: fischer_decomposition(real_y**2 + X),
        lambda: laplacian(Symbol("Z") ** 2),  # same name as Z, other assumptions
    ):
        with pytest.raises(ValueError, match="vars="):
            call()
    # With vars= the user's symbols are the variables; strings map x, y, z to X, Y, Z.
    assert laplacian(x**2, vars=(x, y, z)) == 2
    assert is_harmonic(x**2, vars=(x, y, z)) is False
    assert fischer_decomposition(x**2 + y**2 + z**2, vars=(x, y, z)) == {1: 1}
    assert laplacian("x**2") == 2
    # An explicit vars=(X, Y, Z) is the default: same checks, same string names.
    assert laplacian("x**2", vars=(X, Y, Z)) == 2
    with pytest.raises(ValueError, match="vars="):
        laplacian(x**2, vars=(X, Y, Z))
    with pytest.raises(ValueError, match="Legendre"):
        laplacian(LEGENDRE_X**2, vars=(X, Y, Z))
    # Other symbols are still coefficients.
    a = Symbol("a")
    assert laplacian(a * X**2) == 2 * a


def test_fischer_float_input_has_no_noise_pieces():
    pieces = fischer_decomposition(1.0 * R2**3)
    assert list(pieces) == [3]
    assert float(pieces[3]) == pytest.approx(1.0, rel=1e-14)
    # X^2 r^2 = r^2 (X^2 - r^2/3) + r^4/3: exactly the keys 1 and 2.
    pieces = fischer_decomposition(2.5 * X**2 * R2)
    assert sorted(pieces) == [1, 2]
    exact = {1: Rational(5, 2) * (X**2 - R2 / 3), 2: Rational(5, 6)}
    for k, h in pieces.items():
        diff_poly = Poly(expand(h - exact[k]), X, Y, Z)
        assert max((abs(float(c)) for c in diff_poly.coeffs()), default=0.0) < 1e-14
    # Higher degree: the threshold follows the size of the input, and no real piece of
    # a float polynomial is chopped (same keys and terms as the exact decomposition).
    pieces = fischer_decomposition(1.0 * R2**8)
    assert list(pieces) == [8]
    assert float(pieces[8]) == pytest.approx(1.0, rel=1e-13)
    exact_pieces = fischer_decomposition(X**12 + X**6 * Y**4)
    float_pieces = fischer_decomposition(1.0 * (X**12 + X**6 * Y**4))
    assert sorted(float_pieces) == sorted(exact_pieces)
    for k, h in exact_pieces.items():
        h_float = Poly(float_pieces[k], X, Y, Z)
        assert h_float.monoms() == Poly(h, X, Y, Z).monoms()
        residual = Poly(expand(float_pieces[k] - h), X, Y, Z)
        assert max(abs(float(c)) for c in residual.coeffs()) < 1e-12
    # Complex floating-point coefficients, and a projection that must vanish.
    pieces = fischer_decomposition((1.0 + 2.0j) * R2**2 * Z)
    assert list(pieces) == [2]
    assert project_onto_harmonics(1.0 * R2**2, 2) == 0


def _mp_solid(n, m, point, real, racah):
    mpmath = pytest.importorskip("mpmath")
    with mpmath.workdps(40):
        x, y, z = (mpmath.mpf(float(c)) for c in point)
        r = mpmath.sqrt(x * x + y * y + z * z)
        theta = mpmath.atan2(mpmath.sqrt(x * x + y * y), z)
        phi = mpmath.atan2(y, x)

        def lib_y(order):  # the library's Y = (-1)^m times mpmath's (with CS phase)
            return (-1) ** order * mpmath.spherharm(n, order, theta, phi)

        if not real:
            value = lib_y(m)
        elif m > 0:
            value = mpmath.sqrt(2) * mpmath.re(lib_y(m))
        elif m < 0:
            value = mpmath.sqrt(2) * mpmath.im(lib_y(-m))
        else:
            value = mpmath.re(lib_y(0))
        if racah:
            value *= mpmath.sqrt(4 * mpmath.pi / (2 * n + 1))
        return complex(value * r**n)


@pytest.mark.parametrize(
    ("n", "m", "real", "norm"),
    [
        (0, 0, False, "orthonormal"),
        (3, -2, False, "orthonormal"),
        (7, 5, True, "racah"),
        (12, -9, True, "orthonormal"),
        (20, 10, False, "racah"),
        (40, 40, False, "orthonormal"),  # lambdify of the exact polynomial fails here
    ],
)
def test_solid_harmonic_xyz_matches_mpmath(n, m, real, norm):
    points = RNG.normal(size=(6, 3))
    values = solid_harmonic(n, m, points, real=real, normalization=norm)
    assert values.shape == (6,)
    assert values.dtype == (np.float64 if real else np.complex128)
    for point, value in zip(points, values, strict=True):
        reference = _mp_solid(n, m, point, real, norm == "racah")
        assert abs(value - reference) <= 1e-12 * abs(reference)


def test_solid_harmonic_xyz_agrees_with_exact_polynomial():
    point = (Rational(1, 3), Rational(-2, 5), Rational(3, 4))
    for n, m, real, csphase in [
        (4, 3, False, True),
        (5, -2, True, False),
        (6, 0, True, True),
    ]:
        expr = solid_harmonic(n, m, real=real, csphase=csphase)
        exact = complex(expr.subs(dict(zip((X, Y, Z), point, strict=True))).evalf(30))
        value = solid_harmonic(n, m, [float(c) for c in point], real=real, csphase=csphase)
        assert isinstance(value, float if real else complex)
        assert value == pytest.approx(exact, rel=1e-13, abs=1e-15)


def test_solid_harmonic_xyz_irregular_shapes_and_validation():
    points = RNG.normal(size=(2, 4, 3))
    regular = solid_harmonic(3, 1, points)
    irregular = solid_harmonic(3, 1, points, kind="irregular")
    assert irregular.shape == (2, 4)
    r = np.linalg.norm(points, axis=-1)
    np.testing.assert_allclose(irregular, regular / r**7, rtol=1e-13)
    # At the origin the regular harmonic is 0 (n > 0) or constant (n = 0).
    assert solid_harmonic(2, 1, (0.0, 0.0, 0.0)) == 0
    assert solid_harmonic(0, 0, (0, 0, 0), real=True) == pytest.approx(1.0)
    for bad in ((1.0, 2.0), [[1.0, 2.0]], 1.0, "xyz", (1j, 0, 0), True):
        with pytest.raises(TypeError, match="xyz"):
            solid_harmonic(2, 0, bad)
    with pytest.raises(TypeError, match="vars"):
        solid_harmonic(2, 0, (1.0, 0.0, 0.0), vars=(X, Y, Z))
    with pytest.raises(ValueError, match="m"):
        solid_harmonic(2, 3, (1.0, 0.0, 0.0))
