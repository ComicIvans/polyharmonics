"""Tests of polyharmonics.coupling (3j, 6j, Clebsch-Gordan, Gaunt, products).

The references are independent of the implementation: sympy.physics.wigner (with the
convention mapping documented in the module), closed forms evaluated with mpmath,
orthogonality relations, Gauss quadrature of the library's spherical harmonics and
sympy's own Legendre polynomials.
"""

from __future__ import annotations

import itertools
import math
import textwrap
from fractions import Fraction
from pathlib import Path

import mpmath
import numpy as np
import pytest
import sympy
from sympy import S
from sympy import legendre as sympy_legendre
from sympy.physics import wigner as sw

from polyharmonics import real_spherical_harmonic, spherical_harmonic
from polyharmonics.all_degrees import synthesize
from polyharmonics.coupling import (
    clebsch_gordan,
    gaunt,
    linearize_legendre,
    product_expansion,
    wigner_3j,
    wigner_6j,
)

HALF = S(1) / 2
ROOT = Path(__file__).resolve().parents[1]


def _spins(limit2: int) -> list:
    """0, 1/2, 1, ..., limit2/2 as sympy numbers."""
    return [S(k) / 2 for k in range(limit2 + 1)]


def _projections(j) -> list:
    return [-j + k for k in range(int(2 * j) + 1)]


# ---------------------------------------------------------------------------------------
# Wigner 3j.


def test_3j_matches_sympy_integer_and_half_integer() -> None:
    count = 0
    for j1, j2 in itertools.product(_spins(5), repeat=2):
        for j3 in _spins(5):
            if (j1 + j2 + j3).is_integer is False:
                continue
            for m1 in _projections(j1):
                for m2 in _projections(j2):
                    m3 = -m1 - m2
                    ref = sw.wigner_3j(j1, j2, j3, m1, m2, m3)
                    got = wigner_3j(j1, j2, j3, m1, m2, m3)
                    assert got - ref == 0, (j1, j2, j3, m1, m2, m3)
                    approx = wigner_3j(j1, j2, j3, m1, m2, m3, exact=False)
                    assert isinstance(approx, float)
                    assert approx == pytest.approx(float(ref), abs=1e-15)
                    count += 1
    assert count > 500


@pytest.mark.parametrize(
    ("args", "expected"),
    [
        # Edmonds, table 2 / DLMF 34.3.1-34.3.5 special cases.
        ((1, 1, 0, 0, 0, 0), -1 / sympy.sqrt(3)),
        ((1, 1, 0, 1, -1, 0), 1 / sympy.sqrt(3)),
        ((1, 1, 2, 0, 0, 0), sympy.sqrt(S(2) / 15)),
        ((HALF, HALF, 1, HALF, -HALF, 0), 1 / sympy.sqrt(6)),
        ((HALF, HALF, 0, HALF, -HALF, 0), 1 / sympy.sqrt(2)),
        ((2, 2, 2, 0, 0, 0), -sympy.sqrt(S(2) / 35)),
    ],
)
def test_3j_table_values(args, expected) -> None:
    assert sympy.simplify(wigner_3j(*args) - expected) == 0


def test_3j_argument_types() -> None:
    ref = sw.wigner_3j(HALF, HALF, 1, HALF, -HALF, 0)
    half = Fraction(1, 2)
    assert wigner_3j(half, half, 1, half, -half, 0) == ref
    assert wigner_3j(0.5, 0.5, 1.0, 0.5, -0.5, 0.0) == ref
    assert wigner_3j(sympy.Float(0.5), HALF, 1, HALF, -HALF, 0) == ref
    assert wigner_3j(np.int64(1), np.int32(1), 0, 0, 0, 0) == -sympy.sqrt(3) / 3
    assert wigner_3j(np.float32(0.5), HALF, 1, HALF, -HALF, 0) == ref


def test_zero_dimensional_arrays_are_scalars() -> None:
    # Regression: a 0-d float array was rejected while a 0-d int array was accepted.
    ref = sw.wigner_3j(HALF, HALF, 1, HALF, -HALF, 0)
    assert wigner_3j(np.array(0.5), 0.5, 1, 0.5, -0.5, 0) == ref
    assert wigner_3j(np.array(1), 1, 0, 0, 0, 0) == -sympy.sqrt(3) / 3
    assert clebsch_gordan(np.array(0.5), np.array(0.5), HALF, -HALF, 1, 0) == (
        sw.clebsch_gordan(HALF, HALF, 1, HALF, -HALF, 0)
    )
    assert wigner_6j(np.array(1.0), 1, 1, 1, 1, 1) == S(1) / 6
    with pytest.raises(ValueError):
        wigner_3j(np.array(0.25), 1, 1, 0, 0, 0)
    with pytest.raises(TypeError):
        wigner_3j(np.array(True), 1, 1, 0, 0, 0)
    with pytest.raises(TypeError, match="shape"):
        wigner_3j(np.array([1]), 1, 0, 0, 0, 0)
    with pytest.raises(TypeError, match="shape"):
        wigner_6j(np.array([0.5, 0.5]), 1, 1, 1, 1, 1)


def test_huge_arguments_raise_value_error() -> None:
    # Regression: math.factorial raised OverflowError for j >= 2**31.
    for j in (2**29, 2**31, 10**12):
        with pytest.raises(ValueError, match="at most"):
            wigner_3j(j, j, 0, 0, 0, 0)
        with pytest.raises(ValueError, match="at most"):
            wigner_6j(1, 1, 1, 1, 1, j)
        with pytest.raises(ValueError, match="at most"):
            clebsch_gordan(j, 0, j, 0, 0, 0)
        with pytest.raises(ValueError, match="at most"):
            gaunt(j, j, 0, 0, 0, 0)
        with pytest.raises(ValueError, match="at most"):
            product_expansion(j, 0, 1, 0)
        with pytest.raises(ValueError, match="at most"):
            linearize_legendre(j, 1)
    with pytest.raises(ValueError, match="at most"):
        wigner_3j(Fraction(2**30 - 1, 2), HALF, 2**29 - 1, HALF, -HALF, 0)
    # A huge projection with a small j is just a selection-rule zero.
    assert wigner_3j(1, 1, 0, 2**40, -(2**40), 0) is S.Zero


STATIC_SNIPPET = textwrap.dedent(
    """
    from fractions import Fraction
    from typing import assert_type

    import numpy as np
    from sympy import Expr, S

    from polyharmonics.coupling import clebsch_gordan, gaunt, wigner_3j, wigner_6j

    assert_type(wigner_3j(1, 1, 0, 0, 0, 0), Expr)
    assert_type(wigner_3j(S(1) / 2, 0.5, 1, Fraction(1, 2), -0.5, 0), Expr)
    assert_type(wigner_3j(np.int64(1), np.float32(1), 0, 0, 0, 0, exact=False), float)
    assert_type(wigner_6j(1, 1, 1, 1, 1, 1, exact=False), float)
    assert_type(clebsch_gordan(1, 1, 1, -1, 2, 0), Expr)
    assert_type(gaunt(1, 1, 2, 1, 1, 2, conjugate_third=True, exact=False), float)

    # Non-numbers must be rejected statically (warn_unused_ignores flags a miss).
    wigner_3j("a", 1, 0, 0, 0, 0)  # type: ignore[call-overload]
    wigner_6j(1, 1, 1, 1, 1, [1])  # type: ignore[call-overload]
    clebsch_gordan([1], 1, 1, -1, 2, 0)  # type: ignore[call-overload]
    """
)


def test_static_types_reject_non_numbers(tmp_path, mypy_cache_dir) -> None:
    # Regression: sympy's untyped Basic in the Spin alias made it Any for mypy.
    mypy_api = pytest.importorskip("mypy.api")
    source = tmp_path / "typed_coupling_code.py"
    source.write_text(STATIC_SNIPPET, encoding="utf-8")
    stdout, stderr, status = mypy_api.run(
        [
            "--config-file",
            str(ROOT / "pyproject.toml"),
            "--cache-dir",
            str(mypy_cache_dir),
            "--no-error-summary",
            "--hide-error-context",
            str(source),
        ]
    )
    assert status == 0, stdout + stderr


@pytest.mark.parametrize(
    ("args", "error"),
    [
        ((True, 1, 0, 0, 0, 0), TypeError),
        (("1", 1, 0, 0, 0, 0), TypeError),
        ((1 + 0j, 1, 0, 0, 0, 0), TypeError),
        ((0.3, 1, 1, 0, 0, 0), ValueError),
        ((Fraction(1, 3), 1, 1, 0, 0, 0), ValueError),
        ((S(1) / 3, 1, 1, 0, 0, 0), ValueError),
        ((-1, 1, 1, 0, 0, 0), ValueError),
        ((1, 1, 1, 0.25, 0, 0), ValueError),
        ((float("nan"), 1, 1, 0, 0, 0), ValueError),
        ((sympy.pi, 1, 1, 0, 0, 0), TypeError),
    ],
)
def test_3j_invalid_arguments(args, error) -> None:
    with pytest.raises(error):
        wigner_3j(*args)


def test_3j_exact_must_be_bool() -> None:
    with pytest.raises(TypeError):
        wigner_3j(1, 1, 0, 0, 0, 0, exact=1)  # type: ignore[call-overload]


@pytest.mark.parametrize(
    "args",
    [
        (1, 1, 1, 1, 1, 1),  # m1 + m2 + m3 != 0
        (1, 1, 3, 0, 0, 0),  # triangle
        (1, 2, 1, 2, -2, 0),  # |m1| > j1
        (1, 1, 1, 0, 0, 0),  # j1 + j2 + j3 odd with m = 0
        (1, HALF, HALF, HALF, 0, -HALF),  # j1 - m1 not an integer
        (HALF, HALF, HALF, HALF, -HALF, 0),  # j1 + j2 + j3 not an integer
    ],
)
def test_3j_selection_rules(args) -> None:
    assert wigner_3j(*args) is S.Zero
    assert wigner_3j(*args, exact=False) == 0.0


def test_3j_orthogonality() -> None:
    # Σ_{m1, m2} (2 j3 + 1) (j1 j2 j3; m1 m2 m3)(j1 j2 j3'; m1 m2 m3') = δ δ (DLMF 34.3.18)
    j1, j2 = Fraction(7, 2), Fraction(5, 2)
    pairs = [
        (j3, m3) for j3 in range(1, 7) for m3 in [Fraction(k) for k in range(-j3, j3 + 1)]
    ]
    for (j3, m3), (k3, n3) in itertools.combinations_with_replacement(pairs, 2):
        if m3 != n3:
            continue
        total = 0.0
        for m1 in [j1 - k for k in range(int(2 * j1) + 1)]:
            m2 = -m1 - m3
            if abs(m2) > j2:
                continue
            total += wigner_3j(j1, j2, j3, m1, m2, m3, exact=False) * wigner_3j(
                j1, j2, k3, m1, m2, n3, exact=False
            )
        expected = 1.0 / (2 * j3 + 1) if (j3, m3) == (k3, n3) else 0.0
        assert total == pytest.approx(expected, abs=1e-14)


def test_3j_second_orthogonality() -> None:
    # Σ_{j3, m3} (2 j3 + 1) (j1 j2 j3; m1 m2 m3)(j1 j2 j3; m1' m2' m3) = δ δ (DLMF 34.3.16)
    j1, j2 = 3, 2
    states = [(m1, m2) for m1 in range(-j1, j1 + 1) for m2 in range(-j2, j2 + 1)]
    for (m1, m2), (n1, n2) in itertools.product(states, repeat=2):
        if m1 + m2 != n1 + n2:
            continue
        m3 = -m1 - m2
        total = sum(
            (2 * j3 + 1)
            * wigner_3j(j1, j2, j3, m1, m2, m3, exact=False)
            * wigner_3j(j1, j2, j3, n1, n2, m3, exact=False)
            for j3 in range(j1 - j2, j1 + j2 + 1)
        )
        assert total == pytest.approx(float((m1, m2) == (n1, n2)), abs=1e-14)


def _ref_3j_zero_m(j1: int, j2: int, j3: int) -> mpmath.mpf:
    """Closed form of (j1 j2 j3; 0 0 0) for even J (DLMF 34.3.5), in mpmath."""
    big = j1 + j2 + j3
    g = big // 2
    f = mpmath.factorial
    val = mpmath.sqrt(f(big - 2 * j1) * f(big - 2 * j2) * f(big - 2 * j3) / f(big + 1)) * (
        f(g) / (f(g - j1) * f(g - j2) * f(g - j3))
    )
    return -val if g % 2 else val


def _ref_3j_stretched(j1: int, j2: int, m1: int, m2: int) -> mpmath.mpf:
    """Closed form of (j1 j2 j1+j2; m1 m2 -m1-m2) (DLMF 34.3.6 with symmetries)."""
    big, big_m = j1 + j2, m1 + m2
    f = mpmath.factorial
    val = mpmath.sqrt(
        f(2 * j1)
        * f(2 * j2)
        * f(big + big_m)
        * f(big - big_m)
        / (f(2 * big + 1) * f(j1 + m1) * f(j1 - m1) * f(j2 + m2) * f(j2 - m2))
    )
    return -val if (j1 - j2 + big_m) % 2 else val


def test_3j_large_j_against_closed_forms() -> None:
    with mpmath.workdps(40):
        j = 1500
        for m in (0, 7, -400, 1500):
            got = wigner_3j(j, j, 0, m, -m, 0, exact=False)
            expected = (-1) ** ((j - m) % 2) / math.sqrt(2 * j + 1)
            assert got == pytest.approx(expected, rel=1e-14)
        for j1, j2, j3 in [(1000, 1000, 1000), (800, 1300, 1700), (1200, 50, 1170)]:
            got = wigner_3j(j1, j2, j3, 0, 0, 0, exact=False)
            assert got == pytest.approx(float(_ref_3j_zero_m(j1, j2, j3)), rel=1e-14)
        for j1, j2, m1, m2 in [(700, 900, 13, -250), (1000, 400, -999, 371)]:
            got = wigner_3j(j1, j2, j1 + j2, m1, m2, -m1 - m2, exact=False)
            ref = float(_ref_3j_stretched(j1, j2, m1, m2))
            assert got == pytest.approx(ref, rel=1e-14)


def test_3j_large_j_generic_against_sympy_exact() -> None:
    # A generic symbol with heavy cancellation in the Racah sum: compare the float path
    # with sympy's exact value evaluated at 30 digits.
    args = (120, 95, 60, 17, -40, 23)
    ref = sw.wigner_3j(*args).evalf(30)
    assert wigner_3j(*args, exact=False) == pytest.approx(float(ref), rel=1e-14)
    assert wigner_3j(*args) - sw.wigner_3j(*args) == 0


def test_3j_symmetries() -> None:
    rng = np.random.default_rng(3)
    for _ in range(40):
        j1, j2 = (int(v) for v in rng.integers(0, 12, 2))
        j3 = int(rng.integers(abs(j1 - j2), j1 + j2 + 1))
        m1 = int(rng.integers(-j1, j1 + 1))
        m2 = int(rng.integers(-j2, j2 + 1))
        m3 = -m1 - m2
        value = wigner_3j(j1, j2, j3, m1, m2, m3)
        sign = -1 if (j1 + j2 + j3) % 2 else 1
        assert wigner_3j(j2, j3, j1, m2, m3, m1) == value  # cyclic
        assert wigner_3j(j2, j1, j3, m2, m1, m3) == sign * value  # odd permutation
        assert wigner_3j(j1, j2, j3, -m1, -m2, -m3) == sign * value


# ---------------------------------------------------------------------------------------
# Wigner 6j.


def test_6j_matches_sympy() -> None:
    count = 0
    for js in itertools.product(_spins(4), repeat=6):
        triads = ((0, 1, 2), (0, 4, 5), (3, 1, 5), (3, 4, 2))
        if any((js[a] + js[b] + js[c]).is_integer is False for a, b, c in triads):
            # sympy raises ValueError for non-integer triad sums; ours returns 0.
            assert wigner_6j(*js) == 0
            continue
        ref = sw.wigner_6j(*js)
        assert wigner_6j(*js) - ref == 0, js
        assert wigner_6j(*js, exact=False) == pytest.approx(float(ref), abs=1e-15)
        count += 1
    assert count > 1000


def test_6j_orthogonality() -> None:
    # Σ_x (2x+1)(2y+1) {a b x; c d y}{a b x; c d y'} = δ_{y y'} (DLMF 34.5.13)
    a, b, c, d = 2, Fraction(5, 2), Fraction(3, 2), 3
    ys = [y for y in range(8) if abs(a - d) <= y <= a + d and abs(b - c) <= y <= b + c]
    xs = [Fraction(x, 2) for x in range(0, 16)]
    for y, yp in itertools.product(ys, repeat=2):
        total = sum(
            (2 * x + 1)
            * (2 * y + 1)
            * wigner_6j(a, b, x, c, d, y, exact=False)
            * wigner_6j(a, b, x, c, d, yp, exact=False)
            for x in xs
        )
        assert total == pytest.approx(float(y == yp), abs=1e-14)


def test_6j_table_values() -> None:
    # Edmonds, table 5: {a b c; 1/2 c-1/2 b+1/2}.
    assert wigner_6j(1, 1, 1, 1, 1, 1) == S(1) / 6
    assert wigner_6j(HALF, HALF, 1, HALF, HALF, 0) == S(1) / 2
    assert wigner_6j(2, 2, 2, 2, 2, 2) == -S(3) / 70


# ---------------------------------------------------------------------------------------
# Clebsch-Gordan.


# sympy < 1.13 has known bugs in sympy.physics.wigner: clebsch_gordan is nonzero for
# some triangle-forbidden half-integer cases (1/2, -1/2, 1/2, 1/2 | 1/2, 0) and real_gaunt
# has the wrong sign for some orders, such as (2, 6, 4, -1, -2, 3).
SYMPY_WIGNER_OK = tuple(int(part) for part in sympy.__version__.split(".")[:2]) >= (1, 13)


@pytest.mark.skipif(not SYMPY_WIGNER_OK, reason="sympy < 1.13: wrong clebsch_gordan")
def test_clebsch_gordan_matches_sympy() -> None:
    for j1, j2 in itertools.product(_spins(4), repeat=2):
        for big_j in _spins(8):
            for m1 in _projections(j1):
                for m2 in _projections(j2):
                    big_m = m1 + m2
                    ref = sw.clebsch_gordan(j1, j2, big_j, m1, m2, big_m)
                    got = clebsch_gordan(j1, m1, j2, m2, big_j, big_m)
                    assert got - ref == 0, (j1, m1, j2, m2, big_j, big_m)
    assert clebsch_gordan(1, 1, 1, 0, 2, 0) == 0  # m1 + m2 != M


def test_clebsch_gordan_table_values() -> None:
    # Spin 1/2 x 1/2: triplet and singlet.
    assert clebsch_gordan(HALF, HALF, HALF, HALF, 1, 1) == 1
    assert clebsch_gordan(HALF, HALF, HALF, -HALF, 1, 0) == 1 / sympy.sqrt(2)
    assert clebsch_gordan(HALF, -HALF, HALF, HALF, 0, 0) == -1 / sympy.sqrt(2)
    # 1 x 1/2 -> 3/2 and 1/2 (Condon and Shortley table).
    assert clebsch_gordan(1, 0, HALF, HALF, S(3) / 2, HALF) == sympy.sqrt(S(2) / 3)
    assert clebsch_gordan(1, 1, HALF, -HALF, HALF, HALF) == sympy.sqrt(S(2) / 3)
    assert clebsch_gordan(1, 0, HALF, HALF, HALF, HALF) == -1 / sympy.sqrt(3)


def test_clebsch_gordan_unitarity() -> None:
    j1, j2 = Fraction(5, 2), 2
    for big_j in [Fraction(k, 2) for k in range(1, 10, 2)]:
        for big_m in [big_j - k for k in range(int(2 * big_j) + 1)]:
            total = 0.0
            for m1 in [j1 - k for k in range(int(2 * j1) + 1)]:
                total += (
                    clebsch_gordan(j1, m1, j2, big_m - m1, big_j, big_m, exact=False) ** 2
                )
            assert total == pytest.approx(1.0, abs=1e-14)


# ---------------------------------------------------------------------------------------
# Gaunt coefficients.


def _sphere_quadrature(degree: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Nodes (θ, φ) and weights exact for polynomials of the given total degree."""
    x, w = np.polynomial.legendre.leggauss(degree // 2 + 2)
    n_phi = degree + 2
    phi = 2 * np.pi * np.arange(n_phi) / n_phi
    th = np.arccos(x)
    return th[:, None], phi[None, :], (w[:, None] * (2 * np.pi / n_phi)) * np.ones(n_phi)


def _random_triples(rng: np.random.Generator, count: int, lmax: int) -> list[tuple]:
    out = []
    while len(out) < count:
        l1, l2 = (int(v) for v in rng.integers(0, lmax + 1, 2))
        l3 = int(rng.integers(abs(l1 - l2), l1 + l2 + 1))
        m1, m2 = int(rng.integers(-l1, l1 + 1)), int(rng.integers(-l2, l2 + 1))
        m3 = int(rng.choice([-m1 - m2, int(rng.integers(-l3, l3 + 1))]))
        out.append((l1, l2, l3, m1, m2, m3))
    return out


def test_gaunt_matches_sympy() -> None:
    for l1, l2, l3 in itertools.product(range(4), repeat=3):
        for m1, m2 in itertools.product(range(-l1, l1 + 1), range(-l2, l2 + 1)):
            m3 = -m1 - m2
            ref = sw.gaunt(l1, l2, l3, m1, m2, m3)
            got = gaunt(l1, l2, l3, m1, m2, m3)
            assert sympy.simplify(got - ref) == 0, (l1, l2, l3, m1, m2, m3)
            assert gaunt(l1, l2, l3, m1, m2, m3, csphase=True) == got
            assert gaunt(l1, l2, l3, m1, m2, m3, exact=False) == pytest.approx(
                float(ref), abs=1e-15
            )


def test_gaunt_quadrature_with_library_harmonics() -> None:
    rng = np.random.default_rng(11)
    for l1, l2, l3, m1, m2, m3 in _random_triples(rng, 40, 7):
        th, phi, w = _sphere_quadrature(l1 + l2 + l3)
        prod = (
            spherical_harmonic(l1, m1, th, phi)
            * spherical_harmonic(l2, m2, th, phi)
            * spherical_harmonic(l3, m3, th, phi)
        )
        integral = complex(np.sum(w * prod))
        expected = gaunt(l1, l2, l3, m1, m2, m3, exact=False)
        assert integral.real == pytest.approx(expected, abs=1e-13)
        assert abs(integral.imag) < 1e-13
        # Condon-Shortley harmonics give the same integral.
        prod_cs = (
            spherical_harmonic(l1, m1, th, phi, csphase=True)
            * spherical_harmonic(l2, m2, th, phi, csphase=True)
            * spherical_harmonic(l3, m3, th, phi, csphase=True)
        )
        assert complex(np.sum(w * prod_cs)).real == pytest.approx(expected, abs=1e-13)
        # With the third harmonic conjugated: (-1)^m3 gaunt(..., -m3).
        conj = complex(
            np.sum(
                w
                * spherical_harmonic(l1, m1, th, phi)
                * spherical_harmonic(l2, m2, th, phi)
                * np.conj(spherical_harmonic(l3, m3, th, phi))
            )
        )
        expected_conj = gaunt(l1, l2, l3, m1, m2, m3, conjugate_third=True, exact=False)
        assert conj.real == pytest.approx(expected_conj, abs=1e-13)
        assert abs(conj.imag) < 1e-13
        conj_cs = complex(
            np.sum(
                w
                * spherical_harmonic(l1, m1, th, phi, csphase=True)
                * spherical_harmonic(l2, m2, th, phi, csphase=True)
                * np.conj(spherical_harmonic(l3, m3, th, phi, csphase=True))
            )
        )
        assert conj_cs.real == pytest.approx(expected_conj, abs=1e-13)


def test_real_gaunt_quadrature_and_sympy() -> None:
    rng = np.random.default_rng(5)
    triples = _random_triples(rng, 40, 6)
    # Make sure the interesting sign patterns are present.
    triples += [(1, 1, 2, -1, 1, -2), (2, 3, 3, -2, -1, 3), (2, 2, 2, -1, -1, 2)]
    triples += [(3, 2, 3, 2, -1, -3), (1, 1, 2, 1, 1, 0), (2, 2, 4, -2, 2, -4)]
    triples += [(2, 3, 1, -1, -2, 1), (1, 2, 1, -1, 2, -1)]
    nonzero = 0
    for l1, l2, l3, m1, m2, m3 in triples:
        th, phi, w = _sphere_quadrature(l1 + l2 + l3)
        prod = (
            real_spherical_harmonic(l1, m1, th, phi)
            * real_spherical_harmonic(l2, m2, th, phi)
            * real_spherical_harmonic(l3, m3, th, phi)
        )
        integral = float(np.sum(w * prod))
        got = gaunt(l1, l2, l3, m1, m2, m3, real=True)
        approx = gaunt(l1, l2, l3, m1, m2, m3, real=True, exact=False)
        assert isinstance(approx, float)
        assert approx == pytest.approx(integral, abs=1e-13)
        assert float(got) == pytest.approx(integral, abs=1e-13)
        # sympy's real harmonics are (-1)^m S_l^m: the same coefficient (even Σm).
        if SYMPY_WIGNER_OK:
            ref = sw.real_gaunt(l1, l2, l3, m1, m2, m3)
            assert sympy.simplify(got - ref) == 0, (l1, l2, l3, m1, m2, m3)
        assert gaunt(l1, l2, l3, m1, m2, m3, real=True, csphase=True) == got
        assert gaunt(l1, l2, l3, m1, m2, m3, real=True, conjugate_third=True) == got
        nonzero += got != 0
    assert nonzero >= 10


def test_gaunt_selection_and_validation() -> None:
    assert gaunt(1, 1, 1, 0, 0, 0) is S.Zero  # odd l1 + l2 + l3
    assert gaunt(1, 1, 2, 1, 1, 1) == 0  # m1 + m2 + m3 != 0
    assert gaunt(1, 1, 5, 0, 0, 0) == 0  # triangle
    assert gaunt(1, 1, 2, 2, -2, 0) == 0  # |m1| > l1
    assert gaunt(1, 1, 2, 1, -1, 0, real=True) == 0  # odd number of negative m
    assert gaunt(1, 1, 2, 1, 1, 1, exact=False, real=True) == 0.0
    with pytest.raises(ValueError):
        gaunt(-1, 1, 2, 0, 0, 0)
    with pytest.raises(TypeError):
        gaunt(1.0, 1, 2, 0, 0, 0)  # type: ignore[call-overload]
    with pytest.raises(TypeError):
        gaunt(1, 1, 2, 0, 0, 0, csphase=1)  # type: ignore[call-overload]
    with pytest.raises(TypeError):
        gaunt(1, 1, 2, 0, 0, 0, real="yes")  # type: ignore[call-overload]
    with pytest.raises(TypeError):
        gaunt(1, 1, 2, 0, 0, 0, conjugate_third=1)  # type: ignore[call-overload]


def test_gaunt_conjugate_third_against_sympy() -> None:
    # ∫ Y1 Y2 conj(Y3) with conj(Y_l^m) = (-1)^m Y_l^-m (also true for the CS harmonics).
    for l1, l2, l3 in itertools.product(range(4), repeat=3):
        for m1, m2 in itertools.product(range(-l1, l1 + 1), range(-l2, l2 + 1)):
            m3 = m1 + m2
            ref = (-1) ** (m3 % 2) * sw.gaunt(l1, l2, l3, m1, m2, -m3)
            got = gaunt(l1, l2, l3, m1, m2, m3, conjugate_third=True)
            assert sympy.simplify(got - ref) == 0, (l1, l2, l3, m1, m2, m3)
    assert gaunt(1, 1, 2, 1, 0, -1, conjugate_third=True) == 0  # m1 + m2 != m3


def _sympy_real_gaunt(l1: int, l2: int, l3: int, mu1: int, mu2: int, mu3: int):  # noqa: ANN202
    """sympy.physics.wigner.real_gaunt's own sum, restricted to its nonzero terms.

    sympy sums ``re(U1 U2 U3) gaunt(l1, l2, l3, m1, m2, -m1 - m2)`` over every
    ``(m1, m2)`` (about 3000 exact Gaunt coefficients at l = 30), but its ``U(mu, m)``
    has the factor ``δ(|mu|, |m|)``: only ``m1 = ±mu1`` and ``m2 = ±mu2`` contribute.
    Same definitions of ``U``, ``A``, ``B`` and the same terms as sympy.
    """

    def s(e: int) -> int:
        return -1 if e % 2 else 1

    def kron(i: int, j: int) -> int:
        return 1 if i == j else 0

    def t(x: int) -> int:
        return 1 if x > 0 else 0

    def a(mu: int, m: int) -> int:
        return t(-mu) * (s(m) * kron(m, mu) - kron(m, -mu))

    def b(mu: int, m: int) -> int:
        return t(mu) * (kron(m, mu) + s(m) * kron(m, -mu))

    def u(mu: int, m: int):  # noqa: ANN202
        return kron(abs(mu), abs(m)) * (
            kron(mu, 0) * kron(m, 0) + (b(mu, m) + sympy.I * a(mu, m)) / sympy.sqrt(2)
        )

    total = S.Zero
    for m1 in sorted({mu1, -mu1}):
        for m2 in sorted({mu2, -mu2}):
            m3 = -m1 - m2
            weight = sympy.re(u(mu1, m1) * u(mu2, m2) * u(mu3, m3))
            total += weight * sw.gaunt(l1, l2, l3, m1, m2, m3)
    return total


def test_gaunt_large_degree_float() -> None:
    args = (40, 35, 25, 12, -20, 8)
    ref = sw.gaunt(*args).evalf(30)
    assert gaunt(*args, exact=False) == pytest.approx(float(ref), rel=1e-13)
    # The pruned sum is sympy's real_gaunt exactly (checked here at low degree, where
    # sympy's full loop is cheap; at l = 30 the full loop takes seconds).
    if SYMPY_WIGNER_OK:
        for case in [(2, 3, 3, -2, -1, 3), (4, 3, 5, -2, 3, -1), (6, 5, 3, -4, 2, -2)]:
            assert _sympy_real_gaunt(*case) - sw.real_gaunt(*case) == 0, case
    ref_real = _sympy_real_gaunt(30, 25, 21, -12, 20, -8).evalf(30)
    got = gaunt(30, 25, 21, -12, 20, -8, real=True, exact=False)
    assert got == pytest.approx(float(ref_real), rel=1e-13)


# ---------------------------------------------------------------------------------------
# Products of harmonics and of Legendre polynomials.


def test_product_expansion_pointwise() -> None:
    rng = np.random.default_rng(7)
    th = rng.uniform(0, np.pi, 25)
    phi = rng.uniform(0, 2 * np.pi, 25)
    for n1, n2 in [(0, 3), (1, 1), (2, 3), (4, 4), (5, 2)]:
        for m1, m2 in itertools.product(range(-n1, n1 + 1), range(-n2, n2 + 1)):
            coeffs = product_expansion(n1, m1, n2, m2, exact=False)
            assert all(big_m == m1 + m2 for _, big_m in coeffs)
            lhs = spherical_harmonic(n1, m1, th, phi) * spherical_harmonic(n2, m2, th, phi)
            rhs = sum(c * spherical_harmonic(L, M, th, phi) for (L, M), c in coeffs.items())
            np.testing.assert_allclose(rhs, lhs, atol=1e-13)
            # The same coefficients with the Condon-Shortley harmonics.
            lhs_cs = spherical_harmonic(n1, m1, th, phi, csphase=True) * spherical_harmonic(
                n2, m2, th, phi, csphase=True
            )
            rhs_cs = sum(
                c * spherical_harmonic(L, M, th, phi, csphase=True)
                for (L, M), c in coeffs.items()
            )
            np.testing.assert_allclose(rhs_cs, lhs_cs, atol=1e-13)


def test_product_expansion_real_pointwise() -> None:
    rng = np.random.default_rng(8)
    th = rng.uniform(0, np.pi, 25)
    phi = rng.uniform(0, 2 * np.pi, 25)
    for n1, n2 in [(1, 1), (2, 3), (3, 3)]:
        for m1, m2 in itertools.product(range(-n1, n1 + 1), range(-n2, n2 + 1)):
            coeffs = product_expansion(n1, m1, n2, m2, real=True, exact=False)
            lhs = real_spherical_harmonic(n1, m1, th, phi) * real_spherical_harmonic(
                n2, m2, th, phi
            )
            rhs = sum(
                c * real_spherical_harmonic(L, M, th, phi) for (L, M), c in coeffs.items()
            )
            np.testing.assert_allclose(rhs, lhs, atol=1e-13)


def test_product_expansion_exact_and_synthesize() -> None:
    exact = product_expansion(2, 1, 3, -2)
    approx = product_expansion(2, 1, 3, -2, exact=False)
    assert list(exact) == list(approx) == sorted(exact)
    for key, value in exact.items():
        assert float(value) == pytest.approx(approx[key], rel=1e-15)
    th, phi = 0.7, 2.1
    expected = spherical_harmonic(2, 1, th, phi) * spherical_harmonic(3, -2, th, phi)
    assert synthesize(approx, th, phi) == pytest.approx(expected, abs=1e-14)
    real = product_expansion(2, 1, 3, -2, real=True, exact=False)
    expected_real = real_spherical_harmonic(2, 1, th, phi) * real_spherical_harmonic(
        3, -2, th, phi
    )
    assert synthesize(real, th, phi, real=True) == pytest.approx(expected_real, abs=1e-14)
    assert product_expansion(1, 2, 3, 0) == {}
    assert product_expansion(0, 0, 0, 0) == {(0, 0): 1 / (2 * sympy.sqrt(sympy.pi))}
    with pytest.raises(ValueError):
        product_expansion(-1, 0, 1, 0)
    with pytest.raises(TypeError):
        product_expansion(1, 0, 1, 0, real=1)  # type: ignore[call-overload]


@pytest.mark.parametrize(("n1", "n2"), [(0, 0), (0, 4), (1, 1), (2, 3), (5, 4), (7, 7)])
def test_linearize_legendre_against_sympy(n1: int, n2: int) -> None:
    x = sympy.Symbol("x")
    coeffs = linearize_legendre(n1, n2)
    assert list(coeffs) == sorted(coeffs)
    product = sympy.expand(sympy_legendre(n1, x) * sympy_legendre(n2, x))
    series = sympy.expand(sum(c * sympy_legendre(L, x) for L, c in coeffs.items()))
    assert sympy.expand(product - series) == 0
    assert sum(coeffs.values()) == 1
    for L, c in coeffs.items():
        assert c == (2 * L + 1) * sw.wigner_3j(n1, n2, L, 0, 0, 0) ** 2
        assert c > 0


def test_linearize_legendre_float_and_large() -> None:
    coeffs = linearize_legendre(60, 45, exact=False)
    assert all(isinstance(v, float) for v in coeffs.values())
    assert sum(coeffs.values()) == pytest.approx(1.0, rel=1e-14)
    for L in (15, 51, 105):
        ref = (2 * L + 1) * wigner_3j(60, 45, L, 0, 0, 0, exact=False) ** 2
        assert coeffs[L] == pytest.approx(ref, rel=1e-13)
    assert linearize_legendre(3, 0) == {3: 1}
    with pytest.raises(TypeError):
        linearize_legendre(1.5, 1)  # type: ignore[call-overload]
