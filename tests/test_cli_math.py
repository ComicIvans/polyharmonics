"""CLI: other families, analysis on the sphere, coupling and rotations, applications.

References are independent of the implementation: scipy, mpmath, sympy.physics.wigner,
closed forms and exact identities.
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest

pytest.importorskip("typer")

from typer.testing import CliRunner  # noqa: E402

from polyharmonics.cli.app import app  # noqa: E402

runner = CliRunner()


@pytest.fixture(autouse=True)
def _isolate(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def invoke(*args: str):
    result = runner.invoke(app, list(args))
    assert "Traceback" not in result.output, result.output
    return result


def as_json(*args: str):
    result = invoke(*args, "--format", "json")
    assert result.exit_code == 0, result.output
    return json.loads(result.stdout)


def as_complex(value):
    return complex(value["re"], value["im"]) if isinstance(value, dict) else value


# Other families.


def test_gegenbauer_and_jacobi_against_scipy():
    special = pytest.importorskip("scipy.special")
    (r,) = as_json("gegenbauer", "3", "3/2", "--at", "0.4")
    assert r["value"] == pytest.approx(special.eval_gegenbauer(3, 1.5, 0.4), rel=1e-13)
    # negative parameters are positional numbers, not options
    (r,) = as_json("jacobi", "3", "-1/2", "1/2", "--at", "0.3")
    assert r["value"] == pytest.approx(special.eval_jacobi(3, -0.5, 0.5, 0.3), rel=1e-13)
    result = invoke("gegenbauer", "2", "1/2")  # C_2^(1/2) = P_2
    assert "3⋅x" in result.stdout
    assert invoke("gegenbauer", "2", "abc").exit_code == 2
    assert invoke("jacobi", "2", "1/0", "0", "--at", "0.1").exit_code == 2


def test_zonal_is_the_scaled_legendre_polynomial():
    (r,) = as_json("zonal", "3", "--at", "0.2")
    p3 = (5 * 0.2**3 - 3 * 0.2) / 2
    assert r["value"] == pytest.approx(7 / (4 * math.pi) * p3, rel=1e-14)


def test_spin_weighted_harmonic():
    # spin 0 is the ordinary harmonic; -2 2 1 parses with a negative first argument
    th, ph = 0.8, 0.4
    (r0,) = as_json("spin", "0", "2", "1", "--at", f"{th}:{ph}")
    (y,) = as_json("spherical-harmonic", "2:1", "--at", f"{th}:{ph}")
    assert as_complex(r0["value"]) == pytest.approx(as_complex(y["value"]))
    (r,) = as_json("spin", "-2", "2", "2", "--at", f"{th}:{ph}")
    # |_{-2}Y_2^2| = sqrt(5/(64 pi)) (1 + cos θ)^2 (the dominant gravitational-wave mode)
    expected = math.sqrt(5 / (64 * math.pi)) * (1 + math.cos(th)) ** 2
    assert abs(as_complex(r["value"])) == pytest.approx(expected, rel=1e-12)
    assert invoke("spin", "1", "1", "0", "--eth").exit_code == 0
    assert invoke("spin", "1", "1", "0", "--eth", "--eth-bar").exit_code == 2


def test_hyperspherical():
    data = as_json("hyperspherical", "2", "--d", "4", "--indices")
    assert data["dimension"] == 9 == len(data["labels"])  # (n + 1)^2 in d = 4
    result = invoke("hyperspherical", "1", "--d", "3", "--labels", "0", "--at", "0.3,0.1")
    assert result.exit_code == 0
    value = complex(result.stdout.split("=")[1].strip())
    assert value == pytest.approx(math.sqrt(3 / (4 * math.pi)) * math.cos(0.3))
    assert invoke("hyperspherical", "2", "--d", "4").exit_code == 2


def test_solid_harmonics():
    (r,) = as_json("solid-harmonic", "1", "0", "--at", "1:2:3")
    assert as_complex(r["value"]) == pytest.approx(3.0)  # Racah R_1^0 = z
    result = invoke("harmonic-basis", "1", "--format", "json")
    exprs = {r["m"]: r["expr"] for r in json.loads(result.stdout)}
    assert exprs == {-1: "Y", 0: "Z", 1: "X"}
    (r,) = as_json("harmonic-projection", "x**2")
    assert r["expr"] == "2*X**2/3 - Y**2/3 - Z**2/3"
    parts = as_json("harmonic-projection", "x**2", "--fischer")
    assert [p["expr"] for p in parts] == ["2*X**2/3 - Y**2/3 - Z**2/3", "1/3"]
    assert invoke("harmonic-projection", "sin(x)").exit_code == 2


def test_zernike():
    (r,) = as_json("zernike", "4", "-2", "--at", "0.5:0.3")
    expected = (4 * 0.5**4 - 3 * 0.5**2) * math.sin(0.6)
    assert r["value"] == pytest.approx(expected, rel=1e-14)
    data = as_json("zernike-index", "--noll", "11")
    assert data == {"n": 4, "m": 0, "noll": 11, "osa": 12}
    assert invoke("zernike", "3", "0").exit_code == 2  # n - m odd
    assert invoke("zernike", "2", "0", "--noll", "4").exit_code == 2


# Analysis on the sphere.


def test_quadrature_nodes():
    special = pytest.importorskip("scipy.special")
    rows = as_json("quad", "nodes", "5")
    x, w = special.roots_legendre(5)
    assert [r["node"] for r in rows] == pytest.approx(list(x), abs=1e-15)
    assert [r["weight"] for r in rows] == pytest.approx(list(w), abs=1e-15)
    rows = as_json("quad", "nodes", "2", "--exact")
    assert [r["node"] for r in rows] == ["-sqrt(3)/3", "sqrt(3)/3"]


def test_quadrature_bench_and_orthocheck(tmp_path):
    rows = as_json("quad", "bench", "-L", "3", "--rules", "gl,mc", "--degrees", "2")
    assert {r["rule"] for r in rows} == {"gl", "montecarlo"}
    assert next(r for r in rows if r["rule"] == "gl")["max_error"] < 1e-13
    assert invoke("quad", "bench", "--rules", "nope").exit_code == 2
    assert invoke("quad", "orthocheck", "4").exit_code == 0
    data = as_json("quad", "orthocheck", "2", "--rule", "dh")
    assert data["passed"] is True


def test_expand_cos_squared():
    # cos²θ = (1/3) + (2/3) P_2: c_00 = 2√π/3, c_20 = 4√(5π)/15
    rows = as_json("expand", "cos(th)**2", "3")
    values = {(r["n"], r["m"]): as_complex(r["c"]) for r in rows}
    assert set(values) == {(0, 0), (2, 0)}
    assert values[0, 0] == pytest.approx(2 * math.sqrt(math.pi) / 3)
    assert values[2, 0] == pytest.approx(4 * math.sqrt(5 * math.pi) / 15)
    rows = as_json("expand", "x**2", "2", "--symbolic")
    assert {(r["n"], r["m"]): r["c"] for r in rows} == {
        (0, 0): "2*sqrt(pi)/3",
        (2, 0): "4*sqrt(5)*sqrt(pi)/15",
    }
    rows = as_json("expand", "cos(th)**2", "2", "--spectrum")
    assert sum(r["S_n"] for r in rows) == pytest.approx(4 * math.pi / 5)  # ∫cos⁴θ
    assert invoke("expand", "cos(th)**2 + y", "2").exit_code == 2


def test_series():
    rows = as_json("series", "Abs(x)", "--nmax", "4")
    assert [r["a_n"] for r in rows] == ["1/2", "0", "5/8", "0", "-3/16"]
    rows = as_json("series", "cos(th)**2", "--sphere", "--nmax", "2")
    assert [(r["n"], r["m"]) for r in rows] == [(0, 0), (2, 0)]
    result = invoke("series", "x**2", "--nmax", "2", "--format", "latex")
    assert result.stdout.strip() == r"x^{2}"
    assert invoke("series", "x", "--method", "quadrature", "--timeout", "1").exit_code == 2


def test_funk_hecke_and_addition_theorem():
    # λ_n of exp(x) in d = 3 is 4π i_n(1) (modified spherical Bessel function)
    special = pytest.importorskip("scipy.special")
    rows = as_json("funk-hecke", "exp(x)", "0", "--to", "2", "--method", "quad")
    for r in rows:
        assert as_complex(r["lambda"]) == pytest.approx(
            4 * math.pi * special.spherical_in(r["n"], 1.0), rel=1e-12
        )
    # d = 2 (the circle): λ_n = 2 ∫_0^π e^{cos t} cos(nt) dt = 2π I_n(1)
    rows = as_json("funk-hecke", "exp(x)", "0", "--to", "2", "--dim", "2")
    for r in rows:
        assert as_complex(r["lambda"]) == pytest.approx(
            2 * math.pi * special.iv(r["n"], 1.0), rel=1e-12
        )
    data = as_json("addition-theorem", "4", "0.3", "1.0", "2.0", "-0.5")
    assert data["passed"] is True
    assert (
        invoke("addition-theorem", "1", "pi/3", "0", "pi/4", "pi/2", "--exact").exit_code
        == 0
    )


# Coupling and rotations.


def test_coupling_against_sympy_physics():
    wigner = pytest.importorskip("sympy.physics.wigner")
    from sympy import Rational, sympify

    half = Rational(1, 2)
    data = as_json("wigner-3j", "1", "1", "0", "1", "-1", "0")
    assert sympify(data["value"]) == wigner.wigner_3j(1, 1, 0, 1, -1, 0)
    data = as_json("wigner-6j", "1", "1", "1", "1", "1", "1")
    assert sympify(data["value"]) == wigner.wigner_6j(1, 1, 1, 1, 1, 1)
    data = as_json("clebsch-gordan", "1/2", "1/2", "1/2", "-1/2", "1", "0")
    assert sympify(data["value"]) == wigner.clebsch_gordan(half, half, 1, half, -half, 0)
    data = as_json("gaunt", "1", "1", "2", "0", "0", "0")
    assert sympify(data["value"]) == wigner.gaunt(1, 1, 2, 0, 0, 0)
    data = as_json("wigner-3j", "1", "1", "0", "1", "-1", "0", "--float")
    assert data["value"] == pytest.approx(1 / math.sqrt(3))
    assert invoke("wigner-3j", "1", "1", "0").exit_code == 2
    assert invoke("gaunt", "1", "1", "2", "0", "0", "1/2").exit_code == 2


def test_products():
    rows = as_json("legendre-product", "1", "1")
    assert {r["L"]: r["a"] for r in rows} == {0: "1/3", 2: "2/3"}
    rows = as_json("harmonic-product", "1", "0", "1", "0")
    # Y_1^0² = (1/(2√π)) Y_0^0 + (1/√(5π)) Y_2^0
    from sympy import pi, sqrt, sympify

    values = {(r["L"], r["M"]): sympify(r["c"]) for r in rows}
    assert values[0, 0].equals(1 / (2 * sqrt(pi)))
    assert values[2, 0].equals(1 / sqrt(5 * pi))


def test_wigner_d_is_orthogonal_and_matches_the_small_d():
    data = as_json("wigner-d", "2", "0.3", "1.1", "-0.4")
    d = np.array([[as_complex(v) for v in row] for row in data["matrix"]])
    assert d @ d.conj().T == pytest.approx(np.eye(5), abs=1e-13)
    small = as_json("wigner-d", "1", "1.1", "--small")
    # d^1_{00}(β) = cos β (no phase on the diagonal)
    assert small["matrix"][1][1] == pytest.approx(math.cos(1.1))
    result = invoke("wigner-d", "1", "beta", "--small", "--format", "latex")
    assert r"\cos" in result.stdout
    assert invoke("wigner-d", "1", "0.1", "0.2").exit_code == 2


def test_negative_angles_are_not_read_as_short_options():
    # click would split -1e-3 into -e (an option) and -3 if wigner-d had one-letter flags
    a = as_json("wigner-d", "1", "-1e-3", "0", "0")
    b = as_json("wigner-d", "1", "-0.001", "0", "0")
    assert a == b
    data = as_json("wigner-d", "1", "-beta", "0", "0")
    assert "beta" in json.dumps(data)


def test_text_tables_are_not_truncated():
    result = invoke("wigner-d", "2", "0.3", "1.1", "-0.4")
    assert result.exit_code == 0 and "…" not in result.stdout
    result = invoke("quad", "nodes", "2", "--dps", "60")
    assert result.exit_code == 0 and "…" not in result.stdout
    assert sum(c.isdigit() for c in result.stdout) > 2 * 60  # every digit is printed


def test_rotate_preserves_the_power(tmp_path):
    rng = np.random.default_rng(1)
    coefficients = rng.normal(size=9) + 1j * rng.normal(size=9)
    np.save(tmp_path / "c.npy", coefficients)
    result = invoke("rotate", "c.npy", "0.2", "-1.0", "0.7", "--output", "out.npy")
    assert result.exit_code == 0, result.output
    rotated = np.load(tmp_path / "out.npy")
    for n in range(3):
        block = slice(n * n, (n + 1) ** 2)
        assert np.sum(abs(rotated[block]) ** 2) == pytest.approx(
            np.sum(abs(coefficients[block]) ** 2)
        )
    (tmp_path / "c.txt").write_text("1\n0 0.5 0\n", encoding="utf-8")
    rows = as_json("rotate", "c.txt", "0", "0", "0")
    assert [as_complex(r["c"]) for r in rows] == pytest.approx([1, 0, 0.5, 0])
    assert invoke("rotate", "c.txt", "0", "0").exit_code == 2


# Applications.


def test_orbital():
    result = invoke("orbital", "2", "1", "1", "--real")
    assert "2px" in result.stdout and "E_2 = -1/8 hartree" in result.stdout
    (r,) = as_json("orbital", "1", "0", "0", "--at", "1:0:0")
    assert abs(as_complex(r["value"])) == pytest.approx(math.exp(-1) / math.sqrt(math.pi))
    (r,) = as_json("orbital", "1", "0", "0", "--at", "1:0:0", "--Z", "2")
    assert abs(as_complex(r["value"])) == pytest.approx(
        math.sqrt(8 / math.pi) * math.exp(-2)
    )
    assert invoke("orbital", "2", "2", "0").exit_code == 2


def test_multipole_dipole():
    rows = as_json(
        "multipole", "--charge", "1,0,0,1", "--charge", "-1,0,0,-1", "--nmax", "1"
    )
    values = {(r["n"], r["m"]): r["q_nm"] for r in rows}
    assert values[1, 0] == "sqrt(3)/sqrt(pi)"  # √(4π/3) · p, p = 2
    assert values[0, 0] == "0"
    result = invoke(
        "multipole", "--charge", "1,0,0,1", "--charge=-1,0,0,-1", "--potential", "-l"
    )
    assert r"\frac{2 \cos{\left(\theta \right)}}{r^{2}}" in result.stdout


@pytest.mark.parametrize(
    "args",
    [
        ["wigner-3j", "1", "1", "2", "0", "0", "0", "--foo"],
        ["wigner-3j", "1", "1", "2", "0", "0", "0", "--formt", "json"],
        ["clebsch-gordan", "1", "0", "1", "0", "2", "0", "-z"],
        ["jacobi", "3", "-1/2", "1/2", "--bogus=1"],
    ],
)
def test_unknown_options_of_commands_with_negative_arguments(args):
    # Negative numbers are arguments, but a mistyped option is still an unknown option
    # (not one more value of the arguments).
    result = runner.invoke(app, args)
    assert result.exit_code == 2
    assert "No such option" in result.output
    assert "expected" not in result.output


def test_negative_arguments_and_known_options_still_work():
    (r,) = as_json("jacobi", "3", "-1/2", "1/2", "--at", "0.3")
    assert r["value"] == pytest.approx(-0.1075, rel=1e-13)
    assert invoke("wigner-3j", "1", "1", "2", "-1", "1", "0").exit_code == 0
    result = invoke("wigner-3j", "1", "1", "2", "-1", "1", "0", "--format=json")
    assert json.loads(result.stdout)["value"] == "sqrt(30)/30"
