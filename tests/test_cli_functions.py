"""CLI: the new options of legendre, associated-legendre and spherical-harmonic.

The values are checked against independent references: scipy with the Condon-Shortley
phase removed, mpmath, and exact sympy values.
"""

from __future__ import annotations

import csv
import io
import json
import math

import numpy as np
import pytest

pytest.importorskip("typer")

from typer.testing import CliRunner  # noqa: E402

from polyharmonics.cli import _parsing  # noqa: E402
from polyharmonics.cli.app import app  # noqa: E402

runner = CliRunner()


@pytest.fixture(autouse=True)
def _isolate(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def invoke(*args: str, input: str | None = None):
    result = runner.invoke(app, list(args), input=input)
    assert "Traceback" not in result.output, result.output
    return result


def as_json(*args: str):
    result = invoke(*args, "--format", "json")
    assert result.exit_code == 0, result.output
    return json.loads(result.stdout)


def as_complex(value):
    return complex(value["re"], value["im"]) if isinstance(value, dict) else value


# Help and completion.


def test_help_lists_the_panels_and_completion():
    result = invoke("--help")
    assert result.exit_code == 0
    for text in ("--install-completion", "Other families", "selfcheck", "wigner-3j"):
        assert text in result.output


# Ranges.


def test_degree_ranges():
    assert _parsing.parse_degrees("0..3,7", ranges=True) == [0, 1, 2, 3, 7]
    assert _parsing.parse_degrees("2:4", ranges=True) == [2, 3, 4]
    records = as_json("legendre", "0..3", "--at", "0.5")
    assert [r["n"] for r in records] == [0, 1, 2, 3]


def test_pair_ranges():
    parse = _parsing.parse_pairs
    assert parse("2:*", ranges=True) == [(2, m) for m in range(-2, 3)]
    assert parse("n=0..1", ranges=True) == [(0, 0), (1, -1), (1, 0), (1, 1)]
    # pairs with |m| > n produced by a range are dropped, explicit ones are kept
    assert parse("0..2:2", ranges=True) == [(2, 2)]
    assert parse("1:2", ranges=True) == [(1, 2)]
    assert parse("1..2:-1..0", ranges=True) == [(1, -1), (1, 0), (2, -1), (2, 0)]


@pytest.mark.parametrize(
    "args",
    [
        ["legendre", "3..1"],
        ["legendre", "0..200000"],
        ["associated-legendre", "0..1:5..6"],
        ["associated-legendre", "n="],
        ["spherical-harmonic", "1:a..2"],
    ],
)
def test_range_errors(args):
    assert invoke(*args).exit_code == 2


def test_large_ranges_warn():
    # The warning counts the degrees the ranges expand to (> 1000), not how large they
    # are: low degrees reach the threshold without evaluating P_n up to n = 1500.
    degrees = ",".join(["0..9"] * 101)
    result = invoke("legendre", degrees, "--at", "0.5", "--format", "csv", "-q")
    assert result.exit_code == 0
    assert "Warning" in result.stderr
    assert "expands to 1010 functions" in result.stderr


# Formats.


def test_legendre_json_csv_latex_digits_quiet():
    records = as_json("legendre", "2,3", "--at", "0.5,-0.25")
    exact = {(2, 0.5): -1 / 8, (3, 0.5): -7 / 16, (2, -0.25): -13 / 32}
    for r in records:
        if (r["n"], r["x"]) in exact:
            assert r["value"] == pytest.approx(exact[r["n"], r["x"]], rel=1e-15)

    result = invoke("legendre", "2", "--at", "0.3", "--format", "csv")
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    assert rows == [{"function": "P", "n": "2", "x": "0.3", "value": rows[0]["value"]}]
    assert float(rows[0]["value"]) == pytest.approx(1.5 * 0.09 - 0.5, rel=1e-15)

    result = invoke("legendre", "3", "--at", "0.3", "--digits", "4", "-q")
    assert result.stdout.strip() == f"{2.5 * 0.027 - 1.5 * 0.3:.4g}"

    result = invoke("legendre", "2", "--format", "latex")
    assert result.stdout.strip() == r"P_{2}(x) = \frac{3 x^{2}}{2} - \frac{1}{2}"
    # --at is an alias of --eval, and --format latex works with values
    result = invoke("legendre", "2", "--eval", "0.5", "--format", "latex")
    assert result.stdout.strip() == "P_{2}(0.5) = -0.125"


def test_symbolic_json():
    (record,) = as_json("associated-legendre", "2:1", "--polar")
    assert record["n"] == 2 and record["m"] == 1
    assert "sin" in record["expr"] and r"\sin" in record["latex"]
    assert all(
        ord(c) < 128 for c in invoke("spherical-harmonic", "1:1", "--format", "json").stdout
    )


def test_latex_flag_conflicts_with_other_formats():
    assert invoke("legendre", "2", "-l", "--format", "json").exit_code == 2
    assert invoke("legendre", "2", "-l", "--points", "p.txt").exit_code == 2


# Conventions against scipy (with the Condon-Shortley phase removed).


def test_associated_legendre_conventions_against_scipy():
    special = pytest.importorskip("scipy.special")
    xs = [-0.7, 0.2, 0.9]
    for norm, scipy_norm in (("unnormalized", False), ("orthonormal", True)):
        records = as_json(
            "associated-legendre",
            "4:-3..3",
            "--at",
            ",".join(map(str, xs)),
            "--normalization",
            norm,
        )
        for r in records:
            n, m, x = r["n"], r["m"], r["x"]
            ref = special.assoc_legendre_p(n, m, x, norm=scipy_norm) * (-1.0) ** m
            assert r["value"] == pytest.approx(ref, rel=1e-12, abs=1e-13)
    records = as_json("associated-legendre", "3:2", "--at", "0.4", "--csphase")
    ref = special.assoc_legendre_p(3, 2, 0.4)
    assert records[0]["value"] == pytest.approx(ref, rel=1e-13)


def test_spherical_harmonic_real_and_complex_against_scipy():
    special = pytest.importorskip("scipy.special")
    th, ph = 0.7, 2.1
    for r in as_json("spherical-harmonic", "3:*", "--at", f"{th}:{ph}"):
        ref = (-1.0) ** r["m"] * special.sph_harm_y(r["n"], r["m"], th, ph)
        assert as_complex(r["value"]) == pytest.approx(ref, rel=1e-12, abs=1e-14)
    for r in as_json("spherical-harmonic", "3:*", "--at", f"{th}:{ph}", "--real"):
        n, m = r["n"], r["m"]
        y = (-1.0) ** abs(m) * special.sph_harm_y(n, abs(m), th, ph)
        ref = y.real if m == 0 else math.sqrt(2) * (y.real if m > 0 else y.imag)
        assert r["value"] == pytest.approx(ref, rel=1e-12, abs=1e-14)
    (r,) = as_json("spherical-harmonic", "2:1", "--at", f"{th}:{ph}", "--csphase")
    assert as_complex(r["value"]) == pytest.approx(special.sph_harm_y(2, 1, th, ph))


def test_derivatives_against_finite_differences():
    h = 1e-6
    records = as_json("associated-legendre", "3:1", "--polar", "--at", "0.6", "--diff", "2")
    (r,) = records

    def f(t):
        return as_json("associated-legendre", "3:1", "--polar", "--at", str(t))[0]["value"]

    assert r["d1"] == pytest.approx((f(0.6 + h) - f(0.6 - h)) / (2 * h), rel=1e-7)
    assert r["d2"] == pytest.approx((f(0.6 + h) - 2 * f(0.6) + f(0.6 - h)) / h**2, rel=1e-3)
    text = invoke("spherical-harmonic", "2:1", "--at", "0.5:0.3", "--diff", "1").stdout
    assert "Y₂¹(0.5, 0.3) =" in text and "Y₂¹'(0.5, 0.3) =" in text


# Backends.


def test_mpmath_backend_prints_all_digits():
    mpmath = pytest.importorskip("mpmath")
    result = invoke(
        "associated-legendre",
        "5:2",
        "--at",
        "0.3",
        "--backend",
        "mpmath",
        "--dps",
        "40",
        "-q",
    )
    assert result.exit_code == 0
    with mpmath.workdps(60):
        ref = mpmath.legenp(5, 2, mpmath.mpf(0.3))  # (-1)^2 = 1: no phase to remove
    assert len(result.stdout.strip().lstrip("-").replace(".", "")) >= 38
    assert mpmath.mpf(result.stdout.strip()) == pytest.approx(ref, rel=1e-35)


def test_sympy_backend_is_exact():
    result = invoke("legendre", "3", "--at", "1/3", "--backend", "sympy", "-q")
    assert result.stdout.strip() == "-11/27"  # (5x³ - 3x)/2 at x = 1/3
    (r,) = as_json("spherical-harmonic", "1:0", "--at", "pi/3:0", "--backend", "sympy")
    assert r["value"] == "sqrt(3)/(4*sqrt(pi))"


@pytest.mark.parametrize(
    "args",
    [
        ["legendre", "2", "--dps", "30", "--at", "0.1"],
        ["legendre", "2", "--backend", "mpmath"],
        ["associated-legendre", "2:1", "--backend", "mpmath", "--at", "0.1", "--diff", "1"],
        ["legendre", "2", "--branch-cut", "3", "--at", "2"],
    ],
)
def test_backend_errors(args):
    assert invoke(*args).exit_code == 2


# Functions of the second kind and branch cuts.


def test_second_kind_against_mpmath():
    mpmath = pytest.importorskip("mpmath")
    (r,) = as_json("legendre", "3", "-Q", "--at", "0.4")
    assert r["function"] == "Q"
    assert r["value"] == pytest.approx(float(mpmath.legenq(3, 0, 0.4)), rel=1e-13)
    (r,) = as_json("legendre", "2", "-Q", "--at", "2+1j", "--branch-cut", "3")
    ref = complex(mpmath.legenq(2, 0, mpmath.mpc(2, 1), type=3))
    assert as_complex(r["value"]) == pytest.approx(ref, rel=1e-12)
    (r,) = as_json("associated-legendre", "2:1", "-Q", "--at", "0.3")
    ref = -float(mpmath.legenq(2, 1, 0.3))  # remove the phase (-1)^1
    assert r["value"] == pytest.approx(ref, rel=1e-12)


def test_branch_cut_three_off_the_interval():
    mpmath = pytest.importorskip("mpmath")
    (r,) = as_json("associated-legendre", "2:1", "--at", "1.5", "--branch-cut", "3")
    # off the cut there is no Condon-Shortley phase to remove (Hobson's definition)
    ref = complex(mpmath.legenp(2, 1, 1.5, type=3))
    assert as_complex(r["value"]) == pytest.approx(ref, rel=1e-12)
    assert invoke("associated-legendre", "2:1", "--at", "1.5").exit_code == 2
    assert (
        invoke("associated-legendre", "2:1", "--polar", "--branch-cut", "3").exit_code == 2
    )


# Points from files.


def test_points_from_text_csv_npy_and_stdin(tmp_path):
    (tmp_path / "x.csv").write_text("x\n0.1\n# comment\n0.5\n", encoding="utf-8")
    records = as_json("legendre", "2", "--points", "x.csv")
    assert [r["x"] for r in records] == [0.1, 0.5]
    assert records[1]["value"] == pytest.approx(-0.125)

    np.save(tmp_path / "angles.npy", np.array([[0.3, 0.1], [1.2, 2.0]]))
    records = as_json("spherical-harmonic", "1:0", "--points", "angles.npy")
    assert [r["theta"] for r in records] == [0.3, 1.2]
    expected = math.sqrt(3 / (4 * math.pi)) * math.cos(1.2)
    assert as_complex(records[1]["value"]) == pytest.approx(expected)

    result = invoke(
        "legendre", "1", "--points", "-", "--format", "csv", input="0.25 \n0.75\n"
    )
    assert result.exit_code == 0
    assert result.stdout.splitlines()[1:] == ["P,1,0.25,0.25", "P,1,0.75,0.75"]


@pytest.mark.parametrize("content", ["0.1\nabc\n", "0.1,0.2\n0.3\n", "nan\n", ""])
def test_bad_points_files(tmp_path, content):
    (tmp_path / "p.txt").write_text(content, encoding="utf-8")
    assert invoke("legendre", "2", "--points", "p.txt").exit_code == 2


def test_points_and_at_are_exclusive(tmp_path):
    (tmp_path / "p.txt").write_text("0.1\n", encoding="utf-8")
    assert invoke("legendre", "2", "--points", "p.txt", "--at", "0.2").exit_code == 2
    assert invoke("legendre", "2", "--points", "missing.txt").exit_code == 2
    # one column for a spherical harmonic is not enough
    assert invoke("spherical-harmonic", "1:1", "--points", "p.txt").exit_code == 2
