"""CLI: export, table, selfcheck, accuracy, cache, report and the global options."""

from __future__ import annotations

import csv
import io
import json
import re

import pytest

pytest.importorskip("typer")

from typer.testing import CliRunner  # noqa: E402

from polyharmonics.cli.app import app  # noqa: E402

runner = CliRunner()


@pytest.fixture(autouse=True)
def _isolate(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("POLYHARMONICS_DISK_CACHE", raising=False)
    yield
    from polyharmonics.cache import disable_disk_cache

    disable_disk_cache()


def invoke(*args: str):
    result = runner.invoke(app, list(args))
    assert "Traceback" not in result.output, result.output
    return result


# export


def test_export_latex_fixes_the_index_braces():
    result = invoke("export", "associated-legendre", "10:-3", "--no-note")
    assert result.exit_code == 0
    assert result.stdout.startswith("P_{10}^{-3}(x) = ")
    result = invoke("export", "spherical-harmonic", "1:1", "--real")
    assert result.stdout.startswith("S_{1}^{1}(\\theta, \\varphi) = ")
    assert "real" in result.stdout


def test_export_document_mathml_and_code(tmp_path):
    result = invoke(
        "export", "legendre", "0..2", "--document", "--title", "Legendre", "-o", "p.tex"
    )
    assert result.exit_code == 0, result.output
    text = (tmp_path / "p.tex").read_text(encoding="utf-8")
    assert text.startswith("\\documentclass") and "\\end{document}" in text
    assert "Legendre" in text
    assert invoke("export", "legendre", "1", "-o", "p.tex").exit_code == 2  # exists

    result = invoke("export", "legendre", "2", "--format", "mathml")
    assert "<math" in result.stdout and result.stdout.isascii()

    result = invoke("export", "legendre", "0,2", "--format", "python")
    namespace: dict = {}
    exec(result.stdout, namespace)  # the generated code runs and is correct
    assert namespace["ph_P_2"](0.5) == pytest.approx(-0.125)
    assert namespace["ph_P_0"](0.5) == 1

    result = invoke("export", "spherical-harmonic", "1:0", "--format", "c")
    # complex output by default for the harmonics (also the real Y_n^0)
    assert "out_re" in result.stdout and "out_im" in result.stdout


@pytest.mark.parametrize(
    "args",
    [
        ["export", "legendre", "1", "--format", "c", "--document"],
        ["export", "legendre", "1", "--title", "x"],
        ["export", "legendre", "1", "--real"],
        ["export", "spherical-harmonic", "1:0", "--polar"],
        ["export", "legendre", "1", "--csphase"],
        ["export", "legendre", "1", "--format", "cobol"],
    ],
)
def test_export_errors(args):
    assert invoke(*args).exit_code == 2


# table


def test_table_formats(tmp_path):
    result = invoke("table", "legendre", "2", "--format", "csv")
    assert result.exit_code == 0
    rows = list(csv.reader(io.StringIO(result.stdout)))
    assert rows[1:] == [["0", "1"], ["1", "x"], ["2", "3*x**2/2 - 1/2"]]

    result = invoke("table", "spherical-harmonic", "1", "--format", "json")
    assert result.stdout.isascii()
    json.loads(result.stdout)

    result = invoke("table", "associated-legendre", "1", "--at", "0.5", "--format", "csv")
    rows = list(csv.reader(io.StringIO(result.stdout)))
    assert any("0.8660254038" in cell for row in rows for cell in row)  # P_1^1(0.5)

    result = invoke("table", "legendre", "3", "-o", "p.tex", "--caption", "a_b")
    assert result.exit_code == 0, result.output
    text = (tmp_path / "p.tex").read_text(encoding="utf-8")
    assert "\\begin{tabular}" in text or "\\begin{table}" in text
    assert "a\\_b" in text
    assert invoke("table", "legendre", "1", "--backend", "mpmath").exit_code == 2


# selfcheck and accuracy


def test_selfcheck_list_and_one_identity(tmp_path):
    result = invoke("selfcheck", "--list")
    assert result.exit_code == 0
    name = result.stdout.split(":")[0].strip()
    result = invoke(
        "selfcheck", "--identity", name, "--no-symbolic", "--no-scipy", "--json", "r.json"
    )
    assert result.exit_code == 0, result.output
    report = json.loads((tmp_path / "r.json").read_text(encoding="utf-8"))
    assert report["failed"] == 0 and report["results"][0]["name"] == name
    assert invoke("selfcheck", "--identity", "no_such_identity").exit_code == 2


def test_selfcheck_failure_gives_exit_code_1(monkeypatch):
    from polyharmonics import checks

    real = checks.selfcheck

    def failing(**kwargs):
        report = real(**kwargs)
        result = report.results[0]
        bad = type(result)(**{**result.__dict__, "passed": False})
        return type(report)(
            results=(bad,), elapsed=report.elapsed, environment=report.environment
        )

    monkeypatch.setattr(checks, "selfcheck", failing)
    name = invoke("selfcheck", "--list").stdout.split(":")[0].strip()
    result = invoke("selfcheck", "-i", name, "--no-symbolic", "--no-scipy", "-q")
    assert result.exit_code == 1


def test_accuracy_small_table(tmp_path):
    result = invoke(
        "accuracy",
        "P",
        "--degrees",
        "0,5",
        "--compare",
        "polyharmonics",
        "--format",
        "json",
    )
    assert result.exit_code == 0, result.output
    rows = json.loads(result.stdout)
    assert {row["n"] for row in rows} == {0, 5}
    assert rows[0]["max_ulp_error"] == 0  # P_0 = 1 exactly
    assert rows[1]["max_ulp_error"] < 50
    args = ("accuracy", "legendre", "--degrees", "5", "--compare", "polyharmonics")
    result = invoke(*args, "--fail-above", "1000", "-o", "acc.csv", "--format", "csv")
    assert result.exit_code == 0, result.output
    assert "polyharmonics" in (tmp_path / "acc.csv").read_text(encoding="utf-8")
    # the error of P_5 is a few ulps (more than 0.01): the CI gate fails
    assert invoke(*args, "--fail-above", "0.01").exit_code == 1
    assert invoke("accuracy", "nope").exit_code == 2
    assert invoke("accuracy", "P", "--degrees", "1", "--n-max", "3").exit_code == 2


# cache and global options


def test_cache_commands(tmp_path):
    folder = tmp_path / "cache"
    result = invoke("--cache-dir", str(folder), "legendre", "7")
    assert result.exit_code == 0
    info = invoke("--cache-dir", str(folder), "cache", "info", "--format", "json")
    data = json.loads(info.stdout)
    assert data["enabled"] is True and data["entries"] >= 1
    result = invoke("cache", "clear", "--dir", str(folder))
    assert re.match(r"Removed \d+ entr", result.stdout)
    data = json.loads(
        invoke("--cache-dir", str(folder), "cache", "info", "--format", "json").stdout
    )
    assert data["entries"] == 0
    text = invoke("--no-cache", "cache", "info").stdout
    assert "Enabled: no" in text
    assert invoke("--no-cache", "--cache-dir", str(folder), "cache", "info").exit_code == 2


def test_global_quiet_and_report_alias():
    result = invoke("-q", "legendre", "2", "--at", "0.5", "-t")
    assert result.exit_code == 0
    assert invoke("report", "--help").exit_code == 0
    assert "compare" in invoke("report", "--help").stdout


def test_accuracy_option_errors_name_the_option():
    result = invoke("accuracy", "legendre", "--degrees", "5", "--compare", "bogus")
    assert result.exit_code == 2 and "'--compare'" in result.output
    assert "unknown candidate 'bogus'" in result.output
    for function in ("legendre", "Pnm"):
        result = invoke("accuracy", function, "--degrees", "5", "-n", "weird")
        assert result.exit_code == 2 and "'--normalization'" in result.output
    result = invoke("accuracy", "Pnm", "--degrees", "5", "--orders", "9")
    assert result.exit_code == 2 and "'--orders'" in result.output


def test_library_messages_are_written_with_the_cli_options(tmp_path):
    result = invoke("table", "legendre", "2", "--dps", "30", "--at", "0.3")
    assert result.exit_code == 2
    assert "'--dps'" in result.output and "--backend mpmath" in result.output
    assert "backend='mpmath'" not in result.output
    result = invoke("table", "legendre", "3", "-o", str(tmp_path / "t.xyz"))
    assert result.exit_code == 2 and "'--format'" in result.output
    assert "format=..." not in result.output
    result = invoke("associated-legendre", "2:1", "--at", "1.5")
    assert result.exit_code == 2
    output = " ".join(result.output.split())
    assert "--polar" in output and "--branch-cut 3" in output
    assert "polar=True" not in output and "'--at'" in output
