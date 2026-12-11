"""Smoke tests of the command line interface (needs the "cli" extra)."""

from __future__ import annotations

import csv
import io
import locale
import os
import stat
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("typer")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt  # noqa: E402
from rich.console import Console  # noqa: E402
from typer.testing import CliRunner  # noqa: E402

from polyharmonics.cli import _bench_engine as engine  # noqa: E402
from polyharmonics.cli import _common, benchmark_cmd  # noqa: E402
from polyharmonics.cli.app import app  # noqa: E402

runner = CliRunner()


@pytest.fixture(autouse=True)
def _isolate(tmp_path, monkeypatch):
    """Run every test in a temporary folder and never open a window."""
    monkeypatch.chdir(tmp_path)
    shown: list[int] = []
    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: shown.append(1))
    yield shown
    plt.close("all")


def invoke(*args: str):
    result = runner.invoke(app, list(args))
    assert "Traceback" not in result.output, result.output
    return result


# Help, version and missing dependencies.


def test_help():
    result = invoke("--help")
    assert result.exit_code == 0
    for command in ("legendre", "associated-legendre", "spherical-harmonic", "plot2d"):
        assert command in result.output
    assert "Orthogonal" in result.output
    assert invoke("benchmark", "--help").exit_code == 0


def test_version():
    result = invoke("--version")
    assert result.exit_code == 0
    assert "version" in result.output


def test_missing_cli_extra(monkeypatch, capsys):
    import polyharmonics.__main__ as entry_point

    monkeypatch.setitem(sys.modules, "typer", None)
    for name in ("polyharmonics.cli.app", "polyharmonics.cli._common"):
        monkeypatch.delitem(sys.modules, name, raising=False)
    with pytest.raises(SystemExit) as exc_info:
        entry_point.app()
    assert exc_info.value.code == 1
    assert 'pip install "polyharmonics[cli]"' in capsys.readouterr().err


def test_entry_point_is_light_and_survives_a_cp1252_pipe(tmp_path):
    """The real entry point: no heavy imports, Unicode output to a non-UTF-8 pipe."""
    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONUTF8", "COLUMNS")}
    root = str(Path(__file__).resolve().parents[1])
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [root, env.get("PYTHONPATH")]))
    env["PYTHONIOENCODING"] = "cp1252"
    process = subprocess.run(
        [sys.executable, "-X", "importtime", "-m", "polyharmonics", "legendre", "2"],
        capture_output=True,
        env=env,
        cwd=tmp_path,
        timeout=120,
        check=False,
    )
    stderr = process.stderr.decode("utf-8", errors="replace")
    assert process.returncode == 0, stderr
    assert "P₂(x) =" in process.stdout.decode("utf-8")
    imported = {line.rpartition("|")[2].strip() for line in stderr.splitlines()}
    for heavy in ("matplotlib", "scipy", "pandas", "tabulate"):
        assert heavy not in imported, f"{heavy} is imported by a simple command"


def test_configure_stdio_makes_cp1252_output_safe(monkeypatch):
    stream = io.TextIOWrapper(io.BytesIO(), encoding="cp1252")
    monkeypatch.setattr(sys, "stdout", stream)
    _common.configure_stdio()
    print("P₂¹(θ, φ)", file=stream)
    stream.flush()
    assert stream.buffer.getvalue().decode("utf-8").strip() == "P₂¹(θ, φ)"


def test_color_is_applied(monkeypatch):
    assert f"{_common.Color.red}" == "red"
    buffer = io.StringIO()
    console = Console(file=buffer, force_terminal=True, color_system="standard")
    monkeypatch.setattr(_common, "console", console)
    _common.print_result("hello [x]", _common.Color.red)
    assert "\x1b[1;31mhello [x]" in buffer.getvalue()


# Commands that print the functions.


def test_legendre():
    result = invoke("legendre", "0,2")
    assert result.exit_code == 0
    assert "P₀(x) =" in result.output
    assert "P₂(x) =" in result.output

    result = invoke("legendre", "2", "--eval", "0.5,1")
    assert result.exit_code == 0
    assert "P₂(0.5) = -0.125" in result.output
    assert "P₂(1.0) = 1.0" in result.output

    result = invoke("legendre", "10", "-l", "-p", "-c", "RED", "-t")
    assert result.exit_code == 0
    assert r"P_{10}(\cos\theta) = " in result.output
    assert "θ" not in result.stdout


def test_associated_legendre():
    result = invoke("associated-legendre", "10:-1", "--latex")
    assert result.exit_code == 0
    assert "P_{10}^{-1}(x) = " in result.output

    result = invoke("associated-legendre", "2:1,1:2", "--eval", "0.5")
    assert result.exit_code == 0
    assert "P₂¹(0.5) = 1.29903810567665" in result.output
    assert "P₁²(0.5) = 0.0" in result.output

    result = invoke("associated-legendre", "1:1", "--polar", "--eval", "2")
    assert result.exit_code == 0
    assert "P₁¹(cos(2.0)) = 0.90929742682568" in result.output

    result = invoke("associated-legendre", "1:1", "--polar")
    assert "P₁¹(cos(θ)) =" in result.output
    assert "sin(θ)" in result.output


def test_spherical_harmonic():
    result = invoke("spherical-harmonic", "1:1")
    assert result.exit_code == 0
    assert "Y₁¹(θ, φ) =" in result.output

    result = invoke("spherical-harmonic", "2:-1", "-l")
    assert result.exit_code == 0
    assert r"Y_{2}^{-1}(\theta, \varphi) = " in result.output
    assert r"\varphi" in result.output.partition("=")[2]
    assert "θ" not in result.output and "φ" not in result.output

    result = invoke("spherical-harmonic", "0:0,3:4", "--eval", "0:0")
    assert result.exit_code == 0
    assert "Y₀⁰(0.0, 0.0) = (0.2820947917738" in result.output
    assert "Y₃⁴(0.0, 0.0) = 0j" in result.output


@pytest.mark.parametrize(
    "args",
    [
        ["legendre", "a"],
        ["legendre", "2,"],
        ["legendre", "2.5"],
        ["legendre", "2", "-l", "--eval", "1"],
        ["legendre", "2", "--eval", "nan"],
        ["legendre", "2", "--eval", "x"],
        ["legendre", "2", "--color", "purple"],
        ["associated-legendre", "2:1", "--eval", "2"],
        ["associated-legendre", "2"],
        ["associated-legendre", "2:1:3"],
        ["spherical-harmonic", "1:1", "--eval", "1"],
        ["plot2d"],
        ["plot2d", "-l", "2", "--xlim", "1,0"],
        ["plot2d", "-a", "2"],
        ["plot2d", "-l", "2", "--save", "figure.unknown"],
        ["plot2d", "-l", "2", "--style", "no-such-style"],
        ["plot2d", "-l", "2", "--dpi", "0"],
        ["plotsh", "1:2"],
        ["plotsh", "2:1", "--part", "argument"],
        ["plotsh", "2:1", "--geometry", "flat"],
        ["plotsh", "2:1", "--map", "robinson"],
        ["plotsh", "2:1", "--geometry", "sphere", "--map", "mollweide"],
        ["plotsh", "2:1", "--real", "--part", "imag"],
        ["plotsh", "2:1", "--style", "no-such-style"],
        ["plotbench", "missing"],
        ["benchmark", "spherical-harmonic", "1:1", "--eval", "1:2,3:4"],
        ["benchmark", "legendre", "2", "--check"],
        ["benchmark", "legendre", "2", "--eval", "inf"],
        ["benchmark", "associated-legendre", "2:1", "--eval", "2"],
        ["benchmark", "legendre", "1", "--max-time", "0"],
        ["benchmark", "legendre", "1", "--max-time", "inf"],
        ["benchmark", "legendre", "1", "--max-time", "nan"],
        ["benchmark", "legendre", "1", "--max-time", "1e7"],
        ["benchmark", "legendre", "1", "--max-time", "1e5", "--repeat", "100"],
        ["benchmark", "legendre", "1", "--repeat", "0"],
        ["benchmark", "legendre", "1", "--eval", "0.5", "--check", "--rtol", "nan"],
        ["benchmark", "associated-legendre", "2:1", "--eval", "nan"],
        ["benchmark", "spherical-harmonic", "2:1", "--eval", "nan:1"],
        ["benchmark", "spherical-harmonic", "2:1,3:x"],
    ],
)
def test_usage_errors(args):
    result = invoke(*args)
    assert result.exit_code == 2, result.output


# Plots.


def test_plot2d(tmp_path, _isolate):
    result = invoke("plot2d", "-l", "2,10", "-a", "3:-1,12:2", "--polar", "--grid")
    assert result.exit_code == 0
    assert _isolate == [1]

    target = tmp_path / "figure"
    args = [
        "plot2d",
        "--legendre",
        "3",
        "--center-axes",
        "--eq-axes",
        "--save",
        str(target),
    ]
    result = invoke(*args, "--ylim", "-1,1", "--xlim", "-1,1", "--title", "T")
    assert result.exit_code == 0
    assert (tmp_path / "figure.png").is_file()
    assert _isolate == [1]  # --save without --show does not show the figure

    assert invoke(*args).exit_code == 2  # refuses to overwrite
    assert invoke(*args, "--force", "--show").exit_code == 0
    assert _isolate == [1, 1]


def test_plotsh(tmp_path):
    target = tmp_path / "harmonics.svg"
    result = invoke("plotsh", "0:0,2:1,3:-2,1:1", "--resolution", "20", "-o", str(target))
    assert result.exit_code == 0
    assert target.is_file()
    assert invoke("plotsh", "1:0", "--resolution", "20", "--no-show").exit_code == 0


def test_plot_dpi_style_and_title(tmp_path):
    image = pytest.importorskip("PIL.Image")
    target = tmp_path / "legendre.png"
    args = ["plot2d", "-l", "1,2", "-a", "3:1", "-o", str(target), "--dpi", "50"]
    result = invoke(*args, "--style", "ggplot", "--title", "Legendre")
    assert result.exit_code == 0, result.output
    with image.open(target) as png:
        assert png.info["dpi"] == pytest.approx((50, 50), abs=0.1)
    # The style only applies while the figure is drawn and saved.
    assert matplotlib.rcParams["axes.facecolor"] == "white"


@pytest.mark.parametrize(
    "options",
    [
        ["--part", "phase", "--geometry", "sphere"],
        ["--part", "abs2", "--real"],
        ["--map", "hammer", "--part", "imag"],
        ["--map", "equirectangular", "--real", "--title", "S"],
        ["--map", "mollweide", "--part", "phase", "--style", "dark_background"],
    ],
)
def test_plotsh_render_modes(tmp_path, options):
    target = tmp_path / "harmonics.pdf"
    result = invoke("plotsh", "2:1,3:-2", "--resolution", "12", "-o", str(target), *options)
    assert result.exit_code == 0, result.output
    assert target.stat().st_size > 0


def test_plotsh_draws_the_library_values(tmp_path, monkeypatch):
    figures = []
    real_close = plt.close

    def close(fig=None):
        figures.append(fig)
        real_close(fig)

    monkeypatch.setattr(plt, "close", close)
    target = tmp_path / "map.png"
    args = ["plotsh", "3:2", "--map", "equirectangular", "--real", "--resolution", "10"]
    result = invoke(*args, "-o", str(target), "--title", "T")
    assert result.exit_code == 0, result.output
    (fig,) = figures
    assert fig.get_suptitle() == "T"
    ax = fig.axes[0]
    assert ax.get_title() == "$S_{3}^{2}$"
    special = pytest.importorskip("scipy.special")
    edges = ax.collections[0].get_coordinates()
    centers = 0.25 * (edges[1:, 1:] + edges[:-1, 1:] + edges[1:, :-1] + edges[:-1, :-1])
    lon, lat = (np.radians(centers[..., i]) for i in (0, 1))
    # S_3^2 = sqrt(2) Re Y_3^2 and Y_lib = (-1)^m sph_harm_y.
    expected = np.sqrt(2) * special.sph_harm_y(3, 2, np.pi / 2 - lat, lon).real
    np.testing.assert_allclose(ax.collections[0].get_array(), expected, atol=1e-13)


def test_plotbench_legacy_csv(tmp_path, monkeypatch):
    # Format written by polyharmonics < 0.9 (pandas, UTF-8 header, empty skipped cells).
    legacy = tmp_path / "legacy.csv"
    legacy.write_text(
        "Pₙᵐ calc,Definition w storage,Alternative recursion\n"
        "1:1,0.01,0.02\n2:-1,0.02,TIMEOUT\n3:2,0.03,\n",
        encoding="utf-8",
    )
    # The file is read as UTF-8 whatever the locale says.
    monkeypatch.setattr(locale, "getpreferredencoding", lambda *args: "cp1252")
    loaded = engine.read_csv(legacy)
    assert loaded.kind == "associated-legendre"
    assert loaded.cells[1:] == [[0.02, engine.TIMEOUT], [0.03, engine.SKIPPED]]
    result = invoke("plotbench", str(tmp_path / "legacy"), "--save", "legacy.png", "--log")
    assert result.exit_code == 0
    assert (tmp_path / "legacy.png").is_file()


def test_plotbench_rejects_other_files(tmp_path):
    other = tmp_path / "other.csv"
    other.write_text("a,b\n1,2\n", encoding="utf-8")
    result = invoke("plotbench", str(other))
    assert result.exit_code == 1
    assert "not a polyharmonics benchmark file" in result.output


# Benchmarks (they share one worker process).


def test_benchmark_legendre_csv_and_plot(tmp_path):
    target = tmp_path / "results" / "legendre"
    target.parent.mkdir()
    args = ["benchmark", "legendre", "0,3", "--eval", "0.3", "--check"]
    result = invoke(*args, "--max-time", "120", "--csv", str(target))
    assert result.exit_code == 0, result.output
    for status in ("TIMEOUT", "ERROR", "SKIPPED"):
        assert status not in result.output
    assert "Error against SciPy" in result.output
    check_table = result.output.partition("Error against SciPy")[2]
    assert "no value" not in check_table
    assert " - " not in check_table  # every method returned a number

    with open(target.with_suffix(".csv"), encoding="utf-8", newline="") as file:
        rows = list(csv.reader(file))
    assert rows[0][:3] == ["kind", "eval", "n"]
    assert [row[2] for row in rows[1:]] == ["0", "3"]
    assert all(row[0] == "legendre" and row[1] == "0.3" for row in rows[1:])
    assert not list(Path.cwd().glob("*.csv"))  # nothing written elsewhere

    # Existing files are not overwritten (checked before running anything).
    assert invoke(*args, "--csv", str(target)).exit_code == 2

    result = invoke("plotbench", str(target), "--save", str(tmp_path / "legendre.pdf"))
    assert result.exit_code == 0, result.output
    assert (tmp_path / "legendre.pdf").is_file()


def test_benchmark_associated_legendre(tmp_path, _isolate):
    target = tmp_path / "associated.csv"
    result = invoke(
        "benchmark", "associated-legendre", "2:1,3:-2", "--max-time", "120",
        "--csv", str(target), "--plot",
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    for status in ("TIMEOUT", "ERROR", "SKIPPED"):
        assert status not in result.output
    assert _isolate == [1]
    loaded = engine.read_csv(target)
    assert loaded.kind == "associated-legendre"
    assert loaded.cases == [(2, 1), (3, -2)]
    assert all(isinstance(cell, float) for row in loaded.cells for cell in row)


def test_benchmark_spherical_harmonic():
    result = invoke(
        "benchmark", "spherical-harmonic", "1:1,2:-1", "--eval", "0.5:1", "--check",
        "--max-time", "120", "--repeat", "2",
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    assert "spherical_harmonic()" in result.output
    for status in ("TIMEOUT", "ERROR", "SKIPPED"):
        assert status not in result.output


def test_benchmark_errors_give_exit_code_1(monkeypatch):
    failing = engine.Method("broken", "math:sqrt")  # sqrt(n, m, th, phi) -> TypeError
    monkeypatch.setattr(
        benchmark_cmd, "SPHERICAL_METHODS", [*benchmark_cmd.SPHERICAL_METHODS, failing]
    )
    result = invoke("benchmark", "spherical-harmonic", "1:0", "--max-time", "120")
    assert result.exit_code == 1
    assert "ERROR" in result.output
    assert "broken failed for 1:0: TypeError" in result.output


def test_check_counts_missing_values_as_mismatches():
    result = engine.BenchResult("legendre", "0.5", [(2,)], ["a", "b", "c"])
    result.cells = [[0.1, 0.1, engine.TIMEOUT]]
    result.values = [[-0.125, None, None]]
    errors = engine.check_errors(result, lambda case: (case[0], 0.5))
    assert errors[0][0] == pytest.approx(0, abs=1e-15)
    buffer = io.StringIO()
    console = Console(file=buffer, width=200)
    assert engine.render_check(result, errors, 1e-9, console) == 1
    assert "no value" in buffer.getvalue()


def test_benchmark_timeout_and_skip():
    # The timeout kills the shared worker; the next benchmark of the process (in any
    # order, also with pytest-xdist) starts a new one.
    result = engine.run_benchmark(
        kind="legendre",
        point="",
        cases=[(1,), (2,)],
        methods=[engine.Method("sleep", "time:sleep")],
        make_args=lambda case: (10.0 * case[0],),
        max_time=0.5,
    )
    assert result.cells == [[engine.TIMEOUT], [engine.SKIPPED]]
    assert result.errors == []


# Regressions found by the final adversarial review.


def test_check_reference_handles_lpmv_nan(monkeypatch):
    """scipy's lpmv gives nan for (2, -5) and large finite values; those are not errors."""
    import scipy.special as sp

    # Both cases take the assoc_legendre_p fallback of reference_value.
    assert np.isnan(sp.lpmv(-5, 2, 0.3)) and np.isnan(sp.lpmv(90, 100, 0.3))
    # Only the methods that take milliseconds at 100:90: the definitions take 10-20 s
    # and "Recursion w/ storage" over 120 s there, and the reference does not depend on
    # the method that computed the value.
    fast = [
        method
        for method in benchmark_cmd.ASSOCIATED_METHODS
        if method.label
        in ("Recursion w/o storage", "Alternative recursion", "associated_legendre()")
    ]
    assert len(fast) == 3
    monkeypatch.setattr(benchmark_cmd, "ASSOCIATED_METHODS", fast)
    result = invoke(
        "benchmark", "associated-legendre", "2:-5,100:90", "--eval", "0.3", "--check",
        "--max-time", "120",
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    assert "nan" not in result.output
    # Every method was compared with the (fallback) reference: no "-" or "no value".
    check = result.output.split("Error against SciPy")[1]
    for case in ("2:-5", "100:90"):
        (row,) = [line for line in check.splitlines() if f" {case} " in line]
        cells = [cell.strip() for cell in row.split("│")[2:-1]]
        assert len(cells) == 3, row
        assert all(float(cell) <= 1e-9 for cell in cells), row


@pytest.mark.parametrize("target", ["associated_def_store", "associated_def_no_store"])
def test_check_reference_definitions_at_high_degree(target):
    """The --check of the definition methods at 100:90, without the benchmark worker.

    The test above leaves out "Definition w/ storage" and "Definition w/o storage",
    which take 10-20 s each inside the worker. This runs the same worker functions
    in-process (from clean caches, as the worker does) and checks them against the same
    fallback reference, mixed error and default tolerance as ``--check``. The error of
    the definition grows with the degree (about 7e-12 at 100:90).
    """
    import polyharmonics
    from polyharmonics.cli import _bench_worker

    function = getattr(_bench_worker, target)
    try:
        for n, m in ((2, -5), (100, 90)):
            polyharmonics.clear_cache()
            value = _bench_worker.as_number(function(n, m, 0.3))
            assert value is not None
            ref = engine.reference_value("associated-legendre", (n, m), (n, m, 0.3))
            assert abs(value - ref) / max(abs(ref), 1.0) <= 1e-9, (n, m, value, ref)
    finally:
        polyharmonics.clear_cache()


def test_reference_value_falls_back_to_assoc_legendre_p():
    import scipy.special as sp

    expected = float(sp.assoc_legendre_p(100, 90, 0.3)[0])  # (-1)^90 = 1
    assert engine.reference_value("associated-legendre", (100, 90), (100, 90, 0.3)) == (
        pytest.approx(expected, rel=1e-12)
    )
    assert engine.reference_value("associated-legendre", (2, -5), (2, -5, 0.3)) == 0.0


def test_unwritable_csv_is_a_usage_error_before_running(tmp_path):
    target = tmp_path / "ro.csv"
    target.write_text("")
    target.chmod(stat.S_IREAD)
    try:
        result = invoke("benchmark", "legendre", "1", "--csv", str(target), "--force")
    finally:
        target.chmod(stat.S_IREAD | stat.S_IWRITE)
    assert result.exit_code == 2, result.output
    # Rich wraps the error box, and a long temporary path can split the message.
    assert "not writable" in " ".join(result.output.replace("│", " ").split())


def test_csv_write_failure_is_an_error_message(tmp_path, monkeypatch):
    def fail(*args, **kwargs):
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(engine, "write_csv", fail)
    result = invoke("benchmark", "legendre", "1", "--csv", str(tmp_path / "out.csv"))
    assert result.exit_code == 1, result.output
    assert "cannot write" in result.output


def test_invalid_mathtext_title_is_an_error_message(tmp_path):
    result = invoke(
        "plot2d", "-l", "2", "--title", r"$\foo$", "-o", str(tmp_path / "t.png")
    )
    assert result.exit_code == 1, result.output
    assert "cannot render the figure" in result.output
    assert not (tmp_path / "t.png").exists()


def test_closed_pipe_exits_quietly(monkeypatch):
    # `polyharmonics ... | head`: the reader closes the pipe; no traceback, exit code 1.
    import polyharmonics.__main__ as entry
    import polyharmonics.cli.app as cli_app_module

    silenced = []
    monkeypatch.setattr(entry, "_silence_stdout", lambda: silenced.append(True))

    def broken(**kwargs):
        raise BrokenPipeError(32, "Broken pipe")

    monkeypatch.setattr(cli_app_module, "app", broken)
    with pytest.raises(SystemExit) as info:
        entry.app()
    assert info.value.code == 1 and silenced == [True]

    def other(**kwargs):
        raise PermissionError(13, "denied")

    monkeypatch.setattr(cli_app_module, "app", other)
    with pytest.raises(PermissionError):
        entry.app()
    assert entry._closed_stdout(BrokenPipeError(32, "Broken pipe"))
    assert not entry._closed_stdout(FileNotFoundError(2, "missing"))


def test_animate_force_help_names_the_output_option():
    result = invoke("animate", "--help")
    text = " ".join(result.output.replace("\u2502", " ").split())
    assert "Overwrite the --output file if it exists." in text
