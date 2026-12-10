"""Benchmark 2.0: numeric benchmark against scipy, memory, reports and comparisons."""

from __future__ import annotations

import base64
import csv
import io
import json
import math

import numpy as np
import pytest

pytest.importorskip("typer")
special = pytest.importorskip("scipy.special")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt  # noqa: E402
from rich.console import Console  # noqa: E402
from sympy import preorder_traversal  # noqa: E402
from typer.testing import CliRunner  # noqa: E402

from polyharmonics import associated_legendre  # noqa: E402
from polyharmonics.cli import _bench_engine as engine  # noqa: E402
from polyharmonics.cli import _bench_worker as worker  # noqa: E402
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


def _numeric_result(times: dict[str, float], ulps: dict[str, float] | None = None):
    """A small synthetic numeric result: legendre, all mode, L = 2 and 4."""
    rows = []
    for subject, seconds in times.items():
        for L in (2, 4):
            rows.append(
                engine.NumericRow(
                    "legendre", "all", subject, L, None, 10, "-", 3,
                    seconds=seconds * L, ulp_max=(ulps or {}).get(subject, 1.0),
                )
            )  # fmt: skip
    return engine.NumericResult(rows, {"numpy": np.__version__}, {"repeat": 3, "seed": 0})


class FakeWorker:
    """Answers the jobs without a process (records them)."""

    def __init__(self, status: str = "ok", side_status: str = "ok"):
        self.status = status
        self.side_status = side_status  # of the accuracy and memory jobs
        self.jobs: list[tuple] = []

    def ensure_started(self):
        pass

    def run(self, target, args, repeat, timeout, options=None):
        self.jobs.append((target, args, options))
        if self.side_status != "ok" and (
            target.endswith("numeric_accuracy") or (options and options.get("memory"))
        ):
            return engine.Outcome(self.side_status)
        if target.endswith("numeric_accuracy"):
            return engine.Outcome("ok", seconds=0.0, value=0.5)
        if options and options.get("memory"):
            return engine.Outcome("ok", seconds=1000, extra={"peak": 1000})
        if self.status == engine.TIMEOUT:
            return engine.Outcome(engine.TIMEOUT)
        return engine.Outcome("ok", seconds=0.01 * args[3])


# The values compared by the numeric benchmark (independent of the benchmark code).


@pytest.mark.parametrize("function", engine.FUNCTIONS)
@pytest.mark.parametrize("mode", ["all", "loop"])
def test_library_and_scipy_compute_the_same_values(function, mode):
    """lib = (-1)^m scipy entry by entry, in the scipy layout used by the benchmark."""
    lib = np.asarray(
        worker.numeric_prepare(function, mode, "polyharmonics", 4, 0, 7, "orthonormal", 3)()
    )
    ref = np.asarray(
        worker.numeric_prepare(function, mode, "scipy", 4, 0, 7, "orthonormal", 3)()
    )
    assert lib.shape == ref.shape
    x = worker.numeric_points(function, 7, 3)
    if function == "legendre":
        expected = np.array([special.eval_legendre(n, x[0]) for n in range(5)])
        np.testing.assert_allclose(lib, expected, atol=1e-13)
        np.testing.assert_allclose(ref, expected, atol=1e-13)
        return
    for n in range(5):
        for m in range(-n, n + 1):
            np.testing.assert_allclose(lib[n, m], (-1) ** m * ref[n, m], atol=1e-13)
    if function == "spherical-harmonic":  # an independent value of scipy's function
        th, phi = x
        np.testing.assert_allclose(
            lib[3, -2], special.sph_harm_y(3, 2, th, phi).conj(), atol=1e-13
        )


def test_single_mode_matches_scipy_with_phase():
    x = worker.numeric_points("associated-legendre", 6, 0)[0]
    for norm, flag in (("orthonormal", True), ("unnormalized", False)):
        call = worker.numeric_prepare("associated-legendre", "single", "polyharmonics",
                                      7, 3, 6, norm, 0)  # fmt: skip
        expected = -special.assoc_legendre_p(7, 3, x, norm=flag)[0]
        np.testing.assert_allclose(call(), expected, rtol=1e-12)


def test_points_are_reproducible_and_in_range():
    a = worker.numeric_points("spherical-harmonic", 50, 7)
    b = worker.numeric_points("spherical-harmonic", 50, 7)
    np.testing.assert_array_equal(a[0], b[0])
    assert np.all((a[0] >= 0) & (a[0] <= np.pi)) and np.all(
        (a[1] >= 0) & (a[1] < 2 * np.pi)
    )
    (x,) = worker.numeric_points("legendre", 50, 7)
    assert np.all(np.abs(x) <= 1)
    assert not np.array_equal(x, worker.numeric_points("legendre", 50, 8)[0])


@pytest.mark.parametrize("subject", ["polyharmonics", "scipy"])
def test_accuracy_is_small_for_correct_values(subject):
    for function in engine.FUNCTIONS:
        ulp = worker.numeric_accuracy(function, "all", subject, 6, 0, 5, "orthonormal", 1)
        assert 0 <= ulp < 64, (function, subject, ulp)


def test_accuracy_detects_a_wrong_phase(monkeypatch):
    """Without the (-1)^m correction scipy's odd orders are off by twice their size."""
    real = worker._single

    def no_phase(function, subject, normalization, points):
        single = real(function, "scipy", normalization, points)
        return single  # scipy values judged as if they were the library's

    monkeypatch.setattr(worker, "_single", no_phase)
    ulp = worker.numeric_accuracy("associated-legendre", "single", "polyharmonics",
                                  5, 3, 4, "orthonormal", 0)  # fmt: skip
    assert ulp > 1e10


def test_memory_peak_includes_the_output_array():
    L, count = 40, 500
    args = ("legendre", "all", "polyharmonics", L, 0, count, "orthonormal", 0)
    measured = worker.run_memory(
        "polyharmonics.cli._bench_worker:numeric_prepare", args, True
    )
    assert measured["peak"] >= (L + 1) * count * 8
    assert measured["retained"] < (L + 1) * count * 8  # the output is freed


def test_expression_size():
    from sympy import Symbol

    x = Symbol("x")
    assert worker.expression_size(x) == 1
    assert worker.expression_size(x + 1) == 3  # Add(1, x)
    assert worker.expression_size([x, x + 1]) == 4
    assert worker.expression_size(0.5) is None


def test_execute_reports_errors_and_old_jobs():
    assert worker.execute(("math:sqrt", (4.0,), 1))[0:3:2] == ("ok", 2.0)
    status, message, _, _ = worker.execute(("math:sqrt", ("a",), 1, {}))
    assert status == "error" and message.startswith("TypeError")


# Engine logic with a fake worker.


def test_skips_timeouts_sizes_and_unavailable_subjects():
    fake = FakeWorker(engine.TIMEOUT)
    result = engine.run_numeric_benchmark(
        "associated-legendre", L=[2, 4, 1000], points=[3], mode=["single", "all"],
        subjects=("polyharmonics", "mpmath"), accuracy=False, max_output=2**20,
        worker=fake,
    )  # fmt: skip
    status = {(r.mode, r.subject, r.L): r.status for r in result.rows}
    assert status[("single", "polyharmonics", 2)] == engine.TIMEOUT
    assert status[("single", "polyharmonics", 4)] == engine.SKIPPED  # after a timeout
    assert status[("all", "mpmath", 2)] == engine.NOT_AVAILABLE
    big = [r for r in result.rows if r.mode == "all" and r.L == 1000]
    assert big[0].status == engine.SKIPPED and "max output" in big[0].message
    assert [r.m for r in result.rows if r.mode == "single"][:2] == [1, 1]  # half of L
    assert result.errors == []


def test_accuracy_and_memory_use_separate_jobs():
    fake = FakeWorker()
    result = engine.run_numeric_benchmark(
        "legendre", L=[3], points=[2], mode="single", subjects=("polyharmonics",),
        memory=True, worker=fake, repeat=2,
    )  # fmt: skip
    (row,) = result.rows
    assert (row.seconds, row.ulp_max, row.peak_bytes) == (0.03, 0.5, 1000)
    kinds = [(job[0].rpartition(":")[2], job[2]) for job in fake.jobs]
    assert kinds == [
        ("numeric_prepare", {"prepared": True}),
        ("numeric_accuracy", None),
        ("numeric_prepare", {"prepared": True, "memory": True}),
    ]
    assert result.environment["numpy"] == np.__version__
    assert result.options["repeat"] == 2


def test_invalid_choices():
    with pytest.raises(ValueError, match="unknown mode"):
        engine.run_numeric_benchmark("legendre", L=[1], points=[1], mode="fast",
                                     worker=FakeWorker())  # fmt: skip


def test_scaling_slopes_of_a_power_law():
    rows = [
        engine.NumericRow("spherical-harmonic", "loop", "polyharmonics", L, None, 5,
                          "orthonormal", 1, seconds=1e-6 * L**3)
        for L in (2, 8, 32)
    ]  # fmt: skip
    rows.append(
        engine.NumericRow("legendre", "all", "scipy", 0, None, 5, "-", 1, seconds=1.0)
    )
    ((*key, slope, count),) = engine.scaling_slopes(engine.NumericResult(rows))
    assert key == ["spherical-harmonic", "loop", "polyharmonics", 5]
    assert slope == pytest.approx(3.0) and count == 3


# Files.


def test_numeric_csv_and_json_round_trip(tmp_path):
    result = _numeric_result({"polyharmonics": 0.5, "scipy": 1.0}, {"scipy": math.inf})
    result.rows[0].status = engine.TIMEOUT
    result.rows[0].seconds = None
    for name in ("r.csv", "r.json"):
        written = engine.write_numeric(result, tmp_path / name)
        loaded = engine.read_results(tmp_path / name)
        assert isinstance(loaded, engine.NumericResult)
        assert [engine._row_dict(r) for r in loaded.rows] == [
            engine._row_dict(r) for r in result.rows
        ]
        assert loaded.environment == result.environment
        assert loaded.options == result.options
    assert written == [tmp_path / "r.json"]
    assert (tmp_path / "r.env.json").is_file()
    with open(tmp_path / "r.csv", encoding="utf-8", newline="") as file:
        header = next(csv.reader(file))
    assert header[0] == "schema"
    with pytest.raises(engine.CSVFormatError, match="benchmark numeric"):
        engine.read_csv(tmp_path / "r.csv")


def test_legacy_csv_formats_are_still_read(tmp_path):
    old = tmp_path / "old.csv"
    old.write_text("Pₙ eval,Definition w storage\n2,0.5\n4,TIMEOUT\n", encoding="utf-8")
    loaded = engine.read_results(old)
    assert isinstance(loaded, engine.BenchResult)
    assert loaded.kind == "legendre" and loaded.cells == [[0.5], [engine.TIMEOUT]]
    current = tmp_path / "current.csv"
    current.write_text(
        "kind,eval,n,m,a\nassociated-legendre,0.5,2,1,0.25\n", encoding="utf-8"
    )
    assert engine.read_results(current).cases == [(2, 1)]
    bad = tmp_path / "bad.json"
    bad.write_text('{"schema": "other"}', encoding="utf-8")
    with pytest.raises(engine.CSVFormatError):
        engine.read_results(bad)


# Comparisons.


def test_compare_flags():
    base = _numeric_result({"polyharmonics": 1.0, "scipy": 1.0}, {"polyharmonics": 2.0})
    new = _numeric_result({"polyharmonics": 2.0, "scipy": 0.5}, {"polyharmonics": 20.0})
    new.rows[-1].status = engine.ERROR  # scipy L=4
    new.rows[-1].seconds = None
    new.rows.append(
        engine.NumericRow("legendre", "all", "mpmath", 2, None, 10, "-", 1, seconds=1.0)
    )
    rows = engine.compare_results(base, new, threshold=1.2, ulp_threshold=4)
    flags = {(r.key[-1], r.key[3]): r.flags for r in rows}
    assert flags[("polyharmonics", 2)] == ["REGRESSION", "ACCURACY"]
    assert flags[("scipy", 2)] == ["FASTER"]
    assert flags[("scipy", 4)] == ["FAILED"]
    assert flags[("mpmath", 2)] == ["ONLY NEW"]
    assert next(r for r in rows if r.key[-1] == "scipy").speedup == pytest.approx(2.0)


def test_compare_symbolic_results():
    a = engine.BenchResult(
        "legendre", "", [(2,), (4,)], ["m1", "m2"], [[1.0, 1.0], [2.0, 2.0]]
    )
    b = engine.BenchResult(
        "legendre", "", [(2,), (4,)], ["m1", "m2"], [[1.0, 3.0], [1.0, 2.1]]
    )
    rows = engine.compare_results(a, b)
    assert [r.flags for r in rows] == [[], ["REGRESSION"], ["FASTER"], []]


# Command line.


def test_numeric_command_end_to_end(tmp_path):
    target = tmp_path / "out.csv"
    result = invoke(
        "benchmark", "numeric", "--L", "1,3", "--points", "4", "--mode", "single,all,loop",
        "--repeat", "1", "--memory", "--against", "scipy,mpmath", "--out", str(target),
        "--plot",
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    assert "speedup vs scipy" in result.output and "Scaling" in result.output
    loaded = engine.read_numeric(target)
    from importlib import metadata

    assert loaded.environment["scipy"] == metadata.version("scipy")
    assert loaded.environment["numpy"] == np.__version__
    assert loaded.environment["python"].count(".") == 2
    assert len(loaded.rows) == 3 * 3 * 2 * 3  # functions, modes, L, subjects
    for row in loaded.rows:
        if row.subject == "mpmath" and row.mode != "single":
            assert row.status == engine.NOT_AVAILABLE
            continue
        assert row.status == "ok", row
        assert row.seconds > 0 and row.peak_bytes > 0
        assert row.ulp_max is not None and row.ulp_max < 64, row
    # Existing files are not overwritten (checked before running anything).
    assert invoke("benchmark", "numeric", "--L", "1", "--out", str(target)).exit_code == 2
    result = invoke("plotbench", str(target), "--save", str(tmp_path / "s.png"))
    assert result.exit_code == 0, result.output
    result = invoke(
        "plotbench", str(target), "--accuracy", "--save", str(tmp_path / "a.svg")
    )
    assert result.exit_code == 0, result.output


def test_numeric_command_folder_output_and_errors(tmp_path, monkeypatch):
    folder = tmp_path / "results"
    folder.mkdir()
    result = invoke(
        "benchmark", "numeric", "--fun", "legendre", "--L", "2", "--points", "3",
        "--mode", "all", "--repeat", "1", "--no-accuracy", "--against", "none",
        "--out", str(folder),
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    (written,) = folder.glob("numeric-*")
    assert written.suffix == ".json"  # versioned JSON with the environment
    assert engine.read_numeric(written).environment
    assert "max ulp" not in result.output

    class Failing:
        def ensure_started(self):
            pass

        def run(self, *args, **kwargs):
            return engine.Outcome(engine.ERROR, message="ZeroDivisionError: boom")

    monkeypatch.setattr(engine, "get_worker", Failing)
    result = invoke(
        "benchmark", "numeric", "--fun", "legendre", "--L", "2", "--mode", "all"
    )
    assert result.exit_code == 1
    assert "ZeroDivisionError: boom" in result.output


@pytest.mark.parametrize(
    "args",
    [
        ["benchmark", "numeric", "--fun", "bessel"],
        ["benchmark", "numeric", "--mode", "fast"],
        ["benchmark", "numeric", "--points", "0"],
        ["benchmark", "numeric", "--L", "-1"],
        ["benchmark", "numeric", "--against", "none,scipy"],
        ["benchmark", "numeric", "--against", "pyshtools"],
        ["benchmark", "numeric", "--order", "x"],
        ["benchmark", "numeric", "--max-output", "0"],
        ["benchmark", "numeric", "--max-time", "nan"],
        ["benchmark", "numeric", "--normalization", "4pi"],
        ["benchmark", "report", "compare", "a.csv", "b.csv", "--threshold", "0.5"],
        ["benchmark", "report", "compare", "missing.csv", "b.csv"],
        ["benchmark", "report", "build", "missing.csv"],
        ["benchmark", "report", "build", "a.csv", "--md", "exists.md"],
        ["plotbench", "missing.json"],
    ],
)
def test_usage_errors(args, tmp_path):
    (tmp_path / "a.csv").write_text("x", encoding="utf-8")
    (tmp_path / "b.csv").write_text("x", encoding="utf-8")
    (tmp_path / "exists.md").write_text("x", encoding="utf-8")
    result = invoke(*args)
    assert result.exit_code == 2, result.output


def test_symbolic_commands_old_and_new_names(tmp_path):
    result = invoke(
        "benchmark", "legendre", "0,2", "--eval", "0.3", "--check", "--max-time", "60",
        "--csv", str(tmp_path / "old"),
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    assert "Error against SciPy" in result.output
    assert engine.read_csv(tmp_path / "old.csv").cases == [(0,), (2,)]
    result = invoke(
        "benchmark", "symbolic", "associated-legendre", "3:1", "--memory", "--sizes",
        "--max-time", "60",
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    assert "Peak memory" in result.output and "KiB" in result.output
    sizes = result.output.partition("Size of the result")[2]
    expected = sum(1 for _ in preorder_traversal(associated_legendre(3, 1)))
    assert f" {expected} " in sizes
    help_text = invoke("benchmark", "--help").output
    assert "numeric" in help_text and "report" in help_text and "symbolic" in help_text


def test_report_build(tmp_path):
    numeric = tmp_path / "numeric.json"
    engine.write_numeric(_numeric_result({"polyharmonics": 1.0, "scipy": 2.0}), numeric)
    symbolic = tmp_path / "symbolic.csv"
    symbolic.write_text("kind,eval,n,m1\nlegendre,,2,0.5\n", encoding="utf-8")
    result = invoke(
        "benchmark", "report", "build", str(numeric), str(symbolic),
        "--md", str(tmp_path / "report"), "--html", str(tmp_path / "report.html"),
        "--title", "My <report>",
    )  # fmt: skip
    assert result.exit_code == 0, result.output
    md = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert md.startswith("# My <report>")
    assert "| numpy |" in md and "speedup vs scipy" in md and "2.00x" in md
    assert "Calculation of Legendre polynomials" in md
    assert "![Time against L (log-log)](report_files/1-numeric-scaling.png)" in md
    png = (tmp_path / "report_files" / "1-numeric-scaling.png").read_bytes()
    assert png.startswith(b"\x89PNG")
    html = (tmp_path / "report.html").read_text(encoding="utf-8")
    assert "<title>My &lt;report&gt;</title>" in html
    encoded = html.partition("data:image/png;base64,")[2].partition('"')[0]
    assert base64.b64decode(encoded).startswith(b"\x89PNG")
    # Without --md and --html the markdown is printed (no plots).
    result = invoke("benchmark", "report", "build", str(numeric))
    assert result.exit_code == 0 and "| L | points |" in result.output
    assert invoke("benchmark", "report", "build", str(numeric), "--md",
                  str(tmp_path / "report.md")).exit_code == 2  # fmt: skip


def test_report_compare_command(tmp_path):
    base, new = tmp_path / "base.csv", tmp_path / "new.json"
    engine.write_numeric(_numeric_result({"polyharmonics": 1.0}), base)
    engine.write_numeric(_numeric_result({"polyharmonics": 1.5}), new)
    result = invoke("benchmark", "report", "compare", str(base), str(new))
    assert result.exit_code == 0, result.output
    assert "REGRESSION" in result.output and "2 regression(s)" in result.output
    md = tmp_path / "cmp.md"
    result = invoke(
        "benchmark", "report", "compare", str(base), str(new), "--fail-on-regression",
        "--md", str(md),
    )  # fmt: skip
    assert result.exit_code == 1
    assert "0.67x" in md.read_text(encoding="utf-8")
    result = invoke(
        "benchmark", "report", "compare", str(base), str(new), "--threshold", "2"
    )
    assert result.exit_code == 0 and "REGRESSION" not in result.output
    symbolic = tmp_path / "symbolic.csv"
    symbolic.write_text("kind,eval,n,m1\nlegendre,,2,0.5\n", encoding="utf-8")
    result = invoke("benchmark", "report", "compare", str(base), str(symbolic))
    assert result.exit_code == 1 and "cannot compare" in result.output


def test_check_reference_handles_lpmv_nan_without_the_worker():
    """Fast version of test_cli's check: lpmv gives nan for (2, -5) and (100, 90)."""
    cases = [(2, -5), (100, 90)]
    result = engine.BenchResult(
        "associated-legendre", "0.3", cases, ["associated_legendre()"]
    )
    result.cells = [[0.1], [0.1]]
    result.values = [[float(associated_legendre(n, m, at=0.3))] for n, m in cases]
    errors = engine.check_errors(result, lambda case: (*case, 0.3))
    buffer = io.StringIO()
    assert engine.render_check(result, errors, 1e-9, Console(file=buffer, width=200)) == 0
    assert "nan" not in buffer.getvalue()


def test_json_has_no_bare_infinity(tmp_path):
    result = _numeric_result({"scipy": 1.0}, {"scipy": math.inf})
    engine.write_numeric(result, tmp_path / "r.json")
    text = (tmp_path / "r.json").read_text(encoding="utf-8")
    json.loads(text, parse_constant=lambda name: pytest.fail(f"bare {name}"))
    assert engine.read_numeric(tmp_path / "r.json").rows[0].ulp_max == math.inf


def test_compare_without_common_measurements_fails_the_gate(tmp_path):
    base, new = tmp_path / "base.json", tmp_path / "new.json"
    engine.write_numeric(_numeric_result({"polyharmonics": 1.0}), base)
    other = _numeric_result({"polyharmonics": 1.0})
    for row in other.rows:
        row.points = 99
    engine.write_numeric(other, new)
    result = invoke("benchmark", "report", "compare", str(base), str(new))
    assert result.exit_code == 0 and "no measurement is in both files" in result.output
    args = ("benchmark", "report", "compare", str(base), str(new), "--fail-on-regression")
    assert invoke(*args).exit_code == 1


def test_report_images_of_files_with_the_same_stem(tmp_path):
    for name in ("r.csv", "r.json"):
        engine.write_numeric(_numeric_result({"polyharmonics": 1.0}), tmp_path / name)
    args = [str(tmp_path / "r.csv"), str(tmp_path / "r.json"), "--md", str(tmp_path / "x")]
    assert invoke("benchmark", "report", "build", *args).exit_code == 0
    images = sorted(p.name for p in (tmp_path / "x_files").iterdir())
    assert images == [
        "1-r-accuracy.png",
        "1-r-scaling.png",
        "2-r-accuracy.png",
        "2-r-scaling.png",
    ]


def test_environment_metadata():
    from importlib import metadata

    env = engine.environment_metadata()
    assert env["numpy"] == metadata.version("numpy")
    assert env["cpu_count"] >= 1
    assert env["git_dirty"] in (None, True, False)
    assert env["git_sha"] is None or len(env["git_sha"]) == 40


# Regressions found in review.


def test_report_markdown_on_stdout_is_not_wrapped(tmp_path, monkeypatch):
    """Redirected output is not a terminal: rich used to hard-wrap it at 80 columns."""
    from polyharmonics.cli import _common

    monkeypatch.setattr(_common.console, "_width", 60)  # narrow, whatever the terminal
    result = _numeric_result({"polyharmonics": 1.0, "scipy": 2.0, "mpmath": 3.0})
    result.environment["blas"] = "openblas " + "x" * 150
    engine.write_numeric(result, tmp_path / "wide.json")
    out = invoke("benchmark", "report", "build", str(tmp_path / "wide.json"))
    assert out.exit_code == 0, out.output
    expected = engine.render_markdown(
        engine.report_blocks(
            [("wide.json", result)], title="polyharmonics benchmark report"
        )
    )
    assert expected.strip() in out.output
    table_lines = [line for line in out.output.splitlines() if line.startswith("|")]
    assert len(table_lines) > 5
    assert all(line.endswith("|") for line in table_lines)
    assert any(len(line) > 120 for line in table_lines)


def test_environment_sidecar_is_not_a_result(tmp_path):
    folder = tmp_path / "results"
    folder.mkdir()
    csv_file = folder / "numeric-1.csv"
    engine.write_numeric(_numeric_result({"polyharmonics": 1.0}), csv_file)
    sidecar = engine.sidecar_path(csv_file)
    meta = json.loads(sidecar.read_text(encoding="utf-8"))
    assert meta["schema"] == engine.ENV_SCHEMA and "rows" not in meta
    assert engine.csv_of_sidecar(sidecar) == csv_file
    assert engine.csv_of_sidecar(csv_file) is None
    with pytest.raises(engine.CSVFormatError, match="numeric-1.csv"):
        engine.read_numeric(sidecar)
    # Sidecars written before the environment schema existed are recognized too.
    old = folder / "old.env.json"
    old.write_text(json.dumps({"schema": engine.JSON_SCHEMA, "options": {}}), "utf-8")
    assert engine.csv_of_sidecar(old) == folder / "old.csv"
    # The workflow of the roadmap: report build results/*.json (and results/*).
    for files in ([sidecar], [csv_file, sidecar], [sidecar, csv_file]):
        target = tmp_path / f"r{len(files)}{files[0].suffix}.md"
        result = invoke(
            "benchmark", "report", "build", *map(str, files), "--md", str(target),
            "--no-plots",
        )  # fmt: skip
        assert result.exit_code == 0, result.output
        md = target.read_text(encoding="utf-8")
        assert md.count("## numeric-1.csv") == 1 and ".env.json" not in md
    result = invoke("benchmark", "report", "build", str(old))
    assert result.exit_code == 1 and "old.csv" in result.output
    result = invoke("benchmark", "report", "compare", str(sidecar), str(csv_file))
    assert result.exit_code == 1 and "numeric-1.csv instead" in result.output


def test_accuracy_counts_correct_overflow_and_flags_nan(monkeypatch):
    """P_160^160 = 319!! (1 - x^2)^80 overflows float64 near x = 0: inf is correct."""
    import mpmath

    args = ("associated-legendre", "single", "polyharmonics", 160, 160, 8,
            "unnormalized", 0)  # fmt: skip
    (x,) = worker.numeric_points("associated-legendre", 8, 0)
    exact = [mpmath.fac2(319) * (1 - mpmath.mpf(float(v)) ** 2) ** 80 for v in x]
    huge = np.array([e > np.finfo(float).max for e in exact])
    assert huge.any() and not huge.all()  # the seed gives both kinds of points
    values = np.asarray(associated_legendre(160, 160, at=x, normalization="unnormalized"))
    assert np.all(np.isinf(values[huge]))
    assert worker.numeric_accuracy(*args) < 256  # the infinities are not errors

    real = worker._single

    def tampered(replacement):
        def single(function, subject, normalization, points):
            call = real(function, subject, normalization, points)
            return lambda n, m: np.where(huge, replacement, call(n, m))

        return single

    monkeypatch.setattr(worker, "_single", tampered(np.nan))
    assert math.isnan(worker.numeric_accuracy(*args))  # nan is not an overflow
    monkeypatch.setattr(worker, "_single", tampered(-np.inf))
    assert worker.numeric_accuracy(*args) == math.inf  # infinity of the wrong sign


def test_nan_accuracy_in_tables_and_comparisons():
    base = _numeric_result({"polyharmonics": 1.0}, {"polyharmonics": math.nan})
    new = _numeric_result({"polyharmonics": 1.0}, {"polyharmonics": 1.0})
    assert all(r.flags == [] for r in engine.compare_results(base, new))
    flags = [r.flags for r in engine.compare_results(new, base)]
    assert flags == [["ACCURACY"], ["ACCURACY"]]
    (table,) = engine.numeric_tables(base)
    assert table[2][0][3] == "nan"


def test_order_larger_than_the_degree_is_skipped(monkeypatch):
    fake = FakeWorker()
    result = engine.run_numeric_benchmark(
        "associated-legendre", L=[2, 6], points=[3], mode="single",
        subjects=("polyharmonics",), order=-5, accuracy=False, worker=fake,
    )  # fmt: skip
    small, large = result.rows
    assert (small.status, small.message) == (engine.SKIPPED, engine.ORDER_TOO_LARGE)
    assert large.status == "ok" and large.m == -5
    assert [job[1][3] for job in fake.jobs] == [6]  # nothing ran for L = 2
    monkeypatch.setattr(engine, "get_worker", lambda: FakeWorker())
    out = invoke(
        "benchmark", "numeric", "--fun", "associated-legendre,legendre", "--L", "2,6",
        "--mode", "single", "--order", "5", "--against", "none", "--no-accuracy",
    )  # fmt: skip
    assert out.exit_code == 0, out.output
    assert "SKIPPED" in out.output and "larger than L = 2:" in out.output


def test_failed_accuracy_and_memory_are_visible(monkeypatch):
    fake = FakeWorker(side_status=engine.TIMEOUT)
    result = engine.run_numeric_benchmark(
        "legendre", L=[2, 4], points=[5], mode="all", subjects=("polyharmonics",),
        memory=True, worker=fake,
    )  # fmt: skip
    assert result.errors == []
    assert len(result.warnings) == 2
    assert all(
        "accuracy not measured: TIMEOUT" in w and "memory not measured: TIMEOUT" in w
        for w in result.warnings
    )
    buffer = io.StringIO()
    engine.render_numeric(result, Console(file=buffer, width=300))
    text = buffer.getvalue()
    assert "max ulp" in text and "peak memory" in text
    assert text.count("not measured") == 4
    monkeypatch.setattr(engine, "get_worker", lambda: FakeWorker(side_status="ERROR"))
    out = invoke(
        "benchmark", "numeric", "--fun", "legendre", "--L", "2", "--mode", "all",
        "--against", "none",
    )  # fmt: skip
    assert out.exit_code == 0, out.output
    assert "WARNING:" in out.output and "accuracy not measured: ERROR" in out.output


def test_expected_scaling_slopes():
    expected = {
        (f, mode): engine.expected_slope(f, mode)
        for f in engine.FUNCTIONS
        for mode in engine.MODES
    }
    assert [expected["legendre", mode] for mode in ("single", "all", "loop")] == [1, 1, 2]
    for f in ("associated-legendre", "spherical-harmonic"):
        assert [expected[f, mode] for mode in ("single", "all", "loop")] == [1, 2, 3]
    rows = engine.slope_rows(_numeric_result({"polyharmonics": 1.0}))
    assert rows == [["legendre", "all", "polyharmonics", "10", "1.00", "~1", "2"]]
    blocks = engine.report_blocks([("r", _numeric_result({"polyharmonics": 1.0}))],
                                  title="t")  # fmt: skip
    text = " ".join(b.text for b in blocks if b.kind == "text")
    assert "1 (all) and 2 (loop) for the Legendre polynomials" in text


def test_out_folder_with_a_trailing_separator_is_created(tmp_path, monkeypatch):
    monkeypatch.setattr(engine, "get_worker", lambda: FakeWorker())
    common = ("benchmark", "numeric", "--fun", "legendre", "--L", "4", "--mode", "all",
              "--against", "none", "--no-accuracy")  # fmt: skip
    result = invoke(*common, "--out", "newres/")
    assert result.exit_code == 0, result.output
    (written,) = (tmp_path / "newres").iterdir()
    assert written.name.startswith("numeric-") and written.suffix == ".json"
    assert not (tmp_path / "newres.csv").exists()
    result = invoke(*common, "--out", "missing/sub/")
    # Rich wraps the error box, and a long temporary path can split the message.
    flat = " ".join(result.output.replace("│", " ").split())
    assert result.exit_code == 2 and "does not exist" in flat
    (tmp_path / "file").write_text("x", encoding="utf-8")
    assert invoke(*common, "--out", "file/").exit_code == 2
    result = invoke(*common, "--out", "plain")  # no separator: a file name
    assert result.exit_code == 0 and (tmp_path / "plain.csv").is_file()
