"""CLI: the new plot commands and options (Agg backend, files in a temporary folder)."""

from __future__ import annotations

import pytest

pytest.importorskip("typer")
matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt  # noqa: E402
from typer.testing import CliRunner  # noqa: E402

from polyharmonics.cli.app import app  # noqa: E402

runner = CliRunner()


@pytest.fixture(autouse=True)
def _isolate(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    shown: list[int] = []
    monkeypatch.setattr(plt, "show", lambda *args, **kwargs: shown.append(1))
    yield shown
    plt.close("all")


def invoke(*args: str):
    result = runner.invoke(app, list(args))
    assert "Traceback" not in result.output, result.output
    return result


def is_png(path) -> bool:
    return path.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"


def test_plotsh_pyramid_and_figsize(tmp_path):
    result = invoke("plotsh", "--pyramid", "2", "--resolution", "12", "-o", "p.png")
    assert result.exit_code == 0, result.output
    assert is_png(tmp_path / "p.png")
    result = invoke(
        "plotsh",
        "--pyramid",
        "1",
        "--complex",
        "--map",
        "hammer",
        "--resolution",
        "12",
        "-o",
        "q.png",
    )
    assert result.exit_code == 0, result.output
    result = invoke(
        "plotsh",
        "2:*",
        "--resolution",
        "12",
        "--figsize",
        "4,3",
        "--dpi",
        "50",
        "-o",
        "r.png",
    )
    assert result.exit_code == 0, result.output
    from PIL import Image

    with Image.open(tmp_path / "r.png") as image:
        assert image.size[0] <= 4 * 50 + 10  # bbox_inches="tight" only shrinks


@pytest.mark.parametrize(
    "args",
    [
        ["plotsh"],
        ["plotsh", "1:1", "--pyramid", "2"],
        ["plotsh", "--pyramid", "99"],
        ["plotsh", "--pyramid", "4", "--resolution", "900"],
        ["plotsh", "--pyramid", "2", "--part", "imag"],
        ["plotsh", "1:1", "--complex"],
        ["plotsh", "1:1", "--figsize", "0,3"],
        ["plotsh", "1:1,2:1", "--html", "x.html"],
        ["plotsh", "1:1", "--html", "x.html", "--map", "mollweide"],
        ["animate", "3:4", "-o", "a.gif"],
        ["animate", "1:1", "-o", "a.gif", "--kind", "rotation", "--map", "hammer"],
        ["plotvsh", "1", "2"],
        ["plotdisk", "3", "0"],
        ["plotdisk"],
    ],
)
def test_plot_usage_errors(args):
    assert invoke(*args).exit_code == 2


def test_html_option_conflicts_are_usage_errors_without_plotly(monkeypatch):
    # The incompatible --html/--map pair is reported (exit 2) before the missing
    # plotly (exit 1) is noticed.
    import importlib.util

    find_spec = importlib.util.find_spec

    def no_plotly(name, *args, **kwargs):
        return None if name == "plotly" else find_spec(name, *args, **kwargs)

    monkeypatch.setattr(importlib.util, "find_spec", no_plotly)
    assert invoke("plotsh", "1:1", "--html", "x.html", "--map", "mollweide").exit_code == 2
    assert (
        invoke("plotsh", "--pyramid", "2", "--html", "x.html", "--map", "hammer").exit_code
        == 2
    )
    assert invoke("plotsh", "1:1", "--html", "x.html").exit_code == 1


def test_plotsh_html(tmp_path):
    pytest.importorskip("plotly")
    result = invoke("plotsh", "2:1", "--resolution", "12", "--html", "y.html")
    assert result.exit_code == 0, result.output
    text = (tmp_path / "y.html").read_text(encoding="utf-8")
    assert "plotly" in text.lower() and "cdn" in text.lower()
    assert invoke("plotsh", "2:1", "--html", "y.html").exit_code == 2  # exists


def test_animate_gif(tmp_path):
    pytest.importorskip("PIL")
    result = invoke(
        "animate",
        "2:1",
        "--kind",
        "phase",
        "--frames",
        "3",
        "--resolution",
        "10",
        "-o",
        "y.gif",
    )
    assert result.exit_code == 0, result.output
    assert (tmp_path / "y.gif").read_bytes()[:3] == b"GIF"


def test_plotvsh_and_plotdisk(tmp_path):
    result = invoke(
        "plotvsh", "2", "-1", "--kind", "Phi", "--resolution", "5", "-o", "v.png"
    )
    assert result.exit_code == 0, result.output
    assert is_png(tmp_path / "v.png")
    result = invoke("plotdisk", "--noll", "5", "--resolution", "40", "-o", "z.png")
    assert result.exit_code == 0, result.output
    assert is_png(tmp_path / "z.png")
    result = invoke("plotdisk", "4", "-2", "--resolution", "40", "-o", "z2.png")
    assert result.exit_code == 0, result.output


def test_series_and_orbital_plots(tmp_path):
    result = invoke("series", "Abs(x)", "--nmax", "4", "--plot", "-o", "s.png")
    assert result.exit_code == 0, result.output
    assert is_png(tmp_path / "s.png")
    result = invoke("orbital", "2", "1", "0", "--real", "--plot", "-o", "o.png")
    assert result.exit_code == 0, result.output
    assert is_png(tmp_path / "o.png")


def test_plotbench_dpi_and_style(tmp_path):
    (tmp_path / "b.csv").write_text(
        "Pₙᵐ calc,Definition w storage,Alternative recursion\n"
        "1:1,0.01,0.02\n2:-1,0.02,0.03\n",
        encoding="utf-8",
    )
    result = invoke("plotbench", "b.csv", "--dpi", "40", "--style", "ggplot", "-o", "b.png")
    assert result.exit_code == 0, result.output
    assert is_png(tmp_path / "b.png")
    assert invoke("plotbench", "b.csv", "--style", "no-such-style").exit_code == 2
