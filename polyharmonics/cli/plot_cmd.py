"""Plot commands: plot2d, plotsh and plotbench (matplotlib is imported lazily)."""

from __future__ import annotations

import contextlib
import importlib.util
import math
from collections.abc import Callable, Iterator
from enum import StrEnum
from pathlib import Path
from typing import TYPE_CHECKING, Annotated, Any

import typer

from . import _bench_engine as engine
from ._common import err_console, error, note, output_path, require, status
from ._parsing import parse_degrees, parse_floats, parse_limits, parse_pairs

if TYPE_CHECKING:
    from matplotlib.figure import Figure

    from polyharmonics.plotting import Geometry as PlotGeometry
    from polyharmonics.plotting import Projection

SaveOption = Annotated[
    Path | None,
    typer.Option(
        "--save",
        "-o",
        help="Save the figure to this file; the format is given by the extension "
        "(.png if missing). The figure is not shown unless --show is also given.",
        dir_okay=False,
    ),
]
ForceOption = Annotated[
    bool, typer.Option("--force", "-f", help="Overwrite the output file if it exists.")
]
ShowOption = Annotated[
    bool | None,
    typer.Option(
        "--show/--no-show",
        help="Show the figure in a window (default: only when --save is not given).",
        show_default=False,
    ),
]
DpiOption = Annotated[
    float | None,
    typer.Option(
        "--dpi",
        min=1,
        max=10000,
        help="Resolution of the saved figure in dots per inch (raster formats).",
        show_default=False,
    ),
]
StyleOption = Annotated[
    str | None,
    typer.Option(
        "--style",
        help="matplotlib style: a name such as ggplot, seaborn-v0_8 or dark_background, "
        "or the path of a .mplstyle file.",
        metavar="STYLE",
        show_default=False,
    ),
]


FigsizeOption = Annotated[
    str | None,
    typer.Option(
        "--figsize",
        help="Size of the figure in inches, W,H (e.g. 8,6).",
        metavar="W,H",
        show_default=False,
    ),
]


def _figsize(value: str | None) -> tuple[float, float] | None:
    if value is None:
        return None
    numbers = parse_floats(value, "'--figsize'")
    if len(numbers) != 2 or min(numbers) <= 0 or max(numbers) > 200:
        raise typer.BadParameter(
            "expected two positive sizes in inches W,H (e.g. 8,6).",
            param_hint="'--figsize'",
        )
    return numbers[0], numbers[1]


class Part(StrEnum):
    """Values accepted by ``plotsh --part``."""

    real = "real"
    imag = "imag"
    abs = "abs"
    abs2 = "abs2"
    phase = "phase"


class Geometry(StrEnum):
    """Values accepted by ``plotsh --geometry``."""

    radius = "radius"
    sphere = "sphere"


class MapProjection(StrEnum):
    """Values accepted by ``plotsh --map``."""

    mollweide = "mollweide"
    hammer = "hammer"
    equirectangular = "equirectangular"


def _pyplot() -> Any:
    return require("matplotlib.pyplot")


@contextlib.contextmanager
def _style(style: str | None) -> Iterator[None]:
    """Apply a matplotlib style (``--style``) while the figure is drawn and saved."""
    with contextlib.ExitStack() as stack:
        if style is not None:
            plt = _pyplot()
            try:
                stack.enter_context(plt.style.context(style))
            except (OSError, ValueError):
                raise typer.BadParameter(
                    f"unknown style {style!r} (use one of "
                    f"{', '.join(sorted(plt.style.available))}, or a .mplstyle file).",
                    param_hint="'--style'",
                ) from None
        yield


def _save_path(save: Path | None, force: bool) -> Path | None:
    if save is None:
        return None
    return output_path(save, force=force, option="'--save'", default_suffix=".png")


def _finish(
    fig: Figure, save: Path | None, show: bool | None, dpi: float | None = None
) -> None:
    """Save and/or show a figure, then free it."""
    plt = _pyplot()
    if save is not None:
        supported = fig.canvas.get_supported_filetypes()
        if save.suffix.lower().lstrip(".") not in supported:
            plt.close(fig)
            raise typer.BadParameter(
                f"unsupported image format {save.suffix!r} (use one of "
                f"{', '.join(sorted(supported))}).",
                param_hint="'--save'",
            )
        try:
            fig.savefig(save, bbox_inches="tight", dpi=dpi)
        except OSError as exc:
            plt.close(fig)
            raise error(f"cannot write {save}: {exc.strerror or exc}") from None
        except ValueError as exc:  # e.g. invalid mathtext in a title or label
            plt.close(fig)
            raise error(f"cannot render the figure: {exc}") from None
        err_console.print(f"Figure saved to {save}", markup=False, soft_wrap=True)
    if show if show is not None else save is None:
        try:
            plt.show()
        except ValueError as exc:
            plt.close(fig)
            raise error(f"cannot render the figure: {exc}") from None
    plt.close(fig)


def plot2d_command(
    plt_legendre: Annotated[
        str | None,
        typer.Option(
            "--legendre",
            "-l",
            help="Plot the Legendre polynomial(s) of the given degree(s): an integer or "
            "a comma-separated list of integers.",
            metavar="DEGREE",
        ),
    ] = None,
    plt_associated_legendre: Annotated[
        str | None,
        typer.Option(
            "--associated-legendre",
            "-a",
            help="Plot the associated Legendre function(s) of the given degree(s) and "
            "order(s): a pair N:M or a comma-separated list of pairs.",
            metavar="N:M",
        ),
    ] = None,
    title: Annotated[str | None, typer.Option("--title", help="Title of the plot.")] = None,
    x_lim: Annotated[
        str | None,
        typer.Option(
            "--xlim",
            help="Limits of the x axis: two numbers separated by a comma (e.g. -1,1).",
            metavar="MIN,MAX",
        ),
    ] = None,
    y_lim: Annotated[
        str | None,
        typer.Option(
            "--ylim",
            help="Limits of the y axis: two numbers separated by a comma (e.g. -2,2).",
            metavar="MIN,MAX",
        ),
    ] = None,
    equal_axes: Annotated[
        bool, typer.Option("--eq-axes", help="Use the same scale (1:1) on both axes.")
    ] = False,
    center_axes: Annotated[
        bool, typer.Option("--center-axes", help="Draw the axes through (0, 0).")
    ] = False,
    show_grid: Annotated[bool, typer.Option("--grid", help="Show grid lines.")] = False,
    polar: Annotated[
        bool,
        typer.Option(
            "--polar",
            "-p",
            help="Plot the functions of the polar angle θ in [0, π], with x = cos θ.",
        ),
    ] = False,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
    dpi: DpiOption = None,
    style: StyleOption = None,
) -> None:
    """Plot Legendre polynomials and associated Legendre functions."""
    from polyharmonics.plotting import plot_legendre

    n_values = (
        sorted(set(parse_degrees(plt_legendre, "'--legendre'"))) if plt_legendre else []
    )
    nm_values = (
        sorted(set(parse_pairs(plt_associated_legendre, "'--associated-legendre'")))
        if plt_associated_legendre
        else []
    )
    if not n_values and not nm_values:
        raise typer.BadParameter(
            "nothing to plot: give --legendre and/or --associated-legendre.",
            param_hint="'--legendre'",
        )
    xlim = parse_limits(x_lim, "'--xlim'") if x_lim is not None else None
    ylim = parse_limits(y_lim, "'--ylim'") if y_lim is not None else None
    save_path = _save_path(save, force)

    with _style(style):
        plt = _pyplot()
        fig, ax = plt.subplots(figsize=(10, 6))
        if n_values:
            plot_legendre(n_values, polar=polar, legend=False, ax=ax)
        if nm_values:
            plot_legendre(nm_values, polar=polar, legend=False, ax=ax)
        _decorate_2d(ax, title, xlim, ylim, equal_axes, center_axes, show_grid)
        _finish(fig, save_path, show, dpi)


def _decorate_2d(
    ax: Any,
    title: str | None,
    xlim: tuple[float, float] | None,
    ylim: tuple[float, float] | None,
    equal_axes: bool,
    center_axes: bool,
    show_grid: bool,
) -> None:
    if title:
        ax.set_title(title)
    if xlim:
        ax.set_xlim(xlim)
    if ylim:
        ax.set_ylim(ylim)
    if equal_axes:
        ax.set_aspect("equal", adjustable="box")
    if center_axes:
        for side in ("left", "bottom"):
            ax.spines[side].set_position("zero")
            ax.spines[side].set_color("black")
            ax.spines[side].set_linewidth(0.5)
        ax.spines["right"].set_color("none")
        ax.spines["top"].set_color("none")
        ax.xaxis.set_ticks_position("bottom")
        ax.yaxis.set_ticks_position("left")
        ax.tick_params(direction="in", which="both")
    ax.legend()
    ax.grid(show_grid)


def plotsh_command(
    pairs: Annotated[
        str | None,
        typer.Argument(
            help="The degree(s) N and order(s) M of the harmonic(s): a pair N:M or a "
            "comma-separated list of pairs (ranges such as 2:* or n=0..2 are accepted).",
            metavar="N:M",
            show_default=False,
        ),
    ] = None,
    resolution: Annotated[
        int | None,
        typer.Option(
            "--resolution",
            min=10,
            max=1000,
            help="Samples of the polar angle θ (twice as many are used in φ). Default: "
            "100, or the largest that fits with --pyramid.",
            show_default=False,
        ),
    ] = None,
    pyramid: Annotated[
        int | None,
        typer.Option(
            "--pyramid",
            min=0,
            help="Draw the pyramid of every harmonic up to degree L (rows n, columns m) "
            "instead of N:M (real harmonics unless --complex).",
            metavar="L",
            show_default=False,
        ),
    ] = None,
    complex_pyramid: Annotated[
        bool,
        typer.Option("--complex", help="--pyramid of the complex harmonics Yₙᵐ."),
    ] = False,
    html: Annotated[
        Path | None,
        typer.Option(
            "--html",
            help="Write an interactive plotly figure to this HTML file instead (needs "
            "the plotly extra).",
            dir_okay=False,
            show_default=False,
        ),
    ] = None,
    figsize: FigsizeOption = None,
    part: Annotated[
        Part,
        typer.Option(
            "--part",
            help="What is drawn: the real or imaginary part, the modulus |Y|, its square "
            "or the phase arg Y (cyclic colors, darker where |Y| is small).",
        ),
    ] = Part.real,
    geometry: Annotated[
        Geometry | None,
        typer.Option(
            "--geometry",
            help="radius: lobes whose distance to the origin is the absolute value of the "
            "drawn quantity (|Y| for the phase); sphere: the unit sphere colored by it. "
            "(default: radius)",
            show_default=False,
        ),
    ] = None,
    map_projection: Annotated[
        MapProjection | None,
        typer.Option(
            "--map",
            help="Draw a 2D map of the sphere with this projection instead of a 3D plot "
            "(longitude φ, latitude 90° − θ).",
            show_default=False,
        ),
    ] = None,
    real: Annotated[
        bool,
        typer.Option(
            "--real",
            help="Draw the real spherical harmonics Sₙᵐ (√2 Re Yₙᵐ for m > 0, Yₙ⁰, "
            "√2 Im Yₙ^|m| for m < 0) instead of the complex Yₙᵐ.",
        ),
    ] = False,
    title: Annotated[
        str | None, typer.Option("--title", help="Title of the figure.")
    ] = None,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
    dpi: DpiOption = None,
    style: StyleOption = None,
) -> None:
    """Plot spherical harmonics in 3D or as maps.

    By default the distance to the origin is |Re Yₙᵐ(θ, φ)| and the color is Re Yₙᵐ(θ, φ).
    """
    from polyharmonics.plotting import _axes_projection, plot_spherical_harmonic

    if (pairs is None) == (pyramid is None):
        raise typer.BadParameter(
            "give the harmonics N:M or --pyramid L (exactly one).", param_hint="N:M"
        )
    if complex_pyramid and pyramid is None:
        raise typer.BadParameter("--complex needs --pyramid.", param_hint="'--complex'")
    fig_size = _figsize(figsize)
    if pyramid is not None:
        _plot_pyramid(
            pyramid,
            real=not complex_pyramid,
            part=part,
            geometry=geometry,
            map_projection=map_projection,
            resolution=resolution,
            title=title,
            save=save,
            force=force,
            show=show,
            dpi=dpi,
            style=style,
            html=html,
            figsize=fig_size,
        )
        return
    assert pairs is not None
    nm_values = parse_pairs(pairs, ranges=True)
    for n, m in nm_values:
        if abs(m) > n:
            raise typer.BadParameter(
                f"the order must satisfy |M| <= N, got {n}:{m}.", param_hint="N:M"
            )
    if geometry is not None and map_projection is not None:
        raise typer.BadParameter(
            "--geometry and --map cannot be used together.", param_hint="'--map'"
        )
    if real and part is Part.imag:
        raise typer.BadParameter(
            "a real harmonic has no imaginary part (drop --real to draw Im Yₙᵐ).",
            param_hint="'--part'",
        )
    shape: PlotGeometry = (
        "map" if map_projection is not None else (geometry or Geometry.radius).value
    )
    projection: Projection = (
        map_projection.value if map_projection is not None else "mollweide"
    )
    if resolution is None:
        resolution = 100
    if html is not None:
        if len(nm_values) != 1:
            raise typer.BadParameter(
                "--html draws one harmonic (or --pyramid).", param_hint="'--html'"
            )
        n, m = nm_values[0]
        # option conflicts are usage errors (exit 2) whether or not plotly is installed
        html_projection = _html_projection(map_projection)
        _write_html(
            html,
            force,
            lambda: plot_spherical_harmonic(
                n,
                m,
                real=real,
                part=part.value,
                geometry=shape,
                projection=html_projection,
                backend="plotly",
                resolution=resolution,
                title=title,
            ),
        )
        return
    save_path = _save_path(save, force)

    with _style(style):
        plt = _pyplot()
        cols = min(len(nm_values), 3)
        rows = math.ceil(len(nm_values) / cols)
        size = (7.0, 4.5) if shape == "map" else (6.0, 6.0)
        fig = plt.figure(
            figsize=fig_size if fig_size is not None else (size[0] * cols, size[1] * rows)
        )
        for i, (n, m) in enumerate(nm_values):
            ax = fig.add_subplot(
                rows, cols, i + 1, projection=_axes_projection(shape, projection)
            )
            plot_spherical_harmonic(
                n,
                m,
                real=real,
                part=part.value,
                geometry=shape,
                projection=projection,
                resolution=resolution,
                ax=ax,
            )
        if title:
            fig.suptitle(title)
        _finish(fig, save_path, show, dpi)


_LATEX_NAMES = {
    "legendre": "$P_n(x)$",
    "associated-legendre": "$P_n^m(x)$",
    "spherical-harmonic": r"$Y_n^m(\theta, \varphi)$",
}


def plot_benchmark(
    result: engine.BenchResult,
    *,
    log_scale: bool,
    save: Path | None,
    show: bool | None,
    dpi: float | None = None,
) -> None:
    """Plot benchmark results: time against N, or a time map over (N, M)."""
    plt = _pyplot()
    title = result.title(_LATEX_NAMES[result.kind])

    if not result.has_m:
        fig, ax = plt.subplots(figsize=(10, 6))
        plotted = False
        for j, method in enumerate(result.methods):
            points = [
                (case[0], row[j])
                for case, row in zip(result.cases, result.cells, strict=True)
                if isinstance(row[j], float)
            ]
            if points:
                plotted = True
                xs, ys = zip(*sorted(points), strict=True)
                ax.plot(xs, ys, "o--", label=method)
        if not plotted:
            plt.close(fig)
            raise error("there are no times to plot (every cell failed).")
        ax.set_xlabel("N (time to calculate P₀, ..., P_N)")
        ax.set_ylabel("Time (s)")
        if log_scale:
            ax.set_yscale("log")
        ax.set_title(title)
        ax.legend()
        ax.grid(True)
        _finish(fig, save, show, dpi)
        return

    colors = require("matplotlib.colors")
    times = [c for row in result.cells for c in row if isinstance(c, float)]
    if not times:
        raise error("there are no times to plot (every cell failed).")
    positive = [t for t in times if t > 0]
    if log_scale and positive:
        norm = colors.LogNorm(vmin=min(positive), vmax=max(positive))
    else:
        norm = colors.Normalize(vmin=min(times), vmax=max(times))

    count = len(result.methods)
    cols = min(count, 3)
    rows = math.ceil(count / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(6 * cols, 5 * rows), squeeze=False)
    scatter = None
    for j, method in enumerate(result.methods):
        ax = axes[j // cols][j % cols]
        done: list[tuple[tuple[int, ...], float]] = []
        failed: list[tuple[int, ...]] = []
        for case, row in zip(result.cases, result.cells, strict=True):
            cell = row[j]
            if not isinstance(cell, float):
                failed.append(case)
            elif cell > 0 or not log_scale:
                done.append((case, cell))
        if done:
            scatter = ax.scatter(
                [c[0] for c, _ in done],
                [c[1] for c, _ in done],
                c=[t for _, t in done],
                cmap="RdYlGn_r",
                norm=norm,
                s=100,
            )
        if failed:
            ax.scatter(
                [c[0] for c in failed],
                [c[1] for c in failed],
                marker="x",
                color="grey",
                s=80,
                label="TIMEOUT / SKIPPED / ERROR",
            )
            ax.legend(loc="best", fontsize="small")
        ax.set_xlabel("N")
        ax.set_ylabel("M")
        ax.set_title(method)
        ax.margins(0.1)
        ax.grid(True)
    for j in range(count, rows * cols):
        axes[j // cols][j % cols].set_visible(False)
    if scatter is not None:
        fig.colorbar(scatter, ax=axes, label="Time (s)")
    fig.suptitle(title)
    _finish(fig, save, show, dpi)


def _numeric_groups(
    result: engine.NumericResult,
) -> dict[tuple[str, str, str], list[engine.NumericRow]]:
    groups: dict[tuple[str, str, str], list[engine.NumericRow]] = {}
    for row in result.rows:
        groups.setdefault((row.function, row.mode, row.normalization), []).append(row)
    return groups


def has_accuracy(result: engine.NumericResult) -> bool:
    return any(r.status == "ok" and r.ulp_max is not None for r in result.rows)


def draw_scaling(fig: Figure, result: engine.NumericResult) -> bool:
    """Log-log plots of the time against L, one panel per function and mode.

    Every line is a subject and a number of points; the legend gives the slope fitted by
    :func:`~polyharmonics.cli._bench_engine.scaling_slopes`. Returns False if there is
    nothing to plot.
    """
    ticker = require("matplotlib.ticker")
    groups = _numeric_groups(result)
    slopes = {
        (f, mode, subject, count): slope
        for f, mode, subject, count, slope, _ in engine.scaling_slopes(result)
    }
    count = len(groups)
    cols = min(count, 3)
    rows = math.ceil(count / cols)
    plotted = False
    for i, ((function, mode, norm), items) in enumerate(groups.items()):
        ax = fig.add_subplot(rows, cols, i + 1)
        series: dict[tuple[str, int], list[tuple[int, float]]] = {}
        for row in items:
            if row.status == "ok" and row.seconds and row.seconds > 0 and row.L >= 1:
                series.setdefault((row.subject, row.points), []).append(
                    (row.L, row.seconds)
                )
        for (subject, points), pairs in series.items():
            xs, ys = zip(*sorted(pairs), strict=True)
            slope = slopes.get((function, mode, subject, points))
            label = f"{subject}, {points} points"
            if slope is not None:
                label += f" (slope {slope:.2f})"
            ax.plot(xs, ys, "o-", label=label)
            plotted = True
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.xaxis.set_major_formatter(ticker.ScalarFormatter())
        ax.xaxis.set_minor_formatter(ticker.NullFormatter())
        ax.set_xlabel("L")
        ax.set_ylabel("Time (s)")
        ax.set_title(engine.table_title(function, mode, norm))
        ax.grid(True, which="both", alpha=0.3)
        if series:
            ax.legend(fontsize="small")
    return plotted


def draw_accuracy(fig: Figure, result: engine.NumericResult) -> bool:
    """Accuracy (largest error in ulps) against the time of every measurement.

    Returns False if no accuracy was measured.
    """
    ax = fig.add_subplot(1, 1, 1)
    by_subject: dict[str, list[tuple[float, float]]] = {}
    for row in result.rows:
        if row.status == "ok" and row.seconds and row.ulp_max is not None:
            ulp = row.ulp_max if math.isfinite(row.ulp_max) else float("nan")
            by_subject.setdefault(row.subject, []).append((row.seconds, ulp))
    for subject, pairs in by_subject.items():
        ax.scatter([p[0] for p in pairs], [p[1] for p in pairs], label=subject)
    ax.set_xscale("log")
    ax.set_yscale("symlog", linthresh=1.0)
    ax.set_xlabel("Time (s)")
    ax.set_ylabel("Largest error (ulps against mpmath)")
    ax.set_title("Accuracy against time (lower left is better)")
    ax.grid(True, which="both", alpha=0.3)
    if by_subject:
        ax.legend()
    return bool(by_subject)


def numeric_figures(result: engine.NumericResult) -> list[tuple[str, str, bytes]]:
    """PNG figures of a numeric benchmark for the reports: ``(name, caption, PNG)``.

    The figures are drawn without pyplot (no window, no global state), so this also
    works without a display.
    """
    require("matplotlib")
    import io

    from matplotlib.figure import Figure as MplFigure

    figures = []
    groups = len(_numeric_groups(result))
    cols = min(groups, 3)
    rows = math.ceil(groups / cols)
    fig = MplFigure(figsize=(6 * cols, 4.5 * rows), layout="constrained")
    if draw_scaling(fig, result):
        buffer = io.BytesIO()
        fig.savefig(buffer, format="png", dpi=100)
        figures.append(("scaling", "Time against L (log-log)", buffer.getvalue()))
    if has_accuracy(result):
        fig = MplFigure(figsize=(7, 5), layout="constrained")
        draw_accuracy(fig, result)
        buffer = io.BytesIO()
        fig.savefig(buffer, format="png", dpi=100)
        figures.append(("accuracy", "Accuracy against time", buffer.getvalue()))
    return figures


def plot_numeric(
    result: engine.NumericResult,
    *,
    accuracy: bool,
    save: Path | None,
    show: bool | None,
    dpi: float | None = None,
) -> None:
    """Plot a numeric benchmark: the scaling with L, or the accuracy against the time."""
    plt = _pyplot()
    if accuracy:
        if not has_accuracy(result):
            raise error("the results have no accuracy measurements.")
        fig = plt.figure(figsize=(8, 6), layout="constrained")
        draw_accuracy(fig, result)
    else:
        groups = len(_numeric_groups(result))
        cols = min(groups, 3)
        rows = math.ceil(groups / cols)
        fig = plt.figure(figsize=(6 * cols, 4.5 * rows), layout="constrained")
        if not draw_scaling(fig, result):
            plt.close(fig)
            raise error("there are no times to plot (every measurement failed).")
    _finish(fig, save, show, dpi)


def plotbench_command(
    csv: Annotated[
        Path,
        typer.Argument(
            help="File written by 'polyharmonics benchmark ... --csv' (the '.csv' "
            "extension may be omitted) or by 'polyharmonics benchmark numeric --out' "
            "(CSV or JSON).",
            metavar="PATH",
            show_default=False,
        ),
    ],
    log_scale: Annotated[
        bool,
        typer.Option(
            "--log",
            help="Use a logarithmic scale for the times (numeric results always use one).",
        ),
    ] = False,
    accuracy: Annotated[
        bool,
        typer.Option(
            "--accuracy",
            help="Numeric results: plot the accuracy against the time instead of the "
            "time against L.",
        ),
    ] = False,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
    dpi: DpiOption = None,
    style: StyleOption = None,
) -> None:
    """Plot the results of a benchmark saved with --csv or --out."""
    path = csv
    if not path.is_file() and path.suffix.lower() != ".csv":
        path = path.with_name(path.name + ".csv")
    if not path.is_file():
        raise typer.BadParameter(f"file {csv} not found.", param_hint="PATH")
    try:
        result = engine.read_results(path)
    except engine.CSVFormatError as exc:
        raise error(f"{path} is not a polyharmonics benchmark file: {exc}") from None
    save_path = _save_path(save, force)
    if isinstance(result, engine.NumericResult):
        with _style(style):
            plot_numeric(result, accuracy=accuracy, save=save_path, show=show, dpi=dpi)
        return
    if accuracy:
        raise typer.BadParameter(
            "only the results of 'benchmark numeric' have accuracy measurements.",
            param_hint="'--accuracy'",
        )
    with _style(style):
        plot_benchmark(result, log_scale=log_scale, save=save_path, show=show, dpi=dpi)


def _html_projection(map_projection: MapProjection | None) -> Projection:
    if map_projection is not None and map_projection is not MapProjection.equirectangular:
        raise typer.BadParameter(
            "plotly maps (--html) only support --map equirectangular.",
            param_hint="'--map'",
        )
    return "equirectangular"


def _write_html(path: Path, force: bool, build: Callable[[], Any]) -> None:
    """Build a plotly figure and write it as HTML (plotly.js from a CDN)."""
    target = output_path(path, force=force, option="'--html'", default_suffix=".html")
    if importlib.util.find_spec("plotly") is None:
        raise error(
            'plotly is not installed. Install it with: pip install "polyharmonics[plotly]"'
        )
    try:
        fig = build()
    except ValueError as exc:
        raise typer.BadParameter(str(exc), param_hint="'--html'") from None
    try:
        fig.write_html(target, include_plotlyjs="cdn")
    except OSError as exc:
        raise error(f"cannot write {target}: {exc.strerror or exc}") from None
    note(f"Figure saved to {target}")


def _plot_pyramid(
    L: int,
    *,
    real: bool,
    part: Part,
    geometry: Geometry | None,
    map_projection: MapProjection | None,
    resolution: int | None,
    title: str | None,
    save: Path | None,
    force: bool,
    show: bool | None,
    dpi: float | None,
    style: str | None,
    html: Path | None,
    figsize: tuple[float, float] | None,
) -> None:
    from polyharmonics.plotting import (
        MAX_PYRAMID_DEGREE,
        max_pyramid_resolution,
        plot_pyramid,
    )

    if L > MAX_PYRAMID_DEGREE:
        raise typer.BadParameter(
            f"the pyramid degree must be <= {MAX_PYRAMID_DEGREE}, got {L}.",
            param_hint="'--pyramid'",
        )
    if resolution is not None and resolution > max_pyramid_resolution(L):
        raise typer.BadParameter(
            f"the resolution of a pyramid of degree {L} must be <= "
            f"{max_pyramid_resolution(L)}.",
            param_hint="'--resolution'",
        )
    if geometry is not None and map_projection is not None:
        raise typer.BadParameter(
            "--geometry and --map cannot be used together.", param_hint="'--map'"
        )
    if real and part is Part.imag:
        raise typer.BadParameter(
            "a real harmonic has no imaginary part (add --complex).",
            param_hint="'--part'",
        )
    shape: PlotGeometry = (
        "map" if map_projection is not None else (geometry or Geometry.radius).value
    )
    options: dict[str, Any] = {
        "real": real,
        "part": part.value,
        "geometry": shape,
        "resolution": resolution,
        "title": title,
        "figsize": figsize,
    }
    if html is not None:
        projection = _html_projection(map_projection)
        _write_html(
            html,
            force,
            lambda: plot_pyramid(L, projection=projection, backend="plotly", **options),
        )
        return
    save_path = _save_path(save, force)
    with _style(style):
        _pyplot()
        try:
            fig = plot_pyramid(
                L,
                projection=map_projection.value if map_projection is not None else None,
                **options,
            )
        except ValueError as exc:
            raise typer.BadParameter(str(exc), param_hint="'--pyramid'") from None
        _finish(fig, save_path, show, dpi)


class AnimationKind(StrEnum):
    rotation = "rotation"
    phase = "phase"


def animate_command(
    pair: Annotated[
        str,
        typer.Argument(help="The harmonic N:M.", metavar="N:M", show_default=False),
    ],
    output: Annotated[
        Path,
        typer.Option(
            "--output",
            "-o",
            help="The animation file: .gif (Pillow) or .mp4 (needs ffmpeg).",
            dir_okay=False,
            show_default=False,
        ),
    ],
    kind: Annotated[
        AnimationKind,
        typer.Option(
            "--kind",
            case_sensitive=False,
            help="rotation: the view turns around the z axis; phase: Re(Yₙᵐ e^(-iωt)).",
        ),
    ] = AnimationKind.rotation,
    frames: Annotated[int, typer.Option("--frames", min=2, max=2000)] = 36,
    fps: Annotated[float, typer.Option("--fps", min=0.1, max=120)] = 12,
    real: Annotated[bool, typer.Option("--real", help="Real harmonic Sₙᵐ.")] = False,
    part: Annotated[Part, typer.Option("--part", help="What is drawn.")] = Part.real,
    geometry: Annotated[
        Geometry | None, typer.Option("--geometry", show_default=False)
    ] = None,
    map_projection: Annotated[
        MapProjection | None, typer.Option("--map", show_default=False)
    ] = None,
    resolution: Annotated[
        int, typer.Option("--resolution", min=10, max=400, help="Samples of θ.")
    ] = 50,
    title: Annotated[str | None, typer.Option("--title")] = None,
    dpi: DpiOption = None,
    force: Annotated[
        bool,
        typer.Option("--force", "-f", help="Overwrite the --output file if it exists."),
    ] = False,
) -> None:
    """Animate a spherical harmonic (rotation or phase) and save a GIF or MP4."""
    from polyharmonics.plotting import animate

    pairs = parse_pairs(pair)
    if len(pairs) != 1:
        raise typer.BadParameter("give one harmonic N:M.", param_hint="N:M")
    n, m = pairs[0]
    if abs(m) > n:
        raise typer.BadParameter(
            f"the order must satisfy |M| <= N, got {n}:{m}.", param_hint="N:M"
        )
    if geometry is not None and map_projection is not None:
        raise typer.BadParameter(
            "--geometry and --map cannot be used together.", param_hint="'--map'"
        )
    path = output_path(
        output,
        force=force,
        option="'--output'",
        default_suffix=".gif",
        suffixes=(".gif", ".mp4", ".webm", ".avi", ".mov"),
    )
    _pyplot()
    shape: PlotGeometry = (
        "map" if map_projection is not None else (geometry or Geometry.radius).value
    )
    try:
        with status("Rendering the frames"):
            animate(
                n,
                m,
                kind=kind.value,
                frames=frames,
                fps=fps,
                path=path,
                real=real,
                part=part.value,
                geometry=shape,
                projection=(
                    map_projection.value if map_projection is not None else "mollweide"
                ),
                resolution=resolution,
                title=title,
                dpi=dpi,
            )
    except ValueError as exc:
        raise typer.BadParameter(str(exc), param_hint="'--kind'") from None
    except RuntimeError as exc:
        raise error(str(exc)) from None
    finally:
        _pyplot().close("all")
    note(f"Animation saved to {path}")


class VectorKind(StrEnum):
    Y = "Y"
    Psi = "Psi"
    Phi = "Phi"
    V = "V"
    W = "W"


class VectorNormalization(StrEnum):
    orthonormal = "orthonormal"
    unit = "unit"


def plotvsh_command(
    n: Annotated[int, typer.Argument(min=0, help="The degree N.")],
    m: Annotated[int, typer.Argument(help="The order M (|M| <= N).")],
    kind: Annotated[
        VectorKind,
        typer.Option(
            "--kind",
            help="Y = Y r̂ (radial), Psi = r∇Y, Phi = r̂ × Psi, or the combinations V, W.",
        ),
    ] = VectorKind.Psi,
    real: Annotated[bool, typer.Option("--real", "-r", help="Real harmonics.")] = False,
    csphase: Annotated[
        bool, typer.Option("--csphase", help="Include the Condon-Shortley phase.")
    ] = False,
    normalization: Annotated[
        VectorNormalization, typer.Option("--normalization", "-n")
    ] = VectorNormalization.orthonormal,
    resolution: Annotated[
        int,
        typer.Option(
            "--resolution",
            min=4,
            max=60,
            help="Arrows per meridian (twice as many along the equator).",
        ),
    ] = 12,
    title: Annotated[str | None, typer.Option("--title")] = None,
    figsize: FigsizeOption = None,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
    dpi: DpiOption = None,
    style: StyleOption = None,
) -> None:
    """Draw a vector spherical harmonic as arrows on the unit sphere.

    The sphere is colored by Re Yₙᵐ (by the radial component for Y, V and W); the
    arrows show the real part of the field.
    """
    import numpy as np

    from polyharmonics import spherical_harmonic
    from polyharmonics.vector_harmonics import vector_spherical_harmonic

    if abs(m) > n:
        raise typer.BadParameter(
            f"the order must satisfy |M| <= N, got {n} {m} (the field is zero).",
            param_hint="M",
        )
    fig_size = _figsize(figsize)
    save_path = _save_path(save, force)
    k = resolution
    th = np.linspace(0, np.pi, k + 2)[1:-1]
    ph = np.linspace(0, 2 * np.pi, 2 * k, endpoint=False)
    tg, pg = np.meshgrid(th, ph, indexing="ij")
    options: dict[str, Any] = {
        "real": real,
        "csphase": csphase,
        "normalization": normalization.value,
    }
    field = np.real(
        vector_spherical_harmonic(
            n, m, kind.value, tg.ravel(), pg.ravel(), basis="cartesian", **options
        )
    )
    points = np.stack(
        [np.sin(tg) * np.cos(pg), np.sin(tg) * np.sin(pg), np.cos(tg)]
    ).reshape(3, -1)
    ts, ps = np.meshgrid(
        np.linspace(0, np.pi, 60), np.linspace(0, 2 * np.pi, 120), indexing="ij"
    )
    color = np.real(spherical_harmonic(n, m, ts, ps, real=real, csphase=csphase))
    with _style(style):
        plt = _pyplot()
        fig = plt.figure(figsize=fig_size or (7, 7))
        ax = fig.add_subplot(projection="3d")
        limit = float(np.max(np.abs(color))) or 1.0
        colors = plt.get_cmap("RdBu_r")((color / limit + 1) / 2)
        ax.plot_surface(
            np.sin(ts) * np.cos(ps),
            np.sin(ts) * np.sin(ps),
            np.cos(ts),
            facecolors=colors,
            rstride=1,
            cstride=1,
            linewidth=0,
            antialiased=False,
            alpha=0.6,
            shade=False,
        )
        scale = float(np.max(np.linalg.norm(field, axis=0))) or 1.0
        ax.quiver(
            *points,
            *(field / scale * 0.25),
            color="k",
            linewidth=0.8,
            arrow_length_ratio=0.3,
        )
        ax.set_box_aspect((1, 1, 1))
        ax.set_axis_off()
        ax.set_title(title or f"{kind.value} (n={n}, m={m})" + (" real" if real else ""))
        _finish(fig, save_path, show, dpi)


class DiskNormalization(StrEnum):
    standard = "standard"
    orthonormal = "orthonormal"
    noll = "noll"


def plotdisk_command(
    n: Annotated[
        int | None, typer.Argument(help="The degree N.", show_default=False)
    ] = None,
    m: Annotated[
        int | None, typer.Argument(help="The order M.", show_default=False)
    ] = None,
    noll: Annotated[int | None, typer.Option("--noll", min=1, help="Noll index.")] = None,
    osa: Annotated[int | None, typer.Option("--osa", min=0, help="OSA/ANSI index.")] = None,
    normalization: Annotated[
        DiskNormalization, typer.Option("--normalization", "-n")
    ] = DiskNormalization.standard,
    resolution: Annotated[
        int, typer.Option("--resolution", min=20, max=4000, help="Pixels per side.")
    ] = 400,
    title: Annotated[str | None, typer.Option("--title")] = None,
    figsize: FigsizeOption = None,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
    dpi: DpiOption = None,
    style: StyleOption = None,
) -> None:
    """Draw a Zernike polynomial Zₙᵐ on the unit disk (e.g. plotdisk 4 -2, --noll 11)."""
    import numpy as np

    from polyharmonics.zernike_polynomials import noll_to_nm, osa_to_nm, zernike

    from .families_cmd import _zernike_nm

    n, m = _zernike_nm(n, m, noll, osa, noll_to_nm, osa_to_nm)
    fig_size = _figsize(figsize)
    save_path = _save_path(save, force)
    grid = np.linspace(-1, 1, resolution)
    xg, yg = np.meshgrid(grid, grid)
    values = np.asarray(
        zernike(n, m, xg, yg, normalization=normalization.value, cartesian=True),
        dtype=float,
    )
    values[np.hypot(xg, yg) > 1] = np.nan
    with _style(style):
        plt = _pyplot()
        fig, ax = plt.subplots(figsize=fig_size or (6, 5))
        limit = float(np.nanmax(np.abs(values))) or 1.0
        image = ax.imshow(
            values,
            extent=(-1, 1, -1, 1),
            origin="lower",
            cmap="RdBu_r",
            vmin=-limit,
            vmax=limit,
        )
        fig.colorbar(image, ax=ax)
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(title or f"$Z_{{{n}}}^{{{m}}}$")
        _finish(fig, save_path, show, dpi)
