"""Plot commands: plot2d, plotsh and plotbench (matplotlib is imported lazily)."""

from __future__ import annotations

import math
from pathlib import Path
from typing import TYPE_CHECKING, Annotated, Any

import numpy as np
import typer

from . import _bench_engine as engine
from ._common import err_console, error, output_path, require
from ._parsing import parse_degrees, parse_limits, parse_pairs

if TYPE_CHECKING:
    from matplotlib.figure import Figure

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
    bool, typer.Option("--force", "-f", help="Overwrite the --save file if it exists.")
]
ShowOption = Annotated[
    bool | None,
    typer.Option(
        "--show/--no-show",
        help="Show the figure in a window (default: only when --save is not given).",
        show_default=False,
    ),
]


def _pyplot() -> Any:
    return require("matplotlib.pyplot")


def _save_path(save: Path | None, force: bool) -> Path | None:
    if save is None:
        return None
    return output_path(save, force=force, option="'--save'", default_suffix=".png")


def _finish(fig: Figure, save: Path | None, show: bool | None) -> None:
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
            fig.savefig(save, bbox_inches="tight")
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
) -> None:
    """Plot Legendre polynomials and associated Legendre functions."""
    from polyharmonics import associated_legendre, legendre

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

    plt = _pyplot()
    x = np.linspace(0, math.pi, 500) if polar else np.linspace(-1, 1, 500)
    arg = r"\cos\theta" if polar else "x"

    fig, ax = plt.subplots(figsize=(10, 6))
    for n in n_values:
        ax.plot(x, legendre(n, polar=polar, eval=x), label=f"$P_{{{n}}}({arg})$")
    for n, m in nm_values:
        ax.plot(
            x,
            associated_legendre(n, m, polar=polar, eval=x),
            label=f"$P_{{{n}}}^{{{m}}}({arg})$",
        )

    ax.set_xlabel(r"$\theta$" if polar else "$x$")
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
    _finish(fig, save_path, show)


def plotsh_command(
    pairs: Annotated[
        str,
        typer.Argument(
            help="The degree(s) N and order(s) M of the harmonic(s): a pair N:M or a "
            "comma-separated list of pairs.",
            metavar="N:M",
            show_default=False,
        ),
    ],
    resolution: Annotated[
        int,
        typer.Option("--resolution", min=10, max=1000, help="Points per angle."),
    ] = 100,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
) -> None:
    """Plot spherical harmonics in 3D.

    The distance to the origin is |Re Yₙᵐ(θ, φ)| and the color is Re Yₙᵐ(θ, φ).
    """
    from polyharmonics import spherical_harmonic

    nm_values = parse_pairs(pairs)
    save_path = _save_path(save, force)

    plt = _pyplot()
    colors = require("matplotlib.colors")

    theta, phi = np.meshgrid(
        np.linspace(0, np.pi, resolution), np.linspace(0, 2 * np.pi, resolution)
    )
    x = np.sin(theta) * np.cos(phi)
    y = np.sin(theta) * np.sin(phi)
    z = np.cos(theta)

    cols = min(len(nm_values), 3)
    rows = math.ceil(len(nm_values) / cols)
    fig = plt.figure(figsize=(6 * cols, 6 * rows))
    cmap = plt.get_cmap("coolwarm")
    for i, (n, m) in enumerate(nm_values):
        ax = fig.add_subplot(rows, cols, i + 1, projection="3d")
        values = np.real(spherical_harmonic(n, m, th=theta, phi=phi))
        r = np.abs(values)
        vmax = float(r.max()) or 1.0
        norm = colors.Normalize(vmin=-vmax, vmax=vmax)
        ax.plot_surface(
            r * x,
            r * y,
            r * z,
            facecolors=cmap(norm(values)),
            antialiased=True,
            shade=False,
        )
        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.set_zlabel("Z")
        ax.set_box_aspect((1, 1, 1))
        ax.set_title(f"$Y_{{{n}}}^{{{m}}}$")
        mappable = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
        color_bar = fig.colorbar(mappable, ax=ax, shrink=0.5, aspect=10, pad=0.1)
        color_bar.set_label(f"Re $Y_{{{n}}}^{{{m}}}$")
    _finish(fig, save_path, show)


_LATEX_NAMES = {
    "legendre": "$P_n(x)$",
    "associated-legendre": "$P_n^m(x)$",
    "spherical-harmonic": r"$Y_n^m(\theta, \varphi)$",
}


def plot_benchmark(
    result: engine.BenchResult, *, log_scale: bool, save: Path | None, show: bool | None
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
        _finish(fig, save, show)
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
    _finish(fig, save, show)


def plotbench_command(
    csv: Annotated[
        Path,
        typer.Argument(
            help="CSV file written by 'polyharmonics benchmark ... --csv' (the '.csv' "
            "extension may be omitted).",
            metavar="PATH",
            show_default=False,
        ),
    ],
    log_scale: Annotated[
        bool, typer.Option("--log", help="Use a logarithmic scale for the times.")
    ] = False,
    save: SaveOption = None,
    force: ForceOption = False,
    show: ShowOption = None,
) -> None:
    """Plot the results of a benchmark saved with --csv."""
    path = csv
    if not path.is_file() and path.suffix.lower() != ".csv":
        path = path.with_name(path.name + ".csv")
    if not path.is_file():
        raise typer.BadParameter(f"file {csv} not found.", param_hint="PATH")
    try:
        result = engine.read_csv(path)
    except engine.CSVFormatError as exc:
        raise error(f"{path} is not a polyharmonics benchmark file: {exc}") from None
    plot_benchmark(result, log_scale=log_scale, save=_save_path(save, force), show=show)
