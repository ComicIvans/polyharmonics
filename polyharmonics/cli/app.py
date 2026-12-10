"""The ``polyharmonics`` Typer application.

The command modules only import numpy, sympy, matplotlib and the library inside the
commands, so that ``polyharmonics --help`` and simple commands start quickly.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Annotated, Any

import typer

from . import (
    analysis_cmd,
    benchmark_cmd,
    coupling_cmd,
    export_cmd,
    families_cmd,
    functions_cmd,
    physics_cmd,
    plot_cmd,
    tools_cmd,
)
from ._common import console, set_quiet

app = typer.Typer(
    name="polyharmonics",
    help="Orthogonal polynomials on the unit sphere: Legendre polynomials, associated "
    "Legendre functions, spherical harmonics and related functions.",
    add_completion=True,
    no_args_is_help=True,
    pretty_exceptions_show_locals=False,
)

FUNCTIONS = "Functions"
FAMILIES = "Other families"
SPHERE = "Analysis on the sphere"
COUPLING = "Coupling and rotations"
PHYSICS = "Applications"
EXPORT = "Tables and export"
PLOTS = "Plots"
TOOLS = "Verification, benchmarks and cache"


def _version_callback(print_version: bool) -> None:
    if print_version:
        from polyharmonics import __version__

        console.print(f"[yellow]polyharmonics[/] version: [bold blue]{__version__}[/]")
        raise typer.Exit()


@app.callback()
def main(
    version: Annotated[
        bool,
        typer.Option(
            "--version",
            "-v",
            callback=_version_callback,
            is_eager=True,
            help="Print the version of polyharmonics and exit.",
        ),
    ] = False,
    quiet: Annotated[
        bool,
        typer.Option(
            "--quiet",
            "-q",
            help="No progress messages, timings or notes on standard error.",
        ),
    ] = False,
    no_cache: Annotated[
        bool,
        typer.Option(
            "--no-cache",
            help="Do not use the disk cache of symbolic results (even if "
            "POLYHARMONICS_DISK_CACHE is set).",
        ),
    ] = False,
    cache_dir: Annotated[
        Path | None,
        typer.Option(
            "--cache-dir",
            help="Use a disk cache of symbolic results in this folder.",
            file_okay=False,
            show_default=False,
        ),
    ] = None,
) -> None:
    set_quiet(quiet)
    if no_cache and cache_dir is not None:
        raise typer.BadParameter(
            "--no-cache and --cache-dir cannot be used together.",
            param_hint="'--cache-dir'",
        )
    if no_cache or cache_dir is not None:
        from polyharmonics.cache import disable_disk_cache, enable_disk_cache

        if no_cache:
            disable_disk_cache()
        else:
            try:
                enable_disk_cache(cache_dir)
            except (ValueError, OSError) as exc:
                raise typer.BadParameter(str(exc), param_hint="'--cache-dir'") from None


def _register(
    name: str, panel: str, fun: Callable[..., Any], *, negative: bool = False
) -> None:
    app.command(
        name,
        rich_help_panel=panel,
        context_settings=families_cmd.NEGATIVE_ARGS if negative else None,
        cls=families_cmd.NegativeArgsCommand if negative else None,
    )(fun)


# Functions.
_register("legendre", FUNCTIONS, functions_cmd.legendre_command)
_register("associated-legendre", FUNCTIONS, functions_cmd.associated_legendre_command)
_register("spherical-harmonic", FUNCTIONS, functions_cmd.spherical_harmonic_command)
_register("zonal", FUNCTIONS, families_cmd.zonal_command)

# Other families.
_register("gegenbauer", FAMILIES, families_cmd.gegenbauer_command, negative=True)
_register("jacobi", FAMILIES, families_cmd.jacobi_command, negative=True)
_register("spin", FAMILIES, families_cmd.spin_command, negative=True)
_register("hyperspherical", FAMILIES, families_cmd.hyperspherical_command)
_register("solid-harmonic", FAMILIES, families_cmd.solid_harmonic_command, negative=True)
_register("harmonic-basis", FAMILIES, families_cmd.harmonic_basis_command)
_register("harmonic-projection", FAMILIES, families_cmd.harmonic_projection_command)
_register("zernike", FAMILIES, families_cmd.zernike_command, negative=True)
_register("zernike-index", FAMILIES, families_cmd.zernike_index_command, negative=True)

# Analysis on the sphere.
app.add_typer(analysis_cmd.quad_app, name="quad", rich_help_panel=SPHERE)
_register("expand", SPHERE, analysis_cmd.expand_command)
_register("series", SPHERE, analysis_cmd.series_command)
_register("funk-hecke", SPHERE, analysis_cmd.funk_hecke_command)
_register("addition-theorem", SPHERE, analysis_cmd.addition_theorem_command, negative=True)

# Coupling and rotations.
_register("wigner-3j", COUPLING, coupling_cmd.wigner_3j_command, negative=True)
_register("wigner-6j", COUPLING, coupling_cmd.wigner_6j_command, negative=True)
_register("clebsch-gordan", COUPLING, coupling_cmd.clebsch_gordan_command, negative=True)
_register("gaunt", COUPLING, coupling_cmd.gaunt_command, negative=True)
_register(
    "harmonic-product", COUPLING, coupling_cmd.harmonic_product_command, negative=True
)
_register("legendre-product", COUPLING, coupling_cmd.legendre_product_command)
_register("wigner-d", COUPLING, coupling_cmd.wigner_d_command, negative=True)
_register("rotate", COUPLING, coupling_cmd.rotate_command, negative=True)

# Applications.
_register("orbital", PHYSICS, physics_cmd.orbital_command, negative=True)
_register("multipole", PHYSICS, physics_cmd.multipole_command, negative=True)

# Tables and export.
_register("table", EXPORT, export_cmd.table_command)
_register("export", EXPORT, export_cmd.export_command)

# Plots.
_register("plot2d", PLOTS, plot_cmd.plot2d_command)
_register("plotsh", PLOTS, plot_cmd.plotsh_command)
_register("plotvsh", PLOTS, plot_cmd.plotvsh_command, negative=True)
_register("plotdisk", PLOTS, plot_cmd.plotdisk_command, negative=True)
_register("animate", PLOTS, plot_cmd.animate_command)
_register("plotbench", PLOTS, plot_cmd.plotbench_command)

# Verification, benchmarks and cache.
_register("selfcheck", TOOLS, tools_cmd.selfcheck_command)
_register("accuracy", TOOLS, tools_cmd.accuracy_command)
app.add_typer(benchmark_cmd.app, name="benchmark", rich_help_panel=TOOLS)
app.add_typer(
    benchmark_cmd.report_app,
    name="report",
    rich_help_panel=TOOLS,
    help="Build and compare benchmark reports (same as 'benchmark report').",
)
app.add_typer(tools_cmd.cache_app, name="cache", rich_help_panel=TOOLS)
