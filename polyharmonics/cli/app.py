"""The ``polyharmonics`` Typer application."""

from __future__ import annotations

from typing import Annotated

import typer

from . import benchmark_cmd, functions_cmd, plot_cmd
from ._common import console

app = typer.Typer(
    name="polyharmonics",
    help="Orthogonal polynomials on the unit sphere: Legendre polynomials, associated "
    "Legendre functions and spherical harmonics.",
    add_completion=False,
    no_args_is_help=True,
    pretty_exceptions_show_locals=False,
)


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
) -> None:
    # The options of the main command are handled by their callbacks.
    return None


app.command("legendre")(functions_cmd.legendre_command)
app.command("associated-legendre")(functions_cmd.associated_legendre_command)
app.command("spherical-harmonic")(functions_cmd.spherical_harmonic_command)
app.command("plot2d")(plot_cmd.plot2d_command)
app.command("plotsh")(plot_cmd.plotsh_command)
app.command("plotbench")(plot_cmd.plotbench_command)
app.add_typer(benchmark_cmd.app, name="benchmark")
