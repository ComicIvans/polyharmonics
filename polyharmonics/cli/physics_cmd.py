"""Applications: hydrogen-like orbitals (``orbital``) and multipoles (``multipole``)."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated, Any, Literal

import typer

from ._common import output_path, phi, print_result, theta, unicode_output
from ._options import CsphaseOption, ForceOption, RealOption
from ._output import (
    DigitsOption,
    Entry,
    FormatOption,
    OutputFormat,
    emit,
    format_number,
    latex,
)
from ._parsing import parse_floats, parse_sympy_number
from .analysis_cmd import _table
from .families_cmd import LatexOption, fmt_of, run, values_at


def orbital_command(
    n: Annotated[int, typer.Argument(min=1, help="Principal quantum number N >= 1.")],
    ell: Annotated[int, typer.Argument(min=0, help="Angular momentum L < N.")],
    m: Annotated[int, typer.Argument(help="Magnetic quantum number |M| <= L.")],
    real: RealOption = False,
    charge: Annotated[
        str, typer.Option("--Z", "-Z", help="Nuclear charge Z (exact: 2, 3/2...).")
    ] = "1",
    csphase: CsphaseOption = False,
    evaluate: Annotated[
        str | None,
        typer.Option(
            "--at",
            help="Evaluate ψ at points R:THETA:PHI separated by commas (atomic units).",
            metavar="R:THETA:PHI",
            show_default=False,
        ),
    ] = None,
    plot: Annotated[
        bool,
        typer.Option(
            "--plot", help="Draw |ψ|² (or ψ with --real) in the x-z plane (matplotlib)."
        ),
    ] = False,
    save: Annotated[
        Path | None,
        typer.Option("--save", "-o", help="Save the --plot figure.", dir_okay=False),
    ] = None,
    force: ForceOption = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Hydrogen-like orbital ψₙₗₘ(r, θ, φ) and its energy (atomic units)."""
    from polyharmonics.applications import hydrogen_energy, hydrogen_orbital, orbital_label

    fmt = fmt_of(print_latex, fmt)
    z = parse_sympy_number(charge, "'--Z'")
    if not z.is_positive:
        raise typer.BadParameter("the charge must be positive.", param_hint="'--Z'")
    if ell >= n or abs(m) > ell:
        raise typer.BadParameter(
            f"the quantum numbers need 0 <= L < N and |M| <= L, got {n} {ell} {m}.",
            param_hint="N L M",
        )
    label = ""
    if real and ell <= 3:
        label = orbital_label(ell, m)
    psi = "ψ" if unicode_output() else "psi"
    name = f"{psi}[{n},{ell},{m}]" + (f" ({n}{label})" if label else "")
    latex_name = rf"\psi_{{{n},{ell},{m}}}"
    fields: dict[str, Any] = {"n": n, "l": ell, "m": m, "Z": str(z)}
    if plot:
        _plot_orbital(n, ell, m, float(z), real, csphase, save, force)
        return
    if evaluate is None:
        expr = run(
            lambda: hydrogen_orbital(n, ell, m, Z=z, real=real, csphase=csphase), "N L M"
        )
        energy = hydrogen_energy(n, Z=z)
        args = f"r, {theta()}, {phi()}"
        entry = Entry(name, latex_name, args, r"r, \theta, \varphi", fields, expr)
        emit([entry], fmt, symbolic=True)
        if fmt is OutputFormat.text:
            print_result(f"E_{n} = {energy} hartree")
        elif fmt is OutputFormat.latex:
            print_result(f"E_{{{n}}} = {latex(energy)}")
        return
    points = []
    for item in evaluate.split(","):
        parts = item.split(":")
        if len(parts) != 3:
            raise typer.BadParameter(
                f"{item!r} is not a point R:THETA:PHI.", param_hint="'--at'"
            )
        points.append([parse_floats(p, "'--at'")[0] for p in parts])
    import numpy as np

    array = np.asarray(points, dtype=float)
    result = run(
        lambda: hydrogen_orbital(
            n,
            ell,
            m,
            array[:, 0],
            array[:, 1],
            array[:, 2],
            Z=float(z),
            real=real,
            csphase=csphase,
        ),
        "'--at'",
    )
    entries = []
    for (r, t, p), value in zip(points, values_at(result, len(points)), strict=True):
        text = f"{format_number(r)}, {format_number(t)}, {format_number(p)}"
        entries.append(
            Entry(
                name,
                latex_name,
                text,
                text,
                {**fields, "r": r, "theta": t, "phi": p},
                value,
            )
        )
    emit(entries, fmt, symbolic=False, digits=digits)


def _plot_orbital(
    n: int,
    ell: int,
    m: int,
    z: float,
    real: bool,
    csphase: bool,
    save: Path | None,
    force: bool,
) -> None:
    import numpy as np

    from polyharmonics.applications import hydrogen_orbital

    from .plot_cmd import _finish, _pyplot

    path = (
        output_path(save, force=force, option="'--save'", default_suffix=".png")
        if save is not None
        else None
    )
    plt = _pyplot()
    extent = (2.5 * n * n + 5.0) / z
    grid = np.linspace(-extent, extent, 301)
    xs, zs = np.meshgrid(grid, grid)
    r = np.hypot(xs, zs)
    th = np.arctan2(np.abs(xs), zs)
    ph = np.where(xs < 0, np.pi, 0.0)
    psi = hydrogen_orbital(n, ell, m, r, th, ph, Z=z, real=real, csphase=csphase)
    values = np.real(psi) if real else np.abs(psi) ** 2
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    cmap = "RdBu_r" if real else "inferno"
    limit = float(np.max(np.abs(values))) or 1.0
    image = ax.imshow(
        values,
        extent=(-extent, extent, -extent, extent),
        origin="lower",
        cmap=cmap,
        vmin=-limit if real else 0.0,
        vmax=limit,
    )
    fig.colorbar(image, ax=ax, label="ψ" if real else "|ψ|²")
    ax.set_xlabel("x (Bohr radii)")
    ax.set_ylabel("z (Bohr radii)")
    ax.set_title(f"n={n}, l={ell}, m={m}" + (" (real)" if real else ""))
    _finish(fig, path, None)


def multipole_command(
    charges: Annotated[
        list[str],
        typer.Option(
            "--charge",
            help="A point charge Q,X,Y,Z (repeatable; exact numbers such as 1/2 are "
            "kept exact).",
            show_default=False,
        ),
    ],
    nmax: Annotated[int, typer.Option("--nmax", "-N", min=0, help="Largest degree.")] = 2,
    real: RealOption = False,
    interior: Annotated[
        bool,
        typer.Option("--interior", help="Interior moments (potential inside the charges)."),
    ] = False,
    potential: Annotated[
        bool, typer.Option("--potential", help="Print the multipole potential instead.")
    ] = False,
    print_latex: LatexOption = False,
    fmt: FormatOption = OutputFormat.text,
    digits: DigitsOption = None,
) -> None:
    """Electrostatic multipole moments q_nm of point charges (and their potential)."""
    from polyharmonics.applications import multipole_moments, multipole_potential

    fmt = fmt_of(print_latex, fmt)
    parsed = []
    for item in charges:
        parts = item.split(",")
        if len(parts) != 4:
            raise typer.BadParameter(
                f"{item!r} is not a charge Q,X,Y,Z.", param_hint="'--charge'"
            )
        q, *xyz = (parse_sympy_number(p, "'--charge'") for p in parts)
        parsed.append((q, tuple(xyz)))
    region: Literal["interior", "exterior"] = "interior" if interior else "exterior"
    moments = run(
        lambda: multipole_moments(parsed, nmax, real=real, region=region),
        "'--charge'",
    )
    if potential:
        expr = run(
            lambda: multipole_potential(moments, real=real, region=region), "'--charge'"
        )
        phi_name = "Φ" if unicode_output() else "Phi"
        emit(
            [
                Entry(
                    phi_name,
                    r"\Phi",
                    f"r, {theta()}, {phi()}",
                    r"r, \theta, \varphi",
                    {},
                    expr,
                )
            ],
            fmt,
            symbolic=True,
        )
        return
    _table(["n", "m", "q_nm"], [[n, m, q] for (n, m), q in moments.items()], fmt, digits)
