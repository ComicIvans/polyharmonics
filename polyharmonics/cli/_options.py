"""Option types shared by several commands (conventions, backends, files)."""

from __future__ import annotations

from enum import StrEnum
from pathlib import Path
from typing import Annotated, Literal, cast

import typer


class Normalization(StrEnum):
    """Values accepted by ``--normalization`` (:data:`polyharmonics.conventions.Norm`)."""

    unnormalized = "unnormalized"
    orthonormal = "orthonormal"
    four_pi = "4pi"
    schmidt = "schmidt"


class Backend(StrEnum):
    """Values accepted by ``--backend``."""

    numpy = "numpy"
    mpmath = "mpmath"
    sympy = "sympy"


class Wrt(StrEnum):
    """Values accepted by ``--wrt``."""

    theta = "theta"
    x = "x"


class BranchCut(StrEnum):
    """Values accepted by ``--branch-cut``."""

    two = "2"
    three = "3"


class QMethod(StrEnum):
    """Values accepted by ``--method`` with ``--second-kind``."""

    rec = "rec"
    exp = "exp"


def branch_cut_value(value: BranchCut) -> Literal[2, 3]:
    return cast(Literal[2, 3], int(value.value))


CsphaseOption = Annotated[
    bool,
    typer.Option(
        "--csphase",
        help="Include the Condon-Shortley phase (-1)ᵐ (the library's default omits it).",
    ),
]
RealOption = Annotated[
    bool,
    typer.Option(
        "--real",
        "-r",
        help="Real (tesseral) harmonics: √2 Re Yₙᵐ (m > 0), Yₙ⁰, √2 Im Yₙ^|m| (m < 0).",
    ),
]
BackendOption = Annotated[
    Backend,
    typer.Option(
        "--backend",
        case_sensitive=False,
        help="Numeric backend of --at: numpy (fast, double precision), mpmath "
        "(arbitrary precision, see --dps) or sympy (exact values at exact points).",
    ),
]
DpsOption = Annotated[
    int | None,
    typer.Option(
        "--dps",
        min=1,
        max=100000,
        help="Decimal digits of the mpmath backend (needs --backend mpmath).",
        show_default=False,
    ),
]
DiffOption = Annotated[
    int,
    typer.Option(
        "--diff",
        "-d",
        min=0,
        max=2,
        help="Also print the first (1) or first and second (2) derivatives.",
    ),
]
BranchCutOption = Annotated[
    BranchCut,
    typer.Option(
        "--branch-cut",
        help="2: the functions on [-1, 1] (Ferrers); 3: the analytic continuation off "
        "[-1, 1] (|x| > 1 and complex x such as 2+1j). Not with --polar.",
    ),
]
PointsOption = Annotated[
    str | None,
    typer.Option(
        "--points",
        help="Read the evaluation points from a file: .npy, or text/CSV with one point "
        "per line ('-' reads standard input).",
        metavar="FILE",
        show_default=False,
    ),
]
OutputFileOption = Annotated[
    Path | None,
    typer.Option(
        "--output",
        "-o",
        help="Write the result to this file instead of printing it.",
        dir_okay=False,
        show_default=False,
    ),
]
ForceOption = Annotated[
    bool, typer.Option("--force", "-f", help="Overwrite the output file if it exists.")
]
