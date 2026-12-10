"""Helpers shared by the commands: consoles, colors, names, output files."""

from __future__ import annotations

import contextlib
import importlib
import io
import os
import sys
from collections.abc import Iterator
from enum import StrEnum
from pathlib import Path
from types import ModuleType

import typer
from rich.console import Console
from rich.markup import escape

#: Results go to standard output, messages (status, timings, errors) to standard error.
console = Console(highlight=False)
err_console = Console(stderr=True, highlight=False)

INSTALL_HINT = (
    'Install the command line dependencies with: pip install "polyharmonics[cli]"'
)


class Color(StrEnum):
    """Colors accepted by ``--color``."""

    red = "red"
    green = "green"
    yellow = "yellow"
    blue = "blue"
    magenta = "magenta"
    cyan = "cyan"
    white = "white"


def configure_stdio() -> None:
    """Make sure that printing Unicode never crashes.

    When the output is redirected or piped on Windows Python uses the locale encoding
    (e.g. cp1252), which cannot encode subscripts, θ, φ or box drawing characters. Such
    streams are switched to UTF-8; interactive terminals keep their encoding but replace
    the characters they cannot show.
    """
    for stream in (sys.stdout, sys.stderr):
        encoding = (getattr(stream, "encoding", None) or "").lower().replace("-", "")
        reconfigure = getattr(stream, "reconfigure", None)
        if encoding.startswith("utf") or reconfigure is None:
            continue
        try:
            if stream.isatty():
                reconfigure(errors="replace")
            else:
                reconfigure(encoding="utf-8", errors="replace")
        except (ValueError, OSError, io.UnsupportedOperation):  # pragma: no cover
            pass


def unicode_output() -> bool:
    """Whether standard output can show non-ASCII characters."""
    return (console.encoding or "").lower().replace("-", "").startswith("utf")


_SUB = str.maketrans("-0123456789", "₋₀₁₂₃₄₅₆₇₈₉")
_SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def function_name(letter: str, n: int, m: int | None = None) -> str:
    """``P₂¹`` (or ``P_2^1`` when the output is not Unicode)."""
    if unicode_output():
        sup = "" if m is None else str(m).translate(_SUP)
        return f"{letter}{str(n).translate(_SUB)}{sup}"
    return f"{letter}_{n}" + ("" if m is None else f"^{m}")


def theta() -> str:
    return "θ" if unicode_output() else "theta"


def phi() -> str:
    return "φ" if unicode_output() else "phi"


def print_result(text: str, color: Color | None = None) -> None:
    """Print a result verbatim (no markup, no highlighting, no hard wrapping)."""
    style = f"bold {color.value}" if color is not None else "bold"
    console.print(text, style=style, markup=False, highlight=False, soft_wrap=True)


class _State:
    """Options of the main command shared by every command."""

    quiet: bool = False


state = _State()


def set_quiet(quiet: bool) -> None:
    """``--quiet``: no progress spinners, timings or notes on standard error."""
    state.quiet = quiet


def warn(message: str) -> None:
    """Print a warning to standard error (errors are always printed, warnings too)."""
    err_console.print(f"[bold yellow]Warning:[/] {escape(message)}", soft_wrap=True)


def note(message: str) -> None:
    """Print an informative message to standard error, unless ``--quiet``."""
    if not state.quiet:
        err_console.print(message, markup=False, highlight=False, soft_wrap=True)


@contextlib.contextmanager
def status(message: str) -> Iterator[None]:
    """A progress spinner on standard error (nothing with ``--quiet``)."""
    if state.quiet:
        yield
        return
    with err_console.status(message, spinner="dots"):
        yield


@contextlib.contextmanager
def show_warnings() -> Iterator[None]:
    """Print the Python warnings raised inside the block as ``Warning:`` lines."""
    import warnings

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        yield
    seen: set[str] = set()
    for item in caught:
        text = str(item.message)
        if text not in seen:
            seen.add(text)
            warn(text)


# Phrases of the library's error messages written in Python syntax, and their CLI form.
_CLI_PHRASES = (
    (
        "use polar=True to pass angles, or branch_cut=3 for |x| > 1",
        "use --polar to pass angles, or --branch-cut 3 for |x| > 1",
    ),
    ("use polar=True to pass angles", "use --polar to pass angles"),
    ("use polar=True for angles", "use --polar for angles"),
    ("the points in at must", "the points of --at must"),
    ("or diff_n > 0", "or --diff > 0"),
)


def usage_error(exc: BaseException, hint: str) -> typer.BadParameter:
    """A usage error (exit code 2) from a library exception, in CLI terms.

    The messages of the library name its keyword arguments (``polar=True``,
    ``backend='mpmath'``, ``format=...``); here they name the command line options,
    and the error points at the option concerned.
    """
    text = str(exc)
    if text.startswith("dps only applies to backend='mpmath'"):
        return typer.BadParameter("--dps needs --backend mpmath.", param_hint="'--dps'")
    if "; pass format=... (one of " in text:
        text = text.replace("; pass format=... (one of ", "; pass --format (one of ")
        return typer.BadParameter(text, param_hint="'--format'")
    for python, cli in _CLI_PHRASES:
        text = text.replace(python, cli)
    return typer.BadParameter(text, param_hint=hint)


def error(message: str, code: int = 1) -> typer.Exit:
    """Print an error message to standard error and return the exception to raise."""
    err_console.print(f"[bold red]Error:[/] {escape(message)}", soft_wrap=True)
    return typer.Exit(code=code)


def require(module: str) -> ModuleType:
    """Import an optional dependency of the command line interface.

    Raises:
        typer.Exit: with code 1 and an installation hint if the module is missing.
    """
    try:
        return importlib.import_module(module)
    except ImportError as exc:
        raise error(f"{exc.name or module} is not installed. {INSTALL_HINT}") from None


def output_path(
    path: Path,
    *,
    force: bool,
    option: str,
    default_suffix: str,
    suffixes: tuple[str, ...] | None = None,
) -> Path:
    """Validate a file the command is going to write and return its absolute path.

    The default suffix is appended when ``path`` has none (or, if ``suffixes`` is given,
    when its suffix is not one of them). Existing files are only overwritten with
    ``--force``.

    Raises:
        typer.BadParameter: if the file exists (without ``force``), is a directory or
            its folder does not exist.
    """
    suffix = path.suffix.lower()
    if not suffix or (suffixes is not None and suffix not in suffixes):
        path = path.with_name(path.name + default_suffix)
    path = path.expanduser().resolve()
    if path.is_dir():
        raise typer.BadParameter(f"{path} is a directory.", param_hint=option)
    if not path.parent.is_dir():
        raise typer.BadParameter(
            f"the folder {path.parent} does not exist.", param_hint=option
        )
    if path.exists() and not force:
        raise typer.BadParameter(
            f"{path} already exists (use --force to overwrite it).", param_hint=option
        )
    # Fail before a long computation rather than after it (read-only file or folder).
    if not os.access(path if path.exists() else path.parent, os.W_OK):
        raise typer.BadParameter(f"{path} is not writable.", param_hint=option)
    return path
