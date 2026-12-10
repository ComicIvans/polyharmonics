"""Entry point of the ``polyharmonics`` command (also ``python -m polyharmonics``).

The command line interface needs optional dependencies (``pip install
"polyharmonics[cli]"``). They are only imported when :func:`app` runs, so importing
this module is cheap and has no side effects (benchmark worker processes started with
``spawn`` import it again).
"""

from __future__ import annotations

import sys

#: Top-level modules of the optional "cli" extra (and of their dependencies).
_CLI_MODULES = frozenset(
    {
        "typer",
        "click",
        "shellingham",
        "typing_extensions",
        "annotated_doc",
        "rich",
        "markdown_it",
        "mdurl",
        "pygments",
        "matplotlib",
        "scipy",
    }
)

INSTALL_HINT = (
    "The polyharmonics command line interface needs extra dependencies. "
    'Install them with:\n\n    pip install "polyharmonics[cli]"\n'
)


def app() -> None:
    """Run the command line interface (exits with code 1 if the extra is missing)."""
    try:
        from polyharmonics.cli._common import configure_stdio
        from polyharmonics.cli.app import app as cli_app
    except ImportError as exc:
        if (exc.name or "").partition(".")[0] not in _CLI_MODULES:
            raise
        sys.stderr.write(
            f"Error: the module {exc.name!r} is not installed.\n{INSTALL_HINT}"
        )
        raise SystemExit(1) from None
    configure_stdio()
    try:
        cli_app(prog_name="polyharmonics")
    except OSError as exc:
        if not _closed_stdout(exc):
            raise
        # The reader of a pipe went away (``polyharmonics ... | head``): stop quietly,
        # without a traceback or a failed flush at exit, as click does for EPIPE.
        _silence_stdout()
        raise SystemExit(1) from None


def _closed_stdout(exc: OSError) -> bool:
    """Whether ``exc`` comes from writing to a standard output whose reader closed.

    That is a ``BrokenPipeError`` (``EPIPE``), or on Windows an ``EINVAL`` raised while
    writing or flushing (the console renderer of rich and the C runtime report a closed
    pipe that way) when the output is not a terminal.
    """
    import errno

    if isinstance(exc, BrokenPipeError) or exc.errno == errno.EPIPE:
        return True
    if sys.platform != "win32" or exc.errno != errno.EINVAL:
        return False
    try:
        if sys.stdout is None or sys.stdout.isatty():
            return False
    except (ValueError, OSError):
        return True
    tb = exc.__traceback__
    while tb is not None and tb.tb_next is not None:
        tb = tb.tb_next
    name = tb.tb_frame.f_code.co_name if tb is not None else ""
    return any(word in name for word in ("write", "flush", "print"))


def _silence_stdout() -> None:
    import os

    try:
        devnull = os.open(os.devnull, os.O_WRONLY)
        os.dup2(devnull, sys.stdout.fileno())
        os.close(devnull)
    except (AttributeError, ValueError, OSError):  # pragma: no cover
        pass


if __name__ == "__main__":
    app()
