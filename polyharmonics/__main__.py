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
    cli_app(prog_name="polyharmonics")


if __name__ == "__main__":
    app()
