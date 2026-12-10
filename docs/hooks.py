"""MkDocs hooks of the documentation site.

``on_files`` adds the page ``cli/reference.md``, generated at build time from the Typer
application, so the command line reference never goes out of date. It lists every
visible command with its usage, arguments and options (hidden aliases are left out).
"""

from __future__ import annotations

import re
from typing import Any

from mkdocs.config.defaults import MkDocsConfig
from mkdocs.structure.files import File, Files

CLI_PAGE = "cli/reference.md"

# Rich console markup used in some help texts, e.g. "[bold]...[/]" or "[yellow]".
_RICH_MARKUP = re.compile(
    r"\[/?(?:bold|italic|dim|underline|red|green|yellow|blue|cyan)?\]"
)


def _clean(text: str) -> str:
    """Help text as markdown: no rich markup, no escaping problems in tables."""
    text = _RICH_MARKUP.sub("", text)
    # Typer keeps the docstring's paragraph breaks; "\b" marks unwrapped click blocks.
    return text.replace("\b\n", "").strip()


def _command_docs(command: Any, ctx: Any, path: str, level: int) -> list[str]:
    # Click objects, typed loosely: recent Typer releases ship their own copy of click.
    heading = "#" * min(level, 6)
    lines = [f"{heading} `{path}`", ""]
    if command.help:
        lines += [_clean(command.help), ""]
    usage = " ".join(command.collect_usage_pieces(ctx))
    lines += ["```console", f"$ {path} {usage}".rstrip(), "```", ""]
    arguments: list[tuple[str, str]] = []
    options: list[tuple[str, str]] = []
    for param in command.get_params(ctx):
        if getattr(param, "hidden", False):
            continue
        record = param.get_help_record(ctx)
        if record is None:
            continue
        target = arguments if param.param_type_name == "argument" else options
        target.append(record)
    for title, records in (("Arguments", arguments), ("Options", options)):
        if not records:
            continue
        lines += [f"**{title}**:", ""]
        for name, help_text in records:
            entry = f"- `{name}`"
            if help_text:
                entry += f": {_clean(help_text)}"
            lines.append(entry.replace("\n", " "))
        lines.append("")
    if hasattr(command, "list_commands"):
        subcommands = [
            (name, sub)
            for name in command.list_commands(ctx)
            if (sub := command.get_command(ctx, name)) is not None and not sub.hidden
        ]
        if subcommands:
            lines += ["**Commands**:", ""]
            for name, sub in subcommands:
                summary = _clean(sub.get_short_help_str(limit=200))
                lines.append(f"- `{name}`: {summary}" if summary else f"- `{name}`")
            lines.append("")
        for name, sub in subcommands:
            sub_ctx = sub.context_class(sub, info_name=name, parent=ctx)
            lines += _command_docs(sub, sub_ctx, f"{path} {name}", level + 1)
    return lines


def cli_reference() -> str:
    """Markdown reference of the ``polyharmonics`` command."""
    import typer

    from polyharmonics.cli.app import app

    command = typer.main.get_command(app)
    ctx = command.context_class(command, info_name="polyharmonics")
    intro = [
        "# Command reference",
        "",
        "Generated from the command line application when the site is built. Run",
        "`polyharmonics COMMAND --help` for the same information in a terminal, and see",
        "[the overview](index.md) for the argument syntax.",
        "",
    ]
    body = _command_docs(command, ctx, "polyharmonics", 2)
    return "\n".join(intro + body).rstrip() + "\n"


def on_files(files: Files, config: MkDocsConfig, **kwargs: Any) -> Files:
    files.append(File.generated(config, CLI_PAGE, content=cli_reference()))
    return files
