"""Verification and maintenance: ``selfcheck``, ``accuracy`` and ``cache``."""

from __future__ import annotations

import json
from enum import StrEnum
from pathlib import Path
from typing import Annotated, Any

import typer

from ._common import (
    error,
    note,
    output_path,
    print_result,
    set_quiet,
    show_warnings,
    state,
)
from ._options import ForceOption
from ._output import dump_json, print_plain
from ._parsing import parse_int_list
from .families_cmd import run

cache_app = typer.Typer(
    help="The disk cache of symbolic results (off unless POLYHARMONICS_DISK_CACHE or "
    "--cache-dir is set).",
    no_args_is_help=True,
)


def selfcheck_command(
    full: Annotated[
        bool,
        typer.Option(
            "--full", help="Larger degrees (40 numeric, 6 symbolic); about 2 minutes."
        ),
    ] = False,
    deep: Annotated[
        bool, typer.Option("--deep", help="Also compare with mpmath directly.")
    ] = False,
    symbolic: Annotated[
        bool, typer.Option("--symbolic/--no-symbolic", help="Run the symbolic checks.")
    ] = True,
    numeric: Annotated[
        bool, typer.Option("--numeric/--no-numeric", help="Run the numeric checks.")
    ] = True,
    n_max: Annotated[
        int | None,
        typer.Option(
            "--n-max",
            min=0,
            help="Numeric degree (the symbolic one is min(N, 8)). The scipy comparison "
            "gets slow for large N (about 45 s at N = 60).",
            show_default=False,
        ),
    ] = None,
    scipy: Annotated[
        bool | None,
        typer.Option(
            "--scipy/--no-scipy",
            help="Compare with scipy (default: when scipy >= 1.15 is installed).",
            show_default=False,
        ),
    ] = None,
    identities: Annotated[
        list[str] | None,
        typer.Option(
            "--identity",
            "-i",
            help="Run only this identity (repeatable; see --list).",
            show_default=False,
        ),
    ] = None,
    list_identities: Annotated[
        bool, typer.Option("--list", help="List the identities and exit.")
    ] = False,
    json_file: Annotated[
        Path | None,
        typer.Option(
            "--json", help="Also write the report as JSON to this file.", dir_okay=False
        ),
    ] = None,
    markdown: Annotated[
        bool, typer.Option("--markdown", help="Print the report as a markdown table.")
    ] = False,
    force: ForceOption = False,
    quiet: Annotated[
        bool, typer.Option("--quiet", "-q", help="No progress lines.")
    ] = False,
) -> None:
    """Check the mathematical identities of the installed library.

    Exits with code 1 if any check fails (attach the output to bug reports).
    """
    from polyharmonics import checks

    if quiet:
        set_quiet(True)
    if list_identities:
        for name in checks.list_identities():
            print_result(f"{name}: {checks.describe_identity(name)}")
        return
    path = (
        output_path(json_file, force=force, option="'--json'", default_suffix=".json")
        if json_file is not None
        else None
    )

    def progress(result: Any) -> None:
        mark = "ok" if result.passed else "FAIL"
        note(
            f"{result.name:<32} {result.mode:<8} n<={result.n_max:<4} "
            f"max error {result.max_error:.3g}  {mark}"
        )

    report = run(
        lambda: checks.selfcheck(
            quick=not full,
            symbolic=symbolic,
            numeric=numeric,
            n_max=n_max,
            scipy="auto" if scipy is None else scipy,
            deep=deep,
            identities=identities,
            callback=None if state.quiet else progress,
        ),
        "'--identity'",
        "Checking",
    )
    print_plain(report.to_markdown() if markdown else str(report))
    if path is not None:
        try:
            path.write_text(
                json.dumps(report.to_dict(), indent=2) + "\n",
                encoding="utf-8",
                newline="\n",
            )
        except OSError as exc:
            raise error(f"cannot write {path}: {exc.strerror or exc}") from None
        note(f"Report saved to {path}")
    raise typer.Exit(code=report.exit_code)


class AccuracyFunction(StrEnum):
    legendre = "legendre"
    associated_legendre = "associated-legendre"
    spherical_harmonic = "spherical-harmonic"


#: Short names accepted by ``accuracy``.
_FUNCTION_ALIASES = {
    "p": "legendre",
    "pn": "legendre",
    "pnm": "associated-legendre",
    "alf": "associated-legendre",
    "ynm": "spherical-harmonic",
    "y": "spherical-harmonic",
}


class AccuracyFormat(StrEnum):
    markdown = "markdown"
    csv = "csv"
    json = "json"


class Metric(StrEnum):
    local = "local"
    pointwise = "pointwise"


def _function(value: str) -> str:
    name = _FUNCTION_ALIASES.get(value.lower(), value.lower())
    if name not in {f.value for f in AccuracyFunction}:
        raise typer.BadParameter(
            f"unknown function {value!r} (use legendre, associated-legendre, "
            "spherical-harmonic, or P, Pnm, Ynm).",
            param_hint="FUNCTION",
        )
    return name


def accuracy_command(
    function: Annotated[
        str,
        typer.Argument(
            help="legendre, associated-legendre or spherical-harmonic (or P, Pnm, Ynm).",
            show_default=False,
        ),
    ],
    degrees: Annotated[
        str | None,
        typer.Option(
            "--degrees",
            help="Comma-separated degrees or ranges (default: 0,1,2,5,...,1000).",
            show_default=False,
        ),
    ] = None,
    n_max: Annotated[
        int | None,
        typer.Option(
            "--n-max",
            min=0,
            help="Degrees 0..N on a log-like subset instead.",
            show_default=False,
        ),
    ] = None,
    orders: Annotated[
        str,
        typer.Option(
            "--orders",
            help="default (a few orders per degree), all (slow at large n), or a "
            "comma-separated list such as 0,1,-1.",
        ),
    ] = "default",
    normalization: Annotated[
        str | None,
        typer.Option(
            "--normalization",
            "-n",
            help="unnormalized, orthonormal, 4pi or schmidt (default: orthonormal).",
            show_default=False,
        ),
    ] = None,
    polar: Annotated[
        bool, typer.Option("--polar", "-p", help="Points are angles θ.")
    ] = False,
    metric: Annotated[
        Metric, typer.Option("--metric", case_sensitive=False, help="Error metric.")
    ] = Metric.local,
    dps: Annotated[
        int, typer.Option("--dps", min=20, max=10000, help="Digits of the reference.")
    ] = 50,
    compare: Annotated[
        str | None,
        typer.Option(
            "--compare",
            help="Comma-separated candidates: polyharmonics, scipy, "
            "polyharmonics-mpmath (default: polyharmonics, and scipy if installed).",
            show_default=False,
        ),
    ] = None,
    fmt: Annotated[
        AccuracyFormat,
        typer.Option("--format", case_sensitive=False, help="Output format."),
    ] = AccuracyFormat.markdown,
    output: Annotated[
        Path | None,
        typer.Option("--output", "-o", help="Write to this file.", dir_okay=False),
    ] = None,
    force: ForceOption = False,
    fail_above: Annotated[
        float | None,
        typer.Option(
            "--fail-above",
            min=0,
            help="Exit with code 1 if polyharmonics has an error above this many ulps.",
            show_default=False,
        ),
    ] = None,
) -> None:
    """Accuracy (in ulps) of the numeric functions against an mpmath reference."""
    from polyharmonics.accuracy import accuracy_table

    name = _function(function).replace("-", "_")
    if degrees is not None and n_max is not None:
        raise typer.BadParameter(
            "--degrees and --n-max cannot be used together.", param_hint="'--n-max'"
        )
    if normalization is not None and normalization not in _ACCURACY_NORMALIZATIONS:
        raise typer.BadParameter(
            f"{normalization!r} is not one of {', '.join(_ACCURACY_NORMALIZATIONS)}.",
            param_hint="'--normalization'",
        )
    kwargs: dict[str, Any] = {
        "polar": polar,
        "metric": metric.value,
        "dps": dps,
        "normalization": normalization,
    }
    if degrees is not None:
        kwargs["degrees"] = parse_int_list(degrees, "'--degrees'", minimum=0)
    elif n_max is not None:
        kwargs["degrees"] = _log_degrees(n_max)
    if orders == "all":
        kwargs["orders"] = "all"
    elif orders != "default":
        kwargs["orders"] = parse_int_list(orders, "'--orders'")
    if compare is not None:
        candidates = [c.strip() for c in compare.split(",") if c.strip()]
        unknown = [c for c in candidates if c not in _ACCURACY_CANDIDATES]
        if unknown or not candidates:
            problem = f"unknown candidate {unknown[0]!r}" if unknown else "no candidate"
            raise typer.BadParameter(
                f"{problem}: use {', '.join(_ACCURACY_CANDIDATES)}.",
                param_hint="'--compare'",
            )
        kwargs["compare"] = candidates
    path = (
        output_path(output, force=force, option="'--output'", default_suffix=_EXT[fmt])
        if output is not None
        else None
    )
    with show_warnings():
        try:
            table = run(lambda: accuracy_table(name, **kwargs), "FUNCTION", "Measuring")
        except ImportError as exc:
            raise error(str(exc)) from None
    if not list(table):
        raise typer.BadParameter(
            "no (n, m) pair is left: every order is larger than the degrees.",
            param_hint="'--orders'",
        )
    if fmt is AccuracyFormat.csv:
        text = table.to_csv()
    elif fmt is AccuracyFormat.json:
        text = dump_json([_row_dict(row) for row in table])
    else:
        text = table.to_markdown()
    if path is None:
        print_plain(text)
    else:
        try:
            path.write_text(text, encoding="utf-8", newline="\n")
        except OSError as exc:
            raise error(f"cannot write {path}: {exc.strerror or exc}") from None
        note(f"Table saved to {path}")
    if fail_above is not None:
        worst = max(
            (row.max_ulp_error for row in table if row.candidate == "polyharmonics"),
            default=0.0,
        )
        if not worst <= fail_above:
            raise error(
                f"polyharmonics has an error of {worst:.3g} ulps (> {fail_above:g})."
            )


_ACCURACY_NORMALIZATIONS = ("unnormalized", "orthonormal", "4pi", "schmidt")
_ACCURACY_CANDIDATES = ("polyharmonics", "polyharmonics-mpmath", "scipy")

_EXT = {
    AccuracyFormat.markdown: ".md",
    AccuracyFormat.csv: ".csv",
    AccuracyFormat.json: ".json",
}


def _log_degrees(n_max: int) -> list[int]:
    """0..n_max on a log-like subset: 0, 1, 2, 5, 10, 20, 50, ... and n_max."""
    degrees = {0, n_max}
    base = 1
    while base <= n_max:
        for k in (1, 2, 5):
            if k * base <= n_max:
                degrees.add(k * base)
        base *= 10
    return sorted(degrees)


def _row_dict(row: Any) -> dict[str, Any]:
    from dataclasses import asdict, is_dataclass

    from ._output import json_value

    data: dict[str, Any] = (
        asdict(row) if is_dataclass(row) and not isinstance(row, type) else dict(vars(row))
    )
    return {key: json_value(value) for key, value in data.items()}


@cache_app.command("info")
def cache_info_command(
    verbose: Annotated[
        bool, typer.Option("--verbose", help="Also the counters of this process.")
    ] = False,
    fmt: Annotated[
        str, typer.Option("--format", help="text or json.", metavar="text|json")
    ] = "text",
) -> None:
    """Show where the disk cache is and how much it holds."""
    from polyharmonics.cache import cache_info

    info = cache_info()
    if fmt not in ("text", "json"):
        raise typer.BadParameter("use text or json.", param_hint="'--format'")
    if fmt == "json":
        data = {
            "enabled": info.disk_enabled,
            "path": str(info.disk_path),
            "entries": info.disk_entries,
            "bytes": info.disk_bytes,
            "stale_entries": info.disk_stale_entries,
        }
        if verbose:
            data.update(
                hits=info.hits, misses=info.misses, writes=info.writes, errors=info.errors
            )
        print_plain(dump_json(data))
        return
    enabled = (
        "yes"
        if info.disk_enabled
        else "no (set POLYHARMONICS_DISK_CACHE=1 or use --cache-dir)"
    )
    print_result(f"Enabled: {enabled}")
    print_result(f"Directory: {info.disk_path}")
    print_result(f"Entries: {info.disk_entries} ({_size(info.disk_bytes)})")
    print_result(f"Stale entries (other versions): {info.disk_stale_entries}")
    if verbose:
        print_result(
            f"Hits: {info.hits}, misses: {info.misses}, writes: {info.writes}, "
            f"errors: {info.errors}"
        )


def _size(size: int) -> str:
    value = float(size)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if value < 1024 or unit == "GiB":
            return f"{value:.0f} {unit}" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{size} B"  # pragma: no cover


@cache_app.command("clear")
def cache_clear_command(
    directory: Annotated[
        Path | None,
        typer.Option(
            "--dir",
            help="Clear this cache folder instead.",
            file_okay=False,
            show_default=False,
        ),
    ] = None,
) -> None:
    """Delete the entries of the disk cache (of every version)."""
    from polyharmonics import _disk_cache
    from polyharmonics.cache import enable_disk_cache

    if directory is not None:
        try:
            enable_disk_cache(directory)
        except (ValueError, OSError) as exc:
            raise typer.BadParameter(str(exc), param_hint="'--dir'") from None
    removed = _disk_cache.clear_disk()
    print_result(f"Removed {removed} entr{'y' if removed == 1 else 'ies'}.")
