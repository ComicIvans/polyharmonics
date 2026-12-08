"""Parsers for the comma-separated values accepted by the commands.

Every parser raises :class:`typer.BadParameter` (exit code 2) with a message that names
the argument or option as the user wrote it.
"""

from __future__ import annotations

import math

import typer


def _items(value: str, hint: str) -> list[str]:
    items = [item.strip() for item in value.split(",")]
    if not value.strip() or any(not item for item in items):
        raise typer.BadParameter(
            "empty value in the comma-separated list.", param_hint=hint
        )
    return items


def _int(text: str, hint: str, what: str) -> int:
    try:
        return int(text)
    except ValueError:
        raise typer.BadParameter(
            f"{text!r} is not an integer ({what}).", param_hint=hint
        ) from None


def _float(text: str, hint: str) -> float:
    try:
        value = float(text)
    except ValueError:
        raise typer.BadParameter(f"{text!r} is not a number.", param_hint=hint) from None
    if not math.isfinite(value):
        raise typer.BadParameter(f"{text!r} is not a finite number.", param_hint=hint)
    return value


def parse_degrees(value: str, hint: str = "DEGREE") -> list[int]:
    """``"2,0,5"`` -> ``[2, 0, 5]`` (degrees must be >= 0)."""
    degrees = [_int(item, hint, "expected a degree") for item in _items(value, hint)]
    for n in degrees:
        if n < 0:
            raise typer.BadParameter(f"the degree must be >= 0, got {n}.", param_hint=hint)
    return degrees


def parse_pairs(value: str, hint: str = "N:M") -> list[tuple[int, int]]:
    """``"2:1,3:-2"`` -> ``[(2, 1), (3, -2)]`` (degree n >= 0, any order m)."""
    pairs = []
    for item in _items(value, hint):
        parts = item.split(":")
        if len(parts) != 2:
            raise typer.BadParameter(
                f"{item!r} is not a pair of integers N:M (e.g. 3:1).", param_hint=hint
            )
        n = _int(parts[0], hint, "expected N:M")
        m = _int(parts[1], hint, "expected N:M")
        if n < 0:
            raise typer.BadParameter(
                f"the degree N must be >= 0, got {n}.", param_hint=hint
            )
        pairs.append((n, m))
    return pairs


def parse_floats(value: str, hint: str = "'--eval'") -> list[float]:
    """``"0.5,-1"`` -> ``[0.5, -1.0]``."""
    return [_float(item, hint) for item in _items(value, hint)]


def parse_angle_pairs(value: str, hint: str = "'--eval'") -> list[tuple[float, float]]:
    """``"0.5:1,1:2"`` -> ``[(0.5, 1.0), (1.0, 2.0)]`` (pairs θ:φ)."""
    pairs = []
    for item in _items(value, hint):
        parts = item.split(":")
        if len(parts) != 2:
            raise typer.BadParameter(
                f"{item!r} is not a pair of angles THETA:PHI (e.g. 0.5:1).", param_hint=hint
            )
        pairs.append((_float(parts[0], hint), _float(parts[1], hint)))
    return pairs


def parse_limits(value: str, hint: str) -> tuple[float, float]:
    """``"-1,1"`` -> ``(-1.0, 1.0)`` (two increasing numbers)."""
    numbers = parse_floats(value, hint)
    if len(numbers) != 2 or numbers[0] >= numbers[1]:
        raise typer.BadParameter(
            "expected two increasing numbers separated by a comma (e.g. -1,1).",
            param_hint=hint,
        )
    return numbers[0], numbers[1]
