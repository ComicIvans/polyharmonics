"""Parsers for the values accepted by the commands.

Every parser raises :class:`typer.BadParameter` (exit code 2) with a message that names
the argument or option as the user wrote it.

Index lists accept ranges (``0..5``, both ends included) when ``ranges=True``:

* degrees: ``2``, ``0,1,5``, ``0..10`` or ``0:10`` (a colon is only a range here,
  where it cannot be confused with a pair);
* pairs ``N:M``: either side may be a range (``0..3:1``, ``4:-2..2``), ``N:*`` means
  every order ``-N..N`` and ``n=0..3`` every pair with ``0 <= n <= 3``. Pairs
  produced by a range with ``|M| > N`` (identically zero functions) are dropped;
  explicit pairs are kept.
"""

from __future__ import annotations

import math
import sys
from collections.abc import Sequence
from fractions import Fraction
from pathlib import Path
from typing import TYPE_CHECKING, Any

import typer

if TYPE_CHECKING:
    import numpy as np

#: Above this number of expanded indices a warning is printed.
RANGE_WARNING = 1000
#: Above this number of expanded indices the input is rejected.
RANGE_LIMIT = 100_000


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


def _range(text: str, hint: str, what: str, sep: str = "..") -> list[int] | None:
    """``"a..b"`` -> ``[a, ..., b]``; ``None`` if ``text`` is not a range."""
    if sep not in text:
        return None
    first, _, last = text.partition(sep)
    lo = _int(first.strip(), hint, what)
    hi = _int(last.strip(), hint, what)
    if lo > hi:
        raise typer.BadParameter(
            f"the range {text!r} is empty (the first end must not exceed the second).",
            param_hint=hint,
        )
    if hi - lo >= RANGE_LIMIT:
        raise typer.BadParameter(
            f"the range {text!r} is too large (at most {RANGE_LIMIT} values).",
            param_hint=hint,
        )
    return list(range(lo, hi + 1))


def _check_size(count: int, hint: str) -> None:
    if count > RANGE_LIMIT:
        raise typer.BadParameter(
            f"too many indices ({count}; at most {RANGE_LIMIT}).", param_hint=hint
        )
    if count > RANGE_WARNING:
        from ._common import warn

        warn(f"{hint} expands to {count} functions; this may take a while.")


def parse_degrees(value: str, hint: str = "DEGREE", *, ranges: bool = False) -> list[int]:
    """``"2,0,5"`` -> ``[2, 0, 5]`` (degrees must be >= 0).

    With ``ranges=True`` the items may also be ranges ``a..b`` or ``a:b``.
    """
    degrees: list[int] = []
    for item in _items(value, hint):
        expanded = None
        if ranges:
            expanded = _range(item, hint, "expected a degree") or _range(
                item, hint, "expected a degree", ":"
            )
        degrees.extend(
            expanded if expanded is not None else [_int(item, hint, "expected a degree")]
        )
    for n in degrees:
        if n < 0:
            raise typer.BadParameter(f"the degree must be >= 0, got {n}.", param_hint=hint)
    if ranges:
        _check_size(len(degrees), hint)
    return degrees


def parse_pairs(
    value: str, hint: str = "N:M", *, ranges: bool = False
) -> list[tuple[int, int]]:
    """``"2:1,3:-2"`` -> ``[(2, 1), (3, -2)]`` (degree n >= 0, any order m).

    With ``ranges=True``: ``0..3:1``, ``4:-2..2``, ``3:*`` (every order) and
    ``n=0..3`` (every pair up to degree 3).
    """
    pairs: list[tuple[int, int]] = []
    for item in _items(value, hint):
        if ranges and item.lower().startswith("n="):
            rest = item[2:].strip()
            if not rest:
                raise typer.BadParameter(
                    f"{item!r} needs a degree or a range (e.g. n=0..3).", param_hint=hint
                )
            item = f"{rest}:*"
        parts = item.split(":")
        if len(parts) != 2:
            raise typer.BadParameter(
                f"{item!r} is not a pair of integers N:M (e.g. 3:1).", param_hint=hint
            )
        n_text, m_text = (part.strip() for part in parts)
        n_range = _range(n_text, hint, "expected N:M") if ranges else None
        ns = n_range if n_range is not None else [_int(n_text, hint, "expected N:M")]
        for n in ns:
            if n < 0:
                raise typer.BadParameter(
                    f"the degree N must be >= 0, got {n}.", param_hint=hint
                )
        if ranges and m_text == "*":
            pairs.extend((n, m) for n in ns for m in range(-n, n + 1))
            continue
        m_range = _range(m_text, hint, "expected N:M") if ranges else None
        ms = m_range if m_range is not None else [_int(m_text, hint, "expected N:M")]
        if n_range is None and m_range is None:
            pairs.append((ns[0], ms[0]))
        else:
            pairs.extend((n, m) for n in ns for m in ms if abs(m) <= n)
    if ranges:
        if not pairs:
            raise typer.BadParameter(
                "the ranges contain no pair with |M| <= N.", param_hint=hint
            )
        _check_size(len(pairs), hint)
    return pairs


def parse_int_list(value: str, hint: str, *, minimum: int | None = None) -> list[int]:
    """``"2,-1,0..3"`` -> ``[2, -1, 0, 1, 2, 3]`` (any integers, with ranges)."""
    numbers: list[int] = []
    for item in _items(value, hint):
        expanded = _range(item, hint, "expected an integer")
        numbers.extend(
            expanded if expanded is not None else [_int(item, hint, "expected an integer")]
        )
    if minimum is not None:
        for k in numbers:
            if k < minimum:
                raise typer.BadParameter(
                    f"the values must be >= {minimum}, got {k}.", param_hint=hint
                )
    _check_size(len(numbers), hint)
    return numbers


def parse_fraction(value: str, hint: str) -> Fraction:
    """``"3/2"``, ``"-1"`` or ``"0.5"`` -> an exact :class:`~fractions.Fraction`."""
    try:
        result = Fraction(value.strip())
    except (ValueError, ZeroDivisionError):
        raise typer.BadParameter(
            f"{value!r} is not an integer, a fraction (e.g. 3/2) or a decimal number.",
            param_hint=hint,
        ) from None
    return result


def parse_complex(text: str, hint: str) -> complex:
    """``"2+1j"`` or ``"0.5"`` -> a finite complex number."""
    try:
        value = complex(text.strip().replace(" ", ""))
    except ValueError:
        raise typer.BadParameter(
            f"{text!r} is not a number (complex numbers are written like 2+1j).",
            param_hint=hint,
        ) from None
    if not (math.isfinite(value.real) and math.isfinite(value.imag)):
        raise typer.BadParameter(f"{text!r} is not a finite number.", param_hint=hint)
    return value


def parse_complexes(value: str, hint: str) -> list[complex]:
    """``"0.5,2+1j"`` -> ``[0.5, 2+1j]``."""
    return [parse_complex(item, hint) for item in _items(value, hint)]


def parse_floats(value: str, hint: str = "'--at'") -> list[float]:
    """``"0.5,-1"`` -> ``[0.5, -1.0]``."""
    return [_float(item, hint) for item in _items(value, hint)]


def parse_angle_pairs(value: str, hint: str = "'--at'") -> list[tuple[float, float]]:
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


def parse_sympy(text: str, hint: str, *, extra: dict[str, Any] | None = None) -> Any:
    """Parse a sympy expression in the library's real symbols.

    ``x``, ``th``/``theta``/``θ`` and ``phi``/``φ`` are the symbols of
    :mod:`polyharmonics.symbols`; ``extra`` adds more names.
    """
    from sympy import SympifyError, sympify

    from polyharmonics import symbols

    names: dict[str, Any] = {
        "x": symbols.x,
        "th": symbols.th,
        "theta": symbols.th,
        "θ": symbols.th,
        "phi": symbols.phi,
        "φ": symbols.phi,
    }
    if extra:
        names.update(extra)
    try:
        return sympify(text, locals=names, rational=True)
    except (SympifyError, SyntaxError, TypeError, ValueError, AttributeError) as exc:
        reason = str(exc).splitlines()[0] if str(exc) else type(exc).__name__
        raise typer.BadParameter(
            f"{text!r} is not a valid expression ({reason}).", param_hint=hint
        ) from None


def parse_sympy_number(text: str, hint: str) -> Any:
    """Parse an exact number such as ``pi/2``, ``1/3`` or ``0.25`` (no free symbols)."""
    value = parse_sympy(text, hint)
    if getattr(value, "free_symbols", None) or not getattr(value, "is_number", False):
        raise typer.BadParameter(f"{text!r} is not a number.", param_hint=hint)
    if not value.is_finite:
        raise typer.BadParameter(f"{text!r} is not a finite number.", param_hint=hint)
    return value


def parse_angle(text: str, hint: str) -> float:
    """``"pi/3"``, ``"1.2"`` -> a finite float (sympy syntax is accepted)."""
    try:
        return float(text)
    except ValueError:
        pass
    value = parse_sympy_number(text, hint)
    if not value.is_real:
        raise typer.BadParameter(f"{text!r} is not a real number.", param_hint=hint)
    return float(value)


def read_points(path: str, hint: str, *, columns: int) -> np.ndarray:
    """Read evaluation points from a file (``-`` is standard input).

    ``.npy`` files are read with :func:`numpy.load` (``allow_pickle=False``); any other
    file is text with one point per line, the columns separated by commas, semicolons,
    tabs or spaces. Lines starting with ``#`` and a header line are skipped.

    Returns:
        A float array of shape ``(N,)`` (``columns == 1``) or ``(N, columns)``.
    """
    import numpy as np

    if path == "-":
        text = sys.stdin.read()
        array = _parse_text_points(text, hint, path)
    else:
        file = Path(path).expanduser()
        if not file.is_file():
            raise typer.BadParameter(f"{path} is not a file.", param_hint=hint)
        if file.suffix.lower() == ".npy":
            try:
                array = np.asarray(np.load(file, allow_pickle=False), dtype=float)
            except (ValueError, OSError, TypeError) as exc:
                raise typer.BadParameter(
                    f"cannot read {path}: {exc}", param_hint=hint
                ) from None
        else:
            try:
                text = file.read_text(encoding="utf-8-sig")
            except (OSError, UnicodeDecodeError) as exc:
                raise typer.BadParameter(
                    f"cannot read {path}: {exc}", param_hint=hint
                ) from None
            array = _parse_text_points(text, hint, path)
    if columns == 1:
        if array.ndim == 2 and array.shape[1] == 1:
            array = array[:, 0]
        array = array.reshape(-1) if array.ndim == 0 else array
        if array.ndim != 1:
            raise typer.BadParameter(
                f"{path} must have one column of numbers.", param_hint=hint
            )
    else:
        if array.ndim == 1 and array.size == columns:
            array = array.reshape(1, columns)
        if array.ndim != 2 or array.shape[1] != columns:
            raise typer.BadParameter(
                f"{path} must have {columns} columns of numbers.", param_hint=hint
            )
    if array.shape[0] == 0:
        raise typer.BadParameter(f"{path} contains no points.", param_hint=hint)
    if not np.all(np.isfinite(array)):
        raise typer.BadParameter(
            f"{path} contains values that are not finite numbers.", param_hint=hint
        )
    return array


def _parse_text_points(text: str, hint: str, path: str) -> np.ndarray:
    import numpy as np

    rows: list[list[float]] = []
    for number, raw in enumerate(text.splitlines(), start=1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        for sep in (",", ";", "\t"):
            line = line.replace(sep, " ")
        try:
            rows.append([float(item) for item in line.split()])
        except ValueError:
            if not rows and number == _first_content_line(text):
                continue  # a header line
            raise typer.BadParameter(
                f"line {number} of {path} is not a list of numbers: {raw.strip()!r}.",
                param_hint=hint,
            ) from None
    if not rows:
        return np.zeros((0,), dtype=float)
    widths = {len(row) for row in rows}
    if len(widths) != 1:
        raise typer.BadParameter(
            f"the lines of {path} have different numbers of columns.", param_hint=hint
        )
    array = np.asarray(rows, dtype=float)
    return array[:, 0] if array.shape[1] == 1 else array


def _first_content_line(text: str) -> int:
    for number, raw in enumerate(text.splitlines(), start=1):
        if raw.split("#", 1)[0].strip():
            return number
    return 0


def check_exclusive(hint: str, **given: Any) -> None:
    """Raise a usage error if more than one of the named options was given."""
    names = [name for name, value in given.items() if value not in (None, False)]
    if len(names) > 1:
        raise typer.BadParameter(
            f"{' and '.join(names)} cannot be used together.", param_hint=hint
        )


def comma_sequence(items: Sequence[str]) -> str:
    return ", ".join(items)
