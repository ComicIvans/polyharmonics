"""Export expressions: LaTeX, MathML, numeric functions and source code.

The symbolic results of polyharmonics are sympy expressions in the real symbols
:data:`~polyharmonics.symbols.x`, :data:`~polyharmonics.symbols.th` (θ) and
:data:`~polyharmonics.symbols.phi` (φ). This module turns them into something you can
paste or compile elsewhere:

* :func:`to_latex` -- LaTeX that compiles with pdflatex (θ and φ become ``\\theta`` and
  ``\\varphi`` instead of raw Unicode), optionally labeled (``Y_{1}^{1}(\\theta, \\varphi) =
  ...``). :func:`latex_legendre`, :func:`latex_associated_legendre` and
  :func:`latex_spherical_harmonic` build the labeled formula of one function, with its
  conventions noted.
* :func:`latex_document` / :func:`write_latex_document` -- a complete, compilable
  document (amsmath ``equation`` and ``align`` environments) where long expressions are
  broken across lines at their top-level terms.
* :func:`to_mathml` -- presentation (or content) MathML that parses as XML.
* :func:`to_function` -- a vectorized numpy function of an expression.
* :func:`codegen` / :func:`codegen_functions` -- source code (C, Fortran, Julia, Rust or
  Python) of functions evaluating expressions, with common subexpressions factored out
  and complex values split into real and imaginary parts where the language needs it.
  :func:`harmonic_functions` builds the named expressions of several (n, m) at once.

Accuracy of the expanded forms
    The symbolic expressions are expanded polynomials (in ``x`` or in ``cos θ`` and
    ``sin θ``) whose coefficients alternate in sign and grow quickly with the degree, so
    evaluating them in floating point suffers catastrophic cancellation: the relative
    error is about 1e-5 at n = 33 and no digit is correct above n = 45 or so. Above degree
    25 :func:`to_function` and :func:`codegen` issue a
    :class:`~polyharmonics.warnings.PrecisionWarning`; use the numeric backend of the
    library functions (``at=...``) for high degrees instead.
"""

from __future__ import annotations

import builtins
import functools
import html.entities
import keyword
import re
import unicodedata
import warnings
from collections.abc import Callable, Iterable, Mapping, Sequence
from os import PathLike
from pathlib import Path
from typing import Any, Literal, SupportsIndex, TypeAlias

import numpy as np
from sympy import (
    Add,
    Basic,
    Expr,
    I,
    Mul,
    Pow,
    Rational,
    Symbol,
    cos,
    exp,
    lambdify,
    numbered_symbols,
    pi,
    sin,
    sympify,
)
from sympy import cse as sympy_cse
from sympy import horner as sympy_horner
from sympy import latex as sympy_latex
from sympy.functions.elementary.complexes import im as sympy_im
from sympy.functions.elementary.complexes import re as sympy_re

from ._lambdify import _compiled
from ._validation import as_bool
from .conventions import Norm, check_csphase, check_normalization
from .symbols import phi, th, x
from .warnings import PrecisionWarning

__all__ = [
    "DEFAULT_PREAMBLE",
    "codegen",
    "codegen_functions",
    "harmonic_functions",
    "latex_associated_legendre",
    "latex_document",
    "latex_legendre",
    "latex_spherical_harmonic",
    "to_function",
    "to_latex",
    "to_mathml",
    "write_latex_document",
]

LatexMode: TypeAlias = Literal["plain", "inline", "equation"]
Language: TypeAlias = Literal["c", "fortran", "julia", "rust", "python"]
HarmonicKind: TypeAlias = Literal[
    "legendre", "associated_legendre", "spherical_harmonic", "real_spherical_harmonic"
]
#: An entry of :func:`latex_document`: an expression, a LaTeX formula, or a pair
#: ``(label, expression or LaTeX)``.
LatexEntry: TypeAlias = "Expr | str | tuple[str, Expr | str]"

#: Degree above which the expanded expressions lose accuracy (see the module docstring).
_MAX_ACCURATE_DEGREE = 25

#: Default preamble of :func:`latex_document` (inserted after ``\documentclass``).
DEFAULT_PREAMBLE = "\n".join(
    [
        r"\usepackage{amsmath}",
        r"\usepackage{amssymb}",
        r"\usepackage[margin=2cm]{geometry}",
        r"\allowdisplaybreaks",
    ]
)

# ---------------------------------------------------------------------------------------
# LaTeX
# ---------------------------------------------------------------------------------------

_DEFAULT_LATEX_NAMES = {"θ": r"\theta", "φ": r"\varphi"}
# Greek capitals that have their own LaTeX command (the others look like Latin letters).
_LATEX_CAPITALS = {
    "gamma",
    "delta",
    "theta",
    "lambda",
    "xi",
    "pi",
    "sigma",
    "upsilon",
    "phi",
    "psi",
    "omega",
}
# The other Greek capitals look like Latin letters and have no LaTeX command.
_LATIN_CAPITALS = {
    "alpha": "A",
    "beta": "B",
    "epsilon": "E",
    "zeta": "Z",
    "eta": "H",
    "iota": "I",
    "kappa": "K",
    "mu": "M",
    "nu": "N",
    "omicron": "O",
    "rho": "P",
    "tau": "T",
    "chi": "X",
}


def _greek_name(char: str) -> tuple[str, bool] | None:
    """``("theta", False)`` for ``"θ"``, ``("omega", True)`` for ``"Ω"``; else None."""
    if len(char) != 1:
        return None
    match = re.fullmatch(
        r"GREEK (SMALL|CAPITAL) LETTER ([A-Z]+)", unicodedata.name(char, "")
    )
    if match is None:
        return None
    name = match.group(2).lower()
    name = {"lamda": "lambda"}.get(name, name)  # Unicode spells it LAMDA
    return name, match.group(1) == "CAPITAL"


def _greek_latex(name: str) -> str | None:
    greek = _greek_name(name)
    if greek is None:
        return None
    letter, capital = greek
    if capital:
        if letter in _LATEX_CAPITALS:
            return "\\" + letter.capitalize()
        if letter in _LATIN_CAPITALS:  # upright, like \Gamma
            return rf"\mathrm{{{_LATIN_CAPITALS[letter]}}}"
        return None
    return "o" if letter == "omicron" else "\\" + letter


def _symbol_names(
    exprs: Iterable[Basic], user: Mapping[Symbol, str] | None
) -> dict[Symbol, str]:
    """LaTeX names of the free symbols of ``exprs``.

    θ and φ become ``\\theta`` and ``\\varphi`` and other one-letter Greek names their
    LaTeX command, whatever the assumptions of the symbol (the library's symbols are
    real, a user's ``Symbol("θ")`` is a different symbol for sympy but must print the
    same). A user mapping overrides them and applies to every symbol with the same name.
    """
    symbols: set[Symbol] = set()
    for expr in exprs:
        symbols |= {s for s in expr.free_symbols if isinstance(s, Symbol)}
    symbols |= {th, phi}
    by_name = {key.name: value for key, value in (user or {}).items()}
    names: dict[Symbol, str] = {}
    for symbol in symbols:
        if symbol.name in by_name:
            names[symbol] = by_name[symbol.name]
        elif symbol.name in _DEFAULT_LATEX_NAMES:
            names[symbol] = _DEFAULT_LATEX_NAMES[symbol.name]
        elif (command := _greek_latex(symbol.name)) is not None:
            names[symbol] = command
    return names


def _latex_expr(
    expr: Expr, names: Mapping[Symbol, str], factor_constant: bool, settings: Mapping
) -> str:
    def plain(e: Expr) -> str:
        return sympy_latex(e, symbol_names=names, **settings)

    if factor_constant and isinstance(expr, Mul) and expr.free_symbols:
        constant, dependent = expr.as_independent(*expr.free_symbols, as_Add=False)
        if constant != 1 and dependent != 1:
            sign = ""
            if constant.could_extract_minus_sign():
                sign, constant = "- ", -constant
            parts = []
            if constant != 1:
                text = plain(constant)
                parts.append(rf"\left({text}\right)" if isinstance(constant, Add) else text)
            text = plain(dependent)
            parts.append(rf"\left({text}\right)" if isinstance(dependent, Add) else text)
            return sign + " ".join(parts)
    return plain(expr)


def _wrap_mode(body: str, mode: str) -> str:
    if mode == "plain":
        return body
    if mode == "inline":
        return f"${body}$"
    if mode == "equation":
        return f"\\begin{{equation}}\n{body}\n\\end{{equation}}"
    raise ValueError(f"mode must be 'plain', 'inline' or 'equation', got {mode!r}")


def to_latex(
    expr: Expr,
    /,
    *,
    symbol_names: Mapping[Symbol, str] | None = None,
    label: str | None = None,
    mode: LatexMode = "plain",
    factor_constant: bool = False,
    **settings: Any,
) -> str:
    r"""LaTeX of a sympy expression, ready for pdflatex.

    Unlike :func:`sympy.latex`, the symbols θ and φ of the library (and any symbol named
    ``"θ"`` or ``"φ"``) are written ``\theta`` and ``\varphi`` instead of raw Unicode,
    which pdflatex rejects; other one-letter Greek names get their LaTeX command too.

    Args:
        expr: The expression.
        symbol_names: LaTeX names of symbols, merged over the defaults
            ``{th: r"\theta", phi: r"\varphi"}``. A key applies to every symbol with its
            name, whatever its assumptions.
        label: Left-hand side, written as ``label = expr`` (raw LaTeX, e.g.
            ``r"P_{3}^{1}(x)"``).
        mode: ``"plain"`` (the bare formula), ``"inline"`` (``$...$``) or ``"equation"``
            (an ``equation`` environment).
        factor_constant: Write the constant factor of a product first, as in
            ``\frac{\sqrt{6}}{4 \sqrt{\pi}} e^{i \varphi} \sin{\left(\theta \right)}``
            (instead of one large fraction).
        **settings: Other keyword arguments of :func:`sympy.latex`.

    Returns:
        The LaTeX string.

    Examples:
        >>> from polyharmonics import legendre, spherical_harmonic
        >>> from polyharmonics.export import to_latex
        >>> to_latex(legendre(2), label="P_{2}(x)")
        'P_{2}(x) = \\frac{3 x^{2}}{2} - \\frac{1}{2}'
        >>> print(to_latex(spherical_harmonic(1, 1), mode="inline"))
        $\frac{\sqrt{6} e^{i \varphi} \sin{\left(\theta \right)}}{4 \sqrt{\pi}}$
        >>> print(to_latex(spherical_harmonic(1, 1), factor_constant=True))
        \frac{\sqrt{6}}{4 \sqrt{\pi}} e^{i \varphi} \sin{\left(\theta \right)}
    """
    expr = sympify(expr)
    factor_constant = as_bool(factor_constant, "factor_constant")
    names = _symbol_names([expr], symbol_names)
    body = _latex_expr(expr, names, factor_constant, settings)
    if label is not None:
        body = f"{label} = {body}"
    return _wrap_mode(body, mode)


def _arg_latex(names: Mapping[Symbol, str], symbol: Symbol, default: str) -> str:
    return names.get(symbol, default)


def _cos_latex(names: Mapping[Symbol, str]) -> str:
    r"""``\cos\theta``, or ``\cos t`` when θ is renamed to a plain letter."""
    name = _arg_latex(names, th, r"\theta")
    return r"\cos" + (" " if name[:1].isalnum() else "") + name


def _check_degree_order(
    n: SupportsIndex, m: SupportsIndex | None = None
) -> tuple[int, int]:
    from ._validation import as_degree, as_int

    degree = as_degree(n)
    order = 0 if m is None else as_int(m, "m")
    return degree, order


_NORM_TEXT: dict[str, str] = {
    "unnormalized": "unnormalized",
    "orthonormal": "orthonormal",
    "4pi": r"$4\pi$-normalized",
    "schmidt": "Schmidt semi-normalized",
}


def _note(normalization: str, csphase: bool, real: bool = False) -> str:
    phase = "with" if csphase else "without"
    kind = "real, " if real else ""
    text = f"{kind}{_NORM_TEXT[normalization]}, {phase} Condon--Shortley phase"
    return rf"\qquad\text{{({text})}}"


def latex_legendre(
    n: SupportsIndex,
    /,
    *,
    polar: bool = False,
    mode: LatexMode = "plain",
    symbol_names: Mapping[Symbol, str] | None = None,
    **settings: Any,
) -> str:
    r"""Labeled LaTeX formula of the Legendre polynomial ``P_n``.

    Args:
        n: Degree.
        polar: Write it in terms of θ (``P_n(\cos\theta)``) instead of x.
        mode: As in :func:`to_latex`.
        symbol_names: As in :func:`to_latex`.
        **settings: Other keyword arguments of :func:`sympy.latex`.

    Examples:
        >>> from polyharmonics.export import latex_legendre
        >>> print(latex_legendre(3))
        P_{3}(x) = \frac{5 x^{3}}{2} - \frac{3 x}{2}
        >>> print(latex_legendre(1, polar=True))
        P_{1}(\cos\theta) = \cos{\left(\theta \right)}
    """
    from .legendre_polynomials import legendre

    degree, _ = _check_degree_order(n)
    expr = legendre(degree, polar=polar)
    names = _symbol_names([expr], symbol_names)
    arg = _cos_latex(names) if polar else _arg_latex(names, x, "x")
    label = f"P_{{{degree}}}({arg})"
    return _wrap_mode(f"{label} = {_latex_expr(expr, names, True, settings)}", mode)


def latex_associated_legendre(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm = "unnormalized",
    note: bool = True,
    symbol: str | None = None,
    mode: LatexMode = "plain",
    symbol_names: Mapping[Symbol, str] | None = None,
    **settings: Any,
) -> str:
    r"""Labeled LaTeX formula of the associated Legendre function ``P_n^m``.

    The function is :func:`~polyharmonics.associated_legendre` with the same options.

    Args:
        n: Degree.
        m: Order (negative orders allowed).
        polar: Write it in terms of θ (``P_n^m(\cos\theta)``) instead of x.
        csphase: Include the Condon-Shortley phase ``(-1)^m``.
        normalization: One of :data:`~polyharmonics.conventions.Norm`.
        note: Append the conventions, e.g.
            ``\qquad\text{(unnormalized, without Condon--Shortley phase)}``.
        symbol: Name of the function in the label. Defaults to ``P`` for the
            unnormalized functions and ``\bar{P}`` for the normalized ones (the note
            says which normalization).
        mode: As in :func:`to_latex`.
        symbol_names: As in :func:`to_latex`.
        **settings: Other keyword arguments of :func:`sympy.latex`.

    Examples:
        >>> from polyharmonics.export import latex_associated_legendre
        >>> print(latex_associated_legendre(2, 1, note=False))
        P_{2}^{1}(x) = 3 x \sqrt{1 - x^{2}}
        >>> print(latex_associated_legendre(2, -1))  # doctest: +NORMALIZE_WHITESPACE
        P_{2}^{-1}(x) = - \frac{1}{2} x \sqrt{1 - x^{2}}
        \qquad\text{(unnormalized, without Condon--Shortley phase)}
    """
    from .associated_legendre_functions import associated_legendre

    degree, order = _check_degree_order(n, m)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    expr = associated_legendre(
        degree, order, polar=polar, csphase=csphase, normalization=normalization
    )
    names = _symbol_names([expr], symbol_names)
    arg = _cos_latex(names) if polar else _arg_latex(names, x, "x")
    if symbol is None:
        symbol = "P" if normalization == "unnormalized" else r"\bar{P}"
    label = f"{symbol}_{{{degree}}}^{{{order}}}({arg})"
    body = f"{label} = {_latex_expr(expr, names, True, settings)}"
    if note:
        body += " " + _note(normalization, csphase)
    return _wrap_mode(body, mode)


def latex_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    note: bool = True,
    symbol: str | None = None,
    mode: LatexMode = "plain",
    symbol_names: Mapping[Symbol, str] | None = None,
    **settings: Any,
) -> str:
    r"""Labeled LaTeX formula of the spherical harmonic ``Y_n^m(θ, φ)``.

    The function is :func:`~polyharmonics.spherical_harmonic` with the same options;
    with ``real=True`` it is the real harmonic ``S_n^m``.

    Args:
        n: Degree.
        m: Order.
        real: The real (tesseral) harmonic instead of the complex one.
        csphase: Include the Condon-Shortley phase ``(-1)^m``.
        normalization: One of :data:`~polyharmonics.conventions.Norm`.
        note: Append the conventions, e.g.
            ``\qquad\text{(orthonormal, without Condon--Shortley phase)}``.
        symbol: Name of the function in the label (``Y``, or ``S`` for real ones).
        mode: As in :func:`to_latex`.
        symbol_names: As in :func:`to_latex`.
        **settings: Other keyword arguments of :func:`sympy.latex`.

    Examples:
        >>> from polyharmonics.export import latex_spherical_harmonic
        >>> print(latex_spherical_harmonic(1, 1, note=False))
        Y_{1}^{1}(\theta, \varphi) = \frac{\sqrt{6}}{4 \sqrt{\pi}} e^{i \varphi}
        \sin{\left(\theta \right)}
        >>> print(latex_spherical_harmonic(0, 0))  # doctest: +NORMALIZE_WHITESPACE
        Y_{0}^{0}(\theta, \varphi) = \frac{1}{2 \sqrt{\pi}}
        \qquad\text{(orthonormal, without Condon--Shortley phase)}
    """
    from .spherical_harmonics import spherical_harmonic

    degree, order = _check_degree_order(n, m)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    expr = spherical_harmonic(
        degree, order, real=bool(real), csphase=csphase, normalization=normalization
    )
    names = _symbol_names([expr], symbol_names)
    theta_name = _arg_latex(names, th, r"\theta")
    args = theta_name + ", " + _arg_latex(names, phi, r"\varphi")
    if symbol is None:
        symbol = "S" if real else "Y"
    label = f"{symbol}_{{{degree}}}^{{{order}}}({args})"
    body = f"{label} = {_latex_expr(expr, names, True, settings)}"
    if note:
        body += " " + _note(normalization, csphase, bool(real))
    return _wrap_mode(body, mode)


# --- line breaking ------------------------------------------------------------------------

_LEFT_RIGHT = re.compile(r"\\(left|right)(?![A-Za-z])")


def _scan_levels(text: str) -> list[int]:
    """Nesting level (braces plus ``\\left``/``\\right`` pairs) before each character."""
    levels = []
    level = 0
    i = 0
    while i < len(text):
        levels.append(level)
        char = text[i]
        if char == "\\":
            match = _LEFT_RIGHT.match(text, i)
            if match is not None:
                level += 1 if match.group(1) == "left" else -1
                # \left and \right occupy this level; the delimiter follows
                levels.extend([levels[-1]] * (match.end() - i - 1))
                i = match.end()
                continue
            # skip escaped characters such as \{ and \} (not structural)
            if i + 1 < len(text) and not text[i + 1].isalpha():
                levels.append(level)
                i += 2
                continue
        elif char == "{":
            level += 1
        elif char == "}":
            level -= 1
        i += 1
    return levels


def _open_long_groups(text: str, width: int) -> str:
    r"""Turn top-level ``\left ... \right`` groups longer than ``width`` into
    ``\Bigl ... \Bigr``, which may span lines (a ``\\`` inside ``\left...\right`` does
    not compile)."""
    levels = _scan_levels(text)
    pairs = []
    stack: list[int] = []
    for match in _LEFT_RIGHT.finditer(text):
        start = match.start()
        if match.group(1) == "left":
            if levels[start] == 0:
                stack.append(start)
        elif stack and levels[start] == 1 and _level_after(text, levels, match.end()) == 0:
            opening = stack.pop()
            if match.end() - opening > width:
                pairs.append((opening, start))
    for opening, closing in sorted(pairs, reverse=True):
        text = text[:closing] + r"\Bigr" + text[closing + len(r"\right") :]
        text = text[:opening] + r"\Bigl" + text[opening + len(r"\left") :]
    return text


def _level_after(text: str, levels: list[int], index: int) -> int:
    return levels[index] if index < len(levels) else 0


_TRAILING_NOTE = re.compile(r"\s*(\\qquad\\text\{[^{}]*\})$")


def _break_latex(text: str, width: int) -> list[str]:
    """Split a formula into lines at its top-level ``+``/``-`` operators.

    A trailing note (``\\qquad\\text{...}``) does not count for the width; it stays at
    the end of the last line.
    """
    note = _TRAILING_NOTE.search(text)
    if note is not None and len(text) > width:
        broken = _break_latex(text[: note.start()], width)
        broken[-1] += " " + note.group(1)
        return broken
    if len(text) <= width:
        return [text]
    text = _open_long_groups(text, width)
    levels = _scan_levels(text)
    cuts = [
        i
        for i in range(1, len(text) - 2)
        if text[i] in "+-" and text[i - 1] == " " and text[i + 1] == " " and levels[i] == 0
    ]
    pieces = [
        text[a:b].strip() for a, b in zip([0, *cuts], [*cuts, len(text)], strict=True)
    ]
    lines: list[str] = []
    for piece in pieces:
        if lines and len(lines[-1]) + len(piece) + 1 <= width:
            lines[-1] += " " + piece
        else:
            lines.append(piece)
    return lines


def _split_label(formula: str) -> tuple[str | None, str]:
    """``("P_{2}(x)", "...")`` for ``"P_{2}(x) = ..."`` (first top-level ``=``)."""
    levels = _scan_levels(formula)
    for i in range(1, len(formula) - 1):
        if formula[i] == "=" and formula[i - 1] == " " and levels[i] == 0:
            return formula[: i - 1].strip(), formula[i + 1 :].strip()
    return None, formula


def _entry_latex(
    entry: Any, symbol_names: Mapping[Symbol, str] | None, settings: Mapping
) -> tuple[str | None, str]:
    if isinstance(entry, tuple):
        if len(entry) != 2:
            raise ValueError("a tuple entry must be (label, expression)")
        label, value = entry
        if isinstance(value, str):
            return str(label), value
        expr = sympify(value)
        names = _symbol_names([expr], symbol_names)
        return str(label), _latex_expr(expr, names, True, settings)
    if isinstance(entry, str):
        return _split_label(entry)
    expr = sympify(entry)
    names = _symbol_names([expr], symbol_names)
    return None, _latex_expr(expr, names, True, settings)


def _environment(label: str | None, lines: Sequence[str], numbered: bool) -> str:
    star = "" if numbered else "*"
    if len(lines) == 1:
        body = lines[0] if label is None else f"{label} = {lines[0]}"
        return f"\\begin{{equation{star}}}\n{body}\n\\end{{equation{star}}}"
    first = f"& {lines[0]}" if label is None else f"{label} &= {lines[0]}"
    rows = [first] + [rf"&\quad {line}" for line in lines[1:]]
    tag = r" \notag" if numbered else ""
    joined = f"{tag} \\\\\n".join(rows)
    return f"\\begin{{align{star}}}\n{joined}\n\\end{{align{star}}}"


def latex_document(
    entries: Iterable[LatexEntry],
    /,
    *,
    title: str | None = None,
    preamble: str = DEFAULT_PREAMBLE,
    document_class: str = r"\documentclass[11pt]{article}",
    numbered: bool = True,
    line_width: int = 100,
    symbol_names: Mapping[Symbol, str] | None = None,
    **settings: Any,
) -> str:
    r"""A complete LaTeX document with one displayed formula per entry.

    Short formulas go in an ``equation`` environment. Longer ones (more than
    ``line_width`` characters of LaTeX) are broken at their top-level ``+`` and ``-``
    into an ``align`` environment, numbered once on its last line; a long parenthesized
    factor is opened (``\Bigl( ... \Bigr)``) so that its terms can be broken too.
    ``\allowdisplaybreaks`` in the default preamble lets long formulas continue on the
    next page.

    Args:
        entries: Each one is a sympy expression, a LaTeX formula (a string such as the
            ones of :func:`latex_spherical_harmonic`; a top-level ``=`` separates the
            label), or a pair ``(label, expression or LaTeX)``. Prefer expressions, or
            strings from the ``latex_*`` helpers or ``to_latex(..., factor_constant=True)``:
            a formula written as one large ``\frac{...}{...}`` (the default of
            :func:`to_latex` for a product) has no top-level term to break at, so it
            stays on one long line.
        title: Title of the document (raw LaTeX).
        preamble: Lines after ``\documentclass``. The default, :data:`DEFAULT_PREAMBLE`,
            loads amsmath, amssymb and geometry; append to it to add packages.
        document_class: The ``\documentclass`` line.
        numbered: Number the equations.
        line_width: Maximum length, in characters of LaTeX source, of a line of a
            formula.
        symbol_names: As in :func:`to_latex`.
        **settings: Other keyword arguments of :func:`sympy.latex`.

    Returns:
        The source of the document.

    Examples:
        >>> from polyharmonics import legendre
        >>> from polyharmonics.export import latex_document, latex_legendre
        >>> doc = latex_document([latex_legendre(2), ("f(x)", legendre(1))], title="Demo")
        >>> print(doc[doc.index(r"\begin{document}") :])  # doctest: +NORMALIZE_WHITESPACE
        \begin{document}
        \title{Demo}
        \date{}
        \maketitle
        \begin{equation}
        P_{2}(x) = \frac{3 x^{2}}{2} - \frac{1}{2}
        \end{equation}
        \begin{equation}
        f(x) = x
        \end{equation}
        \end{document}
    """
    if line_width < 1:
        raise ValueError(f"line_width must be positive, got {line_width!r}")
    blocks = []
    for entry in entries:
        label, formula = _entry_latex(entry, symbol_names, settings)
        if len(formula) > 20000:
            warnings.warn(
                f"a formula of {len(formula)} characters may exceed the limits of TeX; "
                "consider evaluating it numerically instead",
                UserWarning,
                stacklevel=2,
            )
        blocks.append(_environment(label, _break_latex(formula, line_width), numbered))
    parts = [document_class, preamble.strip(), r"\begin{document}"]
    if title is not None:
        parts += [rf"\title{{{title}}}", r"\date{}", r"\maketitle"]
    parts += blocks
    parts.append(r"\end{document}")
    return "\n".join(p for p in parts if p) + "\n"


def write_latex_document(
    path: str | PathLike[str],
    entries: Iterable[LatexEntry],
    /,
    **options: Any,
) -> Path:
    """Write :func:`latex_document` ``(entries, **options)`` to ``path`` (UTF-8).

    Returns:
        The path written.
    """
    target = Path(path)
    target.write_text(latex_document(entries, **options), encoding="utf-8", newline="\n")
    return target


# ---------------------------------------------------------------------------------------
# MathML
# ---------------------------------------------------------------------------------------

_ENTITY = re.compile(r"&(#[0-9]+|#x[0-9A-Fa-f]+|[A-Za-z][A-Za-z0-9]*);")
_MATHML_NS = "http://www.w3.org/1998/Math/MathML"


def _entity_chars(match: re.Match[str]) -> str:
    """The characters of an entity reference (sympy writes some, e.g. ``&pi;``)."""
    name = match.group(1)
    if name.startswith("#x"):
        return chr(int(name[2:], 16))
    if name.startswith("#"):
        return chr(int(name[1:]))
    chars = html.entities.html5.get(name + ";")
    if chars is None:  # not an entity: keep the text (its & is escaped below)
        return match.group(0)
    return chars


def _xml_text(text: str) -> str:
    """Escaped, ASCII-only XML of a text node of sympy's MathML.

    sympy writes its text nodes raw: entity references such as ``&InvisibleTimes;``
    on purpose, but also ``<`` (relationals) and symbol names unescaped.
    """
    plain = _ENTITY.sub(_entity_chars, text)
    escaped = plain.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return "".join(c if c.isascii() else f"&#x{ord(c):X};" for c in escaped)


def _xml_node(node: Any) -> str:
    """Serialize a node of sympy's MathML DOM (without its ``mml:`` prefixes)."""
    if node.nodeType == node.TEXT_NODE:
        return _xml_text(node.data)
    tag = node.tagName.removeprefix("mml:")
    attributes = "".join(
        f' {key}="{_xml_text(value).replace(chr(34), "&quot;")}"'
        for key, value in node.attributes.items()
    )
    children = "".join(_xml_node(child) for child in node.childNodes)
    return f"<{tag}{attributes}>{children}</{tag}>"


def to_mathml(
    expr: Expr,
    /,
    *,
    presentation: bool = True,
    display: Literal["inline", "block"] = "inline",
) -> str:
    """MathML of a sympy expression, as a ``<math>`` element.

    The named HTML entities that sympy emits (``&InvisibleTimes;``, ``&pi;``, ...) are
    replaced by numeric character references (and so is any non-ASCII character), the
    text sympy leaves unescaped (``<`` of a relational, ``&`` in a symbol name) is
    escaped, and the ``mml:`` prefixes of content MathML are dropped, so the result is
    ASCII, well-formed XML that parses with :mod:`xml.etree.ElementTree` and can be
    embedded in HTML5 or XHTML.

    Args:
        expr: The expression.
        presentation: Presentation MathML (for display); False gives content MathML.
        display: The ``display`` attribute of the ``<math>`` element.

    Examples:
        >>> from polyharmonics import legendre
        >>> from polyharmonics.export import to_mathml
        >>> print(to_mathml(legendre(1)))
        <math xmlns="http://www.w3.org/1998/Math/MathML" display="inline"><mi>x</mi></math>
    """
    # Only parses the XML built below, never untrusted input.
    from xml.etree import ElementTree  # nosec B405

    from sympy.printing.mathml import MathMLContentPrinter, MathMLPresentationPrinter

    if display not in ("inline", "block"):
        raise ValueError(f"display must be 'inline' or 'block', got {display!r}")
    presentation = as_bool(presentation, "presentation")
    printer = MathMLPresentationPrinter() if presentation else MathMLContentPrinter()
    body = _xml_node(printer._print(sympify(expr)))
    text = f'<math xmlns="{_MATHML_NS}" display="{display}">{body}</math>'
    try:  # safety net: the escaping above should always give well-formed XML
        ElementTree.fromstring(text)  # nosec B314
    except ElementTree.ParseError as error:  # pragma: no cover
        raise ValueError(
            f"sympy produced MathML that is not well formed: {error}"
        ) from None
    return text


# ---------------------------------------------------------------------------------------
# Numeric functions
# ---------------------------------------------------------------------------------------


def _scalar_expr(value: Any, what: str) -> Expr:
    """``sympify(value)``, which must be one scalar expression."""
    expr = sympify(value)
    if not isinstance(expr, Expr) or getattr(expr, "is_Matrix", False):
        raise TypeError(
            f"{what} needs a scalar sympy expression, got {type(expr).__name__} {expr}; "
            "pass each component separately (e.g. d[0] and d[1] of the tuple d of "
            "diff_n=1)"
        )
    return expr


def _default_args(exprs: Iterable[Basic]) -> tuple[Symbol, ...]:
    """``(x,)``, ``(θ, φ)`` or ``(θ,)`` followed by any other symbol (sorted by name)."""
    free: set[Symbol] = set()
    for expr in exprs:
        free |= {s for s in expr.free_symbols if isinstance(s, Symbol)}
    if x in free and (th in free or phi in free):
        raise ValueError("the expression mixes x with θ or φ: pass args=... explicitly")
    if x in free:
        library: list[Symbol] = [x]
    elif phi in free:
        library = [th, phi]
    elif th in free:
        library = [th]
    else:
        library = []
    others = sorted(free - {x, th, phi}, key=lambda s: s.name)
    return (*library, *others)


def _resolve_args(
    exprs: Sequence[Basic], args: Iterable[Symbol] | None
) -> tuple[Symbol, ...]:
    if args is None:
        return _default_args(exprs)
    resolved = tuple(args)
    for arg in resolved:
        if not isinstance(arg, Symbol):
            raise TypeError(f"args must be sympy Symbols, got {arg!r}")
    if len(set(resolved)) != len(resolved):
        raise ValueError(f"repeated symbols in args: {resolved}")
    free: set[Basic] = set()
    for expr in exprs:
        free |= expr.free_symbols
    missing = free - set(resolved)
    if missing:
        names = ", ".join(sorted(str(s) for s in missing))
        raise ValueError(f"the expression depends on symbols not in args: {names}")
    return resolved


def _degree(expr: Basic) -> float:
    """Estimated polynomial degree in ``x``, ``cos θ`` and ``sin θ`` (any symbol counts
    as degree 1 except θ and φ, which only appear inside trigonometric functions)."""
    if isinstance(expr, Symbol):
        return 0 if expr in (th, phi) else 1
    if isinstance(expr, (cos, sin)):
        return 1
    if isinstance(expr, Pow):
        exponent = expr.exp
        if exponent.is_Number:
            return _degree(expr.base) * abs(float(exponent))
        return _degree(expr.base)
    if isinstance(expr, Mul):
        return sum(_degree(a) for a in expr.args)
    if isinstance(expr, Add):
        return max(_degree(a) for a in expr.args)
    if isinstance(expr, exp):
        return 0
    if expr.args:
        return max(_degree(a) for a in expr.args)
    return 0


def _warn_degree(exprs: Iterable[Basic], what: str) -> None:
    degree = max((_degree(e) for e in exprs), default=0)
    if degree > _MAX_ACCURATE_DEGREE:
        warnings.warn(
            f"{what} of an expanded expression of degree ~{degree:g}: floating point "
            "evaluation loses accuracy by cancellation above degree "
            f"{_MAX_ACCURATE_DEGREE} (relative error ~1e-5 at n = 33); use the numeric "
            "backend of the library functions (at=...) instead",
            PrecisionWarning,
            stacklevel=3,
        )


class _ExpressionFunction:
    """Vectorized numpy function of a sympy expression (see :func:`to_function`)."""

    def __init__(self, expr: Expr, args: tuple[Symbol, ...]) -> None:
        self.expr = expr
        self.args = args
        self._function = _compiled(expr, args)
        self._complex = bool(expr.has(I))

    def __repr__(self) -> str:
        names = ", ".join(a.name for a in self.args)
        return f"<function ({names}) -> {self.expr}>"

    def __call__(self, *values: Any) -> Any:
        if self.args and len(values) != len(self.args):
            names = ", ".join(a.name for a in self.args)
            raise TypeError(
                f"expected {len(self.args)} arguments ({names}), got {len(values)}"
            )
        scalar = all(np.ndim(v) == 0 for v in values)
        arrays = [
            np.asarray(v) if np.iscomplexobj(v) else np.asarray(v, dtype=float)
            for v in values
        ]
        shape = np.broadcast_shapes(*(a.shape for a in arrays)) if arrays else ()
        inputs = arrays if self.args else []
        with np.errstate(divide="ignore", invalid="ignore"):
            result = np.asarray(self._function(*inputs))
        is_complex = self._complex or np.iscomplexobj(result)
        dtype = np.complex128 if is_complex else np.float64
        result = np.broadcast_to(result.astype(dtype), shape).copy()
        if scalar:
            return complex(result) if is_complex else float(result)
        return result


def to_function(
    expr: Expr,
    /,
    *,
    args: Iterable[Symbol] | None = None,
    modules: str | Sequence[Any] = "numpy",
) -> Callable[..., Any]:
    r"""Compile a sympy expression into a vectorized numeric function.

    With ``modules="numpy"`` (the default) the function is compiled once (and cached)
    with :func:`sympy.lambdify`. It takes one value per argument (scalars or arrays,
    broadcast together) and returns a ``float``/``complex`` for scalar inputs or a float
    or complex ndarray with the broadcast shape of the inputs. A constant expression
    (such as ``Y_0^0``) gives an array of that shape filled with the constant.

    Expressions above degree 25 issue a :class:`~polyharmonics.warnings.PrecisionWarning`:
    the expanded forms lose accuracy by cancellation (see the module docstring).

    Args:
        expr: The expression.
        args: The symbols, in the order of the arguments of the function. By default
            ``(x,)`` if it depends on x, ``(th, phi)`` if it depends on φ and ``(th,)``
            if it depends only on θ, followed by any other symbol sorted by name; a
            constant expression takes any number of arguments (only their broadcast
            shape is used). Pass ``args=(th, phi)`` to call ``Y_n^0`` (which does not
            depend on φ) like the other harmonics.
        modules: The ``modules`` of :func:`sympy.lambdify`. Anything other than
            ``"numpy"`` returns the plain lambdified function (no broadcasting or
            conversion of the result), e.g. ``"mpmath"`` for arbitrary precision.

    Returns:
        The function. With numpy, its ``expr`` and ``args`` attributes hold the
        expression and the argument symbols.

    Examples:
        >>> import numpy as np
        >>> from polyharmonics import legendre, spherical_harmonic, th, phi
        >>> from polyharmonics.export import to_function
        >>> f = to_function(legendre(2))
        >>> f(0.5)
        -0.125
        >>> f(np.array([0.0, 1.0]))
        array([-0.5,  1. ])
        >>> y00 = to_function(spherical_harmonic(0, 0), args=(th, phi))
        >>> y00(np.zeros(3), np.zeros(3))
        array([0.28209479, 0.28209479, 0.28209479])
        >>> round(to_function(spherical_harmonic(1, 1))(np.pi / 2, 0.0).real, 12)
        0.345494149471
    """
    expr = _scalar_expr(expr, "to_function")
    resolved = _resolve_args([expr], args)
    _warn_degree([expr], "numeric evaluation")
    if isinstance(modules, str) and modules == "numpy":
        return _ExpressionFunction(expr, resolved)
    return lambdify(resolved, expr, modules=modules)


# ---------------------------------------------------------------------------------------
# Code generation
# ---------------------------------------------------------------------------------------

_RESERVED = {
    "c": {
        "auto", "break", "case", "char", "const", "continue", "default", "do", "double",
        "else", "enum", "extern", "float", "for", "goto", "if", "inline", "int", "long",
        "register", "restrict", "return", "short", "signed", "sizeof", "static",
        "struct", "switch", "typedef", "union", "unsigned", "void", "volatile", "while",
        "_Bool", "_Complex", "_Imaginary", "main", "out_re", "out_im",
        # <math.h> (the generated code includes it) and M_PI
        "acos", "asin", "atan", "atan2", "cos", "sin", "tan", "acosh", "asinh", "atanh",
        "cosh", "sinh", "tanh", "exp", "exp2", "expm1", "log", "log10", "log1p", "log2",
        "logb", "cbrt", "fabs", "hypot", "pow", "sqrt", "erf", "erfc", "lgamma",
        "tgamma", "ceil", "floor", "fmod", "round", "trunc", "fmax", "fmin", "fma",
        "copysign", "ldexp", "frexp", "modf", "nan", "M_PI", "M_E",
        "j0", "j1", "jn", "y0", "y1", "yn",  # Bessel functions of POSIX <math.h>
    },
    "fortran": {
        "res", "res_re", "res_im", "pi",
        # intrinsics the generated code may call
        "sqrt", "sin", "cos", "tan", "exp", "log", "abs", "atan", "atan2", "asin",
        "acos", "sinh", "cosh", "tanh", "cmplx", "dble", "real", "aimag", "kind",
    },
    "julia": {
        "baremodule", "begin", "break", "catch", "const", "continue", "do", "else",
        "elseif", "end", "export", "false", "finally", "for", "function", "global",
        "if", "import", "let", "local", "macro", "module", "quote", "return", "struct",
        "true", "try", "using", "while", "abstract", "mutable", "primitive", "type",
        "where", "in", "isa", "pi", "im",
        # functions the generated code may call
        "float", "complex", "sqrt", "cbrt", "sin", "cos", "tan", "exp", "log", "abs",
        "atan", "asin", "acos", "sinh", "cosh", "tanh", "real", "imag",
    },
    "rust": {
        "as", "break", "const", "continue", "crate", "else", "enum", "extern", "false",
        "fn", "for", "if", "impl", "in", "let", "loop", "match", "mod", "move", "mut",
        "pub", "ref", "return", "self", "static", "struct", "super", "trait", "true",
        "type", "unsafe", "use", "where", "while", "PI", "Self", "abstract", "async",
        "await", "become", "box", "do", "dyn", "final", "macro", "override", "priv",
        "try", "typeof", "unsized", "virtual", "yield",
    },
    # builtins: float(...) and complex(...) wrap the results; shadowing any of them
    # in a module is a trap
    "python": set(keyword.kwlist) | {"math"} | set(dir(builtins)),
}  # fmt: skip


def _ascii_name(symbol: Symbol) -> str:
    if symbol == th or symbol.name == "θ":
        return "theta"
    if symbol == phi or symbol.name == "φ":
        return "phi"
    name = symbol.name
    if name.isascii() and name.isidentifier():
        return name
    greek = _greek_name(name)
    if greek is not None:
        letter, capital = greek
        letter = "lam" if letter == "lambda" else letter
        return letter.capitalize() if capital else letter
    raise ValueError(f"cannot turn the symbol name {name!r} into an ASCII identifier")


def _check_identifier(name: str, language: str, what: str) -> None:
    if not (name.isascii() and name.isidentifier()) or name.startswith("_"):
        raise ValueError(f"{what} {name!r} is not a valid identifier")
    reserved = _RESERVED[language]
    if name in reserved or (language == "fortran" and name.lower() in reserved):
        raise ValueError(f"{what} {name!r} is reserved in {language}")


def _horner(expr: Expr, var: Symbol) -> Expr:
    """Horner form of the polynomial parts of ``expr`` in ``var`` (or in ``cos(var)``)."""
    if not expr.has(var):
        return expr
    if expr.is_polynomial(var):
        return sympy_horner(expr, wrt=var)
    if isinstance(expr, (Add, Mul)):
        return expr.func(*[_horner(a, var) for a in expr.args])
    if isinstance(expr, Pow) and not expr.exp.has(var):
        return Pow(_horner(expr.base, var), expr.exp)
    return expr


def _horner_any(expr: Expr, args: Sequence[Symbol]) -> Expr:
    if len(args) == 0:
        return expr
    var = args[0]
    if expr.has(cos(var)):  # polynomial in cos(theta): substitute, Horner, restore
        c = Symbol("_horner_c", real=True)
        return _horner(expr.subs(cos(var), c), c).subs(c, cos(var))
    return _horner(expr, var)


class _Prepared:
    """An expression made ready for printing: ASCII real symbols, parts, temporaries."""

    def __init__(
        self,
        expr: Expr,
        args: tuple[Symbol, ...],
        language: str,
        horner: bool,
        cse: bool,
        complex_output: bool | None,
        function_names: Sequence[str] = (),
    ) -> None:
        names = [_ascii_name(a) for a in args]
        for arg_name in names:
            _check_identifier(arg_name, language, "argument name")
        lowered = [n.lower() for n in names] if language == "fortran" else names
        if len(set(lowered)) != len(lowered):
            raise ValueError(f"argument names collide: {names}")
        self.arg_names = names
        symbols = [Symbol(n, real=True) for n in names]
        expr = expr.xreplace(dict(zip(args, symbols, strict=True)))
        if complex_output is None:
            complex_output = bool(expr.has(I))
        elif not complex_output and expr.has(I):
            raise ValueError(f"complex_output=False needs a real expression, got {expr}")
        if complex_output:
            real_part, imag_part = expr.as_real_imag()
            parts = [real_part, imag_part]
            self.is_complex = True
        else:
            parts = [expr]
            self.is_complex = False
        if horner:
            parts = [_horner_any(p, symbols) for p in parts]
        for part in parts:
            if part.has(sympy_re, sympy_im) or part.has(I):
                raise ValueError(f"cannot split {expr} into real and imaginary parts")
        prefix = "tmp"  # temporaries must not clash with arguments or functions
        while any(n.lower().startswith(prefix) for n in [*names, *function_names]):
            prefix = "c" + prefix
        if cse:
            temporaries, parts = sympy_cse(
                parts, symbols=numbered_symbols(prefix, real=True)
            )
        else:
            temporaries = []
        self.temporaries: list[tuple[Symbol, Expr]] = list(temporaries)
        self.parts: list[Expr] = list(parts)
        all_exprs = [e for _, e in self.temporaries] + self.parts
        self.uses_pi = any(e.has(pi) for e in all_exprs)


#: Integers from here on are written as floating-point literals in C, Fortran and Julia:
#: an integer literal must fit a (default kind) integer type, and (2n-1)!! in P_n^n
#: exceeds 2**31 from n = 11 and 2**64 from n = 18.
_BIG_INTEGER = 2**31


@functools.cache
def _printer_class(language: str) -> tuple[type, dict[str, Any]]:
    """The sympy code printer class of ``language`` (adapted to the generated
    functions) and its settings."""
    if language == "c":
        from sympy.printing.c import C99CodePrinter

        class _CPrinter(C99CodePrinter):
            def _print_Integer(self, expr: Any, **kwargs: Any) -> str:
                if abs(int(expr)) >= _BIG_INTEGER:
                    return f"{int(expr)}.0"  # a double, exactly rounded by the compiler
                return str(super()._print_Integer(expr, **kwargs))

        return _CPrinter, {}
    if language == "fortran":
        from sympy.printing.fortran import FCodePrinter

        class _FortranPrinter(FCodePrinter):
            def _print_Integer(self, expr: Any, **kwargs: Any) -> str:
                if abs(int(expr)) >= _BIG_INTEGER:
                    return f"{int(expr)}.0d0"
                return str(super()._print_Integer(expr, **kwargs))

            def _print_Pow(self, expr: Pow) -> str:
                # sympy writes sqrt(<integer>.0d0) itself: avoid a second suffix
                if expr.base.is_Integer and expr.exp == Rational(1, 2):
                    return f"sqrt({int(expr.base)}.0d0)"
                return str(super()._print_Pow(expr))

        return _FortranPrinter, {"standard": 95, "source_format": "free", "human": False}
    if language == "julia":
        from sympy.printing.julia import JuliaCodePrinter

        class _JuliaPrinter(JuliaCodePrinter):
            def _print_Integer(self, expr: Any, **kwargs: Any) -> str:
                if abs(int(expr)) >= _BIG_INTEGER:  # a BigInt would give a BigFloat
                    return f"{int(expr)}.0"
                return str(super()._print_Integer(expr, **kwargs))

        return _JuliaPrinter, {}
    if language == "rust":
        from sympy.printing.rust import RustCodePrinter

        class _RustPrinter(RustCodePrinter):
            """Rust printer for f64 code.

            Every integer is written as an f64 literal (``{integer} * f64`` does not
            compile), except the i32 exponents of ``powi``. Roots of integers keep full
            precision (``15_f64.sqrt()`` instead of a rounded decimal).
            """

            def _print_Integer(self, expr: Any, _type: bool = False, **kwargs: Any) -> str:
                return f"{int(expr)}_f64" if _type else f"{int(expr)}.0"

            # sympy < 1.13 prints zero with its own method, as the i32 literal ``0``
            def _print_Zero(self, expr: Any, **kwargs: Any) -> str:
                return self._print_Integer(expr, **kwargs)

            def _print_Pow(self, expr: Pow) -> str:
                base, exponent = expr.base, expr.exp
                if base.is_Integer and not exponent.is_integer:
                    literal = f"{int(base)}_f64"
                    if int(base) < 0:
                        literal = f"({literal})"
                    if exponent == Rational(1, 2):
                        return f"{literal}.sqrt()"
                    return f"{literal}.powf({self._print(exponent)})"
                if exponent.is_Integer and exponent != -1:
                    return f"{self._print_caller_var(base)}.powi({int(exponent)})"
                return str(super()._print_Pow(expr))

        return _RustPrinter, {}
    from sympy.printing.pycode import PythonCodePrinter

    return PythonCodePrinter, {"fully_qualified_modules": True}


def _printer(language: str) -> Any:
    """A new printer (they keep state while printing)."""
    cls, settings = _printer_class(language)
    return cls(dict(settings))


def _print_code(expr: Expr, language: str) -> str:
    return str(_printer(language).doprint(expr))


def _fortran_assign(expr: Expr, target: str) -> tuple[set[tuple[Any, str]], list[str]]:
    constants, unsupported, code = _printer("fortran").doprint(expr, assign_to=target)
    if unsupported:
        raise ValueError(f"Fortran cannot express: {unsupported}")
    return set(constants), str(code).splitlines()


_HEADER_COMMENT = "Generated by polyharmonics.export.codegen"


def _header(language: str, uses_pi: bool) -> str:
    if language == "c":
        lines = [f"/* {_HEADER_COMMENT} */", "#include <math.h>"]
        if uses_pi:
            lines += ["", "#ifndef M_PI", "#define M_PI 3.14159265358979323846", "#endif"]
        return "\n".join(lines)
    if language == "fortran":
        return f"! {_HEADER_COMMENT}"
    if language == "julia":
        return f"# {_HEADER_COMMENT}"
    if language == "rust":
        lines = [f"// {_HEADER_COMMENT}"]
        if uses_pi:
            lines.append("use std::f64::consts::PI;")
        return "\n".join(lines)
    return f"# {_HEADER_COMMENT}\nimport math"


def _function_source(name: str, prepared: _Prepared, language: str) -> str:
    args = prepared.arg_names
    temps = prepared.temporaries
    parts = prepared.parts
    complex_ = prepared.is_complex
    if language == "c":
        params = [f"double {a}" for a in args]
        body = [f"    const double {t} = {_print_code(e, 'c')};" for t, e in temps]
        if complex_:
            params += ["double *out_re", "double *out_im"]
            body += [
                f"    *out_re = {_print_code(parts[0], 'c')};",
                f"    *out_im = {_print_code(parts[1], 'c')};",
            ]
            signature = f"void {name}({', '.join(params) or 'void'})"
        else:
            body.append(f"    return {_print_code(parts[0], 'c')};")
            signature = f"double {name}({', '.join(params) or 'void'})"
        return "\n".join([signature + " {", *body, "}"])
    if language == "fortran":
        constants: set[tuple[Any, str]] = set()
        statements: list[str] = []
        for temp, value in temps:
            new, lines = _fortran_assign(value, str(temp))
            constants |= new
            statements += lines
        targets = ["res_re", "res_im"] if complex_ else ["res"]
        for target, part in zip(targets, parts, strict=True):
            new, lines = _fortran_assign(part, target)
            constants |= new
            statements += lines
        declarations = ["implicit none"]
        if args:
            declarations.append(f"real(8), intent(in) :: {', '.join(args)}")
        declarations.append(f"{'complex' if complex_ else 'real'}(8) :: res")
        for symbol, value in sorted(constants, key=lambda c: str(c[0])):
            declarations.append(f"real(8), parameter :: {symbol} = {value}")
        local = [str(t) for t, _ in temps] + (targets if complex_ else [])
        if local:
            declarations.append(f"real(8) :: {', '.join(local)}")
        if complex_:
            statements.append("res = cmplx(res_re, res_im, kind=8)")
        lines = [f"pure function {name}({', '.join(args)}) result(res)"]
        lines += ["    " + line for line in declarations + statements]
        lines.append(f"end function {name}")
        return "\n".join(lines)
    if language == "julia":
        body = [f"    {t} = {_print_code(e, 'julia')}" for t, e in temps]
        if complex_:
            real_part, imag_part = (_print_code(p, "julia") for p in parts)
            body.append(f"    return complex({real_part}, {imag_part})")
        else:
            body.append(f"    return float({_print_code(parts[0], 'julia')})")
        return "\n".join([f"function {name}({', '.join(args)})", *body, "end"])
    if language == "rust":
        rust_params = ", ".join(f"{a}: f64" for a in args)
        body = [f"    let {t}: f64 = {_print_code(e, 'rust')};" for t, e in temps]
        if complex_:
            real_part, imag_part = (_print_code(p, "rust") for p in parts)
            body.append(f"    ({real_part}, {imag_part})")
            result = "(f64, f64)"
        else:
            body.append(f"    {_print_code(parts[0], 'rust')}")
            result = "f64"
        return "\n".join([f"pub fn {name}({rust_params}) -> {result} {{", *body, "}"])
    # python
    body = [f"    {t} = {_print_code(e, 'python')}" for t, e in temps]
    if complex_:
        real_part, imag_part = (_print_code(p, "python") for p in parts)
        body.append(f"    return complex({real_part}, {imag_part})")
    else:
        body.append(f"    return float({_print_code(parts[0], 'python')})")
    return "\n".join([f"def {name}({', '.join(args)}):", *body])


def _check_language(language: object) -> str:
    if language not in ("c", "fortran", "julia", "rust", "python"):
        raise ValueError(
            "language must be 'c', 'fortran', 'julia', 'rust' or 'python', "
            f"got {language!r}"
        )
    return str(language)


def codegen_functions(
    functions: Mapping[str, Expr] | Iterable[tuple[str, Expr]],
    /,
    *,
    language: Language = "c",
    args: Iterable[Symbol] | None = None,
    horner: bool = False,
    cse: bool = True,
    complex_output: bool | None = None,
    header: bool = True,
) -> str:
    """Source code of several functions in one file (see :func:`codegen`).

    Args:
        functions: Function names and expressions, as a mapping or ``(name, expr)``
            pairs (e.g. from :func:`harmonic_functions`).
        language: As in :func:`codegen`.
        args: The argument symbols, shared by all the functions. The default is computed
            from all the expressions together, so that ``Y_n^0`` also takes ``(theta,
            phi)`` when the other functions do.
        horner: As in :func:`codegen`.
        cse: As in :func:`codegen`.
        complex_output: As in :func:`codegen`; True gives all the functions the same
            complex signature (e.g. ``Y_n^0``, which is real, like the other ``Y_n^m``).
        header: Start with the includes or imports the code needs.

    Returns:
        The source code.

    Examples:
        >>> from polyharmonics.export import codegen_functions, harmonic_functions
        >>> functions = harmonic_functions("legendre", [0, 1])
        >>> code = codegen_functions(functions, language="python")
        >>> print(code)
        # Generated by polyharmonics.export.codegen
        import math
        <BLANKLINE>
        <BLANKLINE>
        def ph_P_0(x):
            return float(1)
        <BLANKLINE>
        <BLANKLINE>
        def ph_P_1(x):
            return float(x)
    """
    lang = _check_language(language)
    horner, cse, header = (
        as_bool(horner, "horner"),
        as_bool(cse, "cse"),
        as_bool(header, "header"),
    )
    if complex_output is not None:
        complex_output = as_bool(complex_output, "complex_output")
    items = list(functions.items()) if isinstance(functions, Mapping) else list(functions)
    names = [str(name) for name, _ in items]
    exprs = [_scalar_expr(expr, "codegen") for _, expr in items]
    if len(set(n.lower() if lang == "fortran" else n for n in names)) != len(names):
        raise ValueError(f"repeated function names: {names}")
    for name in names:
        _check_identifier(name, lang, "function name")
    resolved = _resolve_args(exprs, args)
    if any(_ascii_name(a) in names for a in resolved):
        raise ValueError("a function name equals an argument name")
    _warn_degree(exprs, "code generation")
    prepared = [
        _Prepared(e, resolved, lang, horner, cse, complex_output, names) for e in exprs
    ]
    sources = [_function_source(n, p, lang) for n, p in zip(names, prepared, strict=True)]
    blocks = []
    if header:
        uses_pi = any(p.uses_pi for p in prepared)
        blocks.append(_header(lang, uses_pi))
    blocks += sources
    separator = "\n\n\n" if lang == "python" else "\n\n"
    return separator.join(blocks) + "\n"


def codegen(
    expr: Expr,
    /,
    *,
    language: Language = "c",
    name: str = "f",
    args: Iterable[Symbol] | None = None,
    horner: bool = False,
    cse: bool = True,
    complex_output: bool | None = None,
    header: bool = True,
) -> str:
    """Source code of a function that evaluates an expression.

    The arguments are doubles named after the symbols, in ASCII (``x``, ``theta``,
    ``phi``). Common subexpressions become local constants (``tmp0``, ``tmp1``, ...).
    A complex expression (one containing ``I``, such as a complex spherical harmonic)
    is split into its real and imaginary parts, and the function returns:

    ==========  ======================================  =================================
    language    real expression                         complex expression
    ==========  ======================================  =================================
    c           ``double f(double x)``                  ``void f(double theta, double
                                                        phi, double *out_re, double
                                                        *out_im)``
    fortran     ``real(8)`` pure function               ``complex(8)`` pure function
    julia       ``Float64``                             ``ComplexF64``
    rust        ``f64``                                 ``(f64, f64)`` (real, imaginary)
    python      ``float`` (``math`` module)             ``complex``
    ==========  ======================================  =================================

    Expressions above degree 25 issue a :class:`~polyharmonics.warnings.PrecisionWarning`:
    the expanded forms lose accuracy by cancellation (see the module docstring).

    Args:
        expr: The expression.
        language: ``"c"`` (C99), ``"fortran"`` (Fortran 95, free form), ``"julia"``,
            ``"rust"`` or ``"python"``.
        name: Name of the function.
        args: The argument symbols, in order; the default is that of
            :func:`to_function`. A constant expression (``P_0``, ``Y_0^0``) then gives a
            function without arguments and ``Y_n^0`` one of ``theta`` only: pass
            ``args=(x,)``, ``(th,)`` or ``(th, phi)`` to give them the signature of the
            other functions of their kind.
        horner: Write the polynomial parts in Horner form (in x, or in ``cos θ`` for
            the polar expressions), which takes fewer operations.
        cse: Factor out common subexpressions.
        complex_output: Return a complex value (as in the table) even for a real
            expression (True), or a real value, which requires a real expression
            (False). By default (None) the result is complex if the expression contains
            ``I``.
        header: Start with the includes or imports the code needs (``math.h`` and
            ``M_PI`` in C, ``PI`` in Rust, ``math`` in Python).

    Returns:
        The source code.

    Examples:
        >>> from polyharmonics import legendre
        >>> from polyharmonics.export import codegen
        >>> print(codegen(legendre(2), name="p2"))
        /* Generated by polyharmonics.export.codegen */
        #include <math.h>
        <BLANKLINE>
        double p2(double x) {
            return (3.0/2.0)*pow(x, 2) - 1.0/2.0;
        }
        >>> print(codegen(legendre(3), language="python", horner=True, header=False))
        def f(x):
            return float(x*((5/2)*x**2 - 3/2))
    """
    return codegen_functions(
        [(name, expr)],
        language=language,
        args=args,
        horner=horner,
        cse=cse,
        complex_output=complex_output,
        header=header,
    )


def _index_name(value: int) -> str:
    return f"m{-value}" if value < 0 else str(value)


def harmonic_functions(
    kind: HarmonicKind,
    indices: Iterable[SupportsIndex | tuple[SupportsIndex, SupportsIndex]],
    /,
    *,
    prefix: str = "ph_",
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm | None = None,
) -> dict[str, Expr]:
    """Named expressions of several functions of the library, for
    :func:`codegen_functions`.

    The names are ``{prefix}P_{n}`` (Legendre), ``{prefix}P_{n}_{m}`` (associated
    Legendre), ``{prefix}Y_{n}_{m}`` (spherical harmonics) and ``{prefix}S_{n}_{m}``
    (real spherical harmonics), with a negative order written ``m1``, ``m2``, ...
    (``ph_Y_2_m1`` is ``Y_2^{-1}``).

    Args:
        kind: ``"legendre"``, ``"associated_legendre"``, ``"spherical_harmonic"`` or
            ``"real_spherical_harmonic"``.
        indices: Degrees ``n`` for Legendre, pairs ``(n, m)`` for the others.
        prefix: Prefix of the names.
        polar: For the Legendre functions, use θ instead of x.
        csphase: Include the Condon-Shortley phase (not for Legendre).
        normalization: The normalization (not for Legendre); the default is that of the
            library function (unnormalized ``P_n^m``, orthonormal ``Y_n^m``).

    Returns:
        A dict from function name to expression.

    Examples:
        >>> from polyharmonics.export import harmonic_functions
        >>> list(harmonic_functions("spherical_harmonic", [(1, -1), (1, 0), (1, 1)]))
        ['ph_Y_1_m1', 'ph_Y_1_0', 'ph_Y_1_1']
    """
    from ._validation import as_degree, as_int

    result: dict[str, Expr] = {}
    polar = as_bool(polar, "polar")
    if kind == "legendre":
        from .legendre_polynomials import legendre

        if csphase or normalization is not None:
            raise ValueError("csphase and normalization do not apply to 'legendre'")
        for n in indices:
            degree = as_degree(n)
            result[f"{prefix}P_{degree}"] = legendre(degree, polar=polar)
        return result
    if kind not in ("associated_legendre", "spherical_harmonic", "real_spherical_harmonic"):
        raise ValueError(f"unknown kind {kind!r}")
    options: dict[str, Any] = {"csphase": check_csphase(csphase)}
    if normalization is not None:
        options["normalization"] = check_normalization(normalization)
    for pair in indices:
        if not isinstance(pair, tuple) or len(pair) != 2:
            raise ValueError(f"{kind} needs (n, m) pairs, got {pair!r}")
        degree, order = as_degree(pair[0]), as_int(pair[1], "m")
        suffix = f"{degree}_{_index_name(order)}"
        if kind == "associated_legendre":
            from .associated_legendre_functions import associated_legendre

            result[f"{prefix}P_{suffix}"] = associated_legendre(
                degree, order, polar=polar, **options
            )
        else:
            from .spherical_harmonics import spherical_harmonic

            real = kind == "real_spherical_harmonic"
            letter = "S" if real else "Y"
            result[f"{prefix}{letter}_{suffix}"] = spherical_harmonic(
                degree, order, real=real, **options
            )
    return result
