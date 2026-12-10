"""Object-oriented interface: Legendre functions and spherical harmonics as objects.

The functional API (:func:`~polyharmonics.legendre`,
:func:`~polyharmonics.associated_legendre`, :func:`~polyharmonics.spherical_harmonic`)
remains the main one. The classes here are thin, immutable wrappers around it that keep
the degree, the order and the conventions together, which is convenient in notebooks
(tab completion, rich display) and gives the convention metadata a natural home:

* :class:`LegendreP` -- the Legendre polynomial ``P_n``.
* :class:`AssociatedLegendreP` -- the associated Legendre function ``P_n^m`` (without
  the Condon-Shortley phase unless ``csphase=True``; unnormalized by default).
* :class:`SphericalHarmonic` -- the complex harmonic ``Y_n^m`` or, with ``real=True``,
  the real harmonic ``S_n^m`` (orthonormal by default).

Every object offers:

* ``.expr`` -- the exact sympy expression, computed on first access and cached on the
  object (``.polar`` is the expression in terms of θ);
* ``obj(...)`` -- numeric evaluation, delegated to the functional API with the same
  keyword options (``backend``, ``dps``, ``verify``, ``diff_n``, ...);
* ``.diff(k)`` -- the symbolic derivative of any order;
* ``.latex()``, ``_repr_latex_`` and ``_repr_html_`` -- LaTeX
  (:mod:`polyharmonics.export`) and Jupyter display (the HTML shows the formula as
  MathML, which browsers render without MathJax);
* ``.to_function()`` and ``.codegen(language)`` -- a lambdified numpy function and
  source code of the expression (:func:`~polyharmonics.export.to_function`,
  :func:`~polyharmonics.export.codegen`);
* ``.plot(**kw)`` -- a figure from :mod:`polyharmonics.plotting` (needs matplotlib,
  ``pip install "polyharmonics[plot]"``, or plotly);
* ``.conjugate()`` (alias ``.conj()``), ``==``, ``hash`` and an ``eval``-able
  ``repr``.

Design notes:

* The classes are frozen dataclasses (immutable and hashable; two objects are equal
  when their class, degree, order and conventions are equal, so equality is
  *structural*: ``SphericalHarmonic(1, 1)`` and ``SphericalHarmonic(1, 1, csphase=True)``
  differ even though they differ only by a sign). The degree and the order are
  positional-only, as in the functional API, so :func:`dataclasses.replace` does not
  work: use the :meth:`~SphericalHarmonic.replace` method (or :func:`copy.replace` in
  Python 3.13+).
* ``repr`` never computes the symbolic expression. The Jupyter representations do (it
  is what they show), except above degree :data:`REPR_MAX_DEGREE`, where they show
  only the name of the function and its conventions: building the expression of a high
  degree is slow and the expanded formula is unreadable anyway.
* Arithmetic. Linear combinations of spherical harmonics are
  :class:`~polyharmonics.expansion.SHCoeffs`: ``2 * Y + Z``, ``Y - Z``, ``Y / 3``,
  ``-Y`` and ``sum([...])`` return an ``SHCoeffs`` in the convention of the left
  operand (the other operand is converted with ``SHCoeffs.convert``, so harmonics of
  different conventions, complex and real, can be mixed). An ``SHCoeffs`` can be
  evaluated (``c(th, phi)``), converted, rotated, plotted and has a power spectrum. The
  coefficients are floats: for exact symbolic combinations, combine the ``.expr``
  instead. The product of two harmonics is not a single coefficient vector of the same
  degree (it needs Gaunt coefficients, see :mod:`polyharmonics.coupling`) and raises
  ``TypeError``, as does arithmetic with arrays (numpy ufuncs such as ``np.conj``
  are not supported either: use the methods). Division by zero raises
  ``ZeroDivisionError``. The Legendre classes have no
  arithmetic: :meth:`LegendreP.to_numpy` gives the polynomial as a
  :class:`numpy.polynomial.Legendre` series, which has its own.

Examples:
    >>> from polyharmonics.objects import SphericalHarmonic
    >>> Y = SphericalHarmonic(1, 1)
    >>> Y
    SphericalHarmonic(1, 1, real=False, csphase=False, normalization='orthonormal')
    >>> Y.expr
    sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
    >>> Y(0.5, 0.0)
    (0.165638718694896+0j)
    >>> c = Y + SphericalHarmonic(1, -1)
    >>> c
    SHCoeffs(L=1, real=False, csphase=False, normalization='orthonormal', dtype=float64)
    >>> round(c(0.5, 0.3).imag, 12)  # Y_1^1 + Y_1^{-1} = i sqrt(2) S_1^{-1}
    0.09789917676
"""

from __future__ import annotations

import functools
import html
import numbers
from dataclasses import dataclass, fields
from typing import TYPE_CHECKING, Any, Literal, SupportsIndex, cast, overload

import numpy as np
from sympy import Expr, diff

from ._validation import as_degree, as_int
from .conventions import Norm, check_csphase, check_normalization, check_real

if TYPE_CHECKING:
    from collections.abc import Callable

    from numpy.polynomial import Legendre
    from numpy.typing import ArrayLike, NDArray

    from ._derivatives import Wrt
    from ._validation import Backend
    from .expansion import SHCoeffs
    from .export import Language

__all__ = ["REPR_MAX_DEGREE", "LegendreP", "AssociatedLegendreP", "SphericalHarmonic"]

#: Highest degree whose formula is shown by ``_repr_latex_`` and ``_repr_html_``.
REPR_MAX_DEGREE = 20

_MATHML_NS = "http://www.w3.org/1998/Math/MathML"
_NORM_TEXT: dict[str, str] = {
    "unnormalized": "unnormalized",
    "orthonormal": "orthonormal",
    "4pi": "4π-normalized",
    "schmidt": "Schmidt semi-normalized",
}


# --- helpers ----------------------------------------------------------------------------


def _check_order(k: object) -> int:
    """Validate the order of a derivative (an integer >= 0)."""
    value = as_int(k, "k")
    if value < 0:
        raise ValueError(f"the order of the derivative must be >= 0, got {value}")
    return value


def _check_polar(polar: object) -> bool:
    if not isinstance(polar, (bool, np.bool_)):
        raise TypeError(f"polar must be a bool, got {polar!r}")
    return bool(polar)


def _index_name(value: int) -> str:
    return f"m{-value}" if value < 0 else str(value)


def _mathml_index(value: int) -> str:
    if value < 0:
        return f"<mrow><mo>-</mo><mn>{-value}</mn></mrow>"
    return f"<mn>{value}</mn>"


def _mathml_equation(label: str, expr: Expr | None) -> str:
    """A ``<math>`` element ``label = expr`` (only the label if ``expr`` is None)."""
    if expr is None:
        return f'<math xmlns="{_MATHML_NS}" display="block">{label}</math>'
    from .export import to_mathml

    formula = to_mathml(expr, display="block")
    start = formula.index(">") + 1
    body = formula[start : -len("</math>")]
    return (
        f'<math xmlns="{_MATHML_NS}" display="block">'
        f"<mrow>{label}<mo>=</mo>{body}</mrow></math>"
    )


def _conventions_text(csphase: bool, normalization: str, real: bool = False) -> str:
    phase = "with" if csphase else "without"
    kind = "real, " if real else ""
    return f"{kind}{_NORM_TEXT[normalization]}, {phase} Condon–Shortley phase"


def _html(repr_text: str, formula: str, note: str | None) -> str:
    parts = [
        '<div class="polyharmonics-object">',
        f"<div><code>{html.escape(repr_text)}</code></div>",
        formula,
    ]
    if note is not None:
        parts.append(f"<div><small>{html.escape(note)}</small></div>")
    parts.append("</div>")
    # ASCII only (numeric character references), as the MathML of to_mathml.
    return "".join(parts).encode("ascii", "xmlcharrefreplace").decode("ascii")


def _wrap_latex(body: str) -> str:
    return f"$\\displaystyle {body}$"


def _conjugate_shcoeffs(coeffs: SHCoeffs) -> SHCoeffs:
    """The coefficients of the complex conjugate of the function of ``coeffs``.

    In the real basis the coefficients are conjugated. In the complex basis, with
    orthonormal harmonics without the Condon-Shortley phase,
    ``conj(Y_n^m) = (-1)^m Y_n^{-m}``, so ``b_{n,-m} = (-1)^m conj(a_{n,m})``; other
    conventions go through that one.
    """
    from .expansion import SHCoeffs

    if coeffs.real:
        return SHCoeffs._new(
            np.conj(coeffs.array), True, coeffs.csphase, coeffs.normalization
        )
    ortho = coeffs.convert(normalization="orthonormal", csphase=False)
    a = ortho.array
    b = np.zeros(a.shape, dtype=complex)
    for n in range(ortho.L + 1):
        base = n * n + n
        ms = np.arange(-n, n + 1)
        b[base - ms] = np.where(ms % 2, -1.0, 1.0) * np.conj(a[base + ms])
    out = SHCoeffs._new(b, False, False, "orthonormal")
    return out.convert(normalization=coeffs.normalization, csphase=coeffs.csphase)


class _Base:
    """Shared behavior: validation helpers, ``replace``, LaTeX and HTML display."""

    __slots__ = ()

    # Filled by the subclasses.
    n: int

    def _symbolic(self) -> Expr:  # pragma: no cover - abstract
        raise NotImplementedError

    def _label_latex(self, polar: bool = False) -> str:  # pragma: no cover - abstract
        raise NotImplementedError

    def _label_mathml(self) -> str:  # pragma: no cover - abstract
        raise NotImplementedError

    def _note(self) -> str | None:
        return None

    def _latex_note(self) -> str | None:
        return None

    def latex(self, **kwargs: Any) -> str:  # pragma: no cover - abstract
        raise NotImplementedError

    def replace(self, **changes: Any) -> Any:
        """A copy with some fields changed (the degree and the order included).

        Examples:
            >>> from polyharmonics.objects import SphericalHarmonic
            >>> SphericalHarmonic(2, 1).replace(m=-1, real=True)
            SphericalHarmonic(2, -1, real=True, csphase=False, normalization='orthonormal')
        """
        values = {f.name: getattr(self, f.name) for f in fields(cast(Any, self))}
        unknown = set(changes) - set(values)
        if unknown:
            raise TypeError(f"unknown fields: {', '.join(sorted(unknown))}")
        values.update(changes)
        positional = [values.pop("n")]
        if "m" in values:
            positional.append(values.pop("m"))
        return type(self)(*positional, **values)

    __replace__ = replace

    def _repr_latex_(self) -> str:
        """LaTeX for Jupyter: the formula, or only the label above
        :data:`REPR_MAX_DEGREE`."""
        if self.n > REPR_MAX_DEGREE:
            body = self._label_latex()
            note = self._latex_note()
            if note is not None:
                body += " " + note
            return _wrap_latex(body)
        return _wrap_latex(self.latex())

    def _repr_html_(self) -> str:
        """HTML for Jupyter: the repr, the formula as MathML and the conventions."""
        expr = None if self.n > REPR_MAX_DEGREE else self._symbolic()
        return _html(repr(self), _mathml_equation(self._label_mathml(), expr), self._note())


# --- Legendre polynomials ---------------------------------------------------------------


@dataclass(frozen=True, init=False, repr=False)
class LegendreP(_Base):
    """The Legendre polynomial ``P_n`` as an object.

    A thin wrapper of :func:`~polyharmonics.legendre`; see :mod:`polyharmonics.objects`
    for the shared interface.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.

    Examples:
        >>> from polyharmonics.objects import LegendreP
        >>> P = LegendreP(2)
        >>> P
        LegendreP(2)
        >>> P.expr
        3*x**2/2 - 1/2
        >>> P.polar
        3*cos(θ)**2/2 - 1/2
        >>> P(0.5)
        -0.125
        >>> P.diff()
        3*x
        >>> P.latex()
        'P_{2}(x) = \\\\frac{3 x^{2}}{2} - \\\\frac{1}{2}'
        >>> float(P.to_numpy()(0.5))
        -0.125
    """

    n: int

    def __init__(self, n: SupportsIndex, /) -> None:
        object.__setattr__(self, "n", as_degree(n))

    def __repr__(self) -> str:
        return f"LegendreP({self.n})"

    @functools.cached_property
    def expr(self) -> Expr:
        """The polynomial in ``x`` (cached)."""
        from .legendre_polynomials import legendre

        return cast(Expr, legendre(self.n))

    @functools.cached_property
    def polar(self) -> Expr:
        """The polynomial in ``θ``, with ``x = cos θ`` (cached)."""
        from .legendre_polynomials import legendre

        return cast(Expr, legendre(self.n, polar=True))

    def _symbolic(self) -> Expr:
        return self.expr

    @overload
    def __call__(
        self,
        at: float,
        *,
        polar: bool = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> float: ...
    @overload
    def __call__(
        self,
        at: ArrayLike,
        *,
        polar: bool = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> float | NDArray[np.float64]: ...
    @overload
    def __call__(
        self,
        at: Any,
        *,
        polar: bool = ...,
        backend: Backend,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> Any: ...
    def __call__(
        self,
        at: Any = None,
        *,
        polar: bool = False,
        backend: Backend = "numpy",
        dps: int | None = None,
        verify: float | Literal[False] = False,
    ) -> Any:
        """``P_n(at)``: :func:`~polyharmonics.legendre` with ``at`` and the options.

        ``at`` may be passed by position or by keyword (``P(0.5)`` or ``P(at=0.5)``).
        """
        from .legendre_polynomials import legendre

        if at is None:
            raise TypeError("pass the points; use .expr for the symbolic expression")
        return cast(Any, legendre)(
            self.n, at=at, polar=polar, backend=backend, dps=dps, verify=verify
        )

    def diff(
        self,
        k: SupportsIndex = 1,
        /,
        *,
        wrt: Literal["x", "theta"] = "x",
        polar: bool = False,
    ) -> Expr:
        """The ``k``-th derivative, with respect to ``x`` (default) or ``θ``.

        The result is in terms of ``θ`` if ``polar``, otherwise of ``x`` (with
        ``sqrt(1 - x²) = sin θ`` when differentiating with respect to θ), as with
        ``diff_n`` of :func:`~polyharmonics.associated_legendre`, but of any order.
        """
        from ._derivatives import check_wrt, symbolic_derivatives

        order = _check_order(k)
        polar = _check_polar(polar)
        expr = self.polar if polar else self.expr
        return symbolic_derivatives(expr, polar, check_wrt(wrt), order)[-1]

    def conjugate(self) -> LegendreP:
        """The complex conjugate: the polynomial itself (it is real)."""
        return self

    #: Alias of :meth:`conjugate`.
    conj = conjugate

    def to_numpy(self) -> Legendre:
        """The polynomial as a :class:`numpy.polynomial.Legendre` series (basis ``n``).

        numpy's Legendre series support arithmetic, roots, integration and fitting.
        """
        from numpy.polynomial import Legendre

        return Legendre.basis(self.n)

    def latex(self, **kwargs: Any) -> str:
        """Labeled LaTeX: :func:`~polyharmonics.export.latex_legendre` (``polar``,
        ``mode``, ``symbol_names`` and sympy settings are accepted)."""
        from .export import latex_legendre

        return latex_legendre(self.n, **kwargs)

    def _label_latex(self, polar: bool = False) -> str:
        return f"P_{{{self.n}}}(x)"

    def _label_mathml(self) -> str:
        return (
            f"<msub><mi>P</mi>{_mathml_index(self.n)}</msub><mo>(</mo><mi>x</mi><mo>)</mo>"
        )

    def to_function(
        self, *, polar: bool = False, modules: Any = "numpy"
    ) -> Callable[..., Any]:
        """A numeric function of ``x`` (or ``θ`` if ``polar``) from the expression
        (:func:`~polyharmonics.export.to_function`; it loses accuracy above degree 25,
        where it warns: prefer calling the object)."""
        from .export import to_function
        from .symbols import th, x

        polar = _check_polar(polar)
        expr = self.polar if polar else self.expr
        return to_function(expr, args=(th,) if polar else (x,), modules=modules)

    def codegen(
        self,
        language: Language = "c",
        /,
        *,
        name: str | None = None,
        polar: bool = False,
        **kwargs: Any,
    ) -> str:
        """Source code of the polynomial (:func:`~polyharmonics.export.codegen`).

        The default name is ``ph_P_{n}`` and the argument is ``x`` (``theta`` if
        ``polar``), even for ``P_0``.
        """
        from .export import codegen
        from .symbols import th, x

        polar = _check_polar(polar)
        expr = self.polar if polar else self.expr
        return codegen(
            expr,
            language=language,
            name=name if name is not None else f"ph_P_{self.n}",
            args=(th,) if polar else (x,),
            **kwargs,
        )

    def plot(self, **kwargs: Any) -> Any:
        """Plot the polynomial: :func:`~polyharmonics.plotting.plot_legendre`."""
        from .plotting import plot_legendre

        return plot_legendre(self.n, **kwargs)


# --- associated Legendre functions ------------------------------------------------------


@dataclass(frozen=True, init=False, repr=False)
class AssociatedLegendreP(_Base):
    """The associated Legendre function ``P_n^m`` as an object.

    A thin wrapper of :func:`~polyharmonics.associated_legendre` (without the
    Condon-Shortley phase unless ``csphase=True``); see :mod:`polyharmonics.objects` for
    the shared interface.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer (``P_n^m = 0`` if ``|m| > n``).
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.
        normalization (Norm): Keyword-only. ``"unnormalized"`` (default),
            ``"orthonormal"``, ``"4pi"`` or ``"schmidt"``.

    Examples:
        >>> from polyharmonics.objects import AssociatedLegendreP
        >>> P = AssociatedLegendreP(2, 1)
        >>> P
        AssociatedLegendreP(2, 1, csphase=False, normalization='unnormalized')
        >>> P.expr
        3*x*sqrt(1 - x**2)
        >>> P.polar
        3*sin(θ)*cos(θ)
        >>> P(0.5)
        1.299038105676658
        >>> P(0.5, diff_n=1, wrt="x")
        (1.299038105676658, 1.7320508075688774)
        >>> P.diff(wrt="theta", polar=True)
        -3*sin(θ)**2 + 3*cos(θ)**2
    """

    n: int
    m: int
    csphase: bool
    normalization: Norm

    def __init__(
        self,
        n: SupportsIndex,
        m: SupportsIndex,
        /,
        *,
        csphase: bool = False,
        normalization: Norm = "unnormalized",
    ) -> None:
        object.__setattr__(self, "n", as_degree(n))
        object.__setattr__(self, "m", as_int(m, "m"))
        object.__setattr__(self, "csphase", check_csphase(csphase))
        object.__setattr__(self, "normalization", check_normalization(normalization))

    def __repr__(self) -> str:
        return (
            f"AssociatedLegendreP({self.n}, {self.m}, csphase={self.csphase}, "
            f"normalization={self.normalization!r})"
        )

    def _options(self) -> dict[str, Any]:
        return {"csphase": self.csphase, "normalization": self.normalization}

    @functools.cached_property
    def expr(self) -> Expr:
        """The function of ``x`` (cached)."""
        from .associated_legendre_functions import associated_legendre

        return cast(Expr, associated_legendre(self.n, self.m, **self._options()))

    @functools.cached_property
    def polar(self) -> Expr:
        """The function of ``θ``, with ``x = cos θ`` and ``sqrt(1 - x²) = sin θ``
        (cached)."""
        from .associated_legendre_functions import associated_legendre

        return cast(
            Expr, associated_legendre(self.n, self.m, polar=True, **self._options())
        )

    def _symbolic(self) -> Expr:
        return self.expr

    @overload
    def __call__(
        self,
        at: float,
        *,
        polar: bool = ...,
        diff_n: Literal[0] = ...,
        wrt: Wrt = ...,
        branch_cut: Literal[2] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> float: ...
    @overload
    def __call__(
        self,
        at: float,
        *,
        polar: bool = ...,
        diff_n: Literal[1, 2],
        wrt: Wrt = ...,
        branch_cut: Literal[2] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> tuple[float, ...]: ...
    @overload
    def __call__(
        self,
        at: ArrayLike,
        *,
        polar: bool = ...,
        diff_n: Literal[0] = ...,
        wrt: Wrt = ...,
        branch_cut: Literal[2] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> float | NDArray[np.float64]: ...
    @overload
    def __call__(
        self,
        at: ArrayLike,
        *,
        polar: bool = ...,
        diff_n: Literal[1, 2],
        wrt: Wrt = ...,
        branch_cut: Literal[2] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> tuple[float | NDArray[np.float64], ...]: ...
    @overload
    def __call__(
        self,
        at: complex,
        *,
        polar: Literal[False] = ...,
        diff_n: Literal[0] = ...,
        wrt: Wrt = ...,
        branch_cut: Literal[3],
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> complex: ...
    @overload
    def __call__(
        self,
        at: complex | ArrayLike,
        *,
        polar: Literal[False] = ...,
        diff_n: Literal[0] = ...,
        wrt: Wrt = ...,
        branch_cut: Literal[3],
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> complex | NDArray[np.complex128]: ...
    @overload
    def __call__(
        self,
        at: Any,
        *,
        polar: bool = ...,
        diff_n: int = ...,
        wrt: Wrt = ...,
        branch_cut: Literal[2, 3] = ...,
        backend: Backend = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> Any: ...
    def __call__(
        self,
        at: Any = None,
        *,
        polar: bool = False,
        diff_n: int = 0,
        wrt: Wrt = "theta",
        branch_cut: Literal[2, 3] = 2,
        backend: Backend = "numpy",
        dps: int | None = None,
        verify: float | Literal[False] = False,
    ) -> Any:
        """``P_n^m(at)``: :func:`~polyharmonics.associated_legendre` with ``at`` and
        the options (``diff_n > 0`` returns the tuple of the function and its
        derivatives).

        ``at`` may be passed by position or by keyword (``P(0.5)`` or ``P(at=0.5)``).
        """
        from .associated_legendre_functions import associated_legendre

        if at is None:
            raise TypeError("pass the points; use .expr for the symbolic expression")
        return cast(Any, associated_legendre)(
            self.n,
            self.m,
            at=at,
            polar=polar,
            diff_n=diff_n,
            wrt=wrt,
            branch_cut=branch_cut,
            backend=backend,
            dps=dps,
            verify=verify,
            **self._options(),
        )

    def diff(
        self,
        k: SupportsIndex = 1,
        /,
        *,
        wrt: Literal["theta", "x"] = "theta",
        polar: bool = False,
    ) -> Expr:
        """The ``k``-th derivative, with respect to ``θ`` (default, as in
        :func:`~polyharmonics.associated_legendre`) or ``x``.

        The result is in terms of ``θ`` if ``polar``, otherwise of ``x``; for ``k <= 2``
        it is the ``diff_n`` derivative of the functional API.
        """
        from ._derivatives import check_wrt, symbolic_derivatives

        order = _check_order(k)
        polar = _check_polar(polar)
        expr = self.polar if polar else self.expr
        return symbolic_derivatives(expr, polar, check_wrt(wrt), order)[-1]

    def conjugate(self) -> AssociatedLegendreP:
        """The complex conjugate: the function itself (it is real on ``[-1, 1]``)."""
        return self

    #: Alias of :meth:`conjugate`.
    conj = conjugate

    def latex(self, **kwargs: Any) -> str:
        """Labeled LaTeX: :func:`~polyharmonics.export.latex_associated_legendre` with
        the conventions of the object (``polar``, ``note``, ``symbol``, ``mode``,
        ``symbol_names`` and sympy settings are accepted)."""
        from .export import latex_associated_legendre

        return latex_associated_legendre(self.n, self.m, **self._options(), **kwargs)

    def _symbol(self) -> str:
        return "P" if self.normalization == "unnormalized" else r"\bar{P}"

    def _label_latex(self, polar: bool = False) -> str:
        return f"{self._symbol()}_{{{self.n}}}^{{{self.m}}}(x)"

    def _label_mathml(self) -> str:
        symbol = (
            "<mi>P</mi>"
            if self.normalization == "unnormalized"
            else '<mover><mi>P</mi><mo stretchy="false">&#x00AF;</mo></mover>'
        )
        return (
            f"<msubsup>{symbol}{_mathml_index(self.n)}{_mathml_index(self.m)}</msubsup>"
            "<mo>(</mo><mi>x</mi><mo>)</mo>"
        )

    def _note(self) -> str:
        return _conventions_text(self.csphase, self.normalization)

    def _latex_note(self) -> str:
        from .export import _note

        return _note(self.normalization, self.csphase)

    def to_function(
        self, *, polar: bool = False, modules: Any = "numpy"
    ) -> Callable[..., Any]:
        """A numeric function of ``x`` (or ``θ`` if ``polar``) from the expression
        (:func:`~polyharmonics.export.to_function`; it loses accuracy above degree 25,
        where it warns: prefer calling the object)."""
        from .export import to_function
        from .symbols import th, x

        polar = _check_polar(polar)
        expr = self.polar if polar else self.expr
        return to_function(expr, args=(th,) if polar else (x,), modules=modules)

    def codegen(
        self,
        language: Language = "c",
        /,
        *,
        name: str | None = None,
        polar: bool = False,
        **kwargs: Any,
    ) -> str:
        """Source code of the function (:func:`~polyharmonics.export.codegen`).

        The default name is ``ph_P_{n}_{m}`` (a negative order is written ``m1``,
        ``m2``, ...) and the argument is ``x`` (``theta`` if ``polar``).
        """
        from .export import codegen
        from .symbols import th, x

        polar = _check_polar(polar)
        expr = self.polar if polar else self.expr
        default = f"ph_P_{self.n}_{_index_name(self.m)}"
        return codegen(
            expr,
            language=language,
            name=name if name is not None else default,
            args=(th,) if polar else (x,),
            **kwargs,
        )

    def plot(self, **kwargs: Any) -> Any:
        """Plot the function: :func:`~polyharmonics.plotting.plot_legendre` with the
        order and the conventions of the object."""
        from .plotting import plot_legendre

        return plot_legendre(self.n, m=self.m, **self._options(), **kwargs)


# --- spherical harmonics ----------------------------------------------------------------


@dataclass(frozen=True, init=False, repr=False)
class SphericalHarmonic(_Base):
    """The spherical harmonic ``Y_n^m`` (or the real ``S_n^m``) as an object.

    A thin wrapper of :func:`~polyharmonics.spherical_harmonic` (orthonormal, without
    the Condon-Shortley phase by default); see :mod:`polyharmonics.objects` for the
    shared interface and the arithmetic, which produces
    :class:`~polyharmonics.expansion.SHCoeffs`.

    Args:
        n (int): Positional-only. The degree, an integer greater than or equal to 0.
        m (int): Positional-only. The order, any integer (the harmonic is 0 if
            ``|m| > n``).
        real (bool): Keyword-only. The real harmonic ``S_n^m`` instead of ``Y_n^m``.
        csphase (bool): Keyword-only. Include the Condon-Shortley phase ``(-1)^m``.
        normalization (Norm): Keyword-only. ``"orthonormal"`` (default), ``"4pi"``,
            ``"schmidt"`` or ``"unnormalized"``.

    Examples:
        >>> from polyharmonics.objects import SphericalHarmonic
        >>> S = SphericalHarmonic(1, -1, real=True)
        >>> S.expr
        sqrt(3)*sin(θ)*sin(φ)/(2*sqrt(pi))
        >>> S(theta=1.0, phi=0.5)
        0.1971133348610064
        >>> S.diff(wrt="phi")
        sqrt(3)*sin(θ)*cos(φ)/(2*sqrt(pi))
        >>> Y = SphericalHarmonic(1, 1)
        >>> Y.conjugate().to_dict(nonzero=True)  # conj(Y_1^1) = -Y_1^{-1}
        {(1, -1): (-1+0j)}
        >>> (2 * Y - Y).allclose(Y.to_shcoeffs())
        True
        >>> {SphericalHarmonic(2, 0), SphericalHarmonic(2, 0)} == {SphericalHarmonic(2, 0)}
        True
    """

    n: int
    m: int
    real: bool
    csphase: bool
    normalization: Norm

    # Make numpy defer to the operators of this class (``np.float64(2) * Y`` calls
    # ``Y.__rmul__``, ``ndarray + Y`` raises TypeError). As a consequence numpy ufuncs,
    # ``np.conj`` included, do not accept the objects: use ``.conjugate()``. A custom
    # ``__array_ufunc__`` would intercept ``np.float64(2) * Y`` as well.
    __array_ufunc__ = None

    def __init__(
        self,
        n: SupportsIndex,
        m: SupportsIndex,
        /,
        *,
        real: bool = False,
        csphase: bool = False,
        normalization: Norm = "orthonormal",
    ) -> None:
        object.__setattr__(self, "n", as_degree(n))
        object.__setattr__(self, "m", as_int(m, "m"))
        object.__setattr__(self, "real", check_real(real))
        object.__setattr__(self, "csphase", check_csphase(csphase))
        object.__setattr__(self, "normalization", check_normalization(normalization))

    def __repr__(self) -> str:
        return (
            f"SphericalHarmonic({self.n}, {self.m}, real={self.real}, "
            f"csphase={self.csphase}, normalization={self.normalization!r})"
        )

    def _options(self) -> dict[str, Any]:
        return {
            "real": self.real,
            "csphase": self.csphase,
            "normalization": self.normalization,
        }

    @functools.cached_property
    def expr(self) -> Expr:
        """The harmonic in terms of ``θ`` and ``φ`` (cached)."""
        from .spherical_harmonics import spherical_harmonic

        return cast(Expr, cast(Any, spherical_harmonic)(self.n, self.m, **self._options()))

    @property
    def polar(self) -> Expr:
        """The same as :attr:`expr` (the harmonics are already functions of ``θ``)."""
        return self.expr

    def _symbolic(self) -> Expr:
        return self.expr

    @overload
    def __call__(
        self,
        th: float,
        phi: float,
        *,
        theta: None = ...,
        diff_n: Literal[0] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> complex | float: ...
    @overload
    def __call__(
        self,
        th: None = ...,
        *,
        phi: float,
        theta: float,
        diff_n: Literal[0] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> complex | float: ...
    @overload
    def __call__(
        self,
        th: ArrayLike,
        phi: ArrayLike,
        *,
        theta: None = ...,
        diff_n: Literal[0] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> complex | float | NDArray[np.complex128] | NDArray[np.float64]: ...
    @overload
    def __call__(
        self,
        th: None = ...,
        *,
        phi: ArrayLike,
        theta: ArrayLike,
        diff_n: Literal[0] = ...,
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> complex | float | NDArray[np.complex128] | NDArray[np.float64]: ...
    @overload
    def __call__(
        self,
        th: ArrayLike | None = ...,
        phi: ArrayLike | None = ...,
        *,
        theta: ArrayLike | None = ...,
        diff_n: Literal[1, 2],
        backend: Literal["numpy"] = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> tuple[complex | float | NDArray[np.complex128] | NDArray[np.float64], ...]: ...
    @overload
    def __call__(
        self,
        th: Any = ...,
        phi: Any = ...,
        *,
        theta: Any = ...,
        diff_n: int = ...,
        backend: Backend = ...,
        dps: int | None = ...,
        verify: float | Literal[False] = ...,
    ) -> Any: ...
    def __call__(
        self,
        th: Any = None,
        phi: Any = None,
        *,
        theta: Any = None,
        diff_n: int = 0,
        backend: Backend = "numpy",
        dps: int | None = None,
        verify: float | Literal[False] = False,
    ) -> Any:
        """The harmonic at the angles: :func:`~polyharmonics.spherical_harmonic` with
        ``th`` (or its alias ``theta``), ``phi`` and the options.

        The static return type of a scalar call is ``complex | float``: whether the
        harmonic is real is a field of the object, not an argument, so the type
        checker cannot tell (the value is a ``float`` if ``real=True``, otherwise a
        ``complex``).
        """
        from .spherical_harmonics import spherical_harmonic

        if th is None and theta is None and phi is None:
            raise TypeError("pass the angles; use .expr for the symbolic expression")
        return cast(Any, spherical_harmonic)(
            self.n,
            self.m,
            th,
            phi,
            theta=theta,
            diff_n=diff_n,
            backend=backend,
            dps=dps,
            verify=verify,
            **self._options(),
        )

    def gradient(
        self, th: Any = None, phi: Any = None, *, theta: Any = None
    ) -> tuple[Any, Any]:
        """The surface gradient ``(∂F/∂θ, (1/sin θ) ∂F/∂φ)``:
        :func:`~polyharmonics.surface_gradient` (symbolic without angles)."""
        from .spherical_harmonics import surface_gradient

        return cast(Any, surface_gradient)(
            self.n, self.m, th, phi, theta=theta, **self._options()
        )

    def diff(
        self, k: SupportsIndex = 1, /, *, wrt: Literal["theta", "phi"] = "theta"
    ) -> Expr:
        """The ``k``-th partial derivative with respect to ``θ`` (default) or ``φ``."""
        from .symbols import phi, th

        order = _check_order(k)
        if wrt not in ("theta", "phi") or not isinstance(wrt, str):
            raise ValueError(f"wrt must be 'theta' or 'phi', got {wrt!r}")
        return cast(Expr, diff(self.expr, th if wrt == "theta" else phi, order))

    # --- linear combinations ------------------------------------------------------------

    def to_shcoeffs(self, L: SupportsIndex | None = None) -> SHCoeffs:
        """The harmonic as an :class:`~polyharmonics.expansion.SHCoeffs` (coefficient 1
        at ``(n, m)`` in the convention of the object), of degree ``L`` (default ``n``).

        A harmonic with ``|m| > n`` is the zero function: its coefficients are zero.

        Examples:
            >>> from polyharmonics.objects import SphericalHarmonic
            >>> SphericalHarmonic(1, -1, real=True).to_shcoeffs().to_dict(nonzero=True)
            {(1, -1): 1.0}
        """
        from .expansion import SHCoeffs

        degree = self.n if L is None else L
        real, csphase, norm = self.real, self.csphase, self.normalization
        if abs(self.m) > self.n:
            return SHCoeffs.zeros(degree, real=real, csphase=csphase, normalization=norm)
        return SHCoeffs(
            {(self.n, self.m): 1.0},
            L=degree,
            real=real,
            csphase=csphase,
            normalization=norm,
        )

    @staticmethod
    def _as_coeffs(value: object) -> SHCoeffs | None:
        from .expansion import SHCoeffs

        if isinstance(value, SphericalHarmonic):
            return value.to_shcoeffs()
        if isinstance(value, SHCoeffs):
            return value
        return None

    @staticmethod
    def _is_zero(value: object) -> bool:
        return (
            isinstance(value, numbers.Number)
            and not isinstance(value, (bool, np.bool_))
            and value == 0
        )

    def __add__(self, other: object) -> SHCoeffs:
        theirs = self._as_coeffs(other)
        if theirs is None:
            if self._is_zero(other):
                return self.to_shcoeffs()
            return NotImplemented
        return self.to_shcoeffs() + theirs

    def __radd__(self, other: object) -> SHCoeffs:
        theirs = self._as_coeffs(other)
        if theirs is None:
            if self._is_zero(other):  # sum([...]) starts at 0
                return self.to_shcoeffs()
            return NotImplemented
        return theirs + self.to_shcoeffs()

    def __sub__(self, other: object) -> SHCoeffs:
        theirs = self._as_coeffs(other)
        if theirs is None:
            if self._is_zero(other):
                return self.to_shcoeffs()
            return NotImplemented
        return self.to_shcoeffs() - theirs

    def __rsub__(self, other: object) -> SHCoeffs:
        theirs = self._as_coeffs(other)
        if theirs is None:
            if self._is_zero(other):
                return -self.to_shcoeffs()
            return NotImplemented
        return theirs - self.to_shcoeffs()

    def __neg__(self) -> SHCoeffs:
        return -self.to_shcoeffs()

    def __pos__(self) -> SHCoeffs:
        return self.to_shcoeffs()

    def __mul__(self, other: object) -> SHCoeffs:
        if isinstance(other, np.ndarray) or self._as_coeffs(other) is not None:
            return NotImplemented
        return cast(Any, self.to_shcoeffs()).__mul__(_as_scalar(other))

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> SHCoeffs:
        if isinstance(other, np.ndarray) or self._as_coeffs(other) is not None:
            return NotImplemented
        divisor = _as_scalar(other)
        if self._is_zero(divisor):
            raise ZeroDivisionError(f"division of {self!r} by zero")
        return cast(Any, self.to_shcoeffs()).__truediv__(divisor)

    def conjugate(self) -> SphericalHarmonic | SHCoeffs:
        """The complex conjugate.

        A real harmonic is its own conjugate (``self`` is returned). For the complex
        ones ``conj(Y_n^m) = (-1)^m Y_n^{-m}`` (in every normalization except
        ``"unnormalized"``, where ``conj(Y_n^m) = (-1)^m (n+m)!/(n-m)! Y_n^{-m}``), which
        is returned as an :class:`~polyharmonics.expansion.SHCoeffs` in the convention
        of the object.
        """
        if self.real:
            return self
        return _conjugate_shcoeffs(self.to_shcoeffs())

    #: Alias of :meth:`conjugate`.
    conj = conjugate

    # --- display and export -------------------------------------------------------------

    def latex(self, **kwargs: Any) -> str:
        """Labeled LaTeX: :func:`~polyharmonics.export.latex_spherical_harmonic` with
        the conventions of the object (``note``, ``symbol``, ``mode``,
        ``symbol_names`` and sympy settings are accepted)."""
        from .export import latex_spherical_harmonic

        return latex_spherical_harmonic(self.n, self.m, **self._options(), **kwargs)

    def _label_latex(self, polar: bool = False) -> str:
        letter = "S" if self.real else "Y"
        return f"{letter}_{{{self.n}}}^{{{self.m}}}(\\theta, \\varphi)"

    def _label_mathml(self) -> str:
        letter = "S" if self.real else "Y"
        return (
            f"<msubsup><mi>{letter}</mi>{_mathml_index(self.n)}{_mathml_index(self.m)}"
            "</msubsup><mo>(</mo><mi>&#x3B8;</mi><mo>,</mo><mi>&#x3C6;</mi><mo>)</mo>"
        )

    def _note(self) -> str:
        return _conventions_text(self.csphase, self.normalization, self.real)

    def _latex_note(self) -> str:
        from .export import _note

        return _note(self.normalization, self.csphase, self.real)

    def to_function(self, *, modules: Any = "numpy") -> Callable[..., Any]:
        """A numeric function of ``(θ, φ)`` from the expression
        (:func:`~polyharmonics.export.to_function`, always with the two arguments, even
        for ``m = 0``; it loses accuracy above degree 25, where it warns: prefer
        calling the object)."""
        from .export import to_function
        from .symbols import phi, th

        return to_function(self.expr, args=(th, phi), modules=modules)

    def codegen(
        self, language: Language = "c", /, *, name: str | None = None, **kwargs: Any
    ) -> str:
        """Source code of the harmonic (:func:`~polyharmonics.export.codegen`).

        The default name is ``ph_Y_{n}_{m}`` (``ph_S_{n}_{m}`` for the real ones; a
        negative order is written ``m1``, ``m2``, ...) and the arguments are
        ``theta`` and ``phi``, even for ``m = 0``.
        """
        from .export import codegen
        from .symbols import phi, th

        letter = "S" if self.real else "Y"
        default = f"ph_{letter}_{self.n}_{_index_name(self.m)}"
        return codegen(
            self.expr,
            language=language,
            name=name if name is not None else default,
            args=(th, phi),
            **kwargs,
        )

    def plot(self, **kwargs: Any) -> Any:
        """Plot the harmonic: :func:`~polyharmonics.plotting.plot_spherical_harmonic`
        with the conventions of the object (``part``, ``geometry``, ``backend``, ...
        are passed on).

        Raises:
            ValueError: if ``|m| > n``: the harmonic is the zero function and there is
                nothing to draw.
        """
        if abs(self.m) > self.n:
            raise ValueError(
                f"{self!r} is identically zero (|m| > n): there is nothing to plot"
            )
        from .plotting import plot_spherical_harmonic

        return cast(Any, plot_spherical_harmonic)(
            self.n, self.m, **self._options(), **kwargs
        )


# The dataclass decorator installs a ``__replace__`` that passes the degree and the order
# by keyword, which the positional-only constructors reject.
for _cls in (LegendreP, AssociatedLegendreP, SphericalHarmonic):
    _cls.__replace__ = _Base.replace
del _cls


def _as_scalar(value: object) -> object:
    """Convert a sympy number to a Python number for ``SHCoeffs`` (others unchanged)."""
    if getattr(value, "is_number", False) is True and hasattr(value, "evalf"):
        number = complex(cast(Any, value))
        return number.real if number.imag == 0 else number
    return value
