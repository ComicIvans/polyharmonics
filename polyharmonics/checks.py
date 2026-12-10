"""Self-check of the installation: a catalogue of named mathematical identities.

:func:`check_identity` verifies one identity of the Legendre polynomials, the associated
Legendre functions or the spherical harmonics, using only the public functions of the
library, either **symbolically** (exactly, on the sympy expressions, for small degrees)
or **numerically** (the largest relative deviation over a set of points).
:func:`selfcheck` runs the whole catalogue (optionally also :func:`compare_with_scipy`
and :func:`compare_with_mpmath`) and returns a :class:`SelfcheckReport` with a table of
results, the timings and the environment: a one-command artifact for bug reports, in
the spirit of ``numpy.test()``.

Conventions checked are those of the library: ``P_n^m`` without the Condon-Shortley
phase, ``P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m``, orthonormal ``Y_n^m`` with
``Y_n^{-m} = (-1)^m conj(Y_n^m)`` and the real harmonics ``S_n^m``. The identities are
written here from their definitions (DLMF 14.7, 14.10 and 14.30, adapted to the phase
convention), not taken from the code they check.

The numeric error measure of an identity ``Σ_k t_k = 0`` (a sum of terms) is, for each
degree and order, ``max |Σ_k t_k| / max Σ_k |t_k|`` over the points: the residual
relative to the size of the terms, independent of the factorial size of the
unnormalized functions. Being a maximum over the points, it is dominated by the points
where the functions are large.

The comparisons with a reference value (the sectoral closed form, Rodrigues, scipy,
mpmath, the evaluation paths) measure, for each degree and order, the larger of two
errors:

- ``max |f - f_ref| / S``, with ``S`` the size of the function: its known peak, or the
  largest reference value over the points and a fixed grid of 64 polar angles (so that
  a few points near a zero of the function do not turn it into an ill-conditioned
  pointwise error);
- the pointwise relative error ``|f - f_ref| / (|f_ref| κ)`` in the tail of ``P_n^m``
  near the poles, beyond the outermost turning point ``(n + 1/2) sin θ < sqrt(m² - 1/4)``,
  where the function has no zeros and can be many orders of magnitude below its peak
  (so that a loss of the small values, such as an underflow to zero, is detected).
  ``κ = 1 + |m| cot² θ`` is the condition number of ``P_n^m(x)`` with respect to the
  rounding of ``x = cos θ``, used when one side is evaluated from ``x`` and the other
  from θ (otherwise ``κ = 1``). The poles themselves and values below ``1e-292``
  (near the underflow threshold) are left to the first measure.

The default points always include the poles and the near-pole angles ``θ = 0.05``,
``0.2`` and ``π - 0.1``, which pseudo-random points rarely reach.

The symbolic checks reduce the residual to a canonical form (``sin θ -> s``,
``cos θ -> c``, ``e^{iφ} -> E`` and ``s² = 1 - c²``) and report an error of 0 when it
vanishes exactly.

Calling the library through its modules at run time (and not through names bound at
import), the checks also see functions replaced at run time, for example by
``unittest.mock`` or pytest's ``monkeypatch``.

Examples:
    >>> result = check_identity("legendre_recurrence", n_max=5)
    >>> result.passed, result.mode
    (True, 'numeric')
"""

from __future__ import annotations

import functools
import math
import platform
import time
from dataclasses import asdict, dataclass, field
from fractions import Fraction
from typing import TYPE_CHECKING, Any, Callable, Iterable, Iterator, Literal, Sequence

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._mp import locked_workdps
from ._validation import as_int

if TYPE_CHECKING:
    from .conventions import Norm

__all__ = [
    "IdentityResult",
    "SelfcheckReport",
    "check_identity",
    "compare_with_mpmath",
    "compare_with_scipy",
    "describe_identity",
    "list_identities",
    "selfcheck",
]

Mode = Literal["numeric", "symbolic"]
_MODES: tuple[str, ...] = ("numeric", "symbolic")
_NORMS: tuple[Norm, ...] = ("unnormalized", "orthonormal", "4pi", "schmidt")
_NORMALIZED: tuple[str, ...] = ("orthonormal", "4pi", "schmidt")

#: Default degrees of :func:`check_identity` and of the quick and full selfcheck.
_DEFAULT_N = {"numeric": 20, "symbolic": 4}
_QUICK_N = {"numeric": 10, "symbolic": 2}
_FULL_N = {"numeric": 40, "symbolic": 6}
#: Default number of pseudo-random points (the poles and _NEAR_POLE are added).
_DEFAULT_POINTS = 11
#: Fixed near-pole polar angles of the default point set (the tails of P_n^m).
_NEAR_POLE: tuple[float, ...] = (0.05, 0.2, math.pi - 0.1)
#: ``sin θ`` below this is treated as a pole.
_POLE_SIN = 1e-6
_TINY = float(np.finfo(float).tiny)
_EPS = float(np.finfo(float).eps)
#: Reference values below this (near the underflow threshold) get no pointwise check.
_FLOOR = _TINY / _EPS
#: Polar angles where the references are also evaluated, for the size of the function.
_ANCHORS = (np.arange(64) + 0.5) * (math.pi / 64)
#: The same for the (slow) mpmath references, inside its default range of points.
_MP_ANCHORS = np.linspace(0.3, 2.5, 4)


# --------------------------------------------------------------------------------------
# Results
# --------------------------------------------------------------------------------------


@dataclass(frozen=True)
class IdentityResult:
    """Outcome of one check.

    Attributes:
        name (str): The identity (see :func:`list_identities`), or ``"scipy:<f>"`` /
            ``"mpmath:<f>"`` for the cross-checks.
        mode (str): ``"numeric"``, ``"symbolic"``, ``"scipy"`` or ``"mpmath"``.
        max_error (float): The largest relative deviation (numeric), or 0.0 if the
            symbolic residual vanishes exactly (otherwise a numeric estimate of its
            size, ``inf`` if it cannot be evaluated).
        tol (float): The tolerance (0.0 for symbolic checks).
        passed (bool): ``max_error <= tol`` (and no error was raised).
        details (str): Where the largest deviation occurred, the entry points used and,
            for a failure, the first failing case or the exception.
        n_max (int): The largest degree checked.
        elapsed (float): Wall time in seconds.

    ``bool(result)`` is ``passed``.
    """

    name: str
    mode: str
    max_error: float
    tol: float
    passed: bool
    details: str = ""
    n_max: int = 0
    elapsed: float = 0.0

    def __bool__(self) -> bool:
        return self.passed

    def __str__(self) -> str:
        status = "passed" if self.passed else "FAILED"
        return (
            f"{self.name} [{self.mode}, n <= {self.n_max}]: max error "
            f"{_fmt(self.max_error)} (tol {_fmt(self.tol)}) {status}"
            + (f" - {self.details}" if self.details else "")
        )


def _fmt(value: float) -> str:
    if value == 0:
        return "0"
    if math.isnan(value) or math.isinf(value):
        return str(value)
    return f"{value:.2e}"


@dataclass(frozen=True)
class SelfcheckReport:
    """Result of :func:`selfcheck`.

    Attributes:
        results (tuple[IdentityResult, ...]): One entry per check.
        elapsed (float): Total wall time in seconds.
        environment (dict[str, str]): Versions of Python, the platform, polyharmonics,
            numpy, sympy, mpmath and scipy.
        quick (bool): Whether the quick mode was used.

    ``bool(report)`` is True when every check passed; ``str(report)`` is a plain ASCII
    table (see also :meth:`to_markdown` and :meth:`to_dict`).
    """

    results: tuple[IdentityResult, ...]
    elapsed: float
    environment: dict[str, str] = field(default_factory=dict)
    quick: bool = True

    @property
    def passed(self) -> int:
        """The number of checks that passed."""
        return sum(1 for r in self.results if r.passed)

    @property
    def failed(self) -> int:
        """The number of checks that failed."""
        return len(self.results) - self.passed

    @property
    def failures(self) -> tuple[IdentityResult, ...]:
        """The checks that failed."""
        return tuple(r for r in self.results if not r.passed)

    @property
    def exit_code(self) -> int:
        """0 if every check passed, else 1 (for a command line)."""
        return 0 if self.failed == 0 else 1

    def __bool__(self) -> bool:
        return self.failed == 0

    def __len__(self) -> int:
        return len(self.results)

    def __iter__(self) -> Iterator[IdentityResult]:
        return iter(self.results)

    def _rows(self) -> list[list[str]]:
        return [
            [
                r.name,
                r.mode,
                str(r.n_max),
                _fmt(r.max_error),
                _fmt(r.tol),
                f"{r.elapsed:.2f}",
                "ok" if r.passed else "FAIL",
            ]
            for r in self.results
        ]

    def summary(self) -> str:
        """One line: the counts and the total time."""
        return (
            f"{self.passed} passed, {self.failed} failed in {self.elapsed:.2f} s "
            f"({'quick' if self.quick else 'full'} mode)"
        )

    def __str__(self) -> str:
        header = ["identity", "mode", "n_max", "max error", "tol", "time (s)", "status"]
        rows = self._rows()
        widths = [max(len(row[i]) for row in [header, *rows]) for i in range(len(header))]
        right = {2, 3, 4, 5}

        def line(row: Sequence[str]) -> str:
            cells = [
                cell.rjust(widths[i]) if i in right else cell.ljust(widths[i])
                for i, cell in enumerate(row)
            ]
            return "  ".join(cells).rstrip()

        out = [line(header), "  ".join("-" * w for w in widths)]
        out += [line(row) for row in rows]
        out.append("")
        out.append(self.summary())
        for r in self.failures:
            out.append(f"FAILED {r.name} [{r.mode}]: {r.details}")
        out.append(
            "environment: " + ", ".join(f"{k} {v}" for k, v in self.environment.items())
        )
        return "\n".join(out)

    def to_markdown(self) -> str:
        """The report as a Markdown table, followed by the summary and environment."""
        header = ["identity", "mode", "n_max", "max error", "tol", "time (s)", "status"]
        out = [
            "| " + " | ".join(header) + " |",
            "|" + "|".join(["---", "---", "--:", "--:", "--:", "--:", "---"]) + "|",
        ]
        for row in self._rows():
            row[0] = f"`{row[0]}`"
            row[6] = "ok" if row[6] == "ok" else "**FAIL**"
            out.append("| " + " | ".join(row) + " |")
        out.append("")
        out.append(f"**{self.summary()}**")
        if self.failures:
            out.append("")
            for r in self.failures:
                out.append(f"- `{r.name}` ({r.mode}): {r.details}")
        out.append("")
        out.append("| component | version |")
        out.append("|---|---|")
        for key, value in self.environment.items():
            out.append(f"| {key} | {value} |")
        return "\n".join(out)

    def to_dict(self) -> dict[str, Any]:
        """A JSON-serializable dictionary (``inf`` and ``nan`` errors become strings)."""

        def clean(result: IdentityResult) -> dict[str, Any]:
            data = asdict(result)
            if not math.isfinite(data["max_error"]):
                data["max_error"] = str(data["max_error"])
            return data

        return {
            "passed": self.passed,
            "failed": self.failed,
            "elapsed": self.elapsed,
            "quick": self.quick,
            "environment": dict(self.environment),
            "results": [clean(r) for r in self.results],
        }


def _environment() -> dict[str, str]:
    import mpmath
    import sympy

    from . import __version__

    env = {
        "python": platform.python_version(),
        "platform": platform.platform(terse=True),
        "polyharmonics": str(__version__),
        "numpy": np.__version__,
        "sympy": sympy.__version__,
        "mpmath": mpmath.__version__,
    }
    try:
        import scipy
    except ImportError:
        env["scipy"] = "not installed"
    else:
        env["scipy"] = scipy.__version__
    return env


# --------------------------------------------------------------------------------------
# Run-time access to the library (so that replaced functions are seen)
# --------------------------------------------------------------------------------------


def _legendre(n: int, at: Any = None, **kw: Any) -> Any:
    from . import legendre_polynomials

    return legendre_polynomials.legendre(n, at=at, **kw)


def _alf(n: int, m: int, at: Any = None, **kw: Any) -> Any:
    """``P_n^m`` (0 for a negative degree, as in the recurrences)."""
    from . import associated_legendre_functions

    if n < 0:
        if at is None:
            from sympy import Integer

            return Integer(0)
        return np.zeros_like(np.asarray(at, dtype=float))
    return associated_legendre_functions.associated_legendre(n, m, at=at, **kw)


def _sh(n: int, m: int, th: Any = None, phi: Any = None, **kw: Any) -> Any:
    from . import spherical_harmonics

    return spherical_harmonics.spherical_harmonic(n, m, th, phi, **kw)


def _real_sh(n: int, m: int, th: Any = None, phi: Any = None, **kw: Any) -> Any:
    from . import spherical_harmonics

    return spherical_harmonics.real_spherical_harmonic(n, m, th, phi, **kw)


def _surface_gradient(n: int, m: int, th: Any, phi: Any, **kw: Any) -> Any:
    from . import spherical_harmonics

    return spherical_harmonics.surface_gradient(n, m, th, phi, **kw)


# --------------------------------------------------------------------------------------
# Numeric helpers
# --------------------------------------------------------------------------------------


@dataclass
class _Ctx:
    """Inputs of a numeric check."""

    n_max: int
    theta: NDArray[np.float64]
    phi: NDArray[np.float64]
    rng: np.random.Generator

    @property
    def x(self) -> NDArray[np.float64]:
        x = np.cos(self.theta)
        x[self.theta == 0.0] = 1.0
        x[self.theta == math.pi] = -1.0
        return x

    @property
    def interior(self) -> NDArray[np.bool_]:
        """Points away from the poles (where ``1/sin θ`` is fine)."""
        return np.sin(self.theta) > _POLE_SIN


class _Worst:
    """Tracks the largest error and where it happened."""

    def __init__(self) -> None:
        self.error = 0.0
        self.where = ""
        self.count = 0

    def add(self, error: float, where: str) -> None:
        self.count += 1
        if math.isnan(error):
            error = math.inf
        if error > self.error or not self.where:
            self.error = error
            self.where = where

    def result(self, extra: str) -> tuple[float, str]:
        text = f"worst at {self.where}" if self.where else "nothing to check"
        return self.error, f"{text}; {extra}"


def _rel(residual: Any, *terms: Any) -> float:
    """``max |residual| / max Σ|terms|`` (absolute if every term vanishes)."""
    res = float(np.max(np.abs(residual))) if np.size(residual) else 0.0
    if not np.all(np.isfinite(residual)):
        return math.inf
    scale = sum((np.abs(np.asarray(t)) for t in terms), np.zeros(np.shape(residual)))
    top = float(np.max(scale)) if np.size(scale) else 0.0
    return res / top if top > _TINY else res


def _tail(n: int, m: int, theta: NDArray[np.float64]) -> NDArray[np.bool_]:
    """The points in the tail of ``P_n^m(cos θ)``, poles excluded.

    Beyond the outermost turning point, ``(n + 1/2)² sin² θ < m² - 1/4``, the Liouville
    normal form of the Legendre equation is non-oscillatory: the function has no zeros
    there (Sturm), so a pointwise relative error is well conditioned.
    """
    s = np.sin(theta)
    if m == 0:
        return np.zeros(s.shape, dtype=bool)
    return (s > _POLE_SIN) & ((n + 0.5) * s < math.sqrt(m * m - 0.25))


def _kappa(m: int, theta: NDArray[np.float64]) -> NDArray[np.float64]:
    """``1 + |m| cot² θ``: the condition number of ``P_n^m(x)`` in ``x = cos θ``.

    Near a pole ``P_n^m ∝ (1 - x²)^{|m|/2}``, so a rounding ``δx = ε x`` of the argument
    changes the value by a relative ``|m| ε x² / (1 - x²)``.
    """
    s2 = np.maximum(np.sin(theta) ** 2, 1e-300)
    return 1.0 + abs(m) * np.cos(theta) ** 2 / s2


def _deviation(
    got: Any,
    ref: Any,
    *,
    scale: float,
    tail: NDArray[np.bool_] | None = None,
    env: Any = None,
    kappa: Any = None,
) -> float:
    """The error measure of a comparison with a reference (see the module docstring).

    ``max |got - ref| / scale`` over all the points, and, on the points of ``tail``,
    the pointwise ``|got - ref| / (env κ)`` (``env`` defaults to ``|ref|``; points with
    ``env`` below :data:`_FLOOR` are skipped). ``inf`` if ``got`` is not finite.
    """
    got = np.asarray(got)
    ref = np.asarray(ref)
    if got.size == 0:
        return 0.0
    if not np.all(np.isfinite(got)):
        return math.inf
    diff = np.abs(got - ref)
    top = float(np.max(diff))
    error = top / scale if scale > _TINY else top
    if tail is not None:
        size = np.abs(ref) if env is None else np.asarray(env, dtype=float)
        mask = tail & np.isfinite(size) & (size > _FLOOR)
        if np.any(mask):
            k = 1.0 if kappa is None else np.asarray(kappa, dtype=float)[mask]
            error = max(error, float(np.max(diff[mask] / (size[mask] * k))))
    return error


def _theta_points(points: int | ArrayLike | None, rng: np.random.Generator) -> np.ndarray:
    """The polar angles of a numeric check.

    An integer ``N`` gives the poles, the near-pole angles :data:`_NEAR_POLE` and ``N``
    pseudo-random angles (uniform on the sphere); an array is used as given, but must
    contain an angle away from the poles.
    """
    if points is None:
        points = _DEFAULT_POINTS
    if isinstance(points, (bool, np.bool_)):
        raise TypeError("points must be a count or an array of polar angles, got a bool")
    if isinstance(points, (int, np.integer)):
        count = int(points)
        if count < 1:
            raise ValueError(f"points must be at least 1, got {count}")
        inner = np.arccos(rng.uniform(-1.0, 1.0, count))
        return np.concatenate([[0.0, math.pi], _NEAR_POLE, inner])
    raw = np.asarray(points)
    if raw.dtype == np.bool_:
        raise TypeError("points must be a count or an array of polar angles, not booleans")
    arr = np.asarray(raw, dtype=float).ravel()
    if arr.size == 0 or not np.all(np.isfinite(arr)):
        raise ValueError("points must be a non-empty array of finite polar angles")
    if np.any(arr < 0) or np.any(arr > math.pi):
        raise ValueError("the points are polar angles θ and must lie in [0, π]")
    if not np.any(np.sin(arr) > _POLE_SIN):
        raise ValueError(
            "points must include at least one polar angle away from the poles "
            "(the derivative and 1/sin(theta) checks need one)"
        )
    return arr


def _factorial_ratio(n: int, m: int) -> Fraction:
    """``(n-m)!/(n+m)!`` exactly (signed m, ``|m| <= n``)."""
    return Fraction(math.factorial(n - m), math.factorial(n + m))


def _double_factorial(k: int) -> int:
    return math.prod(range(k, 0, -2)) if k > 0 else 1


def _factor_squared(kind: str, n: int, m: int, norm: str) -> tuple[Fraction, int]:
    """``(q, k)`` with ``N² = q / (4π)^k``, written from the definitions.

    ``N`` is the normalization factor of ``N P_n^m`` (``kind="legendre"``), of
    ``Y = N P_n^m(cos θ) e^{imφ}`` (``"complex"``) or of
    ``S = N P_n^|m|(cos θ) cos(mφ)`` (or ``sin(|m|φ)``, ``"real"``).
    """
    a = abs(m) if kind == "real" else m
    r = _factorial_ratio(n, a)
    two = 1 if m == 0 else 2
    if norm == "unnormalized":
        return Fraction(1), 0
    if kind == "legendre":
        table = {
            "orthonormal": (Fraction(2 * n + 1, 2) * r, 0),
            "4pi": (two * (2 * n + 1) * r, 0),
            "schmidt": (two * r, 0),
        }
    elif kind == "complex":
        table = {
            "orthonormal": ((2 * n + 1) * r, 1),
            "4pi": ((2 * n + 1) * r, 0),
            "schmidt": (r, 0),
        }
    else:
        table = {
            "orthonormal": (two * (2 * n + 1) * r, 1),
            "4pi": (two * (2 * n + 1) * r, 0),
            "schmidt": (two * r, 0),
        }
    return table[norm]


@functools.lru_cache(maxsize=4096)
def _factor(kind: str, n: int, m: int, norm: str, relative_to: str | None = None) -> float:
    """The normalization factor ``N`` (or ``N / N_relative_to``), correctly rounded.

    The square is an exact fraction; its square root is taken with mpmath at 30 digits,
    so that no intermediate overflows (``(n+m)!`` exceeds the float range from
    ``n + m = 171``) or loses accuracy. ``inf`` if ``N`` itself is out of range.
    """
    import mpmath

    q, k = _factor_squared(kind, n, m, norm)
    if relative_to is not None:
        q0, k0 = _factor_squared(kind, n, m, relative_to)
        q, k = q / q0, k - k0
    with locked_workdps(30):
        value = mpmath.mpf(q.numerator) / q.denominator / (4 * mpmath.pi) ** k
        return float(mpmath.sqrt(value))


def _legendre_factor(n: int, m: int, norm: str) -> float:
    """``N`` with ``N P_n^m`` the normalized ALF, written from the definitions."""
    return _factor("legendre", n, m, norm)


def _harmonic_factor(n: int, m: int, norm: str) -> float:
    """``N`` with ``Y = N P_n^m(cos θ) e^{imφ}``, written from the definitions."""
    return _factor("complex", n, m, norm)


def _real_factor(n: int, m: int, norm: str) -> float:
    """``A`` with ``S = A P_n^|m|(cos θ) cos(mφ)`` (or ``sin(|m|φ)``)."""
    return _factor("real", n, m, norm)


# --------------------------------------------------------------------------------------
# Symbolic helpers
# --------------------------------------------------------------------------------------


def _syms() -> tuple[Any, Any, Any]:
    from .symbols import phi, th, x

    return x, th, phi


def _canonical(expr: Any, pairs: Sequence[tuple[Any, Any]]) -> Any:
    """Numerator of ``expr`` in canonical form, or None if it cannot be reduced.

    ``x`` and ``sqrt(1 - x²)``, and ``sin θ``, ``cos θ`` and ``e^{iφ}`` of every
    ``(θ, φ)`` pair, are replaced by polynomial variables; the numerator is then reduced
    with ``s² = 1 - c²``. It is 0 if and only if ``expr`` vanishes identically.
    """
    import sympy
    from sympy import Dummy, I, Poly, cos, exp, expand, expand_trig, fraction, sin, sqrt

    x, _, _ = _syms()
    expr = sympy.sympify(expr)
    circles: list[tuple[Any, Any]] = []
    if expr.has(x):
        s, c = Dummy("s"), Dummy("c")
        expr = expr.subs(sqrt(1 - x**2), s).subs(x, c)
        if expr.has(x):
            return None
        circles.append((s, c))
    for t, p in pairs:
        if p is not None and expr.has(p):
            e = Dummy("E")
            expr = expr.replace(
                lambda f, p=p: isinstance(f, (sin, cos)) and f.has(p),
                lambda f: f.rewrite(exp),
            )
            expr = expand(expr).subs(exp(I * p), e)
            if expr.has(p):
                return None
        if t is not None and expr.has(t):
            s, c = Dummy("s"), Dummy("c")
            expr = expand_trig(expr).subs({sin(t): s, cos(t): c})
            if expr.has(t):
                return None
            circles.append((s, c))
    numerator, _ = fraction(sympy.together(expr))
    numerator = expand(numerator)
    for s, c in circles:
        if not numerator.has(s):
            continue
        try:
            poly = Poly(numerator, s)
        except sympy.PolynomialError:
            return None
        numerator = expand(
            sum(
                coeff * s ** (k % 2) * (1 - c**2) ** (k // 2)
                for (k,), coeff in poly.terms()
            )
        )
    return numerator


def _is_zero(expr: Any, pairs: Sequence[tuple[Any, Any]] = ()) -> bool:
    import sympy

    expr = sympy.sympify(expr)
    if expr == 0:
        return True
    _, th, phi = _syms()
    reduced = _canonical(expr, [(th, phi), *pairs])
    if reduced is not None:
        if reduced == 0:
            return True
        gens = sorted(reduced.free_symbols, key=str)
        try:
            coeffs = sympy.Poly(reduced, *gens).coeffs() if gens else [reduced]
        except sympy.PolynomialError:
            coeffs = [reduced]
        return all(sympy.simplify(coef) == 0 for coef in coeffs)
    return bool(sympy.simplify(expr) == 0)


def _magnitude(expr: Any) -> float:
    """Rough size of a nonzero symbolic residual (``inf`` if it cannot be evaluated)."""
    import sympy

    x, _, _ = _syms()
    free = sorted(sympy.sympify(expr).free_symbols, key=str)
    rng = np.random.default_rng(1)
    try:
        fun = sympy.lambdify(free, expr, "numpy")
        best = 0.0
        for _ in range(4):
            args = [
                rng.uniform(-0.9, 0.9) if s == x else rng.uniform(0.2, 2.9) for s in free
            ]
            best = max(best, abs(complex(fun(*args))))
        return best if best > 0 else math.inf
    except Exception:  # noqa: BLE001 - any failure means "unknown size"
        return math.inf


def _symbolic(
    cases: Iterable[tuple[str, Any]], pairs: Sequence[tuple[Any, Any]] = ()
) -> tuple[float, str]:
    """Check that every residual vanishes; report the first failure."""
    count = 0
    failures: list[tuple[str, Any]] = []
    for label, residual in cases:
        count += 1
        if not _is_zero(residual, pairs):
            failures.append((label, residual))
    if not failures:
        return 0.0, f"{count} exact identities verified"
    label, residual = failures[0]
    size = max(_magnitude(r) for _, r in failures)
    return size, f"{len(failures)} of {count} residuals nonzero, first at {label}"


def _fourier_in_phi(expr: Any) -> dict[int, Any]:
    """``expr = Σ_k a_k e^{ikφ}`` as ``{k: a_k}``.

    ``expr`` is a trigonometric polynomial in φ whose coefficients are polynomials in
    ``sin θ`` and ``cos θ``; in ``a_k``, ``cos θ`` is the real variable ``t`` and
    ``sin θ`` the real variable ``s`` returned by :func:`_ts_symbols` (so that
    ``conjugate`` acts on the coefficients without leaving unevaluated square roots).
    """
    import sympy
    from sympy import Dummy, I, cos, exp, expand, sin

    _, th, phi = _syms()
    t, s = _ts_symbols()
    e = Dummy("E")
    expr = expr.replace(
        lambda f: isinstance(f, (sin, cos)) and f.has(phi), lambda f: f.rewrite(exp)
    )
    expr = expand(expand(expr).subs(exp(I * phi), e))
    expr = _expand_trig_th(expr).subs({sin(th): s, cos(th): t})
    if expr.has(phi) or expr.has(th):
        raise ValueError("not a trigonometric polynomial in phi and theta")
    out: dict[int, Any] = {}
    for term in sympy.Add.make_args(expr):
        k = 0
        rest = []
        for factor in sympy.Mul.make_args(term):
            base, power = factor.as_base_exp()
            if base == e:
                k += int(power)
            else:
                rest.append(factor)
        out[k] = out.get(k, sympy.Integer(0)) + sympy.Mul(*rest)
    return out


def _expand_trig_th(expr: Any) -> Any:
    """``expand_trig`` restricted to the functions of θ (multiple angles to powers)."""
    from sympy import cos, expand_trig, sin

    _, th, _ = _syms()
    return expr.replace(
        lambda f: isinstance(f, (sin, cos)) and f.has(th) and f.args[0] != th,
        lambda f: expand_trig(f),
    )


_TS_SYMBOLS: list[Any] = []


def _ts_symbols() -> tuple[Any, Any]:
    """The real variables ``t = cos θ`` and ``s = sin θ`` of :func:`_fourier_in_phi`."""
    if not _TS_SYMBOLS:
        from sympy import Symbol

        _TS_SYMBOLS.extend([Symbol("t_checks", real=True), Symbol("s_checks", real=True)])
    return _TS_SYMBOLS[0], _TS_SYMBOLS[1]


def _interval_integral(expr: Any) -> Any:
    """``∫_{-1}^{1} expr dt`` for a polynomial in ``t`` and ``s = sqrt(1 - t²)`` (exact).

    Even powers of ``s`` are reduced with ``s² = 1 - t²`` and the result integrated term
    by term; odd powers (not produced by the orthogonality integrals, where the two
    factors share the same ``|k|``) fall back to ``sympy.integrate``.
    """
    import sympy
    from sympy import Poly, expand, sqrt

    t, s = _ts_symbols()
    expr = expand(expr)
    try:
        poly_s = Poly(expr, s)
    except sympy.PolynomialError:
        return sympy.integrate(expr.subs(s, sqrt(1 - t**2)), (t, -1, 1))
    reduced = sympy.Integer(0)
    for (k,), coeff in poly_s.terms():
        if k % 2:
            return sympy.integrate(expr.subs(s, sqrt(1 - t**2)), (t, -1, 1))
        reduced += coeff * (1 - t**2) ** (k // 2)
    try:
        poly = Poly(expand(reduced), t)
    except sympy.PolynomialError:
        return sympy.integrate(reduced, (t, -1, 1))
    total = sympy.Integer(0)
    for (k,), coeff in poly.terms():
        if k % 2 == 0:
            total += coeff * sympy.Rational(2, k + 1)
    return total


# --------------------------------------------------------------------------------------
# The identities
# --------------------------------------------------------------------------------------

NumericCheck = Callable[[_Ctx], tuple[float, str]]
SymbolicCheck = Callable[[int], tuple[float, str]]


@dataclass(frozen=True)
class _Identity:
    name: str
    formula: str
    numeric: NumericCheck
    symbolic: SymbolicCheck
    tol: float = 1e-12
    #: Largest degree of the numeric check (larger n_max are capped), for the
    #: quadratures (cost) and the unnormalized functions (float range).
    numeric_cap: int = 80
    symbolic_cap: int = 8
    #: Degree caps of the quick selfcheck, for the most expensive checks.
    quick_numeric_cap: int = 80
    quick_symbolic_cap: int = 8


_CATALOGUE: dict[str, _Identity] = {}


def _register(
    name: str,
    formula: str,
    *,
    tol: float = 1e-12,
    numeric_cap: int = 80,
    symbolic_cap: int = 8,
    quick_numeric_cap: int = 80,
    quick_symbolic_cap: int = 8,
) -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Register the pair ``(numeric, symbolic)`` returned by the decorated factory."""

    def decorator(pair: Callable[..., Any]) -> Callable[..., Any]:
        numeric, symbolic = pair()
        _CATALOGUE[name] = _Identity(
            name,
            formula,
            numeric,
            symbolic,
            tol,
            numeric_cap,
            symbolic_cap,
            quick_numeric_cap,
            quick_symbolic_cap,
        )
        return pair

    return decorator


# --- Legendre polynomials --------------------------------------------------------------


@_register("legendre_endpoints", "P_n(1) = 1, P_n(-1) = (-1)^n (also in theta)", tol=0.0)
def _legendre_endpoints() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            sign = (-1) ** n
            got = np.concatenate(
                [
                    _legendre(n, at=np.array([1.0, -1.0])),
                    _legendre(n, at=np.array([0.0, math.pi]), polar=True),
                ]
            )
            want = np.array([1.0, sign, 1.0, sign])
            worst.add(float(np.max(np.abs(got - want))), f"n={n}")
        return worst.result("entry point: legendre (cartesian and polar)")

    def symbolic(n_max: int) -> tuple[float, str]:
        x, th, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                p = _legendre(n)
                yield f"n={n}, x=1", p.subs(x, 1) - 1
                yield f"n={n}, x=-1", p.subs(x, -1) - (-1) ** n
                yield f"n={n}, th=0", _legendre(n, polar=True).subs(th, 0) - 1

        return _symbolic(cases())

    return numeric, symbolic


@_register("legendre_recurrence", "(n+1) P_{n+1} = (2n+1) x P_n - n P_{n-1} (Bonnet)")
def _legendre_recurrence() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        x = ctx.x
        values = [_legendre(k, at=x) for k in range(ctx.n_max + 2)]
        worst = _Worst()
        for n in range(1, ctx.n_max + 1):
            terms = (
                (n + 1) * values[n + 1],
                -(2 * n + 1) * x * values[n],
                n * values[n - 1],
            )
            worst.add(_rel(sum(terms), *terms), f"n={n}")
        return worst.result(f"{x.size} points; entry point: legendre")

    def symbolic(n_max: int) -> tuple[float, str]:
        x, _, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(1, n_max + 1):
                yield (
                    f"n={n}",
                    (n + 1) * _legendre(n + 1)
                    - (2 * n + 1) * x * _legendre(n)
                    + n * _legendre(n - 1),
                )

        return _symbolic(cases())

    return numeric, symbolic


@_register("legendre_orthogonality", "int_{-1}^{1} P_n P_k dx = 2/(2n+1) delta_nk")
def _legendre_orthogonality() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        from .quadrature import gauss_legendre

        L = ctx.n_max
        nodes, weights = gauss_legendre(L + 1)
        values = np.array([_legendre(k, at=nodes) for k in range(L + 1)])
        gram = (values * weights) @ values.T
        diag = np.array([2.0 / (2 * k + 1) for k in range(L + 1)])
        scale = np.sqrt(np.outer(diag, diag))
        rel = np.abs(gram - np.diag(diag)) / scale
        i, j = np.unravel_index(int(np.argmax(rel)), rel.shape)
        return float(rel[i, j]), (
            f"worst at (n, k)=({i}, {j}); {L + 1}-point Gauss-Legendre rule; "
            "entry points: legendre, quadrature.gauss_legendre"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import Poly, Rational

        x, _, _ = _syms()
        polys = [_legendre(k) for k in range(n_max + 1)]

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for k in range(n + 1):
                    expected = Rational(2, 2 * n + 1) if n == k else 0
                    antiderivative = Poly(polys[n] * polys[k], x).integrate()
                    value = antiderivative.eval(1) - antiderivative.eval(-1)
                    yield f"(n, k)=({n}, {k})", value - expected

        return _symbolic(cases())

    return numeric, symbolic


def _rodrigues_coefficients(n: int) -> dict[int, Fraction]:
    """Exact coefficients of ``1/(2^n n!) d^n/dx^n (x² - 1)^n`` (power -> coefficient)."""
    denominator = 2**n * math.factorial(n)
    coefficients: dict[int, Fraction] = {}
    for k in range(n + 1):
        power = 2 * k
        if power < n:
            continue
        c = (
            math.comb(n, k)
            * (-1) ** (n - k)
            * math.factorial(power)
            // math.factorial(power - n)
        )
        coefficients[power - n] = Fraction(c, denominator)
    return coefficients


@_register(
    "legendre_rodrigues", "P_n = 1/(2^n n!) d^n/dx^n (x^2 - 1)^n (Rodrigues)", tol=1e-13
)
def _legendre_rodrigues() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        x = ctx.x
        exact_x = [Fraction(float(v)) for v in x]
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            coefficients = _rodrigues_coefficients(n)
            reference = np.array(
                [float(sum(c * v**k for k, c in coefficients.items())) for v in exact_x]
            )
            got = _legendre(n, at=x)
            # |P_n| <= 1 = P_n(1): the size of the function is 1 (P_n has no tail)
            worst.add(_deviation(got, reference, scale=1.0), f"n={n}")
        return worst.result(
            f"{x.size} points; reference evaluated in exact rational arithmetic; "
            "entry point: legendre"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import diff, expand, factorial

        x, _, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                rodrigues = diff((x**2 - 1) ** n, x, n) / (2**n * factorial(n))
                yield f"n={n}", expand(rodrigues - _legendre(n))

        return _symbolic(cases())

    return numeric, symbolic


# --- associated Legendre functions -----------------------------------------------------


def _orders(n: int) -> range:
    return range(-n, n + 1)


@_register(
    "alf_sectoral",
    "P_n^n = (2n-1)!! sin^n(theta) (no Condon-Shortley phase)",
    numeric_cap=150,
)
def _alf_sectoral() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th = ctx.theta
        x = ctx.x
        # P_n^n has no zeros away from the poles: pointwise relative error everywhere
        inner = ctx.interior
        sin_x = np.sqrt((1.0 - x) * (1.0 + x))  # accurate near x = ±1, unlike 1 - x²
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            peak = float(_double_factorial(2 * n - 1))  # the value at theta = pi/2
            reference = peak * np.sin(th) ** n
            got = _alf(n, n, at=th, polar=True)
            worst.add(_deviation(got, reference, scale=peak, tail=inner), f"n={n}")
            ref_x = peak * sin_x**n
            got_x = _alf(n, n, at=x)
            worst.add(
                _deviation(got_x, ref_x, scale=peak, tail=inner), f"n={n} (cartesian)"
            )
        return worst.result(
            "pointwise relative error away from the poles; entry point: "
            "associated_legendre (polar and cartesian)"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import Integer, sin

        x, th, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                df = Integer(_double_factorial(2 * n - 1))
                yield f"n={n} (polar)", _alf(n, n, polar=True) - df * sin(th) ** n
                yield f"n={n}", _alf(n, n) - df * (1 - x**2) ** (Integer(n) / 2)

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_recurrence_degree",
    "(n-m+1) P_{n+1}^m = (2n+1) x P_n^m - (n+m) P_{n-1}^m",
)
def _alf_recurrence_degree() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        x = ctx.x
        worst = _Worst()
        for m in range(-ctx.n_max, ctx.n_max + 1):
            cache = {k: _alf(k, m, at=x) for k in range(max(abs(m) - 1, 0), ctx.n_max + 2)}
            for n in range(max(abs(m), 1), ctx.n_max + 1):
                terms = (
                    (n - m + 1) * cache[n + 1],
                    -(2 * n + 1) * x * cache[n],
                    (n + m) * cache.get(n - 1, 0 * x),
                )
                worst.add(_rel(sum(terms), *terms), f"n={n}, m={m}")
        return worst.result(f"{x.size} points; entry point: associated_legendre")

    def symbolic(n_max: int) -> tuple[float, str]:
        x, _, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(1, n_max + 1):
                for m in _orders(n):
                    yield (
                        f"n={n}, m={m}",
                        (n - m + 1) * _alf(n + 1, m)
                        - (2 * n + 1) * x * _alf(n, m)
                        + (n + m) * _alf(n - 1, m),
                    )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_recurrence_order",
    "sin P_n^{m+1} - 2m cos P_n^m + (n-m+1)(n+m) sin P_n^{m-1} = 0",
)
def _alf_recurrence_order() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th = ctx.theta
        s, c = np.sin(th), np.cos(th)
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            cache = {m: _alf(n, m, at=th, polar=True) for m in range(-n - 1, n + 2)}
            for m in _orders(n):
                terms = (
                    s * cache[m + 1],
                    -2 * m * c * cache[m],
                    (n - m + 1) * (n + m) * s * cache[m - 1],
                )
                worst.add(_rel(sum(terms), *terms), f"n={n}, m={m}")
        return worst.result(f"{th.size} points; entry point: associated_legendre")

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import cos, sin

        _, th, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    yield (
                        f"n={n}, m={m}",
                        sin(th) * _alf(n, m + 1, polar=True)
                        - 2 * m * cos(th) * _alf(n, m, polar=True)
                        + (n - m + 1) * (n + m) * sin(th) * _alf(n, m - 1, polar=True),
                    )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_negative_order",
    "P_n^{-m} = (-1)^m (n-m)!/(n+m)! P_n^m; normalized: P_n^{-m} = (-1)^m P_n^m",
)
def _alf_negative_order() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        x = ctx.x
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in range(1, n + 1):
                for norm in _NORMS:
                    factor = (-1) ** m * (
                        float(_factorial_ratio(n, m)) if norm == "unnormalized" else 1.0
                    )
                    neg = _alf(n, -m, at=x, normalization=norm)
                    pos = factor * _alf(n, m, at=x, normalization=norm)
                    worst.add(_rel(neg - pos, neg, pos), f"n={n}, m={m}, {norm}")
        return worst.result("entry point: associated_legendre (all normalizations)")

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import Rational

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in range(1, n + 1):
                    r = Rational(math.factorial(n - m), math.factorial(n + m))
                    yield (
                        f"n={n}, m={m}",
                        _alf(n, -m) - (-1) ** m * r * _alf(n, m),
                    )
                    for norm in _NORMALIZED:
                        yield (
                            f"n={n}, m={m}, {norm}",
                            _alf(n, -m, polar=True, normalization=norm)
                            - (-1) ** m * _alf(n, m, polar=True, normalization=norm),
                        )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_derivative",
    "(1-x^2) dP_n^m/dx = (n+1) x P_n^m - (n-m+1) P_{n+1}^m; sin dP/dtheta = -(1-x^2) dP/dx",
    tol=1e-11,
)
def _alf_derivative() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th = ctx.theta
        s, c = np.sin(th), np.cos(th)
        xi = ctx.x[ctx.interior]
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in _orders(n):
                p, dp = _alf(n, m, at=th, polar=True, diff_n=1)
                up = _alf(n + 1, m, at=th, polar=True)
                terms = (s * dp, -(n - m + 1) * up, (n + 1) * c * p)
                worst.add(_rel(sum(terms), *terms), f"n={n}, m={m} (d/dtheta)")
                p, dp = _alf(n, m, at=xi, diff_n=1, wrt="x")
                up = _alf(n + 1, m, at=xi)
                terms = ((1 - xi**2) * dp, -(n + 1) * xi * p, (n - m + 1) * up)
                worst.add(_rel(sum(terms), *terms), f"n={n}, m={m} (d/dx)")
        return worst.result("entry point: associated_legendre(diff_n=1, wrt='theta'/'x')")

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import cos, sin

        x, th, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    _, dp = _alf(n, m, polar=True, diff_n=1)
                    yield (
                        f"n={n}, m={m} (d/dtheta)",
                        sin(th) * dp
                        - (n - m + 1) * _alf(n + 1, m, polar=True)
                        + (n + 1) * cos(th) * _alf(n, m, polar=True),
                    )
                    p, dpx = _alf(n, m, diff_n=1, wrt="x")
                    yield (
                        f"n={n}, m={m} (d/dx)",
                        (1 - x**2) * dpx - (n + 1) * x * p + (n - m + 1) * _alf(n + 1, m),
                    )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_ode",
    "sin^2 P'' + sin cos P' + (n(n+1) sin^2 - m^2) P = 0 (derivatives in theta)",
    tol=1e-11,
)
def _alf_ode() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th = ctx.theta
        s, c = np.sin(th), np.cos(th)
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in _orders(n):
                p, dp, d2p = _alf(n, m, at=th, polar=True, diff_n=2)
                terms = (s**2 * d2p, s * c * dp, n * (n + 1) * s**2 * p, -(m**2) * p)
                worst.add(_rel(sum(terms), *terms), f"n={n}, m={m}")
        return worst.result("entry point: associated_legendre(diff_n=2)")

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import cos, sin

        _, th, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    p, dp, d2p = _alf(n, m, polar=True, diff_n=2)
                    s, c = sin(th), cos(th)
                    yield (
                        f"n={n}, m={m}",
                        s**2 * d2p + s * c * dp + (n * (n + 1) * s**2 - m**2) * p,
                    )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_derivative_fd",
    "dP/dtheta and d2P/dtheta2 against finite differences of mpmath values",
    tol=1e-11,
    numeric_cap=8,
    symbolic_cap=6,
)
def _alf_derivative_fd() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        import mpmath

        th = ctx.theta[ctx.interior][:4]
        worst = _Worst()
        dps = 50
        with locked_workdps(dps):
            h = mpmath.mpf(10) ** -12
            stencil = [mpmath.mpf(float(t)) + k * h for t in th for k in (-1, 0, 1)]
        for n in range(ctx.n_max + 1):
            for m in sorted({0, 1, -1, n // 2, n, -n} & set(_orders(n))):
                _, dp, d2p = _alf(n, m, at=th, polar=True, diff_n=2)
                values = _alf(n, m, at=stencil, polar=True, backend="mpmath", dps=dps)
                with locked_workdps(dps):
                    v = [values[3 * i : 3 * i + 3] for i in range(th.size)]
                    d1 = np.array([float((a[2] - a[0]) / (2 * h)) for a in v])
                    d2 = np.array([float((a[2] - 2 * a[1] + a[0]) / h**2) for a in v])
                worst.add(_rel(dp - d1, d1, dp), f"n={n}, m={m} (first)")
                worst.add(_rel(d2p - d2, d2, d2p), f"n={n}, m={m} (second)")
        return worst.result(
            f"{th.size} points, step 1e-12 at {dps} digits; entry point: "
            "associated_legendre(diff_n=2) against backend='mpmath'"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import diff

        _, th, _ = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    p, dp, d2p = _alf(n, m, polar=True, diff_n=2)
                    yield f"n={n}, m={m} (first)", dp - diff(p, th)
                    yield f"n={n}, m={m} (second)", d2p - diff(p, th, 2)

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "alf_pole_identity",
    "m P_n^m / sin = [P_{n-1}^{m+1} + (n+m-1)(n+m) P_{n-1}^{m-1}] / 2 (finite at poles)",
    tol=1e-11,
)
def _alf_pole_identity() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th, ph = ctx.theta, ctx.phi
        inner = ctx.interior
        s = np.sin(th)
        worst = _Worst()
        for n in range(1, ctx.n_max + 1):
            low = {m: _alf(n - 1, m, at=th, polar=True) for m in range(-n - 1, n + 2)}
            for m in _orders(n):
                a = 0.5 * low[m + 1]
                b = 0.5 * (n + m - 1) * (n + m) * low[m - 1]
                p = _alf(n, m, at=th, polar=True)
                lhs = m * p[inner] / s[inner]
                worst.add(
                    _rel(lhs - a[inner] - b[inner], lhs, a[inner], b[inner]),
                    f"n={n}, m={m}",
                )
                # surface_gradient: (1/sin) dY/dphi = i N e^{imphi} (a + b), poles included
                factor = _harmonic_factor(n, m, "orthonormal")
                _, got = _surface_gradient(n, m, th, ph)
                want = 1j * factor * np.exp(1j * m * ph) * (a + b)
                worst.add(
                    _rel(got - want, factor * a, factor * b),
                    f"n={n}, m={m} (surface_gradient)",
                )
        return worst.result(
            "entry points: associated_legendre, surface_gradient (poles included)"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import I, diff, sin

        _, th, phi = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(1, n_max + 1):
                for m in _orders(n):
                    rhs = (
                        _alf(n - 1, m + 1, polar=True)
                        + (n + m - 1) * (n + m) * _alf(n - 1, m - 1, polar=True)
                    ) / 2
                    yield f"n={n}, m={m}", m * _alf(n, m, polar=True) - sin(th) * rhs
                    y = _sh(n, m)
                    yield f"n={n}, m={m} (d/dphi)", diff(y, phi) - I * m * y

        return _symbolic(cases())

    return numeric, symbolic


# --- spherical harmonics ---------------------------------------------------------------


@_register("sh_conjugation", "Y_n^{-m} = (-1)^m conj(Y_n^m) (normalized harmonics)")
def _sh_conjugation() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th, ph = ctx.theta, ctx.phi
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in range(1, n + 1):
                for norm in _NORMALIZED:
                    neg = _sh(n, -m, th, ph, normalization=norm)
                    pos = (-1) ** m * np.conj(_sh(n, m, th, ph, normalization=norm))
                    worst.add(_rel(neg - pos, neg, pos), f"n={n}, m={m}, {norm}")
        return worst.result("entry point: spherical_harmonic")

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import conjugate

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in range(1, n + 1):
                    yield f"n={n}, m={m}", _sh(n, -m) - (-1) ** m * conjugate(_sh(n, m))

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "sh_addition_theorem",
    "sum_m Y_n^m(p1) conj(Y_n^m(p2)) = (2n+1)/(4 pi) P_n(cos gamma)",
    symbolic_cap=5,
)
def _sh_addition_theorem() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        from .zonal import addition_theorem_check

        th1, ph1 = ctx.theta, ctx.phi
        th2 = np.arccos(ctx.rng.uniform(-1.0, 1.0, th1.size))
        ph2 = ctx.rng.uniform(0.0, 2 * math.pi, th1.size)
        cos_gamma = np.clip(
            np.cos(th1) * np.cos(th2) + np.sin(th1) * np.sin(th2) * np.cos(ph1 - ph2),
            -1.0,
            1.0,
        )
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            scale = (2 * n + 1) / (4 * math.pi)
            lhs = sum(
                _sh(n, m, th1, ph1) * np.conj(_sh(n, m, th2, ph2)) for m in _orders(n)
            )
            rhs = scale * _legendre(n, at=cos_gamma)
            worst.add(float(np.max(np.abs(lhs - rhs))) / scale, f"n={n}")
            via_all = addition_theorem_check(n, th1, ph1, th2, ph2)
            worst.add(
                float(np.max(np.abs(via_all.lhs - via_all.rhs))) / scale,
                f"n={n} (zonal.addition_theorem_check)",
            )
        return worst.result(
            f"{th1.size} pairs of points, error relative to (2n+1)/(4 pi); entry points: "
            "spherical_harmonic, legendre, zonal.addition_theorem_check "
            "(spherical_harmonic_all)"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import Symbol, conjugate, cos, pi, sin

        x, th, phi = _syms()
        t1, p1 = Symbol("theta1", real=True), Symbol("phi1", real=True)
        t2, p2 = Symbol("theta2", real=True), Symbol("phi2", real=True)
        cos_gamma = cos(t1) * cos(t2) + sin(t1) * sin(t2) * cos(p1 - p2)

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                lhs = 0
                for m in _orders(n):
                    y = _sh(n, m)
                    lhs += y.subs({th: t1, phi: p1}) * conjugate(y.subs({th: t2, phi: p2}))
                rhs = (2 * n + 1) / (4 * pi) * _legendre(n).subs(x, cos_gamma)
                yield f"n={n}", lhs - rhs

        return _symbolic(cases(), [(t1, p1), (t2, p2)])

    return numeric, symbolic


@_register("sh_unsold", "sum_m |Y_n^m|^2 = (2n+1)/(4 pi) (Unsold)")
def _sh_unsold() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        from .zonal import unsold

        th, ph = ctx.theta, ctx.phi
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            scale = (2 * n + 1) / (4 * math.pi)
            total = sum(np.abs(_sh(n, m, th, ph)) ** 2 for m in _orders(n))
            worst.add(float(np.max(np.abs(total - scale))) / scale, f"n={n}")
            via_all = unsold(n, th, ph)
            worst.add(
                float(np.max(np.abs(via_all - scale))) / scale, f"n={n} (zonal.unsold)"
            )
        return worst.result(
            "entry points: spherical_harmonic, zonal.unsold (spherical_harmonic_all)"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import conjugate, pi

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                total = sum(_sh(n, m) * conjugate(_sh(n, m)) for m in _orders(n))
                yield f"n={n}", total - (2 * n + 1) / (4 * pi)

        return _symbolic(cases())

    return numeric, symbolic


def _gram_numeric(ctx: _Ctx, real: bool) -> tuple[float, str]:
    from .quadrature import check_orthogonality, sphere_quadrature

    L = ctx.n_max
    rule = sphere_quadrature(2 * L)
    fun = _real_sh if real else _sh
    values = np.array(
        [fun(n, m, rule.theta, rule.phi) for n in range(L + 1) for m in _orders(n)]
    )
    gram = (np.conj(values) * rule.weights) @ values.T
    rel = np.abs(gram - np.eye(gram.shape[0]))
    i, j = np.unravel_index(int(np.argmax(rel)), rel.shape)
    error = float(rel[i, j])
    report = check_orthogonality(L, real=real)
    name = "real_spherical_harmonic" if real else "spherical_harmonic"
    if report.max_deviation > error:
        return report.max_deviation, (
            f"worst in quadrature.check_orthogonality(L={L}); entry points: {name}, "
            "quadrature.check_orthogonality (spherical_harmonic_all)"
        )
    from .all_degrees import lm_from_index

    return error, (
        f"worst at {lm_from_index(int(i))}, {lm_from_index(int(j))}; rule 'gl' with "
        f"{rule.size} points; entry points: {name}, quadrature.check_orthogonality"
    )


def _gram_symbolic(n_max: int, real: bool) -> tuple[float, str]:
    from sympy import conjugate, pi

    fun = _real_sh if real else _sh
    index = [(n, m) for n in range(n_max + 1) for m in _orders(n)]
    # ∫ conj(f) g dΩ = 2π Σ_k ∫_{-1}^{1} conj(a_k) b_k dt for f = Σ a_k e^{ikφ}, etc.
    series = {key: _fourier_in_phi(fun(*key)) for key in index}

    def cases() -> Iterator[tuple[str, Any]]:
        for a, ka in enumerate(index):
            fa = series[ka]
            for kb in index[a:]:
                fb = series[kb]
                value = (
                    2
                    * pi
                    * sum(
                        (
                            _interval_integral(conjugate(fa[k]) * fb[k])
                            for k in fa
                            if k in fb
                        ),
                        start=0,
                    )
                )
                yield f"{ka}, {kb}", value - (1 if ka == kb else 0)

    return _symbolic(cases())


@_register(
    "sh_orthonormality",
    "int conj(Y_n^m) Y_k^l dOmega = delta_nk delta_ml (quadrature / exact)",
    numeric_cap=24,
    symbolic_cap=5,
)
def _sh_orthonormality() -> tuple[NumericCheck, SymbolicCheck]:
    return (lambda ctx: _gram_numeric(ctx, False)), (lambda n: _gram_symbolic(n, False))


@_register(
    "real_sh_orthonormality",
    "int S_n^m S_k^l dOmega = delta_nk delta_ml (quadrature / exact)",
    numeric_cap=24,
    symbolic_cap=5,
    quick_symbolic_cap=2,
)
def _real_sh_orthonormality() -> tuple[NumericCheck, SymbolicCheck]:
    return (lambda ctx: _gram_numeric(ctx, True)), (lambda n: _gram_symbolic(n, True))


@_register(
    "sh_laplacian",
    "Delta_S Y_n^m = -n(n+1) Y_n^m (theta derivatives of the library, d2/dphi2 = -m^2)",
    tol=1e-11,
    quick_symbolic_cap=2,
)
def _sh_laplacian() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th, ph = ctx.theta, ctx.phi
        s, c = np.sin(th), np.cos(th)
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in _orders(n):
                for real in (False, True):
                    fun = _real_sh if real else _sh
                    y, dy, d2y = fun(n, m, th, ph, diff_n=2)
                    # sin^2 times the Laplacian plus n(n+1) sin^2 Y, finite at the poles
                    terms = (s**2 * d2y, s * c * dy, -(m**2) * y, n * (n + 1) * s**2 * y)
                    kind = "real" if real else "complex"
                    worst.add(_rel(sum(terms), *terms), f"n={n}, m={m} ({kind})")
        return worst.result(
            "entry points: spherical_harmonic(diff_n=2), real_spherical_harmonic(diff_n=2)"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import cos, diff, sin

        _, th, phi = _syms()

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    for fun, kind in ((_sh, "complex"), (_real_sh, "real")):
                        y, dy, d2y = fun(n, m, diff_n=2)
                        s, c = sin(th), cos(th)
                        # sin^2 (Laplacian + n(n+1)) Y, without denominators
                        yield (
                            f"n={n}, m={m} ({kind})",
                            s**2 * d2y
                            + s * c * dy
                            + diff(y, phi, 2)
                            + n * (n + 1) * s**2 * y,
                        )

        return _symbolic(cases())

    return numeric, symbolic


# --- conventions -----------------------------------------------------------------------


def _conventions() -> list[tuple[Norm, bool]]:
    return [(norm, cs) for norm in _NORMS for cs in (False, True)]


@_register(
    "normalization_conversions",
    "normalization factors from their definitions; convert_coefficients preserves f",
    numeric_cap=60,
    symbolic_cap=5,
    quick_numeric_cap=8,
    quick_symbolic_cap=2,
)
def _normalization_conversions() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        from .conventions import convert_coefficients

        th, ph = ctx.theta, ctx.phi
        x = ctx.x
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in _orders(n):
                base = _alf(n, m, at=x)
                base_t = _alf(n, m, at=th, polar=True)
                e = np.exp(1j * m * ph)
                trig = np.cos(m * ph) if m >= 0 else np.sin(-m * ph)
                base_abs = _alf(n, abs(m), at=th, polar=True)
                for norm in _NORMALIZED:
                    got = _alf(n, m, at=x, normalization=norm)
                    want = _legendre_factor(n, m, norm) * base
                    worst.add(_rel(got - want, want), f"n={n}, m={m}, {norm} (P)")
                    got = _sh(n, m, th, ph, normalization=norm)
                    want = _harmonic_factor(n, m, norm) * base_t * e
                    worst.add(_rel(got - want, want), f"n={n}, m={m}, {norm} (Y)")
                    got = _real_sh(n, m, th, ph, normalization=norm)
                    want = _real_factor(n, m, norm) * base_abs * trig
                    worst.add(_rel(got - want, want), f"n={n}, m={m}, {norm} (S)")
        # expansion coefficients: f = sum c F (convention A) = sum c' F' (convention B)
        L = min(ctx.n_max, 6)
        size = (L + 1) ** 2
        for real in (False, True):
            fun = _real_sh if real else _sh
            values = {
                conv: np.array(
                    [
                        fun(n, m, th, ph, normalization=conv[0], csphase=conv[1])
                        for n in range(L + 1)
                        for m in _orders(n)
                    ]
                )
                for conv in _conventions()
            }
            coeffs = ctx.rng.standard_normal(size)
            if not real:
                coeffs = coeffs + 1j * ctx.rng.standard_normal(size)
            for source in _conventions():
                f = coeffs @ values[source]
                scale = np.abs(coeffs) @ np.abs(values[source])
                for target in _conventions():
                    converted = convert_coefficients(
                        coeffs, from_=source, to=target, real=real
                    )
                    g = converted @ values[target]
                    worst.add(
                        _rel(f - g, scale),
                        f"convert_coefficients {source} -> {target}"
                        + (" (real)" if real else ""),
                    )
        return worst.result(
            "entry points: associated_legendre, spherical_harmonic, "
            "real_spherical_harmonic, conventions.convert_coefficients"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import I, Integer, Rational, cos, exp, pi, sin, sqrt

        from .conventions import convert_coefficients

        _, th, phi = _syms()

        def exact_factor(n: int, m: int, norm: str, kind: str) -> Any:
            a = abs(m) if kind == "real" else m
            r = Rational(math.factorial(n - a), math.factorial(n + a))
            two = 1 if m == 0 else 2
            if norm == "unnormalized":
                return Integer(1)
            if kind == "legendre":
                table = {
                    "orthonormal": Rational(2 * n + 1, 2) * r,
                    "4pi": two * (2 * n + 1) * r,
                    "schmidt": two * r,
                }
            elif kind == "complex":
                table = {
                    "orthonormal": (2 * n + 1) * r / (4 * pi),
                    "4pi": (2 * n + 1) * r,
                    "schmidt": r,
                }
            else:
                table = {
                    "orthonormal": two * (2 * n + 1) * r / (4 * pi),
                    "4pi": two * (2 * n + 1) * r,
                    "schmidt": two * r,
                }
            return sqrt(table[norm])

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    p = _alf(n, m, polar=True)
                    pa = _alf(n, abs(m), polar=True)
                    trig = cos(m * phi) if m >= 0 else sin(-m * phi)
                    for norm in _NORMALIZED:
                        yield (
                            f"n={n}, m={m}, {norm} (P)",
                            _alf(n, m, polar=True, normalization=norm)
                            - exact_factor(n, m, norm, "legendre") * p,
                        )
                        yield (
                            f"n={n}, m={m}, {norm} (Y)",
                            _sh(n, m, normalization=norm)
                            - exact_factor(n, m, norm, "complex") * p * exp(I * m * phi),
                        )
                        yield (
                            f"n={n}, m={m}, {norm} (S)",
                            _real_sh(n, m, normalization=norm)
                            - exact_factor(n, m, norm, "real") * pa * trig,
                        )
                    for real in (False, True):
                        fun = _real_sh if real else _sh
                        source: tuple[Norm, bool] = ("orthonormal", False)
                        for target in _conventions():
                            c = convert_coefficients(
                                {(n, m): Integer(1)}, from_=source, to=target, real=real
                            )[(n, m)]
                            yield (
                                f"n={n}, m={m}, -> {target}" + (" (real)" if real else ""),
                                fun(n, m)
                                - c * fun(n, m, normalization=target[0], csphase=target[1]),
                            )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "csphase_relation",
    "f(csphase=True) = (-1)^m f(csphase=False) for P_n^m, Y_n^m and S_n^m",
    tol=0.0,
)
def _csphase_relation() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        th, ph = ctx.theta, ctx.phi
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            for m in _orders(n):
                sign = (-1) ** m
                for label, f in (
                    ("P", lambda n=n, m=m, **kw: _alf(n, m, at=th, polar=True, **kw)),
                    ("Y", lambda n=n, m=m, **kw: _sh(n, m, th, ph, **kw)),
                    ("S", lambda n=n, m=m, **kw: _real_sh(n, m, th, ph, **kw)),
                ):
                    with_cs = f(csphase=True)
                    without = f(csphase=False)
                    worst.add(
                        _rel(with_cs - sign * without, without), f"n={n}, m={m} ({label})"
                    )
        return worst.result(
            "entry points: associated_legendre, spherical_harmonic, real_spherical_harmonic"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for m in _orders(n):
                    sign = (-1) ** m
                    yield (
                        f"n={n}, m={m} (P)",
                        _alf(n, m, csphase=True) - sign * _alf(n, m),
                    )
                    yield f"n={n}, m={m} (Y)", _sh(n, m, csphase=True) - sign * _sh(n, m)
                    yield (
                        f"n={n}, m={m} (S)",
                        _real_sh(n, m, csphase=True) - sign * _real_sh(n, m),
                    )

        return _symbolic(cases())

    return numeric, symbolic


@_register(
    "evaluation_consistency",
    "symbolic vs numeric, polar vs cartesian, scalar vs array, mpmath/sympy vs numpy",
    tol=1e-12,
    numeric_cap=10,
    symbolic_cap=6,
    quick_numeric_cap=6,
)
def _evaluation_consistency() -> tuple[NumericCheck, SymbolicCheck]:
    def numeric(ctx: _Ctx) -> tuple[float, str]:
        import sympy

        x_sym, th_sym, phi_sym = _syms()
        th, ph = ctx.theta, ctx.phi
        x = ctx.x
        # a spread subset of the points for the slow paths (scalar calls, mpmath):
        # with the default points, a pole, theta = 0.05 and two pseudo-random points
        sub = np.array(sorted({0, min(2, th.size - 1), th.size // 2, th.size - 1}))
        worst = _Worst()
        for n in range(ctx.n_max + 1):
            p = _legendre(n, at=x)
            if n <= 8:
                lam = sympy.lambdify(x_sym, _legendre(n), "numpy")
                sym_p = lam(x) * np.ones_like(x)
                worst.add(_deviation(p, sym_p, scale=1.0), f"n={n} (P symbolic)")
            ref = np.array(
                [float(v) for v in _legendre(n, at=x[sub], backend="mpmath", dps=30)]
            )
            worst.add(_deviation(p[sub], ref, scale=1.0), f"n={n} (P mpmath)")
            for m in _orders(n):
                tail = _tail(n, m, th)
                polar = _alf(n, m, at=th, polar=True)
                cart = _alf(n, m, at=x)
                size = np.maximum(np.abs(polar), np.abs(cart))
                scale = float(np.max(size))
                worst.add(
                    _deviation(
                        cart, polar, scale=scale, tail=tail, env=size, kappa=_kappa(m, th)
                    ),
                    f"n={n}, m={m} (polar vs cartesian)",
                )
                scalars = np.array([_alf(n, m, at=float(t), polar=True) for t in th[sub]])
                worst.add(
                    _deviation(
                        scalars,
                        polar[sub],
                        scale=scale,
                        tail=tail[sub],
                        env=np.maximum(np.abs(scalars), np.abs(polar[sub])),
                    ),
                    f"n={n}, m={m} (scalar)",
                )
                y = _sh(n, m, th, ph)
                mp_values = _sh(n, m, th[sub], ph[sub], backend="mpmath", dps=30)
                ref_y = np.array([complex(v) for v in mp_values])
                y_scale = max(float(np.max(np.abs(y))), float(np.max(np.abs(ref_y))))
                worst.add(
                    _deviation(y[sub], ref_y, scale=y_scale, tail=tail[sub]),
                    f"n={n}, m={m} (Y mpmath)",
                )
                if n <= 8:
                    lam = sympy.lambdify((th_sym, phi_sym), _sh(n, m), "numpy")
                    sym = lam(th, ph) * np.ones_like(th)
                    worst.add(
                        _deviation(y, sym, scale=y_scale, tail=tail),
                        f"n={n}, m={m} (Y symbolic)",
                    )
        return worst.result(
            "entry points: legendre, associated_legendre, spherical_harmonic "
            "(numpy, mpmath and symbolic paths)"
        )

    def symbolic(n_max: int) -> tuple[float, str]:
        from sympy import Rational, pi

        x_sym, th_sym, phi_sym = _syms()
        xs = [Rational(1, 3), Rational(-2, 5)]
        ths = [pi / 3, 2 * pi / 5]

        def cases() -> Iterator[tuple[str, Any]]:
            for n in range(n_max + 1):
                for v in xs:
                    yield (
                        f"n={n}, x={v} (P)",
                        _legendre(n, at=v, backend="sympy") - _legendre(n).subs(x_sym, v),
                    )
                for m in _orders(n):
                    expr = _alf(n, m)
                    for v in xs:
                        got = _alf(n, m, at=v, backend="sympy")
                        yield f"n={n}, m={m}, x={v}", got - expr.subs(x_sym, v)
                    y = _sh(n, m)
                    for t in ths:
                        got = _sh(n, m, t, pi / 4, backend="sympy")
                        yield (
                            f"n={n}, m={m}, theta={t} (Y)",
                            got - y.subs({th_sym: t, phi_sym: pi / 4}),
                        )

        return _symbolic(cases())

    return numeric, symbolic


# --------------------------------------------------------------------------------------
# Public API
# --------------------------------------------------------------------------------------


def list_identities() -> tuple[str, ...]:
    """The names of the identities known to :func:`check_identity`.

    Examples:
        >>> names = list_identities()
        >>> "legendre_recurrence" in names and "sh_addition_theorem" in names
        True
    """
    return tuple(_CATALOGUE)


def describe_identity(name: str, /) -> str:
    """The formula checked by an identity (plain ASCII).

    Examples:
        >>> describe_identity("sh_unsold")
        'sum_m |Y_n^m|^2 = (2n+1)/(4 pi) (Unsold)'
    """
    return _lookup(name).formula


def _lookup(name: object) -> _Identity:
    if not isinstance(name, str) or name not in _CATALOGUE:
        raise ValueError(
            f"unknown identity {name!r}; the identities are: {', '.join(_CATALOGUE)}"
        )
    return _CATALOGUE[name]


def _check_tol(tol: object) -> float | None:
    if tol is None:
        return None
    if isinstance(tol, bool) or not isinstance(tol, (int, float, np.floating, np.integer)):
        raise TypeError(f"tol must be a number, got {tol!r}")
    value = float(tol)
    if not value >= 0:
        raise ValueError(f"tol must be non-negative, got {tol!r}")
    return value


def check_identity(
    name: str,
    /,
    *,
    mode: Mode = "numeric",
    n_max: int | None = None,
    points: int | ArrayLike | None = None,
    tol: float | None = None,
    seed: int = 0,
) -> IdentityResult:
    """
    Check one named identity of the library's functions.

    Args:
        name (str): Positional-only. One of :func:`list_identities` (see
            :func:`describe_identity` for the formula).
        mode (str): Keyword-only. ``"numeric"`` (default): evaluate both sides in
            floating point and report the largest relative deviation (see the module
            documentation for the measure). ``"symbolic"``: verify the identity exactly
            on the sympy expressions (error 0.0 when it holds).
        n_max (int, None): Keyword-only. The largest degree checked (every order
            ``|m| <= n`` is included). Default 20 (numeric) or 4 (symbolic). Some
            identities cap it: the quadratures (cost), the finite differences and the
            unnormalized functions (float range); the result reports the degree used.
        points (int, array-like, None): Keyword-only. The number ``N >= 1`` of
            pseudo-random points (default 11, uniform on the sphere), to which the
            poles ``θ = 0, π`` and the near-pole angles ``θ = 0.05, 0.2, π - 0.1`` are
            always added; or an array of polar angles θ in ``[0, π]``, used as given
            (at least one must be away from the poles). The cartesian identities use
            ``x = cos θ`` and the harmonics use pseudo-random azimuths. Ignored in
            symbolic mode.
        tol (float, None): Keyword-only. The tolerance; default the identity's own
            (about ``1e-12``; 0 for the identities that must hold exactly in floating
            point) and 0 in symbolic mode.
        seed (int): Keyword-only. Seed of the pseudo-random points (default 0).

    Returns:
        An :class:`IdentityResult`. An exception raised by the library during the check
        is caught and reported as a failure (with ``max_error = inf``).

    Raises:
        ValueError: For an unknown name or mode, ``n_max < 0`` or invalid points.
        TypeError: For a non-integer ``n_max`` or ``seed``, a non-numeric ``tol`` or
            boolean points.

    Examples:
        >>> check_identity("alf_negative_order", n_max=6).passed
        True
        >>> r = check_identity("sh_conjugation", mode="symbolic", n_max=2)
        >>> r.max_error, r.tol, r.passed
        (0.0, 0.0, True)
    """
    identity = _lookup(name)
    if mode not in _MODES:
        raise ValueError(f"mode must be 'numeric' or 'symbolic', got {mode!r}")
    requested = _DEFAULT_N[mode] if n_max is None else as_int(n_max, "n_max")
    if requested < 0:
        raise ValueError(f"n_max must be non-negative, got {requested}")
    cap = identity.numeric_cap if mode == "numeric" else identity.symbolic_cap
    degree = min(requested, cap)
    user_tol = _check_tol(tol)
    tolerance = (
        user_tol if user_tol is not None else (identity.tol if mode == "numeric" else 0.0)
    )
    seed = as_int(seed, "seed")
    rng = np.random.default_rng(seed)
    theta = _theta_points(points, rng)
    start = time.perf_counter()
    try:
        if mode == "numeric":
            phi = rng.uniform(0.0, 2 * math.pi, theta.size)
            error, details = identity.numeric(_Ctx(degree, theta, phi, rng))
        else:
            error, details = identity.symbolic(degree)
    except Exception as exc:  # noqa: BLE001 - a crash of the library is a failure
        error, details = math.inf, f"raised {type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - start
    if degree < requested:
        details += f" (n_max capped at {degree})"
    passed = bool(error <= tolerance)
    return IdentityResult(
        name, mode, float(error), tolerance, passed, details, degree, elapsed
    )


def _scipy_special() -> Any:
    try:
        import scipy.special as special
    except ImportError:
        raise ImportError(
            'compare_with_scipy needs scipy >= 1.15: pip install "polyharmonics[scipy]"'
        ) from None
    if not hasattr(special, "sph_harm_y") or not hasattr(special, "assoc_legendre_p"):
        raise ImportError(
            "compare_with_scipy needs scipy >= 1.15 (sph_harm_y and assoc_legendre_p)"
        )
    return special


def _scipy_version() -> tuple[int, ...]:
    import scipy

    parts = []
    for piece in str(getattr(scipy, "__version__", "0")).split(".")[:2]:
        digits = "".join(ch for ch in piece if ch.isdigit())
        parts.append(int(digits) if digits else 0)
    return tuple(parts)


def _first(values: Any) -> np.ndarray:
    """scipy's ``*_p`` functions may return the derivatives too; keep the values."""
    arr = np.asarray(values)
    return arr[0] if arr.ndim > 1 else arr


def _scipy_normalized_alf(special: Any, n: int, m: int, x: np.ndarray) -> np.ndarray:
    """scipy's ``assoc_legendre_p(n, m, x, norm=True)``, right at ``x = ±1``.

    SciPy 1.15 to 1.17 return the unnormalized values at ``x = ±1`` when
    ``norm=True`` (fixed in 1.18). There the exact values are known: 0 for ``m != 0``
    and ``(±1)^n sqrt((2n+1)/2)`` for ``m = 0``, so they replace scipy's.
    """
    values = np.array(_first(special.assoc_legendre_p(n, m, x, norm=True)), dtype=float)
    if _scipy_version() < (1, 18):
        ends = np.abs(x) == 1.0
        if np.any(ends):
            exact = math.sqrt((2 * n + 1) / 2) if m == 0 else 0.0
            values[ends] = exact * np.sign(x[ends]) ** n
    return values


def _scipy_reference(
    special: Any, function: str, n: int, m: int, th: np.ndarray, ph: np.ndarray, norm: str
) -> tuple[np.ndarray, np.ndarray, bool]:
    """The library's function from scipy: ``(-1)^m`` times scipy, renormalized.

    scipy includes the Condon-Shortley phase for every ``m``; the library does not.
    The normalized functions are built from scipy's normalized ones
    (``assoc_legendre_p(..., norm=True)`` and ``sph_harm_y``) times the ratio of the
    normalization factors, written from their definitions (see :func:`_factor`), in
    which the factorials cancel; the unnormalized ones from
    ``assoc_legendre_p(..., norm=False)``, which overflows (to ``inf``) where the
    function itself does.

    Returns ``(value, envelope, from_x)``: ``envelope`` is the size of the function at
    each point regardless of the azimuth (``|P|`` times the factor), and ``from_x``
    tells whether scipy evaluated it from ``x = cos θ`` (rather than from θ).
    """
    x = np.cos(th)
    if function == "legendre":
        value = _first(special.legendre_p(n, x))
        return value, np.abs(value), True
    a = abs(m) if function == "real_spherical_harmonic" else m
    sign = -1.0 if a % 2 else 1.0
    if function == "associated_legendre" or norm == "unnormalized":
        if norm == "unnormalized":
            p = sign * _first(special.assoc_legendre_p(n, a, x))
        else:
            ratio = _factor("legendre", n, m, norm, relative_to="orthonormal")
            p = sign * ratio * _scipy_normalized_alf(special, n, m, x)
        if function == "associated_legendre":
            return p, np.abs(p), True
        if function == "spherical_harmonic":
            return p * np.exp(1j * m * ph), np.abs(p), True
        trig = np.cos(m * ph) if m >= 0 else np.sin(a * ph)
        return p * trig, np.abs(p), True
    kind = "complex" if function == "spherical_harmonic" else "real"
    ratio = _factor(kind, n, m, norm, relative_to="orthonormal")
    y = sign * np.asarray(special.sph_harm_y(n, a, th, ph))
    if function == "spherical_harmonic":
        return ratio * y, ratio * np.abs(y), False
    # real harmonics from the complex orthonormal ones: S = sqrt2 Re Y^m (m > 0), Y^0,
    # sqrt2 Im Y^{|m|} (m < 0), with Y = (-1)^m Y_scipy
    if m == 0:
        return ratio * y.real, ratio * np.abs(y), False
    base = math.sqrt(2) * (y.real if m > 0 else y.imag)
    return ratio * base, ratio * math.sqrt(2) * np.abs(y), False


def _scipy_cases(function: str, n_max: int, norms: Sequence[str]) -> Iterator[tuple]:
    for n in range(n_max + 1):
        if function == "legendre":
            yield n, 0, "unnormalized"
            continue
        for m in _orders(n):
            for norm in norms:
                yield n, m, norm


def _library_values(
    function: str, n: int, m: int, norm: str, th: np.ndarray, ph: np.ndarray
) -> list[tuple[Any, str, bool]]:
    """The library's values compared with scipy: ``(values, label, cartesian)``."""
    x = np.cos(th)
    if function == "legendre":
        return [
            (_legendre(n, at=x), f"n={n}", True),
            (_legendre(n, at=th, polar=True), f"n={n} (polar)", False),
        ]
    where = f"n={n}, m={m}, {norm}"
    if function == "associated_legendre":
        return [
            (_alf(n, m, at=x, normalization=norm), where, True),
            (_alf(n, m, at=th, polar=True, normalization=norm), f"{where} (polar)", False),
        ]
    if function == "spherical_harmonic":
        return [(_sh(n, m, th, ph, normalization=norm), where, False)]
    return [(_real_sh(n, m, th, ph, normalization=norm), where, False)]


def compare_with_scipy(
    *,
    n_max: int = 20,
    points: int | ArrayLike | None = None,
    normalizations: Sequence[str] = _NORMS,
    tol: float = 1e-12,
    seed: int = 0,
) -> tuple[IdentityResult, ...]:
    """
    Compare the library with ``scipy.special`` (with the phase corrected).

    The values of :func:`~polyharmonics.legendre`,
    :func:`~polyharmonics.associated_legendre`,
    :func:`~polyharmonics.spherical_harmonic` and
    :func:`~polyharmonics.real_spherical_harmonic` are compared with
    ``scipy.special.legendre_p``, ``assoc_legendre_p`` and ``sph_harm_y`` (SciPy >=
    1.15), multiplied by ``(-1)^m`` (scipy includes the Condon-Shortley phase) and by
    the ratios of the normalization factors written from their definitions (both
    cartesian ``x = cos θ`` and polar evaluation are used). The error of each degree,
    order and normalization is the measure described in the module documentation: the
    largest deviation relative to the size of the function (the largest reference value
    over the points and a fixed grid of 64 polar angles), and the pointwise relative
    error in the tail of ``P_n^m`` near the poles. With SciPy < 1.17, whose
    ``assoc_legendre_p`` has the wrong sign at ``x = -1``, the point ``θ = π`` is left
    out. SciPy 1.15 to 1.17 return unnormalized values at ``x = ±1`` with
    ``norm=True``; there the exact endpoint values are used instead.

    Args:
        n_max (int): Keyword-only. The largest degree (default 20). Points where scipy's
            unnormalized values overflow (for large degrees, where the function itself
            exceeds the float range) are skipped; the details say how many cases were
            skipped entirely.
        points (int, array-like, None): Keyword-only. As in :func:`check_identity`.
        normalizations (sequence of str): Keyword-only. The normalizations compared
            (default all four).
        tol (float): Keyword-only. The tolerance (default ``1e-12``).
        seed (int): Keyword-only. Seed of the pseudo-random points.

    Returns:
        Four :class:`IdentityResult` named ``"scipy:legendre"``,
        ``"scipy:associated_legendre"``, ``"scipy:spherical_harmonic"`` and
        ``"scipy:real_spherical_harmonic"`` (mode ``"scipy"``). An exception raised by
        the library is reported as a failure (``max_error = inf``); one raised by scipy
        propagates.

    Raises:
        ImportError: If SciPy (>= 1.15) is not installed.
        ValueError: For ``n_max < 0``, an unknown normalization or invalid points.

    Examples:
        >>> results = compare_with_scipy(n_max=4)  # doctest: +SKIP
        >>> all(results)  # doctest: +SKIP
        True
    """
    special = _scipy_special()
    n_max = as_int(n_max, "n_max")
    if n_max < 0:
        raise ValueError(f"n_max must be non-negative, got {n_max}")
    tolerance = _check_tol(tol)
    assert tolerance is not None
    rng = np.random.default_rng(as_int(seed, "seed"))
    th = _theta_points(points, rng)
    if _scipy_version() < (1, 17):
        # scipy < 1.17 returns the wrong sign for assoc_legendre_p at x = -1
        th = th[th != math.pi]
        if th.size == 0:
            raise ValueError("no points left (scipy < 1.17 is wrong at theta = pi)")
    ph = rng.uniform(0.0, 2 * math.pi, th.size)
    norms = [str(v) for v in normalizations]
    for norm in norms:
        if norm not in _NORMS:
            raise ValueError(f"unknown normalization {norm!r}; expected one of {_NORMS}")
    # the references are also evaluated on the anchors, for the size of the function
    k = th.size
    th_all = np.concatenate([th, _ANCHORS])
    ph_all = np.concatenate([ph, np.zeros(_ANCHORS.size)])
    results = []
    for function in (
        "legendre",
        "associated_legendre",
        "spherical_harmonic",
        "real_spherical_harmonic",
    ):
        worst = _Worst()
        skipped = 0
        crash = ""
        start = time.perf_counter()
        for n, m, norm in _scipy_cases(function, n_max, norms):
            value, env, from_x = _scipy_reference(
                special, function, n, m, th_all, ph_all, norm
            )
            ref, size = value[:k], env[:k]
            finite = np.isfinite(ref) & np.isfinite(size)
            if not np.any(finite):
                skipped += 1
                continue
            sizes = env[np.isfinite(env)]
            scale = float(np.max(sizes)) if sizes.size else 0.0
            if function == "legendre":
                scale = max(scale, 1.0)  # |P_n| <= P_n(1) = 1
            tail = _tail(n, m, th)[finite]
            kappa = _kappa(m, th)[finite]
            try:
                library = _library_values(function, n, m, norm, th, ph)
            except Exception as exc:  # noqa: BLE001 - a crash of the library is a failure
                crash = f"raised {type(exc).__name__}: {exc} (at n={n}, m={m}, {norm})"
                break
            for got, where, cartesian in library:
                error = _deviation(
                    np.asarray(got)[finite],
                    ref[finite],
                    scale=scale,
                    tail=tail,
                    env=size[finite],
                    kappa=kappa if (from_x or cartesian) else None,
                )
                worst.add(error, where)
        if crash:
            error, details = math.inf, crash
        else:
            extra = f"{th.size} points; scipy times (-1)^m"
            if skipped:
                extra += f"; {skipped} cases skipped (scipy overflows)"
            error, details = worst.result(extra)
        elapsed = time.perf_counter() - start
        results.append(
            IdentityResult(
                f"scipy:{function}",
                "scipy",
                error,
                tolerance,
                bool(error <= tolerance),
                details,
                n_max,
                elapsed,
            )
        )
    return tuple(results)


def _mpmath_reference(
    function: str, n: int, m: int, th: np.ndarray, ph: np.ndarray
) -> np.ndarray:
    """mpmath's ``legendre``, ``legenp`` (``type=2``) or ``spherharm`` times ``(-1)^m``.

    ``legenp`` is singular at ``x = ±1`` for ``m != 0`` (it returns ``±inf`` or
    ``nan``); the known pole values ``P_n^m(±1) = 0`` are used there. A failure of
    mpmath (its hypergeometric series may not converge near ``x = -1``) is re-raised as
    a RuntimeError naming the case.
    """
    import mpmath

    sign = -1 if m % 2 else 1
    x = np.cos(th)
    x[th == 0.0] = 1.0
    x[th == math.pi] = -1.0
    try:
        if function == "legendre":
            return np.array([float(mpmath.legendre(n, v)) for v in x])
        if function == "associated_legendre":
            return np.array(
                [
                    (
                        float(v**n if m == 0 else 0.0)
                        if abs(v) == 1.0
                        else sign * float(mpmath.legenp(n, m, v, type=2))
                    )
                    for v in x
                ]
            )
        return np.array(
            [
                sign * complex(mpmath.spherharm(n, m, t, p))
                for t, p in zip(th, ph, strict=True)
            ]
        )
    except Exception as exc:
        raise RuntimeError(
            f"the mpmath reference ({function}, n={n}, m={m}) failed: "
            f"{type(exc).__name__}: {exc}; choose points in 0.2 <= theta <= 2.6"
        ) from exc


def compare_with_mpmath(
    *,
    n_max: int = 10,
    points: int | ArrayLike | None = 6,
    tol: float = 1e-13,
    seed: int = 0,
) -> tuple[IdentityResult, ...]:
    """
    Compare the library with ``mpmath.legendre``, ``mpmath.legenp`` and
    ``mpmath.spherharm`` directly (times ``(-1)^m``, since mpmath includes the
    Condon-Shortley phase).

    mpmath's hypergeometric series are slow near ``x = -1`` and at large degrees, so
    the pseudo-random points are kept in ``0.2 <= θ <= 2.6`` and the default degree is
    small. ``legenp`` is singular at the poles, where the known values
    ``P_n^m(±1) = 0`` (``m != 0``) are used instead. The error measure is that of
    :func:`compare_with_scipy`, with the size of the function taken over the points and
    four fixed polar angles in ``[0.3, 2.5]``.

    Args:
        n_max (int): Keyword-only. The largest degree (default 10).
        points (int, array-like, None): Keyword-only. The number of pseudo-random
            points in ``0.2 <= θ <= 2.6`` (default 6), or an array of polar angles as
            in :func:`check_identity` (poles allowed).
        tol (float): Keyword-only. The tolerance (default ``1e-13``).
        seed (int): Keyword-only. Seed of the pseudo-random points.

    Returns:
        Three :class:`IdentityResult` named ``"mpmath:legendre"``,
        ``"mpmath:associated_legendre"`` and ``"mpmath:spherical_harmonic"`` (mode
        ``"mpmath"``). An exception raised by the library is reported as a failure.

    Raises:
        ValueError: For ``n_max < 0`` or invalid points.
        RuntimeError: If mpmath fails to evaluate a reference value.
    """

    n_max = as_int(n_max, "n_max")
    if n_max < 0:
        raise ValueError(f"n_max must be non-negative, got {n_max}")
    tolerance = _check_tol(tol)
    assert tolerance is not None
    rng = np.random.default_rng(as_int(seed, "seed"))
    if isinstance(points, (bool, np.bool_)):
        raise TypeError("points must be a count or an array of polar angles, got a bool")
    if points is None or isinstance(points, (int, np.integer)):
        count = 6 if points is None else int(points)
        if count < 1:
            raise ValueError(f"points must be at least 1, got {count}")
        th = rng.uniform(0.2, 2.6, count)
    else:
        th = _theta_points(points, rng)
    ph = rng.uniform(0.0, 2 * math.pi, th.size)
    x = np.cos(th)
    k = th.size
    th_all = np.concatenate([th, _MP_ANCHORS])
    ph_all = np.concatenate([ph, np.zeros(_MP_ANCHORS.size)])
    results = []
    with locked_workdps(30):
        for function in ("legendre", "associated_legendre", "spherical_harmonic"):
            worst = _Worst()
            crash = ""
            start = time.perf_counter()
            for n in range(n_max + 1):
                for m in [0] if function == "legendre" else _orders(n):
                    value = _mpmath_reference(function, n, m, th_all, ph_all)
                    ref, size = value[:k], np.abs(value)
                    scale = float(np.max(size))
                    if function == "legendre":
                        scale = max(scale, 1.0)  # |P_n| <= P_n(1) = 1
                    try:
                        if function == "legendre":
                            got = _legendre(n, at=x)
                        elif function == "associated_legendre":
                            got = _alf(n, m, at=x)
                        else:
                            got = _sh(n, m, th, ph)
                    except Exception as exc:  # noqa: BLE001 - a library crash fails
                        crash = f"raised {type(exc).__name__}: {exc} (at n={n}, m={m})"
                        break
                    error = _deviation(got, ref, scale=scale, tail=_tail(n, m, th))
                    worst.add(
                        error, f"n={n}" if function == "legendre" else f"n={n}, m={m}"
                    )
                if crash:
                    break
            if crash:
                error, details = math.inf, crash
            else:
                error, details = worst.result(f"{th.size} points; mpmath with (-1)^m")
            elapsed = time.perf_counter() - start
            results.append(
                IdentityResult(
                    f"mpmath:{function}",
                    "mpmath",
                    error,
                    tolerance,
                    bool(error <= tolerance),
                    details,
                    n_max,
                    elapsed,
                )
            )
    return tuple(results)


def selfcheck(
    *,
    quick: bool = True,
    symbolic: bool = True,
    numeric: bool = True,
    n_max: int | None = None,
    scipy: bool | Literal["auto"] = "auto",
    deep: bool = False,
    identities: Iterable[str] | None = None,
    callback: Callable[[IdentityResult], None] | None = None,
) -> SelfcheckReport:
    """
    Run the catalogue of identities and return a report.

    Args:
        quick (bool): Keyword-only. Quick mode (default, about 10 s once the modules
            are imported): numeric checks up to degree 10 and symbolic ones up to
            degree 2, with lower degrees for the most expensive checks (the
            normalization conversions, the evaluation-path consistency and the
            symbolic Laplacian). With False: degrees 40 and 6 (capped per identity, see
            :func:`check_identity`), one to two minutes.
        symbolic (bool): Keyword-only. Run the symbolic (exact) checks.
        numeric (bool): Keyword-only. Run the numeric checks.
        n_max (int, None): Keyword-only. Override the largest degree of the numeric
            checks (the symbolic ones use ``min(n_max, 8)``, further capped per
            identity).
        scipy (bool, "auto"): Keyword-only. Also run :func:`compare_with_scipy`
            (four more rows): ``"auto"`` (default) when SciPy >= 1.15 is installed,
            True to require it (an ImportError otherwise), False to skip it.
        deep (bool): Keyword-only. Also run :func:`compare_with_mpmath`.
        identities (iterable of str, None): Keyword-only. Run only these identities
            (default all, see :func:`list_identities`).
        callback (callable, None): Keyword-only. Called with each
            :class:`IdentityResult` as soon as it is available (for progress output).

    Returns:
        A :class:`SelfcheckReport`; ``bool(report)`` is True when every check passed and
        ``report.exit_code`` is the matching process exit status.

    Raises:
        ValueError: For an unknown identity, an invalid ``scipy`` or ``n_max``, or when
            nothing would be checked (for example ``numeric=False, symbolic=False``
            without the scipy or mpmath comparisons, or ``identities=[]`` with SciPy
            missing), so that an empty run is never reported as a success.
        ImportError: With ``scipy=True`` if SciPy (>= 1.15) is not installed.

    Examples:
        >>> report = selfcheck(identities=["legendre_endpoints"], scipy=False)
        >>> report.passed, report.failed, bool(report)
        (2, 0, True)
    """
    if scipy is not True and scipy is not False and scipy != "auto":
        raise ValueError(f"scipy must be True, False or 'auto', got {scipy!r}")
    names = list_identities() if identities is None else tuple(identities)
    for name in names:
        _lookup(name)
    if n_max is None:
        degrees = dict(_QUICK_N if quick else _FULL_N)
    else:
        value = as_int(n_max, "n_max")
        degrees = {"numeric": value, "symbolic": min(value, 8)}
    modes = [m for m, on in (("numeric", numeric), ("symbolic", symbolic)) if on]
    start = time.perf_counter()
    results: list[IdentityResult] = []

    def record(result: IdentityResult) -> None:
        results.append(result)
        if callback is not None:
            callback(result)

    for name in names:
        identity = _CATALOGUE[name]
        for mode in modes:
            degree = degrees[mode]
            if quick and n_max is None:
                cap = (
                    identity.quick_numeric_cap
                    if mode == "numeric"
                    else identity.quick_symbolic_cap
                )
                degree = min(degree, cap)
            record(check_identity(name, mode=mode, n_max=degree))  # type: ignore[arg-type]
    if scipy is True or scipy == "auto":
        try:
            _scipy_special()
        except ImportError:
            if scipy is True:
                raise
        else:
            for result in compare_with_scipy(n_max=degrees["numeric"]):
                record(result)
    if deep:
        for result in compare_with_mpmath(n_max=min(degrees["numeric"], 10)):
            record(result)
    if not results:
        raise ValueError(
            "nothing to check: no identities with numeric or symbolic mode selected, "
            "and neither the scipy nor the mpmath comparison ran"
        )
    return SelfcheckReport(
        tuple(results), time.perf_counter() - start, _environment(), bool(quick)
    )
