"""Spherical harmonic expansions: analysis, synthesis and power spectra.

A function on the sphere of degree (band limit) ``L`` is a finite series

``f(θ, φ) = Σ_{n=0}^{L} Σ_{m=-n}^{n} c_nm F_nm(θ, φ)``

where ``F_nm`` are the spherical harmonics of the library in a given convention: the
complex :func:`~polyharmonics.spherical_harmonic` or the real
:func:`~polyharmonics.real_spherical_harmonic`, with any ``normalization`` and
``csphase`` (see :mod:`polyharmonics.conventions`). This module is a readable
reference implementation, not a competitor of pyshtools, healpy or ducc0.

Coefficients
    :class:`SHCoeffs` holds the coefficients in the packed layout of
    :mod:`polyharmonics.all_degrees` (``c_nm`` at ``n*n + n + m``) together with their
    convention. It evaluates the series (:meth:`SHCoeffs.evaluate`, with
    :func:`~polyharmonics.synthesize`), converts between conventions and between the
    complex and real bases (:meth:`SHCoeffs.convert`), truncates, rotates
    (:meth:`SHCoeffs.rotate`, with :func:`~polyharmonics.rotations.rotate_coefficients`)
    and supports ``+``, ``-`` and multiplication by scalars.

Analysis
    :func:`sh_expand` computes the coefficients of a function (a callable, a sympy
    expression or its samples) by quadrature on a grid of
    :func:`expansion_grid` (by default ``L + 1`` Gauss-Legendre nodes in ``cos θ``
    times ``2L + 1`` equispaced azimuths): an FFT in φ followed by a Gauss sum in θ.
    The rule integrates exactly every spherical polynomial of degree ``<= 2L``, so the
    coefficients of a function of degree ``<= L`` are exact up to rounding. Components
    of higher degree are *aliased* onto the lower ones (the sampling theorem: ``2L + 1``
    azimuths only resolve ``|m| <= L``): sample a function of degree ``L' > L`` on the
    grid of degree ``L'`` and then truncate. Scattered data can be fitted by least
    squares (``method="lstsq"``, with optional Tikhonov regularization).

    :func:`sh_expand_symbolic` computes exact coefficients by integration with sympy
    (fast for polynomials in ``cos θ``, ``sin θ``, ``cos φ`` and ``sin φ``).

Synthesis
    :func:`sh_synthesize` evaluates a series on the grid of :func:`expansion_grid`, so
    that ``sh_expand(sh_synthesize(c), c.L)`` returns ``c``; on product grids it uses
    an inverse FFT in φ (cost ``O(L³)``), elsewhere
    :func:`~polyharmonics.synthesize`, which evaluates a series at any points.

Power spectrum
    :func:`power_spectrum` returns, for every degree, the energy
    ``S_n = ∫ |f_n|² dΩ`` of the component ``f_n = Σ_m c_nm F_nm`` of degree ``n``.
    It does not depend on the convention: it is ``Σ_m |c_nm|²`` for orthonormal
    harmonics (complex or real), ``4π Σ_m |c_nm|²`` for ``"4pi"`` and
    ``4π/(2n+1) Σ_m |c_nm|²`` for ``"schmidt"``. Parseval's theorem reads
    ``∫ |f|² dΩ = Σ_n S_n``. With ``mean=True`` the spectrum is divided by 4π (the
    mean square ``(1/4π) ∫ |f_n|² dΩ``, the convention of pyshtools, equal to
    ``Σ_m |c_nm|²`` for ``"4pi"`` coefficients). :func:`cross_spectrum` is the same
    for ``∫ f_n conj(g_n) dΩ``.

Complex and real bases
    With the library's conventions (orthonormal, without the Condon-Shortley phase),
    ``S_n^m = (Y_n^m + (-1)^m Y_n^{-m})/sqrt(2)`` and
    ``S_n^{-m} = (Y_n^m - (-1)^m Y_n^{-m})/(i sqrt(2))`` for ``m > 0``, so the
    coefficients ``a`` (complex basis) and ``b`` (real basis) are related by the
    unitary transformation

    ``b_m = (a_m + (-1)^m a_{-m})/sqrt(2)``, ``b_{-m} = i (a_m - (-1)^m a_{-m})/sqrt(2)``,

    ``a_m = (b_m - i b_{-m})/sqrt(2)``, ``a_{-m} = (-1)^m (b_m + i b_{-m})/sqrt(2)``

    and ``b_0 = a_0``. A real function has real ``b`` and ``a_{-m} = (-1)^m conj(a_m)``.
    Other conventions are converted to this one first (with
    :func:`~polyharmonics.convert_coefficients`) and back afterwards.

References: Driscoll & Healy 1994 (Adv. Appl. Math. 15); pyshtools (``SHExpandGLQ``,
``SHExpandDH``, ``SHExpandLSQ``, ``spectrum``); Wieczorek & Meschede 2018 (G-cubed 19).
"""

from __future__ import annotations

import math
import numbers
import warnings
from typing import (
    Any,
    Callable,
    Iterator,
    Literal,
    Mapping,
    SupportsIndex,
    Union,
    cast,
    get_args,
)

import numpy as np
from numpy.typing import ArrayLike, NDArray

from ._validation import as_bool, as_int
from .conventions import (
    Norm,
    check_csphase,
    check_normalization,
    check_real,
    convert_coefficients,
)
from .quadrature import SphereQuadrature, sphere_grid, sphere_quadrature

__all__ = [
    "ExpansionRule",
    "SHCoeffs",
    "expansion_grid",
    "sh_expand",
    "sh_expand_symbolic",
    "sh_synthesize",
    "power_spectrum",
    "cross_spectrum",
]

#: Named quadrature rules of :func:`sh_expand` and :func:`expansion_grid`.
ExpansionRule = Literal["gl", "dh", "equiangular", "lebedev"]
_RULES: tuple[str, ...] = get_args(ExpansionRule)
_PRODUCT_RULES = ("gl", "dh", "equiangular")
_METHODS = ("quadrature", "lstsq")
_PER = ("degree", "lm", "order")
_PARTS = ("real", "imag", "abs")
_SQRT2 = math.sqrt(2.0)
_ORTHO: tuple[Norm, bool] = ("orthonormal", False)
#: Bound on the number of harmonic values held at once (``(L+1)² x chunk``).
_CHUNK_VALUES = 4_000_000

_Coeffs = Union["SHCoeffs", Mapping[tuple[int, int], object], ArrayLike]


# --- validation -------------------------------------------------------------------------


def _check_degree(L: object, name: str = "L") -> int:
    value = as_int(L, name)
    if value < 0:
        raise ValueError(f"{name} must be greater than or equal to 0, got {value}")
    return value


def _check_choice(value: object, name: str, choices: tuple[str, ...]) -> str:
    if not isinstance(value, str) or value not in choices:
        raise ValueError(
            f"{name} must be one of {', '.join(map(repr, choices))}, got {value!r}"
        )
    return value


def _check_packed(array: np.ndarray, name: str = "coeffs") -> int:
    """Validate a one-dimensional packed array and return its degree."""
    if array.dtype.kind not in "iufc":
        raise TypeError(f"{name} must be a numeric array or a {{(n, m): c}} mapping")
    if array.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional, got shape {array.shape}")
    size = array.shape[0]
    degree = math.isqrt(size) - 1
    if size == 0 or (degree + 1) ** 2 != size:
        raise ValueError(f"the length of {name} must be (L+1)^2, got {size}")
    return degree


def _check_key(key: object) -> tuple[int, int]:
    if not isinstance(key, tuple) or len(key) != 2:
        raise TypeError(f"the keys must be (n, m) tuples, got {key!r}")
    n = as_int(key[0], "n")
    m = as_int(key[1], "m")
    if n < 0 or abs(m) > n:
        raise ValueError(f"the order must satisfy |m| <= n, got n={n}, m={m}")
    return n, m


def _as_complex(value: object, key: object) -> complex:
    try:
        return complex(cast(Any, value))
    except (TypeError, ValueError):
        raise TypeError(
            f"the coefficients must be numbers, got {value!r} for {key!r}"
        ) from None


def _pack_mapping(coeffs: Mapping[Any, object], L: int | None) -> np.ndarray:
    items = [(_check_key(key), _as_complex(value, key)) for key, value in coeffs.items()]
    if L is None:
        if not items:
            raise ValueError("an empty mapping needs L")
        L = max(n for (n, _), _ in items)
    is_complex = any(value.imag != 0 for _, value in items)
    packed = np.zeros((L + 1) ** 2, dtype=complex if is_complex else float)
    for (n, m), value in items:
        if n > L:
            raise ValueError(f"the coefficient {(n, m)} has degree greater than L={L}")
        packed[n * n + n + m] += value if is_complex else value.real
    return packed


def _resize(array: np.ndarray, L: int) -> np.ndarray:
    """Truncate or zero-pad a packed array to degree ``L``."""
    size = (L + 1) ** 2
    if array.shape[0] >= size:
        return array[:size].copy()
    out = np.zeros(size, dtype=array.dtype)
    out[: array.shape[0]] = array
    return out


_ROUNDING = 64 * np.finfo(float).eps


def _negligible_imag(array: np.ndarray, scale: np.ndarray) -> bool:
    """True if every imaginary part is rounding relative to its own ``scale`` entry."""
    return bool(np.all(np.abs(array.imag) <= _ROUNDING * scale))


def _real_basis_if_real(b: np.ndarray) -> np.ndarray:
    """Real-basis coefficients mixed from the complex basis: drop the imaginary part
    if the function is real-valued.

    The test is structural and local: the imaginary parts of ``b_m`` and ``b_{-m}``
    must be rounding relative to the size of that pair (they come from the same
    ``a_m``, ``a_{-m}``), and that of ``b_0`` relative to ``|b_0|``. A coefficient
    that is genuinely complex keeps the whole array complex, however small it is
    compared to the other coefficients.
    """
    if b.dtype.kind != "c":
        return b
    L = math.isqrt(b.shape[0]) - 1
    pos, neg, _ = _mixing_indices(L)
    scale = np.abs(b)
    pair = np.maximum(scale[pos], scale[neg])
    scale[pos] = pair
    scale[neg] = pair
    if _negligible_imag(b, scale):
        return np.ascontiguousarray(b.real)
    return b


def _is_real_function(ortho: np.ndarray, real: bool) -> bool:
    """True if orthonormal no-phase coefficients describe a real-valued function.

    In the real basis every coefficient must be real (an imaginary part below rounding
    of its own entry is accepted); in the complex basis
    ``a_{-m} = (-1)^m conj(a_m)`` must hold pair by pair.
    """
    if ortho.dtype.kind != "c":
        return real
    if real:
        return _negligible_imag(ortho, np.abs(ortho))
    return _real_basis_if_real(_complex_to_real_basis(ortho)).dtype.kind != "c"


# --- complex <-> real basis -------------------------------------------------------------


def _mixing_indices(L: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Packed indices of ``(n, m)`` and ``(n, -m)`` for ``m >= 1``, and ``(-1)^m``."""
    pos: list[int] = []
    neg: list[int] = []
    sign: list[float] = []
    for n in range(1, L + 1):
        base = n * n + n
        for m in range(1, n + 1):
            pos.append(base + m)
            neg.append(base - m)
            sign.append(-1.0 if m % 2 else 1.0)
    return np.array(pos, dtype=int), np.array(neg, dtype=int), np.array(sign)


def _complex_to_real_basis(a: np.ndarray) -> np.ndarray:
    """Orthonormal no-phase coefficients: complex basis -> real basis (complex dtype)."""
    L = math.isqrt(a.shape[0]) - 1
    pos, neg, sign = _mixing_indices(L)
    a = a.astype(complex)
    b = a.copy()
    ap, am = a[pos], sign * a[neg]
    b[pos] = (ap + am) / _SQRT2
    b[neg] = 1j * (ap - am) / _SQRT2
    return b


def _real_to_complex_basis(b: np.ndarray) -> np.ndarray:
    """Orthonormal no-phase coefficients: real basis -> complex basis."""
    L = math.isqrt(b.shape[0]) - 1
    pos, neg, sign = _mixing_indices(L)
    b = b.astype(complex)
    a = b.copy()
    bp, bm = b[pos], b[neg]
    a[pos] = (bp - 1j * bm) / _SQRT2
    a[neg] = sign * (bp + 1j * bm) / _SQRT2
    return a


def _to_ortho(array: np.ndarray, normalization: Norm, csphase: bool, real: bool) -> Any:
    if normalization == "orthonormal" and not csphase:
        return array
    return convert_coefficients(array, from_=(normalization, csphase), to=_ORTHO, real=real)


def _from_ortho(array: np.ndarray, normalization: Norm, csphase: bool, real: bool) -> Any:
    if normalization == "orthonormal" and not csphase:
        return array
    return convert_coefficients(array, from_=_ORTHO, to=(normalization, csphase), real=real)


# --- the coefficient container ----------------------------------------------------------


class SHCoeffs:
    """Coefficients of a spherical harmonic expansion and their convention.

    ``f(θ, φ) = Σ_{n<=L} Σ_m c_nm F_nm(θ, φ)``, where ``F_nm`` is
    :func:`~polyharmonics.spherical_harmonic` (or
    :func:`~polyharmonics.real_spherical_harmonic` if ``real``) with the given
    ``csphase`` and ``normalization``.

    The coefficients are stored in packed layout, ``c_nm`` at ``n*n + n + m``
    (:func:`~polyharmonics.lm_index`), in a read-only ``float64`` or ``complex128``
    array (:attr:`array`; :meth:`to_array` returns a writable copy). The objects are
    immutable: every method returns a new :class:`SHCoeffs`.

    Args:
        coeffs: Positional-only. A one-dimensional packed array of length ``(L+1)²``
            or a mapping ``{(n, m): c_nm}`` (missing coefficients are 0; sympy numbers
            are converted to floats).
        L (int, None): Keyword-only. The degree: the coefficients are truncated or
            zero-padded to it. Defaults to the degree of ``coeffs``.
        real (bool): Keyword-only. The coefficients are those of the real harmonics.
        csphase (bool): Keyword-only. The harmonics include the Condon-Shortley phase.
        normalization (Norm): Keyword-only. ``"orthonormal"`` (default), ``"4pi"``,
            ``"schmidt"`` or ``"unnormalized"``.

    Indexing:
        ``c[n, m]`` is the coefficient ``c_nm`` (a Python ``float`` or ``complex``) and
        ``c[n]`` a copy of the ``2n + 1`` coefficients of degree ``n`` (``m = -n..n``).
        ``n > L`` raises ``IndexError``.

    Arithmetic:
        ``c + d`` and ``c - d`` convert ``d`` to the convention of ``c`` and zero-pad
        the shorter one; ``-c``, ``k * c``, ``c * k`` and ``c / k`` accept any real or
        complex scalar ``k``. ``==`` compares the conventions and the values exactly;
        use :meth:`allclose` for a tolerance.

    Examples:
        >>> c = SHCoeffs({(1, 0): 2.0, (2, -1): 1.0})
        >>> c
        SHCoeffs(L=2, real=False, csphase=False, normalization='orthonormal', dtype=float64)
        >>> c[1, 0], c[1]
        (2.0, array([0., 2., 0.]))
        >>> round(c.evaluate(0.0, 0.0).real, 12)  # 2 Y_1^0 at the north pole
        0.977205023806
        >>> d = c.convert(normalization="4pi")
        >>> round(d[1, 0], 12)  # 2 Y_1^0 = 2/sqrt(4π) Y_1^0(4π)
        0.564189583548
        >>> (c - d.convert(normalization="orthonormal")).allclose(SHCoeffs.zeros(2))
        True
    """

    __slots__ = ("_array", "_real", "_csphase", "_normalization")
    __hash__ = None  # type: ignore[assignment]
    # Make numpy defer to the operators of this class: ``np.float64(2) * c`` calls
    # ``c.__rmul__`` (instead of converting ``c`` to an array with ``__array__``) and
    # ``ndarray + c`` raises TypeError.
    __array_ufunc__ = None

    def __init__(
        self,
        coeffs: Mapping[tuple[int, int], object] | ArrayLike,
        /,
        *,
        L: SupportsIndex | None = None,
        real: bool = False,
        csphase: bool = False,
        normalization: Norm = "orthonormal",
    ) -> None:
        degree = None if L is None else _check_degree(L)
        if isinstance(coeffs, SHCoeffs):
            raise TypeError(
                "coeffs is already an SHCoeffs: use its convert() or truncate() methods"
            )
        if isinstance(coeffs, Mapping):
            array = _pack_mapping(coeffs, degree)
        else:
            array = np.asarray(coeffs)
            _check_packed(array)
            array = array.astype(complex if array.dtype.kind == "c" else float)
            if degree is not None:
                array = _resize(array, degree)
            else:
                array = array.copy()
        array.flags.writeable = False
        self._array: np.ndarray = array
        self._real = check_real(real)
        self._csphase = check_csphase(csphase)
        self._normalization: Norm = check_normalization(normalization)

    @classmethod
    def _new(
        cls, array: np.ndarray, real: bool, csphase: bool, normalization: Norm
    ) -> SHCoeffs:
        obj = cls.__new__(cls)
        array = np.array(array, dtype=complex if array.dtype.kind == "c" else float)
        array.flags.writeable = False
        obj._array = array
        obj._real = real
        obj._csphase = csphase
        obj._normalization = normalization
        return obj

    @classmethod
    def zeros(
        cls,
        L: SupportsIndex,
        /,
        *,
        real: bool = False,
        csphase: bool = False,
        normalization: Norm = "orthonormal",
        dtype: type = float,
    ) -> SHCoeffs:
        """The zero expansion of degree ``L`` (``dtype`` ``float`` or ``complex``)."""
        degree = _check_degree(L)
        return cls(
            np.zeros((degree + 1) ** 2, dtype=dtype),
            real=real,
            csphase=csphase,
            normalization=normalization,
        )

    @classmethod
    def from_dict(
        cls,
        coeffs: Mapping[tuple[int, int], object],
        /,
        *,
        L: SupportsIndex | None = None,
        real: bool = False,
        csphase: bool = False,
        normalization: Norm = "orthonormal",
    ) -> SHCoeffs:
        """Build the coefficients from a mapping ``{(n, m): c_nm}``.

        Missing coefficients are 0 and sympy numbers are converted to floats (for
        example the result of :func:`sh_expand_symbolic`).

        Examples:
            >>> SHCoeffs.from_dict({(1, 1): 1j}, L=2).to_dict()[(1, 1)]
            1j
        """
        if not isinstance(coeffs, Mapping):
            raise TypeError(f"coeffs must be a mapping, got {type(coeffs).__name__}")
        return cls(coeffs, L=L, real=real, csphase=csphase, normalization=normalization)

    # --- attributes ---------------------------------------------------------------------

    @property
    def array(self) -> NDArray[Any]:
        """The packed coefficients (read-only view)."""
        return self._array

    @property
    def L(self) -> int:
        """The degree (band limit)."""
        return math.isqrt(self._array.shape[0]) - 1

    @property
    def real(self) -> bool:
        """True for coefficients of the real harmonics."""
        return self._real

    @property
    def csphase(self) -> bool:
        """True if the harmonics include the Condon-Shortley phase."""
        return self._csphase

    @property
    def normalization(self) -> Norm:
        """The normalization of the harmonics."""
        return self._normalization

    @property
    def dtype(self) -> np.dtype[Any]:
        """``float64`` or ``complex128``."""
        return self._array.dtype

    @property
    def size(self) -> int:
        """The number of coefficients, ``(L+1)²``."""
        return int(self._array.shape[0])

    def _convention(self) -> tuple[bool, bool, Norm]:
        return self._real, self._csphase, self._normalization

    def to_array(self) -> NDArray[Any]:
        """A writable copy of the packed coefficients."""
        return self._array.copy()

    def __array__(self, dtype: Any = None, copy: bool | None = None) -> np.ndarray:
        return np.array(self._array, dtype=dtype, copy=True)

    def to_dict(self, *, nonzero: bool = False) -> dict[tuple[int, int], complex | float]:
        """The coefficients as ``{(n, m): c_nm}``, with every ``(n, m)`` up to ``L``.

        Args:
            nonzero (bool): Keyword-only. Leave out the zero coefficients.

        Examples:
            >>> SHCoeffs([1.0, 0.0, 2.0, 0.0]).to_dict(nonzero=True)
            {(0, 0): 1.0, (1, 0): 2.0}
        """
        nonzero = as_bool(nonzero, "nonzero")
        cast_value: Callable[[Any], complex | float] = (
            complex if self._array.dtype.kind == "c" else float
        )
        out: dict[tuple[int, int], complex | float] = {}
        for i, value in enumerate(self._array):
            if nonzero and value == 0:
                continue
            n = math.isqrt(i)
            out[(n, i - n * n - n)] = cast_value(value)
        return out

    def items(self) -> Iterator[tuple[tuple[int, int], complex | float]]:
        """Iterate over ``((n, m), c_nm)`` in packed order."""
        return iter(self.to_dict().items())

    def __getitem__(self, key: object) -> Any:
        if isinstance(key, tuple):
            n, m = _check_key(key)
            if n > self.L:
                raise IndexError(f"degree {n} is greater than L={self.L}")
            value = self._array[n * n + n + m]
            return complex(value) if self._array.dtype.kind == "c" else float(value)
        n = as_int(key, "n")
        if n < 0 or n > self.L:
            raise IndexError(f"the degree must be in [0, {self.L}], got {n}")
        return self._array[n * n : (n + 1) ** 2].copy()

    def __repr__(self) -> str:
        return (
            f"SHCoeffs(L={self.L}, real={self._real}, csphase={self._csphase}, "
            f"normalization={self._normalization!r}, dtype={self._array.dtype})"
        )

    # --- conversions --------------------------------------------------------------------

    def convert(
        self,
        *,
        normalization: Norm | None = None,
        csphase: bool | None = None,
        real: bool | None = None,
    ) -> SHCoeffs:
        """The same function in another convention (None keeps the current value).

        The normalization and the phase are converted with
        :func:`~polyharmonics.convert_coefficients`; the complex and real bases are
        mixed as described in :mod:`polyharmonics.expansion`. The coefficients of a
        real function in the real basis are real (an imaginary part that is only
        rounding is dropped); in the complex basis they are always complex.

        Examples:
            >>> c = SHCoeffs({(1, 1): 1.0, (1, -1): -1.0})  # Y_1^1 - Y_1^-1, real
            >>> d = c.convert(real=True)  # = sqrt(2) S_1^1
            >>> {k: round(v, 12) for k, v in d.to_dict(nonzero=True).items()}
            {(1, 1): 1.414213562373}
        """
        target_real = self._real if real is None else check_real(real)
        target_cs = self._csphase if csphase is None else check_csphase(csphase)
        target_norm = (
            self._normalization
            if normalization is None
            else check_normalization(normalization)
        )
        if (target_real, target_cs, target_norm) == self._convention():
            return self
        if target_real == self._real:
            converted = convert_coefficients(
                self._array,
                from_=(self._normalization, self._csphase),
                to=(target_norm, target_cs),
                real=self._real,
            )
            return SHCoeffs._new(np.asarray(converted), target_real, target_cs, target_norm)
        ortho = np.asarray(
            _to_ortho(self._array, self._normalization, self._csphase, self._real)
        )
        if target_real:
            mixed = _real_basis_if_real(_complex_to_real_basis(ortho))
        else:
            mixed = _real_to_complex_basis(ortho)
        out = np.asarray(_from_ortho(mixed, target_norm, target_cs, target_real))
        return SHCoeffs._new(out, target_real, target_cs, target_norm)

    def truncate(self, L: SupportsIndex, /) -> SHCoeffs:
        """The expansion up to degree ``L`` (zero-padded if ``L`` exceeds the degree).

        Examples:
            >>> SHCoeffs([1.0, 2.0, 3.0, 4.0]).truncate(0).to_array()
            array([1.])
        """
        degree = _check_degree(L)
        return SHCoeffs._new(_resize(self._array, degree), *self._convention())

    def allclose(
        self, other: SHCoeffs, /, *, rtol: float = 1e-10, atol: float = 1e-12
    ) -> bool:
        """True if ``other`` (converted to this convention) has close coefficients."""
        if not isinstance(other, SHCoeffs):
            raise TypeError(f"other must be an SHCoeffs, got {type(other).__name__}")
        theirs = other.convert(
            normalization=self._normalization, csphase=self._csphase, real=self._real
        )
        L = max(self.L, other.L)
        return bool(
            np.allclose(
                _resize(self._array, L), _resize(theirs._array, L), rtol=rtol, atol=atol
            )
        )

    # --- arithmetic ---------------------------------------------------------------------

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, SHCoeffs):
            return NotImplemented
        return self._convention() == other._convention() and bool(
            np.array_equal(self._array, other._array)
        )

    def _combine(self, other: object, sign: float) -> SHCoeffs:
        if not isinstance(other, SHCoeffs):
            return NotImplemented
        theirs = other.convert(
            normalization=self._normalization, csphase=self._csphase, real=self._real
        )
        L = max(self.L, theirs.L)
        result = _resize(self._array, L) + sign * _resize(theirs._array, L)
        return SHCoeffs._new(result, *self._convention())

    def __add__(self, other: object) -> SHCoeffs:
        return self._combine(other, 1.0)

    def __sub__(self, other: object) -> SHCoeffs:
        return self._combine(other, -1.0)

    def __neg__(self) -> SHCoeffs:
        return SHCoeffs._new(-self._array, *self._convention())

    def __pos__(self) -> SHCoeffs:
        return self

    def __mul__(self, other: object) -> SHCoeffs:
        if isinstance(other, (bool, np.bool_)) or not isinstance(other, numbers.Number):
            return NotImplemented
        return SHCoeffs._new(self._array * cast(Any, other), *self._convention())

    __rmul__ = __mul__

    def __truediv__(self, other: object) -> SHCoeffs:
        if isinstance(other, (bool, np.bool_)) or not isinstance(other, numbers.Number):
            return NotImplemented
        return SHCoeffs._new(self._array / cast(Any, other), *self._convention())

    # --- evaluation, spectra, rotation --------------------------------------------------

    def evaluate(
        self,
        th: ArrayLike | None = None,
        phi: ArrayLike | None = None,
        *,
        theta: ArrayLike | None = None,
    ) -> Any:
        """The value of the series at the given angles (see
        :func:`~polyharmonics.synthesize`).

        Returns a ``complex`` (``float`` for real harmonics with real coefficients)
        for scalar angles, or an array with the broadcast shape of the angles.
        Calling the object, ``c(th, phi)``, is the same.

        Examples:
            >>> import numpy as np
            >>> c = SHCoeffs({(0, 0): np.sqrt(4 * np.pi)}, real=True)  # f = 1
            >>> c.evaluate(np.array([0.5, 1.0]), 0.3)
            array([1., 1.])
        """
        from .all_degrees import synthesize

        return cast(Any, synthesize)(
            self._array,
            th,
            phi,
            theta=theta,
            real=self._real,
            csphase=self._csphase,
            normalization=self._normalization,
        )

    __call__ = evaluate

    def power_spectrum(
        self, *, per: Literal["degree", "lm", "order"] = "degree", mean: bool = False
    ) -> NDArray[np.float64]:
        """The power spectrum; see :func:`power_spectrum`."""
        return power_spectrum(self, per=per, mean=mean)

    def cross_spectrum(
        self,
        other: SHCoeffs,
        /,
        *,
        per: Literal["degree", "lm"] = "degree",
        mean: bool = False,
    ) -> NDArray[Any]:
        """The cross spectrum with ``other``; see :func:`cross_spectrum`."""
        return cross_spectrum(self, other, per=per, mean=mean)

    def rotate(self, alpha: float, beta: float, gamma: float) -> SHCoeffs:
        """The coefficients of the rotated function ``f(R⁻¹ r)``.

        ``R = R_z(α) R_y(β) R_z(γ)`` (active, z-y-z Euler angles); see
        :func:`~polyharmonics.rotations.rotate_coefficients`. The degree and the
        convention are kept and the spectrum is invariant.

        Examples:
            >>> import numpy as np
            >>> c = SHCoeffs({(1, 0): 1.0}, real=True)  # ∝ z
            >>> np.round(c.rotate(0.0, np.pi / 2, 0.0).to_array(), 12) + 0.0  # ∝ x
            array([0., 0., 0., 1.])
        """
        from .rotations import rotate_coefficients

        rotated = rotate_coefficients(
            self._array,
            alpha,
            beta,
            gamma,
            real=self._real,
            csphase=self._csphase,
            normalization=self._normalization,
        )
        return SHCoeffs._new(np.asarray(rotated), *self._convention())

    def plot(
        self,
        *,
        part: Literal["real", "imag", "abs"] = "real",
        resolution: int = 100,
        projection: str | None = "mollweide",
        cmap: Any = None,
        colorbar: bool = True,
        title: str | None = None,
        ax: Any = None,
    ) -> Any:
        """Draw the function as a map of the sphere with matplotlib.

        The longitude is ``φ`` in ``[-π, π]`` and the latitude ``π/2 - θ``; the
        series is evaluated at the centres of a ``resolution x 2 resolution`` grid.

        Args:
            part (str): Keyword-only. ``"real"``, ``"imag"`` or ``"abs"``.
            resolution (int): Keyword-only. The number of latitudes (>= 2).
            projection (str, None): Keyword-only. A matplotlib projection
                (``"mollweide"``, ``"hammer"``, ``"aitoff"``, ``"lambert"``) or None
                for a plain longitude-latitude plot. Ignored if ``ax`` is given.
            cmap: Keyword-only. A matplotlib colormap (default ``"coolwarm"``, or
                ``"viridis"`` for ``part="abs"``).
            colorbar (bool): Keyword-only. Add a colorbar.
            title (str, None): Keyword-only. The title.
            ax: Keyword-only. The matplotlib axes to draw on.

        Returns:
            The matplotlib figure.

        Raises:
            ImportError: If matplotlib is not installed
                (``pip install "polyharmonics[plot]"``).
        """
        try:
            import matplotlib.pyplot as plt
        except ImportError as exc:
            raise ImportError(
                "matplotlib is required for SHCoeffs.plot. Install it with: "
                'pip install "polyharmonics[plot]"'
            ) from exc
        part = cast(Any, _check_choice(part, "part", _PARTS))
        res = as_int(resolution, "resolution")
        if res < 2:
            raise ValueError(f"resolution must be at least 2, got {res}")
        lat_edges = np.linspace(np.pi / 2, -np.pi / 2, res + 1)
        lon_edges = np.linspace(-np.pi, np.pi, 2 * res + 1)
        lat = (lat_edges[:-1] + lat_edges[1:]) / 2
        lon = (lon_edges[:-1] + lon_edges[1:]) / 2
        th_grid, phi_grid = np.meshgrid(np.pi / 2 - lat, lon, indexing="ij")
        values = np.asarray(self.evaluate(th_grid, phi_grid))
        ops: dict[str, Callable[[np.ndarray], np.ndarray]] = {
            "real": np.real,
            "imag": np.imag,
            "abs": np.abs,
        }
        data = ops[part](values)
        if ax is None:
            fig = plt.figure()
            ax = fig.add_subplot(projection=projection)
        else:
            fig = ax.figure
        if cmap is None:
            cmap = "viridis" if part == "abs" else "coolwarm"
        vmax = float(np.max(np.abs(data), initial=0.0)) or 1.0
        limits = (0.0, vmax) if part == "abs" else (-vmax, vmax)
        mesh = ax.pcolormesh(
            lon_edges, lat_edges, data, cmap=cmap, vmin=limits[0], vmax=limits[1]
        )
        if colorbar:
            fig.colorbar(mesh, ax=ax, orientation="horizontal", shrink=0.6)
        ax.set_title(
            title
            if title is not None
            else f"{part} part, L={self.L}"
            if part != "abs"
            else f"|f|, L={self.L}"
        )
        return fig


def _as_shcoeffs(
    coeffs: _Coeffs,
    real: bool | None,
    csphase: bool | None,
    normalization: Norm | None,
    name: str = "coeffs",
) -> SHCoeffs:
    """An :class:`SHCoeffs` from an object or from an array/mapping and a convention."""
    if isinstance(coeffs, SHCoeffs):
        if real is not None or csphase is not None or normalization is not None:
            raise TypeError(
                f"{name} is an SHCoeffs, which carries its own convention: do not pass "
                "real, csphase or normalization (use its convert() method)"
            )
        return coeffs
    return SHCoeffs(
        cast(Any, coeffs),
        real=False if real is None else real,
        csphase=False if csphase is None else csphase,
        normalization="orthonormal" if normalization is None else normalization,
    )


# --- grids and analysis -----------------------------------------------------------------


def expansion_grid(L: SupportsIndex, /, *, rule: ExpansionRule = "gl") -> SphereQuadrature:
    """The quadrature grid on which :func:`sh_expand` samples a function of degree L.

    The rule integrates exactly every spherical polynomial of degree ``<= 2L``:

    * ``"gl"`` (default): ``L + 1`` Gauss-Legendre nodes in ``cos θ`` times ``2L + 1``
      azimuths; a meshgrid of shape ``(L+1, 2L+1)`` (see
      :func:`~polyharmonics.quadrature.sphere_grid`).
    * ``"dh"``: the Driscoll-Healy equiangular grid, shape ``(2L+2, 2L+2)``.
    * ``"equiangular"``: Fejér's midpoint rule in θ, shape ``(2L+1, 2L+1)``.
    * ``"lebedev"``: the Lebedev-Laikov rule of degree ``>= 2L`` (flat arrays, about
      ``(2L+1)²/3`` points; ``L <= 15`` without SciPy, ``L <= 65`` with it).

    Examples:
        >>> theta, phi, weights = expansion_grid(3)
        >>> theta.shape
        (4, 7)
        >>> expansion_grid(3, rule="lebedev").size  # order 7
        26
    """
    degree = _check_degree(L)
    rule = cast(Any, _check_choice(rule, "rule", _RULES))
    if rule == "lebedev":
        return sphere_quadrature(2 * degree, rule="lebedev")
    return sphere_grid(degree, kind=rule)


def _is_product_grid(grid: SphereQuadrature) -> bool:
    """True for a meshgrid with constant θ and weights along axis 1 and equispaced
    azimuths ``φ_k = 2π k / N`` (the FFT path of :func:`sh_expand`)."""
    theta, phi, weights = grid.theta, grid.phi, grid.weights
    if theta.ndim != 2 or phi.shape != theta.shape or weights.shape != theta.shape:
        return False
    n_phi = theta.shape[1]
    expected = 2.0 * math.pi * np.arange(n_phi) / n_phi
    return bool(
        np.all(theta == theta[:, :1])
        and np.allclose(phi, expected[np.newaxis, :], rtol=0.0, atol=1e-12)
        and np.allclose(weights, weights[:, :1], rtol=1e-12, atol=0.0)
    )


def _sample(f: Any, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """Values of a callable or sympy expression at the points (broadcast to them)."""
    from sympy import Basic

    if isinstance(f, Basic):
        f = _lambdify_expression(f)
    values = np.asarray(f(theta, phi))
    if values.dtype.kind not in "iufc":
        raise TypeError("f must return real or complex numbers")
    try:
        return np.broadcast_to(values, theta.shape)
    except ValueError:
        raise ValueError(
            f"f returned shape {values.shape}, not broadcastable to the points "
            f"{theta.shape}"
        ) from None


def _lambdify_expression(expr: Any) -> Callable[[np.ndarray, np.ndarray], Any]:
    from sympy import cos, lambdify

    from .symbols import phi as PHI
    from .symbols import th as TH
    from .symbols import x as X

    expr = expr.subs(X, cos(TH))
    extra = expr.free_symbols - {TH, PHI}
    if extra:
        names = ", ".join(sorted(map(str, extra)))
        raise ValueError(
            f"the expression may only depend on th and phi (and x = cos th), got {names}"
        )
    return cast(Callable[[np.ndarray, np.ndarray], Any], lambdify((TH, PHI), expr, "numpy"))


def _analysis_product(values: np.ndarray, grid: SphereQuadrature, L: int) -> np.ndarray:
    """Orthonormal complex coefficients by FFT in φ and a weighted sum in θ."""
    from .all_degrees import associated_legendre_all

    n_theta, n_phi = grid.theta.shape
    theta = grid.theta[:, 0]
    weights = grid.weights[:, 0]
    # F[j, k] = Σ_l f(θ_j, φ_l) e^{-i k φ_l}: the order m sits at column m mod N_φ.
    fourier = np.fft.fft(values, axis=1) * weights[:, np.newaxis]
    orders = np.concatenate([np.arange(-n, n + 1) for n in range(L + 1)])
    columns = np.mod(orders, n_phi)
    size = (L + 1) ** 2
    result = np.zeros(size, dtype=complex)
    chunk = max(1, _CHUNK_VALUES // size)
    scale = 1.0 / math.sqrt(2.0 * math.pi)
    for start in range(0, n_theta, chunk):
        stop = min(start + chunk, n_theta)
        # Y_n^m(θ, 0) = P̄_n^m(cos θ)/sqrt(2π) with the [-1, 1]-orthonormal P̄.
        legendre = associated_legendre_all(
            L, at=theta[start:stop], polar=True, normalization="orthonormal"
        )
        block = fourier[start:stop][:, columns]  # (rows, size)
        result += scale * np.einsum("ij,ji->i", legendre, block)
    return result


def _synthesis_product(coeffs: np.ndarray, grid: SphereQuadrature) -> np.ndarray:
    """Values of orthonormal complex coefficients on a product grid (inverse FFT in φ).

    The mirror of :func:`_analysis_product`: for every θ row,
    ``g_m(θ_j) = Σ_n c_nm P̄_n^m(cos θ_j)/sqrt(2π)`` is placed at column ``m mod N_φ``
    (orders that alias onto the same column are added, which is exact at the
    azimuths ``2π k/N_φ``) and ``f(θ_j, φ_k) = Σ_col g_col e^{i col φ_k}`` is
    ``N_φ`` times the inverse FFT. Cost ``O(L³)`` instead of ``O(L⁴)``.
    """
    from .all_degrees import associated_legendre_all

    L = math.isqrt(coeffs.shape[0]) - 1
    n_theta, n_phi = grid.theta.shape
    theta = grid.theta[:, 0]
    orders = np.concatenate([np.arange(-n, n + 1) for n in range(L + 1)])
    columns = np.mod(orders, n_phi)
    # Group the packed indices by column so that one reduceat sums over n.
    order = np.argsort(columns, kind="stable")
    sorted_columns = columns[order]
    targets, starts = np.unique(sorted_columns, return_index=True)
    weighted = coeffs[order] / math.sqrt(2.0 * math.pi)
    size = coeffs.shape[0]
    fourier = np.zeros((n_theta, n_phi), dtype=complex)
    chunk = max(1, _CHUNK_VALUES // size)
    for start in range(0, n_theta, chunk):
        stop = min(start + chunk, n_theta)
        legendre = associated_legendre_all(
            L, at=theta[start:stop], polar=True, normalization="orthonormal"
        )
        terms = legendre[order].T * weighted  # (rows, size), sorted by column
        fourier[start:stop, targets] = np.add.reduceat(terms, starts, axis=1)
    return np.fft.ifft(fourier, axis=1) * n_phi


def _analysis_scattered(values: np.ndarray, grid: SphereQuadrature, L: int) -> np.ndarray:
    """Orthonormal complex coefficients ``Σ_i w_i f_i conj(Y(θ_i, φ_i))``."""
    from .all_degrees import spherical_harmonic_all

    theta = grid.theta.ravel()
    phi = grid.phi.ravel()
    weighted = (values.ravel() * grid.weights.ravel()).astype(complex)
    size = (L + 1) ** 2
    result = np.zeros(size, dtype=complex)
    chunk = max(1, _CHUNK_VALUES // size)
    for start in range(0, theta.size, chunk):
        stop = min(start + chunk, theta.size)
        harmonics = spherical_harmonic_all(L, theta[start:stop], phi[start:stop])
        result += np.conj(harmonics) @ weighted[start:stop]
    return result


def _least_squares(
    values: np.ndarray, theta: np.ndarray, phi: np.ndarray, L: int, real: bool, reg: float
) -> np.ndarray:
    """Orthonormal coefficients (real basis if ``real``) minimizing
    ``||A c - f||² + reg ||c||²``."""
    from .all_degrees import spherical_harmonic_all

    design = np.asarray(spherical_harmonic_all(L, theta, phi, real=real)).T
    rhs = values
    if reg > 0.0:
        size = design.shape[1]
        design = np.vstack([design, math.sqrt(reg) * np.eye(size)])
        rhs = np.concatenate([values, np.zeros(size, dtype=values.dtype)])
    solution, *_ = np.linalg.lstsq(design, rhs, rcond=None)
    return np.asarray(solution)


def sh_expand(
    f: Callable[[np.ndarray, np.ndarray], Any] | ArrayLike | Any,
    /,
    L: SupportsIndex,
    *,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    rule: ExpansionRule | SphereQuadrature = "gl",
    th: ArrayLike | None = None,
    phi: ArrayLike | None = None,
    theta: ArrayLike | None = None,
    method: Literal["quadrature", "lstsq"] | None = None,
    reg: float = 0.0,
) -> SHCoeffs:
    """
    Spherical harmonic coefficients of a function, up to degree ``L``.

    ``c_nm = ∫ f conj(F_nm) dΩ / ∫ |F_nm|² dΩ`` for the harmonics ``F_nm`` of the
    chosen convention, computed by quadrature (``method="quadrature"``, the default)
    or by least squares on scattered points (``method="lstsq"``).

    Quadrature
        ``f`` is sampled on ``rule`` (by default the grid of :func:`expansion_grid`),
        which integrates exactly every spherical polynomial of degree ``<= 2L``: the
        coefficients of a function of degree ``<= L`` are exact up to rounding. On a
        tensor-product grid with equispaced azimuths the φ-integrals are an FFT and the
        θ-integrals a weighted sum with the normalized associated Legendre functions
        (cost ``O(L³)``); on other rules (Lebedev, or any
        :class:`~polyharmonics.quadrature.SphereQuadrature`) the sum runs over the
        points. Components of degree ``> L`` are *aliased* onto lower degrees: to
        expand a function of degree ``L'`` up to ``L < L'``, sample it on the grid of
        degree ``L'``, expand to ``L'`` and :meth:`~SHCoeffs.truncate`, or pass
        ``rule=expansion_grid(L')`` (exact for ``n <= L`` since ``L + L' <= 2L'``).

    Least squares
        ``f`` is sampled at the points ``th``, ``phi`` (or at the points of ``rule``)
        and the coefficients minimize ``Σ_i |f_i - Σ c_nm F_nm(θ_i, φ_i)|²
        + reg Σ |c_nm|²`` (``reg`` acts on the orthonormal coefficients; ``reg > 0``
        is Tikhonov regularization). The problem is well posed with at least
        ``(L+1)²`` well spread points; with fewer, the minimum-norm solution is
        returned.

    Args:
        f: Positional-only. A vectorized callable ``f(theta, phi)``, a sympy expression
            in :data:`~polyharmonics.symbols.th` and :data:`~polyharmonics.symbols.phi`
            (and ``x = cos θ``), or the samples of ``f``: an array with the shape of
            the grid of ``rule`` (``expansion_grid(L, rule=rule).theta.shape``), or of
            the points ``th``, ``phi``.
        L (int): Positional-only. The maximum degree of the expansion (>= 0).
        real (bool): Keyword-only. Coefficients of the real harmonics.
        csphase (bool): Keyword-only. Harmonics with the Condon-Shortley phase.
        normalization (Norm): Keyword-only. ``"orthonormal"`` (default), ``"4pi"``,
            ``"schmidt"`` or ``"unnormalized"``.
        rule (str, SphereQuadrature): Keyword-only. ``"gl"`` (default), ``"dh"``,
            ``"equiangular"``, ``"lebedev"`` (see :func:`expansion_grid`) or a rule
            (a warning is emitted if its degree of exactness is below ``2L``).
        th, phi (array-like, None): Keyword-only. Scattered sample points for
            ``method="lstsq"`` (the default method when they are given).
        theta (array-like, None): Keyword-only. Alias of ``th``.
        method (str, None): Keyword-only. ``"quadrature"`` or ``"lstsq"``. Defaults to
            ``"lstsq"`` if points are given and to ``"quadrature"`` otherwise.
        reg (float): Keyword-only. The Tikhonov parameter of ``"lstsq"`` (>= 0).

    Returns:
        An :class:`SHCoeffs` of degree ``L`` in the requested convention. Its
        coefficients are real for real harmonics and a real-valued ``f`` and complex
        otherwise.

    Raises:
        ValueError: For samples whose shape does not match the grid or the points, a
            negative ``reg``, or an unknown rule or method.
        TypeError: If both ``th`` and ``theta`` are given, or only one angle.

    Examples:
        ``cos θ = sqrt(4π/3) Y_1^0``:

        >>> import numpy as np
        >>> c = sh_expand(lambda t, p: np.cos(t), 2)
        >>> round(c[1, 0].real, 12), round(float(np.sqrt(4 * np.pi / 3)), 12)
        (2.046653415893, 2.046653415893)
        >>> float(np.max(np.abs(c.to_array() - c.to_array()[2] * (np.arange(9) == 2))))
        0.0

        Samples on the Driscoll-Healy grid, real harmonics with the 4π normalization:

        >>> theta, phi, _ = expansion_grid(3, rule="dh")
        >>> samples = np.sin(theta) ** 2 * np.cos(2 * phi)
        >>> c = sh_expand(samples, 3, rule="dh", real=True, normalization="4pi")
        >>> {k: round(v, 12) for k, v in c.to_dict().items() if abs(v) > 1e-12}
        {(2, 2): 0.516397779494}
    """
    degree = _check_degree(L)
    real = check_real(real)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    if th is not None and theta is not None:
        raise TypeError("give th or theta, not both")
    th = theta if th is None else th
    if (th is None) != (phi is None):
        raise TypeError("the scattered points need both th (or theta) and phi")
    points_given = th is not None
    method_: str = "lstsq" if method is None and points_given else (method or "quadrature")
    method_ = _check_choice(method_, "method", _METHODS)
    if isinstance(reg, (bool, np.bool_)) or not isinstance(reg, numbers.Real):
        raise TypeError(f"reg must be a real number, got {reg!r}")
    reg_ = float(reg)
    if not reg_ >= 0.0:
        raise ValueError(f"reg must be greater than or equal to 0, got {reg!r}")
    if method_ == "quadrature" and (points_given or reg_ != 0.0):
        raise ValueError(
            'th, phi and reg are only accepted by method="lstsq" (use rule= for '
            "another quadrature)"
        )

    if points_given:
        th_arr, phi_arr = np.broadcast_arrays(
            np.asarray(th, dtype=float), np.asarray(phi, dtype=float)
        )
        grid = SphereQuadrature(th_arr, phi_arr, np.ones(th_arr.shape), None, "points")
    elif isinstance(rule, SphereQuadrature):
        grid = rule
        if method_ == "quadrature" and (grid.degree is None or grid.degree < 2 * degree):
            warnings.warn(
                f"the rule {grid.rule!r} is exact up to degree {grid.degree}, below "
                f"2L = {2 * degree}: the coefficients are only approximate (aliasing)",
                UserWarning,
                stacklevel=2,
            )
    else:
        grid = expansion_grid(degree, rule=rule)

    if callable(f) or _is_sympy(f):
        values = _sample(f, grid.theta, grid.phi)
    else:
        values = np.asarray(f)
        if values.dtype.kind not in "iufc":
            raise TypeError("f must be a callable, a sympy expression or numeric samples")
        if values.shape != grid.theta.shape:
            raise ValueError(
                f"the samples have shape {values.shape}, but the grid has shape "
                f"{grid.theta.shape}"
            )
    is_real_valued = values.dtype.kind != "c"

    if method_ == "lstsq":
        if not np.all(np.isfinite(values)):
            raise ValueError("the samples must be finite")
        # Real harmonics and real samples: a real problem. Otherwise solve in the
        # complex basis (and mix to the real one if needed).
        solve_real = real and is_real_valued
        ortho = _least_squares(
            values.ravel().astype(float if solve_real else complex),
            grid.theta.ravel(),
            grid.phi.ravel(),
            degree,
            solve_real,
            reg_,
        )
        if real and not solve_real:
            ortho = _complex_to_real_basis(ortho)
    else:
        if _is_product_grid(grid):
            ortho = _analysis_product(values, grid, degree)
        else:
            ortho = _analysis_scattered(values, grid, degree)
        if real:
            ortho = _complex_to_real_basis(ortho)
            if is_real_valued:
                ortho = np.ascontiguousarray(ortho.real)
    out = np.asarray(_from_ortho(ortho, normalization, csphase, real))
    return SHCoeffs._new(out, real, csphase, normalization)


def _is_sympy(value: object) -> bool:
    try:
        from sympy import Basic
    except ImportError:  # pragma: no cover - sympy is a core dependency
        return False
    return isinstance(value, Basic)


# --- synthesis --------------------------------------------------------------------------


def sh_synthesize(
    coeffs: _Coeffs,
    /,
    *,
    rule: ExpansionRule | SphereQuadrature = "gl",
    L: SupportsIndex | None = None,
    real: bool | None = None,
    csphase: bool | None = None,
    normalization: Norm | None = None,
) -> NDArray[Any]:
    """
    Values of a spherical harmonic series on the grid of :func:`expansion_grid`.

    The inverse of :func:`sh_expand`: for coefficients ``c`` of degree ``L``,
    ``sh_expand(sh_synthesize(c, rule=r), L, rule=r, ...)`` returns ``c`` (up to
    rounding). On tensor-product grids with equispaced azimuths (``"gl"``, ``"dh"``,
    ``"equiangular"``) the series is summed over n with the normalized associated
    Legendre functions on every θ row and over m with an inverse FFT (cost
    ``O(L³)``, like the analysis); on other rules it is evaluated point by point
    with :func:`~polyharmonics.synthesize`.

    Args:
        coeffs: Positional-only. An :class:`SHCoeffs`, or a packed array or
            ``{(n, m): c}`` mapping in the convention given by ``real``, ``csphase``
            and ``normalization`` (default: complex orthonormal harmonics without the
            Condon-Shortley phase). These three arguments must not be given with an
            :class:`SHCoeffs`, which carries its own convention.
        rule (str, SphereQuadrature): Keyword-only. ``"gl"`` (default), ``"dh"``,
            ``"equiangular"``, ``"lebedev"`` or a rule whose points are used.
        L (int, None): Keyword-only. The degree of the grid (default: the degree of
            the coefficients); a larger ``L`` oversamples the function. Not accepted
            with a :class:`~polyharmonics.quadrature.SphereQuadrature`.
        real, csphase, normalization: Keyword-only. The convention of a plain array
            or mapping.

    Returns:
        An array with the shape of the grid (``(L+1, 2L+1)`` for ``"gl"``): float for
        real harmonics with real coefficients, complex otherwise.

    Examples:
        >>> import numpy as np
        >>> c = SHCoeffs({(0, 0): 1.0, (2, 1): 0.5}, real=True)
        >>> values = sh_synthesize(c)
        >>> values.shape
        (3, 5)
        >>> sh_expand(values, 2, real=True).allclose(c)
        True
    """
    c = _as_shcoeffs(coeffs, real, csphase, normalization)
    if isinstance(rule, SphereQuadrature):
        if L is not None:
            raise TypeError("give either L or a SphereQuadrature rule, not both")
        grid = rule
    else:
        degree = c.L if L is None else _check_degree(L)
        grid = expansion_grid(degree, rule=rule)
    if not _is_product_grid(grid):
        return np.asarray(c.evaluate(grid.theta, grid.phi))
    ortho = np.asarray(_to_ortho(c.array, c.normalization, c.csphase, c.real))
    if c.real:
        ortho = _real_to_complex_basis(ortho)
    values = _synthesis_product(ortho.astype(complex), grid)
    if c.real and c.dtype.kind != "c":
        return np.ascontiguousarray(values.real)
    return values


# --- spectra ----------------------------------------------------------------------------


def _check_mean(mean: object) -> bool:
    if not isinstance(mean, (bool, np.bool_)):
        raise TypeError(f"mean must be a bool, got {mean!r}")
    return bool(mean)


def power_spectrum(
    coeffs: _Coeffs,
    /,
    *,
    per: Literal["degree", "lm", "order"] = "degree",
    mean: bool = False,
    real: bool | None = None,
    csphase: bool | None = None,
    normalization: Norm | None = None,
) -> NDArray[np.float64]:
    """
    Power spectrum of a spherical harmonic expansion, independent of the convention.

    ``S_n = ∫ |f_n|² dΩ``, the energy of the component of degree ``n``, which is
    ``Σ_m |c_nm|²`` for orthonormal harmonics (complex or real: both bases give the
    same spectrum), ``4π Σ_m |c_nm|²`` for ``"4pi"``, ``4π/(2n+1) Σ_m |c_nm|²`` for
    ``"schmidt"`` and ``Σ_m |c_nm|² ∫ |F_nm|² dΩ`` in general. Parseval:
    ``∫ |f|² dΩ = Σ_n S_n``. The spectrum is invariant under rotations.

    Args:
        coeffs: Positional-only. An :class:`SHCoeffs`, or a packed array or mapping in
            the convention given by ``real``, ``csphase`` and ``normalization``.
        per (str): Keyword-only.

            * ``"degree"`` (default): ``S_n``, an array of length ``L + 1``.
            * ``"lm"``: ``S_n / (2n + 1)``, the mean power per coefficient.
            * ``"order"``: ``Σ_n |c_nm|² ∫ |F_nm|² dΩ`` for every order ``m`` (signed,
              in the basis of the coefficients), an array of length ``2L + 1`` indexed
              by ``m + L``.
        mean (bool): Keyword-only. Divide by 4π: the mean square
            ``(1/4π) ∫ |f_n|² dΩ`` (the convention of pyshtools; ``Σ_m |c_nm|²`` for
            ``"4pi"`` coefficients).
        real, csphase, normalization: Keyword-only. The convention of a plain array
            or mapping (not accepted with an :class:`SHCoeffs`).

    Returns:
        A float array.

    Examples:
        >>> power_spectrum({(1, 0): 1.0, (1, 1): 1.0, (2, -1): 2.0})
        array([0., 2., 4.])
        >>> c = SHCoeffs({(1, 0): 1.0}, normalization="4pi")
        >>> power_spectrum(c, mean=True)
        array([0., 1.])
    """
    c = _as_shcoeffs(coeffs, real, csphase, normalization)
    per_ = _check_choice(per, "per", _PER)
    mean_ = _check_mean(mean)
    ortho = np.asarray(_to_ortho(c.array, c.normalization, c.csphase, c.real))
    power = np.abs(ortho) ** 2
    L = c.L
    if per_ == "order":
        result = np.zeros(2 * L + 1)
        orders = np.concatenate([np.arange(-n, n + 1) for n in range(L + 1)])
        np.add.at(result, orders + L, power)
    else:
        result = np.array([power[n * n : (n + 1) ** 2].sum() for n in range(L + 1)])
        if per_ == "lm":
            result = result / (2 * np.arange(L + 1) + 1)
    if mean_:
        result = result / (4.0 * math.pi)
    return result


def cross_spectrum(
    coeffs1: _Coeffs,
    coeffs2: _Coeffs,
    /,
    *,
    per: Literal["degree", "lm"] = "degree",
    mean: bool = False,
    real: bool | None = None,
    csphase: bool | None = None,
    normalization: Norm | None = None,
) -> NDArray[Any]:
    """
    Cross power spectrum ``S_n = ∫ f_n conj(g_n) dΩ`` of two expansions.

    The second expansion is converted to the convention of the first; the spectrum
    does not depend on it. ``cross_spectrum(c, c)`` is :func:`power_spectrum` and
    ``Σ_n S_n = ∫ f conj(g) dΩ``.

    Args:
        coeffs1, coeffs2: Positional-only. :class:`SHCoeffs`, or packed arrays or
            mappings in the convention given by ``real``, ``csphase`` and
            ``normalization``.
        per (str): Keyword-only. ``"degree"`` (default) or ``"lm"`` (divided by
            ``2n + 1``).
        mean (bool): Keyword-only. Divide by 4π.
        real, csphase, normalization: Keyword-only. The convention of plain arrays or
            mappings (not accepted with :class:`SHCoeffs`).

    Returns:
        An array of length ``L + 1`` (the smaller degree of the two): float if both
        coefficient arrays are real (after converting the second to the convention
        of the first) or both expansions are real-valued functions, complex
        otherwise.

    Examples:
        >>> cross_spectrum({(1, 0): 1.0, (2, 0): 1.0}, {(1, 0): 3.0, (2, 0): -1.0})
        array([ 0.,  3., -1.])
    """
    c1 = _as_shcoeffs(coeffs1, real, csphase, normalization, "coeffs1")
    c2 = _as_shcoeffs(coeffs2, real, csphase, normalization, "coeffs2")
    per_ = _check_choice(per, "per", ("degree", "lm"))
    mean_ = _check_mean(mean)
    c2 = c2.convert(normalization=c1.normalization, csphase=c1.csphase, real=c1.real)
    L = min(c1.L, c2.L)
    a = np.asarray(_to_ortho(_resize(c1.array, L), c1.normalization, c1.csphase, c1.real))
    b = np.asarray(_to_ortho(_resize(c2.array, L), c1.normalization, c1.csphase, c1.real))
    products = a * np.conj(b)
    result = np.array([products[n * n : (n + 1) ** 2].sum() for n in range(L + 1)])
    if per_ == "lm":
        result = result / (2 * np.arange(L + 1) + 1)
    if mean_:
        result = result / (4.0 * math.pi)
    if (
        result.dtype.kind == "c"
        and _is_real_function(a, c1.real)
        and _is_real_function(b, c1.real)
    ):
        # Both functions are real-valued: S_n is real and the imaginary part rounding.
        result = np.ascontiguousarray(result.real)
    return result


# --- exact symbolic expansion -----------------------------------------------------------


def _exp_to_trig(expr: Any, var: Any) -> Any:
    """Rewrite ``exp(i k var + rest)`` as ``exp(rest) (cos(k var) + i sin(k var))``."""
    from sympy import I, cos, exp, expand, sin

    def rewrite(arg: Any) -> Any:
        arg = expand(arg)
        k = arg.coeff(var)
        if k == 0:
            return exp(arg)
        rest = expand(arg - k * var)
        freq = expand(k / I)
        if rest.has(var) or not freq.is_real:
            return exp(arg)
        return exp(rest) * (cos(freq * var) + I * sin(freq * var))

    return expr.replace(
        lambda e: e.func == exp and e.has(var), lambda e: rewrite(e.args[0])
    )


def _fourier_phi(expr: Any, L: int) -> dict[int, Any]:
    """``F_m(θ) = ∫_0^{2π} f e^{-imφ} dφ`` for ``|m| <= L``, exactly."""
    from sympy import (
        Dummy,
        I,
        Integer,
        Poly,
        PolynomialError,
        cos,
        expand,
        expand_trig,
        integrate,
        pi,
        sin,
    )

    from .symbols import phi as PHI

    if not expr.has(PHI):
        return {0: 2 * pi * expr}
    c, s, z = Dummy("c"), Dummy("s"), Dummy("z")
    trig = expand(expand_trig(_exp_to_trig(expr, PHI)))
    polynomial = trig.subs({cos(PHI): c, sin(PHI): s})
    try:
        if polynomial.has(PHI):
            raise PolynomialError
        degree = Poly(polynomial, c, s).total_degree()
        laurent = expand(
            polynomial.subs(
                {c: (z + 1 / z) / 2, s: (z - 1 / z) / (2 * I)}, simultaneous=True
            )
            * z**degree
        )
        poly = Poly(laurent, z)
    except PolynomialError:
        # Not a trigonometric polynomial in φ: integrate.
        return {
            m: integrate(expand(trig * (cos(m * PHI) - I * sin(m * PHI))), (PHI, 0, 2 * pi))
            for m in range(-L, L + 1)
        }
    result: dict[int, Any] = {}
    for m in range(-L, L + 1):
        power = m + degree
        value = poly.coeff_monomial(z**power) if power >= 0 else Integer(0)
        if value != 0:
            result[m] = 2 * pi * value
    return result


def _beta_moment(a: int, b: int) -> Any:
    """``∫_0^π cos^a θ sin^(b+1) θ dθ = ∫_{-1}^{1} x^a (1 - x²)^(b/2) dx``."""
    from sympy import Integer, Rational, gamma

    if a % 2:
        return Integer(0)
    return (
        gamma(Rational(a + 1, 2))
        * gamma(Rational(b, 2) + 1)
        / gamma(Rational(a + b, 2) + Rational(3, 2))
    )


def _integrate_theta(expr: Any) -> Any:
    """``∫_0^π h(θ) sin θ dθ`` exactly."""
    from sympy import (
        Dummy,
        Poly,
        PolynomialError,
        cos,
        expand,
        expand_trig,
        integrate,
        pi,
        sin,
    )

    from .symbols import th as TH

    trig = expand(expand_trig(expr))
    c, s = Dummy("c"), Dummy("s")
    polynomial = trig.subs({cos(TH): c, sin(TH): s})
    try:
        if polynomial.has(TH):
            raise PolynomialError
        poly = Poly(polynomial, c, s)
    except PolynomialError:
        return integrate(trig * sin(TH), (TH, 0, pi))
    return sum(
        (coeff * _beta_moment(a, b) for (a, b), coeff in poly.terms()),
        start=cast(Any, 0) * pi,
    )


def sh_expand_symbolic(
    expr: Any,
    /,
    L: SupportsIndex,
    *,
    real: bool = False,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
) -> dict[tuple[int, int], Any]:
    """
    Exact spherical harmonic coefficients of a sympy expression, up to degree ``L``.

    ``c_nm = ∫ f conj(F_nm) dΩ / ∫ |F_nm|² dΩ`` computed exactly. For polynomials in
    ``cos θ``, ``sin θ``, ``cos φ``, ``sin φ`` (and ``e^{ikφ}``), the φ-integral is
    the coefficient of a Laurent polynomial and the θ-integral a sum of Beta
    functions, so no symbolic integration is needed; other expressions fall back to
    :func:`sympy.integrate`, which may be slow or fail. Symbols other than θ and φ are
    kept as parameters.

    Args:
        expr: Positional-only. A sympy expression in
            :data:`~polyharmonics.symbols.th` and :data:`~polyharmonics.symbols.phi`
            (the library's real symbols); :data:`~polyharmonics.symbols.x` is read as
            ``cos θ``.
        L (int): Positional-only. The maximum degree (>= 0). The cost grows like
            ``L³``: meant for small degrees.
        real (bool): Keyword-only. Coefficients of the real harmonics.
        csphase (bool): Keyword-only. Harmonics with the Condon-Shortley phase.
        normalization (Norm): Keyword-only. The normalization of the harmonics.

    Returns:
        A ``dict`` ``{(n, m): coefficient}`` with every ``(n, m)`` up to ``L``
        (zeros included). Pass it to :meth:`SHCoeffs.from_dict` for numeric work.

    Examples:
        >>> from sympy import cos, sin
        >>> from polyharmonics.symbols import th, phi
        >>> c = sh_expand_symbolic(cos(th), 1)
        >>> c[(1, 0)], c[(0, 0)], c[(1, 1)]
        (2*sqrt(3)*sqrt(pi)/3, 0, 0)
        >>> c = sh_expand_symbolic(sin(th) * cos(phi), 1, real=True, normalization="4pi")
        >>> {k: v for k, v in c.items() if v != 0}
        {(1, 1): sqrt(3)/3}
    """
    from sympy import I, Integer, cos, simplify, sqrt, sympify

    from .spherical_harmonics import spherical_harmonic
    from .symbols import phi as PHI
    from .symbols import th as TH
    from .symbols import x as X

    degree = _check_degree(L)
    real = check_real(real)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    expression = sympify(expr).subs(X, cos(TH))

    fourier = _fourier_phi(expression, degree)
    ortho: dict[tuple[int, int], Any] = {}
    for n in range(degree + 1):
        for m in range(-n, n + 1):
            f_m = fourier.get(m, Integer(0))
            if f_m == 0:
                ortho[(n, m)] = Integer(0)
                continue
            # θ-part of the orthonormal Y_n^m (real): Y_n^m(θ, 0).
            theta_part = spherical_harmonic(n, m).subs(PHI, 0)
            ortho[(n, m)] = simplify(_integrate_theta(f_m * theta_part))

    if real:
        mixed: dict[tuple[int, int], Any] = {}
        for n in range(degree + 1):
            mixed[(n, 0)] = ortho[(n, 0)]
            for m in range(1, n + 1):
                sign = -1 if m % 2 else 1
                ap, am = ortho[(n, m)], sign * ortho[(n, -m)]
                mixed[(n, m)] = simplify((ap + am) / sqrt(2))
                mixed[(n, -m)] = simplify(I * (ap - am) / sqrt(2))
        ortho = mixed
    if normalization == "orthonormal" and not csphase:
        return ortho
    converted = convert_coefficients(
        ortho, from_=_ORTHO, to=(normalization, csphase), real=real
    )
    return {key: simplify(value) for key, value in converted.items()}
