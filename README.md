# Polyharmonics

<div align="center">

[![PyPI](https://img.shields.io/pypi/v/polyharmonics)](https://pypi.org/project/polyharmonics/)
[![Python Version](https://img.shields.io/pypi/pyversions/polyharmonics.svg)](https://pypi.org/project/polyharmonics/)
[![build](https://github.com/ComicIvans/polyharmonics/actions/workflows/build.yml/badge.svg)](https://github.com/ComicIvans/polyharmonics/actions/workflows/build.yml)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![Security: bandit](https://img.shields.io/badge/security-bandit-green.svg)](https://github.com/PyCQA/bandit)
[![Pre-commit](https://img.shields.io/badge/pre--commit-enabled-brightgreen?logo=pre-commit&logoColor=white)](https://github.com/ComicIvans/polyharmonics/blob/main/.pre-commit-config.yaml)
[![Semantic Versions](https://img.shields.io/badge/%20%20%F0%9F%93%A6%F0%9F%9A%80-semantic--versions-e10079.svg)](https://github.com/ComicIvans/polyharmonics/releases)
[![License](https://img.shields.io/github/license/ComicIvans/polyharmonics)](https://github.com/ComicIvans/polyharmonics/blob/main/LICENSE)

Orthogonal polynomials on the unit sphere.

</div>

Polyharmonics computes **Legendre polynomials** `Pₙ(x)`, **associated Legendre functions**
`Pₙᵐ(x)` and complex and real **spherical harmonics** `Yₙᵐ(θ, φ)` and `Sₙᵐ(θ, φ)`, with the
Condon–Shortley phase and the usual normalizations (orthonormal, 4π, Schmidt) available as
options:

- as exact symbolic expressions ([SymPy](https://www.sympy.org/)), in Cartesian (`x`) or
  polar (`θ`) form;
- as fast, accurate numeric values ([NumPy](https://numpy.org/)) for numbers or whole arrays,
  using stable recurrences that stay accurate to about 1e-14 for high degrees. The
  recurrences carry an extended exponent, so spherical harmonics are accurate even for
  very high orders near the poles, and an unnormalized `Pₙᵐ` with a large order only
  overflows (to `inf`) when its true value is beyond the floating-point range.

It also has related families of functions (Gegenbauer, Jacobi and Zernike polynomials,
Legendre functions of the second kind, solid, vector, spin-weighted and hyperspherical
harmonics), quadrature and expansions on the sphere, coupling coefficients and rotations,
export to LaTeX and source code, tables, plots, a self-check, and an optional command line
interface to print, plot and benchmark the functions (see the
[Feature tour](#feature-tour)).

## Installation

Polyharmonics needs Python 3.11 or newer.

The library only depends on NumPy and SymPy:

```bash
pip install polyharmonics
```

The `polyharmonics` command (CLI, plots and benchmarks) needs extra dependencies (Typer,
Rich, Matplotlib and SciPy). Install them with the `cli` extra:

```bash
pip install "polyharmonics[cli]"
```

Without the extra, the `polyharmonics` command exits with code 1 and prints the line above.
Other optional features (plots, interactive plots, the notebook explorer, comparisons
with SciPy...) have their own extras, listed in [Optional extras](#optional-extras);
`pip install "polyharmonics[all]"` installs all of them.

## Library usage

The public functions are:

- `legendre(n, /, *, polar=False, at=None, backend="numpy", dps=None, verify=False)`;
- `associated_legendre(n, m, /, *, polar=False, at=None, csphase=False,
  normalization="unnormalized", diff_n=0, wrt="theta", branch_cut=2, backend="numpy",
  dps=None, verify=False)`;
- `spherical_harmonic(n, m, /, th=None, phi=None, *, theta=None, csphase=False,
  normalization="orthonormal", real=False, diff_n=0, backend="numpy", dps=None,
  verify=False)`;
- `real_spherical_harmonic(n, m, /, th=None, phi=None, *, theta=None, csphase=False,
  normalization="orthonormal", diff_n=0, backend="numpy", dps=None, verify=False)`;
- `surface_gradient(n, m, /, th=None, phi=None, *, theta=None, real=False, csphase=False,
  normalization="orthonormal")`;
- `legendre_all(L, /, *, at=None, polar=False, xp=None)`,
  `associated_legendre_all(L, /, *, at=None, polar=False, csphase=False,
  normalization="unnormalized", layout="packed", out=None, diff_n=0, wrt="theta",
  xp=None)` and `spherical_harmonic_all(L, /, th=None, phi=None, *, theta=None,
  real=False, csphase=False, normalization="orthonormal", layout="packed", diff_n=0,
  xp=None)`, with the helpers `lm_index(n, m)`, `lm_from_index(i)` and
  `synthesize(coeffs, /, th=None, phi=None, *, theta=None, real=False, csphase=False,
  normalization="orthonormal")` (both angles are required: the `None` defaults only
  allow passing `theta=` instead of `th`);
- `convert_coefficients(coeffs, /, *, from_, to, real=False)`.

The [Feature tour](#feature-tour) shows the other modules.

The degree `n` and the order `m` are positional-only; the other options are keyword-only.
`theta` is an alias of `th`. The defaults give the conventions described in
[Conventions](#conventions); `csphase` and `normalization` select others, `branch_cut=3`
gives the Hobson functions for `|x| > 1` and complex arguments
([Hobson functions](#hobson-functions-x--1-and-complex-arguments)), and `backend`, `dps`
and `verify` give exact or arbitrary precision values
([Arbitrary precision](#arbitrary-precision-and-exact-values)).

### Symbolic expressions

Without `at` (or without angles for `spherical_harmonic`) you get a SymPy expression:

```python
>>> from polyharmonics import legendre, associated_legendre, spherical_harmonic
>>> legendre(3)
5*x**3/2 - 3*x/2
>>> associated_legendre(2, 1)
3*x*sqrt(1 - x**2)
>>> associated_legendre(3, -2)
-x**3/8 + x/8
>>> legendre(2, polar=True)
3*cos(θ)**2/2 - 1/2
>>> associated_legendre(2, 1, polar=True)
3*sin(θ)*cos(θ)
>>> spherical_harmonic(1, 1)
sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))

```

### Numeric values

With `at`, a real number gives a Python `float` and an array-like gives a NumPy array of
the same shape. `spherical_harmonic` returns `complex` values or a complex array, and so
does `associated_legendre` with `branch_cut=3`. With `backend="mpmath"` the values are
mpmath numbers (`mpf`, or `mpc` for complex results) and with `backend="sympy"` exact
SymPy numbers, or object arrays of them.

```python
>>> import numpy as np
>>> legendre(3, at=0.5)
-0.4375
>>> legendre(100, at=0.5)
-0.0605180259618612
>>> legendre(2, at=[0.0, 0.5, 1.0])
array([-0.5  , -0.125,  1.   ])
>>> associated_legendre(2, 1, at=[-0.5, 0.5])
array([-1.29903811,  1.29903811])

```

With `polar=True`, `at` is the polar angle θ in radians (`x = cos θ`):

```python
>>> associated_legendre(2, 1, polar=True, at=np.pi / 3)
1.2990381056766582
>>> spherical_harmonic(2, 1, th=np.pi / 3, phi=np.pi / 4)
(0.236543673939+0.236543673939j)

```

The two angles of `spherical_harmonic` are broadcast against each other, so a grid is
easy to build. For example, a numerical check that `Y₃²` is normalized on the sphere:

```python
>>> N = 200
>>> theta = (np.arange(N) + 0.5) * np.pi / N        # 200 polar angles
>>> phi = (np.arange(2 * N) + 0.5) * np.pi / N      # 400 azimuths
>>> Y = spherical_harmonic(3, 2, th=theta[:, None], phi=phi[None, :])
>>> Y.shape, Y.dtype
((200, 400), dtype('complex128'))
>>> dA = np.sin(theta)[:, None] * (np.pi / N) ** 2
>>> round(float(np.sum(np.abs(Y) ** 2 * dA)), 6)
1.0

```

### Symbols and cache

The SymPy symbols used in the expressions are available as `polyharmonics.symbols.x`,
`polyharmonics.symbols.th` (θ, also available as `theta`) and `polyharmonics.symbols.phi`
(φ), also re-exported as `polyharmonics.x`, `polyharmonics.th`, `polyharmonics.theta` and
`polyharmonics.phi`. Use them to substitute values or to manipulate the expressions:

```python
>>> from polyharmonics.symbols import x, th, phi
>>> legendre(2).subs(x, 1)
1
>>> associated_legendre(2, 1, polar=True).subs(th, 0)
0

```

The three symbols are declared real (`x` is meant to lie in `[-1, 1]`), so `re`, `im`,
`Abs` and `conjugate` simplify. For example, the real part of `Y₁¹` and the
normalization integral of `Y₂¹`:

```python
>>> from sympy import conjugate, integrate, pi, re, simplify, sin
>>> simplify(re(spherical_harmonic(1, 1)))
sqrt(6)*sin(θ)*cos(φ)/(4*sqrt(pi))
>>> Y = spherical_harmonic(2, 1)
>>> integrate(simplify(Y * conjugate(Y)) * sin(th), (phi, 0, 2 * pi), (th, 0, pi))
1

```

A symbol created as `sympy.Symbol("x")`, without assumptions, is a different symbol for
SymPy: use the ones above.

The symbolic methods cache intermediate expressions to speed up later calls. Numeric
evaluation never uses this cache. Free the memory with:

```python
>>> import polyharmonics
>>> polyharmonics.clear_cache()

```

Symbolic results can also be kept in an opt-in disk cache, so that new processes (scripts,
the command line) read them back instead of building them again: call
`polyharmonics.enable_disk_cache(path=None)` or set the environment variable
`POLYHARMONICS_DISK_CACHE=1` (or an absolute path). The entries are keyed by the
polyharmonics and SymPy versions and are plain JSON (nothing is unpickled or evaluated);
`clear_cache(disk=True)` removes them and `cache_info()` describes the cache. Install the
`cache` extra to use the platform's standard cache directory instead of
`~/.cache/polyharmonics`.

### Input validation

- `n` must be a non-negative integer (Python or NumPy integer). Floats, bools and strings
  raise `TypeError`, and a negative `n` raises `ValueError`.
- `m` can be any integer. If `|m| > n` the result is `0` (symbolic) or zeros (numeric).
- `at`, `th` (or `theta`) and `phi` must be real numbers or array-likes of real numbers
  (`TypeError` otherwise). Only `associated_legendre(..., branch_cut=3)` also accepts
  complex points. The `"mpmath"` and `"sympy"` backends also accept exact inputs such as
  `"0.1"`, `Fraction(1, 3)` or `sympy.pi / 4`.
- Without `polar`, `associated_legendre` requires `at` in `[-1, 1]` when `m != 0` or
  `diff_n > 0` (`ValueError`). Use `polar=True` to pass angles, or `branch_cut=3` for
  `|x| > 1`.
- `spherical_harmonic`, `real_spherical_harmonic`, `surface_gradient` and
  `spherical_harmonic_all` need both `th` and `phi` or neither of them (symbolic result),
  and `synthesize` needs both; their shapes must be broadcastable (`ValueError`
  otherwise).
- The flags `polar`, `csphase` and `real` must be bools, and the integer options `diff_n`
  (0, 1 or 2) and `branch_cut` (2 or 3) must be integers: `TypeError` for a value of the
  wrong type, `ValueError` for an integer out of range. String options (`normalization`,
  `wrt`, `layout`, `backend`) raise `ValueError`, and an `xp` that is not an array
  namespace raises `TypeError`.
- Unsupported combinations raise `ValueError`: `branch_cut=3` with `polar=True` or with
  `diff_n > 0`, `diff_n > 0` with `backend="mpmath"`, `backend="mpmath"` or `verify`
  without points, and `dps` without `backend="mpmath"` or `verify`.

```python
>>> associated_legendre(2, 3)
0
>>> associated_legendre(2, 1, at=1.5)
Traceback (most recent call last):
  ...
ValueError: the points in at must lie in [-1, 1] when m != 0 or diff_n > 0 (use polar=True to pass angles, or branch_cut=3 for |x| > 1)

```

## Conventions

The functions are defined as follows (n is the degree, m the order):

```text
Pₙᵐ(x)    = (1 − x²)^(m/2) · dᵐ/dxᵐ Pₙ(x)                         for m ≥ 0
Pₙ⁻ᵐ(x)   = (−1)ᵐ · (n − m)!/(n + m)! · Pₙᵐ(x)
Yₙᵐ(θ, φ) = √( (2n + 1)/(4π) · (n − m)!/(n + m)! ) · Pₙᵐ(cos θ) · e^(imφ)
```

- **No Condon–Shortley phase.** `Pₙᵐ` does not include the factor `(−1)ᵐ`, so for example
  `P₁¹(x) = +√(1 − x²)`. SciPy and many physics texts include it, so their values differ
  from ours by `(−1)ᵐ` (for every m, also negative ones).
- **Spherical harmonics are orthonormal** on the unit sphere and satisfy
  `Yₙ⁻ᵐ = (−1)ᵐ · conj(Yₙᵐ)`.
- **Angles are in radians.** `θ` is the polar angle (colatitude, from the +z axis,
  normally in `[0, π]`) and `φ` is the azimuth (normally in `[0, 2π)`). Latitudes must be
  converted first (`θ = π/2 − latitude`).
- **Polar mode.** With `polar=True`, `x = cos θ` and `√(1 − x²)` is taken as `sin θ` with
  its sign, so the symbolic and numeric results agree for every real θ, also outside
  `[0, π]`. The symbolic result is `sin(θ)^|m|` times a polynomial in `cos θ`, without
  square roots or absolute values.
- **Zero outside the range.** `Pₙᵐ = Yₙᵐ = 0` when `|m| > n`.
- **Domain.** In Cartesian form `Pₙ(x)` and `Pₙ⁰(x)` accept any real `x` (they are
  polynomials); `Pₙᵐ(x)` with `m ≠ 0`, and the derivatives (`diff_n > 0`) for every m,
  need `x` in `[-1, 1]`. These are the Ferrers functions; `branch_cut=3` gives the Hobson
  functions, defined for `|x| > 1` and complex `x`
  ([Hobson functions](#hobson-functions-x--1-and-complex-arguments)).

To compare with SciPy (`scipy.special.lpmv`, and `scipy.special.sph_harm_y`, available since
SciPy 1.15), multiply SciPy's value by `(−1)ᵐ`. Note that `sph_harm_y` takes
`(n, m, θ, φ)` in the same order as `spherical_harmonic`, whereas the legacy
`scipy.special.sph_harm(m, n, φ, θ)` (not available in recent SciPy releases) took the order
and the angles the other way round. The following check needs SciPy installed (it comes
with the `cli` extra):

```python
>>> from scipy.special import lpmv, sph_harm_y
>>> n, m = 3, 1
>>> bool(np.isclose(associated_legendre(n, m, at=0.4), (-1) ** m * lpmv(m, n, 0.4)))
True
>>> bool(np.isclose(spherical_harmonic(n, m, th=0.7, phi=1.9),
...                 (-1) ** m * sph_harm_y(n, m, 0.7, 1.9)))
True

```

### Condon–Shortley phase and normalization

`associated_legendre`, `spherical_harmonic` and `real_spherical_harmonic` accept two
keyword arguments:

- `csphase=True` multiplies by the Condon–Shortley phase `(−1)ᵐ` (for every m), which
  gives the values of SciPy (`lpmv`, `assoc_legendre_p` and `sph_harm_y`) up to
  rounding.
- `normalization` is one of `"unnormalized"`, `"orthonormal"`, `"4pi"` and `"schmidt"`
  (the type alias `polyharmonics.Norm`). The default is `"unnormalized"` for `Pₙᵐ` and
  `"orthonormal"` for the spherical harmonics.

With `r = (n − m)!/(n + m)!` (signed m) and `δ = 1` if `m = 0`, `0` otherwise, the
factors that multiply `Pₙᵐ(x)` and `Pₙᵐ(cos θ) e^(imφ)` are:

| `normalization` | `associated_legendre`    | `spherical_harmonic`     | norm `∫ Y·conj(Y) dΩ`   |
| --------------- | ------------------------ | ------------------------ | ----------------------- |
| `unnormalized`  | `1`                      | `1`                      |                         |
| `orthonormal`   | `√((2n + 1)/2 · r)`      | `√((2n + 1)/(4π) · r)`   | `1`                     |
| `4pi`           | `√((2 − δ)(2n + 1) · r)` | `√((2n + 1) · r)`        | `4π`                    |
| `schmidt`       | `√((2 − δ) · r)`         | `√r`                     | `4π/(2n + 1)`           |

The orthonormal `Pₙᵐ` are orthonormal on `[−1, 1]` (SciPy's
`assoc_legendre_p(..., norm=True)` up to the phase); `"4pi"` and `"schmidt"` are the
geodesy and geomagnetism functions. Because the factors use the signed m, the normalized
functions satisfy `Pₙ⁻ᵐ = (−1)ᵐ Pₙᵐ` and `Yₙ⁻ᵐ = (−1)ᵐ conj(Yₙᵐ)`. Normalized values are
computed directly by the stable recurrence, so they do not overflow for high degrees.

```python
>>> associated_legendre(1, 1, polar=True, csphase=True)
-sin(θ)
>>> associated_legendre(2, 1, polar=True, normalization="orthonormal")
sqrt(15)*sin(θ)*cos(θ)/2
>>> from scipy.special import assoc_legendre_p
>>> bool(np.isclose(associated_legendre(5, -2, at=0.3, normalization="orthonormal",
...                                     csphase=True),
...                 assoc_legendre_p(5, -2, 0.3, norm=True)))
True
>>> spherical_harmonic(1, 1, normalization="schmidt")
sqrt(2)*exp(I*φ)*sin(θ)/2
>>> bool(np.isclose(spherical_harmonic(3, 1, th=0.7, phi=1.9, csphase=True),
...                 sph_harm_y(3, 1, 0.7, 1.9)))
True

```

### Real spherical harmonics

`real_spherical_harmonic(n, m, ...)` (or `spherical_harmonic(..., real=True)`) returns the
real (tesseral) harmonics, built directly from `cos(mφ)` and `sin(|m|φ)`, without complex
numbers:

```text
Sₙᵐ = √2 · Re Yₙᵐ    = √2 · N · Pₙᵐ(cos θ) · cos(mφ)      for m > 0
Sₙ⁰ = Yₙ⁰
Sₙᵐ = √2 · Im Yₙ^|m| = √2 · N · Pₙ^|m|(cos θ) · sin(|m|φ) for m < 0
```

with `N = √((2n + 1)/(4π) · (n − |m|)!/(n + |m|)!)`. Since `Pₙᵐ` has no Condon–Shortley
phase there is no extra `(−1)ᵐ`: `S₁¹`, `S₁⁻¹` and `S₁⁰` are positive multiples of `x`, `y`
and `z`, the usual convention in computer graphics. They are real and orthonormal on the
sphere. With `"4pi"` and `"schmidt"` they are the geodesy harmonics,
`√(4π)` and `√(4π/(2n + 1))` times the orthonormal ones; `"unnormalized"` gives
`Pₙ^|m|(cos θ) cos(mφ)` (or `sin(|m|φ)`) without the `√2`. `csphase=True` multiplies them
by `(−1)ᵐ` (pyshtools' `csphase=-1`). SymPy's `Znm` uses another sign: it equals `(−1)ᵐ Sₙᵐ`
for `m ≥ 0` and `−Sₙᵐ` for `m < 0`.

```python
>>> from polyharmonics import real_spherical_harmonic
>>> real_spherical_harmonic(1, 1)
sqrt(3)*sin(θ)*cos(φ)/(2*sqrt(pi))
>>> real_spherical_harmonic(2, -2)
sqrt(15)*sin(θ)**2*sin(2*φ)/(4*sqrt(pi))
>>> real_spherical_harmonic(2, 1, normalization="4pi")
sqrt(15)*sin(θ)*cos(θ)*cos(φ)
>>> real_spherical_harmonic(1, 1, th=1.0, phi=0.5)
0.3608135392488673

```

### Converting expansion coefficients

`convert_coefficients` rescales the coefficients `cₙₘ` of an expansion `f = Σ cₙₘ Fₙₘ`
when the harmonics `Fₙₘ` change convention, so that the function stays the same. Each
convention is a pair `(normalization, csphase)`. The coefficients are either an array in
packed layout, `coeffs[n*n + n + m]` (length `(L + 1)²`), or a dict `{(n, m): c}`; SymPy
values are converted exactly. Pass `real=True` for coefficients of real harmonics.

```python
>>> from polyharmonics import convert_coefficients
>>> c = [0.0, 0.0, 0.0, 1.0]  # f = Y₁¹, packed (0,0), (1,-1), (1,0), (1,1)
>>> convert_coefficients(c, from_=("orthonormal", False), to=("4pi", True))
array([ 0.        ,  0.        ,  0.        , -0.28209479])
>>> from sympy import Integer
>>> convert_coefficients({(2, 1): Integer(1)}, from_=("orthonormal", False),
...                      to=("schmidt", False), real=True)
{(2, 1): sqrt(5)/(2*sqrt(pi))}

```

### All degrees at once

`legendre_all`, `associated_legendre_all` and `spherical_harmonic_all` return every
function with `0 ≤ n ≤ L` and `|m| ≤ n` in a single sweep of the recurrence, which costs
O(L² N) for N points instead of the O(L³ N) of a loop over `(n, m)`. The values are those
of the single-`(n, m)` functions with the same options. The degree/order axes come first,
followed by the shape of the points:

- `layout="packed"` (default): one axis of length `(L + 1)²`, with `(n, m)` at
  `lm_index(n, m) = n*n + n + m`, the layout of `convert_coefficients` and `synthesize`;
- `layout="square"`: axes `(L + 1, 2L + 1)` with `(n, m)` at `[n, m + L]`;
- `layout="scipy"`: axes `(L + 1, 2L + 1)` with negative `m` wrapped at the end, as in
  `scipy.special.assoc_legendre_p_all` and `sph_harm_y_all` (equal to them with
  `csphase=True`).

```python
>>> from polyharmonics import (associated_legendre_all, legendre_all, lm_from_index,
...                            lm_index, spherical_harmonic_all, synthesize)
>>> legendre_all(3, at=0.5)                       # P₀(0.5), ..., P₃(0.5)
array([ 1.    ,  0.5   , -0.125 , -0.4375])
>>> p = associated_legendre_all(2, at=[0.1, 0.5, 0.9])
>>> p.shape                                       # (L + 1)² orders, 3 points
(9, 3)
>>> p[lm_index(2, 1)]                             # equal to associated_legendre(2, 1, ...)
array([0.29849623, 1.29903811, 1.17690271])
>>> lm_index(2, -1), lm_from_index(5)
(5, (2, -1))
>>> associated_legendre_all(2, at=0.5, layout="scipy").shape
(3, 5)
>>> spherical_harmonic_all(3, th=np.linspace(0.1, 3.0, 50), phi=0.7).shape
(16, 50)
>>> associated_legendre_all(1, polar=True)        # without points: exact expressions
{(0, 0): 1, (1, -1): -sin(θ)/2, (1, 0): cos(θ), (1, 1): sin(θ)}

```

`synthesize(coeffs, th, phi)` evaluates a series `Σ cₙₘ Yₙᵐ(θ, φ)` (or `Σ cₙₘ Sₙᵐ` with
`real=True`) from packed coefficients or a dict `{(n, m): c}`, accumulating degree by
degree, so it only needs O(L N) memory:

```python
>>> synthesize({(0, 0): 1.0, (1, 0): 0.5}, th=0.3, phi=1.0, real=True)
0.515484695923522

```

The output of the `*_all` functions has `(L + 1)²` values per point: with `L = 1000` and
`10⁴` points that is 80 GB in float64 (twice as much for complex harmonics). The values of
each point are independent, so split the points into chunks to bound the memory. The
unnormalized functions overflow float64 for `n` of about 150 and a large `m`; use
`normalization="orthonormal"` (or `"4pi"`, `"schmidt"`) for high degrees. The normalized
recurrence keeps an extended exponent (Fukushima's X-numbers), so it neither underflows
nor overflows for any degree: `P̄₃₀₀₀⁵⁰⁰` at θ = 11.5°, whose sectoral seed `sin⁵⁰⁰ θ ≈
1e-350` is below the smallest float, is computed correctly (`|Y₃₀₀₀⁵⁰⁰| ≈ 3.41` with
`normalization="4pi"`).

### Derivatives and surface gradients

`associated_legendre`, `spherical_harmonic`, `real_spherical_harmonic` and the `*_all`
functions accept `diff_n=1` or `2` and then return the value together with its first
`diff_n` derivatives: a tuple for the single functions, a leading axis of length
`diff_n + 1` for the `*_all` ones. The derivatives are taken with respect to θ, or with
respect to x for `associated_legendre(..., wrt="x")`. Symbolic results use
`sympy.diff`; the numeric ones use the identity
`dPₙᵐ/dθ = ½ [(n + m)(n − m + 1) Pₙᵐ⁻¹ − Pₙᵐ⁺¹]` (no Condon–Shortley phase, so the sign is
the opposite of the usual one), which never divides by `sin θ` and is exact at the poles.
`dP/dx = −(1/sin θ) dP/dθ` is infinite at `x = ±1` for `m = 1`.

```python
>>> associated_legendre(2, 1, polar=True, diff_n=1)
(3*sin(θ)*cos(θ), -3*sin(θ)**2 + 3*cos(θ)**2)
>>> associated_legendre(2, 1, polar=True, at=0.0, diff_n=2)    # at the pole θ = 0
(0.0, 3.0, 0.0)
>>> associated_legendre(3, 0, at=0.5, diff_n=1, wrt="x")
(-0.4375, 0.375)
>>> spherical_harmonic(2, 1, th=0.0, phi=0.0, diff_n=1)
(0j, (0.7725484040463789+0j))

```

`scipy.special.sph_harm_y(n, m, θ, φ, diff_n=1)` returns `(Y, grad)` with
`grad[..., 0] = ∂Y/∂θ` and `grad[..., 1] = ∂Y/∂φ`, and includes the Condon–Shortley phase;
here only the θ-derivatives are returned (`∂Y/∂φ = i m Y`). The gradient on the sphere is
`surface_gradient(n, m, th, phi)`, the pair `(∂Y/∂θ, (1/sin θ) ∂Y/∂φ)` of components along
`e_θ` and `e_φ`. The second one comes from the identity
`m Pₙᵐ/sin θ = ½ [Pₙ₋₁ᵐ⁺¹ + (n + m − 1)(n + m) Pₙ₋₁ᵐ⁻¹]`, so both are finite and exact at
the poles:

```python
>>> from polyharmonics import surface_gradient
>>> surface_gradient(1, 1, th=0.0, phi=0.0)
((0.34549414947133544+0j), 0.3454941494713355j)

```

### Arbitrary precision and exact values

`legendre`, `associated_legendre`, `spherical_harmonic` and `real_spherical_harmonic`
evaluate in floating point by default (`backend="numpy"`). Two other backends evaluate the
same recurrences with other numbers:

- `backend="mpmath"` uses mpmath numbers with `dps` decimal digits (default: the current
  `mpmath.mp.dps`) plus some guard digits, and rounds the result to `dps` digits. The
  points can be strings such as `"0.1"` (parsed at the working precision), `Fraction`,
  `Decimal`, mpmath numbers, real SymPy numbers or floats (taken exactly). It is 10³ to
  10⁴ times slower than NumPy: use it as a reference. The global `mpmath.mp.dps` is
  restored after each call, and concurrent calls from several threads are serialized by
  a lock, so each one gets the precision it asked for. Derivatives are not available
  with this backend.
- `backend="sympy"` evaluates exactly on SymPy numbers: `0.5` is taken as `1/2`, and
  `sympy.sqrt(2)/2` or `sympy.pi/3` stay exact.

`verify=tol` (NumPy backend only) re-evaluates a sample of at most 64 of the points with
mpmath (`dps` digits, 30 by default) and issues a
`polyharmonics.warnings.PrecisionWarning` (a `RuntimeWarning`, also available as
`polyharmonics.PrecisionWarning`) if the relative deviation of the float result exceeds
`tol`. The deviation is measured against the local size of the function, so its zeros
give no false alarms.

```python
>>> from mpmath import nstr
>>> nstr(associated_legendre(1000, 3, at="0.5", backend="mpmath", dps=30), 30)
'19244007.8510250750708290329614'
>>> associated_legendre(2, 1, at="1/2", backend="sympy")
3*sqrt(3)/4
>>> from sympy import pi
>>> spherical_harmonic(2, 1, pi / 3, pi / 4, backend="sympy")
3*sqrt(10)*exp(I*pi/4)/(16*sqrt(pi))
>>> associated_legendre(1000, 3, at=0.5, verify=1e-10)   # no warning: within 1e-10
19244007.85102503

```

### Hobson functions (|x| > 1 and complex arguments)

With `branch_cut=3`, `associated_legendre` gives the associated Legendre functions of type
3 (Hobson), `Pₙᵐ(z) = (z + 1)^(m/2) (z − 1)^(m/2) dᵐ/dzᵐ Pₙ(z)` for `m ≥ 0` and
`Pₙ⁻ᵐ = (n − m)!/(n + m)! Pₙᵐ` (no `(−1)ᵐ`), analytic in the complex plane cut along
`[-1, 1]`. They equal `scipy.special.assoc_legendre_p(n, m, z, branch_cut=3)` and
`mpmath.legenp(n, m, z, type=3)` without any phase correction. The points can be real
(any value) or complex, and the result is always complex. On the cut a real `x` is taken
as `x + i0`, where `Pₙᵐ(x + i0) = iᵐ Pₙᵐ(x)` with the Ferrers function of this package.
`csphase` and `normalization` apply as for the Ferrers functions; `polar` and `diff_n` are
not available.

```python
>>> associated_legendre(2, 1, branch_cut=3)
3*x*sqrt(x - 1)*sqrt(x + 1)
>>> associated_legendre(2, 1, at=1 + 1j, branch_cut=3)
(-1.4576048152699363+6.174513081814476j)
>>> associated_legendre(2, 1, at=[2.0, 3.0], branch_cut=3, normalization="orthonormal")
array([ 6.70820393+0.j, 16.43167673+0.j])

```

### PyTorch, JAX and other array libraries

The `*_all` functions also run on arrays of any library that follows the
[array API standard](https://data-apis.org/array-api/) (PyTorch, JAX, CuPy...). The
namespace is detected from the inputs (install the `array-api` extra,
`pip install "polyharmonics[array-api]"`, which brings `array-api-compat`) or passed
explicitly as `xp=` (a value that is not an array namespace raises `TypeError`; `xp` is
ignored for symbolic results). The result keeps the library, dtype and device of the
input. NumPy arrays always use the faster NumPy implementation; the generic one has no
extended exponent, so sectoral values below the smallest normal number of the dtype (about
1e-308 in float64 and 1e-38 in float32) become 0.

```python
>>> import array_api_compat.numpy as xp           # any array API namespace
>>> legendre_all(3, at=xp.asarray([0.5]), xp=xp)
array([[ 1.    ],
       [ 0.5   ],
       [-0.125 ],
       [-0.4375]])

```

## Feature tour

Besides the functions above, polyharmonics has modules for related families of
functions, analysis on the sphere, coupling and rotations, export, plots and
verification. Their main functions are importable from `polyharmonics`, and every module
(`polyharmonics.quadrature`, `polyharmonics.rotations`, ...) holds further helpers. Each
area gets one short example here; the
[documentation site](https://comicivans.github.io/polyharmonics/) has the full guide.

### Other families of functions

Gegenbauer and Jacobi polynomials, Legendre functions of the second kind, Zernike
polynomials on the unit disk and solid harmonics (exact harmonic polynomials in the
Cartesian symbols `X`, `Y`, `Z`):

```python
>>> from polyharmonics import gegenbauer, jacobi, legendre_q, zernike, solid_harmonic
>>> gegenbauer(2, 1)                  # C_2^(1) = U_2, Chebyshev of the second kind
4*x**2 - 1
>>> jacobi(1, 1, 0)
3*x/2 + 1/2
>>> legendre_q(1)
x*log((x + 1)/(1 - x))/2 - 1
>>> zernike(2, -2, cartesian=True)
2*X*Y
>>> solid_harmonic(2, 1, real=True)   # r² S_2^1, Racah normalization
sqrt(3)*X*Z

```

Spin-weighted, vector and hyperspherical harmonics, in the same convention as
`spherical_harmonic` (no Condon–Shortley phase):

```python
>>> from polyharmonics import (
...     hyperspherical_harmonic, spherical_harmonic, spin_weighted_harmonic,
...     vector_spherical_harmonic)
>>> spin_weighted_harmonic(0, 2, 1) == spherical_harmonic(2, 1)
True
>>> spin_weighted_harmonic(-2, 2, 2)
sqrt(5)*(cos(θ) + 1)**2*exp(2*I*φ)/(8*sqrt(pi))
>>> vector_spherical_harmonic(1, 0, "Psi").T  # gradient field r ∇Y_1^0 in (r, θ, φ)
Matrix([[0, -sqrt(3)*sin(θ)/(2*sqrt(pi)), 0]])
>>> hyperspherical_harmonic(1, (0, 0), d=4)   # a harmonic on S³
sqrt(2)*cos(θ₁)/pi

```

### Analysis on the sphere

Quadrature rules, spherical harmonic expansions (`SHCoeffs`), Legendre and Laplace series,
zonal harmonics and the Funk–Hecke formula:

```python
>>> import numpy as np
>>> from sympy import Abs, Max
>>> from polyharmonics import (
...     funk_hecke, gauss_legendre, legendre_series, sh_expand, sphere_quadrature, unsold, x)
>>> gauss_legendre(3, method="exact")
([-sqrt(15)/5, 0, sqrt(15)/5], [5/9, 8/9, 5/9])
>>> rule = sphere_quadrature(17, rule="lebedev")  # exact up to degree 17
>>> rule.theta.size, round(float(rule.weights.sum()), 12)  # weights sum to 4π
(110, 12.566370614359)
>>> c = sh_expand(lambda t, p: np.cos(t), 2)    # cos θ = sqrt(4π/3) Y_1^0
>>> round(c[1, 0].real, 12)
2.046653415893
>>> legendre_series(Abs(x), 4).coefficients
(1/2, 0, 5/8, 0, -3/16)
>>> [funk_hecke(Max(x, 0), n) for n in range(3)]  # Lambertian kernel
[pi, 2*pi/3, pi/4]
>>> unsold(3)                                   # Σ_m |Y_3^m|² = 7/(4π)
7/(4*pi)

```

### Coupling and rotations

Exact Wigner 3j and 6j symbols, Clebsch–Gordan and Gaunt coefficients, products of
harmonics, and Wigner matrices that rotate the library's harmonics:

```python
>>> from polyharmonics import gaunt, legendre_product, wigner_3j, wigner_D_matrix
>>> wigner_3j(2, 6, 4, 0, 0, 0)
sqrt(715)/143
>>> gaunt(1, 1, 2, 1, 1, -2)            # ∫ Y_1^1 Y_1^1 Y_2^-2 dΩ
sqrt(30)/(10*sqrt(pi))
>>> legendre_product(2, 3)              # P_2 P_3 = 9/35 P_1 + 4/15 P_3 + 10/21 P_5
{1: 9/35, 3: 4/15, 5: 10/21}
>>> np.round(wigner_D_matrix(1, 0.0, np.pi / 2, 0.0, real=True), 12) + 0.0
array([[ 1.,  0.,  0.],
       [ 0.,  0., -1.],
       [ 0.,  1.,  0.]])

```

### Applications and objects

Angular momentum operators, multipoles, the hydrogen atom and other solved problems, and
an object-oriented interface:

```python
>>> from polyharmonics import (
...     LegendreP, angular_momentum, hydrogen_orbital, multipole_moments,
...     multipole_potential, spherical_harmonic)
>>> angular_momentum(spherical_harmonic(1, 0), "L+")  # -sqrt(2) Y_1^1
-sqrt(3)*exp(I*φ)*sin(θ)/(2*sqrt(pi))
>>> multipole_potential(multipole_moments([(1, (0, 0, 1)), (-1, (0, 0, -1))], 1))
2*cos(θ)/r**2
>>> hydrogen_orbital(2, 1, 1, real=True)  # 2p_x
sqrt(2)*r*exp(-r/2)*sin(θ)*cos(φ)/(8*sqrt(pi))
>>> P = LegendreP(2)
>>> P.expr, P(0.5)
(3*x**2/2 - 1/2, -0.125)

```

### Export and tables

LaTeX that compiles, MathML, numeric functions, source code (C, Fortran, Julia, Rust,
Python) and tables in Markdown, LaTeX, HTML, CSV, text or JSON:

```python
>>> from polyharmonics import codegen, expression_table, legendre, to_latex
>>> print(to_latex(legendre(2), label="P_{2}(x)"))
P_{2}(x) = \frac{3 x^{2}}{2} - \frac{1}{2}
>>> print(codegen(legendre(2), language="c", name="p2"))
/* Generated by polyharmonics.export.codegen */
#include <math.h>
<BLANKLINE>
double p2(double x) {
    return (3.0/2.0)*pow(x, 2) - 1.0/2.0;
}
>>> print(expression_table("legendre", 2))
| n | P_n(x) |
| ---: | :--- |
| 0 | `1` |
| 1 | `x` |
| 2 | `3*x**2/2 - 1/2` |

```

### Plotting

`polyharmonics.plotting` draws Legendre functions, spherical harmonics in 3D or as maps,
the pyramid of all harmonics up to a degree, and animations. It needs the `plot` extra;
`backend="plotly"` needs `plotly`, and the Jupyter explorer `polyharmonics.widgets.explore`
needs `jupyter`:

```python
>>> from polyharmonics import plot_pyramid, plot_spherical_harmonic
>>> fig = plot_spherical_harmonic(3, 2, part="phase", geometry="sphere")  # doctest: +SKIP
>>> fig = plot_pyramid(3)                                                  # doctest: +SKIP
>>> fig.savefig("pyramid.png", dpi=150)                                    # doctest: +SKIP

```

### Verification

A self-check of named identities, accuracy tables against an independent
high-precision reference, and cross-checks with SciPy and mpmath:

```python
>>> from polyharmonics import accuracy_table, check_identity, selfcheck
>>> check_identity("sh_unsold", mode="symbolic", n_max=2).passed
True
>>> selfcheck(identities=["legendre_recurrence"], scipy=False).exit_code
0
>>> table = accuracy_table("associated_legendre", degrees=(10, 1000), orders=(0, 3),
...                        points=[-0.9, 0.0, 0.42], compare=("polyharmonics",))
>>> all(row.max_rel_error < 1e-12 for row in table)
True

```

`selfcheck()` runs the whole catalogue in about 10 s and returns a report (`print(report)`
shows it as a table, `report.to_markdown()` is ready for a bug report).

### Optional extras

The library needs only NumPy and SymPy. The optional features import their dependencies
when they are used, and a missing one raises an `ImportError` that names its extra:

| Extra       | Installs                         | Needed for                                                  |
| ----------- | -------------------------------- | ----------------------------------------------------------- |
| `cli`       | Typer, Rich, Matplotlib, SciPy   | the `polyharmonics` command                                 |
| `scipy`     | SciPy ≥ 1.15                     | comparisons with `scipy.special`, Lebedev rules above order 31 |
| `plot`      | Matplotlib                       | `polyharmonics.plotting`, `SHCoeffs.plot`, `.plot()` of objects |
| `plotly`    | Plotly                           | interactive plots (`backend="plotly"`)                      |
| `jupyter`   | ipywidgets, Matplotlib           | the notebook explorer `polyharmonics.widgets.explore`       |
| `cache`     | platformdirs                     | the standard directory of the disk cache (`polyharmonics.cache`) |
| `array-api` | array-api-compat                 | detecting PyTorch, JAX, CuPy... arrays in the `*_all` functions |
| `pandas`    | pandas                           | `expression_dataframe` and `value_dataframe`                |
| `all`       | all of the above                 |                                                             |

```bash
pip install "polyharmonics[plot,plotly]"
pip install "polyharmonics[all]"
```

## Command line interface

Install the `cli` extra first (`pip install "polyharmonics[cli]"`). Run
`polyharmonics --help`, or `polyharmonics COMMAND --help` for the options of a command.
`python -m polyharmonics` works as well.

Commands by area (`polyharmonics --help` groups them the same way):

| Area | Commands |
| --- | --- |
| Functions | `legendre DEGREE`, `associated-legendre N:M`, `spherical-harmonic N:M`, `zonal N` |
| Other families | `gegenbauer N ALPHA`, `jacobi N ALPHA BETA`, `spin S N M`, `hyperspherical N --d D`, `solid-harmonic N M`, `harmonic-basis N`, `harmonic-projection EXPR`, `zernike N M`, `zernike-index` |
| Analysis on the sphere | `quad nodes\|bench\|orthocheck`, `expand EXPR L`, `series EXPR`, `funk-hecke EXPR N`, `addition-theorem N TH1 PHI1 TH2 PHI2` |
| Coupling and rotations | `wigner-3j`, `wigner-6j`, `clebsch-gordan`, `gaunt`, `harmonic-product`, `legendre-product`, `wigner-d J ALPHA BETA GAMMA`, `rotate COEFFS ALPHA BETA GAMMA` |
| Applications | `orbital N L M`, `multipole --charge Q,X,Y,Z ...` |
| Tables and export | `table FUNCTION N_MAX`, `export KIND SPEC` (LaTeX, MathML, C, Fortran, Julia, Rust, Python) |
| Plots | `plot2d`, `plotsh N:M` (or `--pyramid L`, `--html`), `plotvsh N M`, `plotdisk N M`, `animate N:M -o FILE.gif`, `plotbench PATH` |
| Verification, benchmarks, cache | `selfcheck`, `accuracy FUNCTION`, `benchmark symbolic\|numeric\|report`, `report build\|compare`, `cache info\|clear` |

`DEGREE` is an integer, a comma-separated list or a range (`2`, `0,1,5`, `0..10`), and
`N:M` is a pair or a list of pairs (`2:1` or `2:1,3:-2`) where either side may be a range:
`0..3:1`, `4:-2..2`, `3:*` (every order) or `n=0..3` (every pair up to degree 3). Negative
numbers are written as they are (`polyharmonics spin -2 2 1`, `wigner-3j 1 1 0 1 -1 0`)
and half-integers as fractions (`clebsch-gordan 1/2 1/2 1/2 -1/2 1 0`). Results are printed
to standard output and messages to standard error; invalid arguments exit with code 2.

Global options: `--quiet/-q` (no progress messages), `--no-cache` and `--cache-dir PATH`
(the disk cache of symbolic results), and `--install-completion` to enable shell
completion (bash, zsh, fish and PowerShell).

### Printing functions

The print commands accept `--latex/-l` (LaTeX output), `--at` (alias `--eval`: evaluate
at the given points), `--color/-c` and `--time/-t` (show the calculation time). `legendre`
and `associated-legendre` also accept `--polar/-p`. Other options:

- `--format text|json|csv|latex` for scripts and pipelines. JSON is ASCII-only, with
  complex numbers as `{"re": ..., "im": ...}`; `--digits N` rounds the values and
  `--quiet/-q` prints only the values.
- `--points FILE` reads the points from a `.npy` file or a text/CSV file with one point per
  line (two columns θ, φ for `spherical-harmonic`; `-` reads standard input).
- The conventions: `--csphase`, `--normalization unnormalized|orthonormal|4pi|schmidt`,
  `--real` (real harmonics), `--diff 1|2` (derivatives, with respect to θ or `--wrt x`)
  and `--branch-cut 3` (Hobson functions for `|x| > 1` and complex `x`).
- `--backend mpmath --dps D` (arbitrary precision) or `--backend sympy` (exact values at
  exact points such as `1/3` or `pi/4`).
- `--second-kind/-Q` prints the Legendre functions of the second kind `Qₙ` and `Qₙᵐ`.

```console
$ polyharmonics legendre 0..3 --at 0.5 --format csv
function,n,x,value
P,0,0.5,1.0
P,1,0.5,0.5
P,2,0.5,-0.125
P,3,0.5,-0.4375
$ polyharmonics legendre 3 --at 1/3 --backend sympy
P₃(1/3) = -11/27
$ polyharmonics associated-legendre 2:1 --at 0.3 --backend mpmath --dps 30 -q
0.858545281275251055607142359906
```

```console
$ polyharmonics legendre 0,1,2
P₀(x) =
  1

P₁(x) =
  x

P₂(x) =
     2
  3⋅x    1
  ──── - ─
   2     2

$ polyharmonics legendre 3 --eval 0.5
P₃(0.5) = -0.4375
$ polyharmonics legendre 2 --polar --latex
P_{2}(\cos\theta) = \frac{3 \cos^{2}{\left(\theta \right)}}{2} - \frac{1}{2}
```

```console
$ polyharmonics associated-legendre 2:1,3:-2
P₂¹(x) =
         ________
        ╱      2
  3⋅x⋅╲╱  1 - x

P₃⁻²(x) =
     3
    x    x
  - ── + ─
    8    8

$ polyharmonics associated-legendre 2:1 --eval 0.5,1
P₂¹(0.5) = 1.2990381056766578
P₂¹(1.0) = 0.0
$ polyharmonics associated-legendre 2:1 --polar --eval 0.7
P₂¹(cos(0.7)) = 1.47817459498269
```

For `spherical-harmonic`, `--eval` takes `THETA:PHI` pairs (polar angle and azimuth, in
radians):

```console
$ polyharmonics spherical-harmonic 1:1
Y₁¹(θ, φ) =
      ⅈ⋅φ
  √6⋅ℯ   ⋅sin(θ)
  ──────────────
       4⋅√π

$ polyharmonics spherical-harmonic 2:1 --eval 1.0472:0.7854
Y₂¹(1.0472, 0.7854) = (0.23654257064158896+0.23654343951256238j)
$ polyharmonics spherical-harmonic 2:-1 --latex
Y_{2}^{-1}(\theta, \varphi) = - \frac{\sqrt{30} e^{- i \varphi} \sin{\left(\theta \right)} \cos{\left(\theta \right)}}{4 \sqrt{\pi}}
```

Non-ASCII output never crashes the command: when the output is redirected or piped to a
stream that is not UTF-8 (common on Windows) it is written as UTF-8, and a terminal that
cannot show some characters gets replacement characters and ASCII names instead.

### Plots

All plot commands open a window by default. With `--save/-o FILE` the figure is saved
instead (the format comes from the extension, `.png` if missing) and only shown if
`--show` is also given. An existing file is not overwritten unless `--force/-f` is given.

`plot2d` plots Legendre polynomials (`-l/--legendre DEGREE`) and associated Legendre
functions (`-a/--associated-legendre N:M`) in the same figure. Other options: `--title`,
`--xlim MIN,MAX`, `--ylim MIN,MAX`, `--eq-axes`, `--center-axes`, `--grid` and
`--polar/-p` (plot against θ in `[0, π]`).

```console
$ polyharmonics plot2d -l 0,1,2,3 -a 2:1,3:-2 --grid --ylim -2,2 -o legendre.png
Figure saved to /path/to/legendre.png
$ polyharmonics plot2d -a 2:1,3:2 --polar --center-axes -o polar.png
Figure saved to /path/to/polar.png
```

`plotsh` draws spherical harmonics in 3D: the distance to the origin is `|Re Yₙᵐ(θ, φ)|`
and the color is `Re Yₙᵐ(θ, φ)`. `--resolution` sets the number of points per angle
(default 100). `--part real|imag|abs|abs2|phase`, `--geometry radius|sphere`,
`--map mollweide|hammer|equirectangular` and `--real` choose what is drawn and how, and
`--title`, `--dpi` and `--style` (also in `plot2d`) style the figure.

```console
$ polyharmonics plotsh 2:1,3:-2 -o harmonics.png
Figure saved to /path/to/harmonics.png
$ polyharmonics plotsh 5:3 --real --map mollweide --title "S_5^3" -o map.pdf
Figure saved to /path/to/map.pdf
```

### Benchmarks

The `benchmark symbolic` commands time the different methods implemented in the package
for each requested degree (and order): for `legendre` and `associated-legendre`, the definition,
the recursions with and without cached intermediate results, the explicit expression or
the alternative recursion, and the public function; for `spherical-harmonic`, the public
function.

- Each calculation runs in a separate worker process. A calculation slower than
  `--max-time` seconds (default 60) is stopped and shown as `TIMEOUT`, and larger cases
  are then `SKIPPED` for that method. A calculation that fails is shown as `ERROR` and the
  command exits with code 1.
- `--eval` evaluates the functions at a point (`X` for `legendre`, `X` in `[-1, 1]` for
  `associated-legendre`, a single `THETA:PHI` pair for `spherical-harmonic`). Without it
  the symbolic expressions are timed.
- `--repeat K` runs every calculation K times and keeps the best time.
- `--check` (needs `--eval`) compares every value with SciPy, using SciPy's convention
  converted with `(−1)ᵐ`, and exits with code 1 if any error
  `|value − scipy| / max(|scipy|, 1)` is larger than `--rtol` (default `1e-9`).
- `--csv PATH` also saves the results (`.csv` is added if missing). An existing file is
  not overwritten unless `--force/-f` is given. `--plot` plots the results.

```bash
# Each command prints a table of times and, with --check, a table of errors against SciPy
polyharmonics benchmark symbolic associated-legendre 3:-2,2:1,4:3 --eval 0.3 --check
polyharmonics benchmark symbolic spherical-harmonic 2:1,4:-3 --eval 1.0:0.5 --check
polyharmonics benchmark symbolic legendre 10,20,40 --eval 0.5 --check --max-time 30 --csv leg_bench
```

The last command prints the times in seconds (they depend on your machine) and the errors
against SciPy, and saves `leg_bench.csv`. In this run the definition took longer than
30 seconds for N = 20, and the expanded symbolic polynomials lose accuracy for high degrees, unlike
the numeric recurrences used by `legendre()`:

```text
                                              Evaluation of Legendre polynomials at x = 0.5
┌────┬───────────────────────┬────────────────────────┬──────────────────────┬───────────────────────┬─────────────────────┬────────────┐
│  N │ Definition w/ storage │ Definition w/o storage │ Recursion w/ storage │ Recursion w/o storage │ Explicit expression │ legendre() │
├────┼───────────────────────┼────────────────────────┼──────────────────────┼───────────────────────┼─────────────────────┼────────────┤
│ 10 │              3.071742 │               5.352637 │             0.109406 │              0.000418 │            0.052839 │   0.000429 │
│ 20 │               TIMEOUT │                TIMEOUT │             0.534544 │              0.000968 │            0.412290 │   0.001141 │
│ 40 │               SKIPPED │                SKIPPED │             2.002710 │              0.003394 │            1.280638 │   0.003455 │
└────┴───────────────────────┴────────────────────────┴──────────────────────┴───────────────────────┴─────────────────────┴────────────┘
                                                  Error against SciPy (tolerance 1e-09)
┌────┬───────────────────────┬────────────────────────┬──────────────────────┬───────────────────────┬─────────────────────┬────────────┐
│  N │ Definition w/ storage │ Definition w/o storage │ Recursion w/ storage │ Recursion w/o storage │ Explicit expression │ legendre() │
├────┼───────────────────────┼────────────────────────┼──────────────────────┼───────────────────────┼─────────────────────┼────────────┤
│ 10 │               2.8e-17 │                2.8e-17 │              2.8e-17 │               2.8e-17 │             2.8e-17 │    2.8e-17 │
│ 20 │                     - │                      - │              0.0e+00 │               0.0e+00 │             0.0e+00 │    0.0e+00 │
│ 40 │                     - │                      - │              6.5e-10 │               4.2e-17 │             6.5e-10 │    4.2e-17 │
└────┴───────────────────────┴────────────────────────┴──────────────────────┴───────────────────────┴─────────────────────┴────────────┘
Results saved to /path/to/leg_bench.csv
```

The CSV file has an ASCII header that starts with the columns `kind`, `eval`, `n` (and
`m`), followed by one column per method. Each cell holds a time in seconds or `TIMEOUT`,
`SKIPPED` or `ERROR`. `plotbench` plots such a file (`--log` for a logarithmic time axis,
plus the same `--save`, `--force` and `--show` options as the other plot commands). It also
reads the CSV files written by polyharmonics 0.8.

```console
$ polyharmonics plotbench leg_bench.csv --log -o leg_bench.png
Figure saved to /path/to/leg_bench.png
```

The old spellings `benchmark legendre`, `benchmark associated-legendre` and
`benchmark spherical-harmonic` still work. `--memory` adds the peak memory of each
calculation and `--sizes` the size of the expression tree.

`benchmark numeric` times the numeric functions of the library against SciPy (≥ 1.15)
and measures their accuracy, in ulps, against an mpmath reference. SciPy's
Condon–Shortley phase is removed only for the accuracy check. Modes: `single` (one
`P_L^M`), `all` (every degree up to `L` in one call) and `loop` (one call per `(n, m)`).
The output gives the best of `--repeat` times, `speedup vs scipy` (above 1, polyharmonics
is faster) and the fitted scaling slope of time against `L`. `--out` saves the results
with the environment (versions, CPU, BLAS, git commit), and `benchmark report` turns them
into reports or compares two runs (`--fail-on-regression` makes it a CI gate):

```bash
polyharmonics benchmark numeric --L 8,32,128 --points 1000 --mode single,all --out results/
polyharmonics benchmark report build results/*.json --html report.html
polyharmonics benchmark report compare base.json new.json --threshold 1.2 --fail-on-regression
```

## Development

You need Python 3.11 or newer and [Poetry](https://python-poetry.org/) 2.2 or newer. The
[`Makefile`](https://github.com/ComicIvans/polyharmonics/blob/main/Makefile) wraps the usual
commands (`make help` lists all the targets):

```bash
make install             # poetry install --all-extras --with dev
make pre-commit-install  # install the git pre-commit hooks
make formatting          # format and auto-fix the code with ruff
make check-codestyle     # check formatting and lint rules with ruff (no changes)
make lint                # ruff + mypy + bandit
make test                # tests and doctests (in parallel) with coverage
make check               # everything CI runs: lint + test
make build               # build the sdist and the wheel into dist/
```

Without `make`, run the commands directly, for example `poetry install --all-extras --with
dev` and `poetry run pytest -n auto` (the tests in parallel, with pytest-xdist). See
[CONTRIBUTING.md](https://github.com/ComicIvans/polyharmonics/blob/main/CONTRIBUTING.md)
for details.

## Releases

The changes of each version are listed in
[CHANGELOG.md](https://github.com/ComicIvans/polyharmonics/blob/main/CHANGELOG.md) and on the
[GitHub Releases](https://github.com/ComicIvans/polyharmonics/releases) page. The project
follows [Semantic Versioning](https://semver.org/). Release notes are drafted by
[Release Drafter](https://github.com/release-drafter/release-drafter) from the labels of
the merged pull requests (see
[`.github/release-drafter.yml`](https://github.com/ComicIvans/polyharmonics/blob/main/.github/release-drafter.yml)).

## License

This project uses the `BSD-3-Clause` license. See
[LICENSE](https://github.com/ComicIvans/polyharmonics/blob/main/LICENSE) for more details.

## Citation

```bibtex
@misc{polyharmonics,
  author = {Iván Salido Cobo},
  title = {Polyharmonics: Orthogonal polynomials on the unit sphere},
  year = {2024},
  publisher = {GitHub},
  journal = {GitHub repository},
  howpublished = {\url{https://github.com/ComicIvans/polyharmonics}}
}
```

## Credits [![🚀 Your next Python package needs a bleeding-edge project structure.](https://img.shields.io/badge/python--package--template-%F0%9F%9A%80-brightgreen)](https://github.com/Undertone0809/python-package-template)

This project was generated with [`python-package-template`](https://github.com/Undertone0809/python-package-template).
