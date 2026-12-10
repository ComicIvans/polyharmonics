# Expansions and series

## Spherical harmonic expansions

A band-limited function on the sphere is a finite series

$$
f(\theta, \varphi) = \sum_{n=0}^{L} \sum_{m=-n}^{n} c_{nm}\, F_n^m(\theta, \varphi),
$$

where $F_n^m$ are the complex or real harmonics of the library in a given convention.
`polyharmonics.expansion` is a readable reference implementation of the analysis,
synthesis and spectra of such series (not a competitor of pyshtools, healpy or ducc0).

### Coefficients: `SHCoeffs`

`SHCoeffs` holds the coefficients in the packed layout (`c[n*n + n + m]`) with their
convention. It evaluates the series, converts between conventions and between the
complex and real bases, truncates, rotates and supports `+`, `-` and scalar
multiplication:

```python
>>> import numpy as np
>>> from polyharmonics import SHCoeffs, power_spectrum, sh_expand, sh_synthesize
>>> c = SHCoeffs({(1, 0): 2.0, (2, -1): 1.0})
>>> c
SHCoeffs(L=2, real=False, csphase=False, normalization='orthonormal', dtype=float64)
>>> c[1, 0], c[1]
(2.0, array([0., 2., 0.]))
>>> round(c.evaluate(0.0, 0.0).real, 12)    # 2 Y_1^0 at the north pole
0.977205023806
>>> d = c.convert(normalization="4pi")
>>> round(d[1, 0], 12)
0.564189583548

```

### Analysis and synthesis

`sh_expand(f, L)` computes the coefficients of a callable, a SymPy expression or samples,
by quadrature on the grid of `expansion_grid` (by default $L + 1$ Gauss-Legendre nodes in
$\cos\theta$ times $2L + 1$ azimuths): an FFT in $\varphi$ followed by a Gauss sum in
$\theta$. The coefficients of a function of degree $\le L$ are exact up to rounding;
higher degrees alias onto lower ones. `method="lstsq"` fits scattered data by least
squares. `sh_synthesize` is the inverse:

```python
>>> c = sh_expand(lambda t, p: np.cos(t), 2)     # cos θ = sqrt(4π/3) Y_1^0
>>> round(c[1, 0].real, 12), round(float(np.sqrt(4 * np.pi / 3)), 12)
(2.046653415893, 2.046653415893)
>>> c = SHCoeffs({(0, 0): 1.0, (2, 1): 0.5}, real=True)
>>> values = sh_synthesize(c)
>>> values.shape
(3, 5)
>>> sh_expand(values, 2, real=True).allclose(c)
True

```

`sh_expand_symbolic` integrates exactly with SymPy:

```python
>>> from sympy import cos, sin
>>> from polyharmonics import sh_expand_symbolic
>>> from polyharmonics.symbols import th, phi
>>> sh_expand_symbolic(cos(th), 1)[(1, 0)]
2*sqrt(3)*sqrt(pi)/3
>>> c = sh_expand_symbolic(sin(th) * cos(phi), 1, real=True, normalization="4pi")
>>> {k: v for k, v in c.items() if v != 0}
{(1, 1): sqrt(3)/3}

```

### Power spectrum

`power_spectrum` returns, for every degree, the energy $S_n = \int |f_n|^2\, d\Omega$ of
the component of degree $n$. It does not depend on the convention, and Parseval's
theorem reads $\int |f|^2\, d\Omega = \sum_n S_n$. `mean=True` divides by $4\pi$ (the
pyshtools convention); `cross_spectrum` does the same for $\int f_n\,\overline{g_n}\,
d\Omega$:

```python
>>> power_spectrum({(1, 0): 1.0, (1, 1): 1.0, (2, -1): 2.0})
array([0., 2., 4.])
>>> power_spectrum(SHCoeffs({(1, 0): 1.0}, normalization="4pi"), mean=True)
array([0., 1.])

```

## Legendre series

`legendre_series(f, N)` expands a function on $[-1, 1]$ (or any interval $[a, b]$) as
$f = \sum a_n P_n$ with $a_n = \frac{2n+1}{2}\int_{-1}^1 f P_n\, dx$. The default
`method="exact"` integrates with SymPy, using closed forms for polynomials, exponentials,
powers of $(1 - x^2)$ and piecewise functions (`Abs`, `sign`, `Heaviside`, `Max`,
`Min`, `Piecewise`); `method="quadrature"` uses Gauss-Legendre for any callable.
The result is a `LegendreSeries` with the coefficients, partial sums, $L^2$ errors and
convergence data:

```python
>>> from sympy import Abs, Rational, exp, sign, sqrt
>>> from polyharmonics import legendre_series
>>> from polyharmonics.symbols import x
>>> legendre_series(Abs(x), 6).coefficients
(1/2, 0, 5/8, 0, -3/16, 0, 13/128)
>>> legendre_series(sign(x), 5).coefficients
(0, 3/2, 0, -7/8, 0, 11/16)
>>> t = Rational(1, 2)    # generating function: the coefficients are t^n
>>> legendre_series(1 / sqrt(1 - 2 * x * t + t**2), 5).coefficients
(1, 1/2, 1/4, 1/8, 1/16, 1/32)
>>> s = legendre_series(lambda v: np.exp(v), 12, method="quadrature")
>>> bool(abs(s(0.5) - np.exp(0.5)) < 1e-13)
True

```

`associated_legendre_series(f, m, N)` does the same in the functions $P_n^m$ of a fixed
order.

## Laplace series

`laplace_series(f, L)` expands a function of $(\theta, \varphi)$ in the orthonormal
harmonics, $f_{nm} = \int f\, \overline{Y_n^m}\, d\Omega$ (or in $S_n^m$ with
`real=True`). Conditions on $\theta$, such as a polar cap, become conditions on
$x = \cos\theta$:

```python
>>> from sympy import Heaviside, pi
>>> from polyharmonics import laplace_series
>>> s = laplace_series(sin(th) * cos(phi), 1)
>>> s.coefficients[(1, 1)], s.coefficients[(1, -1)]
(sqrt(6)*sqrt(pi)/3, -sqrt(6)*sqrt(pi)/3)
>>> laplace_series(Heaviside(th - pi / 3), 1).coefficients[(1, 0)]
-3*sqrt(3)*sqrt(pi)/8

```

The [gallery](../gallery.md#series-convergence) shows the convergence of a Legendre
series.
