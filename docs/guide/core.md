# Core functions

The four core functions share one style:

- `legendre(n, /, *, polar=False, at=None, backend="numpy", dps=None, verify=False)`
- `associated_legendre(n, m, /, *, polar=False, at=None, csphase=False,
  normalization="unnormalized", diff_n=0, wrt="theta", branch_cut=2, backend="numpy",
  dps=None, verify=False)`
- `spherical_harmonic(n, m, /, th=None, phi=None, *, theta=None, real=False,
  csphase=False, normalization="orthonormal", diff_n=0, backend="numpy", dps=None,
  verify=False)`
- `real_spherical_harmonic(n, m, /, th=None, phi=None, *, ...)`, the same as
  `spherical_harmonic(..., real=True)`.

The degree and order are positional-only, every option is a keyword, and `theta=` is an
alias of `th` (passing both raises `TypeError`). Without points the result is a SymPy
expression; with points it is a float, a complex number or a NumPy array of the shape of
the points.

## Legendre polynomials

```python
>>> import numpy as np
>>> from polyharmonics import legendre
>>> legendre(4)
35*x**4/8 - 15*x**2/4 + 3/8
>>> legendre(4, polar=True)
35*cos(θ)**4/8 - 15*cos(θ)**2/4 + 3/8
>>> legendre(4, at=0.3)
0.0729375
>>> legendre(1000, at=[-0.5, 0.25, 0.9])
array([-0.01916825,  0.00234443, -0.01316843])

```

$P_n(x)$ is a polynomial, so any real `x` is accepted, also outside $[-1, 1]$.

## Associated Legendre functions

$P_n^m(x) = (1 - x^2)^{m/2}\, \frac{d^m}{dx^m} P_n(x)$ for $m \ge 0$, **without** the
Condon-Shortley phase, and $P_n^{-m} = (-1)^m \frac{(n-m)!}{(n+m)!} P_n^m$:

```python
>>> from polyharmonics import associated_legendre
>>> associated_legendre(2, 1)
3*x*sqrt(1 - x**2)
>>> associated_legendre(2, -1)
-x*sqrt(1 - x**2)/2
>>> associated_legendre(2, 1, polar=True)
3*sin(θ)*cos(θ)
>>> associated_legendre(2, 3)          # |m| > n gives 0
0
>>> associated_legendre(2, 1, at=[-0.5, 0.5])
array([-1.29903811,  1.29903811])

```

In polar form $\sqrt{1 - x^2}$ is written as $\sin\theta$ with its sign, so the
expression and the numbers agree for every real $\theta$, also outside $[0, \pi]$. In
Cartesian form the points must lie in $[-1, 1]$ when $m \ne 0$:

```python
>>> associated_legendre(2, 1, at=1.5)
Traceback (most recent call last):
  ...
ValueError: the points in at must lie in [-1, 1] when m != 0 or diff_n > 0 (use polar=True to pass angles, or branch_cut=3 for |x| > 1)

```

`branch_cut=3` gives the Hobson functions, defined off $[-1, 1]$ and for complex
arguments (see [Precision, backends and branch cuts](precision.md#hobson-functions)).

## Spherical harmonics

$Y_n^m(\theta, \varphi) = \sqrt{\frac{2n+1}{4\pi}\frac{(n-m)!}{(n+m)!}}\,
P_n^m(\cos\theta)\, e^{im\varphi}$, orthonormal on the unit sphere:

```python
>>> from polyharmonics import spherical_harmonic
>>> spherical_harmonic(1, 1)
sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
>>> spherical_harmonic(1, -1)
-sqrt(6)*exp(-I*φ)*sin(θ)/(4*sqrt(pi))
>>> spherical_harmonic(2, 1, 1.0, 0.5)
(0.30824046493473833+0.16839253346445512j)
>>> spherical_harmonic(2, 1, theta=1.0, phi=0.5) == spherical_harmonic(2, 1, 1.0, 0.5)
True

```

A quick numerical check that $Y_3^2$ has unit norm, on a midpoint grid:

```python
>>> N = 200
>>> theta = (np.arange(N) + 0.5) * np.pi / N
>>> phi = (np.arange(2 * N) + 0.5) * np.pi / N
>>> Y = spherical_harmonic(3, 2, th=theta[:, None], phi=phi[None, :])
>>> dA = np.sin(theta)[:, None] * (np.pi / N) ** 2
>>> round(float(np.sum(np.abs(Y) ** 2 * dA)), 6)
1.0

```

The [quadrature](quadrature.md) page has rules that make such integrals exact.

## Real spherical harmonics

The real (tesseral) harmonics are built from $\cos m\varphi$ and $\sin |m|\varphi$, with
no complex numbers and no extra sign: $S_1^1$, $S_1^{-1}$ and $S_1^0$ are positive
multiples of $x$, $y$ and $z$.

```python
>>> from polyharmonics import real_spherical_harmonic
>>> real_spherical_harmonic(1, 1)
sqrt(3)*sin(θ)*cos(φ)/(2*sqrt(pi))
>>> real_spherical_harmonic(1, -1)
sqrt(3)*sin(θ)*sin(φ)/(2*sqrt(pi))
>>> real_spherical_harmonic(2, -2)
sqrt(15)*sin(θ)**2*sin(2*φ)/(4*sqrt(pi))
>>> real_spherical_harmonic(1, 1, th=1.0, phi=0.5)
0.3608135392488673

```

## Phase and normalization

`csphase=True` multiplies by $(-1)^m$, the Condon-Shortley phase of SciPy and most
physics texts. `normalization` is one of `"unnormalized"`, `"orthonormal"`, `"4pi"` and
`"schmidt"` (the type alias `polyharmonics.Norm`); the default is `"unnormalized"` for
$P_n^m$ and `"orthonormal"` for the harmonics:

```python
>>> associated_legendre(1, 1, polar=True, csphase=True)
-sin(θ)
>>> associated_legendre(2, 1, polar=True, normalization="orthonormal")
sqrt(15)*sin(θ)*cos(θ)/2
>>> spherical_harmonic(1, 1, normalization="schmidt")
sqrt(2)*exp(I*φ)*sin(θ)/2
>>> real_spherical_harmonic(2, 1, normalization="4pi")
sqrt(15)*sin(θ)*cos(θ)*cos(φ)

```

The [Conventions](../conventions.md) page has the table of factors.

## Symbols

The expressions use three real symbols, `x`, `th` ($\theta$, also `theta`) and `phi`
($\varphi$), importable from `polyharmonics` or `polyharmonics.symbols`. Because they are
declared real, `re`, `im`, `Abs` and `conjugate` simplify:

```python
>>> from sympy import conjugate, integrate, pi, re, simplify, sin
>>> from polyharmonics.symbols import x, th, phi
>>> legendre(2).subs(x, 1)
1
>>> simplify(re(spherical_harmonic(1, 1)))
sqrt(6)*sin(θ)*cos(φ)/(4*sqrt(pi))
>>> Y = spherical_harmonic(2, 1)
>>> integrate(simplify(Y * conjugate(Y)) * sin(th), (phi, 0, 2 * pi), (th, 0, pi))
1

```

A symbol made with `sympy.Symbol("x")`, without assumptions, is a different symbol for
SymPy: use the ones above.

## Converting expansion coefficients

`convert_coefficients` rescales the coefficients $c_{nm}$ of an expansion
$f = \sum c_{nm} F_{nm}$ when the harmonics change convention, so that $f$ stays the same.
A convention is a pair `(normalization, csphase)`; the coefficients are a packed array
(index `n*n + n + m`) or a dict `{(n, m): c}`, and SymPy values are converted exactly:

```python
>>> from polyharmonics import convert_coefficients
>>> c = [0.0, 0.0, 0.0, 1.0]  # f = Y_1^1
>>> convert_coefficients(c, from_=("orthonormal", False), to=("4pi", True))
array([ 0.        ,  0.        ,  0.        , -0.28209479])
>>> from sympy import Integer
>>> convert_coefficients({(2, 1): Integer(1)}, from_=("orthonormal", False),
...                      to=("schmidt", False), real=True)
{(2, 1): sqrt(5)/(2*sqrt(pi))}

```

## Input validation

- `n` must be a non-negative integer (Python or NumPy). Floats, bools and strings raise
  `TypeError`; a negative `n` raises `ValueError`.
- `m` can be any integer; $|m| > n$ gives 0 (symbolic) or zeros (numeric).
- Points must be real numbers or array-likes of real numbers. Only `branch_cut=3` accepts
  complex points; the `"mpmath"` and `"sympy"` backends also accept exact inputs such as
  `"0.1"`, `Fraction(1, 3)` or `sympy.pi / 4`.
- The harmonics need both angles or neither, with broadcastable shapes.
- Flags (`polar`, `csphase`, `real`) must be bools; `diff_n` is 0, 1 or 2 and
  `branch_cut` is 2 or 3. Invalid strings for `normalization`, `wrt` or `backend` raise
  `ValueError`.

## Caches

The symbolic paths cache intermediate expressions in memory; numeric evaluation never
uses them. `polyharmonics.clear_cache()` frees the memory, and the opt-in
[disk cache](cache.md) keeps symbolic results between processes.
