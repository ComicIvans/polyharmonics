# Harmonic polynomials

Spherical harmonics are the restrictions to the unit sphere of the **harmonic
homogeneous polynomials**, the polynomials $h$ in the Cartesian variables with
$\Delta h = 0$. Those of degree $n$ in three variables form a space $H_n$ of dimension
$2n + 1$, with the regular solid harmonics $r^n Y_n^m$ as a basis.

`polyharmonics.harmonic_polynomials` works with exact SymPy expressions in the real
Cartesian symbols `X`, `Y`, `Z` (also exported by `polyharmonics`). They are different
from `x = cos θ`, the variable of the Legendre functions: passing an expression in `x`,
`θ` or `φ` raises `ValueError`. `vars=` selects other variables and dimensions.

## Solid harmonics

`solid_harmonic(n, m)` is the regular $r^n Y_n^m$ (or the irregular $r^{-n-1} Y_n^m$ with
`kind="irregular"`), by default with Racah's normalization $\sqrt{4\pi/(2n+1)}$, which
gives polynomials with simple coefficients:

```python
>>> from polyharmonics import (dim_harmonic, fischer_decomposition,
...                            harmonic_polynomial_basis, is_harmonic, kelvin_transform,
...                            project_onto_harmonics, solid_harmonic)
>>> from polyharmonics.symbols import X, Y, Z
>>> solid_harmonic(2, 0)
-X**2/2 - Y**2/2 + Z**2
>>> solid_harmonic(1, 1)
sqrt(2)*X/2 + sqrt(2)*I*Y/2
>>> solid_harmonic(2, 1, real=True)
sqrt(3)*X*Z
>>> solid_harmonic(1, 0, normalization="orthonormal")
sqrt(3)*Z/(2*sqrt(pi))
>>> solid_harmonic(1, 0, kind="irregular")
Z/(X**2 + Y**2 + Z**2)**(3/2)
>>> round(solid_harmonic(2, 0, (0.0, 0.0, 2.0), real=True), 12)
4.0

```

`harmonic_polynomial_basis(n)` returns a basis of $H_n$ and `dim_harmonic(n, d)` its
dimension in $d$ variables:

```python
>>> harmonic_polynomial_basis(1)
[Y, Z, X]
>>> [dim_harmonic(n) for n in range(5)], dim_harmonic(2, 4)
([1, 3, 5, 7, 9], 9)
>>> is_harmonic(X**2 - Y**2), is_harmonic(X**2)
(True, False)

```

## Fischer decomposition

Every polynomial splits uniquely as $p = h_0 + |x|^2 h_1 + |x|^4 h_2 + \cdots$ with
harmonic $h_k$ (the Fischer or Gauss decomposition). On the unit sphere $|x| = 1$, so this
is the exact, finite expansion of $p$ in spherical harmonics, and
`project_onto_harmonics` returns its component of one degree:

```python
>>> fischer_decomposition(X**2)
{0: 2*X**2/3 - Y**2/3 - Z**2/3, 1: 1/3}
>>> fischer_decomposition(X**2 + Y**2 + Z**2)
{1: 1}
>>> project_onto_harmonics(X**3 + X, 1)
8*X/5

```

## Kelvin transform

`kelvin_transform` maps $f(x)$ to $|x|^{2-d} f(x / |x|^2)$, which takes harmonic
functions to harmonic functions (and regular solid harmonics to irregular ones):

```python
>>> kelvin_transform(Z)
Z/(X**2 + Y**2 + Z**2)**(3/2)
>>> kelvin_transform(kelvin_transform(X*Y))
X*Y

```
