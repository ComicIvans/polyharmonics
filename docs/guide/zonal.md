# Zonal harmonics and Funk-Hecke

## Zonal harmonics and the addition theorem

The orthonormal zonal harmonic of degree $n$ is $Z_n(t) = \frac{2n+1}{4\pi} P_n(t)$, a
function of $t = \xi\cdot\eta$, the cosine of the angle between two points of the
sphere. By the **addition theorem** it is the reproducing kernel of the space $H_n$ of
harmonics of degree $n$:

$$
\sum_{m=-n}^{n} Y_n^m(\xi)\, \overline{Y_n^m(\eta)} = \frac{2n+1}{4\pi} P_n(\xi\cdot\eta).
$$

The phase cancels in $Y\overline{Y}$, so the theorem holds with or without the
Condon-Shortley phase. Taking $\xi = \eta$ gives **Unsöld's theorem**,
$\sum_m |Y_n^m|^2 = \frac{2n+1}{4\pi}$.

```python
>>> from polyharmonics import (addition_theorem_check, funk_hecke, heat_kernel,
...                            poisson_kernel, unsold, zonal_harmonic)
>>> zonal_harmonic(2)
5*(3*x**2/2 - 1/2)/(4*pi)
>>> zonal_harmonic(2, at=1.0)
0.3978873577297384
>>> unsold(3)
7/(4*pi)
>>> unsold(3, 0.7, 2.0)
0.5570423008216337
>>> lhs, rhs = addition_theorem_check(3, 0.4, 1.0, 1.3, -2.0)
>>> abs(lhs - rhs) < 1e-15
True

```

`reproducing_kernel(n, u, v)` evaluates the left-hand side at points given as
$(\theta, \varphi)$ pairs or unit vectors.

## The Funk-Hecke formula

Every rotation-invariant integral operator is diagonal on the harmonics: for a kernel
$f(\xi\cdot\eta)$ and any $Y \in H_n$,

$$
\int_{S^2} f(\xi\cdot\eta)\, Y(\eta)\, d\sigma(\eta) = \lambda_n Y(\xi), \qquad
\lambda_n = 2\pi \int_{-1}^{1} f(t)\, P_n(t)\, dt.
$$

`funk_hecke(f, n)` computes $\lambda_n$ exactly for SymPy kernels (including piecewise
ones) and by quadrature for callables:

```python
>>> from sympy import Max, Piecewise, Rational
>>> from polyharmonics.symbols import x
>>> funk_hecke(x**2, 0), funk_hecke(x**2, 1), funk_hecke(x**2, 2)
(4*pi/3, 0, 8*pi/15)
>>> [funk_hecke(Max(x, 0), n) for n in range(4)]    # Lambertian (clamped cosine)
[pi, 2*pi/3, pi/4, 0]
>>> [funk_hecke(Piecewise((1, x > 0), (0, True)), n) for n in range(4)]
[2*pi, pi, 0, -pi/4]
>>> r = Rational(1, 2)    # Poisson kernel: λ_n = 4π r^n
>>> funk_hecke((1 - r**2) / (1 - 2 * r * x + r**2) ** Rational(3, 2), 3)
pi/2

```

`poisson_kernel(r)` (with the $1/(4\pi)$, so $\lambda_n = r^n$) and `heat_kernel(tau)`
($\lambda_n = e^{-n(n+1)\tau}$) are ready-made kernels, and `apply_funk_hecke` applies a
kernel to a whole expansion:

```python
>>> import numpy as np
>>> from polyharmonics import apply_funk_hecke
>>> funk_hecke(poisson_kernel(0.25), 2)
0.0625
>>> round(funk_hecke(heat_kernel(0.5), 1), 12)    # e^{-2·0.5}
0.367879441171
>>> apply_funk_hecke(poisson_kernel(0.5), [1.0, 1.0, 1.0, 1.0])
array([1. , 0.5, 0.5, 0.5])

```

The same formulas in any dimension are in
[hyperspherical harmonics](vector-spin-hyperspherical.md#hyperspherical-harmonics)
(`zonal_harmonic_d`, `funk_hecke_d`).
