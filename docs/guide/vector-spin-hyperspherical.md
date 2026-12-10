# Vector, spin and hyperspherical harmonics

All three families extend the library's convention: orthonormal, **without** the
Condon-Shortley phase unless `csphase=True`.

## Vector spherical harmonics

With the scalar $Y_n^m$, the vector spherical harmonics are the fields

- $\mathbf{Y}_n^m = Y_n^m\, \hat r$ (radial),
- $\boldsymbol{\Psi}_n^m = r\nabla Y_n^m = \partial_\theta Y\, e_\theta +
  \sin^{-1}\theta\, \partial_\varphi Y\, e_\varphi$ (gradient),
- $\boldsymbol{\Phi}_n^m = \hat r \times \boldsymbol{\Psi}_n^m$ (toroidal),

the fields of Barrera, Estévez and Giraldo (1985) up to $(-1)^m$. They are orthogonal,
with $\|\mathbf{Y}\|^2 = 1$ and $\|\boldsymbol\Psi\|^2 = \|\boldsymbol\Phi\|^2 = n(n+1)$;
`normalization="unit"` divides $\Psi$ and $\Phi$ by $\sqrt{n(n+1)}$. `kind="V"` and
`kind="W"` are Hill's combinations. Symbolic results are SymPy column matrices in the
basis $(\hat r, e_\theta, e_\varphi)$; numeric ones can also be Cartesian:

```python
>>> import numpy as np
>>> from polyharmonics import (surface_divergence, vector_harmonic_squared_norm,
...                            vector_spherical_harmonic)
>>> vector_spherical_harmonic(1, 0, "Psi").T
Matrix([[0, -sqrt(3)*sin(θ)/(2*sqrt(pi)), 0]])
>>> vector_harmonic_squared_norm(3, kind="Psi")
12
>>> from sympy import simplify
>>> psi = vector_spherical_harmonic(2, 1, "Psi")
>>> y = vector_spherical_harmonic(2, 1, "Y")[0]
>>> simplify(surface_divergence(psi) + 6 * y)      # ∇·Ψ = -n(n+1) Y
0
>>> w = vector_spherical_harmonic(1, 1, "Psi", [0.0, 0.0], [0.0, 2.0],
...                               basis="cartesian", real=True)
>>> bool(np.allclose(w[:, 0], w[:, 1]))          # single-valued at the pole
True

```

Numeric values come from [`surface_gradient`](all-degrees.md#surface-gradient), so the
fields are exact and finite at the poles. `surface_divergence` and `surface_curl` apply
the surface operators to a tangent field.

## Spin-weighted harmonics

$$
{}_sY_n^m(\theta, \varphi) = \sqrt{\tfrac{2n+1}{4\pi}}\, e^{im\varphi}\, d^n_{m,-s}(\theta),
$$

with the Wigner $d$ of [`polyharmonics.rotations`](coupling-rotations.md#rotations). So
${}_0Y_n^m$ *is* `spherical_harmonic(n, m)`, and ${}_sY_n^m = (-1)^m\, {}_sY_n^m|_{\text{Goldberg}}$;
`csphase=True` gives the harmonics of Goldberg et al. (1967) and of gravitational-wave codes
such as LALSuite. The operators `eth` and `eth_bar` (Newman-Penrose) raise and lower the
spin weight:

```python
>>> from polyharmonics import eth, eth_bar, spherical_harmonic, spin_weighted_harmonic
>>> spin_weighted_harmonic(0, 2, 1) == spherical_harmonic(2, 1)
True
>>> spin_weighted_harmonic(-2, 2, 2)
sqrt(5)*(cos(θ) + 1)**2*exp(2*I*φ)/(8*sqrt(pi))
>>> spin_weighted_harmonic(-2, 2, 2, th=0.0, phi=0.0)
(0.6307831305050401+0j)
>>> from sympy import sqrt
>>> Y = spin_weighted_harmonic(0, 1, 0)
>>> simplify(eth(Y, 0) - sqrt(2) * spin_weighted_harmonic(1, 1, 0))
0

```

The numeric values come from a stable Wigner $d$ (with a three-term recurrence in the
evanescent regions near the poles), accurate in relative terms even for values such as
$10^{-200}$.

## Hyperspherical harmonics

On the sphere $S^{d-1} \subset \mathbb{R}^d$, a harmonic of degree $n$ is labelled by a
chain $n = k_0 \ge k_1 \ge \cdots \ge k_{d-3} \ge |m|$ and is a product of orthonormal
Gegenbauer polynomials and $e^{im\varphi}/\sqrt{2\pi}$. For $d = 3$ it is exactly the
library's $Y_n^m$. The angles are $(\theta_1, \ldots, \theta_{d-2}, \varphi)$:

```python
>>> from polyharmonics import (dimension_of_harmonics, funk_hecke_d, harmonic_indices,
...                            hyperspherical_harmonic, zonal_harmonic_d)
>>> hyperspherical_harmonic(1, (1,), d=3)            # Y_1^1
sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
>>> hyperspherical_harmonic(1, (0, 0), d=4)          # a harmonic on S³
sqrt(2)*cos(θ₁)/pi
>>> harmonic_indices(1, 4)
[(0, 0), (1, -1), (1, 0), (1, 1)]
>>> [dimension_of_harmonics(n, 4) for n in range(4)]
[1, 4, 9, 16]

```

The addition theorem and the Funk-Hecke formula hold in any dimension, with the
Gegenbauer polynomials $C_n^{(d-2)/2}$ in place of $P_n$:

```python
>>> zonal_harmonic_d(2, 4)
6*x**2/pi**2 - 3/(2*pi**2)
>>> from polyharmonics.symbols import x
>>> [funk_hecke_d(x**2, n, 4) for n in range(3)]
[pi**2/2, 0, pi**2/6]

```
