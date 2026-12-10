# Quadrature

`polyharmonics.quadrature` integrates on $[-1, 1]$ and on the sphere, and checks the
orthogonality of the harmonics.

## Gauss-Legendre

`gauss_legendre(n)` returns the $n$ nodes (the zeros of $P_n$) and weights
$w_i = 2 / \big((1 - x_i^2)\, P_n'(x_i)^2\big)$ of the rule that integrates exactly every
polynomial of degree $\le 2n - 1$. The default `method="newton"` runs Newton's method on
the library's own recurrence, from Tricomi's initial guesses: nodes within a few ulps of
the exact zeros and weights within about $2\cdot10^{-14}$ for $n$ up to several thousand.
`method="exact"` returns SymPy numbers and `dps=` refines the nodes with mpmath.

```python
>>> import numpy as np
>>> from polyharmonics import gauss_legendre
>>> nodes, weights = gauss_legendre(3)
>>> nodes
array([-0.77459667,  0.        ,  0.77459667])
>>> gauss_legendre(3, method="exact")
([-sqrt(15)/5, 0, sqrt(15)/5], [5/9, 8/9, 5/9])
>>> x, w = gauss_legendre(10)
>>> abs(float(w @ x**18) - 2 / 19) < 1e-15    # exact up to degree 2n - 1 = 19
True

```

## Rules on the sphere

A `SphereQuadrature` holds the polar angles, the azimuths and the weights (summing to
$4\pi$) of $\int f\, d\Omega \approx \sum_i w_i f(\theta_i, \varphi_i)$, together with its
`degree`: every spherical polynomial of degree $\le$ `degree` is integrated exactly. The
product of two harmonics of degrees $n_1$ and $n_2$ has degree $n_1 + n_2$, so the inner
products of all the harmonics of degree $\le L$ need `degree >= 2L`.

| `rule` | Points for degree $d$ | Notes |
| --- | --- | --- |
| `"gl"` | $(\lfloor d/2\rfloor + 1)(d + 1)$ | Gauss-Legendre in $\cos\theta$ times equispaced azimuths |
| `"dh"` | $(2\lfloor d/2\rfloor + 2)^2$ | Driscoll-Healy equiangular grid (north pole included) |
| `"equiangular"` | $(d+1)^2$ | Fejér's midpoint rule in $\theta$ |
| `"lebedev"` | about $(d+1)^2/3$ | octahedral rules of Lebedev and Laikov; orders 3-31 built in, 35-131 from SciPy |
| `"fibonacci"` | `npoints` | equal weights, not exact |
| `"montecarlo"` | `npoints` | seeded random points, not exact |

```python
>>> from polyharmonics import sphere_grid, sphere_quadrature, spherical_harmonic
>>> rule = sphere_quadrature(17, rule="lebedev")
>>> rule.size, rule.degree
(110, 17)
>>> round(float(rule.weights.sum()), 12)       # 4π
12.566370614359
>>> sphere_quadrature(17).size                 # Gauss-Legendre product rule
162
>>> theta, phi, weights = sphere_grid(3)       # 2-D meshgrids
>>> theta.shape
(4, 7)
>>> y = spherical_harmonic(3, 2, theta, phi)
>>> round(float(np.sum(weights * abs(y) ** 2)), 12)
1.0

```

## Inner products and orthogonality

`inner_product(f, g)` computes $\langle f, g\rangle = \int \overline{f}\, g\, d\Omega$
(antilinear in the first argument, like `numpy.vdot`), `gram_matrix(L)` the matrix of all
inner products of the harmonics of degree $\le L$, and `check_orthogonality` compares it
with its analytic value:

```python
>>> from polyharmonics import check_orthogonality, gram_matrix, inner_product
>>> y21 = lambda t, p: spherical_harmonic(2, 1, t, p)
>>> y31 = lambda t, p: spherical_harmonic(3, 1, t, p)
>>> abs(inner_product(y21, y21, L=2) - 1) < 1e-14
True
>>> abs(inner_product(y21, y31, L=3)) < 1e-15
True
>>> g = gram_matrix(4, real=True, normalization="4pi")
>>> bool(np.allclose(g, 4 * np.pi * np.eye(25)))
True
>>> report = check_orthogonality(10, rule="lebedev")
>>> report.passed, report.npoints
(True, 170)
>>> check_orthogonality(10, rule="fibonacci").passed    # not an exact rule
False

```

`quadrature_benchmark` tabulates the number of points and the error of each rule; the
command `polyharmonics quad bench` prints the same table.
