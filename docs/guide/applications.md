# Applications

`polyharmonics.applications` solves the classic problems of a course on mathematical
methods, electromagnetism or quantum mechanics with the library's functions. Every
function has an exact symbolic form and a numeric one (pass the evaluation points). The
symbolic results use the radius `r`, the time `t` and the wave number `k`, exported by
the module.

## Angular momentum

`angular_momentum(expr, op)` applies $L_z = -i\partial_\varphi$,
$L_\pm = e^{\pm i\varphi}(\pm\partial_\theta + i\cot\theta\,\partial_\varphi)$, $L_x$,
$L_y$ or $L^2$ ($\hbar = 1$) to an expression in $\theta$ and $\varphi$, and
`laplace_beltrami` is $\Delta_S = -L^2$. On the library's harmonics

$$
L_z Y_n^m = m\, Y_n^m, \qquad L^2 Y_n^m = n(n+1)\, Y_n^m, \qquad
L_\pm Y_n^m = -\sqrt{(n \mp m)(n \pm m + 1)}\; Y_n^{m\pm1}.
$$

The **minus sign** of the ladder operators is the price of dropping the Condon-Shortley
phase (with `csphase=True` it is the textbook $+$):

```python
>>> from sympy import I, cos
>>> from polyharmonics import spherical_harmonic
>>> from polyharmonics.applications import (angular_momentum, angular_momentum_matrix,
...                                         ladder_coefficient, laplace_beltrami)
>>> from polyharmonics.symbols import th
>>> angular_momentum(spherical_harmonic(1, 0), "L+")      # -sqrt(2) Y_1^1
-sqrt(3)*exp(I*φ)*sin(θ)/(2*sqrt(pi))
>>> ladder_coefficient(1, 0), ladder_coefficient(1, 0, csphase=True)
(-sqrt(2), sqrt(2))
>>> laplace_beltrami(cos(th))
-2*cos(θ)
>>> Lx, Ly, Lz = (angular_momentum_matrix(1, op) for op in ("Lx", "Ly", "Lz"))
>>> (Lx * Ly - Ly * Lx - I * Lz).is_zero_matrix           # [Lx, Ly] = i Lz
True

```

## Boundary value problems

`dirichlet_ball` solves Laplace's equation inside (or outside) a sphere of radius $a$
with boundary values $f(\theta, \varphi)$: $u = \sum (r/a)^n f_{nm} Y_n^m$ inside and
$u = \sum (a/r)^{n+1} f_{nm} Y_n^m$ outside. `poisson_integral` writes the same solution
as the Poisson integral, for data that is not band-limited, and `heat_sphere` solves the
heat equation on the sphere:

```python
>>> import numpy as np
>>> from polyharmonics.applications import dirichlet_ball, heat_sphere, poisson_integral
>>> dirichlet_ball(cos(th) ** 2, 2, real=True)
r**2*(cos(θ)**2 - 1/3) + 1/3
>>> dirichlet_ball(cos(th), 1, region="exterior", a=2, real=True)
4*cos(θ)/r**2
>>> round(poisson_integral(lambda t, p: np.cos(t), 0.5, 0.0, 0.0), 12)    # r cos θ
0.5
>>> heat_sphere(1 + cos(th), 1, real=True)
1 + exp(-2*t)*cos(θ)

```

## Multipole expansions

`multipole_moments` computes $q_{nm} = \sum_i q_i\, r_i^n\, \overline{Y_n^m(\hat r_i)}$
of point charges (or a charge density) and `multipole_potential` the potential
$\Phi = \sum \frac{4\pi}{2n+1}\, q_{nm}\, Y_n^m / r^{n+1}$ outside the charges (Gaussian
units, Jackson §4.1). The potential does not depend on the phase convention, but the
moments do: here $q_{11} = +\sqrt{3/8\pi}\,(p_x - i p_y)$, while Jackson's value (with the
Condon-Shortley phase) has a minus sign.

```python
>>> from sympy import Symbol
>>> from polyharmonics.applications import (inverse_distance_expansion,
...                                         multipole_moments, multipole_potential)
>>> d = Symbol("d", positive=True)
>>> q = multipole_moments([(1, (0, 0, d)), (-1, (0, 0, -d))], 2)
>>> q[(0, 0)], q[(1, 0)], q[(2, 0)]
(0, sqrt(3)*d/sqrt(pi), 0)
>>> q = multipole_moments([(1, (0, 0, 1)), (-1, (0, 0, -1))], 1)
>>> multipole_potential(q)              # dipole p = 2 along z: p cos θ / r²
2*cos(θ)/r**2
>>> inverse_distance_expansion(1)
1/r + r'*(sin(θ)*sin(θ')*cos(φ - φ') + cos(θ)*cos(θ'))/r**2

```

The [gallery](../gallery.md#multipole-expansion) compares the expansion with the exact
potential.

## Plane waves

`plane_wave_expansion` is Rayleigh's expansion
$e^{i\mathbf{k}\cdot\mathbf{x}} = \sum_l i^l (2l+1)\, j_l(kr)\, P_l(\hat k\cdot\hat x)$
(DLMF 10.60.7), or its form with harmonics:

```python
>>> from polyharmonics.applications import plane_wave_expansion
>>> plane_wave_expansion(1, form="legendre")
3*I*cos(θ)*jn(1, k*r) + jn(0, k*r)

```

## Hydrogen-like atoms

`hydrogen_orbital` is $\psi_{n\ell m} = R_{n\ell}(r)\, Y_\ell^m(\theta, \varphi)$ in atomic
units, so it equals $(-1)^m$ times `Psi_nlm` of `sympy.physics.hydrogen`. With
`real=True` the angular part is $S_\ell^m$, the real orbitals of chemistry
(`orbital_label`):

```python
>>> from polyharmonics.applications import (hydrogen_energy, hydrogen_orbital,
...                                         hydrogen_radial, orbital_label)
>>> hydrogen_radial(2, 1)
sqrt(6)*r*exp(-r/2)/12
>>> hydrogen_orbital(2, 1, 1, real=True)
sqrt(2)*r*exp(-r/2)*sin(θ)*cos(φ)/(8*sqrt(pi))
>>> hydrogen_energy(2)
-1/8
>>> orbital_label(1, 1), orbital_label(2, -2), orbital_label(3, 0)
('px', 'dxy', 'fz3')

```

The [gallery](../gallery.md#hydrogen-orbitals) draws some of them.

References: Jackson, *Classical Electrodynamics*, §3.6 and §4.1; Griffiths,
*Introduction to Quantum Mechanics*, ch. 4; Sakurai, *Modern Quantum Mechanics*, §3.6;
DLMF 10.60.7 and 18.12.8.
