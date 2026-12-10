# Coupling and rotations

## Wigner symbols and Clebsch-Gordan coefficients

`wigner_3j`, `wigner_6j` and `clebsch_gordan` are the standard symbols (Edmonds, DLMF
34; equal to those of `sympy.physics.wigner`). The Racah sums are computed **exactly**
with Python integers, so the result is $q\sqrt{r}$ with rational $q$ and $r$: a SymPy
number with `exact=True` (default), or a float rounded once with `exact=False`, accurate
to about 1 ulp for any size of $j$. Half-integers are given as `Fraction`, SymPy
`Rational` or exact floats such as `0.5`:

```python
>>> from fractions import Fraction
>>> from polyharmonics import clebsch_gordan, wigner_3j, wigner_6j
>>> wigner_3j(2, 6, 4, 0, 0, 0)
sqrt(715)/143
>>> half = Fraction(1, 2)
>>> wigner_3j(half, half, 1, half, -half, 0)
sqrt(6)/6
>>> wigner_3j(1000, 1000, 1000, 0, 0, 0, exact=False)
0.000605958124383
>>> wigner_6j(3, 3, 3, 3, 3, 3)
-1/14
>>> clebsch_gordan(1, 1, 1, -1, 2, 0)
sqrt(6)/6
>>> from sympy.physics.wigner import wigner_3j as sympy_3j
>>> wigner_3j(3, 2, 4, 1, -2, 1) == sympy_3j(3, 2, 4, 1, -2, 1)
True

```

Arguments that break a selection rule (triangle inequality, $m_1 + m_2 + m_3 \ne 0$,
$|m| > j$...) give 0.

## Gaunt coefficients and products of harmonics

`gaunt(l1, l2, l3, m1, m2, m3)` is $\int Y_{l_1}^{m_1} Y_{l_2}^{m_2} Y_{l_3}^{m_3}\,
d\Omega$. It vanishes unless $m_1 + m_2 + m_3 = 0$, so it is the same number with or
without the Condon-Shortley phase (and equal to `sympy.physics.wigner.gaunt`).
`real=True` integrates real harmonics and `conjugate_third=True` conjugates the third
factor:

```python
>>> from polyharmonics import gaunt, legendre_product, product_expansion
>>> gaunt(1, 1, 2, 1, 1, -2)
sqrt(30)/(10*sqrt(pi))
>>> gaunt(1, 0, 1, 1, 0, 1, conjugate_third=True)
1/(2*sqrt(pi))
>>> gaunt(1, 1, 2, 1, 1, 0, real=True)
-sqrt(5)/(10*sqrt(pi))
>>> gaunt(10, 10, 20, 0, 0, 0, exact=False)
0.229099268339113

```

`product_expansion` (alias `spherical_harmonic_product`) expands a product of two
harmonics in harmonics, and `linearize_legendre` (alias `legendre_product`) a product of
Legendre polynomials (Adams-Neumann formula):

```python
>>> product_expansion(1, 0, 1, 0)
{(0, 0): 1/(2*sqrt(pi)), (2, 0): sqrt(5)/(5*sqrt(pi))}
>>> legendre_product(2, 3)       # P_2 P_3 = 9/35 P_1 + 4/15 P_3 + 10/21 P_5
{1: 9/35, 3: 4/15, 5: 10/21}

```

## Rotations

A rotation is given by its z-y-z Euler angles $(\alpha, \beta, \gamma)$ and acts
actively on the points through $R = R_z(\alpha) R_y(\beta) R_z(\gamma)$
(`rotation_matrix`). With the library's harmonics, the matrices of `wigner_D_matrix`
satisfy

$$
Y_n^m(R^{-1} r) = \sum_{m'} Y_n^{m'}(r)\, D^n_{m'm}(\alpha, \beta, \gamma), \qquad
D^n_{m'm} = e^{-im'\alpha}\, d^n_{m'm}(\beta)\, e^{-im\gamma}.
$$

Because the harmonics have no Condon-Shortley phase, these matrices are
$D^n_{m'm} = (-1)^{m'-m} D^n_{m'm}\big|_{\mathrm{CS}}$, where $D|_{\mathrm{CS}}$ is the
standard matrix of Wigner, Edmonds and SymPy's `Rotation.D`; `csphase=True` returns the
standard one (see [Conventions](../conventions.md#wigner-d-matrices)). Matrices are
indexed by `m' + n` (rows) and `m + n` (columns). `real=True` gives the real orthogonal
matrices that act on $S_n^m$ in the same way:

```python
>>> import numpy as np
>>> from polyharmonics import (rotate_coefficients, rotation_matrix, wigner_D,
...                            wigner_D_matrix, wigner_small_d)
>>> R = rotation_matrix(0.0, np.pi / 2, 0.0)       # the z axis goes to the x axis
>>> np.round(R @ [0.0, 0.0, 1.0], 12) + 0.0
array([1., 0., 0.])
>>> np.round(wigner_D_matrix(1, 0.0, np.pi / 2, 0.0, real=True), 12) + 0.0
array([[ 1.,  0.,  0.],
       [ 0.,  0., -1.],
       [ 0.,  1.,  0.]])
>>> from sympy import Symbol, pi
>>> wigner_small_d(1, 1, 0, Symbol("beta", real=True))
sqrt(2)*sin(beta/2)*cos(beta/2)
>>> wigner_small_d(2, 1, -1, pi / 3, exact=True)
1/2

```

The numeric $d$ matrices come from the eigenvectors of $J_x$ (Trapani and Navaza), which
is stable for any degree: the matrices stay unitary to about $n\cdot10^{-16}$.

## Rotating an expansion

If $f = \sum c_{nm} Y_n^m$, then $f(R^{-1} r) = \sum c'_{nm} Y_n^m(r)$ with
$c'_n = D^n c_n$ for every degree (`rotate_coefficients`, or `SHCoeffs.rotate`).
Rotating $Y_1^0 \propto z$ by 90° about $y$ gives a function proportional to $x$, which is
$(Y_1^1 - Y_1^{-1})/\sqrt2$ with these harmonics:

```python
>>> c = rotate_coefficients({(1, 0): 1.0}, 0.0, np.pi / 2, 0.0)
>>> {k: complex(np.round(v, 12)) for k, v in c.items()}
{(1, -1): (-0.707106781187+0j), (1, 0): 0j, (1, 1): (0.707106781187+0j)}
>>> np.round(rotate_coefficients([0.0, 0.0, 1.0, 0.0], 0.0, np.pi / 2, 0.0,
...                              real=True), 12) + 0.0
array([0., 0., 0., 1.])

```

A numerical check of the rotation law at a random point:

```python
>>> from polyharmonics import spherical_harmonic
>>> a, b, g = 0.3, 1.1, -0.4
>>> point = np.array([0.36, -0.48, 0.8])                     # a unit vector
>>> back = rotation_matrix(a, b, g).T @ point                # R⁻¹ r
>>> angles = lambda v: (np.arccos(v[2]), np.arctan2(v[1], v[0]))
>>> lhs = spherical_harmonic(2, 1, *angles(back))
>>> rhs = sum(spherical_harmonic(2, mp, *angles(point)) * wigner_D(2, mp, 1, a, b, g)
...           for mp in range(-2, 3))
>>> bool(np.isclose(lhs, rhs))
True

```
