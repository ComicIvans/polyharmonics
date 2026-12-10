# Conventions

Spherical harmonics come in many conventions, and two libraries rarely agree on all of
them: the sign of $P_n^m$, the normalization, the meaning of a negative order, the real
basis, the order of the angles and the direction of a rotation. This page states the
choices of polyharmonics and gives the **exact** relations with SciPy, SymPy, mpmath and
pyshtools. Every relation below that involves SciPy, SymPy or mpmath is a doctest, so it
is checked against the installed versions.

## Summary

| Choice | polyharmonics |
| --- | --- |
| Angles | radians; $\theta \in [0, \pi]$ the polar angle (colatitude), $\varphi$ the azimuth |
| Argument order | `spherical_harmonic(n, m, th, phi)`: degree, order, polar angle, azimuth |
| $P_n^m$, $m \ge 0$ | $(1 - x^2)^{m/2}\, \dfrac{d^m}{dx^m} P_n(x)$, **no** Condon-Shortley phase |
| $P_n^{-m}$ | $(-1)^m \dfrac{(n-m)!}{(n+m)!} P_n^m$ |
| $Y_n^m$ | $\sqrt{\dfrac{2n+1}{4\pi}\dfrac{(n-m)!}{(n+m)!}}\, P_n^m(\cos\theta)\, e^{im\varphi}$, orthonormal |
| $Y_n^{-m}$ | $(-1)^m\, \overline{Y_n^m}$ |
| Real $S_n^m$ | $\sqrt2\,\operatorname{Re} Y_n^m$ ($m > 0$), $Y_n^0$, $\sqrt2\,\operatorname{Im} Y_n^{\lvert m\rvert}$ ($m < 0$) |
| Wigner $D$ | $D_{\text{lib}} = (-1)^{m'-m} D_{\text{CS}}$, z-y-z Euler angles, active rotations |
| Ladder operators | $L_\pm Y_n^m = -\sqrt{(n \mp m)(n \pm m + 1)}\; Y_n^{m \pm 1}$ |

`csphase=True` and `normalization=` switch every function to another convention, so the
defaults never force a choice on you.

## The Condon-Shortley phase

Most physics texts, SciPy, SymPy and mpmath multiply $P_n^m$ by the Condon-Shortley
phase $(-1)^m$. polyharmonics does **not**, as in geodesy, geomagnetism and pyshtools:

$$
P_n^m\big|_{\text{lib}} = (-1)^m\, P_n^m\big|_{\text{CS}},
\qquad
Y_n^m\big|_{\text{lib}} = (-1)^m\, Y_n^m\big|_{\text{CS}}
\qquad \text{for every } m, \text{ negative ones included.}
$$

The relation holds for $m < 0$ too because both conventions define $P_n^{-m}$ with the
same formula relative to their own $P_n^m$. Four consequences are worth stating
explicitly, because each one is a common source of sign errors:

1. **Real harmonics need no extra sign.** With the library's $Y$,
   $S_n^m = \sqrt2\,\operatorname{Re} Y_n^m$ and $\sqrt2\,\operatorname{Im} Y_n^{|m|}$, with
   no $(-1)^m$: the sign is already right ($S_1^1 \propto x$, $S_1^{-1} \propto y$). Texts
   that start from the Condon-Shortley $Y$ write $(-1)^m \sqrt2\,\operatorname{Re} Y_n^m$
   for the same functions.
2. **Negative orders**: $Y_n^{-m} = (-1)^m \overline{Y_n^m}$ holds in both conventions.
3. **Gaunt coefficients do not depend on the phase.** The integral of three harmonics
   vanishes unless $m_1 + m_2 + m_3 = 0$, so the factor $(-1)^{m_1+m_2+m_3}$ between the
   conventions is 1. Clebsch-Gordan coefficients and 3j symbols do not involve $Y$ at
   all. **Wigner $D$ matrices do** depend on the phase (see [below](#wigner-d-matrices)).
4. **Derivatives and the ladder operators change sign.** See
   [Derivatives](#derivatives-and-ladder-operators).

```python
>>> from polyharmonics import associated_legendre, spherical_harmonic
>>> associated_legendre(1, 1, polar=True)
sin(θ)
>>> associated_legendre(1, 1, polar=True, csphase=True)
-sin(θ)
>>> spherical_harmonic(2, -1)
-sqrt(30)*exp(-I*φ)*sin(θ)*cos(θ)/(4*sqrt(pi))

```

## Normalizations

`normalization` is one of `"unnormalized"`, `"orthonormal"`, `"4pi"` and `"schmidt"` (the
type alias `polyharmonics.Norm`). The default is `"unnormalized"` for $P_n^m$ and
`"orthonormal"` for the harmonics. With $r = (n-m)!/(n+m)!$ (signed $m$) and
$\delta = 1$ for $m = 0$, $0$ otherwise, the function is $N\,P_n^m(x)$ or
$N\,P_n^m(\cos\theta)\,e^{im\varphi}$ with

| `normalization` | $N$ for `associated_legendre` | $N$ for `spherical_harmonic` | $\int \lvert Y_n^m\rvert^2\, d\Omega$ |
| --- | --- | --- | --- |
| `"unnormalized"` | $1$ | $1$ | |
| `"orthonormal"` | $\sqrt{\frac{2n+1}{2}\, r}$ | $\sqrt{\frac{2n+1}{4\pi}\, r}$ | $1$ |
| `"4pi"` | $\sqrt{(2-\delta)(2n+1)\, r}$ | $\sqrt{(2n+1)\, r}$ | $4\pi$ |
| `"schmidt"` | $\sqrt{(2-\delta)\, r}$ | $\sqrt{r}$ | $\frac{4\pi}{2n+1}$ |

- The `"orthonormal"` $P_n^m$ are orthonormal on $[-1, 1]$; they are SciPy's
  `assoc_legendre_p(..., norm=True)` up to the phase.
- The `"4pi"` (geodesy) and `"schmidt"` (geomagnetism, semi-normalized) $P_n^m$ include
  the factor $2 - \delta$ of the real harmonics, as in pyshtools.
- Because the factors use the signed $m$, the normalized functions satisfy
  $P_n^{-m} = (-1)^m P_n^m$ and $Y_n^{-m} = (-1)^m \overline{Y_n^m}$, without factorials.

```python
>>> from sympy import Rational, simplify
>>> associated_legendre(2, -1)
-x*sqrt(1 - x**2)/2
>>> associated_legendre(2, -1, normalization="orthonormal")
-sqrt(15)*x*sqrt(1 - x**2)/2
>>> simplify(associated_legendre(2, 1, normalization="schmidt")
...          / associated_legendre(2, 1))
sqrt(3)/3

```

The functions `legendre_normalization` and `harmonic_normalization` of
`polyharmonics.conventions` return these factors, and `convert_coefficients` rescales
expansion coefficients from one convention to another (see
[Core functions](guide/core.md#converting-expansion-coefficients)).

## Real spherical harmonics

$$
S_n^m(\theta, \varphi) = A\, P_n^{|m|}(\cos\theta) \times
\begin{cases} \cos(m\varphi) & m \ge 0, \\ \sin(|m|\varphi) & m < 0, \end{cases}
$$

with $A = \sqrt{(2-\delta)\frac{2n+1}{4\pi}\frac{(n-|m|)!}{(n+|m|)!}}$ for
`"orthonormal"` (times $\sqrt{4\pi}$ for `"4pi"`, and $\sqrt{4\pi/(2n+1)}$ for
`"schmidt"`; the unnormalized ones have $A = 1$, with no $\sqrt2$). The orthonormal ones are

$$
S_n^m = \sqrt2\,\operatorname{Re} Y_n^m \ (m > 0), \qquad S_n^0 = Y_n^0, \qquad
S_n^m = \sqrt2\,\operatorname{Im} Y_n^{|m|} \ (m < 0).
$$

`csphase=True` multiplies them by $(-1)^m$, which is pyshtools' `csphase=-1`.

```python
>>> from sympy import im, re, sqrt
>>> from polyharmonics import real_spherical_harmonic
>>> simplify(real_spherical_harmonic(3, 2) - sqrt(2) * re(spherical_harmonic(3, 2)))
0
>>> simplify(real_spherical_harmonic(3, -2) - sqrt(2) * im(spherical_harmonic(3, 2)))
0

```

## Derivatives and ladder operators

Without the Condon-Shortley phase, the stable identities used for the derivatives have
the **opposite sign** of the versions found in SciPy's documentation and on Wikipedia:

$$
\frac{dP_n^m}{d\theta} = \tfrac12\left[(n+m)(n-m+1)\,P_n^{m-1} - P_n^{m+1}\right],
\qquad
\frac{m\,P_n^m}{\sin\theta} = \tfrac12\left[P_{n-1}^{m+1} + (n+m-1)(n+m)\,P_{n-1}^{m-1}\right].
$$

Both are evaluated at the poles without dividing by $\sin\theta$. A symbolic check:

```python
>>> from sympy import diff, sin
>>> from polyharmonics.symbols import th
>>> def P(n, m):
...     return associated_legendre(n, m, polar=True)
>>> n, m = 4, 2
>>> simplify(diff(P(n, m), th)
...          - Rational(1, 2) * ((n + m) * (n - m + 1) * P(n, m - 1) - P(n, m + 1)))
0
>>> simplify(m * P(n, m) / sin(th)
...          - Rational(1, 2) * (P(n - 1, m + 1) + (n + m - 1) * (n + m) * P(n - 1, m - 1)))
0

```

For the same reason the angular momentum ladder operators carry a minus sign,
$L_\pm Y_n^m = -\sqrt{(n \mp m)(n \pm m + 1)}\,Y_n^{m\pm1}$ (the familiar positive
coefficient belongs to the Condon-Shortley harmonics):

```python
>>> from polyharmonics.applications import ladder_coefficient
>>> ladder_coefficient(1, 0), ladder_coefficient(1, 0, csphase=True)
(-sqrt(2), sqrt(2))

```

## Wigner D matrices

Rotations are given by z-y-z Euler angles $(\alpha, \beta, \gamma)$ and act actively,
$R = R_z(\alpha) R_y(\beta) R_z(\gamma)$ and $(Rf)(\mathbf r) = f(R^{-1}\mathbf r)$. The
matrices of `polyharmonics.rotations` are those that rotate the library's harmonics,

$$
Y_n^m(R^{-1}\mathbf r) = \sum_{m'} Y_n^{m'}(\mathbf r)\, D^n_{m'm}(\alpha, \beta, \gamma),
\qquad D^n_{m'm} = e^{-im'\alpha}\, d^n_{m'm}(\beta)\, e^{-im\gamma},
$$

so that, compared with the standard matrices of Wigner, Edmonds and Varshalovich (those
of `sympy.physics.quantum.spin.Rotation`),

$$
D^n_{m'm}\big|_{\text{lib}} = (-1)^{m'-m}\, D^n_{m'm}\big|_{\text{CS}},
\qquad d^n_{m'm}(\beta)\big|_{\text{lib}} = d^n_{m'm}(-\beta)\big|_{\text{CS}}
= d^n_{mm'}(\beta)\big|_{\text{CS}}.
$$

Every function takes `csphase=True` to return the standard matrices, which rotate the
Condon-Shortley harmonics in the same way. Matrices are indexed by $m' + n$ (rows) and
$m + n$ (columns).

```python
>>> import numpy as np
>>> from sympy.physics.quantum.spin import Rotation
>>> from polyharmonics.rotations import wigner_D_matrix
>>> a, b, g = 0.3, 0.5, 0.9
>>> D = wigner_D_matrix(2, a, b, g)
>>> D_cs = np.array([[complex(Rotation.D(2, mp, m, a, b, g).doit())
...                   for m in range(-2, 3)] for mp in range(-2, 3)])
>>> sign = np.array([[(-1) ** (mp - m) for m in range(-2, 3)] for mp in range(-2, 3)])
>>> bool(np.allclose(D, sign * D_cs)), bool(np.allclose(wigner_D_matrix(2, a, b, g, csphase=True), D_cs))
(True, True)

```

## Comparison with other libraries

### SciPy

`scipy.special.assoc_legendre_p`, `lpmv` and `sph_harm_y` (SciPy ≥ 1.15) include the
Condon-Shortley phase, for every $m$:

| SciPy | polyharmonics |
| --- | --- |
| `assoc_legendre_p(n, m, x)[0]` | `(-1)**m * associated_legendre(n, m, at=x)` |
| `assoc_legendre_p(n, m, x, norm=True)[0]` | `(-1)**m * associated_legendre(n, m, at=x, normalization="orthonormal")` |
| `lpmv(m, n, x)` (note the order of the arguments) | `(-1)**m * associated_legendre(n, m, at=x)` |
| `sph_harm_y(n, m, theta, phi)` | `(-1)**m * spherical_harmonic(n, m, theta, phi)` |
| `assoc_legendre_p_all(L, L, x)[0]` | `associated_legendre_all(L, at=x, layout="scipy", csphase=True)` |
| `sph_harm_y_all(L, L, theta, phi)` | `spherical_harmonic_all(L, theta, phi, layout="scipy", csphase=True)` |
| `assoc_legendre_p(n, m, z, branch_cut=3)[0]` | `associated_legendre(n, m, at=z, branch_cut=3)` (no phase on this branch) |

`assoc_legendre_p` always returns a leading derivative axis (of length 1 when
`diff_n=0`), hence the `[0]`. `sph_harm_y` takes the angles in the same order as
polyharmonics (polar, then azimuthal).
The old `scipy.special.sph_harm(m, n, phi, theta)` had both pairs swapped; it has been removed
after its deprecation in SciPy 1.15.

```python
>>> from scipy import special
>>> from polyharmonics import associated_legendre_all, spherical_harmonic_all
>>> x, theta, phi = 0.3, 1.1, 0.7
>>> [round(float(special.lpmv(m, 3, x) / associated_legendre(3, m, at=x)), 12)
...  for m in range(-3, 4)]
[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
>>> [round(float((special.sph_harm_y(3, m, theta, phi)
...                    / spherical_harmonic(3, m, theta, phi)).real), 12)
...  for m in range(-3, 4)]
[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
>>> [round(float(special.assoc_legendre_p(3, m, x)[0] / associated_legendre(3, m, at=x)), 12)
...  for m in range(-3, 4)]
[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
>>> [round(float(special.assoc_legendre_p(3, m, x, norm=True)[0]
...              / associated_legendre(3, m, at=x, normalization="orthonormal")), 12)
...  for m in range(-3, 4)]
[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
>>> bool(np.isclose(special.assoc_legendre_p(3, 2, 2.5, branch_cut=3)[0],
...                 associated_legendre(3, 2, at=2.5, branch_cut=3), rtol=1e-14))
True
>>> xs = np.linspace(-0.9, 0.9, 7)
>>> bool(np.allclose(associated_legendre_all(5, at=xs, layout="scipy", csphase=True),
...                  special.assoc_legendre_p_all(5, 5, xs)[0], rtol=1e-12, atol=0))
True
>>> ths, phs = np.linspace(0.1, 3.0, 7), np.linspace(0.0, 6.0, 7)
>>> bool(np.allclose(spherical_harmonic_all(5, ths, phs, layout="scipy", csphase=True),
...                  special.sph_harm_y_all(5, 5, ths, phs), rtol=1e-12, atol=1e-15))
True

```

For the derivatives, `assoc_legendre_p_all(..., diff_n=k)` differentiates with respect
to $x$ (use `wrt="x"`), and `sph_harm_y_all(..., diff_n=1)` returns a trailing gradient
axis, while polyharmonics stacks the $\theta$-derivatives on a leading axis (see
[All degrees and derivatives](guide/all-degrees.md)).

### SymPy

`sympy.assoc_legendre` and `sympy.Ynm` include the Condon-Shortley phase. `sympy.Znm`,
SymPy's real harmonics, is built from `Ynm` with a sign of its own: it equals
$(-1)^m S_n^m$ for $m > 0$, $S_n^0$ for $m = 0$ and $-S_n^m$ for every $m < 0$.

| SymPy | polyharmonics |
| --- | --- |
| `assoc_legendre(n, m, x)` | `(-1)**m * associated_legendre(n, m)` |
| `Ynm(n, m, theta, phi)` | `(-1)**m * spherical_harmonic(n, m)` |
| `Znm(n, m, theta, phi)` | `(-1)**m * real_spherical_harmonic(n, m)` ($m \ge 0$), `-real_spherical_harmonic(n, m)` ($m < 0$) |
| `physics.wigner.wigner_3j(j1, j2, j3, m1, m2, m3)` | `wigner_3j(j1, j2, j3, m1, m2, m3)` |
| `physics.wigner.wigner_6j(j1, j2, j3, j4, j5, j6)` | `wigner_6j(j1, j2, j3, j4, j5, j6)` |
| `physics.wigner.clebsch_gordan(j1, j2, J, m1, m2, M)` | `clebsch_gordan(j1, m1, j2, m2, J, M)` (note the order) |
| `physics.wigner.gaunt(l1, l2, l3, m1, m2, m3)` | `gaunt(l1, l2, l3, m1, m2, m3)` |
| `physics.wigner.real_gaunt(l1, l2, l3, m1, m2, m3)` | `gaunt(l1, l2, l3, m1, m2, m3, real=True)` |
| `physics.quantum.spin.Rotation.D(j, mp, m, a, b, g)` | `wigner_D(j, mp, m, a, b, g, csphase=True)` |

```python
>>> from sympy import Ynm, Znm, assoc_legendre, expand_complex
>>> from polyharmonics.symbols import phi as ph, x as X
>>> [simplify(assoc_legendre(3, m, X) / associated_legendre(3, m)) for m in range(-3, 4)]
[-1, 1, -1, 1, -1, 1, -1]
>>> [simplify(Ynm(3, m, th, ph).expand(func=True) / spherical_harmonic(3, m))
...  for m in range(-3, 4)]
[-1, 1, -1, 1, -1, 1, -1]
>>> [simplify(expand_complex(Znm(3, m, th, ph).expand(func=True)) / real_spherical_harmonic(3, m))
...  for m in range(-3, 4)]
[-1, -1, -1, 1, -1, 1, -1]

```

The coupling coefficients are the same numbers in both libraries, since they do not
depend on the phase (see [the Condon-Shortley phase](#the-condon-shortley-phase)):

```python
>>> from sympy.physics import wigner
>>> from polyharmonics import clebsch_gordan, gaunt, wigner_3j, wigner_6j
>>> wigner_3j(2, 3, 4, 1, -3, 2) == wigner.wigner_3j(2, 3, 4, 1, -3, 2)
True
>>> wigner_6j(1, 2, 3, 2, 1, 2) == wigner.wigner_6j(1, 2, 3, 2, 1, 2)
True
>>> clebsch_gordan(2, -1, 3, 1, 3, 0) == wigner.clebsch_gordan(2, 3, 3, -1, 1, 0)
True
>>> gaunt(2, 3, 3, 1, -3, 2) == wigner.gaunt(2, 3, 3, 1, -3, 2)
True
>>> gaunt(2, 2, 2, -1, -1, 2, real=True), wigner.real_gaunt(2, 2, 2, -1, -1, 2)
(-sqrt(15)/(14*sqrt(pi)), -sqrt(15)/(14*sqrt(pi)))

```

Use the symbols of `polyharmonics.symbols`: they are declared real, and a plain
`Symbol("theta")` is a different symbol for SymPy.

### mpmath

`mpmath.legenp(n, m, x)` (type 2, the default) and `mpmath.spherharm(n, m, theta, phi)`
include the Condon-Shortley phase. `legenp(n, m, z, type=3)` has no phase and equals
`associated_legendre(n, m, at=z, branch_cut=3)`.

```python
>>> import mpmath
>>> [round(float(mpmath.legenp(3, m, x)) / associated_legendre(3, m, at=x), 12)
...  for m in range(-3, 4)]
[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
>>> [round((complex(mpmath.spherharm(3, m, theta, phi))
...         / spherical_harmonic(3, m, theta, phi)).real, 12) for m in range(-3, 4)]
[-1.0, 1.0, -1.0, 1.0, -1.0, 1.0, -1.0]
>>> z = 2.5
>>> bool(np.isclose(complex(mpmath.legenp(3, 2, z, type=3)),
...                 associated_legendre(3, 2, at=z, branch_cut=3), rtol=1e-14))
True

```

### pyshtools

pyshtools uses no Condon-Shortley phase by default (`csphase=1`), like polyharmonics, and
its `"4pi"` and `"schmidt"` Legendre functions include the factor $2 - \delta$. pyshtools
is not a dependency, so these relations, taken from its documentation and from the
normalization factors above, are **not** checked by doctests:

| pyshtools | polyharmonics |
| --- | --- |
| `PlmBar(lmax, z)[PlmIndex(n, m)]` (`"4pi"`) | `associated_legendre(n, m, at=z, normalization="4pi")` |
| `PlmSchmidt(lmax, z)[PlmIndex(n, m)]` | `associated_legendre(n, m, at=z, normalization="schmidt")` |
| `PlmON(lmax, z)[PlmIndex(n, m)]` (`"ortho"`) | `associated_legendre(n, m, at=z, normalization="4pi") / sqrt(4*pi)` |
| `Plm(lmax, z)[PlmIndex(n, m)]` (unnormalized) | `associated_legendre(n, m, at=z)` |
| real harmonics, `normalization="4pi"`, `csphase=1` | `real_spherical_harmonic(n, m, ..., normalization="4pi")` |
| real harmonics, `normalization="ortho"` | `real_spherical_harmonic(n, m, ...)` |
| any of them with `csphase=-1` | the same function with `csphase=True` |

pyshtools' `"ortho"` Legendre functions are **not** the `"orthonormal"` ones of
polyharmonics: they include $(2-\delta)/(4\pi)$, so that the real harmonics built from them
are orthonormal on the sphere, while ours are orthonormal on $[-1, 1]$. Power spectra
(`SHCoeffs.power_spectrum`) follow pyshtools' convention $\frac{1}{4\pi}\int
\lvert f_n\rvert^2\, d\Omega$.

### Other conventions

- **Order of the angles.** Some texts and codes write $Y(\varphi, \theta)$ or use the
  latitude $\pi/2 - \theta$ instead of the colatitude; polyharmonics always takes the
  colatitude first.
- **e3nn and some graphics libraries** order the Cartesian axes with $y$ up and normalize
  differently; compare with reference values rather than assuming an equivalence.
- **Gegenbauer, Jacobi, Zernike and the functions of the second kind** follow DLMF; their
  pages in the [user guide](guide/other-families.md) state the conventions.
