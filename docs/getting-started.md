# Getting started

## Install

```bash
pip install polyharmonics            # the library: NumPy and SymPy only
pip install "polyharmonics[cli]"     # also the polyharmonics command
```

The [home page](index.md#installation) lists every optional extra.

## Symbolic expressions

Without evaluation points every function returns an exact SymPy expression. The
Cartesian form uses the symbol `x`; `polar=True` writes it in terms of $\theta$, with
$x = \cos\theta$:

```python
>>> from polyharmonics import legendre, associated_legendre, spherical_harmonic
>>> legendre(2)
3*x**2/2 - 1/2
>>> legendre(2, polar=True)
3*cos(θ)**2/2 - 1/2
>>> associated_legendre(2, 1)
3*x*sqrt(1 - x**2)
>>> associated_legendre(3, -2)
-x**3/8 + x/8
>>> spherical_harmonic(2, 1)
sqrt(30)*exp(I*φ)*sin(θ)*cos(θ)/(4*sqrt(pi))

```

The degree `n` and the order `m` are positional-only; every option is a keyword.

## Numbers and arrays

`at=` evaluates at a point or at an array of points; the spherical harmonics take the two
angles $\theta$ (also `theta=`) and $\varphi$, which broadcast against each other:

```python
>>> import numpy as np
>>> legendre(3, at=0.5)
-0.4375
>>> legendre(2, at=[0.0, 0.5, 1.0])
array([-0.5  , -0.125,  1.   ])
>>> associated_legendre(2, 1, polar=True, at=np.pi / 3)
1.2990381056766582
>>> spherical_harmonic(2, 1, th=np.pi / 3, phi=np.pi / 4)
(0.23654367393939008+0.23654367393939008j)
>>> theta = np.linspace(0, np.pi, 5)[:, None]
>>> phi = np.linspace(0, 2 * np.pi, 8)[None, :]
>>> spherical_harmonic(3, 2, th=theta, phi=phi).shape
(5, 8)

```

The numeric values never come from the symbolic expressions: they use stable
recurrences, so high degrees are as accurate as low ones (see the
[mathematical background](background.md)).

## Other conventions

`csphase=True` adds the Condon-Shortley phase $(-1)^m$ (the convention of SciPy and most
physics texts) and `normalization=` chooses between `"unnormalized"`, `"orthonormal"`,
`"4pi"` and `"schmidt"`. `real=True` (or `real_spherical_harmonic`) gives the real
harmonics:

```python
>>> associated_legendre(1, 1, polar=True, csphase=True)
-sin(θ)
>>> spherical_harmonic(1, 1, normalization="schmidt")
sqrt(2)*exp(I*φ)*sin(θ)/2
>>> spherical_harmonic(1, 1, real=True)
sqrt(3)*sin(θ)*cos(φ)/(2*sqrt(pi))

```

## Everything at once

The `*_all` functions return every degree and order up to `L` in a single pass, in the
packed layout `n*n + n + m`:

```python
>>> from polyharmonics import associated_legendre_all, lm_index
>>> p = associated_legendre_all(2, at=[0.1, 0.5, 0.9])
>>> p.shape
(9, 3)
>>> p[lm_index(2, 1)]
array([0.29849623, 1.29903811, 1.17690271])

```

## The command line

With the `cli` extra installed, the same functions are one command away:

```console
$ polyharmonics legendre 3 --at 0.5
P₃(0.5) = -0.4375
$ polyharmonics spherical-harmonic 1:1 --latex
Y_{1}^{1}(\theta, \varphi) = \frac{\sqrt{6} e^{i \varphi} \sin{\left(\theta \right)}}{4 \sqrt{\pi}}
$ polyharmonics plotsh 3:2 --real -o y32.png
Figure saved to /path/to/y32.png
```

See the [command line overview](cli/index.md) and the generated
[command reference](cli/reference.md).

## Where next

- The [user guide](guide/index.md) walks through every area of the library.
- [Conventions](conventions.md) explains the phases and normalizations, and how to
  compare with SciPy, SymPy, mpmath and pyshtools.
- The [gallery](gallery.md) shows what the plotting functions draw.
