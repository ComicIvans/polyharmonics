# Gallery

Every picture on this page was drawn by
[`docs/gen_gallery.py`](https://github.com/ComicIvans/polyharmonics/blob/main/docs/gen_gallery.py),
and the code under each one is the exact code that drew it. The images are generated
when the documentation changes (`python docs/gen_gallery.py`) and the CI runs the script
on every pull request, so the gallery doubles as a test of the plotting functions. The
plots need the `plot` extra (`pip install "polyharmonics[plot]"`).

## Legendre polynomials

![Legendre polynomials P_0 to P_5](assets/gallery/legendre.png){ width="560" }

```python
--8<-- "docs/gen_gallery.py:legendre"
```

## Associated Legendre functions

Orthonormal functions against the polar angle. The orders can be negative:
$P_4^{-2} = P_4^2$ in this normalization.

![Orthonormal associated Legendre functions](assets/gallery/associated_legendre.png){ width="560" }

```python
--8<-- "docs/gen_gallery.py:associated"
```

## Spherical harmonics

The classic lobes: the distance to the origin is $|S_3^2|$ and the color its sign.

![The real harmonic S_3^2 as lobes](assets/gallery/harmonic_lobes.png){ width="420" }

```python
--8<-- "docs/gen_gallery.py:lobes"
```

The phase $\arg Y_4^3$ on the unit sphere, with a cyclic colormap that darkens where
$|Y|$ is small:

![The phase of Y_4^3 on the sphere](assets/gallery/harmonic_phase.png){ width="420" }

```python
--8<-- "docs/gen_gallery.py:phase"
```

A map of the whole sphere (Mollweide projection) of $S_6^3$:

![A Mollweide map of S_6^3](assets/gallery/harmonic_map.png){ width="620" }

```python
--8<-- "docs/gen_gallery.py:map"
```

## The pyramid of harmonics

All the real harmonics up to degree 3. With the library's convention (no
Condon-Shortley phase), $S_1^{-1}$, $S_1^0$ and $S_1^1$ point along $+y$, $+z$ and $+x$.

![The pyramid of real spherical harmonics up to degree 3](assets/gallery/pyramid.png)

```python
--8<-- "docs/gen_gallery.py:pyramid"
```

## Animation

The phase of $Y_3^2$ turning, $\operatorname{Re}[Y_3^2 e^{-i\omega t}]$: a pattern that
travels in longitude.

![An animation of the phase of Y_3^2](assets/gallery/phase_animation.gif){ width="360" }

```python
--8<-- "docs/gen_gallery.py:animation"
```

## Hydrogen orbitals

Real orbitals $\psi_{n\ell m} = R_{n\ell}(r)\, S_\ell^m(\theta, \varphi)$ in the $x$-$z$
plane, from [`hydrogen_orbital`](guide/applications.md#hydrogen-like-atoms) (atomic
units). The labels come from `orbital_label`.

![Hydrogen orbitals 2p_z, 3d_xz and 4f_z3](assets/gallery/orbitals.png)

```python
--8<-- "docs/gen_gallery.py:orbitals"
```

## Multipole expansion

The potential of four point charges (black: positive, white: negative) and its
multipole expansion up to degree 6 from
[`multipole_moments`](guide/applications.md#multipole-expansions). The expansion converges
outside the sphere that holds the charges; inside it is blanked out.

![Coulomb potential and its multipole expansion](assets/gallery/multipoles.png)

```python
--8<-- "docs/gen_gallery.py:multipoles"
```

## Series convergence

The Legendre series of $|x|$, with exact coefficients. The kink at $x = 0$ limits the
convergence to the algebraic rate $N^{-3/2}$ in the $L^2$ norm.

![Partial sums and L2 error of the Legendre series of |x|](assets/gallery/series.png)

```python
--8<-- "docs/gen_gallery.py:series"
```

## Zernike polynomials

The Zernike polynomials up to degree 4 on the unit disk (standard normalization).

![Zernike polynomials up to degree 4](assets/gallery/zernike.png)

```python
--8<-- "docs/gen_gallery.py:zernike"
```

## Expanded polynomials against recurrences

Evaluating the expanded symbolic polynomial in floating point loses about one digit
every three degrees, while the recurrence behind `legendre(n, at=x)` stays at machine
precision. The [mathematical background](background.md#why-the-expanded-polynomials-fail)
explains why.

![Error of the expanded polynomial against the recurrence](assets/gallery/precision.png){ width="560" }

```python
--8<-- "docs/gen_gallery.py:precision"
```
