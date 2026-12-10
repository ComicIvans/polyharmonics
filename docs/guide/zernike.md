# Zernike polynomials

The Zernike polynomials are orthogonal on the unit disk and describe optical aberrations.
With $0 \le m \le n$ and $n - m$ even (Born & Wolf, DLMF 18.37):

$$
R_n^m(\rho) = \sum_{s=0}^{(n-m)/2} \frac{(-1)^s (n-s)!}{s!\,\left(\frac{n+m}{2}-s\right)!\,
\left(\frac{n-m}{2}-s\right)!}\, \rho^{n-2s}, \qquad
Z_n^m = N\, R_n^{|m|}(\rho) \begin{cases} \cos m\varphi & m \ge 0 \\ \sin |m|\varphi & m < 0
\end{cases}
$$

with $N = 1$ (`"standard"`), $N = \sqrt{(2 - \delta_{m0})(n+1)}$ (`"noll"`, also ANSI
Z80.28) or $N = \sqrt{(2 - \delta_{m0})(n+1)/\pi}$ (`"orthonormal"`). $R_n^m(1) = 1$, and
$R_n^m = 0$ when $n - |m|$ is odd.

```python
>>> import numpy as np
>>> from polyharmonics import (nm_to_noll, noll_to_nm, zernike, zernike_fit,
...                            zernike_indices, zernike_radial)
>>> zernike_radial(4, 2)
4*ρ**4 - 3*ρ**2
>>> zernike(2, -2)
ρ**2*sin(2*φ)
>>> zernike(3, 1, normalization="noll")
2*sqrt(2)*(3*ρ**3 - 2*ρ)*cos(φ)
>>> zernike(2, 0, cartesian=True)
2*X**2 + 2*Y**2 - 1
>>> zernike_radial(4, 0, 0.5)
-0.125

```

The numeric radial polynomials use the Jacobi relation
$R_n^m(\rho) = (-1)^k \rho^m P_k^{(m,0)}(1 - 2\rho^2)$, $k = (n-m)/2$, with a Reinsch-type
modification for small $\rho$, so they stay accurate for large degrees.

## Single indices

Noll's index $j \ge 1$ and the OSA/ANSI index $j = (n(n+2) + m)/2 \ge 0$ are both
supported:

```python
>>> [noll_to_nm(j) for j in range(1, 7)]
[(0, 0), (1, 1), (1, -1), (2, 0), (2, -2), (2, 2)]
>>> nm_to_noll(2, 0), nm_to_noll(4, -4)
(4, 15)
>>> zernike_indices(2)
[(0, 0), (1, -1), (1, 1), (2, -2), (2, 0), (2, 2)]

```

## Fitting wavefronts

`zernike_basis` evaluates all the polynomials up to a degree, `zernike_series` sums a
series and `zernike_fit` computes least-squares coefficients of sampled data:

```python
>>> r = np.linspace(0, 1, 7)
>>> p = np.linspace(0, 6, 7)
>>> c = zernike_fit(2 * r**2 - 1 + r * np.cos(p), r, p, 2)    # defocus + tilt
>>> np.round(c, 12) + 0.0
array([0., 0., 1., 0., 1., 0.])

```

The [gallery](../gallery.md#zernike-polynomials) shows the first polynomials on the
disk.
