# All degrees and derivatives

## Every degree and order in one call

`legendre_all`, `associated_legendre_all` and `spherical_harmonic_all` return every
function with $0 \le n \le L$ and $|m| \le n$ in one sweep of the recurrence. That costs
$O(L^2 N)$ for $N$ points instead of the $O(L^3 N)$ of a loop over $(n, m)$, and the values
are those of the single-$(n, m)$ functions with the same options.

```python
>>> import numpy as np
>>> from polyharmonics import (associated_legendre, associated_legendre_all,
...                            legendre_all, lm_from_index, lm_index,
...                            spherical_harmonic_all, synthesize)
>>> legendre_all(3, at=0.5)              # P_0(0.5), ..., P_3(0.5)
array([ 1.    ,  0.5   , -0.125 , -0.4375])
>>> p = associated_legendre_all(2, at=[0.1, 0.5, 0.9])
>>> p.shape                              # (L + 1)² orders, 3 points
(9, 3)
>>> bool(np.allclose(p[lm_index(2, -1)], associated_legendre(2, -1, at=[0.1, 0.5, 0.9])))
True
>>> lm_index(2, -1), lm_from_index(5)
(5, (2, -1))
>>> spherical_harmonic_all(3, th=np.linspace(0.1, 3.0, 50), phi=0.7).shape
(16, 50)

```

The degree and order axes come first, followed by the shape of the points. Three
layouts are available:

| `layout` | Shape | Position of $(n, m)$ |
| --- | --- | --- |
| `"packed"` (default) | `((L+1)², ...)` | `n*n + n + m` (`lm_index`), the layout of `convert_coefficients`, `synthesize` and `SHCoeffs` |
| `"square"` | `(L+1, 2L+1, ...)` | `[n, m + L]` |
| `"scipy"` | `(L+1, 2L+1, ...)` | `[n, m]` with negative `m` wrapped at the end, as `scipy.special.assoc_legendre_p_all` and `sph_harm_y_all` |

```python
>>> associated_legendre_all(2, at=0.5, layout="square").shape
(3, 5)
>>> associated_legendre_all(1, polar=True)   # without points: exact expressions
{(0, 0): 1, (1, -1): -sin(θ)/2, (1, 0): cos(θ), (1, 1): sin(θ)}

```

With `csphase=True` and `layout="scipy"` the arrays equal SciPy's:

```python
>>> from scipy.special import assoc_legendre_p_all
>>> ours = associated_legendre_all(4, at=0.3, layout="scipy", csphase=True)
>>> bool(np.allclose(ours, assoc_legendre_p_all(4, 4, 0.3)[0]))
True

```

!!! tip "Memory and range"
    The output holds $(L+1)^2$ values per point: $L = 1000$ and $10^4$ points take 80 GB in
    float64. The points are independent, so split them into chunks. Unnormalized
    functions overflow float64 for $n \approx 150$ and large $m$: use
    `normalization="orthonormal"` (or `"4pi"`, `"schmidt"`) for high degrees, which never
    overflows or underflows thanks to the [extended exponent](../background.md#extended-exponents).

## Synthesis

`synthesize(coeffs, th, phi)` evaluates $\sum c_{nm} Y_n^m(\theta, \varphi)$ (or
$\sum c_{nm} S_n^m$ with `real=True`) from packed coefficients or a dict, degree by degree,
in $O(L N)$ memory:

```python
>>> synthesize({(0, 0): 1.0, (1, 0): 0.5}, th=0.3, phi=1.0, real=True)
0.515484695923522

```

For grids, analysis and power spectra see [Expansions and series](expansions.md).

## Derivatives

`associated_legendre`, `spherical_harmonic`, `real_spherical_harmonic` and the `*_all`
functions accept `diff_n=1` or `2` and return the value with its first `diff_n`
derivatives: a tuple for the single functions, a leading axis of length `diff_n + 1` for
the `*_all` ones. Derivatives are taken with respect to $\theta$, or to $x$ with
`wrt="x"`:

```python
>>> associated_legendre(2, 1, polar=True, diff_n=1)
(3*sin(θ)*cos(θ), -3*sin(θ)**2 + 3*cos(θ)**2)
>>> associated_legendre(2, 1, polar=True, at=0.0, diff_n=2)    # at the pole θ = 0
(0.0, 3.0, 0.0)
>>> associated_legendre(3, 0, at=0.5, diff_n=1, wrt="x")
(-0.4375, 0.375)
>>> associated_legendre_all(2, at=0.5, diff_n=1).shape
(2, 9)

```

The numeric derivatives use

$$
\frac{dP_n^m}{d\theta} = \tfrac12\left[(n+m)(n-m+1)\,P_n^{m-1} - P_n^{m+1}\right],
$$

which never divides by $\sin\theta$ and is exact at the poles. (Without the
Condon-Shortley phase the sign is the opposite of the usual one.) $dP/dx =
-(1/\sin\theta)\, dP/d\theta$ is infinite at $x = \pm1$ for $m = 1$.

## Surface gradient

`surface_gradient(n, m, th, phi)` is the gradient on the unit sphere, the pair
$(\partial_\theta Y,\ \sin^{-1}\theta\, \partial_\varphi Y)$ of components along
$e_\theta$ and $e_\varphi$. The second one comes from

$$
\frac{m\,P_n^m}{\sin\theta} = \tfrac12\left[P_{n-1}^{m+1} + (n+m-1)(n+m)\,P_{n-1}^{m-1}\right],
$$

so both components are finite and exact at the poles:

```python
>>> from polyharmonics import surface_gradient
>>> surface_gradient(1, 1, th=0.0, phi=0.0)
((0.34549414947133544+0j), 0.3454941494713355j)

```

## PyTorch, JAX and other array libraries

The `*_all` functions also run on arrays of any library that follows the
[array API standard](https://data-apis.org/array-api/). The namespace is detected from
the inputs (with the `array-api` extra) or passed as `xp=`; the result keeps the library,
dtype and device of the input. NumPy arrays always use the faster NumPy implementation.

```python
>>> import array_api_compat.numpy as xp
>>> legendre_all(3, at=xp.asarray([0.5]), xp=xp)
array([[ 1.    ],
       [ 0.5   ],
       [-0.125 ],
       [-0.4375]])

```

The generic implementation has no extended exponent, so sectoral values below the
smallest normal number of the dtype become 0.
