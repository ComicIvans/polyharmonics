# Mathematical background

This page collects the definitions behind the library and explains how the numbers are
computed: which recurrences are used, why they are stable, and why the exact symbolic
polynomials must never be evaluated in floating point. The sign conventions are those of
the [Conventions](conventions.md) page (no Condon-Shortley phase).

## Definitions

### Legendre polynomials

The Legendre polynomials are the orthogonal polynomials on $[-1, 1]$ with weight 1,
normalized by $P_n(1) = 1$. Equivalent definitions are Rodrigues' formula, the generating
function and an explicit sum:

$$
P_n(x) = \frac{1}{2^n n!} \frac{d^n}{dx^n} (x^2 - 1)^n,
\qquad
\frac{1}{\sqrt{1 - 2xt + t^2}} = \sum_{n=0}^\infty P_n(x)\, t^n,
\qquad
P_n(x) = \frac{1}{2^n} \sum_{k=0}^{\lfloor n/2 \rfloor}
\frac{(-1)^k (2n-2k)!}{k!\,(n-k)!\,(n-2k)!}\, x^{n-2k},
$$

with

$$
\int_{-1}^{1} P_n(x) P_k(x)\, dx = \frac{2}{2n+1}\, \delta_{nk}.
$$

### Associated Legendre functions

For $0 \le m \le n$ and $-1 \le x \le 1$ (the Ferrers functions, `branch_cut=2`):

$$
P_n^m(x) = (1 - x^2)^{m/2} \frac{d^m}{dx^m} P_n(x),
\qquad
P_n^{-m}(x) = (-1)^m \frac{(n-m)!}{(n+m)!} P_n^m(x),
$$

and $P_n^m = 0$ for $|m| > n$. For a fixed order they are orthogonal on $[-1, 1]$:

$$
\int_{-1}^{1} P_n^m(x) P_k^m(x)\, dx = \frac{2}{2n+1} \frac{(n+m)!}{(n-m)!}\, \delta_{nk}.
$$

In polar form $x = \cos\theta$ and $\sqrt{1 - x^2} = \sin\theta$, so
$P_n^m(\cos\theta) = \sin^m\theta\; Q_n^m(\cos\theta)$ with a polynomial $Q_n^m$ of degree
$n - m$. Off the interval, `branch_cut=3` gives the Hobson functions
$(z+1)^{m/2}(z-1)^{m/2} \frac{d^m}{dz^m} P_n(z)$, analytic in the plane cut along
$[-1, 1]$.

### Spherical harmonics

$$
Y_n^m(\theta, \varphi) = \sqrt{\frac{2n+1}{4\pi} \frac{(n-m)!}{(n+m)!}}\;
P_n^m(\cos\theta)\, e^{im\varphi},
\qquad
\int_{S^2} Y_n^m\, \overline{Y_k^l}\, d\Omega = \delta_{nk}\delta_{ml},
$$

with $d\Omega = \sin\theta\, d\theta\, d\varphi$. They are the eigenfunctions of the
Laplace-Beltrami operator, $\Delta_S Y_n^m = -n(n+1)\, Y_n^m$, the restrictions to the
sphere of the homogeneous harmonic polynomials of degree $n$, and they satisfy the
addition theorem

$$
\sum_{m=-n}^{n} Y_n^m(\hat{\mathbf u})\, \overline{Y_n^m(\hat{\mathbf v})}
= \frac{2n+1}{4\pi}\, P_n(\hat{\mathbf u} \cdot \hat{\mathbf v}).
$$

Every square-integrable function on the sphere is a series $f = \sum c_{nm} Y_n^m$ with
$c_{nm} = \int f\, \overline{Y_n^m}\, d\Omega$ (see
[Expansions and series](guide/expansions.md)). The real harmonics $S_n^m$ are the
real orthonormal basis described in [Conventions](conventions.md#real-spherical-harmonics).

```python
>>> from sympy import integrate, simplify
>>> from polyharmonics import associated_legendre, legendre
>>> from polyharmonics.symbols import x
>>> integrate(legendre(3) * legendre(3), (x, -1, 1))
2/7
>>> integrate(associated_legendre(3, 2) * associated_legendre(4, 2), (x, -1, 1))
0
>>> from polyharmonics.applications import laplace_beltrami
>>> from polyharmonics import spherical_harmonic
>>> simplify(laplace_beltrami(spherical_harmonic(3, 1)) / spherical_harmonic(3, 1))
-12

```

## How the symbolic expressions are built

The symbolic paths work with exact integers and rationals only:

- $P_n$ comes from the explicit sum above.
- $P_n^m$ ($m \ge 1$) is $(1 - x^2)^{m/2} Q_m$, where the polynomials $Q_i$ follow from
  the recurrence in the order, $(1 - x^2)\, Q_i = 2(i-1)\, x\, Q_{i-1} - (n+i-1)(n-i+2)\,
  Q_{i-2}$, starting from $Q_0 = P_n$ and $Q_1 = P_n'$. Each step is an exact polynomial
  division.
- The polar form is written directly as $\sin^m\theta\; Q_m(\cos\theta)$, with no square
  roots or absolute values, so it is valid for every real $\theta$.
- The harmonics multiply by the normalization (a product of square roots of rationals and
  $\pi$) and by $e^{im\varphi}$, or by $\cos m\varphi$ and $\sin |m|\varphi$ for the real
  ones.

Intermediate results are cached in memory, and optionally on disk (see
[Disk cache](guide/cache.md)).

## Recurrences used for numbers

Numbers never come from the symbolic expressions. The NumPy backend evaluates, for all
the points at once:

**Legendre polynomials**: Bonnet's recurrence,

$$
k\, P_k(x) = (2k - 1)\, x\, P_{k-1}(x) - (k - 1)\, P_{k-2}(x),
\qquad P_0 = 1,\ P_1 = x.
$$

**Associated Legendre functions and harmonics**: the recurrence of the fully
normalized functions
$\bar P_n^m = \sqrt{\frac{2n+1}{4\pi}\frac{(n-m)!}{(n+m)!}}\, P_n^m$, whose values are of
order one. With $s = \sqrt{1 - x^2}$ (or $\sin\theta$), the sectoral seed and the first
step are

$$
\bar P_0^0 = \frac{1}{\sqrt{4\pi}},
\qquad
\bar P_m^m = \sqrt{\frac{2m+1}{2m}}\; s\; \bar P_{m-1}^{m-1},
\qquad
\bar P_{m+1}^m = \sqrt{2m+3}\; x\, \bar P_m^m,
$$

and then, for $\ell = m+2, \dots, n$,

$$
\bar P_\ell^m = a_{\ell m} \left( x\, \bar P_{\ell-1}^m - b_{\ell m}\, \bar P_{\ell-2}^m \right),
\quad
a_{\ell m} = \sqrt{\frac{4\ell^2 - 1}{\ell^2 - m^2}},
\quad
b_{\ell m} = \sqrt{\frac{(\ell-1)^2 - m^2}{4(\ell-1)^2 - 1}}.
$$

The function of the requested convention is a constant times $\bar P_n^m$ (see the table
of [normalizations](conventions.md#normalizations)). The `*_all` functions run the same
sweep once for every order, which costs $O(L^2)$ per point for all the degrees up to $L$
(see [All degrees and derivatives](guide/all-degrees.md)).

**Derivatives** use identities that hold at the poles too, so no division by
$\sin\theta$ is needed:

$$
\frac{dP_n^m}{d\theta} = \tfrac12\left[(n+m)(n-m+1)\, P_n^{m-1} - P_n^{m+1}\right],
\qquad
\frac{m\, P_n^m}{\sin\theta} = \tfrac12\left[P_{n-1}^{m+1} + (n+m-1)(n+m)\, P_{n-1}^{m-1}\right].
$$

Both have the opposite sign of the Condon-Shortley versions.

**Arbitrary precision.** `backend="mpmath"` runs the same recurrences on mpmath numbers,
with guard digits, and `backend="sympy"` runs them exactly on SymPy numbers (see
[Precision, backends and branch cuts](guide/precision.md)).

## Stability

For $|x| < 1$ the three-term recurrences in the degree have two oscillating solutions
of the same size ($P_n^m$ and the function of the second kind $Q_n^m$), so neither
dominates and rounding errors grow only slowly with $n$: the forward recurrence is
stable. Two things can still go wrong, and the library handles both:

1. **Scale.** The unnormalized $P_n^m$ range from tiny to astronomically large
   (factorials), and overflow float64 for $n \approx 150$ and large $m$. The normalized
   recurrence keeps every value of order one, and the factorials of the other
   normalizations are applied at the end, also with an extended exponent.
2. **Underflow of the seed.** $\bar P_m^m \propto \sin^m\theta$ underflows for large
   orders near the poles, although the functions of higher degree grow back to order one.
   This is solved by the extended exponent below.

The accuracy is measured in units in the last place relative to the *local size* of the
function, which is the right measure near its zeros; [Verification](guide/verification.md)
shows how, and the [benchmarks](cli/benchmark.md) compare it with SciPy.

## Extended exponents

The seed $\bar P_m^m$ and the values of the recurrence are kept as a pair
(float mantissa, integer binary exponent), the "X-numbers" of Fukushima (2012). The
mantissa is renormalized every few steps, so nothing overflows or underflows in the
middle of the computation, for any degree and order; the value is converted to a float
only at the end, where it is 0 or infinite only if the true value is.

For example, $\sin^{500}\theta \approx 10^{-350}$ at $\theta = 11.5°$, far below the
smallest float, but $P_{3000}^{500}$ there is of order one:

```python
>>> import numpy as np
>>> theta = np.radians(11.5)
>>> float(np.sin(theta) ** 500)
0.0
>>> value = associated_legendre(3000, 500, polar=True, at=theta, normalization="orthonormal")
>>> round(value, 9)
2.411353741
>>> import mpmath
>>> with mpmath.workdps(50):
...     ref = mpmath.legenp(3000, 500, mpmath.cos(mpmath.radians(11.5))) * mpmath.sqrt(
...         mpmath.mpf(6001) / 2 * mpmath.factorial(2500) / mpmath.factorial(3500))
>>> abs(value - float(ref)) < 1e-11       # mpmath includes (-1)^500 = 1
True
>>> associated_legendre(3000, 500, polar=True, at=theta)   # unnormalized: beyond float64
inf

```

## Why the expanded polynomials fail

The exact expression of $P_n$ is a sum of monomials with alternating signs and huge
coefficients: the largest one of $P_{60}$ is about $10^{21}$, while $|P_{60}(x)| \le 1$ on
$[-1, 1]$. Evaluated in floating point, each term carries a rounding error of about
$\varepsilon$ times its size, so the error is about

$$
\varepsilon \sum_k |c_k|\, |x|^{n-2k} = \varepsilon\, |P_n(i|x|)|
\approx \varepsilon\, (1 + \sqrt2)^n
$$

at $|x| = 1$: about $0.38$ decimal digits are lost per degree, one digit every 2.6
degrees. The relative error is near $10^{-8}$ at $n = 25$ and $10^{-5}$ at $n = 33$,
and no digit is left above $n \approx 45$. The recurrence has no cancellation of this
kind and stays at machine precision:

```python
>>> from sympy import I, lambdify
>>> from polyharmonics.symbols import x
>>> p60 = legendre(60)
>>> f"{float(abs(p60.subs(x, I))):.2e}"          # sum of |coefficients|
'6.21e+21'
>>> naive = lambdify(x, p60)                      # the expanded polynomial
>>> exact = float(mpmath.legendre(60, 0.9))
>>> abs(legendre(60, at=0.9) - exact) < 1e-15     # the recurrence
True
>>> abs(naive(0.9) - exact) > 1                   # no correct digit at all
True

```

That is why `legendre(n, at=x)` and the other numeric paths never evaluate the symbolic
expressions, and why `to_function` and `codegen` (see
[Export, code generation and tables](guide/export-tables.md)) issue a `PrecisionWarning`
above degree 25. The [gallery](gallery.md#expanded-polynomials-against-recurrences) plots
the error against the degree.

## References

- NIST Digital Library of Mathematical Functions, chapters 14 (Legendre and related
  functions) and 18 (orthogonal polynomials), <https://dlmf.nist.gov/>.
- T. Fukushima, "Numerical computation of spherical harmonics of arbitrary degree and
  order by extending exponent of floating point numbers", *J. Geodesy* 86 (2012) 271.
- S. A. Holmes and W. E. Featherstone, "A unified approach to the Clenshaw summation and
  the recursive computation of very high degree and order normalised associated Legendre
  functions", *J. Geodesy* 76 (2002) 279.
- T. Limpanuparb and J. Milthorpe, "Associated Legendre polynomials and spherical
  harmonics computation for chemistry applications", arXiv:1410.1748 (2014).
- M. A. Wieczorek and M. Meschede, "SHTools: Tools for working with spherical
  harmonics", *Geochem. Geophys. Geosyst.* 19 (2018) 2574.
