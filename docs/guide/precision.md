# Precision, backends and branch cuts

## Double precision by default

With `backend="numpy"` (the default) the functions run vectorized recurrences in
float64. They are accurate to a few units in the last place relative to the local size
of the function, for any degree: [Verification](verification.md) shows how this is
measured and the [mathematical background](../background.md) explains why.

## Arbitrary precision: `backend="mpmath"`

`backend="mpmath"` evaluates the same recurrences with mpmath numbers and `dps` decimal
digits (default: the current `mpmath.mp.dps`), plus guard digits, and rounds the result
to `dps` digits. Points can be strings such as `"0.1"` (parsed at the working
precision), `Fraction`, `Decimal`, mpmath or real SymPy numbers, or floats (taken
exactly):

```python
>>> from mpmath import nstr
>>> from polyharmonics import associated_legendre, legendre, spherical_harmonic
>>> nstr(associated_legendre(1000, 3, at="0.5", backend="mpmath", dps=30), 30)
'19244007.8510250750708290329614'
>>> nstr(legendre(50, at="0.1", backend="mpmath", dps=25), 25)
'-0.03820581266131368187317769'

```

It is $10^3$ to $10^4$ times slower than NumPy: use it as a reference. The global
`mpmath.mp.dps` is restored after each call, and concurrent calls from several threads
are serialized by a lock. Derivatives are not available with this backend.

## Exact values: `backend="sympy"`

`backend="sympy"` evaluates exactly on SymPy numbers. `0.5` is taken as `1/2`, and
`sympy.sqrt(2)/2` or `sympy.pi/3` stay exact:

```python
>>> associated_legendre(2, 1, at="1/2", backend="sympy")
3*sqrt(3)/4
>>> from sympy import pi
>>> spherical_harmonic(2, 1, pi / 3, pi / 4, backend="sympy")
3*sqrt(10)*exp(I*pi/4)/(16*sqrt(pi))
>>> legendre(3, at="1/3", backend="sympy")
-11/27

```

## Checking a float result: `verify=`

`verify=tol` (NumPy backend only) re-evaluates a sample of at most 64 of the points with
mpmath (`dps` digits, 30 by default) and issues a `polyharmonics.PrecisionWarning` (a
`RuntimeWarning`) if the relative deviation exceeds `tol`. The deviation is measured
against the local size of the function, so its zeros give no false alarms:

```python
>>> associated_legendre(1000, 3, at=0.5, verify=1e-10)   # no warning: within 1e-10
19244007.85102503

```

## Hobson functions

With `branch_cut=3`, `associated_legendre` gives the associated Legendre functions of
type 3 (Hobson),

$$
P_n^m(z) = (z+1)^{m/2} (z-1)^{m/2} \frac{d^m}{dz^m} P_n(z) \quad (m \ge 0), \qquad
P_n^{-m} = \frac{(n-m)!}{(n+m)!} P_n^m,
$$

analytic in the complex plane cut along $[-1, 1]$. They equal
`scipy.special.assoc_legendre_p(n, m, z, branch_cut=3)` and `mpmath.legenp(n, m, z,
type=3)` without any phase correction. Points can be real (any value) or complex, and the
result is always complex:

```python
>>> associated_legendre(2, 1, branch_cut=3)
3*x*sqrt(x - 1)*sqrt(x + 1)
>>> associated_legendre(2, 1, at=1 + 1j, branch_cut=3)
(-1.4576048152699363+6.174513081814476j)
>>> associated_legendre(2, 1, at=[2.0, 3.0], branch_cut=3, normalization="orthonormal")
array([ 6.70820393+0.j, 16.43167673+0.j])
>>> import mpmath
>>> ref = complex(mpmath.legenp(2, 1, 1 + 1j, type=3))   # no phase to correct
>>> abs(associated_legendre(2, 1, at=1 + 1j, branch_cut=3) - ref) < 1e-14
True

```

On the cut a real $x$ is taken as $x + i0$, where $P_n^m(x + i0) = i^m P_n^m(x)$ with the
Ferrers function of the package. `csphase` and `normalization` apply as usual; `polar`
and `diff_n` are not available. The functions of the second kind have the same two
branches (see [Gegenbauer, Jacobi and Legendre Q](other-families.md#legendre-functions-of-the-second-kind)).

## Precision of exported expressions

Expanded symbolic polynomials suffer catastrophic cancellation in floating point: the
relative error is about $10^{-5}$ at $n = 33$ and no digit is correct above
$n \approx 45$. That is why the numeric paths never evaluate the expressions, and why
[`to_function` and `codegen`](export-tables.md) warn above degree 25. The
[background](../background.md#why-the-expanded-polynomials-fail) page shows an example.
