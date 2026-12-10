# Objects

The functional API (`legendre`, `associated_legendre`, `spherical_harmonic`) is the main
one. `polyharmonics.objects` wraps it in small immutable classes that keep the degree,
the order and the conventions together, which is handy in notebooks (tab completion,
rich display):

- `LegendreP(n)`: the Legendre polynomial $P_n$.
- `AssociatedLegendreP(n, m, csphase=False, normalization="unnormalized")`.
- `SphericalHarmonic(n, m, real=False, csphase=False, normalization="orthonormal")`:
  $Y_n^m$, or $S_n^m$ with `real=True`.

Every object has:

- `.expr`, the exact SymPy expression, computed on first access and cached on the
  object (`.polar` is the same in terms of $\theta$);
- `obj(...)`, numeric evaluation with the same keyword options as the functions
  (`backend`, `dps`, `verify`, `diff_n`...);
- `.diff(k)`, the symbolic derivative;
- `.latex()` and the Jupyter displays (LaTeX, and MathML as HTML);
- `.to_function()` and `.codegen(language)` (see [Export](export-tables.md));
- `.plot(**kw)` (see [Plotting](plotting.md));
- `.conjugate()`, `==`, `hash` and a `repr` you can `eval`.

```python
>>> from polyharmonics.objects import AssociatedLegendreP, LegendreP, SphericalHarmonic
>>> P = LegendreP(2)
>>> P.expr, P.polar
(3*x**2/2 - 1/2, 3*cos(θ)**2/2 - 1/2)
>>> P(0.5), P.diff()
(-0.125, 3*x)
>>> P.latex()
'P_{2}(x) = \\frac{3 x^{2}}{2} - \\frac{1}{2}'
>>> Q = AssociatedLegendreP(2, 1)
>>> Q
AssociatedLegendreP(2, 1, csphase=False, normalization='unnormalized')
>>> Q(0.5, diff_n=1, wrt="x")
(1.299038105676658, 1.7320508075688774)
>>> S = SphericalHarmonic(1, -1, real=True)
>>> S.expr
sqrt(3)*sin(θ)*sin(φ)/(2*sqrt(pi))
>>> S(theta=1.0, phi=0.5)
0.1971133348610064

```

## Equality and arithmetic

The classes are frozen dataclasses. Equality is **structural**: two objects are equal
when their class, degree, order and conventions are, so `SphericalHarmonic(1, 1)` and
`SphericalHarmonic(1, 1, csphase=True)` differ even though they are the same function up
to a sign. Use `.replace(...)` to change a field.

Linear combinations of harmonics are [`SHCoeffs`](expansions.md#coefficients-shcoeffs)
in the convention of the left operand, so harmonics of different conventions (even
complex and real) can be mixed. The product of two harmonics is not a single harmonic
(see [Gaunt coefficients](coupling-rotations.md#gaunt-coefficients-and-products-of-harmonics))
and raises `TypeError`:

```python
>>> Y = SphericalHarmonic(1, 1)
>>> c = Y + SphericalHarmonic(1, -1)
>>> c
SHCoeffs(L=1, real=False, csphase=False, normalization='orthonormal', dtype=float64)
>>> round(c(0.5, 0.3).imag, 12)        # Y_1^1 + Y_1^{-1} = i sqrt(2) S_1^{-1}
0.09789917676
>>> Y.conjugate().to_dict(nonzero=True)   # conj(Y_1^1) = -Y_1^{-1}
{(1, -1): (-1+0j)}
>>> (2 * Y - Y).allclose(Y.to_shcoeffs())
True
>>> Y * Y
Traceback (most recent call last):
    ...
TypeError: unsupported operand type(s) for *: 'SphericalHarmonic' and 'SphericalHarmonic'

```

`LegendreP` has no arithmetic: `.to_numpy()` gives the polynomial as a
`numpy.polynomial.Legendre` series, which has its own.

The repr never computes the expression; the Jupyter displays do, except above degree
`REPR_MAX_DEGREE`, where they show only the name and the conventions.
