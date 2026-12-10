# Verification

How do you know the numbers are right? polyharmonics ships three tools that check the
installed library against references that share no code with it.

## The self-check

`check_identity(name)` verifies one named identity of the Legendre functions or the
harmonics (recurrences, symmetries, the addition theorem, Unsöld's theorem, endpoint
values...), symbolically (exactly, for small degrees) or numerically (largest relative
deviation over a set of points that includes the poles and near-pole angles).
`selfcheck()` runs the whole catalogue, optionally with comparisons against SciPy and
mpmath, and returns a report you can paste into a bug report:

```python
>>> from polyharmonics import check_identity, list_identities, selfcheck
>>> from polyharmonics.checks import describe_identity
>>> "sh_addition_theorem" in list_identities()
True
>>> describe_identity("sh_unsold")
'sum_m |Y_n^m|^2 = (2n+1)/(4 pi) (Unsold)'
>>> check_identity("sh_unsold", mode="symbolic", n_max=2).passed
True
>>> result = check_identity("legendre_recurrence", n_max=5)
>>> result.passed, result.mode
(True, 'numeric')
>>> report = selfcheck(identities=["legendre_endpoints"], scipy=False)
>>> report.passed, report.failed, bool(report)
(2, 0, True)

```

The full `selfcheck()` takes about 10 seconds; `print(report)` shows a table and
`report.to_markdown()` is ready for an issue. From a terminal: `polyharmonics
selfcheck`.

The identities are written from their definitions (DLMF 14.7, 14.10 and 14.30, adapted
to the phase convention), not taken from the code they check. The numeric error of an
identity $\sum_k t_k = 0$ is $\max |\sum_k t_k| / \max \sum_k |t_k|$, which does not depend
on the factorial size of the unnormalized functions.

## Accuracy tables

`accuracy_table` evaluates `legendre`, `associated_legendre` or `spherical_harmonic`
(and optionally SciPy or any callable) in double precision on a grid of points and
compares the results with a reference computed at `dps` digits:

```python
>>> from polyharmonics import accuracy_table
>>> table = accuracy_table("associated_legendre", degrees=(10, 1000), orders=(0, 3),
...                        points=[-0.9, 0.0, 0.42], compare=("polyharmonics",))
>>> all(row.max_rel_error < 1e-12 for row in table)
True
>>> table = accuracy_table("legendre", degrees=(3, 40), points=[-0.7, 0.2, 0.9],
...                        compare=("polyharmonics",))
>>> all(row.max_ulp_error < 64 for row in table)
True

```

The reference evaluates the Rodrigues formula with exact integer coefficients in
fixed-point arithmetic with a rigorous error bound, raising the precision until the bound
is below $10^{-\text{dps}}$ times the size of the function. It never calls the code it
checks (not even `mpmath.legenp`, which is slow near $x = -1$).

The errors are relative to the **local size** of the function,
$d = |K| \sqrt{\bar P_n^{a}(x)^2 + \bar P_{n-1}^{a}(x)^2}$, which equals $|f|$ up to a factor
of order one away from the zeros and does not vanish at them: next to a zero, an
oscillating function cannot have a small *relative* error, because it is the difference
of two large numbers. `metric="pointwise"` uses $|f|$ instead. Results outside the float
range are not errors when they are the closest float (counted as `underflow` and
`overflow`); `nan` and wrong infinities are counted in `nonfinite`.

`table.to_markdown()` and `table.to_csv()` export the table, and the command
`polyharmonics accuracy` prints it.

## Cross-checks with SciPy and mpmath

`polyharmonics.checks.compare_with_scipy()` and `compare_with_mpmath()` compare every
function with `scipy.special` (phase corrected) and with mpmath. The
[Conventions](../conventions.md#comparison-with-other-libraries) page lists the exact
relations, and the [benchmarks](../cli/benchmark.md) measure accuracy in ulps against
mpmath together with the speed.

## At run time: `verify=`

Any single call can check itself: `verify=tol` re-evaluates a sample of the points in
mpmath and warns with a `PrecisionWarning` if the deviation exceeds `tol` (see
[Precision](precision.md#checking-a-float-result-verify)).
