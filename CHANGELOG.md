# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this
project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Versions
before 0.9.0 are not listed here; see the git history and the
[GitHub releases](https://github.com/ComicIvans/polyharmonics/releases).

## [0.9.0] - 2026-12-10

This release fixes wrong numeric results for high degrees and makes the API stricter and
more consistent. It also adds many new modules: other families of functions (Gegenbauer,
Jacobi, Zernike, Legendre functions of the second kind, solid, vector, spin-weighted and
hyperspherical harmonics), quadrature, expansions and series, coupling coefficients,
rotations, export to LaTeX and code, tables, plots, solved applications, accuracy tables
and a self-check. It contains breaking changes: read the "Changed" section before
upgrading.

### Changed

Breaking changes:

- **The evaluation keyword `eval` is renamed `at`**, because `eval` shadowed the Python
  builtin: write `legendre(2, at=0.5)` instead of `legendre(2, eval=0.5)`. There is no
  deprecated alias, so `eval=` raises `TypeError`. On the command line the option is
  `--at`, with `--eval` kept as an alias (the `benchmark` commands keep `--eval`).
- **`polar` and `at` are now keyword-only** in `legendre(n, /, *, polar=False, at=None)`
  and `associated_legendre(n, m, /, *, polar=False, at=None)`. Before, `legendre(1, 0)`
  silently meant `polar=0`. Write `legendre(2, at=0.5)` instead of `legendre(2, False,
  0.5)`; `legendre(2, 0.5)` now raises `TypeError`.
- **The degree `n` and the order `m` are positional-only** in `legendre`,
  `associated_legendre`, `spherical_harmonic` and the benchmarked variants:
  `legendre(n=2)` raises `TypeError`.
- **The symbols are real.** `x`, `th` (θ) and `phi` (φ) are declared with `real=True`, so
  `re`, `im`, `Abs` and `conjugate` simplify on the returned expressions (for example
  `simplify(re(spherical_harmonic(1, 1)))` gives `sqrt(6)*sin(θ)*cos(φ)/(4*sqrt(pi))`).
  A plain `Symbol("x")` is a different symbol: use `polyharmonics.symbols`.
- **Polar expressions are built directly** as `sin(θ)^|m|` times a polynomial in `cos θ`,
  instead of substituting `√(1 − x²) = sin θ` and calling `trigsimp`. They contain no
  square roots or absolute values, so they stay correct for θ outside `[0, π]` with real
  symbols, and they are faster to build. The printed form changes, for example
  `associated_legendre(2, 1, polar=True)` is now `3*sin(θ)*cos(θ)` (before,
  `3*sin(2*θ)/2`), and `associated_legendre_rec(..., polar=True)` no longer has
  `1/tan(θ)` terms.
- **Stricter input validation**, the same in every public function:
  - `n` must be a non-negative integer. Python and NumPy integers are accepted. Floats,
    bools and strings raise `TypeError` (before, some were truncated or accepted), and a
    negative `n` raises `ValueError` (before, it could silently return 0).
  - `m` must be an integer (`TypeError` otherwise).
  - `at`, `th` and `phi` must be real numbers or array-likes of real numbers
    (`TypeError` otherwise). Real SymPy numbers such as `sympy.pi / 4` and `Decimal`
    values are accepted; strings, `None` and booleans are not, and complex numbers only
    with the new `associated_legendre(..., branch_cut=3)`. The new `"mpmath"` and
    `"sympy"` backends also accept exact inputs such as `"0.1"` or `Fraction(1, 3)`.
  - Without `polar`, `associated_legendre` raises `ValueError` if `at` is outside
    `[-1, 1]` and `m != 0` or `diff_n > 0` (unless `branch_cut=3`). Before, the outcome
    depended on the parity of `m` and on scalar or array input (`TypeError`,
    `ValueError`, `nan` or a polynomial continuation).
  - `spherical_harmonic` (and the new `real_spherical_harmonic`, `surface_gradient`,
    `spherical_harmonic_all` and `synthesize`) raise `ValueError` if only one of `th`
    and `phi` is given or if their shapes are not broadcastable.
  - Options are checked too: `polar`, `csphase` and `real` must be bools, and `diff_n`
    and `branch_cut` integers (`TypeError` for another type, `ValueError` for an integer
    out of range); the string options raise `ValueError` for unknown values, and options
    that cannot be combined (`branch_cut=3` with `polar` or `diff_n`, `diff_n` with
    `backend="mpmath"`) raise `ValueError`.
- **`|m| > n` gives 0 everywhere**: symbolic `Integer(0)` and numeric zeros, for
  `associated_legendre` and `spherical_harmonic`. Before, symbolic `spherical_harmonic`
  returned `nan` or 0 depending on the sign of `m`, and the numeric version raised an
  error.
- **Consistent return types**: with the default NumPy backend, a real number as `at`
  gives a Python `float` (`complex` for `spherical_harmonic` and for
  `associated_legendre(..., branch_cut=3)`), and an array-like gives a float (complex)
  `numpy.ndarray` with the shape of the input. Before, results could be `int`, 0-d arrays
  or SymPy numbers depending on the input and the degree. The new backends return mpmath
  numbers (`backend="mpmath"`: `mpf`, or `mpc` for complex results) or exact SymPy numbers
  (`backend="sympy"`), or object arrays of them.
- **`spherical_harmonic` broadcasts `th` against `phi`**, so a grid can be passed as
  `th=theta[:, None], phi=phi[None, :]`. Before, the shapes had to match and a mismatch was
  reported as a misleading `TypeError`.
- **Numeric polar values for θ outside `[0, π]`** now use `sin θ` with its sign for
  `√(1 − x²)`, like the symbolic expressions. Before, the numeric values used `|sin θ|`, so
  numeric and symbolic results had opposite signs for odd `m`.
- **Python 3.11 or newer is required** (Python 3.10 reached its end of life in October
  2026). Python 3.11 to 3.14 are tested.
- **The command line interface is an optional extra.** `pip install polyharmonics` only
  installs NumPy and SymPy; the `polyharmonics` command needs
  `pip install "polyharmonics[cli]"` (Typer, Rich, Matplotlib and SciPy). Without the extra
  the command prints that hint and exits with code 1. The CLI no longer uses pandas and
  tabulate. The other optional features have their own extras (see
  [Infrastructure](#infrastructure)).
- **CLI options changed:**
  - The symbolic benchmarks are now
    `benchmark symbolic legendre|associated-legendre|spherical-harmonic`, next to the new
    `benchmark numeric` and `benchmark report`. The old
    `benchmark legendre` etc. still work but are hidden from the help, and existing CSV
    files are still read.
  - `plotsh`: colour scales are symmetric around the largest absolute value, the
    colourbar label reads "Re Y" (or "S" for real harmonics), and a pair with `|M| > N`
    is a usage error instead of a blank plot.
  - `plot2d`: the short options are now `-l` (`--legendre`) and `-a`
    (`--associated-legendre`); before they were declared as `--l` and `--al`, so `-l`
    failed.
  - `plot2d`, `plotsh` and `plotbench`: new `--save/-o FILE` (the format comes from the
    extension, `.png` if missing), `--force/-f` and `--show/--no-show`. With `--save` the
    figure is not shown unless `--show` is given.
  - `benchmark ... --csv PATH` takes a path (`.csv` is added if missing) instead of a file
    name in the current directory, refuses to overwrite an existing file unless
    `--force/-f` is given (checked before running), and prints the absolute path.
  - `benchmark`: new `--repeat`, `--check` and `--rtol` options. `--max-time` must be
    positive and finite.
  - `benchmark spherical-harmonic --eval` takes a single `THETA:PHI` pair; before, a list
    was silently accepted and only the last pair was used.
  - Benchmark CSV files have a new format: an ASCII header with a `kind` column, then
    `eval`, `n` (and `m`) and one column per method, written as UTF-8. Cells are a time in
    seconds or `TIMEOUT`, `SKIPPED` or `ERROR`. `plotbench` still reads the old format.

Other changes:

- The benchmarked symbolic variants (`legendre_def`, `legendre_rec`, `legendre_exp`,
  `associated_legendre_def`, `associated_legendre_rec`, `associated_legendre_rec_alt`)
  keep their methods and arguments, with the changes above: `eval` is now `at`, and `n`
  and `m` are positional-only. They now evaluate numbers with `sympy.lambdify` instead of
  `subs` point by point, which is much faster.

### Added

#### Core

- `polyharmonics.symbols` module with the real SymPy symbols `x`, `th` (θ) and `phi` (φ)
  used in the expressions, and `theta` as an alias of `th` (the same symbol). It also
  holds the real Cartesian coordinates `X`, `Y`, `Z` (harmonic polynomials, Zernike
  polynomials on the disk) and the radius `rho` (ρ) of the unit disk, so every module
  uses the same symbols. All of them are re-exported at the top level (`polyharmonics.x`,
  `polyharmonics.X`, ...).
- `spherical_harmonic` accepts `theta=` as a keyword alias of `th=` (passing both raises
  `TypeError`).
- `polyharmonics.clear_cache(*, memory=True, disk=False)` frees the expressions cached by
  the symbolic methods (`memory`) and removes the entries of the disk cache (`disk`, see
  [Infrastructure](#infrastructure)).
- Real (tesseral) spherical harmonics: `real_spherical_harmonic(n, m, th, phi)` and
  `spherical_harmonic(..., real=True)`, `Sₙᵐ = √2 Re Yₙᵐ` (m > 0), `Yₙ⁰` and
  `√2 Im Yₙ^|m|` (m < 0) without any extra `(−1)ᵐ` (`S₁¹ ∝ x`, `S₁⁻¹ ∝ y`, `S₁⁰ ∝ z`),
  built from `cos(mφ)` and `sin(|m|φ)` without complex arithmetic.
- Conventions: `csphase=True` (Condon–Shortley phase `(−1)ᵐ`, as SciPy) and
  `normalization="unnormalized"`, `"orthonormal"`, `"4pi"` or `"schmidt"` (type alias
  `polyharmonics.Norm`) in `associated_legendre`, `spherical_harmonic`,
  `real_spherical_harmonic`, `surface_gradient` and the `*_all` functions. The normalized
  functions are computed directly from the normalized recurrence, without going through
  the unnormalized ones. The new module `polyharmonics.conventions` documents the factors
  and provides `legendre_normalization`, `harmonic_normalization` (exact SymPy or float),
  their logarithms `log_legendre_normalization` and `log_harmonic_normalization` (any
  degree), `csphase_factor`, `NORMALIZATIONS` and
  `convert_coefficients(coeffs, from_=(norm, csphase), to=(norm, csphase), real=False)`,
  which converts expansion coefficients (packed arrays or `{(n, m): c}` dicts, with exact
  factors for SymPy values) between conventions.
- `polyharmonics.all_degrees` with `legendre_all`, `associated_legendre_all` and
  `spherical_harmonic_all`: every function with `0 ≤ n ≤ L`, `|m| ≤ n` in one sweep of
  the recurrence (O(L² N) instead of O(L³ N)), with the same options as the single-`(n, m)`
  functions. Layouts `"packed"` (index `n*n + n + m`, default), `"square"` (`[n, m + L]`)
  and `"scipy"` (as `scipy.special.assoc_legendre_p_all` / `sph_harm_y_all`, negative m
  wrapped at the end); `out=` for `associated_legendre_all`. Without points they return
  the exact SymPy expressions (a list for `legendre_all`, a dict `{(n, m): expr}` for the
  others). Helpers `lm_index(n, m)` and `lm_from_index(i)`, and `synthesize(coeffs, th,
  phi)` to evaluate `Σ cₙₘ Yₙᵐ` (or `Sₙᵐ`) from packed or dict coefficients with O(L N)
  memory.
- Derivatives: `diff_n=1` or `2` in `associated_legendre` (with `wrt="theta"` or `"x"`),
  `spherical_harmonic`, `real_spherical_harmonic` and the `*_all` functions return the
  value and its first derivatives (a tuple, or a leading axis for `*_all`). Symbolic
  results use `sympy.diff`; numeric ones use stable identities without `1/sin θ`, exact at
  the poles.
- `surface_gradient(n, m, th, phi)`: the components `(∂Y/∂θ, (1/sin θ) ∂Y/∂φ)` of the
  surface gradient of `Yₙᵐ` (or `Sₙᵐ` with `real=True`), finite and exact at the poles.
- Object-oriented API (`polyharmonics.objects`): `LegendreP`, `AssociatedLegendreP` and
  `SphericalHarmonic` (with `real=True` for the real harmonics).
  - They are immutable, hashable dataclasses with a cached exact `.expr` (and `.polar`).
  - Calling an object evaluates it numerically through the functional API, with all its
    options (`backend`, `dps`, `verify`, `diff_n`, ...); the point can be passed by
    position or with `at=` (`P(0.5)` or `P(at=0.5)`). Typed `@overload`s give scalar,
    array and derivative-tuple return types.
  - Methods: `.diff(k)` (symbolic derivatives of any order), `.latex()`, Jupyter display
    (`_repr_latex_`, and `_repr_html_` with MathML), `.to_function()`,
    `.codegen(language)`, `.plot(**kw)`, `.conjugate()` (alias `.conj()`), `.replace(...)`,
    `SphericalHarmonic.to_shcoeffs()` and `.gradient()`, `LegendreP.to_numpy()` (a
    `numpy.polynomial.Legendre` series), and a `repr` that can be evaluated.
  - Linear combinations of `SphericalHarmonic` objects (`2 * Y + Z`, `Y - Z`, `Y / 3`,
    `sum([...])`, also mixing conventions) return an `SHCoeffs` expansion. Dividing by
    zero raises `ZeroDivisionError`, and plotting the zero function (`|m| > n`) raises a
    clear `ValueError`. numpy ufuncs such as `np.conj` do not accept the objects: use the
    methods.
- The main functions and classes of every new module are exported lazily at the top level
  (`from polyharmonics import gegenbauer, wigner_3j, sh_expand, ...`), and every public
  submodule is an attribute of the package (`polyharmonics.quadrature`,
  `polyharmonics.rotations`, ...). `import polyharmonics` still loads neither NumPy nor
  SymPy nor any optional dependency.
- `__all__` in the package and its public modules, and a `py.typed` marker (PEP 561).
  The public functions have typed overloads: without `at` they return a SymPy
  expression, with a scalar a `float` (`complex` for `spherical_harmonic`) and with an
  array a NumPy array.

#### Numerics

- Hobson functions: `associated_legendre(..., branch_cut=3)` gives the associated Legendre
  functions of type 3, for `|x| > 1` and complex arguments (exact symbolic expressions
  with `sqrt(x - 1)*sqrt(x + 1)`, and complex numeric values from a stable recurrence with
  an extended exponent). They equal `scipy.special.assoc_legendre_p(..., branch_cut=3)` and
  `mpmath.legenp(..., type=3)` without phase corrections.
- Exact and arbitrary precision evaluation: `backend="mpmath"` (with `dps` digits) and
  `backend="sympy"` (exact) in `legendre`, `associated_legendre`, `spherical_harmonic` and
  `real_spherical_harmonic`, and `verify=tol`, which re-evaluates a sample of the float
  results in mpmath and issues a `PrecisionWarning` (new module `polyharmonics.warnings`,
  also exported as `polyharmonics.PrecisionWarning`) when they deviate by more than `tol`.
  The global `mpmath.mp.dps` is restored after each call, and calls from several threads
  are serialized, so none of them sees another's precision.
- The all-degrees kernel uses the same extended exponent as the single functions, with
  one exponent per order, so `associated_legendre_all(..., normalization="orthonormal")`
  is accurate for any degree (`P̄₃₀₀₀⁵⁰⁰` at θ = 11.5°, whose seed `sin⁵⁰⁰ θ ≈ 1e-350` is
  below the float range, matches mpmath at 50 digits).
- Array API support in the `*_all` functions (`xp=`, or detected from PyTorch, JAX,
  CuPy... inputs with the optional `array-api-compat`, extra `polyharmonics[array-api]`):
  a pure array API implementation of the same recurrence that keeps the library, dtype
  and device of the input (without the extended exponent, so with a reduced range).

#### Families

- Gegenbauer and Jacobi polynomials (`polyharmonics.gegenbauer_polynomials`,
  `polyharmonics.jacobi_polynomials`):
  - `gegenbauer(n, alpha, *, at=None, polar=False, normalization="standard"|"orthonormal")`
    gives `C_n^α` and `jacobi(n, alpha, beta, ...)` gives `P_n^(α,β)`. The symbolic forms
    are exact for rational parameters (strings such as `"1/2"` stay exact), accept
    symbolic parameters, and are valid for every α and β, including values where sympy
    fails.
  - The numeric forms use stable recurrences that stay accurate near `x = ±1`, for large
    degrees and for very small α, and only overflow when the true value does. Jacobi
    switches to an exact explicit sum in mpmath where the recurrence breaks down or loses
    accuracy (α+β at or near an integer ≤ −2, very negative or huge parameters).
  - With `normalization="orthonormal"` they return `C_n^α/sqrt(h_n)` (at α = 0 the
    Chebyshev limit `sqrt(2/π) T_n`). `polar=True` uses `x = cos θ`.
  - `gegenbauer_weight` and `jacobi_weight` (orthogonality weights),
    `gegenbauer_norm_squared` and `jacobi_norm_squared` (exact squared norms), and
    `gegenbauer_roots` and `jacobi_roots` (Gauss quadrature by Golub–Welsch with a Newton
    step and Christoffel weights).
  - `legendre_rodrigues(n)` (Rodrigues' formula) and `associated_legendre_jacobi(n, m)`
    (`Pₙᵐ` from a Jacobi polynomial) return exactly the same expressions as `legendre`
    and `associated_legendre`.
- Legendre functions of the second kind (`polyharmonics.legendre_second_kind`):
  `legendre_q(n, *, polar, at, branch_cut, method)` and
  `associated_legendre_q(n, m, *, polar, at, csphase, branch_cut, method)`.
  - The symbolic form is exact, `Pₙᵐ·Q₀ + polynomial / sqrt(1-x²)^k`; `method="rec"`
    (Bonnet's recurrence, default) and `"exp"` (explicit sum) build the same expression.
  - `branch_cut=2` gives the Ferrers functions on (−1, 1) and `branch_cut=3` the Hobson
    functions in the complex plane cut along [−1, 1]. No Condon–Shortley phase:
    `(-1)^m · scipy.special.lqmn` for type 2.
  - Stable evaluation: forward recurrence on the cut, Miller's backward algorithm where
    `Qₙ` is the minimal solution, an extended exponent range, signed infinities at
    `x = ±1`, and accurate values right up to the poles with `polar=True`.
  - `polyharmonics.legendre_second_kind.check_wronskian(n, m=0, *, branch_cut)` checks
    `W[Pₙᵐ, Qₙᵐ] = (n+m)!/(n−m)!/(1−x²)` exactly.
- Zernike polynomials on the unit disk (`polyharmonics.zernike_polynomials`):
  - `zernike_radial(n, m, rho=None, *, method="jacobi"|"exp")` is exact in sympy and
    numerically stable for large degrees (the Jacobi relation, run in `t = ρ²` near the
    center).
  - `zernike(n, m, rho=None, phi=None, *, normalization="standard"|"noll"|"orthonormal",
    cartesian=False)` gives `Z_n^m` (cosine for m ≥ 0, sine for m < 0); with
    `cartesian=True` it returns a polynomial in `X` and `Y`, or takes `(x, y)` points.
  - Noll and OSA/ANSI single indices (`noll_to_nm`, `nm_to_noll`, `osa_to_nm`,
    `nm_to_osa`, `zernike_indices`), and `zernike_basis`, `zernike_series` and
    `zernike_fit` (least-squares coefficients of sampled data; NaN samples are ignored).
- Harmonic polynomials and solid harmonics (`polyharmonics.harmonic_polynomials`), exact
  in the Cartesian symbols `X`, `Y`, `Z`:
  - `solid_harmonic(n, m, xyz=None, kind="regular"|"irregular", real=..., csphase=...,
    normalization="racah"|...)`: `r^n Y_n^m` as exact homogeneous harmonic polynomials,
    or `r^{-n-1} Y_n^m`. With `normalization="orthonormal"` the restriction to the unit
    sphere equals `spherical_harmonic`. Points passed as `xyz` are evaluated through the
    stable `spherical_harmonic` recurrences (accurate at high degree).
  - `harmonic_polynomial_basis(n)` and `dim_harmonic(n, d)`; `fischer_decomposition(p)`
    (exact `p = Σ |x|^{2k} h_k` in any dimension through `vars=`);
    `project_onto_harmonics(p, n)`; `kelvin_transform(f)`, `laplacian(p)` and
    `is_harmonic(p)`. Other symbols named `x, y, z, X, Y, Z` (such as those of
    `sympy.abc`) raise `ValueError` instead of being treated as constants.
- Vector spherical harmonics (`polyharmonics.vector_harmonics`):
  `vector_spherical_harmonic(n, m, kind, th=None, phi=None, *, basis="spherical"|"cartesian",
  normalization="orthonormal"|"unit", real=False, csphase=False)` gives the radial field
  `Yₙᵐ r̂` (`kind="Y"`), the gradient field `Ψ = r∇Y` (`"Psi"`), the toroidal field
  `Φ = r̂ × Ψ` (`"Phi"`) and Hill's unit-norm `"V"` and `"W"`: a symbolic 3×1 sympy
  `Matrix`, or a numeric `(3, ...)` array exact at the poles. The convention is that of
  Barrera et al. (1985) times `(−1)ᵐ` (`csphase=True` gives theirs).
  `vector_harmonic_squared_norm`, `surface_divergence` and `surface_curl` complete the
  module.
- Spin-weighted spherical harmonics (`polyharmonics.spin_harmonics`):
  `spin_weighted_harmonic(s, n, m, th, phi)` (alias `spin_weighted_spherical_harmonic`),
  `ₛY_n^m = sqrt((2n+1)/4π) e^{imφ} d^n_{m,-s}(θ)`, so `₀Y_n^m` is exactly
  `spherical_harmonic(n, m)`; `csphase=True` gives Goldberg's convention (as in
  gravitational-wave tables such as LALSuite). The symbolic form is exact; numeric values
  use the stable Wigner `d` with relative accuracy even at `1e-200`. The spin raising and
  lowering operators `eth` and `eth_bar` follow the Newman–Penrose convention.
- Hyperspherical harmonics on `S^(d-1)` (`polyharmonics.hyperspherical`):
  `hyperspherical_harmonic(n, labels, angles=None, *, d, real=False)`, orthonormal, built
  from a chain of Gegenbauer polynomials, exact symbolically and stable numerically; for
  d = 3 it reproduces `spherical_harmonic` and `real_spherical_harmonic` exactly. Also
  `harmonic_indices`, `dimension_of_harmonics`, `surface_area` (alias `sphere_area`),
  `hyperspherical_angles`, `hyperspherical_to_cartesian` / `cartesian_to_hyperspherical`,
  and the addition theorem and Funk–Hecke formula in dimension d: `zonal_harmonic_d`,
  `addition_theorem_check_d` and `funk_hecke_d`. The dimension `d` is positional after
  the degree (`zonal_harmonic_d(n, d, at=t)`, `dim_harmonic(n, d)`), and
  `funk_hecke(f, n, d=4)` delegates to `funk_hecke_d`.

#### Sphere analysis

- Quadrature (`polyharmonics.quadrature`):
  - `gauss_legendre(n)`: Gauss–Legendre nodes and weights by Newton's method on the
    library's own recurrence (O(n²)), refined with Stieltjes' asymptotic series near
    `x = 0`. Every node is within 1 ulp of mpmath for `n` up to 5000 and the weights
    within about 2e-14. Also `method="exact"` (radicals for `n ≤ 5`, `CRootOf` beyond),
    mpmath nodes with `dps=`, and `method="scipy"`.
  - `sphere_grid(L, kind="gl"|"dh"|"equiangular")` (Gauss–Legendre × equispaced,
    Driscoll–Healy, Fejér midpoints) and `sphere_quadrature(degree, rule=...)`, which
    returns a `SphereQuadrature` (unpacks as `theta, phi, weights`) for any rule, including
    the Lebedev–Laikov rules (orders 3–31 built in, 35–131 from
    `scipy.integrate.lebedev_rule`), Fibonacci lattices and seeded Monte Carlo.
  - `inner_product(f, g, L=...)`, `gram_matrix(L, ...)`, `check_orthogonality(L, ...)`
    (an `OrthogonalityReport`) and `quadrature_benchmark(max_degree, rules=...)`, which
    tabulates the number of points and the error of each rule.
- Spherical harmonic analysis and synthesis (`polyharmonics.expansion`):
  - `sh_expand` computes coefficients by quadrature on Gauss–Legendre, Driscoll–Healy,
    equiangular or Lebedev grids (FFT in φ, exact for band-limited functions), or by least
    squares with optional Tikhonov regularization on scattered points; `sh_synthesize`
    evaluates a series on the same grids (inverse FFT in φ on product grids);
    `sh_expand_symbolic` gives exact sympy coefficients; `expansion_grid` returns the
    sampling grid of each rule.
  - `SHCoeffs`: packed coefficients plus their convention, with indexing,
    `to_dict`/`from_dict`, `evaluate`, `convert` (normalization, Condon–Shortley phase,
    complex ↔ real basis), `truncate`, arithmetic, `rotate`, `power_spectrum`,
    `cross_spectrum` and a matplotlib `plot`.
  - `power_spectrum` and `cross_spectrum` do not depend on the convention (per degree, per
    lm or per order, with an optional 4π mean).
- Legendre, associated Legendre and Laplace series (`polyharmonics.series`):
  `legendre_series(f, N, method="exact"|"quadrature"|"auto", ...)`,
  `associated_legendre_series(f, m, N, ...)` and `laplace_series(f, L, real=False, ...)`
  return `LegendreSeries` and `LaplaceSeries` objects with exact or quadrature
  coefficients, Clenshaw evaluation, partial sums, `to_expr()`, L² errors from Parseval's
  identity and convergence fits. Exact integration has closed forms for piecewise sums of
  polynomials, exponentials and trigonometric functions; `method="auto"` falls back to
  quadrature with a `UserWarning`, and `timeout=` limits `sympy.integrate` (in a
  process started with `spawn`, whose start-up time is not counted: a script that uses
  it needs an `if __name__ == "__main__":` guard). The quadrature of the odd orders of
  `associated_legendre_series`, whose `Pₙᵐ` carry a factor `√(1 − x²)`, uses
  Gauss–Legendre panels in θ (`x = cos θ`), so the coefficients and the L² errors
  converge spectrally for smooth `f` (in `x` they converged only algebraically).
- Zonal harmonics and the Funk–Hecke formula (`polyharmonics.zonal`): `zonal_harmonic`,
  `reproducing_kernel`, `addition_theorem_check`, `unsold` (Unsöld's theorem),
  `funk_hecke(f, n)` (the eigenvalue `λₙ = 2π ∫ f(t) Pₙ(t) dt`, exact with sympy for the
  kernels it integrates reliably, otherwise adaptive Gauss–Legendre quadrature with a
  `PrecisionWarning` when it cannot be trusted), `apply_funk_hecke` (a zonal operator on
  spherical harmonic coefficients), `poisson_kernel(r)` and `heat_kernel(τ)`.
- Solved applications (`polyharmonics.applications`), exact symbolically and numeric with
  points:
  - Angular momentum operators `angular_momentum` (Lz, Lx, Ly, L+, L-, L2) and
    `laplace_beltrami`, acting on sympy expressions, strings in th/theta/phi/x, or
    `SHCoeffs`; `ladder_coefficient` and `angular_momentum_matrix`. Without the
    Condon–Shortley phase, `L± Yₙᵐ = -sqrt((n∓m)(n±m+1)) Yₙ^{m±1}` (note the minus
    sign).
  - The Dirichlet problem inside and outside a sphere (`dirichlet_ball`, and
    `poisson_integral` for data that is not band-limited) and the heat equation on the
    sphere (`heat_sphere`).
  - Electrostatic multipoles (`multipole_moments` of point charges or a density,
    `multipole_potential`), the expansion of `1/|x − x'|`
    (`inverse_distance_expansion`) and Rayleigh's plane-wave expansion
    (`plane_wave_expansion`).
  - Hydrogen-like orbitals: `hydrogen_radial` (accurate far from the nucleus),
    `hydrogen_orbital` (complex or real), `hydrogen_energy` and `orbital_label`.

#### Coupling and rotations

- Coupling coefficients (`polyharmonics.coupling`): `wigner_3j`, `wigner_6j` and
  `clebsch_gordan` for integer and half-integer arguments, exact by default
  (`Rational * sqrt(n)`) or as accurate floats with `exact=False`;
  `gaunt(l1, l2, l3, m1, m2, m3, real=False, csphase=False, conjugate_third=False)`, the
  integral of three complex or real spherical harmonics in the library's convention;
  `product_expansion(n1, m1, n2, m2, real=False)` (alias `spherical_harmonic_product`),
  the exact expansion of `Y·Y` (or `S·S`), ready for `synthesize`; and
  `linearize_legendre(n1, n2)` (alias `legendre_product`), the Adams–Neumann
  linearization of `P_n1 P_n2`.
- Rotations (`polyharmonics.rotations`): `wigner_small_d`, `wigner_small_d_matrix`,
  `wigner_D` and `wigner_D_matrix`, plus `rotation_matrix` (active z-y-z Euler angles) and
  `rotate_coefficients` (packed arrays or dicts, complex or real bases, any normalization
  and phase). They use `D_lib = (−1)^{m'−m} D_CS`, so that
  `Y(R⁻¹ r) = Σ_{m'} Y^{m'}(r) D_{m'm}` for the library's harmonics; `csphase=True` gives
  the standard matrices (sympy `Rotation.D`) and `real=True` real orthogonal matrices.
  Results are exact for symbolic angles or with `exact=True`; the numerics (Trapani–Navaza
  / `J_x` eigen-decomposition, cached) are stable for degrees in the thousands.

#### Export and tables

- Export (`polyharmonics.export`): `to_latex` (LaTeX that compiles with pdflatex, with
  `\theta` and `\varphi`, labels and display modes), `latex_legendre`,
  `latex_associated_legendre` and `latex_spherical_harmonic` (braced indices and a note
  on the conventions), `latex_document` and `write_latex_document` (complete amsmath
  documents that break long formulas), `to_mathml` (ASCII-only, well-formed presentation
  or content MathML), `to_function` (a cached, vectorized numpy function) and `codegen`
  / `codegen_functions` (with `harmonic_functions`), which generate C99, Fortran 95,
  Julia, Rust or Python source with common subexpressions, optional Horner form and split
  complex values. A `PrecisionWarning` is issued above degree 25, where the expanded
  forms lose accuracy.
- Tables (`polyharmonics.tables`): `expression_table()` (the symbolic `Pₙ`, `Pₙᵐ`, `Yₙᵐ`
  or `Sₙᵐ` up to `n_max`) and `value_table()` (their values at given points with the
  numpy, mpmath or sympy backend, one sweep of the all-degree recurrences per row) in
  Markdown, LaTeX booktabs `tabular` or `longtable`, HTML, CSV, aligned text or strict
  ASCII JSON; `write_table()` infers the format from the file extension, and
  `expression_dataframe()` / `value_dataframe()` return a `pandas.DataFrame` (extra
  `pandas`).

#### Plotting

- Plots (`polyharmonics.plotting`, extra `plot`; matplotlib is imported lazily):
  - `plot_legendre` draws `Pₙ` and `Pₙᵐ` (with `polar`, `csphase`, `normalization`).
  - `plot_spherical_harmonic` draws `Yₙᵐ` or `Sₙᵐ`: `part` `real`, `imag`, `abs`,
    `abs2` or `phase` (domain colouring), `geometry` `radius` (lobes), `sphere` or `map`,
    and the map `projection` `mollweide`, `hammer` or `equirectangular`. It accepts `ax=`
    and raises a clear `ValueError` for values that overflow double precision.
  - `plot_map` (2D maps), `plot_pyramid(L)` (the triangle of all `(n, m)` with `n ≤ L`)
    and `max_pyramid_resolution(L)`.
  - `backend="plotly"` (extra `plotly`) for interactive 3D plots, maps and the pyramid.
  - `animate(n, m, kind="rotation"|"phase")` returns a matplotlib `FuncAnimation` (GIF
    with Pillow, MP4 with ffmpeg).
- `polyharmonics.widgets.explore()`: an ipywidgets explorer for Jupyter (extra
  `jupyter`).
- CLI: `plot2d` and `plotsh` accept `--dpi` and `--style` and draw through the library
  functions; `plotsh` also accepts `--part`, `--geometry radius|sphere`,
  `--map mollweide|hammer|equirectangular`, `--real` and `--title`.

#### Verification

- Accuracy tables (`polyharmonics.accuracy`): `accuracy_table()` measures the float
  accuracy of `legendre`, `associated_legendre` and `spherical_harmonic` (and optionally
  scipy, the mpmath backend or any callable) against an independent reference, the
  Rodrigues formula with exact integer coefficients evaluated in fixed point with a
  rigorous error bound. The result is an `AccuracyTable` of `AccuracyRow`s (max and
  median relative and ulp errors, underflow, overflow and nonfinite counts) with
  `to_markdown()` and `to_csv()`. Errors are relative to the local size of the function
  by default (`metric="local"`). Helpers `ulp_error()`, `reference_values()` and
  `default_points()`.
- Self-check (`polyharmonics.checks`), in the spirit of `numpy.test()`:
  `check_identity(name, mode="numeric"|"symbolic", ...)` checks one of 21 named
  identities (recurrences, orthogonality, Rodrigues, negative orders, derivatives and the
  ODE, the addition theorem, Unsöld, quadrature orthonormality, the surface Laplacian,
  normalization conversions, the Condon–Shortley relation, evaluation-path consistency,
  ...); `list_identities()` and `describe_identity()` list them; `selfcheck(quick=True,
  ...)` runs the catalogue in about 10 s and returns a `SelfcheckReport` (table,
  `to_markdown()`, `to_dict()`, `exit_code`); `compare_with_scipy()` and
  `compare_with_mpmath()` cross-check against `scipy.special` and mpmath with the
  `(−1)ᵐ` phase corrected.
- Benchmarks against SciPy: `polyharmonics benchmark numeric` compares `legendre`,
  `associated_legendre`, `spherical_harmonic` and the `*_all` functions with SciPy (and
  optionally the mpmath backend) over ranges of degrees and numbers of points.
  - Modes `single`, `all` and `loop`; the best of `--repeat` calls after an untimed
    warm-up, in a persistent worker process.
  - The largest error in ulps against an mpmath reference (SciPy's Condon–Shortley phase
    is removed only for this check); a correct overflow to infinity is not counted as an
    error, and `nan` results are reported apart.
  - The speedup and the fitted log-log scaling slope, next to the expected slope.
  - `--memory` measures the peak memory of every calculation with `tracemalloc`, in a
    separate untimed call (also for `benchmark symbolic`, which gains `--sizes`, the size
    of the expression tree).
  - `--out` writes a versioned JSON file, a CSV plus a `.env.json` file with the
    environment, or a new `numeric-<date>.json` in a folder. The environment includes
    Python, platform, CPU, library versions, BLAS/LAPACK and the git commit.
  - `benchmark report build` turns result files into markdown or self-contained HTML
    reports with tables, scaling slopes and plots, and `benchmark report compare BASE NEW`
    shows speedups and flags regressions in time and accuracy (`--fail-on-regression`
    for CI).
  - `plotbench` also plots numeric results: time against L, or accuracy against time
    with `--accuracy`.
- `benchmark symbolic ... --check` compares the evaluated values with SciPy (converting
  SciPy's Condon–Shortley phase with `(−1)ᵐ`) and exits with code 1 if any error is larger
  than `--rtol`. `--repeat K` keeps the best of K runs.

#### Infrastructure

- An opt-in persistent disk cache for symbolic results (`polyharmonics.cache`):
  `legendre`, `associated_legendre`, `spherical_harmonic`, `real_spherical_harmonic` and
  `surface_gradient` called without evaluation points are read back from disk in new
  processes. It is off by default.
  - Turn it on with `enable_disk_cache(path=None)` or the environment variable
    `POLYHARMONICS_DISK_CACHE` (`1` for the default directory, or an absolute path), and
    off with `disable_disk_cache()`. Called with no argument, `enable_disk_cache()` reuses
    the directory set earlier. Directories are made absolute; an empty path raises
    `ValueError`, and an environment value that is neither a flag nor an absolute path
    keeps the cache off with a `RuntimeWarning`.
  - The default directory is `platformdirs.user_cache_dir("polyharmonics",
    appauthor=False)` (extra `cache`), or `~/.cache/polyharmonics` without platformdirs.
  - Entries are keyed by the polyharmonics and sympy versions, the function and its
    arguments, so upgrades never serve stale results. They are JSON decoded from a fixed
    list of allowed sympy node types (nothing is unpickled or evaluated), with a SHA-256
    checksum against accidental corruption (not a signature: keep the directory private).
    Writes are atomic, and an I/O error never makes a computation fail.
  - `cache_info()` returns a `CacheInfo` with the directory, the number and size of
    entries, stale entries, and hit, miss, write and error counters.
- Optional extras, each imported lazily by the functions that need it, with an
  `ImportError` that names the extra: `scipy`, `plot` (matplotlib), `plotly`, `jupyter`
  (ipywidgets and matplotlib), `cache` (platformdirs), `array-api`, `pandas`, `cli`, and
  `all` for every one of them. The dev dependency group installs everything the tests
  need, and a new optional `docs` group has MkDocs Material and mkdocstrings.
- The README documents the library and the CLI with examples, a feature tour of every
  module with the extras table, and a "Conventions" section: no Condon–Shortley phase,
  how to convert to SciPy's convention, orthonormal spherical harmonics, θ as colatitude
  and φ as azimuth in radians, the `Pₙ⁻ᵐ` relation, `|m| > n` and the domain of `at`.
  The docstrings state the same conventions.
- A publish workflow that builds, checks and uploads the package to PyPI with Trusted
  Publishing when a GitHub release is published (the tag must match the version).
- A documentation site (MkDocs Material and mkdocstrings), published on GitHub Pages:
  - Getting started, a user guide page for every area of the library, and the API
    reference generated from the docstrings, one page per module.
  - A "Conventions" page with the exact relations with SciPy, SymPy, mpmath and
    pyshtools (Condon-Shortley phase, normalizations, real harmonics, sympy's `Znm`,
    Wigner D matrices, derivative and ladder signs), each one checked by a doctest
    except those with pyshtools.
  - A "Mathematical background" page: definitions, the recurrences, their stability,
    the extended exponent, and why the expanded polynomials fail at high degree.
  - A gallery whose images are drawn by `docs/gen_gallery.py` (the code shown next to
    each image is the code that drew it), the command line overview, the benchmarks,
    a command reference generated from the Typer application, and this changelog.
  - The examples of the pages run as doctests (`make docs-test`). `make docs` builds the
    site in strict mode, so any broken link or warning fails. The `docs` workflow builds
    it on every pull request and deploys it on every push to `main`.

### Fixed

- **Wrong numeric values for high degrees** (catastrophic cancellation). `legendre(n,
  at=...)` (`eval=` before this release), and `associated_legendre` and
  `spherical_harmonic` for `m` in `{0, ±1}`, evaluated the expanded symbolic polynomial
  in floating point, which gave garbage from `n ≈ 40` (for example
  `legendre(100, at=0.5)` returned 1892.5 instead of -0.0605) and was very slow. All numeric evaluation now uses stable, vectorized NumPy recurrences,
  accurate to about 1e-14 against SciPy for high degrees and orders of magnitude faster.
  Numeric calls no longer fill the symbolic caches.
- **`spherical_harmonic` overflow**: it raised `OverflowError` when `n + |m| ≥ 171`. The
  normalized recurrence now evaluates `Yₙᵐ` for large degrees (for example `n = 1000,
  m = 500`) without overflow.
- **Extended exponent range**: the recurrences keep a separate binary exponent
  (Fukushima's X-numbers), so intermediate values that leave the floating-point range
  no longer turn into 0, `inf` or `nan`. Very high orders near the poles are accurate,
  and `associated_legendre` never raises
  `OverflowError` for a large normalization factor; it returns `inf` (or 0) only when the
  true value is outside the floating-point range.
- **Precision near the poles**: in polar mode `sin θ` is computed from θ instead of
  `√(1 − cos² θ)`, so values for θ close to 0 or π keep their relative precision (before,
  `associated_legendre(1, 1, polar=True, at=1e-8)` returned 0.0).
- `associated_legendre_rec(store=False)` used `m` instead of the loop index in the
  recurrence, and its numeric branch multiplied by `√(1 − x²)` instead of dividing, so it
  was wrong for `m ≥ 2` numerically and `m ≥ 3` symbolically.
- `associated_legendre_rec(store=False, polar=True, at=θ)` applied `cos` twice.
- `associated_legendre_rec` and `associated_legendre_rec_alt` could return `nan` at
  `x = ±1` for `m ≥ 1`; they now return 0 there.
- `associated_legendre_rec_alt` returned `nan` for every `m ≥ 151` because
  `float((2m-1)!!)` overflowed. `Pₘᵐ` is now built step by step, so the result is correct
  whenever the value fits in a float, and `inf` when it does not, like the public
  `associated_legendre`.
- The caches of the symbolic methods (`legendre_store`, `ass_legendre_store`) are now
  thread-safe, and so are concurrent symbolic calls: SymPy grows its factorial table and
  its prime sieve lazily and without a lock, so two threads could corrupt them for the
  rest of the process (wrong Legendre coefficients); polyharmonics now fills both tables
  when it is imported and serializes its cached symbolic constructions. Every change of
  mpmath's global precision in the library (quadrature, series, checks, accuracy, Jacobi)
  holds the same lock, so concurrent calls keep the precision they asked for.
- Boolean flags (`polar`, `cartesian`, `horner`, `cse`, `header`, `presentation`,
  `factor_constant`, `nonzero`, `legend`, `colorbar`, `memory`, `disk`,
  `include_scipy`...) reject non-bool values: a string such as `"False"` is truthy and
  silently switched them on.
- `compare_with_scipy` and the `selfcheck` command no longer fail with SciPy 1.15–1.17,
  whose `assoc_legendre_p(..., norm=True)` returns unnormalized values at `x = ±1`; the
  exact endpoint values are used there. The `ImportError` raised when SciPy is missing
  names the `polyharmonics[scipy]` extra.
- `polyharmonics.legendre_polynomials`, `associated_legendre_functions`,
  `spherical_harmonics` and `warnings` are attributes of the package after a bare
  `import polyharmonics`. `LaplaceSeries.__call__` accepts `theta=` like the other
  functions, `angular_momentum_matrix(n, op=...)` accepts the operator by keyword, and
  `surface_gradient` has typed overloads for a `bool` flag.
- The angular momentum operators of `polyharmonics.applications` write `cos θ / sin θ`
  instead of `cot θ` (SymPy < 1.13 lambdifies `cot(θ)**2` as `tan θ`). Rust code
  generation writes a zero as `0.0` with SymPy < 1.13. The array API backend works with
  NumPy 1.x on Windows (`ldexp` needs 32-bit exponents).
- The docstring examples were wrong (for example `legendre(1, 0)`); they are now correct
  and run as doctests.
- CLI and benchmarks:
  - `polyharmonics ... | head` stops quietly instead of printing a `BrokenPipeError`
    traceback.
  - Commands that take negative arguments (`wigner-3j`, `clebsch-gordan`, `jacobi`...)
    report a mistyped option as "No such option" instead of reading it as one more value.
  - Errors from the library name the command line options (`--dps needs --backend
    mpmath`, `--format`, `--polar`, `--at`) instead of the Python keywords; `accuracy`
    reports an unknown `--normalization` or `--compare` and an empty `--orders` as usage
    errors; `plotsh --html` reports option conflicts before checking for plotly.
  - `funk-hecke --dim d` computes the Funk–Hecke eigenvalue on the sphere `S^(d-1)`.
  - `benchmark spherical-harmonic` crashed in every run (it passed a removed `eval`
    keyword) and reported the crash time as the result.
  - A crashed calculation was recorded as a valid time. Failures are now shown as `ERROR`
    with their message and the command exits with code 1.
  - Benchmarks timed process creation and imports, used a busy-wait loop and never joined
    stopped processes. One persistent worker now measures each call itself with
    `perf_counter`; slow calls are stopped (`TIMEOUT`) and larger cases with that method
    are `SKIPPED`.
  - `plotbench` read the CSV with the locale encoding and failed on Windows. Its error
    paths exited with status 0; a missing file now exits with 2 and an invalid file with 1.
  - `--color` was ignored (the color was formatted as `Color.red1`).
  - The CLI crashed with `UnicodeEncodeError` when standard output was not UTF-8 (redirected
    output, pipes, Windows consoles, CI).
  - Out-of-domain arguments crashed with tracebacks; they are now usage errors (exit code
    2), and library `ValueError`/`TypeError` are reported the same way.
  - Benchmark tables lost their title when `--eval` was not given, and were cut at 80
    columns when written to a file or a pipe.
  - Symbolic spherical harmonics were labelled `P` instead of `Y`, LaTeX output missed the
    braces for multi-digit or negative indices, and `plot2d` legends broke for them and
    said `(x)` in polar mode.
  - Benchmark plots forced the axes to start at 0, hiding negative orders, and `plotsh`
    used a fixed color scale of ±0.5 that saturated for common harmonics.
  - Help texts with typos or naming options that do not exist.
  - Every command imported Matplotlib, pandas and SciPy at startup; they are now imported
    only by the commands that use them.
  - `benchmark associated-legendre --check` reported false failures where SciPy's `lpmv`
    returns `nan` (negative orders with `|m| > n`, values beyond its range); it now falls
    back to `assoc_legendre_p` for those cells.
  - A benchmark worker that died at start-up hung the command, and killing the command
    left the worker running. The worker is now watched in both directions.
  - An output file in a directory that is not writable, a CSV that cannot be written and
    an invalid Matplotlib title (mathtext) now give a clear error instead of a traceback.
  - Benchmarks printed NumPy `RuntimeWarning`s for values that overflow on purpose.
- Packaging and CI:
  - The license metadata listed a GPLv3+ classifier although the license is BSD-3-Clause;
    the metadata now uses the SPDX `license` field (PEP 639).
  - Typer with an unbounded Click could install a CLI that crashed on `--help`; NumPy was
    capped below 2, which made the package uninstallable from wheels on recent Python
    versions. Dependencies are now declared with lower bounds only and updated to their
    latest releases.
  - Coverage settings were ignored (wrong section names) and measured the tests instead of
    the package; doctests were configured but never collected.
  - `make test` was broken on Windows; the Makefile now has one set of recipes, run
    through Poetry, for every platform.
  - CI tested only Python 3.10 on Linux with an outdated cache action. It now runs lint,
    type checks (mypy) and a security scan (bandit), the tests on Linux and Windows for
    Python 3.11 to 3.14 (plus macOS), and a fresh install from the declared dependency
    ranges.
  - The old Probot stale configuration, which was never read, is replaced by a stale
    workflow, and the pre-commit hooks are updated.
  - Typo "Ortogonal" in the project description.
- Tests: the suite now compares against independent references (SciPy, mpmath and exact
  values) for high degrees, odd and negative orders and polar angles outside `[0, π]`,
  adds property-based tests (hypothesis), input validation tests and CLI tests, and runs
  the docstring examples. The old tests reused loop variables, compared the cartesian
  expressions in the polar check, and used unseeded random inputs.

### Removed

- The coverage badge image (`assets/images/coverage.svg`), which `make test` regenerated
  and which showed a stale value.
