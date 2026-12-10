# API reference

These pages are generated from the docstrings of the package, one page per module. The
main functions are also importable from the package itself (`from polyharmonics import
legendre, gaunt, sh_expand`); the package imports its submodules lazily, so only what you
use is loaded.

Signatures show the defaults of every option. The degree and order are positional-only
and every option is keyword-only; the evaluation points are `at=` for functions of $x$
and `th`/`phi` (alias `theta`) for functions on the sphere. Types depend on the inputs:
without points the result is a SymPy expression, with a number a Python scalar, and with
an array a NumPy array of the broadcast shape.

A few arguments follow their own rules:

- The dimension `d` of the hyperspherical functions is positional-only right after the
  degree (`dimension_of_harmonics(n, d)`, `harmonic_indices(n, d)`,
  `zonal_harmonic_d(n, d, at=...)`, `funk_hecke_d(f, n, d)`, and `dim_harmonic(n, d)`,
  where `d` defaults to 3),
  and keyword-only where it follows labels or points
  (`hyperspherical_harmonic(n, labels, angles, d=...)`,
  `addition_theorem_check_d(n, u, v, d=...)`) or is optional (`funk_hecke(f, n, d=3)`).
- The cutoff degree of an expansion or a table (`N` of `legendre_series`, `L` of
  `laplace_series` and `sh_expand`, `nmax` of `dirichlet_ball` and `heat_sphere`,
  `n_max` of `expression_table`) comes after the function being expanded and may also
  be passed by keyword.

## Core

| Module | Contents |
| --- | --- |
| [`legendre_polynomials`](legendre_polynomials.md) | `legendre` |
| [`associated_legendre_functions`](associated_legendre_functions.md) | `associated_legendre` (Ferrers and Hobson functions, derivatives) |
| [`spherical_harmonics`](spherical_harmonics.md) | `spherical_harmonic`, `real_spherical_harmonic`, `surface_gradient` |
| [`all_degrees`](all_degrees.md) | `legendre_all`, `associated_legendre_all`, `spherical_harmonic_all`, `synthesize`, `lm_index` |
| [`conventions`](conventions.md) | `Norm`, normalization factors, `convert_coefficients` |
| [`symbols`](symbols.md) | the symbols `x`, `th` (`theta`) and `phi` |
| [`warnings`](warnings.md) | `PrecisionWarning` |
| [`cache`](cache.md) | `clear_cache` and the opt-in disk cache |

## Other families

| Module | Contents |
| --- | --- |
| [`gegenbauer_polynomials`](gegenbauer_polynomials.md) | Gegenbauer (ultraspherical) polynomials |
| [`jacobi_polynomials`](jacobi_polynomials.md) | Jacobi polynomials |
| [`legendre_second_kind`](legendre_second_kind.md) | Legendre functions of the second kind $Q_n$, $Q_n^m$ |
| [`zernike_polynomials`](zernike_polynomials.md) | Zernike polynomials, fits and index conversions |
| [`harmonic_polynomials`](harmonic_polynomials.md) | solid harmonics, harmonic bases, Fischer decomposition, Kelvin transform |
| [`vector_harmonics`](vector_harmonics.md) | vector spherical harmonics |
| [`spin_harmonics`](spin_harmonics.md) | spin-weighted spherical harmonics |
| [`hyperspherical`](hyperspherical.md) | hyperspherical harmonics in any dimension |

## Analysis on the sphere

| Module | Contents |
| --- | --- |
| [`quadrature`](quadrature.md) | Gauss-Legendre, sphere quadrature rules, Gram matrices |
| [`expansion`](expansion.md) | `SHCoeffs`, `sh_expand`, power spectra |
| [`series`](series.md) | Legendre and Laplace series of functions |
| [`zonal`](zonal.md) | zonal harmonics, Unsöld's theorem, Funk-Hecke, Poisson and heat kernels |

## Coupling, rotations and applications

| Module | Contents |
| --- | --- |
| [`coupling`](coupling.md) | Wigner 3j and 6j symbols, Clebsch-Gordan and Gaunt coefficients, products |
| [`rotations`](rotations.md) | Wigner $d$ and $D$ matrices, rotation of expansions |
| [`applications`](applications.md) | angular momentum, boundary value problems, multipoles, hydrogen orbitals |
| [`objects`](objects.md) | `LegendreP`, `AssociatedLegendreP`, `SphericalHarmonic` |

## Output and verification

| Module | Contents |
| --- | --- |
| [`export`](export.md) | LaTeX, MathML, `to_function`, `codegen` |
| [`tables`](tables.md) | tables of expressions and values |
| [`plotting`](plotting.md) | Matplotlib and Plotly figures, animations |
| [`widgets`](widgets.md) | the Jupyter explorer |
| [`checks`](checks.md) | `selfcheck`, `check_identity` |
| [`accuracy`](accuracy.md) | `accuracy_table` and error metrics |

The command line application has its own [generated reference](../cli/reference.md).
