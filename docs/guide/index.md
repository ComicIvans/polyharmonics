# User guide

Each page covers one area of the library with runnable examples (they are checked as
doctests). The [API reference](../reference/index.md) lists every option.

| Area | Page | Main functions |
| --- | --- | --- |
| Legendre functions and harmonics | [Core functions](core.md) | `legendre`, `associated_legendre`, `spherical_harmonic`, `real_spherical_harmonic`, `convert_coefficients` |
| Many functions at once | [All degrees and derivatives](all-degrees.md) | `legendre_all`, `associated_legendre_all`, `spherical_harmonic_all`, `synthesize`, `surface_gradient` |
| Precision | [Precision, backends and branch cuts](precision.md) | `backend="mpmath"`, `backend="sympy"`, `verify=`, `branch_cut=3` |
| Integration | [Quadrature](quadrature.md) | `gauss_legendre`, `sphere_quadrature`, `gram_matrix`, `check_orthogonality` |
| Expansions | [Expansions and series](expansions.md) | `SHCoeffs`, `sh_expand`, `power_spectrum`, `legendre_series`, `laplace_series` |
| Zonal kernels | [Zonal harmonics and Funk-Hecke](zonal.md) | `zonal_harmonic`, `unsold`, `funk_hecke`, `poisson_kernel`, `heat_kernel` |
| Angular momentum algebra | [Coupling and rotations](coupling-rotations.md) | `wigner_3j`, `gaunt`, `product_expansion`, `wigner_D_matrix`, `rotate_coefficients` |
| Polynomials in x, y, z | [Harmonic polynomials](harmonic-polynomials.md) | `solid_harmonic`, `fischer_decomposition`, `kelvin_transform` |
| Generalized harmonics | [Vector, spin and hyperspherical harmonics](vector-spin-hyperspherical.md) | `vector_spherical_harmonic`, `spin_weighted_harmonic`, `hyperspherical_harmonic` |
| The unit disk | [Zernike polynomials](zernike.md) | `zernike`, `zernike_fit`, `noll_to_nm` |
| Related polynomials | [Gegenbauer, Jacobi and Legendre Q](other-families.md) | `gegenbauer`, `jacobi`, `legendre_q`, `associated_legendre_q` |
| Output | [Export, code generation and tables](export-tables.md) | `to_latex`, `codegen`, `to_function`, `expression_table` |
| Pictures | [Plotting and widgets](plotting.md) | `plot_spherical_harmonic`, `plot_pyramid`, `animate`, `explore` |
| Trust | [Verification](verification.md) | `selfcheck`, `check_identity`, `accuracy_table` |
| Physics | [Applications](applications.md) | `angular_momentum`, `dirichlet_ball`, `multipole_moments`, `hydrogen_orbital` |
| Notebooks | [Object-oriented API](objects.md) | `LegendreP`, `AssociatedLegendreP`, `SphericalHarmonic` |
| Speed | [Disk cache](cache.md) | `enable_disk_cache`, `clear_cache`, `cache_info` |

Every main function is importable from the package itself (`from polyharmonics import
gaunt`), and each module (`polyharmonics.coupling`, `polyharmonics.quadrature`, ...) holds
further helpers. The package imports its submodules lazily, so `import polyharmonics`
is fast.
