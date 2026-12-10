"""Orthogonal polynomials on the unit sphere.

Legendre polynomials, associated Legendre functions and spherical harmonics, both as
exact symbolic expressions (sympy) and as fast, accurate numeric values (numpy), plus
related families (Gegenbauer, Jacobi, Zernike, Legendre functions of the second kind,
vector, spin-weighted and hyperspherical harmonics), coupling coefficients, rotations,
quadrature, expansions, export, tables, plots and self-checks.

The public names are imported lazily (PEP 562), so ``import polyharmonics`` and the
command line start quickly; sympy, numpy and the optional dependencies are only loaded
when a function is first used. The main functions are available here; every submodule
(``polyharmonics.quadrature``, ``polyharmonics.rotations``, ...) is also an attribute and
holds further helpers.
"""

from __future__ import annotations

from importlib import import_module
from importlib import metadata as importlib_metadata
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from . import accuracy as accuracy
    from . import (
        all_degrees,
        conventions,
        symbols,
    )
    from . import applications as applications
    from . import associated_legendre_functions as associated_legendre_functions
    from . import cache as cache
    from . import checks as checks
    from . import coupling as coupling
    from . import expansion as expansion
    from . import export as export
    from . import gegenbauer_polynomials as gegenbauer_polynomials
    from . import harmonic_polynomials as harmonic_polynomials
    from . import hyperspherical as hyperspherical
    from . import jacobi_polynomials as jacobi_polynomials
    from . import legendre_polynomials as legendre_polynomials
    from . import legendre_second_kind as legendre_second_kind
    from . import objects as objects
    from . import plotting as plotting
    from . import quadrature as quadrature
    from . import rotations as rotations
    from . import series as series
    from . import spherical_harmonics as spherical_harmonics
    from . import spin_harmonics as spin_harmonics
    from . import tables as tables
    from . import vector_harmonics as vector_harmonics
    from . import warnings as warnings
    from . import widgets as widgets
    from . import zernike_polynomials as zernike_polynomials
    from . import zonal as zonal
    from .accuracy import accuracy_table
    from .all_degrees import (
        Layout,
        associated_legendre_all,
        legendre_all,
        lm_from_index,
        lm_index,
        spherical_harmonic_all,
        synthesize,
    )
    from .applications import (
        angular_momentum,
        angular_momentum_matrix,
        dirichlet_ball,
        heat_sphere,
        hydrogen_energy,
        hydrogen_orbital,
        hydrogen_radial,
        inverse_distance_expansion,
        ladder_coefficient,
        laplace_beltrami,
        multipole_moments,
        multipole_potential,
        orbital_label,
        plane_wave_expansion,
        poisson_integral,
    )
    from .associated_legendre_functions import associated_legendre
    from .cache import (
        CacheInfo,
        cache_info,
        clear_cache,
        disable_disk_cache,
        enable_disk_cache,
    )
    from .checks import (
        check_identity,
        list_identities,
        selfcheck,
    )
    from .conventions import (
        Norm,
        convert_coefficients,
    )
    from .coupling import (
        clebsch_gordan,
        gaunt,
        legendre_product,
        linearize_legendre,
        product_expansion,
        spherical_harmonic_product,
        wigner_3j,
        wigner_6j,
    )
    from .expansion import (
        SHCoeffs,
        cross_spectrum,
        power_spectrum,
        sh_expand,
        sh_expand_symbolic,
        sh_synthesize,
    )
    from .export import (
        codegen,
        to_function,
        to_latex,
        to_mathml,
    )
    from .gegenbauer_polynomials import (
        gegenbauer,
        gegenbauer_norm_squared,
        gegenbauer_roots,
        gegenbauer_weight,
    )
    from .harmonic_polynomials import (
        dim_harmonic,
        fischer_decomposition,
        harmonic_polynomial_basis,
        is_harmonic,
        kelvin_transform,
        project_onto_harmonics,
        solid_harmonic,
    )
    from .hyperspherical import (
        addition_theorem_check_d,
        dimension_of_harmonics,
        funk_hecke_d,
        harmonic_indices,
        hyperspherical_harmonic,
        zonal_harmonic_d,
    )
    from .jacobi_polynomials import (
        associated_legendre_jacobi,
        jacobi,
        jacobi_norm_squared,
        jacobi_roots,
        jacobi_weight,
        legendre_rodrigues,
    )
    from .legendre_polynomials import legendre
    from .legendre_second_kind import (
        associated_legendre_q,
        legendre_q,
    )
    from .objects import (
        AssociatedLegendreP,
        LegendreP,
        SphericalHarmonic,
    )
    from .plotting import (
        animate,
        plot_legendre,
        plot_map,
        plot_pyramid,
        plot_spherical_harmonic,
    )
    from .quadrature import (
        SphereQuadrature,
        check_orthogonality,
        gauss_legendre,
        gram_matrix,
        inner_product,
        sphere_grid,
        sphere_quadrature,
    )
    from .rotations import (
        rotate_coefficients,
        rotation_matrix,
        wigner_D,
        wigner_D_matrix,
        wigner_small_d,
        wigner_small_d_matrix,
    )
    from .series import (
        LaplaceSeries,
        LegendreSeries,
        associated_legendre_series,
        laplace_series,
        legendre_series,
    )
    from .spherical_harmonics import (
        real_spherical_harmonic,
        spherical_harmonic,
        surface_gradient,
    )
    from .spin_harmonics import (
        eth,
        eth_bar,
        spin_weighted_harmonic,
        spin_weighted_spherical_harmonic,
    )
    from .symbols import (
        X,
        Y,
        Z,
        phi,
        rho,
        th,
        theta,
        x,
    )
    from .tables import (
        expression_table,
        value_table,
        write_table,
    )
    from .vector_harmonics import (
        surface_curl,
        surface_divergence,
        vector_harmonic_squared_norm,
        vector_spherical_harmonic,
    )
    from .warnings import PrecisionWarning
    from .zernike_polynomials import (
        nm_to_noll,
        nm_to_osa,
        noll_to_nm,
        osa_to_nm,
        zernike,
        zernike_basis,
        zernike_fit,
        zernike_indices,
        zernike_radial,
        zernike_series,
    )
    from .zonal import (
        addition_theorem_check,
        apply_funk_hecke,
        funk_hecke,
        heat_kernel,
        poisson_kernel,
        reproducing_kernel,
        unsold,
        zonal_harmonic,
    )

# public name -> (module, attribute); attribute None means the module itself
_LAZY: dict[str, tuple[str, str | None]] = {
    # Core functions
    "legendre": (".legendre_polynomials", "legendre"),
    "associated_legendre": (".associated_legendre_functions", "associated_legendre"),
    "spherical_harmonic": (".spherical_harmonics", "spherical_harmonic"),
    "real_spherical_harmonic": (".spherical_harmonics", "real_spherical_harmonic"),
    "surface_gradient": (".spherical_harmonics", "surface_gradient"),
    "legendre_all": (".all_degrees", "legendre_all"),
    "associated_legendre_all": (".all_degrees", "associated_legendre_all"),
    "spherical_harmonic_all": (".all_degrees", "spherical_harmonic_all"),
    "synthesize": (".all_degrees", "synthesize"),
    "lm_index": (".all_degrees", "lm_index"),
    "lm_from_index": (".all_degrees", "lm_from_index"),
    "Layout": (".all_degrees", "Layout"),
    "convert_coefficients": (".conventions", "convert_coefficients"),
    "Norm": (".conventions", "Norm"),
    "x": (".symbols", "x"),
    "th": (".symbols", "th"),
    "theta": (".symbols", "theta"),
    "phi": (".symbols", "phi"),
    "X": (".symbols", "X"),
    "Y": (".symbols", "Y"),
    "Z": (".symbols", "Z"),
    "rho": (".symbols", "rho"),
    "PrecisionWarning": (".warnings", "PrecisionWarning"),
    "clear_cache": (".cache", "clear_cache"),
    "enable_disk_cache": (".cache", "enable_disk_cache"),
    "disable_disk_cache": (".cache", "disable_disk_cache"),
    "cache_info": (".cache", "cache_info"),
    "CacheInfo": (".cache", "CacheInfo"),
    # Object-oriented API
    "LegendreP": (".objects", "LegendreP"),
    "AssociatedLegendreP": (".objects", "AssociatedLegendreP"),
    "SphericalHarmonic": (".objects", "SphericalHarmonic"),
    # Other families
    "gegenbauer": (".gegenbauer_polynomials", "gegenbauer"),
    "gegenbauer_weight": (".gegenbauer_polynomials", "gegenbauer_weight"),
    "gegenbauer_norm_squared": (".gegenbauer_polynomials", "gegenbauer_norm_squared"),
    "gegenbauer_roots": (".gegenbauer_polynomials", "gegenbauer_roots"),
    "jacobi": (".jacobi_polynomials", "jacobi"),
    "jacobi_weight": (".jacobi_polynomials", "jacobi_weight"),
    "jacobi_norm_squared": (".jacobi_polynomials", "jacobi_norm_squared"),
    "jacobi_roots": (".jacobi_polynomials", "jacobi_roots"),
    "legendre_rodrigues": (".jacobi_polynomials", "legendre_rodrigues"),
    "associated_legendre_jacobi": (".jacobi_polynomials", "associated_legendre_jacobi"),
    "legendre_q": (".legendre_second_kind", "legendre_q"),
    "associated_legendre_q": (".legendre_second_kind", "associated_legendre_q"),
    "zernike": (".zernike_polynomials", "zernike"),
    "zernike_radial": (".zernike_polynomials", "zernike_radial"),
    "zernike_basis": (".zernike_polynomials", "zernike_basis"),
    "zernike_series": (".zernike_polynomials", "zernike_series"),
    "zernike_fit": (".zernike_polynomials", "zernike_fit"),
    "zernike_indices": (".zernike_polynomials", "zernike_indices"),
    "noll_to_nm": (".zernike_polynomials", "noll_to_nm"),
    "nm_to_noll": (".zernike_polynomials", "nm_to_noll"),
    "osa_to_nm": (".zernike_polynomials", "osa_to_nm"),
    "nm_to_osa": (".zernike_polynomials", "nm_to_osa"),
    "vector_spherical_harmonic": (".vector_harmonics", "vector_spherical_harmonic"),
    "vector_harmonic_squared_norm": (".vector_harmonics", "vector_harmonic_squared_norm"),
    "surface_divergence": (".vector_harmonics", "surface_divergence"),
    "surface_curl": (".vector_harmonics", "surface_curl"),
    "spin_weighted_harmonic": (".spin_harmonics", "spin_weighted_harmonic"),
    "spin_weighted_spherical_harmonic": (
        ".spin_harmonics",
        "spin_weighted_spherical_harmonic",
    ),
    "eth": (".spin_harmonics", "eth"),
    "eth_bar": (".spin_harmonics", "eth_bar"),
    "hyperspherical_harmonic": (".hyperspherical", "hyperspherical_harmonic"),
    "harmonic_indices": (".hyperspherical", "harmonic_indices"),
    "dimension_of_harmonics": (".hyperspherical", "dimension_of_harmonics"),
    "zonal_harmonic_d": (".hyperspherical", "zonal_harmonic_d"),
    "addition_theorem_check_d": (".hyperspherical", "addition_theorem_check_d"),
    "funk_hecke_d": (".hyperspherical", "funk_hecke_d"),
    "solid_harmonic": (".harmonic_polynomials", "solid_harmonic"),
    "harmonic_polynomial_basis": (".harmonic_polynomials", "harmonic_polynomial_basis"),
    "fischer_decomposition": (".harmonic_polynomials", "fischer_decomposition"),
    "project_onto_harmonics": (".harmonic_polynomials", "project_onto_harmonics"),
    "kelvin_transform": (".harmonic_polynomials", "kelvin_transform"),
    "is_harmonic": (".harmonic_polynomials", "is_harmonic"),
    "dim_harmonic": (".harmonic_polynomials", "dim_harmonic"),
    # Analysis on the sphere
    "gauss_legendre": (".quadrature", "gauss_legendre"),
    "sphere_grid": (".quadrature", "sphere_grid"),
    "sphere_quadrature": (".quadrature", "sphere_quadrature"),
    "SphereQuadrature": (".quadrature", "SphereQuadrature"),
    "inner_product": (".quadrature", "inner_product"),
    "gram_matrix": (".quadrature", "gram_matrix"),
    "check_orthogonality": (".quadrature", "check_orthogonality"),
    "SHCoeffs": (".expansion", "SHCoeffs"),
    "sh_expand": (".expansion", "sh_expand"),
    "sh_synthesize": (".expansion", "sh_synthesize"),
    "sh_expand_symbolic": (".expansion", "sh_expand_symbolic"),
    "power_spectrum": (".expansion", "power_spectrum"),
    "cross_spectrum": (".expansion", "cross_spectrum"),
    "legendre_series": (".series", "legendre_series"),
    "associated_legendre_series": (".series", "associated_legendre_series"),
    "laplace_series": (".series", "laplace_series"),
    "LegendreSeries": (".series", "LegendreSeries"),
    "LaplaceSeries": (".series", "LaplaceSeries"),
    "zonal_harmonic": (".zonal", "zonal_harmonic"),
    "reproducing_kernel": (".zonal", "reproducing_kernel"),
    "addition_theorem_check": (".zonal", "addition_theorem_check"),
    "unsold": (".zonal", "unsold"),
    "funk_hecke": (".zonal", "funk_hecke"),
    "apply_funk_hecke": (".zonal", "apply_funk_hecke"),
    "poisson_kernel": (".zonal", "poisson_kernel"),
    "heat_kernel": (".zonal", "heat_kernel"),
    # Coupling and rotations
    "wigner_3j": (".coupling", "wigner_3j"),
    "wigner_6j": (".coupling", "wigner_6j"),
    "clebsch_gordan": (".coupling", "clebsch_gordan"),
    "gaunt": (".coupling", "gaunt"),
    "product_expansion": (".coupling", "product_expansion"),
    "spherical_harmonic_product": (".coupling", "spherical_harmonic_product"),
    "linearize_legendre": (".coupling", "linearize_legendre"),
    "legendre_product": (".coupling", "legendre_product"),
    "rotation_matrix": (".rotations", "rotation_matrix"),
    "wigner_small_d": (".rotations", "wigner_small_d"),
    "wigner_small_d_matrix": (".rotations", "wigner_small_d_matrix"),
    "wigner_D": (".rotations", "wigner_D"),
    "wigner_D_matrix": (".rotations", "wigner_D_matrix"),
    "rotate_coefficients": (".rotations", "rotate_coefficients"),
    # Applications
    "angular_momentum": (".applications", "angular_momentum"),
    "laplace_beltrami": (".applications", "laplace_beltrami"),
    "ladder_coefficient": (".applications", "ladder_coefficient"),
    "angular_momentum_matrix": (".applications", "angular_momentum_matrix"),
    "dirichlet_ball": (".applications", "dirichlet_ball"),
    "poisson_integral": (".applications", "poisson_integral"),
    "heat_sphere": (".applications", "heat_sphere"),
    "multipole_moments": (".applications", "multipole_moments"),
    "multipole_potential": (".applications", "multipole_potential"),
    "inverse_distance_expansion": (".applications", "inverse_distance_expansion"),
    "plane_wave_expansion": (".applications", "plane_wave_expansion"),
    "hydrogen_radial": (".applications", "hydrogen_radial"),
    "hydrogen_orbital": (".applications", "hydrogen_orbital"),
    "hydrogen_energy": (".applications", "hydrogen_energy"),
    "orbital_label": (".applications", "orbital_label"),
    # Export and tables
    "to_latex": (".export", "to_latex"),
    "to_mathml": (".export", "to_mathml"),
    "to_function": (".export", "to_function"),
    "codegen": (".export", "codegen"),
    "expression_table": (".tables", "expression_table"),
    "value_table": (".tables", "value_table"),
    "write_table": (".tables", "write_table"),
    # Plots (need the plot extra when called)
    "plot_legendre": (".plotting", "plot_legendre"),
    "plot_spherical_harmonic": (".plotting", "plot_spherical_harmonic"),
    "plot_map": (".plotting", "plot_map"),
    "plot_pyramid": (".plotting", "plot_pyramid"),
    "animate": (".plotting", "animate"),
    # Verification
    "accuracy_table": (".accuracy", "accuracy_table"),
    "selfcheck": (".checks", "selfcheck"),
    "check_identity": (".checks", "check_identity"),
    "list_identities": (".checks", "list_identities"),
    # Submodules
    "legendre_polynomials": (".legendre_polynomials", None),
    "associated_legendre_functions": (".associated_legendre_functions", None),
    "spherical_harmonics": (".spherical_harmonics", None),
    "warnings": (".warnings", None),
    "all_degrees": (".all_degrees", None),
    "conventions": (".conventions", None),
    "symbols": (".symbols", None),
    "accuracy": (".accuracy", None),
    "applications": (".applications", None),
    "cache": (".cache", None),
    "checks": (".checks", None),
    "coupling": (".coupling", None),
    "expansion": (".expansion", None),
    "export": (".export", None),
    "gegenbauer_polynomials": (".gegenbauer_polynomials", None),
    "harmonic_polynomials": (".harmonic_polynomials", None),
    "hyperspherical": (".hyperspherical", None),
    "jacobi_polynomials": (".jacobi_polynomials", None),
    "legendre_second_kind": (".legendre_second_kind", None),
    "objects": (".objects", None),
    "plotting": (".plotting", None),
    "quadrature": (".quadrature", None),
    "rotations": (".rotations", None),
    "series": (".series", None),
    "spin_harmonics": (".spin_harmonics", None),
    "tables": (".tables", None),
    "vector_harmonics": (".vector_harmonics", None),
    "widgets": (".widgets", None),
    "zernike_polynomials": (".zernike_polynomials", None),
    "zonal": (".zonal", None),
}


def __getattr__(name: str) -> Any:
    try:
        module_name, attribute = _LAZY[name]
    except KeyError:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}") from None
    module = import_module(module_name, __name__)
    value = module if attribute is None else getattr(module, attribute)
    globals()[name] = value  # cache: later lookups do not go through __getattr__
    return value


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(_LAZY))


def get_version() -> str:
    try:
        return importlib_metadata.version(__name__)
    except importlib_metadata.PackageNotFoundError:  # pragma: no cover
        return "unknown"


__version__: str = get_version()

__all__ = [
    # Core functions
    "legendre",
    "associated_legendre",
    "spherical_harmonic",
    "real_spherical_harmonic",
    "surface_gradient",
    "legendre_all",
    "associated_legendre_all",
    "spherical_harmonic_all",
    "synthesize",
    "lm_index",
    "lm_from_index",
    "Layout",
    "convert_coefficients",
    "Norm",
    "x",
    "th",
    "theta",
    "phi",
    "X",
    "Y",
    "Z",
    "rho",
    "PrecisionWarning",
    "clear_cache",
    "enable_disk_cache",
    "disable_disk_cache",
    "cache_info",
    "CacheInfo",
    # Object-oriented API
    "LegendreP",
    "AssociatedLegendreP",
    "SphericalHarmonic",
    # Other families
    "gegenbauer",
    "gegenbauer_weight",
    "gegenbauer_norm_squared",
    "gegenbauer_roots",
    "jacobi",
    "jacobi_weight",
    "jacobi_norm_squared",
    "jacobi_roots",
    "legendre_rodrigues",
    "associated_legendre_jacobi",
    "legendre_q",
    "associated_legendre_q",
    "zernike",
    "zernike_radial",
    "zernike_basis",
    "zernike_series",
    "zernike_fit",
    "zernike_indices",
    "noll_to_nm",
    "nm_to_noll",
    "osa_to_nm",
    "nm_to_osa",
    "vector_spherical_harmonic",
    "vector_harmonic_squared_norm",
    "surface_divergence",
    "surface_curl",
    "spin_weighted_harmonic",
    "spin_weighted_spherical_harmonic",
    "eth",
    "eth_bar",
    "hyperspherical_harmonic",
    "harmonic_indices",
    "dimension_of_harmonics",
    "zonal_harmonic_d",
    "addition_theorem_check_d",
    "funk_hecke_d",
    "solid_harmonic",
    "harmonic_polynomial_basis",
    "fischer_decomposition",
    "project_onto_harmonics",
    "kelvin_transform",
    "is_harmonic",
    "dim_harmonic",
    # Analysis on the sphere
    "gauss_legendre",
    "sphere_grid",
    "sphere_quadrature",
    "SphereQuadrature",
    "inner_product",
    "gram_matrix",
    "check_orthogonality",
    "SHCoeffs",
    "sh_expand",
    "sh_synthesize",
    "sh_expand_symbolic",
    "power_spectrum",
    "cross_spectrum",
    "legendre_series",
    "associated_legendre_series",
    "laplace_series",
    "LegendreSeries",
    "LaplaceSeries",
    "zonal_harmonic",
    "reproducing_kernel",
    "addition_theorem_check",
    "unsold",
    "funk_hecke",
    "apply_funk_hecke",
    "poisson_kernel",
    "heat_kernel",
    # Coupling and rotations
    "wigner_3j",
    "wigner_6j",
    "clebsch_gordan",
    "gaunt",
    "product_expansion",
    "spherical_harmonic_product",
    "linearize_legendre",
    "legendre_product",
    "rotation_matrix",
    "wigner_small_d",
    "wigner_small_d_matrix",
    "wigner_D",
    "wigner_D_matrix",
    "rotate_coefficients",
    # Applications
    "angular_momentum",
    "laplace_beltrami",
    "ladder_coefficient",
    "angular_momentum_matrix",
    "dirichlet_ball",
    "poisson_integral",
    "heat_sphere",
    "multipole_moments",
    "multipole_potential",
    "inverse_distance_expansion",
    "plane_wave_expansion",
    "hydrogen_radial",
    "hydrogen_orbital",
    "hydrogen_energy",
    "orbital_label",
    # Export and tables
    "to_latex",
    "to_mathml",
    "to_function",
    "codegen",
    "expression_table",
    "value_table",
    "write_table",
    # Plots (need the plot extra when called)
    "plot_legendre",
    "plot_spherical_harmonic",
    "plot_map",
    "plot_pyramid",
    "animate",
    # Verification
    "accuracy_table",
    "selfcheck",
    "check_identity",
    "list_identities",
    # Submodules
    "all_degrees",
    "conventions",
    "symbols",
    "__version__",
]
