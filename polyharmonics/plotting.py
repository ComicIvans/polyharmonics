"""Plots of Legendre functions and spherical harmonics (matplotlib or plotly).

Every value drawn here comes from :func:`~polyharmonics.legendre`,
:func:`~polyharmonics.associated_legendre` and :func:`~polyharmonics.spherical_harmonic`
(numpy backend), so the plots follow the library conventions: no Condon-Shortley phase
unless ``csphase=True``, orthonormal harmonics by default and real harmonics
``S_n^m = sqrt(2) Re Y_n^m`` (m > 0), ``Y_n^0``, ``sqrt(2) Im Y_n^{|m|}`` (m < 0).

The plotting libraries are optional and imported only when a function needs them:
matplotlib for the default backend (``pip install "polyharmonics[plot]"``) and plotly
for ``backend="plotly"`` (``pip install "polyharmonics[plotly]"``). No function here
calls ``plt.show()``: they return the figure (or the animation) so that it can be shown,
saved or embedded by the caller.

Rendering modes of a spherical harmonic:

* ``part``: what is drawn of the complex ``Y_n^m``: ``"real"`` (Re Y), ``"imag"``
  (Im Y), ``"abs"`` (\\|Y\\|), ``"abs2"`` (\\|Y\\|^2) or ``"phase"`` (arg Y, with a cyclic
  colormap, darker where \\|Y\\| is small and grey where it vanishes). With
  ``real=True`` the function is the real harmonic ``S_n^m`` instead, and ``"real"`` is
  ``S_n^m`` itself. Note that "the real part of Y" and "the real harmonic" are different
  functions (they differ by sqrt(2), and for m < 0 ``S_n^m`` is an imaginary part).
* ``geometry``: ``"radius"`` (the classic lobes: the distance to the origin is the
  absolute value of the drawn quantity, \\|Y\\| for the phase), ``"sphere"`` (the unit
  sphere colored by the quantity, which avoids lobes cutting each other) or ``"map"``
  (a 2D map of the sphere, see ``projection``).
* ``projection`` (maps only): ``"mollweide"`` or ``"hammer"`` (equal-area, longitude
  ``phi`` in [-pi, pi] and latitude ``pi/2 - theta``) or ``"equirectangular"`` (plain
  longitude-latitude axes in degrees). The default is ``"mollweide"`` with matplotlib
  and ``"equirectangular"``, the only one it draws, with plotly.

The plotly backend colors the phase by ``arg Y`` alone: its surfaces and heatmaps
take one value per point, so the brightness does not follow \\|Y\\| as it does with
matplotlib (with ``geometry="radius"`` the radius still shows \\|Y\\|).
"""

from __future__ import annotations

import importlib
import math
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path
from types import ModuleType
from typing import TYPE_CHECKING, Any, Literal, SupportsIndex, cast, overload

import numpy as np

from ._validation import as_bool, as_degree, as_int
from .conventions import Norm, check_csphase, check_normalization, check_real

if TYPE_CHECKING:
    from matplotlib.animation import FuncAnimation
    from matplotlib.axes import Axes
    from matplotlib.colors import Colormap, Normalize
    from matplotlib.figure import Figure

__all__ = [
    "Part",
    "Geometry",
    "Projection",
    "PlotBackend",
    "AnimationKind",
    "plot_legendre",
    "plot_spherical_harmonic",
    "plot_map",
    "plot_pyramid",
    "max_pyramid_resolution",
    "animate",
]

#: What is drawn of a spherical harmonic.
Part = Literal["real", "imag", "abs", "abs2", "phase"]
#: How the sphere is drawn.
Geometry = Literal["radius", "sphere", "map"]
#: Map projections of ``geometry="map"``.
Projection = Literal["mollweide", "hammer", "equirectangular"]
#: Plotting library.
PlotBackend = Literal["matplotlib", "plotly"]
#: Animations made by :func:`animate`.
AnimationKind = Literal["rotation", "phase"]

PARTS: tuple[Part, ...] = ("real", "imag", "abs", "abs2", "phase")
GEOMETRIES: tuple[Geometry, ...] = ("radius", "sphere", "map")
PROJECTIONS: tuple[Projection, ...] = ("mollweide", "hammer", "equirectangular")
BACKENDS: tuple[PlotBackend, ...] = ("matplotlib", "plotly")
ANIMATION_KINDS: tuple[AnimationKind, ...] = ("rotation", "phase")

#: Largest degree accepted by :func:`plot_pyramid` ((L + 1)^2 subplots).
MAX_PYRAMID_DEGREE = 12
_MIN_RESOLUTION = 4
#: Samples of theta shared by the rows of a pyramid (see max_pyramid_resolution).
_PYRAMID_SAMPLES = 240
_MAX_RESOLUTION = 2000
#: The phase is undefined (drawn grey) where \|Y\| <= _PHASE_TOL * max \|Y\|.
_PHASE_TOL = 1e-8

_DEFAULT_CMAPS = {"diverging": "coolwarm", "sequential": "viridis", "cyclic": "twilight"}
_DEFAULT_SCALES = {"diverging": "RdBu_r", "sequential": "Viridis", "cyclic": "Twilight"}


# Optional dependencies.


def _require(module: str, extra: str) -> ModuleType:
    """Import an optional plotting dependency or explain how to install it."""
    try:
        return importlib.import_module(module)
    except ImportError as exc:
        package = module.partition(".")[0]
        raise ImportError(
            f"{package} is required for this plot. Install it with: "
            f'pip install "polyharmonics[{extra}]"'
        ) from exc


def _pyplot() -> Any:
    return _require("matplotlib.pyplot", "plot")


def _mpl_colors() -> Any:
    return _require("matplotlib.colors", "plot")


def _plotly_go() -> Any:
    return _require("plotly.graph_objects", "plotly")


# Validation.


def _choice(value: object, name: str, choices: tuple[str, ...]) -> Any:
    if not isinstance(value, str) or value not in choices:
        raise ValueError(
            f"{name} must be one of {', '.join(map(repr, choices))}, got {value!r}"
        )
    return value


def _degree_order(n: object, m: object) -> tuple[int, int]:
    n_ = as_degree(n)
    m_ = as_int(m, "m")
    if abs(m_) > n_:
        raise ValueError(f"the order must satisfy |m| <= n, got n={n_}, m={m_}")
    return n_, m_


def _resolution(resolution: object) -> int:
    res = as_int(resolution, "resolution")
    if not _MIN_RESOLUTION <= res <= _MAX_RESOLUTION:
        raise ValueError(
            f"resolution must be between {_MIN_RESOLUTION} and {_MAX_RESOLUTION}, got {res}"
        )
    return res


def _check_part(part: object, real: bool) -> Part:
    part_ = cast(Part, _choice(part, "part", PARTS))
    if real and part_ == "imag":
        raise ValueError(
            "a real spherical harmonic has no imaginary part: use part='real' with "
            "real=True, or real=False to draw Im Y"
        )
    return part_


def _projection(projection: object, backend: PlotBackend) -> Projection:
    """The map projection; ``None`` is the best one the backend can draw."""
    if projection is None:
        return "equirectangular" if backend == "plotly" else "mollweide"
    return cast(Projection, _choice(projection, "projection", PROJECTIONS))


# Sampling: the only place where the harmonic is evaluated.


@dataclass(frozen=True)
class _Field:
    """A spherical harmonic sampled on a (theta, phi) grid, ready to be drawn."""

    theta: np.ndarray  # polar angle, 2D
    phi: np.ndarray  # azimuth, 2D, same shape
    values: np.ndarray  # the drawn quantity (NaN where undefined: the phase at zeros)
    modulus: np.ndarray  # |Y| (or |S| for a real harmonic)
    radius: np.ndarray  # distance to the origin for geometry="radius"
    kind: str  # "diverging", "sequential" or "cyclic"
    name: str  # mathtext name, e.g. "Y_{2}^{1}"
    label: str  # mathtext label of the quantity, e.g. "$\mathrm{Re}\,Y_{2}^{1}$"
    html_label: str  # the same label for plotly


def _sphere_grid(resolution: int) -> tuple[np.ndarray, np.ndarray]:
    """``resolution`` samples of theta in [0, pi] and twice as many of phi in [0, 2 pi]."""
    theta = np.linspace(0.0, math.pi, resolution)
    phi = np.linspace(0.0, 2.0 * math.pi, 2 * resolution)
    th, ph = np.meshgrid(theta, phi, indexing="ij")
    return th, ph


def _map_edges(resolution: int) -> tuple[np.ndarray, np.ndarray]:
    """Cell edges of a map: theta in [0, pi] and longitude phi in [-pi, pi]."""
    return (
        np.linspace(0.0, math.pi, resolution + 1),
        np.linspace(-math.pi, math.pi, 2 * resolution + 1),
    )


def _map_grid(resolution: int) -> tuple[np.ndarray, np.ndarray]:
    """Cell centers of a map (theta rows from the north pole, phi columns)."""
    theta_edges, phi_edges = _map_edges(resolution)
    theta = 0.5 * (theta_edges[1:] + theta_edges[:-1])
    phi = 0.5 * (phi_edges[1:] + phi_edges[:-1])
    th, ph = np.meshgrid(theta, phi, indexing="ij")
    return th, ph


def _evaluate(
    n: int,
    m: int,
    theta: np.ndarray,
    phi: np.ndarray,
    *,
    real: bool,
    csphase: bool,
    normalization: Norm,
) -> np.ndarray:
    from .spherical_harmonics import spherical_harmonic

    return np.asarray(
        spherical_harmonic(
            n,
            m,
            th=theta,
            phi=phi,
            real=real,
            csphase=csphase,
            normalization=normalization,
        )
    )


def _names(n: int, m: int, real: bool, part: Part) -> tuple[str, str, str]:
    letter = "S" if real else "Y"
    name = f"{letter}_{{{n}}}^{{{m}}}"
    html = f"{letter}<sub>{n}</sub><sup>{m}</sup>"
    labels = {
        "real": (f"${name}$", html)
        if real
        else (rf"$\mathrm{{Re}}\,{name}$", f"Re {html}"),
        "imag": (rf"$\mathrm{{Im}}\,{name}$", f"Im {html}"),
        "abs": (f"$|{name}|$", f"|{html}|"),
        "abs2": (f"$|{name}|^2$", f"|{html}|<sup>2</sup>"),
        "phase": (rf"$\arg\,{name}$", f"arg {html}"),
    }
    label, html_label = labels[part]
    return name, label, html_label


def _field(
    n: int,
    m: int,
    *,
    real: bool,
    part: Part,
    csphase: bool,
    normalization: Norm,
    theta: np.ndarray,
    phi: np.ndarray,
) -> _Field:
    with np.errstate(over="ignore", invalid="ignore"):
        y = _evaluate(
            n, m, theta, phi, real=real, csphase=csphase, normalization=normalization
        )
        modulus = np.abs(y)
        if part == "real":
            values = np.real(y).astype(float)
        elif part == "imag":
            values = np.imag(y).astype(float)
        elif part == "abs":
            values = modulus
        elif part == "abs2":
            values = modulus**2
        else:
            values = np.angle(y)
        radius = modulus if part == "phase" else np.abs(values)
    if not (np.isfinite(modulus).all() and np.isfinite(radius).all()):
        raise ValueError(
            f"cannot plot {'S' if real else 'Y'}_{n}^{m} with "
            f"normalization={normalization!r}: its values overflow double precision "
            "on part of the sphere; use normalization='orthonormal' (or a lower degree)"
        )
    if part == "phase":
        values[modulus <= _PHASE_TOL * float(modulus.max(initial=0.0))] = np.nan
    kind = {"real": "diverging", "imag": "diverging", "phase": "cyclic"}.get(
        part, "sequential"
    )
    name, label, html_label = _names(n, m, real, part)
    return _Field(theta, phi, values, modulus, radius, kind, name, label, html_label)


def _cartesian(field: _Field, geometry: Geometry) -> tuple[np.ndarray, ...]:
    r = field.radius if geometry == "radius" else np.ones_like(field.theta)
    sin_theta = np.sin(field.theta)
    return (
        r * sin_theta * np.cos(field.phi),
        r * sin_theta * np.sin(field.phi),
        r * np.cos(field.theta),
    )


def _limits(field: _Field) -> tuple[float, float]:
    """Color limits: symmetric for signed quantities, [-pi, pi] for the phase."""
    if field.kind == "cyclic":
        return -math.pi, math.pi
    finite = field.values[np.isfinite(field.values)]
    vmax = float(np.abs(finite).max(initial=0.0)) or 1.0
    return (-vmax, vmax) if field.kind == "diverging" else (0.0, vmax)


# matplotlib drawing.


def _colormap(cmap: str | Colormap | None, field: _Field) -> Colormap:
    plt = _pyplot()
    colormap = plt.get_cmap(cmap if cmap is not None else _DEFAULT_CMAPS[field.kind])
    if field.kind == "cyclic":
        colormap = colormap.with_extremes(bad="lightgrey")
    return cast("Colormap", colormap)


def _norm(field: _Field) -> Normalize:
    vmin, vmax = _limits(field)
    return cast("Normalize", _mpl_colors().Normalize(vmin=vmin, vmax=vmax))


def _rgba(field: _Field, colormap: Colormap, norm: Normalize) -> np.ndarray:
    """Face colors; the phase is darkened where the modulus is small."""
    rgba = np.asarray(colormap(norm(field.values)), dtype=float)
    if field.kind == "cyclic":
        top = float(field.modulus.max(initial=0.0)) or 1.0
        brightness = 0.3 + 0.7 * field.modulus / top
        defined = np.isfinite(field.values)
        rgba[defined, :3] *= brightness[defined, None]
    return rgba


def _axes_projection(geometry: Geometry, projection: Projection) -> str | None:
    if geometry != "map":
        return "3d"
    return None if projection == "equirectangular" else projection


def _check_axes(ax: Axes, geometry: Geometry, projection: Projection) -> None:
    expected = _axes_projection(geometry, projection) or "rectilinear"
    if ax.name != expected:
        raise ValueError(
            f"geometry={geometry!r}"
            + (f" with projection={projection!r}" if geometry == "map" else "")
            + f" needs axes created with projection={expected!r}, got {ax.name!r} axes"
        )


def _surface(ax: Any, field: _Field, geometry: Geometry, rgba: np.ndarray) -> Any:
    x, y, z = _cartesian(field, geometry)
    return ax.plot_surface(
        x,
        y,
        z,
        facecolors=rgba,
        rstride=1,
        cstride=1,
        linewidth=0,
        antialiased=True,
        shade=False,
    )


def _draw_3d(
    ax: Any, field: _Field, geometry: Geometry, colormap: Colormap, norm: Normalize
) -> Any:
    surface = _surface(ax, field, geometry, _rgba(field, colormap, norm))
    top = float(field.radius.max(initial=0.0)) if geometry == "radius" else 1.0
    top = top or 1.0
    ax.set_xlim(-top, top)
    ax.set_ylim(-top, top)
    ax.set_zlim(-top, top)
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlabel("X")
    ax.set_ylabel("Y")
    ax.set_zlabel("Z")
    return surface


def _map_colors(field: _Field, colormap: Colormap, norm: Normalize) -> np.ndarray:
    """What pcolormesh draws: the values, or RGB colors for the phase."""
    if field.kind == "cyclic":
        return _rgba(field, colormap, norm)[..., :3]
    return field.values


def _draw_map(
    ax: Any,
    field: _Field,
    projection: Projection,
    colormap: Colormap,
    norm: Normalize,
    resolution: int,
) -> Any:
    theta_edges, phi_edges = _map_edges(resolution)
    latitude = 0.5 * math.pi - theta_edges
    longitude = phi_edges
    if projection == "equirectangular":
        latitude, longitude = np.degrees(latitude), np.degrees(longitude)
    mesh = ax.pcolormesh(
        longitude,
        latitude,
        _map_colors(field, colormap, norm),
        cmap=colormap,
        norm=norm,
        shading="flat",
    )
    if projection == "equirectangular":
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
        ax.set_xticks(np.arange(-180, 181, 60))
        ax.set_yticks(np.arange(-90, 91, 30))
        ax.set_aspect("equal")
        ax.set_xlabel(r"longitude $\varphi$ (°)")
        ax.set_ylabel(r"latitude $90° - \theta$ (°)")
    ax.grid(True, alpha=0.4)
    return mesh


def _colorbar(fig: Any, ax: Any, field: _Field, colormap: Colormap, norm: Normalize) -> Any:
    plt = _pyplot()
    mappable = plt.cm.ScalarMappable(norm=norm, cmap=colormap)
    is_map = ax.name != "3d"
    bar = fig.colorbar(
        mappable,
        ax=ax,
        shrink=0.6 if is_map else 0.5,
        aspect=20 if is_map else 10,
        pad=0.08 if is_map else 0.1,
        orientation="horizontal" if is_map else "vertical",
    )
    bar.set_label(field.label)
    if field.kind == "cyclic":
        bar.set_ticks([-math.pi, 0.0, math.pi], labels=[r"$-\pi$", "0", r"$\pi$"])
    return bar


def _draw(
    ax: Any,
    field: _Field,
    *,
    geometry: Geometry,
    projection: Projection,
    resolution: int,
    cmap: str | Colormap | None,
) -> tuple[Colormap, Normalize]:
    colormap = _colormap(cmap, field)
    norm = _norm(field)
    if geometry == "map":
        _draw_map(ax, field, projection, colormap, norm, resolution)
    else:
        _draw_3d(ax, field, geometry, colormap, norm)
    return colormap, norm


# plotly drawing.


def _plotly_colorscale(cmap: object, kind: str) -> Any:
    """A plotly colorscale: a plotly name, or a sampled matplotlib colormap."""
    if cmap is None:
        return _DEFAULT_SCALES[kind]
    if isinstance(cmap, str):
        colors = _require("plotly.colors", "plotly")
        try:
            colors.get_colorscale(cmap)
        # plotly raises its own PlotlyError for an unknown name.
        except Exception:  # noqa: BLE001  # nosec B110
            pass
        else:
            return cmap
    try:
        colormap = _pyplot().get_cmap(cmap)
    except (ImportError, ValueError):
        raise ValueError(
            f"unknown colorscale {cmap!r} (use a plotly colorscale name or a matplotlib "
            "colormap)"
        ) from None
    steps = np.linspace(0.0, 1.0, 11)
    return [
        [float(s), "rgb({:.0f},{:.0f},{:.0f})".format(*(255 * np.asarray(colormap(s))[:3]))]
        for s in steps
    ]


def _plotly_trace(
    field: _Field,
    *,
    geometry: Geometry,
    projection: Projection,
    resolution: int,
    cmap: object,
    showscale: bool,
) -> Any:
    go = _plotly_go()
    vmin, vmax = _limits(field)
    colorscale = _plotly_colorscale(cmap, field.kind)
    colorbar = {"title": {"text": field.html_label}}
    if geometry == "map":
        if projection != "equirectangular":
            raise ValueError(
                "the plotly backend draws maps only with projection='equirectangular'"
            )
        theta_edges, phi_edges = _map_edges(resolution)
        latitude = np.degrees(0.5 * math.pi - 0.5 * (theta_edges[1:] + theta_edges[:-1]))
        longitude = np.degrees(0.5 * (phi_edges[1:] + phi_edges[:-1]))
        return go.Heatmap(
            x=longitude,
            y=latitude,
            z=field.values,
            colorscale=colorscale,
            zmin=vmin,
            zmax=vmax,
            showscale=showscale,
            colorbar=colorbar,
        )
    x, y, z = _cartesian(field, geometry)
    return go.Surface(
        x=x,
        y=y,
        z=z,
        surfacecolor=field.values,
        colorscale=colorscale,
        cmin=vmin,
        cmax=vmax,
        showscale=showscale,
        colorbar=colorbar,
    )


def _plotly_axes_layout(geometry: Geometry) -> dict[str, Any]:
    if geometry == "map":
        return {}
    return {"aspectmode": "data"}


# Public API.


def _legendre_items(ns: object) -> list[Any]:
    """The degrees (or ``(n, m)`` tuples) of :func:`plot_legendre`, as a list."""
    if isinstance(ns, np.ndarray):
        # An ndarray has __index__ (for 0-d integer arrays), so test it first.
        if ns.ndim == 0:
            return [ns.item()]
        if ns.ndim == 1:
            return list(ns)
        if ns.ndim == 2 and ns.shape[1] == 2:
            return [tuple(row) for row in ns.tolist()]
        raise ValueError(
            "an array of degrees must be 1-D (degrees) or of shape (k, 2) ((n, m) "
            f"pairs), got shape {ns.shape}"
        )
    if isinstance(ns, tuple) or not isinstance(ns, SupportsIndex):
        if isinstance(ns, (str, bytes)) or not isinstance(ns, Iterable):
            raise TypeError(
                f"ns must be a degree, a sequence of degrees or of (n, m) pairs, got {ns!r}"
            )
        return list(ns)
    return [ns]


def plot_legendre(
    ns: SupportsIndex | Iterable[SupportsIndex] | Iterable[tuple[int, int]],
    /,
    *,
    m: SupportsIndex | None = None,
    polar: bool = False,
    csphase: bool = False,
    normalization: Norm = "unnormalized",
    resolution: int = 500,
    title: str | None = None,
    legend: bool = True,
    ax: Axes | None = None,
    figsize: tuple[float, float] | None = None,
) -> Figure:
    r"""Plot Legendre polynomials or associated Legendre functions as 2D curves.

    Args:
        ns: A degree, a sequence (or 1-D array) of degrees or a sequence of
            ``(n, m)`` pairs (or an array of shape ``(k, 2)``).
        m: Order of the associated Legendre functions ``P_n^m`` drawn for every degree
            in ``ns`` (``None``: the Legendre polynomials ``P_n``). Not allowed with
            pairs.
        polar: Draw the functions of the polar angle ``theta`` in [0, pi] (with
            ``x = cos(theta)``) instead of ``x`` in [-1, 1].
        csphase: Include the Condon-Shortley phase in ``P_n^m``.
        normalization: Normalization of ``P_n^m`` (see :data:`polyharmonics.Norm`).
        resolution: Number of points of every curve.
        title: Title of the axes.
        legend: Draw a legend.
        ax: Axes to draw into (a new figure is created if ``None``).
        figsize: Size of the new figure, in inches.

    Returns:
        The matplotlib figure.

    Raises:
        ImportError: if matplotlib is not installed.
        ValueError: for an invalid option. (``P_n^m = 0`` for ``|m| > n`` is drawn as
            such.)

    Examples:
        >>> import matplotlib
        >>> matplotlib.use("Agg")
        >>> from polyharmonics.plotting import plot_legendre
        >>> fig = plot_legendre([1, 2, 3])
        >>> [line.get_label() for line in fig.axes[0].get_lines()]
        ['$P_{1}(x)$', '$P_{2}(x)$', '$P_{3}(x)$']
        >>> float(fig.axes[0].get_lines()[1].get_ydata()[-1])  # P_2(1)
        1.0
        >>> fig = plot_legendre([(2, 1), (3, -2)], polar=True)
        >>> len(fig.axes[0].get_lines())
        2
        >>> import matplotlib.pyplot as plt
        >>> plt.close("all")
    """
    from .associated_legendre_functions import associated_legendre
    from .legendre_polynomials import legendre

    polar = bool(polar)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    points = as_int(resolution, "resolution")
    if points < 2:
        raise ValueError(f"resolution must be at least 2, got {points}")

    pairs: list[tuple[int, int | None]] = []
    for item in _legendre_items(ns):
        if isinstance(item, tuple):
            if m is not None:
                raise ValueError("give either (n, m) pairs or m=, not both")
            if len(item) != 2:
                raise ValueError(f"expected (n, m) pairs, got {item!r}")
            pairs.append((as_degree(item[0]), as_int(item[1], "m")))
        elif m is None:
            pairs.append((as_degree(item), None))
        else:
            pairs.append((as_degree(item), as_int(m, "m")))
    if not pairs:
        raise ValueError("nothing to plot: give at least one degree")
    legend = as_bool(legend, "legend")

    plt = _pyplot()
    if ax is None:
        fig, ax = plt.subplots(figsize=figsize or (10, 6))
    else:
        fig = ax.figure
    x = np.linspace(0.0, math.pi, points) if polar else np.linspace(-1.0, 1.0, points)
    arg = r"\cos\theta" if polar else "x"
    for n, order in pairs:
        if order is None:
            y = legendre(n, polar=polar, at=x)
            label = f"$P_{{{n}}}({arg})$"
        else:
            y = associated_legendre(
                n, order, polar=polar, at=x, csphase=csphase, normalization=normalization
            )
            label = f"$P_{{{n}}}^{{{order}}}({arg})$"
        ax.plot(x, y, label=label)
    ax.set_xlabel(r"$\theta$" if polar else "$x$")
    if title is not None:
        ax.set_title(title)
    if legend:
        ax.legend()
    return cast("Figure", fig)


@overload
def plot_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    real: bool = ...,
    part: Part = ...,
    geometry: Geometry = ...,
    projection: Projection | None = ...,
    backend: Literal["matplotlib"] = ...,
    resolution: int = ...,
    cmap: str | Colormap | None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    colorbar: bool = ...,
    title: str | None = ...,
    ax: Axes | None = ...,
    figsize: tuple[float, float] | None = ...,
) -> Figure: ...
@overload
def plot_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    real: bool = ...,
    part: Part = ...,
    geometry: Geometry = ...,
    projection: Projection | None = ...,
    backend: Literal["plotly"],
    resolution: int = ...,
    cmap: str | Colormap | None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    colorbar: bool = ...,
    title: str | None = ...,
    ax: None = ...,
    figsize: tuple[float, float] | None = ...,
) -> Any: ...
def plot_spherical_harmonic(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    real: bool = False,
    part: Part = "real",
    geometry: Geometry = "radius",
    projection: Projection | None = None,
    backend: PlotBackend = "matplotlib",
    resolution: int = 100,
    cmap: str | Colormap | None = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    colorbar: bool = True,
    title: str | None = None,
    ax: Axes | None = None,
    figsize: tuple[float, float] | None = None,
) -> Any:
    r"""Plot the spherical harmonic ``Y_n^m`` (or the real harmonic ``S_n^m``).

    Args:
        n: Degree.
        m: Order, ``|m| <= n``.
        real: Draw the real harmonic ``S_n^m`` instead of the complex ``Y_n^m``.
        part: ``"real"``, ``"imag"``, ``"abs"``, ``"abs2"`` or ``"phase"`` (see the
            module documentation). ``"imag"`` is not allowed with ``real=True``.
            With the plotly backend the phase is colored by ``arg Y`` only (plotly
            surfaces and heatmaps take one value per point, so the brightness does
            not follow \|Y\|); use ``geometry="radius"`` to see \|Y\| as well.
        geometry: ``"radius"`` (lobes with radius equal to the absolute value of the
            drawn quantity, \|Y\| for the phase), ``"sphere"`` (unit sphere) or
            ``"map"`` (2D map).
        projection: Map projection when ``geometry="map"``: ``"mollweide"``,
            ``"hammer"`` or ``"equirectangular"``. The plotly backend only supports
            ``"equirectangular"``. Default (``None``): ``"mollweide"`` with
            matplotlib and ``"equirectangular"`` with plotly.
        backend: ``"matplotlib"`` (returns a ``matplotlib.figure.Figure``) or
            ``"plotly"`` (returns a ``plotly.graph_objects.Figure``).
        resolution: Number of samples of ``theta`` (twice as many are used in ``phi``).
        cmap: Colormap (matplotlib name or object; a plotly colorscale name or a
            matplotlib colormap name for plotly). Default: diverging ``coolwarm`` for
            signed quantities, ``viridis`` for moduli and the cyclic ``twilight`` for
            the phase.
        csphase: Include the Condon-Shortley phase.
        normalization: Normalization of the harmonic (see :data:`polyharmonics.Norm`).
        colorbar: Draw a colorbar.
        title: Title (default: the name of the harmonic).
        ax: matplotlib axes to draw into: 3D axes (``projection="3d"``) for the
            ``"radius"`` and ``"sphere"`` geometries and axes with the map projection
            for ``"map"``. A new figure is created if ``None``.
        figsize: Size of the new matplotlib figure, in inches.

    Returns:
        The matplotlib or plotly figure.

    Raises:
        ImportError: if the plotting library of ``backend`` is not installed.
        ValueError: for ``|m| > n``, an invalid option, axes of the wrong kind or
            values that overflow double precision (an unnormalized harmonic of high
            degree: use the default orthonormal normalization).

    Examples:
        >>> import matplotlib
        >>> matplotlib.use("Agg")
        >>> from polyharmonics.plotting import plot_spherical_harmonic
        >>> fig = plot_spherical_harmonic(2, 1, resolution=20)
        >>> fig.axes[0].get_title(), fig.axes[1].get_ylabel()
        ('$Y_{2}^{1}$', '$\\mathrm{Re}\\,Y_{2}^{1}$')
        >>> fig = plot_spherical_harmonic(3, -2, real=True, geometry="map", resolution=20)
        >>> fig.axes[0].name
        'mollweide'
        >>> import matplotlib.pyplot as plt
        >>> plt.close("all")

        With plotly (``pip install "polyharmonics[plotly]"``) the figure is interactive
        and can be saved as a standalone HTML page:

        >>> fig = plot_spherical_harmonic(2, 2, backend="plotly")  # doctest: +SKIP
        >>> fig.write_html("Y22.html")  # doctest: +SKIP
    """
    n_, m_ = _degree_order(n, m)
    real = check_real(real)
    part_ = _check_part(part, real)
    geometry_ = cast(Geometry, _choice(geometry, "geometry", GEOMETRIES))
    backend_ = cast(PlotBackend, _choice(backend, "backend", BACKENDS))
    projection_ = _projection(projection, backend_)
    res = _resolution(resolution)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    colorbar = as_bool(colorbar, "colorbar")
    theta, phi = _map_grid(res) if geometry_ == "map" else _sphere_grid(res)
    field = _field(
        n_,
        m_,
        real=real,
        part=part_,
        csphase=csphase,
        normalization=normalization,
        theta=theta,
        phi=phi,
    )
    heading = title if title is not None else f"${field.name}$"

    if backend_ == "plotly":
        if ax is not None:
            raise ValueError("ax= is only supported by the matplotlib backend")
        go = _plotly_go()
        trace = _plotly_trace(
            field,
            geometry=geometry_,
            projection=projection_,
            resolution=res,
            cmap=cmap,
            showscale=colorbar,
        )
        fig = go.Figure(data=[trace])
        plotly_title = (
            title
            if title is not None
            else ("S" if real else "Y") + f"<sub>{n_}</sub><sup>{m_}</sup>"
        )
        if geometry_ == "map":
            fig.update_layout(
                title=plotly_title,
                xaxis_title="longitude φ (°)",
                yaxis_title="latitude 90° − θ (°)",
                yaxis_scaleanchor="x",
            )
        else:
            fig.update_layout(title=plotly_title, scene=_plotly_axes_layout(geometry_))
        return fig

    plt = _pyplot()
    if ax is None:
        default_size = (9.0, 5.5) if geometry_ == "map" else (6.0, 6.0)
        fig = plt.figure(figsize=figsize or default_size)
        ax = fig.add_subplot(projection=_axes_projection(geometry_, projection_))
    else:
        _check_axes(ax, geometry_, projection_)
        fig = ax.figure
    colormap, norm = _draw(
        ax, field, geometry=geometry_, projection=projection_, resolution=res, cmap=cmap
    )
    ax.set_title(heading)
    if colorbar:
        _colorbar(fig, ax, field, colormap, norm)
    return fig


def plot_map(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    projection: Projection = "mollweide",
    real: bool = False,
    part: Part = "real",
    resolution: int = 100,
    cmap: str | Colormap | None = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    colorbar: bool = True,
    title: str | None = None,
    ax: Axes | None = None,
    figsize: tuple[float, float] | None = None,
) -> Figure:
    r"""Plot a spherical harmonic as a 2D map of the sphere (matplotlib).

    The longitude is the azimuth ``phi`` in [-pi, pi] and the latitude is
    ``pi/2 - theta``; the values are sampled at the centers of a
    ``resolution x 2 resolution`` grid of cells. Same options as
    :func:`plot_spherical_harmonic` with ``geometry="map"``.

    Examples:
        >>> import matplotlib
        >>> matplotlib.use("Agg")
        >>> from polyharmonics.plotting import plot_map
        >>> fig = plot_map(4, 2, projection="hammer", part="abs", resolution=16)
        >>> fig.axes[0].name, fig.axes[0].collections[0].get_array().shape
        ('hammer', (16, 32))
        >>> import matplotlib.pyplot as plt
        >>> plt.close("all")
    """
    return plot_spherical_harmonic(
        n,
        m,
        real=real,
        part=part,
        geometry="map",
        projection=projection,
        resolution=resolution,
        cmap=cmap,
        csphase=csphase,
        normalization=normalization,
        colorbar=colorbar,
        title=title,
        ax=ax,
        figsize=figsize,
    )


def max_pyramid_resolution(L: SupportsIndex, /) -> int:
    """Largest ``resolution`` accepted by :func:`plot_pyramid` for degree ``L``.

    It shrinks as the number of rows grows (about ``240 / (L + 1)`` samples of
    ``theta`` per subplot), so that a pyramid of ``(L + 1)^2`` subplots stays fast.

    Examples:
        >>> from polyharmonics.plotting import max_pyramid_resolution
        >>> max_pyramid_resolution(0), max_pyramid_resolution(3), max_pyramid_resolution(12)
        (240, 60, 18)
    """
    rows = as_int(L, "L") + 1
    if rows < 1:
        raise ValueError(f"L must be greater than or equal to 0, got {rows - 1}")
    return max(_default_pyramid_resolution(rows - 1), _PYRAMID_SAMPLES // rows)


def _default_pyramid_resolution(L: int) -> int:
    return max(12, min(60, 120 // (L + 1)))


def _pyramid_resolution(L: int, resolution: int | None) -> int:
    if resolution is None:
        return _default_pyramid_resolution(L)
    res = _resolution(resolution)
    limit = max_pyramid_resolution(L)
    if res > limit:
        raise ValueError(
            f"resolution must be at most {limit} for a pyramid with L={L} "
            f"({(L + 1) ** 2} subplots), got {res}"
        )
    return res


@overload
def plot_pyramid(
    L: SupportsIndex,
    /,
    *,
    real: bool = ...,
    part: Part = ...,
    geometry: Geometry = ...,
    projection: Projection | None = ...,
    backend: Literal["matplotlib"] = ...,
    resolution: int | None = ...,
    cmap: str | Colormap | None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    title: str | None = ...,
    figsize: tuple[float, float] | None = ...,
) -> Figure: ...
@overload
def plot_pyramid(
    L: SupportsIndex,
    /,
    *,
    real: bool = ...,
    part: Part = ...,
    geometry: Geometry = ...,
    projection: Projection | None = ...,
    backend: Literal["plotly"],
    resolution: int | None = ...,
    cmap: str | Colormap | None = ...,
    csphase: bool = ...,
    normalization: Norm = ...,
    title: str | None = ...,
    figsize: tuple[float, float] | None = ...,
) -> Any: ...
def plot_pyramid(
    L: SupportsIndex,
    /,
    *,
    real: bool = True,
    part: Part = "real",
    geometry: Geometry = "radius",
    projection: Projection | None = None,
    backend: PlotBackend = "matplotlib",
    resolution: int | None = None,
    cmap: str | Colormap | None = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    title: str | None = None,
    figsize: tuple[float, float] | None = None,
) -> Any:
    r"""Plot the classic pyramid of all spherical harmonics with ``0 <= n <= L``.

    Row ``n`` (from the top) holds the ``2n + 1`` harmonics of degree ``n``, with ``m``
    growing from left to right and ``m = 0`` in the central column. Every subplot has
    its own color scale (symmetric for signed quantities) and no colorbar.

    Args:
        L: Largest degree (at most :data:`MAX_PYRAMID_DEGREE`).
        real: Draw the real harmonics ``S_n^m`` (default) instead of ``Y_n^m``.
        part, geometry, projection, cmap, csphase, normalization: As in
            :func:`plot_spherical_harmonic`.
        backend: ``"matplotlib"`` (returns a ``Figure``) or ``"plotly"``.
        resolution: Samples of ``theta`` per subplot (default: from 60 for ``L = 0``
            down to 12 for large ``L``; at most :func:`max_pyramid_resolution`,
            about ``240 / (L + 1)``).
        title: Title of the figure.
        figsize: Size of the matplotlib figure, in inches.

    Returns:
        The matplotlib or plotly figure.

    Raises:
        ImportError: if the plotting library of ``backend`` is not installed.
        ValueError: for an invalid option, ``L`` out of range, a resolution above
            :func:`max_pyramid_resolution` or values that overflow (see
            :func:`plot_spherical_harmonic`).

    Examples:
        >>> import matplotlib
        >>> matplotlib.use("Agg")
        >>> from polyharmonics.plotting import plot_pyramid
        >>> fig = plot_pyramid(2, resolution=8)
        >>> len(fig.axes)  # (L + 1)^2 harmonics
        9
        >>> [ax.get_title() for ax in fig.axes[:4]]
        ['$S_{0}^{0}$', '$S_{1}^{-1}$', '$S_{1}^{0}$', '$S_{1}^{1}$']
        >>> import matplotlib.pyplot as plt
        >>> plt.close("all")
    """
    L_ = as_int(L, "L")
    if not 0 <= L_ <= MAX_PYRAMID_DEGREE:
        raise ValueError(f"L must be between 0 and {MAX_PYRAMID_DEGREE}, got {L_}")
    real = check_real(real)
    part_ = _check_part(part, real)
    geometry_ = cast(Geometry, _choice(geometry, "geometry", GEOMETRIES))
    backend_ = cast(PlotBackend, _choice(backend, "backend", BACKENDS))
    projection_ = _projection(projection, backend_)
    res = _pyramid_resolution(L_, resolution)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)
    theta, phi = _map_grid(res) if geometry_ == "map" else _sphere_grid(res)
    rows, cols = L_ + 1, 2 * L_ + 1
    letter = "S" if real else "Y"
    default_title = (
        f"Real spherical harmonics $S_n^m$, $n \\leq {L_}$"
        if real
        else "Spherical harmonics, "
        + _names(0, 0, False, part_)[1].replace("Y_{0}^{0}", "Y_n^m")
        + f", $n \\leq {L_}$"
    )

    def fields() -> Iterable[tuple[int, int, _Field]]:
        for n in range(L_ + 1):
            for m in range(-n, n + 1):
                yield (
                    n,
                    m,
                    _field(
                        n,
                        m,
                        real=real,
                        part=part_,
                        csphase=csphase,
                        normalization=normalization,
                        theta=theta,
                        phi=phi,
                    ),
                )

    if backend_ == "plotly":
        subplots = _require("plotly.subplots", "plotly")
        cell = {"type": "xy" if geometry_ == "map" else "surface"}
        specs = [
            [cell if abs(c - L_) <= r else None for c in range(cols)] for r in range(rows)
        ]
        titles = [
            f"{letter}<sub>{n}</sub><sup>{m}</sup>"
            for n in range(L_ + 1)
            for m in range(-n, n + 1)
        ]
        fig = subplots.make_subplots(
            rows=rows,
            cols=cols,
            specs=specs,
            subplot_titles=titles,
            horizontal_spacing=0.01,
            vertical_spacing=0.03 if rows > 1 else 0.0,
        )
        for n, m, field in fields():
            trace = _plotly_trace(
                field,
                geometry=geometry_,
                projection=projection_,
                resolution=res,
                cmap=cmap,
                showscale=False,
            )
            fig.add_trace(trace, row=n + 1, col=m + L_ + 1)
        if geometry_ == "map":
            fig.update_xaxes(visible=False)
            fig.update_yaxes(visible=False)
        else:
            fig.update_scenes(
                xaxis_visible=False,
                yaxis_visible=False,
                zaxis_visible=False,
                aspectmode="data",
            )
        heading = title
        if heading is None:
            what = (
                "Real spherical harmonics S" if real else f"Spherical harmonics, {part_} Y"
            )
            heading = f"{what}<sub>n</sub><sup>m</sup>, n ≤ {L_}"
        fig.update_layout(
            title=heading,
            width=max(400, 160 * cols),
            height=max(300, 160 * rows + 80),
            showlegend=False,
        )
        return fig

    plt = _pyplot()
    if figsize is None:
        size = max(1.6, 9.0 / cols)
        figsize = (max(4.0, size * cols), max(3.0, size * rows + 0.6))
    fig = plt.figure(figsize=figsize)
    for n, m, field in fields():
        ax = fig.add_subplot(
            rows,
            cols,
            n * cols + m + L_ + 1,
            projection=_axes_projection(geometry_, projection_),
        )
        _draw(
            ax, field, geometry=geometry_, projection=projection_, resolution=res, cmap=cmap
        )
        ax.set_title(f"${field.name}$", fontsize="small")
        if geometry_ == "map":
            ax.set_xticklabels([])
            ax.set_yticklabels([])
            ax.set_xlabel("")
            ax.set_ylabel("")
        else:
            ax.set_axis_off()
    fig.suptitle(title if title is not None else default_title)
    return fig


def animate(
    n: SupportsIndex,
    m: SupportsIndex,
    /,
    *,
    kind: AnimationKind = "rotation",
    frames: int = 36,
    fps: float = 12,
    path: str | Path | None = None,
    real: bool = False,
    part: Part = "real",
    geometry: Geometry = "radius",
    projection: Projection = "mollweide",
    resolution: int = 50,
    cmap: str | Colormap | None = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
    elevation: float = 25.0,
    title: str | None = None,
    dpi: float | None = None,
    figsize: tuple[float, float] | None = None,
) -> FuncAnimation:
    r"""Animate a spherical harmonic (matplotlib ``FuncAnimation``).

    Args:
        n: Degree.
        m: Order, ``|m| <= n``.
        kind: ``"rotation"`` turns the camera once around the vertical axis (3D
            geometries only; uses ``real``, ``part`` and ``geometry``).
            ``"phase"`` shows one period of the time evolution
            ``Re[Y_n^m e^{-i omega t}]``, a pattern that travels in longitude for
            ``m != 0`` (with ``real=True``, the standing wave ``S_n^m cos(omega t)``);
            ``part`` is ignored and the color scale is fixed to ``±max |Y|``.
        frames: Number of frames (the last one is not a repetition of the first).
        fps: Frames per second.
        path: If given, save the animation there: ``.gif`` files use the Pillow writer
            (always available with matplotlib), other extensions such as ``.mp4``
            need ffmpeg.
        real, part, geometry, projection, resolution, cmap: As in
            :func:`plot_spherical_harmonic`.
        csphase, normalization, title, figsize: As in :func:`plot_spherical_harmonic`.
        elevation: Elevation of the camera, in degrees (3D geometries).
        dpi: Resolution of the saved file.

    Returns:
        The animation. Its figure is ``animation._fig``; keep a reference to the
        animation while it is displayed.

    Raises:
        ImportError: if matplotlib is not installed.
        ValueError: for an invalid option (or ``kind="rotation"`` with a map).
        RuntimeError: if ``path`` needs a movie writer (ffmpeg) that is not available.

    Examples:
        >>> import matplotlib
        >>> matplotlib.use("Agg")
        >>> from polyharmonics.plotting import animate
        >>> import tempfile, pathlib
        >>> from PIL import Image
        >>> with tempfile.TemporaryDirectory() as folder:
        ...     path = pathlib.Path(folder) / "y21.gif"
        ...     anim = animate(2, 1, kind="phase", frames=4, resolution=10, path=path)
        ...     with Image.open(path) as gif:
        ...         print(gif.n_frames)
        4
        >>> import matplotlib.pyplot as plt
        >>> plt.close("all")
    """
    n_, m_ = _degree_order(n, m)
    kind_ = cast(AnimationKind, _choice(kind, "kind", ANIMATION_KINDS))
    count = as_int(frames, "frames")
    if count < 1:
        raise ValueError(f"frames must be at least 1, got {count}")
    rate = float(fps)
    if not math.isfinite(rate) or rate <= 0:
        raise ValueError(f"fps must be a positive number, got {fps!r}")
    # Validated for both kinds, although kind="phase" ignores it.
    _choice(part, "part", PARTS)
    geometry_ = cast(Geometry, _choice(geometry, "geometry", GEOMETRIES))
    projection_ = cast(Projection, _choice(projection, "projection", PROJECTIONS))
    if kind_ == "rotation" and geometry_ == "map":
        raise ValueError("kind='rotation' needs a 3D geometry ('radius' or 'sphere')")
    animation = _require("matplotlib.animation", "plot")
    plt = _pyplot()
    target = Path(path) if path is not None else None
    writer: Any = None
    if target is not None:
        if target.suffix.lower() == ".gif":
            writer = animation.PillowWriter(fps=rate)
        elif not animation.writers.is_available("ffmpeg"):
            raise RuntimeError(
                f"saving {target.suffix or 'without an extension'} animations needs "
                "ffmpeg (not installed); use a .gif path instead"
            )
        else:
            writer = animation.FFMpegWriter(fps=rate)

    if kind_ == "rotation":
        fig = plot_spherical_harmonic(
            n_,
            m_,
            real=real,
            part=part,
            geometry=geometry_,
            resolution=resolution,
            cmap=cmap,
            csphase=csphase,
            normalization=normalization,
            title=title,
            figsize=figsize,
        )
        ax: Any = fig.axes[0]
        azimuths = -60.0 + np.linspace(0.0, 360.0, count, endpoint=False)

        def update(k: int) -> list[Any]:
            ax.view_init(elev=elevation, azim=float(azimuths[k]))
            return []

    else:
        real = check_real(real)
        res = _resolution(resolution)
        csphase = check_csphase(csphase)
        normalization = check_normalization(normalization)
        theta, phi = _map_grid(res) if geometry_ == "map" else _sphere_grid(res)
        # _field first: it raises a clear error if the values overflow.
        base = _field(
            n_,
            m_,
            real=real,
            part="real",
            csphase=csphase,
            normalization=normalization,
            theta=theta,
            phi=phi,
        )
        y = _evaluate(
            n_, m_, theta, phi, real=real, csphase=csphase, normalization=normalization
        )
        base = replace(
            base,
            modulus=np.abs(y),
            label=rf"$\mathrm{{Re}}\,[{base.name}\,e^{{-i\omega t}}]$",
        )
        vmax = float(np.abs(y).max(initial=0.0)) or 1.0
        phases = np.exp(-2j * math.pi * np.arange(count) / count)

        def frame_field(k: int) -> _Field:
            values = np.real(y * phases[k])
            return replace(base, values=values, radius=np.abs(values))

        first = frame_field(0)
        colormap = _colormap(cmap, first)
        norm = _mpl_colors().Normalize(vmin=-vmax, vmax=vmax)
        fig = plt.figure(figsize=figsize or ((9.0, 5.5) if geometry_ == "map" else (6, 6)))
        ax = fig.add_subplot(projection=_axes_projection(geometry_, projection_))
        state: dict[str, Any] = {}
        if geometry_ == "map":
            state["artist"] = _draw_map(ax, first, projection_, colormap, norm, res)
        else:
            state["artist"] = _draw_3d(ax, first, geometry_, colormap, norm)
            top = vmax if geometry_ == "radius" else 1.0
            ax.set_xlim(-top, top)
            ax.set_ylim(-top, top)
            ax.set_zlim(-top, top)
            ax.view_init(elev=elevation, azim=-60.0)
        ax.set_title(title if title is not None else f"${base.name}$")
        _colorbar(fig, ax, first, colormap, norm)

        def update(k: int) -> list[Any]:
            field = frame_field(k)
            if geometry_ == "map":
                state["artist"].set_array(field.values)
            else:
                state["artist"].remove()
                state["artist"] = _surface(
                    ax, field, geometry_, _rgba(field, colormap, norm)
                )
            return []

    anim = animation.FuncAnimation(
        fig,
        update,
        frames=count,
        interval=1000.0 / rate,
        blit=False,
        repeat=True,
        cache_frame_data=False,
    )
    if target is not None:
        anim.save(str(target), writer=writer, dpi=dpi)
    return cast("FuncAnimation", anim)
