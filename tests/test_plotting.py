"""Plots, animations and the Jupyter explorer (needs the "plot" extra).

The plotted data are checked against independent references: scipy.special (with the
phase correction of the library convention, Y_lib = (-1)^m sph_harm_y and
P_lib = (-1)^m lpmv) and the definition of the real harmonics.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg", force=True)

import matplotlib.pyplot as plt  # noqa: E402

from polyharmonics import plotting  # noqa: E402
from polyharmonics.plotting import (  # noqa: E402
    animate,
    plot_legendre,
    plot_map,
    plot_pyramid,
    plot_spherical_harmonic,
)

special = pytest.importorskip("scipy.special")


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


# Independent references.


def y_ref(n, m, theta, phi):
    """Library Y_n^m (orthonormal, no Condon-Shortley phase) from scipy."""
    return (-1) ** m * special.sph_harm_y(n, m, theta, phi)


def s_ref(n, m, theta, phi):
    """Real harmonic S_n^m from its definition in terms of the complex Y."""
    if m > 0:
        return math.sqrt(2) * y_ref(n, m, theta, phi).real
    if m < 0:
        return math.sqrt(2) * y_ref(n, -m, theta, phi).imag
    return y_ref(n, 0, theta, phi).real


def sphere_grid(resolution):
    return np.meshgrid(
        np.linspace(0, np.pi, resolution),
        np.linspace(0, 2 * np.pi, 2 * resolution),
        indexing="ij",
    )


def mesh_centers(mesh, degrees):
    """(theta, phi) at the centers of the cells of a pcolormesh."""
    edges = np.asarray(mesh.get_coordinates())  # (rows + 1, cols + 1, 2): lon, lat
    centers = 0.25 * (edges[1:, 1:] + edges[:-1, 1:] + edges[1:, :-1] + edges[:-1, :-1])
    lon, lat = centers[..., 0], centers[..., 1]
    if degrees:
        lon, lat = np.radians(lon), np.radians(lat)
    return np.pi / 2 - lat, lon


# plot_legendre.


def test_plot_legendre_curves_match_scipy():
    fig = plot_legendre([0, 3, 7], resolution=101)
    lines = fig.axes[0].get_lines()
    assert [line.get_label() for line in lines] == [
        "$P_{0}(x)$",
        "$P_{3}(x)$",
        "$P_{7}(x)$",
    ]
    for n, line in zip((0, 3, 7), lines, strict=True):
        x = line.get_xdata()
        assert x[0] == -1 and x[-1] == 1 and len(x) == 101
        np.testing.assert_allclose(
            line.get_ydata(), special.eval_legendre(n, x), atol=1e-13
        )
    assert fig.axes[0].get_legend() is not None


def test_plot_legendre_associated_polar_and_csphase():
    fig = plot_legendre([2, 4], m=-1, polar=True, resolution=50, legend=False)
    ax = fig.axes[0]
    assert ax.get_legend() is None
    assert ax.get_xlabel() == r"$\theta$"
    for n, line in zip((2, 4), ax.get_lines(), strict=True):
        theta = line.get_xdata()
        assert theta[-1] == pytest.approx(np.pi)
        x = np.cos(theta)
        # P_n^{-1} = -(n-1)!/(n+1)! P_n^1 (library, no CS phase) and P_lib = -lpmv.
        expected = -1 / (n * (n + 1)) * -special.lpmv(1, n, x)
        np.testing.assert_allclose(line.get_ydata(), expected, atol=1e-13)
        assert line.get_label() == rf"$P_{{{n}}}^{{-1}}(\cos\theta)$"

    fig = plot_legendre([(3, 2), (5, 3)], csphase=True, resolution=40)
    for (n, m), line in zip(((3, 2), (5, 3)), fig.axes[0].get_lines(), strict=True):
        x = line.get_xdata()
        np.testing.assert_allclose(line.get_ydata(), special.lpmv(m, n, x), atol=1e-12)


def test_plot_legendre_into_existing_axes_and_errors():
    fig, ax = plt.subplots()
    assert plot_legendre(2, ax=ax, title="T") is fig
    assert ax.get_title() == "T"
    assert len(ax.get_lines()) == 1
    with pytest.raises(ValueError, match="not both"):
        plot_legendre([(2, 1)], m=1)
    with pytest.raises(ValueError, match="nothing to plot"):
        plot_legendre([])
    with pytest.raises(ValueError):
        plot_legendre(-1)
    with pytest.raises(TypeError):
        plot_legendre(2.5)  # type: ignore[arg-type]


def test_plot_legendre_accepts_numpy_degrees():
    # Regression: an ndarray has __index__ and was wrapped as one (invalid) degree.
    fig = plot_legendre(np.arange(4), resolution=21)
    lines = fig.axes[0].get_lines()
    assert len(lines) == 4
    for n, line in enumerate(lines):
        np.testing.assert_allclose(
            line.get_ydata(), special.eval_legendre(n, line.get_xdata()), atol=1e-13
        )
    for single in (np.int64(2), np.array(2)):
        (line,) = plot_legendre(single, resolution=11).axes[0].get_lines()
        assert line.get_label() == "$P_{2}(x)$"
    # A (k, 2) array holds (n, m) pairs: P_lib = (-1)^m lpmv.
    fig = plot_legendre(np.array([[2, 1], [3, 2]]), resolution=15)
    for (n, m), line in zip(((2, 1), (3, 2)), fig.axes[0].get_lines(), strict=True):
        x = line.get_xdata()
        np.testing.assert_allclose(
            line.get_ydata(), (-1) ** m * special.lpmv(m, n, x), atol=1e-12
        )
    with pytest.raises(ValueError, match="shape"):
        plot_legendre(np.ones((2, 3), dtype=int))
    with pytest.raises(TypeError):
        plot_legendre("123")  # type: ignore[arg-type]


# plot_spherical_harmonic and plot_map: data against scipy.


@pytest.mark.parametrize("projection", ["equirectangular", "mollweide", "hammer"])
def test_map_values_match_scipy(projection):
    res = 12
    fig = plot_map(3, -2, projection=projection, resolution=res)
    ax = fig.axes[0]
    assert ax.name == ("rectilinear" if projection == "equirectangular" else projection)
    mesh = ax.collections[0]
    values = np.asarray(mesh.get_array())
    assert values.shape == (res, 2 * res)
    theta, phi = mesh_centers(mesh, degrees=projection == "equirectangular")
    np.testing.assert_allclose(values, y_ref(3, -2, theta, phi).real, atol=1e-13)
    # Symmetric color scale from the largest value, labelled as Re Y (not S).
    assert mesh.norm.vmax == pytest.approx(np.abs(values).max())
    assert mesh.norm.vmin == pytest.approx(-mesh.norm.vmax)
    assert fig.axes[1].get_xlabel() == r"$\mathrm{Re}\,Y_{3}^{-2}$"


@pytest.mark.parametrize(
    ("part", "reference"),
    [
        ("imag", lambda y: y.imag),
        ("abs", np.abs),
        ("abs2", lambda y: np.abs(y) ** 2),
    ],
)
def test_map_parts_match_scipy(part, reference):
    fig = plot_map(4, 3, projection="equirectangular", part=part, resolution=10)
    mesh = fig.axes[0].collections[0]
    theta, phi = mesh_centers(mesh, degrees=True)
    np.testing.assert_allclose(
        np.asarray(mesh.get_array()), reference(y_ref(4, 3, theta, phi)), atol=1e-13
    )
    if part != "imag":
        assert mesh.norm.vmin == 0


@pytest.mark.parametrize("m", [-3, 0, 2])
def test_real_harmonic_map_matches_definition(m):
    fig = plot_map(3, m, real=True, projection="equirectangular", resolution=10)
    mesh = fig.axes[0].collections[0]
    theta, phi = mesh_centers(mesh, degrees=True)
    np.testing.assert_allclose(
        np.asarray(mesh.get_array()), s_ref(3, m, theta, phi), atol=1e-13
    )
    assert fig.axes[0].get_title() == f"$S_{{3}}^{{{m}}}$"
    assert fig.axes[1].get_xlabel() == f"$S_{{3}}^{{{m}}}$"


def test_phase_map_is_domain_colored():
    res = 10
    fig = plot_map(2, 1, part="phase", resolution=res)
    mesh = fig.axes[0].collections[0]
    rgb = np.asarray(mesh.get_array())
    assert rgb.shape == (res, 2 * res, 3)
    assert np.all((rgb >= 0) & (rgb <= 1))
    assert mesh.norm.vmin == pytest.approx(-np.pi) and mesh.norm.vmax == pytest.approx(
        np.pi
    )
    # Y_2^1 vanishes on the equator: the cells next to it are darker than the others.
    brightness = rgb.sum(axis=-1)
    equator = brightness[res // 2 - 1 : res // 2 + 1].mean()
    assert equator < brightness.mean()


@pytest.mark.parametrize("geometry", ["radius", "sphere"])
def test_3d_plot_color_scale_and_limits(geometry):
    res = 16
    fig = plot_spherical_harmonic(4, -1, geometry=geometry, resolution=res)
    ax, bar = fig.axes
    assert ax.name == "3d"
    assert ax.get_title() == "$Y_{4}^{-1}$"
    theta, phi = sphere_grid(res)
    top = np.abs(y_ref(4, -1, theta, phi).real).max()
    # The color scale is symmetric, up to max |Re Y| on the sampled grid.
    assert bar.get_ylim() == pytest.approx((-top, top))
    assert bar.get_ylabel() == r"$\mathrm{Re}\,Y_{4}^{-1}$"
    limit = top if geometry == "radius" else 1.0
    assert ax.get_xlim() == pytest.approx((-limit, limit))
    assert ax.get_zlim() == pytest.approx((-limit, limit))
    assert len(ax.collections) == 1


def test_draw_into_given_axes_and_wrong_axes():
    fig = plt.figure()
    ax = fig.add_subplot(projection="3d")
    assert plot_spherical_harmonic(1, 1, ax=ax, resolution=8, colorbar=False) is fig
    assert len(fig.axes) == 1
    flat = fig.add_subplot(2, 2, 4)
    with pytest.raises(ValueError, match="projection='3d'"):
        plot_spherical_harmonic(1, 1, ax=flat, resolution=8)
    with pytest.raises(ValueError, match="projection='mollweide'"):
        plot_spherical_harmonic(1, 1, ax=ax, geometry="map", resolution=8)


@pytest.mark.parametrize(
    ("kwargs", "error"),
    [
        ({"part": "re"}, ValueError),
        ({"geometry": "flat"}, ValueError),
        ({"projection": "robinson"}, ValueError),
        ({"backend": "bokeh"}, ValueError),
        ({"real": True, "part": "imag"}, ValueError),
        ({"resolution": 2}, ValueError),
        ({"resolution": 10.0}, TypeError),
        ({"real": 1}, TypeError),
        ({"normalization": "unit"}, ValueError),
    ],
)
def test_invalid_options(kwargs, error):
    with pytest.raises(error):
        plot_spherical_harmonic(2, 1, **kwargs)


def test_invalid_degree_and_order():
    with pytest.raises(ValueError, match=r"\|m\| <= n"):
        plot_spherical_harmonic(2, 3)
    with pytest.raises(ValueError):
        plot_spherical_harmonic(-1, 0)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"geometry": "radius"},
        {"geometry": "map"},
        {"geometry": "sphere", "part": "phase"},
    ],
)
def test_overflowing_values_raise_a_clear_error(kwargs):
    # Regression: inf values gave infinite axis limits or saturated maps.
    # |P_n^n(0)| = (2n - 1)!! overflows double precision for n = 200 (~1e430).
    assert log10_double_factorial(399) > 308
    with pytest.raises(ValueError, match="overflow.*orthonormal"):
        plot_spherical_harmonic(
            200, 200, normalization="unnormalized", resolution=10, **kwargs
        )


def log10_double_factorial(k):
    """log10(k!!) for odd k, from the Gamma function."""
    n = (k + 1) // 2
    return (math.lgamma(2 * n + 1) - n * math.log(2) - math.lgamma(n + 1)) / math.log(10)


def test_overflow_of_the_square_and_finite_unnormalized_plots():
    # (2 * 110 - 1)!! ~ 1e210 is finite but its square is not.
    assert 200 < log10_double_factorial(219) < 300
    fig = plot_map(110, 110, normalization="unnormalized", part="abs", resolution=8)
    values = np.asarray(fig.axes[0].collections[0].get_array())
    assert np.isfinite(values).all() and 200 < np.log10(values.max()) < 300
    with pytest.raises(ValueError, match="overflow"):
        plot_map(110, 110, normalization="unnormalized", part="abs2", resolution=8)
    with pytest.raises(ValueError, match="overflow"):
        animate(200, 200, kind="phase", normalization="unnormalized", resolution=8)


@pytest.mark.parametrize("suffix", ["png", "svg", "pdf"])
def test_figures_save_to_files(tmp_path, suffix):
    fig = plot_spherical_harmonic(2, 2, part="abs", geometry="sphere", resolution=10)
    target = tmp_path / f"y22.{suffix}"
    fig.savefig(target)
    assert target.stat().st_size > 0


# Pyramid.


def test_pyramid_layout_and_values():
    L = 2
    fig = plot_pyramid(L, geometry="map", projection="equirectangular", resolution=8)
    assert len(fig.axes) == (L + 1) ** 2
    expected = [(n, m) for n in range(L + 1) for m in range(-n, n + 1)]
    for ax, (n, m) in zip(fig.axes, expected, strict=True):
        spec = ax.get_subplotspec()
        assert (spec.rowspan.start, spec.colspan.start) == (n, m + L)
        assert ax.get_title() == f"$S_{{{n}}}^{{{m}}}$"
        mesh = ax.collections[0]
        theta, phi = mesh_centers(mesh, degrees=True)
        np.testing.assert_allclose(
            np.asarray(mesh.get_array()), s_ref(n, m, theta, phi), atol=1e-13
        )
    assert "S_n^m" in fig.get_suptitle()


def test_pyramid_3d_complex_and_limits():
    fig = plot_pyramid(1, real=False, part="abs", resolution=8, title="T")
    assert len(fig.axes) == 4
    assert all(ax.name == "3d" for ax in fig.axes)
    assert fig.get_suptitle() == "T"
    with pytest.raises(ValueError, match="between 0 and"):
        plot_pyramid(plotting.MAX_PYRAMID_DEGREE + 1)
    with pytest.raises(ValueError):
        plot_pyramid(-1)


def test_pyramid_resolution_is_capped():
    # Regression: an explicit resolution was not capped ((L + 1)^2 subplots).
    assert plotting.max_pyramid_resolution(0) == 240
    assert plotting.max_pyramid_resolution(12) == 240 // 13
    for L in range(plotting.MAX_PYRAMID_DEGREE + 1):
        # The default resolution never exceeds the cap.
        assert plotting._pyramid_resolution(L, None) <= plotting.max_pyramid_resolution(L)
    with pytest.raises(ValueError, match="at most 18"):
        plot_pyramid(12, resolution=400, geometry="map")  # fails before evaluating
    with pytest.raises(ValueError):
        plotting.max_pyramid_resolution(-1)


def test_pyramid_has_backend_overloads():
    import typing

    overloads = typing.get_overloads(plot_pyramid)
    assert len(overloads) == 2
    # The annotations are strings (from __future__ import annotations).
    backends = [f.__annotations__["backend"].replace("'", '"') for f in overloads]
    assert backends == ['Literal["matplotlib"]', 'Literal["plotly"]']
    assert [f.__annotations__["return"] for f in overloads] == ["Figure", "Any"]


# Animations.


def gif_frames(path):
    image = pytest.importorskip("PIL.Image")
    with image.open(path) as gif:
        return gif.n_frames


def test_rotation_animation_gif(tmp_path):
    target = tmp_path / "rotation.gif"
    anim = animate(2, 1, kind="rotation", frames=4, fps=8, resolution=10, path=target)
    assert type(anim).__name__ == "FuncAnimation"
    assert target.stat().st_size > 0
    assert gif_frames(target) == 4


def test_phase_animation_gif_and_last_frame(tmp_path):
    res, frames = 8, 3
    target = tmp_path / "phase.gif"
    anim = animate(
        3,
        2,
        kind="phase",
        geometry="map",
        projection="equirectangular",
        frames=frames,
        resolution=res,
        path=target,
    )
    assert gif_frames(target) == frames
    # After saving, the map holds the last frame: Re[Y e^{-i omega t}] at t = 2/3 T.
    mesh = anim._fig.axes[0].collections[0]
    theta, phi = mesh_centers(mesh, degrees=True)
    expected = (y_ref(3, 2, theta, phi) * np.exp(-2j * np.pi * (frames - 1) / frames)).real
    np.testing.assert_allclose(np.asarray(mesh.get_array()), expected, atol=1e-13)
    # The color scale is fixed to +-max|Y| for all frames.
    assert mesh.norm.vmax == pytest.approx(np.abs(y_ref(3, 2, theta, phi)).max())


def test_phase_animation_3d(tmp_path):
    target = tmp_path / "phase3d.gif"
    anim = animate(1, 1, kind="phase", frames=2, resolution=8, path=target, real=True)
    assert gif_frames(target) == 2
    assert len(anim._fig.axes[0].collections) == 1  # the old surface is removed


def test_animation_errors(tmp_path):
    with pytest.raises(ValueError, match="3D geometry"):
        animate(2, 1, kind="rotation", geometry="map")
    with pytest.raises(ValueError):
        animate(2, 1, kind="spin")
    with pytest.raises(ValueError):
        animate(2, 1, frames=0)
    with pytest.raises(ValueError):
        animate(2, 1, fps=0)
    # Regression: kind="phase" ignores part but must still reject invalid values.
    with pytest.raises(ValueError, match="part"):
        animate(2, 1, kind="phase", part="bogus", frames=2, resolution=8)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="part"):
        animate(2, 1, kind="rotation", part="bogus", frames=2, resolution=8)  # type: ignore[arg-type]
    animation = pytest.importorskip("matplotlib.animation")
    if not animation.writers.is_available("ffmpeg"):
        with pytest.raises(RuntimeError, match="ffmpeg"):
            animate(2, 1, frames=2, resolution=8, path=tmp_path / "movie.mp4")


# Missing optional dependencies.


def test_missing_dependency_names_the_extra(monkeypatch):
    real_import = plotting.importlib.import_module

    def fake_import(name, *args, **kwargs):
        if name.startswith("plotly"):
            raise ImportError(f"No module named {name!r}")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(plotting.importlib, "import_module", fake_import)
    with pytest.raises(ImportError, match=r"polyharmonics\[plotly\]"):
        plot_spherical_harmonic(1, 0, backend="plotly", resolution=8)


# plotly backend.


@pytest.fixture
def go():
    return pytest.importorskip("plotly.graph_objects")


def test_plotly_sphere_surface_matches_scipy(go):
    res = 10
    fig = plot_spherical_harmonic(3, 2, geometry="sphere", backend="plotly", resolution=res)
    assert isinstance(fig, go.Figure)
    (surface,) = fig.data
    assert surface.type == "surface"
    x, y, z = (np.asarray(a) for a in (surface.x, surface.y, surface.z))
    color = np.asarray(surface.surfacecolor)
    assert x.shape == y.shape == z.shape == color.shape == (res, 2 * res)
    np.testing.assert_allclose(x**2 + y**2 + z**2, 1.0, atol=1e-13)
    theta = np.arccos(np.clip(z, -1, 1))
    phi = np.arctan2(y, x)
    np.testing.assert_allclose(color, y_ref(3, 2, theta, phi).real, atol=1e-12)
    assert surface.cmax == pytest.approx(np.abs(color).max())
    assert surface.cmin == pytest.approx(-surface.cmax)


def test_plotly_radius_geometry_and_phase(go):
    res = 10
    fig = plot_spherical_harmonic(2, -1, part="phase", backend="plotly", resolution=res)
    surface = fig.data[0]
    x, y, z = (np.asarray(a) for a in (surface.x, surface.y, surface.z))
    theta, phi = sphere_grid(res)
    ref = y_ref(2, -1, theta, phi)
    # The radius is |Y| and the color is arg Y (undefined where Y = 0).
    np.testing.assert_allclose(np.sqrt(x**2 + y**2 + z**2), np.abs(ref), atol=1e-13)
    color = np.asarray(surface.surfacecolor, dtype=float)
    defined = np.isfinite(color)
    # Undefined exactly at the zeros of Y_2^{-1} on the grid (the poles).
    np.testing.assert_array_equal(defined, np.abs(ref) > 1e-8 * np.abs(ref).max())
    assert not defined[0].any() and not defined[-1].any() and defined[1:-1].all()
    np.testing.assert_allclose(
        np.exp(1j * color[defined]), np.exp(1j * np.angle(ref[defined])), atol=1e-10
    )
    assert (surface.cmin, surface.cmax) == pytest.approx((-np.pi, np.pi))


def test_plotly_map_colorscale_and_errors(go):
    fig = plot_spherical_harmonic(
        2,
        0,
        geometry="map",
        projection="equirectangular",
        backend="plotly",
        resolution=6,
        cmap="coolwarm",  # a matplotlib name: sampled into a plotly colorscale
    )
    (heatmap,) = fig.data
    assert heatmap.type == "heatmap"
    lon, lat = np.meshgrid(np.radians(heatmap.x), np.radians(heatmap.y))
    np.testing.assert_allclose(
        np.asarray(heatmap.z), y_ref(2, 0, np.pi / 2 - lat, lon).real, atol=1e-13
    )
    assert isinstance(heatmap.colorscale, tuple) and len(heatmap.colorscale) == 11
    with pytest.raises(ValueError, match="equirectangular"):
        plot_spherical_harmonic(
            2, 0, geometry="map", projection="mollweide", backend="plotly"
        )
    # Regression: with plotly the default projection is the one it can draw.
    fig = plot_spherical_harmonic(2, 0, geometry="map", backend="plotly", resolution=6)
    np.testing.assert_allclose(np.asarray(fig.data[0].z), np.asarray(heatmap.z))
    fig = plot_pyramid(1, geometry="map", backend="plotly", resolution=6)
    assert [trace.type for trace in fig.data] == ["heatmap"] * 4
    with pytest.raises(ValueError, match="matplotlib backend"):
        plot_spherical_harmonic(2, 0, backend="plotly", ax=plt.figure().add_subplot())
    with pytest.raises(ValueError, match="colorscale"):
        plot_spherical_harmonic(2, 0, backend="plotly", cmap="no-such-map", resolution=6)


def test_plotly_pyramid(go):
    fig = plot_pyramid(1, backend="plotly", resolution=6)
    assert len(fig.data) == 4
    assert all(trace.type == "surface" and not trace.showscale for trace in fig.data)
    titles = [annotation.text for annotation in fig.layout.annotations]
    assert titles == [
        f"S<sub>{n}</sub><sup>{m}</sup>" for n, m in ((0, 0), (1, -1), (1, 0), (1, 1))
    ]
    # S_1^1 on the sphere grid: compare the colors with the definition.
    surface = fig.data[3]
    theta, phi = sphere_grid(6)
    np.testing.assert_allclose(
        np.asarray(surface.surfacecolor), s_ref(1, 1, theta, phi), atol=1e-13
    )


# Jupyter explorer.


def test_explore_updates_the_figure():
    pytest.importorskip("ipywidgets")
    from polyharmonics.widgets import explore

    widget = explore(
        3, n=2, m=1, geometry="map", projection="equirectangular", resolution=8
    )
    assert type(widget).__name__ == "VBox"
    controls = widget.controls
    assert set(controls) == {"n", "m", "part", "real", "geometry"}

    def check(fig, n, m, reference):
        mesh = fig.axes[0].collections[0]
        theta, phi = mesh_centers(mesh, degrees=True)
        np.testing.assert_allclose(
            np.asarray(mesh.get_array()), reference(n, m, theta, phi), atol=1e-13
        )

    check(widget.figure, 2, 1, lambda n, m, t, p: y_ref(n, m, t, p).real)

    # Moving the n slider shrinks the m range and redraws.
    controls["n"].value = 1
    assert (controls["m"].min, controls["m"].max, controls["m"].value) == (-1, 1, 1)
    assert widget.figure.axes[0].get_title() == "$Y_{1}^{1}$"
    controls["m"].value = -1
    check(widget.figure, 1, -1, lambda n, m, t, p: y_ref(n, m, t, p).real)

    # update() sets several controls and redraws once.
    fig = widget.update(n=3, m=-3, part="abs")
    assert fig is widget.figure
    assert controls["m"].max == 3
    check(fig, 3, -3, lambda n, m, t, p: np.abs(y_ref(n, m, t, p)))

    # A real harmonic has no imaginary part: checking "real" switches the part.
    controls["part"].value = "imag"
    controls["real"].value = True
    assert controls["part"].value == "real"
    check(widget.figure, 3, -3, s_ref)
    # update() applies "real" before "part", so this asks for Im Y and gets it.
    fig = widget.update(real=False, part="imag")
    assert (controls["real"].value, controls["part"].value) == (False, "imag")
    check(fig, 3, -3, lambda n, m, t, p: y_ref(n, m, t, p).imag)

    with pytest.raises(ValueError, match=r"\|m\| <= n"):
        widget.update(m=5)
    with pytest.raises(TypeError, match="unknown control"):
        widget.update(colour="red")


def test_explore_update_validates_before_changing_anything():
    pytest.importorskip("ipywidgets")
    from polyharmonics.widgets import explore

    widget = explore(4, n=2, m=1, geometry="map", resolution=8)
    controls = widget.controls
    before = {name: control.value for name, control in controls.items()}
    figure = widget.figure
    # Regression: n above L was clamped, bools were accepted as 1 and an invalid part
    # raised traitlets.TraitError.
    bad = [
        ({"n": 10}, ValueError, "between 0 and L=4"),
        ({"n": -1}, ValueError, ">= 0|greater than"),
        ({"n": True}, TypeError, "bool"),
        ({"n": 2.0}, TypeError, "integer"),
        ({"m": True}, TypeError, "bool"),
        ({"n": 1, "m": 2}, ValueError, r"\|m\| <= n"),
        ({"part": "bogus"}, ValueError, "part"),
        ({"geometry": "cube"}, ValueError, "geometry"),
        ({"real": 1}, TypeError, "real"),
        ({"real": True, "part": "imag"}, ValueError, "imaginary"),
        ({"n": 3, "part": "bogus"}, ValueError, "part"),  # nothing is half-applied
    ]
    for changes, error, message in bad:
        with pytest.raises(error, match=message):
            widget.update(**changes)
        assert {name: c.value for name, c in controls.items()} == before
        assert widget.figure is figure
    # numpy integers are fine and stored as Python ints.
    fig = widget.update(n=np.int64(4), m=np.int64(-4))
    assert (controls["n"].value, controls["m"].value) == (4, -4)
    assert type(controls["n"].value) is int
    assert fig.axes[0].get_title() == "$Y_{4}^{-4}$"


def test_explore_plotly_backend():
    pytest.importorskip("ipywidgets")
    pytest.importorskip("plotly")
    from polyharmonics.widgets import explore

    widget = explore(2, n=5, m=-9, backend="plotly", resolution=6)
    assert (widget.controls["n"].value, widget.controls["m"].value) == (2, -2)
    assert widget.figure.data[0].type == "surface"
    fig = widget.update(geometry="sphere")
    assert np.allclose(np.asarray(fig.data[0].z) ** 2 <= 1 + 1e-12, True)
    # Regression: "map" is in the menu, so the default projection must be drawable.
    previous = widget.figure
    fig = widget.update(geometry="map")
    assert fig is not previous and fig.data[0].type == "heatmap"
    lon, lat = np.meshgrid(np.radians(fig.data[0].x), np.radians(fig.data[0].y))
    np.testing.assert_allclose(
        np.asarray(fig.data[0].z), y_ref(2, -2, np.pi / 2 - lat, lon).real, atol=1e-13
    )
    with pytest.raises(ValueError, match="equirectangular"):
        explore(2, backend="plotly", projection="mollweide")
