"""Interactive explorer of spherical harmonics for Jupyter notebooks (ipywidgets).

ipywidgets is optional and imported only by :func:`explore`
(``pip install "polyharmonics[jupyter]"``); the figures are drawn by
:func:`polyharmonics.plotting.plot_spherical_harmonic` with matplotlib or plotly.
"""

from __future__ import annotations

from typing import Any, SupportsIndex

from ._validation import as_degree, as_int
from .conventions import Norm, check_csphase, check_normalization, check_real
from .plotting import (
    BACKENDS,
    GEOMETRIES,
    PARTS,
    Geometry,
    Part,
    PlotBackend,
    Projection,
    _choice,
    _projection,
    _pyplot,
    _require,
    _resolution,
    plot_spherical_harmonic,
)

__all__ = ["explore"]

_CONTROLS = ("n", "m", "real", "part", "geometry")


def explore(
    L: SupportsIndex = 6,
    /,
    *,
    n: SupportsIndex = 2,
    m: SupportsIndex = 1,
    part: Part = "real",
    real: bool = False,
    geometry: Geometry = "radius",
    projection: Projection | None = None,
    backend: PlotBackend = "matplotlib",
    resolution: int = 40,
    cmap: Any = None,
    csphase: bool = False,
    normalization: Norm = "orthonormal",
) -> Any:
    r"""Explore the spherical harmonics up to degree ``L`` with sliders (Jupyter).

    The widget has sliders for the degree ``n`` (0 to ``L``) and the order ``m`` (its
    range follows ``n``, so that always ``|m| <= n``), menus for the drawn ``part`` and
    the ``geometry``, and a checkbox to switch to the real harmonics ``S_n^m``. Every
    change redraws the figure with :func:`~polyharmonics.plotting.plot_spherical_harmonic`.
    Checking ``real`` while ``part="imag"`` switches the part to ``"real"`` (a real
    harmonic has no imaginary part).

    Args:
        L: Largest degree of the ``n`` slider.
        n: Initial degree (clipped to ``L``).
        m: Initial order (clipped to ``[-n, n]``).
        part, real, geometry: Initial values of the controls (see
            :func:`~polyharmonics.plotting.plot_spherical_harmonic`).
        projection, backend, resolution, cmap, csphase, normalization: Fixed options
            passed to :func:`~polyharmonics.plotting.plot_spherical_harmonic`. The
            default projection (``None``) of the maps is ``"mollweide"`` with
            matplotlib and ``"equirectangular"`` (the only one it draws) with plotly.

    Returns:
        An ``ipywidgets.VBox`` to display in a notebook. Besides the usual widget API
        it has the attributes ``controls`` (dict of the ``n``, ``m``, ``part``,
        ``real`` and ``geometry`` widgets), ``output`` (the ``ipywidgets.Output``
        holding the figure), ``figure`` (the current matplotlib or plotly figure) and
        ``update(**changes)``, which validates and sets any of the controls by name
        (``n`` in ``[0, L]``, ``|m| <= n``; an invalid value raises ``ValueError`` or
        ``TypeError`` and changes nothing), redraws once and returns the new figure.

    Raises:
        ImportError: if ipywidgets (or the plotting library of ``backend``) is not
            installed.
        ValueError: for an invalid option (such as a projection other than
            ``"equirectangular"`` with the plotly backend).

    Examples:
        >>> import matplotlib
        >>> matplotlib.use("Agg")
        >>> from polyharmonics.widgets import explore
        >>> widget = explore(4, n=3, m=-2, resolution=12)
        >>> widget.figure.axes[0].get_title()
        '$Y_{3}^{-2}$'
        >>> fig = widget.update(n=4, m=4, part="phase", geometry="map")
        >>> fig.axes[0].get_title(), fig.axes[0].name
        ('$Y_{4}^{4}$', 'mollweide')
        >>> widget.controls["m"].min, widget.controls["m"].max
        (-4, 4)
        >>> widget  # displays the explorer in a notebook  # doctest: +SKIP
    """
    L_ = as_degree(L)
    n_ = min(as_degree(n), L_)
    m_ = max(-n_, min(n_, as_int(m, "m")))
    part_ = _choice(part, "part", PARTS)
    real_ = check_real(real)
    if real_ and part_ == "imag":
        part_ = "real"
    geometry_ = _choice(geometry, "geometry", GEOMETRIES)
    backend_ = _choice(backend, "backend", BACKENDS)
    projection_ = _projection(projection, backend_)
    if backend_ == "plotly" and projection_ != "equirectangular":
        # The geometry menu offers "map", which plotly could never draw.
        raise ValueError(
            "the plotly backend draws maps only with projection='equirectangular', "
            f"got {projection_!r}"
        )
    res = _resolution(resolution)
    csphase = check_csphase(csphase)
    normalization = check_normalization(normalization)

    widgets = _require("ipywidgets", "jupyter")
    ipython = _require("IPython", "jupyter")
    display = _require("IPython.display", "jupyter").display
    # Fail now, not inside a callback, if the plotting library is missing.
    if backend_ == "plotly":
        _require("plotly.graph_objects", "plotly")
    else:
        _pyplot()

    controls: dict[str, Any] = {
        "n": widgets.IntSlider(value=n_, min=0, max=L_, description="n"),
        "m": widgets.IntSlider(value=m_, min=-n_, max=n_, description="m"),
        "part": widgets.Dropdown(options=list(PARTS), value=part_, description="part"),
        "real": widgets.Checkbox(value=real_, description="real harmonic Sₙᵐ"),
        "geometry": widgets.Dropdown(
            options=list(GEOMETRIES), value=geometry_, description="geometry"
        ),
    }
    output = widgets.Output()
    box = widgets.VBox(
        [
            widgets.HBox([controls["n"], controls["m"]]),
            widgets.HBox([controls["part"], controls["geometry"], controls["real"]]),
            output,
        ]
    )
    state = {"busy": False}

    def sync() -> None:
        """Keep |m| <= n and no imaginary part of a real harmonic."""
        degree = controls["n"].value
        order = controls["m"]
        if degree >= order.max:
            order.max = degree
            order.min = -degree
        else:
            order.min = -degree
            order.max = degree
        if controls["real"].value and controls["part"].value == "imag":
            controls["part"].value = "real"

    def show(item: object) -> None:
        """Replace the content of the output by ``item`` (a figure or a message)."""
        if ipython.get_ipython() is None:
            # Outside IPython the output widget cannot capture anything: clearing it
            # and display() would print escape codes and reprs to stdout.
            if isinstance(item, str):
                print(item)
            return
        with output:
            output.clear_output(wait=True)
            if isinstance(item, str):
                print(item)
            else:
                display(item)

    def redraw() -> Any:
        previous = getattr(box, "figure", None)
        try:
            fig = plot_spherical_harmonic(
                controls["n"].value,
                controls["m"].value,
                real=controls["real"].value,
                part=controls["part"].value,
                geometry=controls["geometry"].value,
                projection=projection_,
                backend=backend_,
                resolution=res,
                cmap=cmap,
                csphase=csphase,
                normalization=normalization,
            )
        except (ValueError, TypeError) as exc:
            show(f"Cannot draw this harmonic: {exc}")
            return previous
        show(fig)
        if backend_ == "matplotlib":
            # The figure has been rendered into the output; free pyplot's reference.
            _pyplot().close(fig)
        box.figure = fig
        return fig

    def on_change(_change: object = None) -> None:
        if state["busy"]:
            return
        state["busy"] = True
        try:
            sync()
        finally:
            state["busy"] = False
        redraw()

    def update(**changes: Any) -> Any:
        unknown = set(changes) - set(_CONTROLS)
        if unknown:
            raise TypeError(
                f"unknown control(s) {', '.join(sorted(unknown))}; use "
                + ", ".join(_CONTROLS)
            )
        values = _validated(changes)
        state["busy"] = True
        try:
            for name in _CONTROLS:  # n before m, real before part
                if name in values:
                    controls[name].value = values[name]
                    sync()
        finally:
            state["busy"] = False
        return redraw()

    def _validated(changes: dict[str, Any]) -> dict[str, Any]:
        """Check every change before any control is touched."""
        values: dict[str, Any] = {}
        if "n" in changes:
            values["n"] = as_degree(changes["n"])
            if values["n"] > L_:
                raise ValueError(
                    f"n must be between 0 and L={L_} (the range of the slider), "
                    f"got {values['n']}"
                )
        degree = values.get("n", controls["n"].value)
        if "m" in changes:
            values["m"] = as_int(changes["m"], "m")
            if abs(values["m"]) > degree:
                raise ValueError(
                    f"the order must satisfy |m| <= n, got n={degree}, m={values['m']}"
                )
        if "real" in changes:
            values["real"] = check_real(changes["real"])
        if "part" in changes:
            values["part"] = _choice(changes["part"], "part", PARTS)
            if values["part"] == "imag" and values.get("real", controls["real"].value):
                raise ValueError(
                    "a real spherical harmonic has no imaginary part: use real=False "
                    "to draw Im Y"
                )
        if "geometry" in changes:
            values["geometry"] = _choice(changes["geometry"], "geometry", GEOMETRIES)
        return values

    for control in controls.values():
        control.observe(on_change, names="value")
    box.controls = controls
    box.output = output
    box.figure = None
    box.update = update
    redraw()
    return box
