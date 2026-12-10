# Plotting and widgets

`polyharmonics.plotting` draws Legendre functions and spherical harmonics with matplotlib
(the `plot` extra) or plotly (`backend="plotly"`, the `plotly` extra). The values come
from the library's own functions, so the plots follow its conventions. No function calls
`plt.show()`: each returns the figure (or the animation) to show, save or embed. The
[gallery](../gallery.md) shows the results with the code that drew them.

## Curves

`plot_legendre` plots Legendre polynomials (a degree or a list of degrees) or associated
Legendre functions (a list of `(n, m)` pairs), against $x$ or, with `polar=True`, against
$\theta$:

```python
>>> import matplotlib
>>> matplotlib.use("Agg")
>>> import matplotlib.pyplot as plt
>>> from polyharmonics import plot_legendre
>>> fig = plot_legendre([1, 2, 3])
>>> [line.get_label() for line in fig.axes[0].get_lines()]
['$P_{1}(x)$', '$P_{2}(x)$', '$P_{3}(x)$']
>>> fig = plot_legendre([(2, 1), (3, -2)], polar=True)
>>> plt.close("all")

```

## Spherical harmonics

`plot_spherical_harmonic(n, m)` draws $Y_n^m$ (or $S_n^m$ with `real=True`). Three
options choose what is drawn and how:

- `part`: `"real"`, `"imag"`, `"abs"`, `"abs2"` or `"phase"` (with a cyclic colormap,
  darker where $|Y|$ is small).
- `geometry`: `"radius"` (the classic lobes, distance to the origin $=$ the absolute
  value of the drawn quantity), `"sphere"` (the unit sphere colored by it) or `"map"`.
- `projection` (maps): `"mollweide"`, `"hammer"` or `"equirectangular"`.

```python
>>> from polyharmonics import plot_map, plot_pyramid, plot_spherical_harmonic
>>> fig = plot_spherical_harmonic(2, 1, resolution=20)
>>> fig.axes[0].get_title()
'$Y_{2}^{1}$'
>>> fig = plot_spherical_harmonic(3, -2, real=True, geometry="map", resolution=20)
>>> fig.axes[0].name
'mollweide'
>>> fig = plot_pyramid(2, resolution=8)     # all the harmonics with n <= 2
>>> len(fig.axes)
9
>>> plt.close("all")

```

With plotly the figure is interactive and can be saved as a standalone HTML page:

```python
>>> fig = plot_spherical_harmonic(2, 2, backend="plotly")  # doctest: +SKIP
>>> fig.write_html("Y22.html")                             # doctest: +SKIP

```

`plot_map` is the shortcut for maps, and `.plot()` exists on `SHCoeffs` and on the
[objects](objects.md).

## Animations

`animate(n, m)` returns a matplotlib `FuncAnimation`: `kind="rotation"` turns the
figure, `kind="phase"` shows $\operatorname{Re}[Y_n^m e^{-i\omega t}]$. With `path=`
the animation is saved, as a GIF (Pillow, always available with matplotlib) or, with
ffmpeg, as MP4:

```python
>>> import pathlib, tempfile
>>> from polyharmonics import animate
>>> with tempfile.TemporaryDirectory() as folder:
...     path = pathlib.Path(folder) / "y21.gif"
...     anim = animate(2, 1, kind="phase", frames=4, resolution=10, path=path)
...     path.stat().st_size > 0
True
>>> plt.close("all")

```

## The notebook explorer

`polyharmonics.widgets.explore(L)` (the `jupyter` extra) shows a spherical harmonic with
sliders for $n$ and $m$ and menus for the part, geometry and projection. In a notebook,
the returned widget displays itself:

```python
>>> from polyharmonics.widgets import explore
>>> widget = explore(4, n=3, m=-2, resolution=12)
>>> widget.figure.axes[0].get_title()
'$Y_{3}^{-2}$'
>>> widget.controls["m"].min, widget.controls["m"].max     # |m| <= n
(-3, 3)
>>> plt.close("all")

```

## From the command line

`plot2d`, `plotsh` (with `--pyramid L`, `--map` and `--html`), `plotvsh` (vector
harmonics), `plotdisk` (Zernike polynomials) and `animate` draw the same figures; see
the [command line](../cli/index.md#plots).
