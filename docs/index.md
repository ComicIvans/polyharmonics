# polyharmonics

**Orthogonal polynomials on the unit sphere, exact and fast.**

polyharmonics computes Legendre polynomials $P_n(x)$, associated Legendre functions
$P_n^m(x)$ and complex and real spherical harmonics $Y_n^m(\theta, \varphi)$ and
$S_n^m(\theta, \varphi)$:

- as **exact symbolic expressions** ([SymPy](https://www.sympy.org/)), in Cartesian ($x$)
  or polar ($\theta$) form;
- as **fast, accurate numbers** ([NumPy](https://numpy.org/)) for scalars or whole
  arrays. Stable recurrences with an extended exponent keep about 14 correct digits for
  any degree, even for high orders near the poles;
- in **arbitrary precision** (mpmath) or **exactly** at exact points (SymPy numbers).

Around them the library offers related families of functions, quadrature and expansions on
the sphere, coupling coefficients and rotations, solved physics problems, export to LaTeX
and source code, plots, a self-check, and a command line interface.

```python
>>> from polyharmonics import legendre, associated_legendre, spherical_harmonic
>>> legendre(3)
5*x**3/2 - 3*x/2
>>> associated_legendre(2, 1, polar=True)
3*sin(θ)*cos(θ)
>>> spherical_harmonic(1, 1)
sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))
>>> legendre(100, at=0.5)
-0.0605180259618612

```

<div class="grid cards" markdown>

- :material-rocket-launch: **[Getting started](getting-started.md)**: install the
  package and evaluate your first harmonics.
- :material-book-open-variant: **[User guide](guide/index.md)**: one page per area of
  the library, with examples you can run.
- :material-scale-balance: **[Conventions](conventions.md)**: phases, normalizations,
  real harmonics and the exact relations with SciPy, SymPy, mpmath and pyshtools.
- :material-function-variant: **[Mathematical background](background.md)**: definitions,
  recurrences and why the numerics are stable.
- :material-image-multiple: **[Gallery](gallery.md)**: pictures of harmonics, orbitals
  and multipoles, with the code that drew them.
- :material-console: **[Command line](cli/index.md)**: print, plot, export and benchmark
  from a terminal.
- :material-api: **[API reference](reference/index.md)**: every public function, generated
  from the docstrings.

</div>

## Installation

polyharmonics needs Python 3.11 or newer. The library itself only depends on NumPy and
SymPy:

```bash
pip install polyharmonics
```

Optional features import their dependencies only when they are used. A missing one
raises an `ImportError` that names the extra to install:

| Extra       | Installs                       | Needed for                                                         |
| ----------- | ------------------------------ | ------------------------------------------------------------------ |
| `cli`       | Typer, Rich, Matplotlib, SciPy | the `polyharmonics` command                                        |
| `scipy`     | SciPy ≥ 1.15                   | comparisons with `scipy.special`, Lebedev rules above order 31     |
| `plot`      | Matplotlib                     | `polyharmonics.plotting`, `SHCoeffs.plot`, `.plot()` of objects    |
| `plotly`    | Plotly                         | interactive plots (`backend="plotly"`)                             |
| `jupyter`   | ipywidgets, Matplotlib         | the notebook explorer `polyharmonics.widgets.explore`              |
| `cache`     | platformdirs                   | the standard directory of the [disk cache](guide/cache.md)         |
| `array-api` | array-api-compat               | detecting PyTorch, JAX, CuPy... arrays in the `*_all` functions    |
| `pandas`    | pandas                         | `expression_dataframe` and `value_dataframe`                       |
| `all`       | all of the above               |                                                                    |

```bash
pip install "polyharmonics[cli]"         # the command line
pip install "polyharmonics[plot,plotly]" # static and interactive plots
pip install "polyharmonics[all]"         # everything
```

## Conventions in one paragraph

$P_n^m$ has **no Condon-Shortley phase** ($P_1^1(x) = +\sqrt{1-x^2}$), the spherical
harmonics are **orthonormal** and satisfy $Y_n^{-m} = (-1)^m\,\overline{Y_n^m}$, angles are
in radians with $\theta$ the polar angle (colatitude) and $\varphi$ the azimuth, and the real
harmonics are $S_n^m = \sqrt2\,\operatorname{Re} Y_n^m$ ($m > 0$), $Y_n^0$ and
$\sqrt2\,\operatorname{Im} Y_n^{|m|}$ ($m < 0$). SciPy, SymPy and mpmath include the phase,
so their values are $(-1)^m$ times ours. `csphase=True` and `normalization=` select other
conventions; the [Conventions](conventions.md) page has the details.

## Citation

```bibtex
@misc{polyharmonics,
  author = {Iván Salido Cobo},
  title = {Polyharmonics: Orthogonal polynomials on the unit sphere},
  year = {2024},
  publisher = {GitHub},
  journal = {GitHub repository},
  howpublished = {\url{https://github.com/ComicIvans/polyharmonics}}
}
```

polyharmonics is released under the BSD-3-Clause license.
