# Polyharmonics

<div align="center">

[![PyPI](https://img.shields.io/pypi/v/polyharmonics)](https://pypi.org/project/polyharmonics/)
[![Python Version](https://img.shields.io/pypi/pyversions/polyharmonics.svg)](https://pypi.org/project/polyharmonics/)
[![build](https://github.com/ComicIvans/polyharmonics/actions/workflows/build.yml/badge.svg)](https://github.com/ComicIvans/polyharmonics/actions/workflows/build.yml)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![Security: bandit](https://img.shields.io/badge/security-bandit-green.svg)](https://github.com/PyCQA/bandit)
[![Pre-commit](https://img.shields.io/badge/pre--commit-enabled-brightgreen?logo=pre-commit&logoColor=white)](https://github.com/ComicIvans/polyharmonics/blob/main/.pre-commit-config.yaml)
[![Semantic Versions](https://img.shields.io/badge/%20%20%F0%9F%93%A6%F0%9F%9A%80-semantic--versions-e10079.svg)](https://github.com/ComicIvans/polyharmonics/releases)
[![License](https://img.shields.io/github/license/ComicIvans/polyharmonics)](https://github.com/ComicIvans/polyharmonics/blob/main/LICENSE)

Orthogonal polynomials on the unit sphere.

</div>

Polyharmonics computes **Legendre polynomials** `Pₙ(x)`, **associated Legendre functions**
`Pₙᵐ(x)` and **spherical harmonics** `Yₙᵐ(θ, φ)`:

- as exact symbolic expressions ([SymPy](https://www.sympy.org/)), in Cartesian (`x`) or
  polar (`θ`) form;
- as fast, accurate numeric values ([NumPy](https://numpy.org/)) for numbers or whole arrays,
  using stable recurrences that stay accurate to about 1e-14 for high degrees. The
  recurrences carry an extended exponent, so spherical harmonics are accurate even for
  very high orders near the poles, and an unnormalized `Pₙᵐ` with a large order only
  overflows (to `inf`) when its true value is beyond the floating-point range.

It also has an optional command line interface to print, plot and benchmark the functions.

## Installation

Polyharmonics needs Python 3.11 or newer.

The library only depends on NumPy and SymPy:

```bash
pip install polyharmonics
```

The `polyharmonics` command (CLI, plots and benchmarks) needs extra dependencies (Typer,
Rich, Matplotlib and SciPy). Install them with the `cli` extra:

```bash
pip install "polyharmonics[cli]"
```

Without the extra, the `polyharmonics` command exits with code 1 and prints the line above.

## Library usage

The three public functions are `legendre(n, *, polar=False, eval=None)`,
`associated_legendre(n, m, *, polar=False, eval=None)` and
`spherical_harmonic(n, m, th=None, phi=None)`. `polar` and `eval` are keyword-only.

### Symbolic expressions

Without `eval` (or without angles for `spherical_harmonic`) you get a SymPy expression:

```python
>>> from polyharmonics import legendre, associated_legendre, spherical_harmonic
>>> legendre(3)
5*x**3/2 - 3*x/2
>>> associated_legendre(2, 1)
3*x*sqrt(1 - x**2)
>>> associated_legendre(3, -2)
-x**3/8 + x/8
>>> legendre(2, polar=True)
3*cos(θ)**2/2 - 1/2
>>> associated_legendre(2, 1, polar=True)
3*sin(2*θ)/2
>>> spherical_harmonic(1, 1)
sqrt(6)*exp(I*φ)*sin(θ)/(4*sqrt(pi))

```

### Numeric values

With `eval`, a real number gives a Python `float` and an array-like gives a NumPy array of
the same shape. `spherical_harmonic` returns `complex` values or a complex array.

```python
>>> import numpy as np
>>> legendre(3, eval=0.5)
-0.4375
>>> legendre(100, eval=0.5)
-0.0605180259618612
>>> legendre(2, eval=[0.0, 0.5, 1.0])
array([-0.5  , -0.125,  1.   ])
>>> associated_legendre(2, 1, eval=[-0.5, 0.5])
array([-1.29903811,  1.29903811])

```

With `polar=True`, `eval` is the polar angle θ in radians (`x = cos θ`):

```python
>>> associated_legendre(2, 1, polar=True, eval=np.pi / 3)
1.2990381056766582
>>> spherical_harmonic(2, 1, th=np.pi / 3, phi=np.pi / 4)
(0.23654367393939008+0.23654367393939008j)

```

The two angles of `spherical_harmonic` are broadcast against each other, so a grid is
easy to build. For example, a numerical check that `Y₃²` is normalized on the sphere:

```python
>>> N = 200
>>> theta = (np.arange(N) + 0.5) * np.pi / N        # 200 polar angles
>>> phi = (np.arange(2 * N) + 0.5) * np.pi / N      # 400 azimuths
>>> Y = spherical_harmonic(3, 2, th=theta[:, None], phi=phi[None, :])
>>> Y.shape, Y.dtype
((200, 400), dtype('complex128'))
>>> dA = np.sin(theta)[:, None] * (np.pi / N) ** 2
>>> round(float(np.sum(np.abs(Y) ** 2 * dA)), 6)
1.0

```

### Symbols and cache

The SymPy symbols used in the expressions are available as `polyharmonics.symbols.x`,
`polyharmonics.symbols.th` (θ) and `polyharmonics.symbols.phi` (φ), also re-exported as
`polyharmonics.x`, `polyharmonics.th` and `polyharmonics.phi`. Use them to substitute values
or to manipulate the expressions:

```python
>>> from polyharmonics.symbols import x, th
>>> legendre(2).subs(x, 1)
1
>>> associated_legendre(2, 1, polar=True).subs(th, 0)
0

```

The symbolic methods cache intermediate expressions to speed up later calls. Numeric
evaluation never uses this cache. Free the memory with:

```python
>>> import polyharmonics
>>> polyharmonics.clear_cache()

```

### Input validation

- `n` must be a non-negative integer (Python or NumPy integer). Floats, bools and strings
  raise `TypeError`, and a negative `n` raises `ValueError`.
- `m` can be any integer. If `|m| > n` the result is `0` (symbolic) or zeros (numeric).
- `eval`, `th` and `phi` must be real numbers or array-likes of real numbers (`TypeError`
  otherwise).
- Without `polar`, `associated_legendre` requires `eval` in `[-1, 1]` when `m != 0`
  (`ValueError`). Use `polar=True` to pass angles.
- `spherical_harmonic` needs both `th` and `phi` or neither of them, and their shapes must
  be broadcastable (`ValueError` otherwise).

```python
>>> associated_legendre(2, 3)
0
>>> associated_legendre(2, 1, eval=1.5)
Traceback (most recent call last):
  ...
ValueError: eval must lie in [-1, 1] when m != 0 (use polar=True to pass angles)

```

## Conventions

The functions are defined as follows (n is the degree, m the order):

```text
Pₙᵐ(x)    = (1 − x²)^(m/2) · dᵐ/dxᵐ Pₙ(x)                         for m ≥ 0
Pₙ⁻ᵐ(x)   = (−1)ᵐ · (n − m)!/(n + m)! · Pₙᵐ(x)
Yₙᵐ(θ, φ) = √( (2n + 1)/(4π) · (n − m)!/(n + m)! ) · Pₙᵐ(cos θ) · e^(imφ)
```

- **No Condon–Shortley phase.** `Pₙᵐ` does not include the factor `(−1)ᵐ`, so for example
  `P₁¹(x) = +√(1 − x²)`. SciPy and many physics texts include it, so their values differ
  from ours by `(−1)ᵐ` (for every m, also negative ones).
- **Spherical harmonics are orthonormal** on the unit sphere and satisfy
  `Yₙ⁻ᵐ = (−1)ᵐ · conj(Yₙᵐ)`.
- **Angles are in radians.** `θ` is the polar angle (colatitude, from the +z axis,
  normally in `[0, π]`) and `φ` is the azimuth (normally in `[0, 2π)`). Latitudes must be
  converted first (`θ = π/2 − latitude`).
- **Polar mode.** With `polar=True`, `x = cos θ` and `√(1 − x²)` is taken as `sin θ` with
  its sign, so the symbolic and numeric results agree for every real θ, also outside
  `[0, π]`.
- **Zero outside the range.** `Pₙᵐ = Yₙᵐ = 0` when `|m| > n`.
- **Domain.** In Cartesian form `Pₙ(x)` and `Pₙ⁰(x)` accept any real `x` (they are
  polynomials); `Pₙᵐ(x)` with `m ≠ 0` needs `x` in `[-1, 1]`.

To compare with SciPy (`scipy.special.lpmv`, and `scipy.special.sph_harm_y`, available since
SciPy 1.15), multiply SciPy's value by `(−1)ᵐ`. Note that `sph_harm_y` takes
`(n, m, θ, φ)` in the same order as `spherical_harmonic`, whereas the legacy
`scipy.special.sph_harm(m, n, φ, θ)` (not available in recent SciPy releases) took the order
and the angles the other way round. The following check needs SciPy installed (it comes
with the `cli` extra):

```python
>>> from scipy.special import lpmv, sph_harm_y
>>> n, m = 3, 1
>>> bool(np.isclose(associated_legendre(n, m, eval=0.4), (-1) ** m * lpmv(m, n, 0.4)))
True
>>> bool(np.isclose(spherical_harmonic(n, m, th=0.7, phi=1.9),
...                 (-1) ** m * sph_harm_y(n, m, 0.7, 1.9)))
True

```

## Command line interface

Install the `cli` extra first (`pip install "polyharmonics[cli]"`). Run
`polyharmonics --help`, or `polyharmonics COMMAND --help` for the options of a command.
`python -m polyharmonics` works as well.

| Command                         | What it does                                                    |
| ------------------------------- | --------------------------------------------------------------- |
| `legendre DEGREE`               | Print Legendre polynomial(s) `Pₙ(x)`                            |
| `associated-legendre N:M`       | Print associated Legendre function(s) `Pₙᵐ(x)`                  |
| `spherical-harmonic N:M`        | Print orthonormal complex spherical harmonic(s) `Yₙᵐ(θ, φ)`     |
| `plot2d`                        | Plot Legendre polynomials and associated Legendre functions     |
| `plotsh N:M`                    | Plot spherical harmonics in 3D                                  |
| `plotbench PATH`                | Plot the results of a benchmark saved with `--csv`              |
| `benchmark legendre DEGREE`     | Benchmark the methods that calculate `P₀, …, P_N`               |
| `benchmark associated-legendre N:M` | Benchmark the methods that calculate `Pₙᵐ`                  |
| `benchmark spherical-harmonic N:M`  | Benchmark the calculation of `Yₙᵐ`                          |

`DEGREE` is an integer or a comma-separated list of integers (`2` or `0,1,5`), and `N:M` is
a pair or a comma-separated list of pairs (`2:1` or `2:1,3:-2`). Results are printed to
standard output and messages to standard error. Invalid arguments exit with code 2.

### Printing functions

The print commands accept `--latex/-l` (LaTeX output), `--eval` (evaluate at the given
points), `--color/-c` and `--time/-t` (show the calculation time). `legendre` and
`associated-legendre` also accept `--polar/-p`.

```console
$ polyharmonics legendre 0,1,2
P₀(x) =
  1

P₁(x) =
  x

P₂(x) =
     2
  3⋅x    1
  ──── - ─
   2     2

$ polyharmonics legendre 3 --eval 0.5
P₃(0.5) = -0.4375
$ polyharmonics legendre 2 --polar --latex
P_{2}(\cos\theta) = \frac{3 \cos^{2}{\left(\theta \right)}}{2} - \frac{1}{2}
```

```console
$ polyharmonics associated-legendre 2:1,3:-2
P₂¹(x) =
         ________
        ╱      2
  3⋅x⋅╲╱  1 - x

P₃⁻²(x) =
     3
    x    x
  - ── + ─
    8    8

$ polyharmonics associated-legendre 2:1 --eval 0.5,1
P₂¹(0.5) = 1.2990381056766578
P₂¹(1.0) = 0.0
$ polyharmonics associated-legendre 2:1 --polar --eval 0.7
P₂¹(cos(0.7)) = 1.47817459498269
```

For `spherical-harmonic`, `--eval` takes `THETA:PHI` pairs (polar angle and azimuth, in
radians):

```console
$ polyharmonics spherical-harmonic 1:1
Y₁¹(θ, φ) =
      ⅈ⋅φ
  √6⋅ℯ   ⋅sin(θ)
  ──────────────
       4⋅√π

$ polyharmonics spherical-harmonic 2:1 --eval 1.0472:0.7854
Y₂¹(1.0472, 0.7854) = (0.23654257064158896+0.23654343951256238j)
$ polyharmonics spherical-harmonic 2:-1 --latex
Y_{2}^{-1}(\theta, \varphi) = - \frac{\sqrt{30} e^{- i \varphi} \sin{\left(2 \theta \right)}}{8 \sqrt{\pi}}
```

Non-ASCII output never crashes the command: when the output is redirected or piped to a
stream that is not UTF-8 (common on Windows) it is written as UTF-8, and a terminal that
cannot show some characters gets replacement characters and ASCII names instead.

### Plots

All plot commands open a window by default. With `--save/-o FILE` the figure is saved
instead (the format comes from the extension, `.png` if missing) and only shown if
`--show` is also given. An existing file is not overwritten unless `--force/-f` is given.

`plot2d` plots Legendre polynomials (`-l/--legendre DEGREE`) and associated Legendre
functions (`-a/--associated-legendre N:M`) in the same figure. Other options: `--title`,
`--xlim MIN,MAX`, `--ylim MIN,MAX`, `--eq-axes`, `--center-axes`, `--grid` and
`--polar/-p` (plot against θ in `[0, π]`).

```console
$ polyharmonics plot2d -l 0,1,2,3 -a 2:1,3:-2 --grid --ylim -2,2 -o legendre.png
Figure saved to /path/to/legendre.png
$ polyharmonics plot2d -a 2:1,3:2 --polar --center-axes -o polar.png
Figure saved to /path/to/polar.png
```

`plotsh` draws spherical harmonics in 3D: the distance to the origin is `|Re Yₙᵐ(θ, φ)|`
and the color is `Re Yₙᵐ(θ, φ)`. `--resolution` sets the number of points per angle
(default 100).

```console
$ polyharmonics plotsh 2:1,3:-2 -o harmonics.png
Figure saved to /path/to/harmonics.png
```

### Benchmarks

The `benchmark` commands time the different methods implemented in the package for each
requested degree (and order): for `legendre` and `associated-legendre`, the definition,
the recursions with and without cached intermediate results, the explicit expression or
the alternative recursion, and the public function; for `spherical-harmonic`, the public
function.

- Each calculation runs in a separate worker process. A calculation slower than
  `--max-time` seconds (default 60) is stopped and shown as `TIMEOUT`, and larger cases
  are then `SKIPPED` for that method. A calculation that fails is shown as `ERROR` and the
  command exits with code 1.
- `--eval` evaluates the functions at a point (`X` for `legendre`, `X` in `[-1, 1]` for
  `associated-legendre`, a single `THETA:PHI` pair for `spherical-harmonic`). Without it
  the symbolic expressions are timed.
- `--repeat K` runs every calculation K times and keeps the best time.
- `--check` (needs `--eval`) compares every value with SciPy, using SciPy's convention
  converted with `(−1)ᵐ`, and exits with code 1 if any error
  `|value − scipy| / max(|scipy|, 1)` is larger than `--rtol` (default `1e-9`).
- `--csv PATH` also saves the results (`.csv` is added if missing). An existing file is
  not overwritten unless `--force/-f` is given. `--plot` plots the results.

```bash
# Each command prints a table of times and, with --check, a table of errors against SciPy
polyharmonics benchmark associated-legendre 3:-2,2:1,4:3 --eval 0.3 --check
polyharmonics benchmark spherical-harmonic 2:1,4:-3 --eval 1.0:0.5 --check
polyharmonics benchmark legendre 10,20,40 --eval 0.5 --check --max-time 30 --csv leg_bench
```

The last command prints the times in seconds (they depend on your machine) and the errors
against SciPy, and saves `leg_bench.csv`. In this run the definition took longer than
30 seconds for N = 20, and the expanded symbolic polynomials lose accuracy for high degrees, unlike
the numeric recurrences used by `legendre()`:

```text
                                              Evaluation of Legendre polynomials at x = 0.5
┌────┬───────────────────────┬────────────────────────┬──────────────────────┬───────────────────────┬─────────────────────┬────────────┐
│  N │ Definition w/ storage │ Definition w/o storage │ Recursion w/ storage │ Recursion w/o storage │ Explicit expression │ legendre() │
├────┼───────────────────────┼────────────────────────┼──────────────────────┼───────────────────────┼─────────────────────┼────────────┤
│ 10 │              3.071742 │               5.352637 │             0.109406 │              0.000418 │            0.052839 │   0.000429 │
│ 20 │               TIMEOUT │                TIMEOUT │             0.534544 │              0.000968 │            0.412290 │   0.001141 │
│ 40 │               SKIPPED │                SKIPPED │             2.002710 │              0.003394 │            1.280638 │   0.003455 │
└────┴───────────────────────┴────────────────────────┴──────────────────────┴───────────────────────┴─────────────────────┴────────────┘
                                                  Error against SciPy (tolerance 1e-09)
┌────┬───────────────────────┬────────────────────────┬──────────────────────┬───────────────────────┬─────────────────────┬────────────┐
│  N │ Definition w/ storage │ Definition w/o storage │ Recursion w/ storage │ Recursion w/o storage │ Explicit expression │ legendre() │
├────┼───────────────────────┼────────────────────────┼──────────────────────┼───────────────────────┼─────────────────────┼────────────┤
│ 10 │               2.8e-17 │                2.8e-17 │              2.8e-17 │               2.8e-17 │             2.8e-17 │    2.8e-17 │
│ 20 │                     - │                      - │              0.0e+00 │               0.0e+00 │             0.0e+00 │    0.0e+00 │
│ 40 │                     - │                      - │              6.5e-10 │               4.2e-17 │             6.5e-10 │    4.2e-17 │
└────┴───────────────────────┴────────────────────────┴──────────────────────┴───────────────────────┴─────────────────────┴────────────┘
Results saved to /path/to/leg_bench.csv
```

The CSV file has an ASCII header that starts with the columns `kind`, `eval`, `n` (and
`m`), followed by one column per method. Each cell holds a time in seconds or `TIMEOUT`,
`SKIPPED` or `ERROR`. `plotbench` plots such a file (`--log` for a logarithmic time axis,
plus the same `--save`, `--force` and `--show` options as the other plot commands). It also
reads the CSV files written by polyharmonics 0.8.

```console
$ polyharmonics plotbench leg_bench.csv --log -o leg_bench.png
Figure saved to /path/to/leg_bench.png
```

## Development

You need Python 3.11 or newer and [Poetry](https://python-poetry.org/) 2.2 or newer. The
[`Makefile`](https://github.com/ComicIvans/polyharmonics/blob/main/Makefile) wraps the usual
commands (`make help` lists all the targets):

```bash
make install             # poetry install --all-extras --with dev
make pre-commit-install  # install the git pre-commit hooks
make formatting          # format and auto-fix the code with ruff
make check-codestyle     # check formatting and lint rules with ruff (no changes)
make lint                # ruff + mypy + bandit
make test                # tests and doctests with coverage
make check               # everything CI runs: lint + test
make build               # build the sdist and the wheel into dist/
```

Without `make`, run the commands directly, for example `poetry install --all-extras --with
dev` and `poetry run pytest`. See
[CONTRIBUTING.md](https://github.com/ComicIvans/polyharmonics/blob/main/CONTRIBUTING.md) for
details.

## Releases

The changes of each version are listed in
[CHANGELOG.md](https://github.com/ComicIvans/polyharmonics/blob/main/CHANGELOG.md) and on the
[GitHub Releases](https://github.com/ComicIvans/polyharmonics/releases) page. The project
follows [Semantic Versioning](https://semver.org/). Release notes are drafted by
[Release Drafter](https://github.com/release-drafter/release-drafter) from the labels of
the merged pull requests (see
[`.github/release-drafter.yml`](https://github.com/ComicIvans/polyharmonics/blob/main/.github/release-drafter.yml)).

## License

This project uses the `BSD-3-Clause` license. See
[LICENSE](https://github.com/ComicIvans/polyharmonics/blob/main/LICENSE) for more details.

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

## Credits [![🚀 Your next Python package needs a bleeding-edge project structure.](https://img.shields.io/badge/python--package--template-%F0%9F%9A%80-brightgreen)](https://github.com/Undertone0809/python-package-template)

This project was generated with [`python-package-template`](https://github.com/Undertone0809/python-package-template).
