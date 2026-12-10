# Command line

The `polyharmonics` command prints, evaluates, tabulates, exports and plots the functions
of the library without writing Python. It needs the `cli` extra:

```bash
pip install "polyharmonics[cli]"
polyharmonics --help
polyharmonics legendre --help
```

`python -m polyharmonics` runs the same application. This page is an overview with
examples; the [command reference](reference.md), generated from the application itself,
lists every option of every command, and [Benchmarks](benchmark.md) covers the
`benchmark` and `report` commands.

## Arguments

Commands that take a degree accept a single value, a comma-separated list or a range
(both ends included):

| Syntax | Meaning |
| --- | --- |
| `3`, `0,2,5` | degrees 3; 0, 2 and 5 |
| `0..10` | degrees 0 to 10 |
| `2:1`, `2:1,3:-2` | the pair $(n, m) = (2, 1)$; a list of pairs |
| `0..3:1`, `4:-2..2` | ranges on either side of a pair |
| `3:*` | every order of degree 3, $m = -3, \dots, 3$ |
| `n=0..3` | every pair with $0 \le n \le 3$ |

Pairs produced by a range with $|m| > n$ (functions that are identically zero) are
dropped. Evaluation points are given with `--at`: numbers for the Legendre functions
(`--at 0.5` or `--at 0,0.5,1`), and pairs `THETA:PHI` in radians for the harmonics
(`--at 1.0:0.5`). `--points FILE` reads them from a `.npy`, text or CSV file (`-` reads
standard input). Negative numbers are accepted as arguments (`wigner-3j 1 1 2 1 -1 0`).

## Output

By default expressions are pretty-printed and numbers are printed in full:

```console
$ polyharmonics legendre 3 --at 0.5
P₃(0.5) = -0.4375
$ polyharmonics associated-legendre 2:1 --polar
P₂¹(cos(θ)) =
  3⋅sin(θ)⋅cos(θ)
$ polyharmonics spherical-harmonic 2:1 --at 1.0:0.5
Y₂¹(1.0, 0.5) = (0.30824046493473833+0.16839253346445512j)
$ polyharmonics spherical-harmonic n=0..1 --at 0.5:0 --digits 6
Y₀⁰(0.5, 0.0) = (0.282095+0j)
Y₁⁻¹(0.5, 0.0) = (-0.165639+0j)
Y₁⁰(0.5, 0.0) = (0.428789+0j)
Y₁¹(0.5, 0.0) = (0.165639+0j)
```

`--format` selects `text`, `latex` (also `--latex`), `json` or `csv`, which are easy to
read from other programs:

```console
$ polyharmonics legendre 2,4 --format latex
P_{2}(x) = \frac{3 x^{2}}{2} - \frac{1}{2}
P_{4}(x) = \frac{35 x^{4}}{8} - \frac{15 x^{2}}{4} + \frac{3}{8}
$ polyharmonics legendre 0..2 --at 0.5,1 --format csv
function,n,x,value
P,0,0.5,1.0
P,0,1.0,1.0
P,1,0.5,0.5
P,1,1.0,1.0
P,2,0.5,-0.125
P,2,1.0,1.0
$ polyharmonics associated-legendre 2:1 --at 0.5 --format json
[
  {
    "function": "P",
    "n": 2,
    "m": 1,
    "x": 0.5,
    "value": 1.2990381056766578
  }
]
```

The function commands share the options of the library: `--csphase`, `--normalization`
(`-n`), `--real` (`-r`), `--polar` (`-p`), `--diff 1|2` (derivatives), `--branch-cut 3`,
`--backend numpy|mpmath|sympy` and `--dps`. Redirect the output to keep it
(`polyharmonics legendre 0..5 --at 0.5 --format csv > values.csv`); `table`, `export`,
`accuracy` and `rotate` also take `--output FILE` (`--force` overwrites it), and the plot
commands `-o FILE`.

## Global options

These go before the command name:

- `--version` (`-v`) prints the version.
- `--quiet` (`-q`) silences progress messages, timings and notes on standard error.
- `--cache-dir PATH` uses a [disk cache](../guide/cache.md) of symbolic results in that
  folder, and `--no-cache` disables it even if `POLYHARMONICS_DISK_CACHE` is set.

```console
$ polyharmonics --cache-dir ~/.cache/polyharmonics legendre 200
```

## Commands

### Functions

`legendre`, `associated-legendre`, `spherical-harmonic` and `zonal` print or evaluate the
core functions (see [Core functions](../guide/core.md)).

### Other families

`gegenbauer`, `jacobi`, `spin`, `hyperspherical`, `solid-harmonic`, `harmonic-basis`,
`harmonic-projection`, `zernike` and `zernike-index`:

```console
$ polyharmonics gegenbauer 3 1/2
C₃^(1/2)(x) =
     3
  5⋅x    3⋅x
  ──── - ───
   2      2
$ polyharmonics zernike 4 -2
Z₄⁻²(ρ, φ) =
  ⎛   4      2⎞
  ⎝4⋅ρ  - 3⋅ρ ⎠⋅sin(2⋅φ)
```

### Analysis on the sphere

`quad nodes|bench|orthocheck` (quadrature rules), `expand` (coefficients of a function on
the sphere), `series` (Legendre and Laplace series), `funk-hecke` (eigenvalues of zonal
kernels) and `addition-theorem`:

```console
$ polyharmonics quad nodes 3
            Gauss-Legendre, N = 3
 i │                node │             weight
───┼─────────────────────┼────────────────────
 0 │ -0.7745966692414834 │ 0.5555555555555554
 1 │                 0.0 │ 0.8888888888888888
 2 │  0.7745966692414834 │ 0.5555555555555554
$ polyharmonics expand "cos(th)**2" 2 --symbolic
 n │ m │                     c
───┼───┼───────────────────────
 0 │ 0 │          2*sqrt(pi)/3
 2 │ 0 │ 4*sqrt(5)*sqrt(pi)/15
$ polyharmonics series "Abs(x)" --nmax 4
 n │   a_n
───┼───────
 0 │   1/2
 1 │     0
 2 │   5/8
 3 │     0
 4 │ -3/16
```

### Coupling and rotations

`wigner-3j`, `wigner-6j`, `clebsch-gordan`, `gaunt`, `harmonic-product`,
`legendre-product`, `wigner-d` and `rotate` (rotation of a file of coefficients). Results
are exact unless asked otherwise:

```console
$ polyharmonics wigner-3j 1 1 2 1 -1 0
3j(1 1 2; 1 -1 0) = sqrt(30)/30
$ polyharmonics clebsch-gordan 1 1 1 -1 2 0
<1 1; 1 -1 | 2 0> = sqrt(6)/6
$ polyharmonics gaunt 1 1 2 0 0 0
∫ Y1,0 Y1,0 Y2,0 dΩ = sqrt(5)/(5*sqrt(pi))
```

### Applications

`orbital` (hydrogen-like orbitals) and `multipole` (multipole moments of point charges):

```console
$ polyharmonics orbital 2 1 1 --real
ψ[2,1,1] (2px)(r, θ, φ) =
        -r
        ───
         2
  √2⋅r⋅ℯ   ⋅sin(θ)⋅cos(φ)
  ───────────────────────
           8⋅√π

E_2 = -1/8 hartree
$ polyharmonics multipole --charge 1,0,0,1 --charge -1,0,0,-1 --nmax 1
 n │  m │             q_nm
───┼────┼──────────────────
 0 │  0 │                0
 1 │ -1 │                0
 1 │  0 │ sqrt(3)/sqrt(pi)
 1 │  1 │                0
```

### Tables and export

`table` writes tables of expressions or values (text, Markdown, LaTeX, HTML, CSV, JSON),
and `export` writes LaTeX, MathML or source code in C, Fortran, Julia, Rust or Python:

```console
$ polyharmonics table legendre 3 --format markdown
| n | P_n(x) |
| ---: | :--- |
| 0 | `1` |
| 1 | `x` |
| 2 | `3*x**2/2 - 1/2` |
| 3 | `5*x**3/2 - 3*x/2` |
$ polyharmonics export spherical-harmonic 1:1 --format c
/* Generated by polyharmonics.export.codegen */
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
void ph_Y_1_1(double theta, double phi, double *out_re, double *out_im) {
    const double tmp0 = (1.0/4.0)*sqrt(6)*sin(theta)/sqrt(M_PI);
    *out_re = tmp0*cos(phi);
    *out_im = tmp0*sin(phi);
}
```

### Plots

The plot commands use Matplotlib (included in the `cli` extra); `-o FILE` writes the figure
to a file instead of opening a window, and `plotsh --html` writes an interactive
Plotly figure (`plotly` extra).

- `plot2d`: Legendre polynomials (`-l 1,2,3`) and associated functions (`-a 2:1`).
- `plotsh`: spherical harmonics as 3D lobes, colored spheres or 2D maps (`--map
  mollweide`), and the pyramid of all harmonics up to a degree (`--pyramid L`).
- `plotvsh`: vector spherical harmonics as arrows on the sphere.
- `plotdisk`: Zernike polynomials on the unit disk.
- `animate`: a rotating or phase-cycling harmonic, saved as GIF or MP4.
- `plotbench`: results of the [benchmarks](benchmark.md).

```console
$ polyharmonics plotsh 3:2 --real -o y32.png
Figure saved to /path/to/y32.png
$ polyharmonics plotsh 2:1 --map mollweide -o map.png
$ polyharmonics plotsh --pyramid 3 -o pyramid.png
$ polyharmonics plot2d -l 1,2,3,4 -o legendre.png
$ polyharmonics animate 3:2 --kind phase -o y32.gif
```

The [gallery](../gallery.md) shows what these figures look like.

### Verification, benchmarks and cache

- `selfcheck` checks the mathematical identities of the installed library (exit code 1
  if any fails; attach its output to bug reports).
- `accuracy` measures the error in ulps against an mpmath reference, optionally next to
  SciPy.
- `benchmark` and `report`: see [Benchmarks](benchmark.md).
- `cache info` and `cache clear` inspect and empty the [disk cache](../guide/cache.md).

```console
$ polyharmonics selfcheck --n-max 8 --no-symbolic --quiet
identity                       mode     n_max  max error       tol  time (s)  status
-----------------------------  -------  -----  ---------  --------  --------  ------
legendre_endpoints             numeric      8          0         0      0.01  ok
legendre_recurrence            numeric      8   2.61e-17  1.00e-12      0.00  ok
...
$ polyharmonics accuracy legendre --degrees 10,100 --dps 30
$ polyharmonics cache info
Enabled: no (set POLYHARMONICS_DISK_CACHE=1 or use --cache-dir)
Directory: /home/user/.cache/polyharmonics
Entries: 0 (0 B)
Stale entries (other versions): 0
```

## Shell completion

`polyharmonics --install-completion` installs tab completion for the current shell
(bash, zsh, fish or PowerShell), and `--show-completion` prints the script.
