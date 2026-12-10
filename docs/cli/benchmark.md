# Benchmarks

`polyharmonics benchmark` measures the speed and the accuracy of the library and compares
them with SciPy. Results can be saved with their environment, turned into reports and
compared between two runs, for instance to catch regressions in CI.

## Numeric functions against SciPy

`benchmark numeric` times `legendre`, `associated_legendre`, `spherical_harmonic` and the
`*_all` functions against `scipy.special` (SciPy ≥ 1.15), over ranges of degrees and
numbers of points, and checks their accuracy against an mpmath reference:

```bash
# every function, one P_L^M (single) and every degree up to L in one call (all)
polyharmonics benchmark numeric --L 8,32,128 --points 1000 --mode single,all --repeat 5

# associated Legendre functions only; loop = one call per (n, m); add peak memory
polyharmonics benchmark numeric --fun associated-legendre --L 16,64 --mode all,loop \
    --memory --out results/
```

A small run prints one table per function and mode, followed by the scaling slopes:

```console
$ polyharmonics benchmark numeric --fun legendre --L 4,8 --points 10 --repeat 1 --mode single
                                    legendre, mode single
┌───┬────────┬────────────────────────┬───────────────────────┬────────────────┬───────────────┬──────────────────┐
│ L │ points │ polyharmonics time (s) │ polyharmonics max ulp │ scipy time (s) │ scipy max ulp │ speedup vs scipy │
├───┼────────┼────────────────────────┼───────────────────────┼────────────────┼───────────────┼──────────────────┤
│ 4 │     10 │              2.043e-04 │                   3.1 │      1.465e-04 │           7.1 │            0.72x │
│ 8 │     10 │              1.351e-04 │                   8.4 │      7.920e-05 │           4.4 │            0.59x │
└───┴────────┴────────────────────────┴───────────────────────┴────────────────┴───────────────┴──────────────────┘
```

(Tiny cases like this one only measure the call overhead; use hundreds of points and
larger degrees for meaningful timings.)

### Modes

| Mode | What is timed | Expected slope for $P_n$ | for $P_n^m$, $Y_n^m$ |
| --- | --- | --- | --- |
| `single` | one function $(L, M)$ | 1 | 1 |
| `all` | every degree (and order) up to $L$ in one call | 1 | 2 |
| `loop` | one call per $(n, m)$ up to $L$ | 2 | 3 |

The `Scaling` table fits the slope of $\log(\text{time})$ against $\log L$ and shows the
value it approaches for large $L$ in the `expected` column.

### Reading the results

- Times are the best of `--repeat` calls, in seconds, after an untimed warm-up, in a
  persistent worker process.
- `max ulp` is the largest error, in units in the last place of the local size of the
  function, of a sample of entries and points, compared with mpmath (see
  [Verification](../guide/verification.md)).
    - An infinity where the exact value is beyond the float range is correct and is not
      counted.
    - `inf` means an infinite result where the exact value is finite, or an infinity of
      the wrong sign; `nan` means that some result was nan.
    - `not measured` means that the accuracy (or memory) measurement failed or timed
      out; a warning is printed and the exit code stays 0.
- `speedup vs scipy` is t(scipy) / t(polyharmonics): above 1, polyharmonics is faster.
- SciPy includes the Condon-Shortley phase $(-1)^m$. It is removed only to compute the
  accuracy, never in the timed calls.

### Options

- `--fun`: `legendre`, `associated-legendre`, `spherical-harmonic` (default: all three).
- `--L`, `--points`, `--mode`: comma-separated lists of degrees, numbers of points and
  modes.
- `--order M` sets the order of the single mode: `half` (default), `max`, `zero` or an
  integer. Cases with $|M| > L$ are skipped, with a note.
- `--against scipy,mpmath` also times the library's mpmath backend (single mode only);
  `--against none` times polyharmonics alone.
- `--normalization unnormalized` changes the normalization of the associated functions
  (default `orthonormal`).
- `--accuracy/--no-accuracy`, `--memory` (peak memory with `tracemalloc`, in a separate
  untimed call), `--seed`, `--max-time SECONDS` and `--max-output MIB` (skip cases whose
  output array would be too large).
- `--plot` draws the timings at the end.

## Symbolic functions

`benchmark symbolic` times the ways of building the exact expressions (from the
generating function, by recurrence, from the explicit sum, and the public function):

```console
$ polyharmonics benchmark symbolic legendre 5,10,15 --max-time 10 --sizes
$ polyharmonics benchmark symbolic associated-legendre 4:2,8:3 --eval 0.3 --check
$ polyharmonics benchmark symbolic spherical-harmonic 2:1,4:-3 --eval 1.0:0.5 --check
```

- The methods based on the generating function grow very quickly with the degree:
  `--max-time SECONDS` (default 60) stops a calculation that takes longer (`TIMEOUT`)
  and skips the larger cases of that method (`SKIPPED`).
- `--eval X` also evaluates the results, and `--check` compares those values with SciPy
  (exit code 1 if a method is off by more than `--rtol`).
- `--memory` adds the peak and retained memory, in a separate untimed run, and `--sizes`
  the number of nodes of each expression tree.
- `--repeat N` keeps the best of N runs, `--csv FILE` saves the results and `--plot` draws
  them.

## Saving results

`--out` saves the measurements together with the environment: Python, platform, CPU,
library versions, BLAS/LAPACK, the git commit and whether the checkout had uncommitted
changes.

- `--out results/` creates the folder if needed and writes a new
  `numeric-<date>.json` in it, never overwriting another file.
- `--out results.json` writes that file.
- `--out results.csv` writes the measurements to a CSV and the environment to
  `results.env.json`.

## Reports and comparisons

`benchmark report` (also available as the top-level `polyharmonics report`) turns saved
results into Markdown or self-contained HTML reports, and compares two runs:

```bash
polyharmonics report build results/*.json --html report.html --md report.md
polyharmonics report compare base.json new.json --threshold 1.2 --fail-on-regression
polyharmonics plotbench results/numeric-20261210-120000.json --save scaling.png
```

- `report build` accepts numeric CSV and JSON results and symbolic CSVs. `--md` saves
  the plots next to the Markdown file, in `<name>_files/`; `--html` embeds them. Without
  `--md` or `--html` the Markdown (without plots) is printed.
- `report compare BASE NEW` prints one row per measurement with both times, the speedup
  and both errors, and flags `REGRESSION` (new/base time above `--threshold`), `FASTER`,
  `ACCURACY` (error grew by more than `--ulp-threshold` ulps) and `FAILED`. With
  `--fail-on-regression` it exits with code 1 if any measurement is flagged, so it can
  gate CI.
- `plotbench` draws time against $L$ on log-log axes with the fitted slopes, or accuracy
  against time with `--accuracy`.

The [command reference](reference.md#polyharmonics-benchmark) lists every option.
