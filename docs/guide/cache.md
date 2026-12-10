# Caching

## In memory

The symbolic paths keep intermediate expressions in memory, so building `legendre(30)`
after `legendre(29)` costs little. `clear_cache()` frees them and `cache_info()` reports
the state of the caches:

```python
>>> from polyharmonics import cache_info, clear_cache
>>> clear_cache()
>>> cache_info().memory_entries
0

```

## On disk

The final symbolic results of `legendre`, `associated_legendre`, `spherical_harmonic`,
`real_spherical_harmonic` and `surface_gradient` (called without points) can also be
kept in a **persistent disk cache**, so that every new process (scripts, the command
line, benchmarks run in subprocesses) does not compute them again. It is **disabled by
default**. Enable it

- in Python, with `enable_disk_cache(path=None)` (and `disable_disk_cache()`);
- with the environment variable `POLYHARMONICS_DISK_CACHE`: `1` (or `true`, `yes`, `on`)
  uses the default directory, an absolute path uses that directory, and `0`, `false`,
  `no`, `off` or an empty value keep it disabled (any other value keeps it disabled and
  warns);
- on the command line, with `--cache-dir PATH` (or `--no-cache` to turn it off), and
  `polyharmonics cache info` / `polyharmonics cache clear`.

The default directory is `platformdirs.user_cache_dir("polyharmonics")` with the `cache`
extra (`pip install "polyharmonics[cache]"`), or `~/.cache/polyharmonics` without it.

```python
>>> import tempfile
>>> from polyharmonics import disable_disk_cache, enable_disk_cache, legendre
>>> with tempfile.TemporaryDirectory() as folder:
...     _ = enable_disk_cache(folder)
...     first = legendre(7)        # computed and written
...     clear_cache()              # forget what is in memory
...     legendre(7) == first       # read from the disk
...     cache_info().disk_entries
...     disable_disk_cache()
True
1

```

## Safety

Entries are keyed by the storage format, the polyharmonics and SymPy versions, the
function and its arguments, so upgrading either library never serves stale results.
They are JSON files decoded node by node from an allowlist of SymPy classes: nothing is
unpickled or evaluated, so a cache file cannot run code. A SHA-256 checksum detects
accidental corruption (such entries are ignored and removed), but it does not protect
against deliberate tampering: whoever can write to the directory can change the results
it serves, so keep it writable only by its user (the default per-user directory is).
Writes are atomic and every I/O error is ignored, so the cache never makes a computation
fail.

!!! note "Editable installs"
    An editable (development) install keeps its version number when the code changes:
    call `clear_cache(disk=True)` after editing the symbolic code.
