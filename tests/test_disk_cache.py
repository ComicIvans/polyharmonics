"""Tests of the opt-in persistent cache of symbolic results (polyharmonics.cache)."""

from __future__ import annotations

import json
import sys
import threading
import warnings
from pathlib import Path

import pytest
import sympy
from sympy import Float, Integer, Rational, Symbol, expand, simplify

from polyharmonics import _disk_cache
from polyharmonics.associated_legendre_functions import (
    ass_legendre_store,
    associated_legendre,
)
from polyharmonics.cache import (
    cache_info,
    clear_cache,
    disable_disk_cache,
    enable_disk_cache,
)
from polyharmonics.legendre_polynomials import legendre, legendre_def, legendre_store
from polyharmonics.spherical_harmonics import (
    real_spherical_harmonic,
    spherical_harmonic,
    surface_gradient,
)
from polyharmonics.symbols import phi, th, x

_DEFAULT_CACHE_DIR = _disk_cache.default_cache_dir  # before the fixture replaces it


@pytest.fixture(autouse=True)
def _isolated(monkeypatch, tmp_path):
    """No environment variable, the default directory in tmp_path, fresh state."""
    monkeypatch.delenv(_disk_cache.ENV_VAR, raising=False)
    default = tmp_path / "default-cache"
    monkeypatch.setattr(_disk_cache, "default_cache_dir", lambda: default)
    _disk_cache._reset()
    clear_cache()
    yield
    _disk_cache._reset()
    clear_cache()


def _entries(root: Path) -> list[Path]:
    return sorted(root.rglob("ph-*.json"))


def _stats() -> tuple[int, int, int, int]:
    info = cache_info()
    return info.hits, info.misses, info.writes, info.errors


# ----------------------------------------------------------------- configuration


def test_disabled_by_default(tmp_path):
    assert cache_info().disk_enabled is False
    assert legendre(6) == expand(sympy.legendre(6, x))
    assert associated_legendre(5, 2, polar=True) is not None
    assert _stats() == (0, 0, 0, 0)
    assert not (tmp_path / "default-cache").exists()


@pytest.mark.parametrize("value", ["", "0", "false", "No", "off"])
def test_environment_disabled(monkeypatch, value):
    monkeypatch.setenv(_disk_cache.ENV_VAR, value)
    _disk_cache._reset()
    assert cache_info().disk_enabled is False


@pytest.mark.parametrize("value", ["1", "true", "YES", "on"])
def test_environment_default_directory(monkeypatch, tmp_path, value):
    monkeypatch.setenv(_disk_cache.ENV_VAR, value)
    _disk_cache._reset()
    info = cache_info()
    assert info.disk_enabled is True
    assert info.disk_path == tmp_path / "default-cache"
    legendre(4)
    assert len(_entries(tmp_path / "default-cache")) == 1


def test_environment_path(monkeypatch, tmp_path):
    folder = tmp_path / "from-env"
    monkeypatch.setenv(_disk_cache.ENV_VAR, str(folder))
    _disk_cache._reset()
    assert cache_info().disk_path == folder
    legendre(4)
    assert len(_entries(folder)) == 1


def test_disable_keeps_environment_directory(monkeypatch, tmp_path):
    folder = tmp_path / "from-env"
    monkeypatch.setenv(_disk_cache.ENV_VAR, str(folder))
    _disk_cache._reset()
    disable_disk_cache()
    info = cache_info()
    assert info.disk_enabled is False and info.disk_path == folder


def test_explicit_setting_overrides_environment(monkeypatch, tmp_path):
    monkeypatch.setenv(_disk_cache.ENV_VAR, "1")
    _disk_cache._reset()
    disable_disk_cache()
    legendre(4)
    assert cache_info().disk_enabled is False
    assert _entries(tmp_path) == []
    monkeypatch.setenv(_disk_cache.ENV_VAR, "0")
    folder = enable_disk_cache(tmp_path / "explicit")
    assert folder == tmp_path / "explicit" and folder.is_dir()
    assert cache_info().disk_enabled is True


def test_enable_default_directory(tmp_path):
    assert enable_disk_cache() == tmp_path / "default-cache"
    assert cache_info().disk_path == tmp_path / "default-cache"


def test_enable_without_path_reuses_environment_directory(monkeypatch, tmp_path):
    folder = tmp_path / "from-env"
    monkeypatch.setenv(_disk_cache.ENV_VAR, str(folder))
    _disk_cache._reset()
    disable_disk_cache()
    assert enable_disk_cache() == folder
    assert cache_info().disk_enabled and cache_info().disk_path == folder
    legendre(3)
    assert len(_entries(folder)) == 1
    assert not (tmp_path / "default-cache").exists()


def test_enable_without_path_reuses_previous_directory(tmp_path):
    folder = tmp_path / "explicit"
    enable_disk_cache(folder)
    disable_disk_cache()
    assert cache_info().disk_path == folder
    assert enable_disk_cache() == folder
    legendre(3)
    assert len(_entries(folder)) == 1
    assert not (tmp_path / "default-cache").exists()


def test_relative_path_is_made_absolute(monkeypatch, tmp_path):
    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    monkeypatch.chdir(first)
    folder = enable_disk_cache("relcache")
    assert folder.is_absolute() and folder == first / "relcache"
    assert cache_info().disk_path == first / "relcache"
    legendre(3)
    monkeypatch.chdir(second)
    clear_cache()
    legendre(3)
    assert cache_info().hits == 1  # read from the first directory
    assert cache_info().disk_path == first / "relcache"
    assert list(second.iterdir()) == []
    clear_cache(disk=True)
    assert _entries(first) == []


def test_home_is_expanded(monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("USERPROFILE", str(tmp_path))
    assert enable_disk_cache("~/phcache") == tmp_path / "phcache"
    monkeypatch.setenv(_disk_cache.ENV_VAR, "~/phenv")
    _disk_cache._reset()
    assert cache_info().disk_enabled and cache_info().disk_path == tmp_path / "phenv"


@pytest.mark.parametrize("path", ["", "   "])
def test_enable_rejects_empty_path(path):
    with pytest.raises(ValueError, match="empty"):
        enable_disk_cache(path)
    assert cache_info().disk_enabled is False


@pytest.mark.parametrize("value", ["2", "y", "enabled", "relcache", "sub/dir"])
def test_environment_relative_value_is_rejected(monkeypatch, tmp_path, value):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv(_disk_cache.ENV_VAR, value)
    _disk_cache._reset()
    with pytest.warns(RuntimeWarning, match=_disk_cache.ENV_VAR):
        assert legendre(3) == expand(sympy.legendre(3, x))
    assert cache_info().disk_enabled is False
    assert list(tmp_path.iterdir()) == []  # nothing created in the current directory


def test_environment_warning_as_error_does_not_break_computation(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv(_disk_cache.ENV_VAR, "2")
    _disk_cache._reset()
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        assert legendre(3) == expand(sympy.legendre(3, x))
        assert cache_info().disk_enabled is False
    assert list(tmp_path.iterdir()) == []


def test_default_directory_without_platformdirs(monkeypatch, tmp_path):
    monkeypatch.setitem(sys.modules, "platformdirs", None)  # import raises ImportError
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path / "xdg"))
    assert _DEFAULT_CACHE_DIR() == tmp_path / "xdg" / "polyharmonics"
    monkeypatch.setenv("XDG_CACHE_HOME", "relative/xdg")  # ignored, as XDG requires
    assert _DEFAULT_CACHE_DIR() == Path.home() / ".cache" / "polyharmonics"
    monkeypatch.delenv("XDG_CACHE_HOME")
    assert _DEFAULT_CACHE_DIR() == Path.home() / ".cache" / "polyharmonics"


def test_default_directory_with_platformdirs():
    platformdirs = pytest.importorskip("platformdirs")
    expected = platformdirs.user_cache_dir("polyharmonics", appauthor=False)
    assert _DEFAULT_CACHE_DIR() == Path(expected)


# ------------------------------------------------------------------- hits/misses


def test_hit_and_miss(tmp_path):
    enable_disk_cache(tmp_path)
    reference = expand(sympy.legendre(12, x))  # independent of the library
    assert legendre(12) == reference
    assert _stats() == (0, 1, 1, 0)
    assert len(_entries(tmp_path)) == 1
    # same process: served from the memory layer
    assert legendre(12) == reference
    assert _stats() == (1, 1, 1, 0)
    # new process (simulated): read back from the disk
    clear_cache()
    value = legendre(12)
    assert value == reference
    assert _stats() == (2, 1, 1, 0)
    assert value.free_symbols == {x}  # the real symbol of polyharmonics.symbols


def test_hit_does_not_recompute(tmp_path, monkeypatch):
    enable_disk_cache(tmp_path)
    first = legendre(9, polar=True)
    clear_cache()

    def fail(*args, **kwargs):
        raise AssertionError("recomputed")

    import polyharmonics.legendre_polynomials as module

    monkeypatch.setattr(module, "_symbolic_legendre", fail)
    assert legendre(9, polar=True) == first


def test_keys_distinguish_options(tmp_path):
    enable_disk_cache(tmp_path)
    a = associated_legendre(4, 3)
    b = associated_legendre(4, 3, csphase=True)
    c = associated_legendre(4, 3, normalization="orthonormal")
    d = associated_legendre(4, 3, polar=True)
    e = associated_legendre(4, 3, branch_cut=3)
    assert len(_entries(tmp_path)) == 5
    clear_cache()
    assert [
        associated_legendre(4, 3),
        associated_legendre(4, 3, csphase=True),
        associated_legendre(4, 3, normalization="orthonormal"),
        associated_legendre(4, 3, polar=True),
        associated_legendre(4, 3, branch_cut=3),
    ] == [a, b, c, d, e]
    assert b == -a
    assert cache_info().hits == 5


@pytest.mark.parametrize("n, m", [(7, 0), (7, 3), (7, -5), (30, 4), (9, 9)])
def test_associated_legendre_against_sympy(tmp_path, n, m):
    enable_disk_cache(tmp_path)
    associated_legendre(n, m)
    clear_cache()
    value = associated_legendre(n, m)
    assert cache_info().hits == 1
    # Rodrigues' formula without the Condon-Shortley phase, valid for -n <= m <= n
    # (the derivative taken on the expanded polynomial: much faster than sympy.diff).
    reference = (
        (1 - x**2) ** Rational(m, 2)
        * sympy.Poly((x**2 - 1) ** n, x).diff((x, n + m)).as_expr()
        / (2**n * sympy.factorial(n))
    )
    assert simplify(value - reference) == 0


@pytest.mark.parametrize(
    "n, m, real", [(5, 3, False), (5, -2, False), (6, 4, True), (6, -3, True)]
)
def test_spherical_harmonic_against_sympy(tmp_path, n, m, real):
    enable_disk_cache(tmp_path)
    spherical_harmonic(n, m, real=real)
    clear_cache()
    value = spherical_harmonic(n, m, real=real)
    assert cache_info().hits == 1
    # sympy's Ynm includes the Condon-Shortley phase: Y_lib = (-1)^m Ynm
    t, p = Rational(7, 10), Rational(3, 10)

    def ynm(order):
        return (-1) ** order * sympy.Ynm(n, order, t, p).expand(func=True)

    if not real:
        reference = ynm(m)
    elif m > 0:
        reference = sympy.sqrt(2) * sympy.re(ynm(m))
    else:
        reference = sympy.sqrt(2) * sympy.im(ynm(-m))
    got = value.subs({th: t, phi: p})
    assert abs(complex(got.evalf(30)) - complex(reference.evalf(30))) < 1e-25


def test_tuples_and_other_entry_points(tmp_path):
    disable_disk_cache()
    expected = [
        associated_legendre(6, -2, diff_n=2, wrt="x"),
        associated_legendre(6, 2, polar=True, diff_n=1),
        spherical_harmonic(5, 3, diff_n=2),
        real_spherical_harmonic(4, -3),
        surface_gradient(4, 2),
        surface_gradient(4, -1, real=True),
    ]

    def compute():
        return [
            associated_legendre(6, -2, diff_n=2, wrt="x"),
            associated_legendre(6, 2, polar=True, diff_n=1),
            spherical_harmonic(5, 3, diff_n=2),
            real_spherical_harmonic(4, -3),
            surface_gradient(4, 2),
            surface_gradient(4, -1, real=True),
        ]

    enable_disk_cache(tmp_path)
    assert compute() == expected
    assert cache_info().errors == 0
    writes = cache_info().writes
    assert writes >= len(expected)
    clear_cache()
    assert compute() == expected
    assert cache_info().writes == writes  # everything was read back
    assert cache_info().hits == len(expected)
    assert all(isinstance(r, tuple) for i, r in enumerate(expected) if i != 3)


def test_behaviour_identical_when_disabled(tmp_path):
    enable_disk_cache(tmp_path)
    cached = [legendre(8), associated_legendre(8, 3, polar=True), spherical_harmonic(3, 2)]
    disable_disk_cache()
    clear_cache()
    assert [
        legendre(8),
        associated_legendre(8, 3, polar=True),
        spherical_harmonic(3, 2),
    ] == cached
    # numeric evaluation never goes through the cache
    assert legendre(8, at=0.3) == pytest.approx(float(sympy.legendre(8, Float(0.3))))


# ------------------------------------------------------------------ invalidation


def test_invalidation_on_version_change(tmp_path, monkeypatch):
    enable_disk_cache(tmp_path)
    legendre(5)
    assert cache_info().disk_entries == 1
    monkeypatch.setattr(_disk_cache, "_versions", lambda: ("99.0.0", "1.14.0"))
    clear_cache()
    assert legendre(5) == expand(sympy.legendre(5, x))
    assert _stats() == (0, 2, 2, 0)  # a miss: the old entry is not read
    info = cache_info()
    assert info.disk_entries == 1 and info.disk_stale_entries == 1
    clear_cache(disk=True)
    assert _entries(tmp_path) == []


def test_invalidation_on_sympy_version_change(tmp_path, monkeypatch):
    enable_disk_cache(tmp_path)
    legendre(5)
    ph_version, _ = _disk_cache._versions()
    monkeypatch.setattr(_disk_cache, "_versions", lambda: (ph_version, "0.0.1"))
    clear_cache()
    legendre(5)
    assert cache_info().misses == 2


@pytest.mark.parametrize(
    "content",
    [
        "",
        "not json",
        "{",
        "[]",
        '{"key": 1}',
        "\x00\xff garbage",
    ],
)
def test_corrupted_entry_is_ignored(tmp_path, content):
    enable_disk_cache(tmp_path)
    legendre(6)
    (entry,) = _entries(tmp_path)
    entry.write_text(content, encoding="utf-8", errors="replace")
    clear_cache()
    assert legendre(6) == expand(sympy.legendre(6, x))
    assert _stats() == (0, 2, 2, 1)
    # the entry was replaced by a valid one
    clear_cache()
    legendre(6)
    assert cache_info().hits == 1


def test_modified_value_without_checksum_update_is_ignored(tmp_path):
    """The checksum catches accidental corruption of the value (not deliberate forgery:
    see test_checksum_is_not_a_signature)."""
    enable_disk_cache(tmp_path)
    legendre(3)
    (entry,) = _entries(tmp_path)
    data = json.loads(entry.read_text(encoding="utf-8"))
    data["value"] = ["i", "2a"]  # 42, without updating the checksum
    entry.write_text(json.dumps(data), encoding="utf-8")
    clear_cache()
    assert legendre(3) == expand(sympy.legendre(3, x))
    assert cache_info().errors == 1


def test_checksum_is_not_a_signature(tmp_path):
    """Documented limitation: a rewritten entry with a recomputed checksum is served.

    The checksum is unkeyed, so it only detects corruption; the cache directory must be
    writable only by its user. Such an entry still cannot run code.
    """
    enable_disk_cache(tmp_path)
    legendre(3)
    (entry,) = _entries(tmp_path)
    data = json.loads(entry.read_text(encoding="utf-8"))
    tree = _disk_cache._encode(x + 1)
    data["value"] = tree
    data["checksum"] = _disk_cache._digest(_disk_cache._dumps(tree))
    entry.write_text(json.dumps(data), encoding="utf-8")
    clear_cache()
    assert legendre(3) == x + 1
    assert cache_info().errors == 0


def test_key_mismatch_is_ignored(tmp_path):
    enable_disk_cache(tmp_path)
    legendre(3)
    legendre(4)
    entries = _entries(tmp_path)
    texts = {e: e.read_text(encoding="utf-8") for e in entries}
    for entry in entries:  # swap the contents of the two entries
        other = next(e for e in entries if e != entry)
        entry.write_text(texts[other], encoding="utf-8")
    clear_cache()
    assert legendre(3) == expand(sympy.legendre(3, x))
    assert legendre(4) == expand(sympy.legendre(4, x))
    assert cache_info().errors == 2


@pytest.mark.parametrize(
    "tree",
    [
        ["f", "eval", [["s", "x", {}]]],
        ["f", "__import__", [["s", "os", {}]]],
        ["c", "__class__"],
        ["s", "x", {"real": "__import__('os')"}],
        ["i", "__import__('os').system('echo')"],
        ["x", []],
    ],
)
def test_malicious_entry_runs_no_code(tmp_path, tree):
    enable_disk_cache(tmp_path)
    legendre(2)
    (entry,) = _entries(tmp_path)
    sentinel = tmp_path / "pwned"
    code = f"__import__('pathlib').Path({str(sentinel)!r}).touch()"
    data = json.loads(entry.read_text(encoding="utf-8"))
    tree = json.loads(json.dumps(tree).replace("__import__('os')", code))
    data["value"] = tree
    data["checksum"] = _disk_cache._digest(_disk_cache._dumps(tree))  # a valid checksum
    entry.write_text(json.dumps(data), encoding="utf-8")
    clear_cache()
    assert legendre(2) == Rational(3, 2) * x**2 - Rational(1, 2)
    assert cache_info().errors == 1
    assert not sentinel.exists()


def test_srepr_payload_is_not_evaluated(tmp_path):
    """An entry holding srepr-like code (as pickle/sympify caches would) is rejected."""
    enable_disk_cache(tmp_path)
    legendre(2)
    (entry,) = _entries(tmp_path)
    sentinel = tmp_path / "pwned"
    payload = f"__import__('pathlib').Path({str(sentinel)!r}).touch()"
    data = json.loads(entry.read_text(encoding="utf-8"))
    data["value"] = payload
    data["checksum"] = _disk_cache._digest(_disk_cache._dumps(payload))
    entry.write_text(json.dumps(data), encoding="utf-8")
    clear_cache()
    legendre(2)
    assert not sentinel.exists()
    assert cache_info().errors == 1


# --------------------------------------------------------------------- encoding


@pytest.mark.parametrize(
    "expr",
    [
        Integer(0),
        Integer(-7),
        Integer(10) ** 5000 + 1,  # beyond the 4300-digit decimal conversion limit
        Rational(-3, 10**4400),
        sympy.sqrt(2) * sympy.pi ** Rational(-1, 2) * sympy.exp(3 * sympy.I * phi),
        sympy.sin(th) ** 3 * sympy.cos(th) - sympy.sin(2 * phi),
        sympy.sqrt(x - 1) * sympy.sqrt(x + 1) * x,
        (1 - x**2) ** Rational(3, 2) / 7,
        (x, th**2, Integer(1)),
        Symbol("z", positive=True) + Symbol("w"),
        sympy.Abs(x) + sympy.oo,
    ],
)
def test_encoding_round_trip(expr):
    tree = _disk_cache._encode(expr)
    json.dumps(tree)  # plain JSON
    assert _disk_cache._decode(json.loads(json.dumps(tree))) == expr


@pytest.mark.parametrize(
    "expr",
    [Float(1.5), sympy.Function("f")(x), sympy.Dummy("d"), sympy.gamma(x), 3],
)
def test_unsupported_values_are_not_written(tmp_path, expr):
    with pytest.raises(_disk_cache._Unsupported):
        _disk_cache._encode(expr)
    enable_disk_cache(tmp_path)
    assert _disk_cache.cached("test", (1,), lambda: expr) == expr
    assert _entries(tmp_path) == []
    assert cache_info().errors == 0


# ------------------------------------------------------------------- clear_cache


def test_clear_cache_memory_only(tmp_path):
    enable_disk_cache(tmp_path)
    legendre(5)
    legendre_def(6)
    associated_legendre(20, 1)  # the definition method fills its store
    assert len(legendre_store.definition) > 2
    assert ass_legendre_store.definition
    assert cache_info().memory_entries > 0
    clear_cache()
    assert len(legendre_store.definition) == 2
    assert len(legendre_store.recursion) == 2
    assert not ass_legendre_store.definition and not ass_legendre_store.recursion
    assert cache_info().memory_entries == 0
    # P_5, P_20^1 and P_20 (used internally by P_20^1): the disk entries are kept
    assert len(_entries(tmp_path)) == 3


def test_clear_cache_disk_only(tmp_path):
    enable_disk_cache(tmp_path)
    legendre(5)
    legendre_def(6)
    clear_cache(memory=False, disk=True)
    assert _entries(tmp_path) == []
    assert len(legendre_store.definition) > 2  # memory untouched


def test_clear_cache_disk_keeps_foreign_files(tmp_path):
    enable_disk_cache(tmp_path)
    legendre(5)
    (subdir,) = {e.parent for e in _entries(tmp_path)}
    foreign = [tmp_path / "notes.txt", subdir / "mine.json", tmp_path / "ph-x.json"]
    for file in foreign:
        file.write_text("keep", encoding="utf-8")
    (subdir / "ph-leftover.tmp").write_text("", encoding="utf-8")
    clear_cache(disk=True)
    assert _entries(tmp_path) == [tmp_path / "ph-x.json"]
    assert all(f.read_text(encoding="utf-8") == "keep" for f in foreign)
    assert not (subdir / "ph-leftover.tmp").exists()


def test_clear_cache_disk_when_disabled(tmp_path):
    enable_disk_cache(tmp_path)
    legendre(5)
    disable_disk_cache()
    clear_cache(disk=True)
    assert _entries(tmp_path) == []


def test_clear_cache_keyword_only():
    with pytest.raises(TypeError):
        clear_cache(True)  # type: ignore[misc]


def test_cache_info_counts(tmp_path):
    enable_disk_cache(tmp_path)
    legendre(5)
    legendre(6)
    info = cache_info()
    assert info.disk_enabled and info.disk_path == tmp_path
    assert info.disk_entries == 2
    assert info.disk_bytes == sum(e.stat().st_size for e in _entries(tmp_path))
    assert info.disk_stale_entries == 0


# ------------------------------------------------------------------ robustness


def test_write_failure_is_ignored(tmp_path, monkeypatch):
    enable_disk_cache(tmp_path)

    def failing_replace(src, dst):
        raise PermissionError("busy")

    monkeypatch.setattr(_disk_cache.os, "replace", failing_replace)
    assert legendre(7) == expand(sympy.legendre(7, x))
    assert cache_info().errors == 1 and cache_info().writes == 0
    assert list(tmp_path.rglob("ph-*")) == []  # no temporary file left behind


def test_unwritable_directory_is_ignored(tmp_path):
    blocker = tmp_path / "file"
    blocker.write_text("", encoding="utf-8")
    enable_disk_cache(tmp_path)
    _disk_cache._state.path = blocker  # a file where the directory should be
    assert legendre(7) == expand(sympy.legendre(7, x))
    assert cache_info().errors >= 1 and cache_info().writes == 0


def test_no_temporary_files_left(tmp_path):
    enable_disk_cache(tmp_path)
    for n in range(2, 8):
        legendre(n)
    assert list(tmp_path.rglob("*.tmp")) == []
    assert len(_entries(tmp_path)) == 6


def test_concurrent_threads(tmp_path):
    enable_disk_cache(tmp_path)
    reference = expand(sympy.legendre(25, x))
    results: list[object] = []
    errors: list[BaseException] = []

    def work():
        try:
            for _ in range(3):
                results.append(legendre(25))
                _disk_cache.clear_memory()
        except BaseException as error:  # pragma: no cover - reported below
            errors.append(error)

    threads = [threading.Thread(target=work) for _ in range(6)]
    for thread in threads:
        thread.start()
    for thread in threads:
        thread.join()
    assert not errors
    assert all(r == reference for r in results)
    assert len(_entries(tmp_path)) == 1


def test_numpy_scalar_arguments(tmp_path):
    import numpy as np

    enable_disk_cache(tmp_path)
    assert legendre(np.int64(5)) == expand(sympy.legendre(5, x))
    a = associated_legendre(np.int64(4), np.int64(2), polar=np.True_, csphase=np.False_)
    assert a == associated_legendre(4, 2, polar=True)
    assert _disk_cache.cached("test", (np.int64(2), np.True_, "s"), lambda: x) == x
    assert cache_info().errors == 0


def test_configuration_failure_falls_back(tmp_path, monkeypatch):
    def broken():
        raise RuntimeError("no home directory")

    monkeypatch.setattr(_disk_cache, "default_cache_dir", broken)
    enable_disk_cache(tmp_path)
    _disk_cache._state.path = None  # the default directory cannot be determined
    assert legendre(6) == expand(sympy.legendre(6, x))
    assert cache_info is not None and _disk_cache.stats()["errors"] == 1
