# How to contribute

## Dependencies

You need Python 3.11 or newer and [Poetry](https://python-poetry.org/) 2.2 or newer.
Install Poetry with [pipx](https://pipx.pypa.io/) (recommended) or with
[uv](https://docs.astral.sh/uv/):

```bash
pipx install poetry
# or
uv tool install poetry
```

Install the package in development mode, together with the optional `[cli]` extra and the
development tools (pytest, hypothesis, ruff, mypy, bandit, pre-commit...), and set up the
[pre-commit](https://pre-commit.com/) hooks:

```bash
make install             # poetry install --all-extras --with dev
make pre-commit-install  # poetry run pre-commit install
```

`make` is optional: every target is a short `poetry run ...` command that you can copy from
the `Makefile`. On Windows, run them from Git Bash or type the commands directly. Run
`make help` to list all the targets.

## Codestyle

We use [ruff](https://github.com/astral-sh/ruff) to format and lint the code (line length
92). To format your changes and apply the automatic fixes:

```bash
make formatting
```

The pre-commit hooks run ruff on the staged files on every commit.

### Checks

- `make check-codestyle`: check formatting and lint rules with ruff, without changing files.
- `make typecheck`: static type check with mypy.
- `make security`: security scan with bandit.
- `make lint`: all of the above.
- `make test`: run the test suite and the docstring examples (doctests) with coverage. The
  coverage threshold is set in `pyproject.toml` (`[tool.coverage.report] fail_under`).
- `make check`: everything CI runs (`lint` + `test`).

The whole suite takes several minutes in a single process, so `make test` (and CI) runs it
in parallel with [pytest-xdist](https://pytest-xdist.readthedocs.io/), one worker per CPU:

```bash
poetry run pytest -n auto --cov --cov-report=term-missing   # what `make test` runs
make test PYTEST_WORKERS=4                                  # 4 workers
make test PYTEST_WORKERS=0                                  # a single process
```

`-n` is not in the default options of `pyproject.toml`: a single file or test starts
faster without workers (`poetry run pytest tests/test_legendre.py -k recursion`). With
workers, each test may run in any of them and in any order, so a test must not depend on
another one, nor leave anything behind: write files in `tmp_path` (or `monkeypatch.chdir`
to it), change environment variables with `monkeypatch.setenv`/`delenv`, and restore any
global setting it changes. The root `conftest.py` already restores mpmath's precision
after every test.

Plotting tests use the non-interactive `Agg` matplotlib backend (the Makefile sets
`MPLBACKEND=Agg`).

### Documentation

The documentation site lives in `docs/` and is built with MkDocs Material and
mkdocstrings (`mkdocs.yml`). Install its tools with `poetry install --all-extras --with
dev,docs`, then:

- `make docs`: build the site into `site/` in strict mode (any warning, such as a broken
  link or anchor, fails the build).
- `make docs-serve`: preview it with live reload at <http://127.0.0.1:8000/>.
- `make docs-test`: run the examples of the pages as doctests
  (`pytest docs --doctest-glob="*.md" -n auto`).
- `make gallery`: redraw the gallery images in `docs/assets/gallery/` with
  `docs/gen_gallery.py`, and commit them.

The API reference is generated from the docstrings (Google style), so new public
functions only need a docstring and, for a new module, a page in `docs/reference/` and an
entry in the `nav` of `mkdocs.yml` and in `DOCUMENTED_MODULES` of `docs/griffe_roles.py`.
The command reference is generated from the Typer application. The `docs` workflow builds
the site on every pull request and deploys it to GitHub Pages on pushes to `main`.

### Dependencies

The library itself only depends on numpy and sympy. Everything the command line interface
needs (typer, rich, matplotlib, scipy) goes into the `cli` extra of `[project.optional-dependencies]`,
and development tools go into the `dev` group of `[dependency-groups]` in `pyproject.toml`.
Do not add upper bounds to the version constraints unless a release is known to be broken.

After changing dependencies run `make lock`, which updates `poetry.lock` to the latest
compatible versions and regenerates `requirements.txt`.

### Before submitting

Before submitting your code please do the following steps:

1. Add any changes you want.
1. Add tests for the new changes (`tests/`), and keep the docstring examples correct: they are
   run as doctests.
1. Edit the documentation (`README.md`, `CHANGELOG.md` and the pages in `docs/`) if you
   have changed something significant, and check it with `make docs docs-test`.
1. Run `make formatting` to format your changes.
1. Run `make check` to make sure that formatting, lint, types, security and tests are okay.

## Releases

1. Update `version` in `pyproject.toml` (for example with `poetry version minor`).
1. Merge to `main`. Release Drafter keeps a draft of the release notes up to date.
1. Publish the GitHub release with the tag `vX.Y.Z` matching the version. The `publish`
   workflow builds the package and uploads it to PyPI with Trusted Publishing.

## Other help

You can contribute by spreading a word about this library.
It would also be a huge contribution to write
a short article on how you are using this project.
You can also share your best practices with us.
