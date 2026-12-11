#* Variables
# Every recipe runs through Poetry (>= 2.2), so the same commands work on Linux, macOS and
# Windows (Git Bash / MSYS make). Override POETRY to use another launcher, e.g.
#   make test POETRY="uvx --from poetry poetry"
POETRY ?= poetry
RUN := $(POETRY) run
export MPLBACKEND ?= Agg
# pytest-xdist workers for `make test`, `make coverage-html` and `make docs-test`: auto
# (one per CPU), a number, or 0 to run the tests in a single process.
PYTEST_WORKERS ?= auto
# Hide the end-of-life notice that recent Material for MkDocs releases print.
export NO_MKDOCS_2_WARNING ?= 1

.DEFAULT_GOAL := help

.PHONY: help
help:
	@echo "Targets:"
	@echo "  install             Install the package, the [cli] extra and the dev tools"
	@echo "  pre-commit-install  Install the git pre-commit hooks"
	@echo "  formatting          Format and auto-fix the code with ruff"
	@echo "  check-codestyle     Check formatting and lint rules with ruff (no changes)"
	@echo "  lint                ruff + mypy + bandit"
	@echo "  typecheck           Static type check with mypy"
	@echo "  security            Security scan with bandit"
	@echo "  test                Run the tests and doctests in parallel with coverage"
	@echo "  coverage-html       Run the tests and write an HTML coverage report to htmlcov/"
	@echo "  check               Everything CI runs: lint + test"
	@echo "  docs                Build the documentation site into site/ (strict: warnings fail)"
	@echo "  docs-serve          Serve the documentation with live reload at http://127.0.0.1:8000/"
	@echo "  docs-test           Run the examples of the documentation pages as doctests"
	@echo "  gallery             Redraw the gallery images in docs/assets/gallery/"
	@echo "  build               Build the sdist and the wheel into dist/"
	@echo "  lock                Update poetry.lock to the latest compatible versions"
	@echo "  requirements        Regenerate requirements.txt from poetry.lock"
	@echo "  cleanup             Remove caches and build artifacts"

#* Installation
.PHONY: install
install:
	$(POETRY) install --all-extras --with dev

.PHONY: pre-commit-install
pre-commit-install:
	$(RUN) pre-commit install

.PHONY: lock
lock:
	$(POETRY) lock --regenerate
	$(MAKE) requirements

# Needs poetry-plugin-export, declared in [tool.poetry.requires-plugins] (Poetry installs it
# automatically for this project).
.PHONY: requirements
requirements:
	$(POETRY) export --without-hashes --extras cli --output requirements.txt

#* Formatters
.PHONY: polish-codestyle
polish-codestyle:
	$(RUN) ruff format .
	$(RUN) ruff check --fix .

.PHONY: formatting
formatting: polish-codestyle

.PHONY: lint-fix
lint-fix: polish-codestyle

#* Linting
.PHONY: check-codestyle
check-codestyle:
	$(RUN) ruff format --check .
	$(RUN) ruff check .

.PHONY: typecheck
typecheck:
	$(RUN) mypy

.PHONY: security
security:
	$(RUN) bandit -c pyproject.toml -r polyharmonics

.PHONY: lint
lint: check-codestyle typecheck security

#* Tests
# testpaths, doctests and coverage settings live in pyproject.toml. The tests run in
# parallel with pytest-xdist (PYTEST_WORKERS above); pytest-cov combines the coverage.
.PHONY: test
test:
	$(RUN) pytest -n $(PYTEST_WORKERS) --cov --cov-report=term-missing

.PHONY: coverage-html
coverage-html:
	$(RUN) pytest -n $(PYTEST_WORKERS) --cov --cov-report=html

.PHONY: check
check: lint test

#* Documentation
# Needs the docs group: poetry install --all-extras --with dev,docs
.PHONY: docs
docs:
	$(RUN) mkdocs build --strict

.PHONY: docs-serve
docs-serve:
	$(RUN) mkdocs serve

.PHONY: docs-test
docs-test:
	$(RUN) pytest docs --doctest-glob="*.md" -p no:cacheprovider -n $(PYTEST_WORKERS)

.PHONY: gallery
gallery:
	$(RUN) python docs/gen_gallery.py

#* Build
.PHONY: build
build: build-remove
	$(POETRY) build

#* Cleaning
.PHONY: pycache-remove
pycache-remove:
	find . -type d -name "__pycache__" -prune -exec rm -rf {} +
	find . -type f -name "*.py[co]" -delete

.PHONY: dsstore-remove
dsstore-remove:
	find . -name ".DS_Store" -delete

.PHONY: mypycache-remove
mypycache-remove:
	rm -rf .mypy_cache

.PHONY: ipynbcheckpoints-remove
ipynbcheckpoints-remove:
	find . -type d -name ".ipynb_checkpoints" -prune -exec rm -rf {} +

.PHONY: pytestcache-remove
pytestcache-remove:
	rm -rf .pytest_cache .ruff_cache .hypothesis .coverage htmlcov coverage.xml

.PHONY: build-remove
build-remove:
	rm -rf build/ dist/ site/

.PHONY: cleanup
cleanup: pycache-remove dsstore-remove mypycache-remove ipynbcheckpoints-remove pytestcache-remove build-remove
