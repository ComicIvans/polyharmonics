"""Pytest configuration shared by the test suite and the doctests."""

import importlib.util


def _missing(*modules: str) -> bool:
    return any(importlib.util.find_spec(module) is None for module in modules)


# Modules whose docstring examples need optional extras: without them, skip collecting
# those modules for doctests instead of failing (their test files skip themselves).
collect_ignore_glob = []
# The command line needs the "cli" extra.
if _missing("typer", "rich"):
    collect_ignore_glob.append("polyharmonics/cli/*")
# Plots need the "plot" extra (matplotlib; Pillow comes with it).
if _missing("matplotlib"):
    collect_ignore_glob.append("polyharmonics/plotting.py")
# The notebook explorer needs the "jupyter" extra (ipywidgets) and matplotlib.
if _missing("ipywidgets", "matplotlib"):
    collect_ignore_glob.append("polyharmonics/widgets.py")
