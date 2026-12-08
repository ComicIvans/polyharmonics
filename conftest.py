"""Pytest configuration shared by the test suite and the doctests."""

import importlib.util

# The command line needs the optional "cli" extra; without it, skip collecting its
# modules for doctests instead of failing (tests/test_cli.py skips itself).
collect_ignore_glob = []
if importlib.util.find_spec("typer") is None or importlib.util.find_spec("rich") is None:
    collect_ignore_glob.append("polyharmonics/cli/*")
