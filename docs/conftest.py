"""Pytest configuration of the documentation pages.

The Markdown pages are doctests (``pytest docs --doctest-glob="*.md"``). The helper
scripts next to them are not modules of the package: the MkDocs hooks need MkDocs, and
the gallery script writes images, so pytest must not import them.
"""

collect_ignore = ["hooks.py", "griffe_roles.py", "gen_gallery.py"]
