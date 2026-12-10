"""Griffe extension: turn the Sphinx roles of the docstrings into Markdown.

The docstrings use Sphinx cross-reference roles such as ``:func:`legendre``` or
``:class:`~polyharmonics.expansion.SHCoeffs```, which Markdown would show verbatim. This
extension rewrites each role, once the package is loaded:

- into a mkdocstrings cross-reference, ``[`name`][full.path]``, when the target is an
  object of the package that the API reference documents (so the link always resolves);
- into inline code, ``` `name` ```, otherwise (sympy or numpy names, private helpers).

As in Sphinx, a leading ``~`` shows only the last component of the name. A name without
a module is looked up in the class of the docstring, its module and the package.
"""

from __future__ import annotations

import re
from typing import Any

import griffe

# Modules with a page in docs/reference/ (keep in sync with the nav of mkdocs.yml).
DOCUMENTED_MODULES = frozenset(
    "polyharmonics." + name
    for name in (
        "legendre_polynomials associated_legendre_functions spherical_harmonics "
        "all_degrees conventions symbols warnings cache gegenbauer_polynomials "
        "jacobi_polynomials legendre_second_kind zernike_polynomials harmonic_polynomials "
        "vector_harmonics spin_harmonics hyperspherical quadrature expansion series zonal "
        "coupling rotations applications objects export tables plotting widgets checks "
        "accuracy"
    ).split()
)

_ROLE = re.compile(
    r":(?:py:)?(?:func|class|meth|attr|data|mod|exc|obj|const):`(~?)([^`]+)`"
)


def _lookup(collection: griffe.ModulesCollection, path: str) -> griffe.Object | None:
    try:
        obj = collection.get_member(path)
    except (KeyError, ValueError, griffe.AliasResolutionError, griffe.CyclicAliasError):
        return None
    try:
        return obj.final_target if obj.is_alias else obj
    except (griffe.AliasResolutionError, griffe.CyclicAliasError):
        return None


def _is_documented(obj: griffe.Object) -> bool:
    """Whether the API reference renders ``obj`` (so that a link to it resolves)."""
    module = obj if obj.is_module else obj.module
    if module.path not in DOCUMENTED_MODULES:
        return False
    if obj.is_module:
        return True
    node: griffe.Object = obj
    while not node.is_module:
        if node.name.startswith("_") or not node.is_public:
            return False
        node = node.parent  # type: ignore[assignment]
    return True


class SphinxRoles(griffe.Extension):
    """Rewrite Sphinx roles in every docstring of the package."""

    def on_package(
        self, *, pkg: griffe.Module, loader: griffe.GriffeLoader, **kwargs: Any
    ) -> None:
        collection = loader.modules_collection
        for obj in _walk(pkg):
            if obj.docstring is not None and ":" in obj.docstring.value:
                obj.docstring.value = _ROLE.sub(
                    lambda match, obj=obj: _replace(match, obj, collection),
                    obj.docstring.value,
                )


def _walk(obj: griffe.Object) -> Any:
    yield obj
    for member in obj.members.values():
        if member.is_alias:
            continue
        yield from _walk(member)  # type: ignore[arg-type]


def _replace(
    match: re.Match[str], context: griffe.Object, collection: griffe.ModulesCollection
) -> str:
    short, name = match.group(1) == "~", match.group(2).strip()
    shown = name.rsplit(".", 1)[-1] if short else name
    if name.endswith("()"):
        name = name[:-2]
    candidates = [name]
    if not name.startswith("polyharmonics"):
        scope: griffe.Object | None = context if not context.is_module else None
        while scope is not None and not scope.is_module:
            if scope.is_class:
                candidates.append(f"{scope.path}.{name}")
            scope = scope.parent
        candidates += [f"{context.module.path}.{name}", f"polyharmonics.{name}"]
    for path in candidates:
        target = _lookup(collection, path)
        if target is not None and _is_documented(target):
            return f"[`{shown}`][{target.path}]"
    return f"`{shown}`"
