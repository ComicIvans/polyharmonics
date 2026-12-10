"""Sympy symbols used in the expressions returned by polyharmonics.

Use them to substitute values or manipulate the returned expressions::

    >>> from polyharmonics import legendre, spherical_harmonic
    >>> from polyharmonics.symbols import x, th, phi
    >>> legendre(2).subs(x, 1)
    1
    >>> from sympy import re, simplify
    >>> simplify(re(spherical_harmonic(1, 1)))
    sqrt(6)*sin(θ)*cos(φ)/(4*sqrt(pi))

The three symbols are declared real, so ``re``, ``im``, ``Abs`` and ``conjugate`` simplify
on the returned expressions. A symbol created as ``Symbol("x")`` (without assumptions) is
a *different* symbol for sympy: use the ones defined here.

The Cartesian coordinates ``X``, ``Y`` and ``Z`` (used by
:mod:`polyharmonics.harmonic_polynomials` and, ``X`` and ``Y``, by the Zernike
polynomials) and the radius ``rho`` of the unit disk are defined here too, so that every
module uses the same symbols. ``X`` is different from the Legendre variable ``x``
(``cos θ``).
"""

from sympy import Symbol

# Fills sympy's lazily grown factorial tables before any symbolic computation (see
# polyharmonics._symbolic: growing them from several threads at once corrupts them).
from . import _symbolic  # noqa: F401

#: Cartesian variable of the Legendre polynomials and associated Legendre functions.
#: Declared real; the Ferrers functions are meant for ``x`` in ``[-1, 1]``
#: (``x = cos θ``), where ``sqrt(1 - x**2)`` is real. The type-3 expressions
#: (``branch_cut=3``) can be evaluated at complex values with ``subs``, but sympy
#: operations such as ``re`` or ``conjugate`` on them assume a real ``x``.
x = Symbol("x", real=True)
#: Polar angle (colatitude) θ, in radians, used when ``polar=True``. Declared real.
th = Symbol("θ", real=True)
#: Alias of :data:`th` (the very same symbol).
theta = th
#: Azimuthal angle φ, in radians, used by the spherical harmonics. Declared real.
phi = Symbol("φ", real=True)

#: First Cartesian coordinate. Declared real; different from the Legendre variable
#: :data:`x` (which is ``cos θ``).
X = Symbol("X", real=True)
#: Second Cartesian coordinate. Declared real.
Y = Symbol("Y", real=True)
#: Third Cartesian coordinate (the polar axis, ``Z = r cos θ``). Declared real.
Z = Symbol("Z", real=True)
#: Radial variable ρ of the Zernike polynomials (distance to the center of the unit
#: disk). Declared nonnegative (hence real).
rho = Symbol("ρ", nonnegative=True)

__all__ = ["x", "th", "theta", "phi", "X", "Y", "Z", "rho"]
