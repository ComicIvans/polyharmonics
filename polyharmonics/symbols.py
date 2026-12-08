"""Sympy symbols used in the expressions returned by polyharmonics.

Use them to substitute values or manipulate the returned expressions::

    >>> from polyharmonics import legendre
    >>> from polyharmonics.symbols import x
    >>> legendre(2).subs(x, 1)
    1
"""

from sympy import Symbol

#: Cartesian variable of the Legendre polynomials and associated Legendre functions.
x = Symbol("x")
#: Polar angle (colatitude) θ, in radians, used when ``polar=True``.
th = Symbol("θ")
#: Azimuthal angle φ, in radians, used by the spherical harmonics.
phi = Symbol("φ")

__all__ = ["x", "th", "phi"]
