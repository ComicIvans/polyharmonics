"""Warnings issued by polyharmonics.

Filter them with the standard :mod:`warnings` machinery, for example::

    import warnings
    from polyharmonics.warnings import PrecisionWarning

    warnings.simplefilter("error", PrecisionWarning)  # turn them into exceptions
"""

from __future__ import annotations

__all__ = ["PrecisionWarning"]


class PrecisionWarning(RuntimeWarning):
    """A floating point result deviates from its high-precision reference.

    Issued by the functions called with ``verify=tolerance`` when the relative deviation
    of the numpy result from an mpmath re-evaluation exceeds the tolerance.
    """
