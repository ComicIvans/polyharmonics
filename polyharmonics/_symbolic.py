"""Thread safety of the symbolic (sympy) computations.

Some sympy functions grow global tables the first time they need them, without a lock:
``factorial`` fills ``factorial._small_factorials`` on its first call with ``n < 20``,
and, without gmpy2, computes ``n!`` for ``n >= 20`` from the global prime ``sieve``,
which it extends on demand. Two threads that grow one of these tables at the same time
corrupt it for the rest of the process (``factorial(19)`` becomes ``11!``, the sieve gets
repeated primes), and every later factorial is wrong, in this library and in any other
sympy code.

This module, imported by :mod:`polyharmonics.symbols` (and so before any symbolic
computation of the library), fills both tables once, when the module is imported
(imports are serialized by Python), so that later calls only read them: the factorial
table, and the sieve up to :data:`SIEVE_LIMIT` (``n!`` reads the primes up to ``n``).

:data:`SYMBOLIC_LOCK` serializes the symbolic computations of the core functions (and
the writes of the disk cache), so that results of degrees beyond the limit are also
computed one at a time.
"""

from __future__ import annotations

import threading

#: The prime sieve of sympy is filled up to this number when the library is imported,
#: which covers ``factorial(n)`` for every ``n`` up to it (about 0.01 s, 12251 primes).
SIEVE_LIMIT = 1 << 17

#: Reentrant lock held while a symbolic result of the core functions is computed.
SYMBOLIC_LOCK = threading.RLock()


def warm_sympy_tables() -> None:
    """Fill sympy's lazily grown global tables (idempotent)."""
    from sympy import factorial
    from sympy.ntheory.generate import sieve

    with SYMBOLIC_LOCK:
        factorial(1)  # fills factorial._small_factorials
        sieve.extend(SIEVE_LIMIT)


warm_sympy_tables()
