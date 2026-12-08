"""Command line interface of polyharmonics (needs ``pip install "polyharmonics[cli]"``).

This package is deliberately empty: the commands live in :mod:`polyharmonics.cli.app`
and the benchmark worker processes import :mod:`polyharmonics.cli._bench_worker`
without loading the rest of the command line interface.
"""
