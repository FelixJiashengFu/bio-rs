"""bio-rs: Rust (PyO3) acceleration for the Python biology stack.

Each submodule mirrors one upstream library's public API and offers
``install()`` / ``uninstall()`` to patch the upstream package in place.
Import the submodule you need, e.g. ``from bio_rs import pyliftover``.
"""
from ._core import __version__

__all__ = ["__version__"]
