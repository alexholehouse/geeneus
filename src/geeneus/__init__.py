# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Simple, uniform access to protein records from NCBI and UniProt.

geeneus hides NCBI's E-utilities and UniProt's REST API behind one small
interface. The goal isn't a customisable or complex system, but a limited and
very easy to use set of tools for getting the data you need, while staying
within each server's rate limits.

Variables:
version    Current version (string)
author     Author's email address

Modules - use as geeneus.Proteome
Proteome   Functions for dealing with protein data (e.g. protein sequence)
Genome     Placeholder; gene lookups aren't implemented
"""

# Messages go through the "geeneus" logger. No handler is attached on
# purpose: with logging unconfigured, Python's last-resort handler prints
# warnings to stderr, so problems are never silently swallowed.
from . import Genome, Proteome
from ._version import __version__

version = __version__
author = "alex.holehouse@wustl.edu"

__all__ = ["Genome", "Proteome", "__version__", "author", "version"]
