# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Data structures, parsing and networking behind the public geeneus API.

Nothing here is meant to be used directly; use geeneus.Proteome instead.
"""

from . import Accessions, DataStructures, Isoforms, Networking, ProteinObject, ProteinParser, UniprotAPI

__all__ = ["Accessions", "DataStructures", "Isoforms", "Networking", "ProteinObject", "ProteinParser", "UniprotAPI"]
