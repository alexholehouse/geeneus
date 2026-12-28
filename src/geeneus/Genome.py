# Public facing API for accessing gene information
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu
#
# geeneus was originally concieved of as a tool for accessing both gene and protein
# information. However, this goal was set during the first month of the first year
# of my PhD. Subsequently, my need for gene information has been extremely limited,
# and as a result the gene-fetching component of geeneus has been put on indefinite
# haitus. It seems likely this functionality will be implemented at some point, but
# from a code perspective, I currently consider geeneus to be 'finished' in its
# role as a proteome API, rather than 'incomplete' in its role as a proteome and
# genome API, if that makes sense.
#
# If you're interested in having this functionality developed, I'd be happy to work
# with you to implement this (probably a lot easier than doing it yourself in isolation
# so please consider reaching out). The challenges and issues associated with gene
# information (especially sense and non-sense sequences with and without exons) remains
# a problem, but is (selfishly) not a problem I'm facing.

"""Placeholder for gene lookups, which geeneus doesn't implement (see above)."""

GENE_SUPPORT_MESSAGE = (
    "Gene lookups aren't implemented in geeneus; only protein lookups (geeneus.Proteome.ProteinManager) are."
)


class GeneManager:
    """Placeholder kept so ``geeneus.Genome.GeneManager`` still imports.

    Parameters
    ----------
    email : str
        Unused.
    cache : bool, optional
        Unused.
    retry : int, optional
        Unused.

    Raises
    ------
    NotImplementedError
        Always: gene support was never finished.
    """

    def __init__(self, email: str, cache: bool = True, retry: int = 0) -> None:
        raise NotImplementedError(GENE_SUPPORT_MESSAGE)
