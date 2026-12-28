Quirks and known limitations
============================

NCBI and UniProt don't always agree, and geeneus can only smooth over so much. Here's what's worth knowing.


Differences between NCBI and UniProt records
--------------------------------------------

Most fields come back in identical formats whichever database a record came from, but a few reflect their source:

**Creation dates.** NCBI writes ``"01-NOV-1995"`` and UniProt writes ``"1995-11-01"``. geeneus passes them through as they are.

**Variant notes.** The ``notes`` field of each variant is the source database's own text. For example, NCBI gives ``"(in dbSNP:rs34704018). /evidence=ECO:0000269|PubMed:17344846. /id=VAR_041702."`` where UniProt gives ``"In dbSNP:rs34704018. id=VAR_041702"``. The location, residues and type always agree.

**Protein names.** For the Swiss-Prot records NCBI mirrors, the name includes the alternative names (``"Tyrosine-protein kinase FRK; AltName: ..."``), while UniProt records give just the recommended name.

**Species.** The two databases sometimes name strains differently. HIV-1's Vpu, for example, is ``"Human immunodeficiency virus type 1 (BRU ISOLATE)"`` at NCBI and ``"Human immunodeficiency virus type 1 group M subtype B (isolate BRU/LAI)"`` at UniProt.

**Other accessions.** UniProt records list many more cross-references (GenBank/EMBL/DDBJ protein IDs, RefSeq) than NCBI's copies do.


Domains for UniProt accessions found at NCBI
--------------------------------------------

UniProt accessions that NCBI mirrors (like ``P42685``) are fetched from NCBI, and NCBI's copies of Swiss-Prot records usually don't carry Pfam annotations. So :meth:`~geeneus.Proteome.ProteinManager.get_domains` often gives ``[]`` for them, even though the same protein fetched from UniProt would have domains (via InterPro). Accessions that NCBI doesn't mirror go to UniProt and aren't affected.


Isoform IDs give the canonical record
-------------------------------------

Asking for ``P42685-2`` gives you ``P42685``'s record, not isoform 2's sequence. Use :meth:`~geeneus.Proteome.ProteinManager.get_isoforms` for the isoform itself (see :doc:`accessions`).


Isoforms that can't be rebuilt
------------------------------

Now and then a record's splice annotations don't fit its own sequence (usually because the annotation was written against an older version of the sequence). Rather than give you a wrong sequence, geeneus leaves that isoform out and logs a warning. Some records also mention isoforms without describing how to build them, and those can't be rebuilt at all.


Retired databases
-----------------

IPI accessions are recognised but never looked up, because the IPI database was shut down in 2011. Pfam's own website has also been retired, which is why domains for UniProt records now come from InterPro.


Failures are cached
-------------------

If a record couldn't be fetched (say NCBI was down), that failure is cached like any other record, so asking again in the same session won't retry it. Call :meth:`~geeneus.Proteome.ProteinManager.purge` (or use a fresh manager) to try again.


Genes
-----

:class:`~geeneus.Genome.GeneManager` exists but isn't implemented, and raises :class:`NotImplementedError` if you try to make one. geeneus is a protein tool for now.
