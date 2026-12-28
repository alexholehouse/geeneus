Accessions and where they're looked up
======================================

geeneus works out what kind of accession you've given it from its format alone, then uses that to decide which database to ask. This page covers which formats work, how they're routed, and a few special cases (PDB chains, isoform IDs and versions).

>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")


Supported formats
-----------------

.. list-table::
   :header-rows: 1
   :widths: 8 26 26 40

   * - Code
     - Type
     - Examples
     - Looked up at
   * - 0
     - GI
     - ``1842230``, ``gi|61742777``
     - NCBI
   * - 1
     - RefSeq
     - ``NP_002736``, ``XP_055766``, ``WP_000001234``
     - NCBI
   * - 2
     - UniProtKB/Swiss-Prot (mirrored by NCBI)
     - ``P42685``, ``Q13480``
     - NCBI, falling back to UniProt
   * - 3
     - DDBJ protein ID
     - ``BAG63611``
     - NCBI
   * - 4
     - GenBank protein ID
     - ``AAB29246``, ``QHD43415``
     - NCBI
   * - 5
     - EMBL protein ID
     - ``CAA37887``
     - NCBI
   * - 6
     - PDB entry or chain
     - ``2YMB_A``
     - translated to a GI, then NCBI
   * - 7
     - UniProtKB (not mirrored by NCBI)
     - ``A6NC57``, ``A0A023GPI8``
     - UniProt (or NCBI first, then UniProt, with ``uniprotShortcut=False``)
   * - -2
     - International Protein Index
     - ``IPI00018195``
     - nowhere - IPI was retired in 2011
   * - -1
     - Unknown
     - ``PAXI_HUMAN``, ``FAKETEST``
     - nowhere

You can check how geeneus reads any accession with :meth:`~geeneus.Proteome.ProteinManager.get_ID_type`, which never makes a request:

>>> manager.get_ID_type("P42685")
[2, 'UniProtKB/Swiss-Prot']
>>> manager.get_ID_type("A0A023GPI8")
[7, 'UniProtKB/Swiss-Prot']
>>> manager.get_ID_type("2YMB_A")
[6, 'PDB']
>>> manager.get_ID_type("PAXI_HUMAN")
[-1, 'Unknown protein accession type']

A negative code means geeneus won't look the accession up at all. You'll get ``None`` back from every function, plus a warning saying why.

The whole accession has to match one of these formats (``NP_`` followed by junk isn't RefSeq, for example). UniProt accessions are checked against `UniProt's official format <https://www.uniprot.org/help/accession_numbers>`_, and the GenBank/EMBL/DDBJ split follows `NCBI's protein prefix table <https://www.ncbi.nlm.nih.gov/genbank/acc_prefix/>`_.


Case, prefixes and versions
---------------------------

Case never matters, GIs can be plain numbers or have a ``gi|`` prefix, and versioned accessions fetch that specific version:

>>> manager.get_protein_sequence_length("np_002736")
360
>>> manager.get_protein_sequence_length("gi|61742777")
1025
>>> manager.get_protein_sequence_length(1842230)
393
>>> manager.get_record_version("NP_002736")       # unversioned gives you the latest...
'3'
>>> manager.get_record_version("NP_002736.2")     # ...but you can ask for an old one
'2'


UniProt accessions and the shortcut
-----------------------------------

NCBI mirrors Swiss-Prot, so UniProt accessions that look like Swiss-Prot ones (6 characters, starting with O, P or Q - code 2 above) are looked up at NCBI first. If NCBI doesn't have the record, or can't be reached, geeneus falls back to UniProt instead.

Other UniProt accessions (code 7) usually aren't at NCBI, so by default they go straight to UniProt. That saves a pointless NCBI request for every one of them. If you'd rather NCBI was always tried first, turn the shortcut off:

.. code-block:: python

   manager = Proteome.ProteinManager("your.email@example.com", uniprotShortcut=False)

Either way, your code doesn't need to care where a record came from - all the functions behave the same. If you're curious, :meth:`~geeneus.Proteome.ProteinManager.get_record_source` tells you:

>>> manager.get_record_source("P42685")
'NCBI'
>>> manager.get_record_source("A6NC57")
'UniProt'


Isoform IDs
-----------

UniProt isoform IDs like ``P42685-2`` are accepted, but they give you the *canonical* record (that's the behaviour geeneus has always had). The isoform sequences themselves are available from :meth:`~geeneus.Proteome.ProteinManager.get_isoforms`:

>>> manager.get_protein_sequence("P42685-2") == manager.get_protein_sequence("P42685")
True
>>> name, sequence = manager.get_isoforms("P42685")["P42685-2"]
>>> name
'2'

Both IDs share one cached record, so asking for ``P42685-2`` after ``P42685`` costs nothing.


PDB chains
----------

PDB IDs aren't protein database accessions, so geeneus first asks NCBI which protein a PDB chain corresponds to, then fetches that protein. Batch functions translate all their chains together (up to 200 per request), so a long list of PDB chains doesn't cost a request each. The translation is cached, so it only happens once per ID:

>>> manager.get_protein_name("2YMB_A")
'Chain A, MIT DOMAIN-CONTAINING PROTEIN 1'
>>> manager.run_translation("2YMB_A")       # the GI it was translated to
'409973655'

A bare PDB entry ID like ``2YMB`` matches every chain in the structure, so there's no single protein to give you. You'll get ``None`` (and ``run_translation`` gives ``-1``):

>>> manager.run_translation("2YMB")
-1
>>> manager.get_protein_name("2YMB") is None
True
