What's in a record
==================

Every per-protein function on :class:`~geeneus.Proteome.ProteinManager` returns one piece of a record. This page walks through all of them and what their answers look like. Records from NCBI and UniProt come back in the same formats, so none of this depends on where a record came from (apart from a few :doc:`quirks`).

>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")

Here's the full list:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Function
     - Returns
   * - ``get_protein_name``
     - ``str``
   * - ``get_protein_sequence``
     - ``str`` (lower case)
   * - ``get_protein_sequence_length``
     - ``int``
   * - ``get_gene_name``, ``get_geneID``
     - ``str`` (``""`` if the record doesn't say)
   * - ``get_gene_locus``
     - ``dict`` (see `Gene loci`_)
   * - ``get_variants``
     - ``list`` of ``dict`` (see `Variants`_)
   * - ``get_domains``
     - ``list`` of ``dict`` (see `Domains`_)
   * - ``get_isoforms``
     - ``dict`` of isoform ID to ``[name, sequence]``
   * - ``get_other_accessions``
     - ``list`` of ``(type, accession)`` tuples
   * - ``get_species``, ``get_host``
     - ``str``
   * - ``get_taxonomy``
     - ``list`` of ``str``, root first
   * - ``get_record_source``, ``get_record_version``, ``get_record_creation_date``
     - ``str``
   * - ``get_raw_xml``
     - the raw record (see `Record details`_)

Every one of these returns ``None`` if there's no usable record (see `When there's no record`_).


Names and sequences
-------------------

>>> manager.get_protein_sequence("P42685")[:30]
'msnicqrlweylepylpclsteadkstvie'
>>> manager.get_protein_sequence_length("P42685")
505
>>> manager.get_protein_name("NP_002736")
'mitogen-activated protein kinase 1 [Homo sapiens]'

For the Swiss-Prot records NCBI mirrors, the name is everything after ``RecName: Full=`` in the record's description, so it can run on into the alternative names:

>>> manager.get_protein_name("P42685")
'Tyrosine-protein kinase FRK; AltName: Full=FYN-related kinase...'

Records fetched from UniProt give the recommended name on its own:

>>> manager.get_protein_name("A6NC57")
'Ankyrin repeat domain-containing protein 62'


Genes
-----

>>> manager.get_gene_name("P42685"), manager.get_geneID("P42685")
('FRK', '2444')

The GeneID is NCBI's `Gene <https://www.ncbi.nlm.nih.gov/gene/>`_ database ID. Both come back as an empty string (rather than ``None``) if the record exists but doesn't name a gene.


Gene loci
---------

:meth:`~geeneus.Proteome.ProteinManager.get_gene_locus` tells you where the protein's gene sits in the genome:

>>> locus = manager.get_gene_locus("NP_002736")
>>> locus["chromosome"], locus["map_location"]
('22', '22q11.22')
>>> locus["locations"]
[{'chromosome': '22', 'accession': 'NC_000022.11', 'start': 21759657, 'stop': 21867680, 'strand': '-', 'exon_count': 9}]

``map_location`` is the cytogenetic band. ``locations`` has one dictionary for each place the gene's annotated on the current reference assembly, with 1-based, inclusive coordinates (``start`` is always the smaller one, whichever strand it's on). That's usually just one place, but genes in the pseudoautosomal regions have one on X and one on Y.

Records don't carry this themselves, so geeneus looks the record's GeneID up in NCBI Gene. That's one request the first time you ask about a gene, cached after that, and :meth:`~geeneus.Proteome.ProteinManager.batch_get_gene_locus` looks up lots of genes together. Because it goes by GeneID, every isoform of a gene gets the same answer (and shares that one request), wherever its record came from:

>>> manager.get_gene_locus("NP_002030") == manager.get_gene_locus("NP_997006")   # two isoforms of GAB1
True

Records that don't name a gene (lots of GenBank-only and viral proteins) give ``None``:

>>> manager.get_geneID("AAB29246"), manager.get_gene_locus("AAB29246")
('', None)

You'll also get ``None`` and a warning if NCBI Gene can't be reached, and asking again later will retry. Loci aren't saved with :meth:`~geeneus.Proteome.ProteinManager.save_datastore`.


Variants
--------

:meth:`~geeneus.Proteome.ProteinManager.get_variants` gives a list of dictionaries, one per annotated sequence variant:

>>> variants = manager.get_variants("P42685")
>>> len(variants)
3
>>> first = variants[0]
>>> first["location"], first["original"], first["mutant"], first["type"]
(100, 'I', 'V', 'Substitution (single)')
>>> first["variant"]
'I -> V'
>>> first["notes"]
'(in dbSNP:rs34704018)...'

The keys are:

``location``
   1-based position of the first changed residue.
``original``
   The original residue(s), upper case. For a deletion this is the *whole* deleted segment.
``mutant``
   The replacement residue(s), or ``"-"`` for a deletion.
``type``
   One of:

   * ``"Substitution (single)"``, ``"Substitution (double)"`` or ``"Substitution (N)"`` - same length swap (``A -> V``, ``AB -> VW``, ...)
   * ``"Deletion"`` - residues are missing (``AGDDT -> -``)
   * ``"Insertion"`` - the mutant is longer and still contains the original (``A -> AKL``)
   * ``"Insertion & substitution"`` - the mutant is longer and the original is gone (``A -> GKL``)
   * ``"Deletion & substitution"`` - the mutant is shorter but adds residues (``AGH -> AK``)
``variant``
   A ``"Original -> Mutant"`` summary (empty for deletions).
``notes``
   The record's own annotation text. Its exact format depends on which database the record came from.

If a variant lists several alternative residues at one position, you get one dictionary for each.


Domains
-------

:meth:`~geeneus.Proteome.ProteinManager.get_domains` gives the protein's `Pfam <https://www.ebi.ac.uk/interpro/entry/pfam/>`_ domains, sorted by position:

>>> for domain in manager.get_domains("AAC53040"):
...     print(domain["label"], domain["start"], domain["stop"])
P53_TAD 6 30
P53_tetramer 319 357

Each dictionary has ``start`` and ``stop`` (1-based, inclusive), ``label`` (the Pfam family's short name), ``type`` (always ``"pfam"``) and ``accession`` (the protein the domain was annotated on).

NCBI records carry their Pfam annotations with them. UniProt records don't, so for those geeneus asks `InterPro <https://www.ebi.ac.uk/interpro/>`_ (which took over Pfam when the Pfam website was retired). That's one extra request, made the first time you ask and cached after that:

>>> manager.get_record_source("A6NC57")
'UniProt'
>>> for domain in manager.get_domains("A6NC57"):
...     print(domain["label"], domain["start"], domain["stop"])
Ank_2 88 167
Ank_2 175 263
CCDC144C 487 905

If InterPro can't be reached you get ``None`` and a warning, and asking again later will retry.


Isoforms
--------

:meth:`~geeneus.Proteome.ProteinManager.get_isoforms` gives the protein's alternative isoforms as a dictionary of isoform ID to ``[name, sequence]``:

>>> isoforms = manager.get_isoforms("Q9UQB8")
>>> sorted(isoforms)
['Q9UQB8-2', 'Q9UQB8-3', 'Q9UQB8-4', 'Q9UQB8-5', 'Q9UQB8-6']
>>> name, sequence = isoforms["Q9UQB8-2"]
>>> name, len(sequence)
('2', 534)

The canonical isoform isn't in there (that's just :meth:`~geeneus.Proteome.ProteinManager.get_protein_sequence`). Isoform sequences are rebuilt from the record's splice annotations, so they don't cost any extra requests, and they're checked against UniProt's own isoform sequences in the test-suite. If an isoform's annotation doesn't fit the sequence (it happens!), that isoform is left out with a warning rather than given to you wrong.


Other accessions
----------------

:meth:`~geeneus.Proteome.ProteinManager.get_other_accessions` lists the other IDs the protein is known by, as sorted ``(type, accession)`` pairs:

>>> manager.get_other_accessions("P42685")
[('GI', '1169745'), ('Swissprot-Locus', 'FRK_HUMAN'), ('UniProtKB/Swiss-Prot', 'P42685'), ('UniProtKB/Swiss-Prot', 'P42685.1')]

The types come from a fixed vocabulary, which :meth:`~geeneus.Proteome.ProteinManager.accession_classes` gives you. ``Swissprot-Locus`` is UniProt's entry name (like ``FRK_HUMAN``). Pulling out one type is a one-liner:

>>> [accession for kind, accession in manager.get_other_accessions("P42685") if kind == "GI"]
['1169745']

UniProt records list a lot more cross-references (GenBank/EMBL/DDBJ protein IDs and RefSeq) than NCBI's copies of them do.


Organism
--------

>>> manager.get_species("P42685")
'Homo sapiens'
>>> manager.get_taxonomy("P42685")[:4]
['eukaryota', 'metazoa', 'chordata', 'craniata']
>>> manager.get_host("P05923")       # HIV-1's Vpu protein
'Homo sapiens (Human)'
>>> manager.get_host("P42685")       # not a virus
'N/A'

The lineage is always lower case, root first.


Record details
--------------

>>> manager.get_record_version("NP_002736")
'3'
>>> manager.get_record_creation_date("P42685")
'01-NOV-1995'
>>> manager.get_record_creation_date("A6NC57")      # UniProt writes dates differently
'2008-04-08'

Unversioned records give ``"1"`` as their version.

:meth:`~geeneus.Proteome.ProteinManager.get_raw_xml` hands you the raw record, for anything geeneus doesn't pull out for you. For NCBI records it's the parsed GBSeq record (a dictionary-like Biopython object), and for UniProt records it's the entry's XML as a string:

>>> manager.get_raw_xml("AAB29246")["GBSeq_moltype"]
'AA'
>>> manager.get_raw_xml("A6NC57")[:40]
'<entry xmlns="http://uniprot.org/uniprot'


When there's no record
----------------------

If there's no usable record every function returns ``None``. To find out why, use :meth:`~geeneus.Proteome.ProteinManager.exists` and :meth:`~geeneus.Proteome.ProteinManager.error`. Neither of them ever downloads anything:

.. list-table::
   :header-rows: 1
   :widths: 40 15 15 30

   * - Situation
     - ``exists``
     - ``error``
     - Other functions
   * - A normal record
     - ``True``
     - ``False``
     - the data
   * - Looked up, and the database has no such protein
     - ``False``
     - ``False``
     - ``None``
   * - Looked up, but the request failed (even after retrying)
     - ``False``
     - ``True``
     - ``None``
   * - Not looked up yet, or not a valid accession
     - ``None``
     - ``None``
     - (looks it up)

>>> manager.get_protein_name("ZZZ99999") is None      # well formed, but not assigned to anything
True
>>> manager.exists("ZZZ99999"), manager.error("ZZZ99999")
(False, False)
>>> manager.get_protein_name("NOT AN ACCESSION") is None
True
>>> manager.exists("NOT AN ACCESSION") is None        # never stored, because it was never sent
True

Records that don't exist are cached just like real ones, so you won't keep asking for them. Failed lookups are cached too. Use :meth:`~geeneus.Proteome.ProteinManager.purge` (or a fresh manager) to try them again.
