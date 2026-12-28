Getting started
===============

Everything in geeneus goes through a :class:`~geeneus.Proteome.ProteinManager`. Make one, then ask it questions about accessions.


Making a manager
----------------

>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")

The email address is sent along with every request to NCBI. NCBI `asks for one <https://www.ncbi.nlm.nih.gov/books/NBK25497/>`_ so they can get in touch with you if a script is causing trouble (rather than just blocking it), so please use a real address you actually read.

The manager also takes a few optional settings. You won't need any of them to begin with, but here's what's there:

.. code-block:: python

   manager = Proteome.ProteinManager(
       "your.email@example.com",
       cache=True,             # keep every record once it's downloaded (the default)
       retry=3,                # retry transient failures this many times
       uniprotShortcut=True,   # send UniProt-only accessions straight to UniProt
       api_key=None,           # an NCBI API key, for a higher rate limit
   )

:doc:`guide/servers` covers ``retry`` and ``api_key``, :doc:`guide/accessions` covers ``uniprotShortcut``, and :doc:`guide/batches` covers ``cache``.


Asking about a protein
----------------------

Every per-protein function takes an accession and gives you back one piece of the record. The first call for an accession downloads the record, and after that it's answered straight from the cache:

>>> manager.get_protein_name("NP_002736")       # downloads the record...
'mitogen-activated protein kinase 1 [Homo sapiens]'
>>> manager.get_gene_name("NP_002736")          # ...and this comes from the cache
'MAPK1'
>>> manager.get_protein_sequence("NP_002736")[:20]
'maaaaaagagpemvrgqvfd'
>>> manager.get_species("NP_002736")
'Homo sapiens'

Accessions can be in pretty much any common format (RefSeq, UniProt, GI, GenBank/EMBL/DDBJ protein IDs and PDB chains) and in any case:

>>> manager.get_protein_sequence_length("p42685")      # UniProt, lower case
505
>>> manager.get_protein_sequence_length(1842230)       # a GI, as a plain number
393

Sequences always come back in lower case, whichever database they came from.


When there's nothing to find
----------------------------

If there's no usable record, you get ``None`` back (and geeneus logs a warning explaining why, if it has one):

>>> manager.get_protein_name("ZZZ99999") is None        # well formed, but nobody's assigned it
True
>>> manager.get_protein_name("NOT AN ACCESSION") is None   # not even sent anywhere
True

:doc:`guide/records` explains how to tell "doesn't exist" apart from "something went wrong".


Looking up lots of proteins
---------------------------

If you've got more than a handful of accessions, use the batch functions. They fetch everything in as few requests as possible and give you back a dictionary:

>>> names = manager.batch_get_protein_name(["NP_002736", "P42685", "AAB29246"])
>>> names["AAB29246"]
'p21 [Homo sapiens]'

That's the single biggest speed-up available to you - see :doc:`guide/batches`.


Where next
----------

* :doc:`guide/records` - everything you can ask for, and what each answer looks like.
* :doc:`guide/accessions` - which accessions work and where they get looked up.
* :doc:`guide/servers` - rate limits, retries, API keys and logging.
* :doc:`api/proteome` - the full API reference.
