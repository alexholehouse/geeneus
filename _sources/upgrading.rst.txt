Upgrading from 0.1.x
====================

geeneus 0.2.0 is the first release in a long while, and it brings the whole thing into the Python 3 era. The public API is the same - every :class:`~geeneus.Proteome.ProteinManager` function from 0.1.x is still there with the same name and arguments - so most code just works. But a few things behave differently, and they're worth a skim before you upgrade. The :doc:`changelog` has the full list.


You'll need Python 3.11 or newer
--------------------------------

0.1.x was Python 2 only. 0.2.0 needs Python 3.11+.


Old datastore files won't load
------------------------------

Datastores saved by 0.1.x were pickled by Python 2 and can't be loaded by 0.2.0. Re-fetch the records and save a new one (and with batch lookups being so much faster now, that shouldn't take long).


Warnings go through logging
---------------------------

0.1.x printed its warnings (and printed its version on import). 0.2.0 sends everything through Python's :mod:`logging` module under the ``geeneus`` logger instead. Out of the box you'll still see warnings in your terminal, and you can turn them up, down or off like any other logger (see :doc:`guide/servers`). The ``loud`` setting on the backend is still accepted, but it doesn't do anything any more.


Retrying is on by default
-------------------------

``retry`` now defaults to 3 rather than 0, and retries wait longer each time (0.1.x went again almost straight away). Pass ``retry=0`` if you really want to fail fast.


Some answers are more consistent
--------------------------------

A few fields used to come back differently depending on whether a record came from NCBI or UniProt. They're consistent now, which might affect code that worked around the old behaviour:

* Other accessions from UniProt records are ``(type, accession)`` pairs, like NCBI's (they used to be the other way round).
* UniProt taxonomy is lower case, like NCBI's.
* UniProt domain ``start`` and ``stop`` are integers (they were strings).
* ``"Insertion & substitution"`` is spelled the same way for both.
* Domains are sorted by position.

Deletion variants also changed: ``original`` is now the whole deleted segment (it used to be just the first residue).


Unknown accessions don't count as errors
----------------------------------------

0.1.x said a lone accession that NCBI didn't have was an *error* (because NCBI answers that with an HTTP error), but said the same accession was just *missing* if it was in a batch. Now it's always missing: :meth:`~geeneus.Proteome.ProteinManager.exists` is ``False`` and :meth:`~geeneus.Proteome.ProteinManager.error` is ``False``. ``error`` is ``True`` only when a request actually failed.


Stricter accession formats
--------------------------

Accessions now have to match a format completely, not just start like one. In 0.1.x anything starting with ``NP_`` counted as RefSeq, and anything starting with ``GI`` counted as a GI, so a few typos used to get sent off to NCBI. Now they're caught straight away. On the flip side, a few formats work now that didn't before: ``WP_`` RefSeq IDs, 10-character UniProt accessions (``A0A023GPI8``), the newer GenBank/EMBL/DDBJ protein IDs (``QHD43415``) and ``gi|``-prefixed GIs. See :doc:`guide/accessions`.


Genes
-----

:class:`~geeneus.Genome.GeneManager` never worked, and now it says so: making one raises :class:`NotImplementedError`.
