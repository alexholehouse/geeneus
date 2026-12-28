geeneus
=======

**Remote protein record access made simple.**

geeneus is a small Python library for getting protein information (sequences, names, variants, domains, isoforms and a bunch more) from an accession number. You make a manager, hand it accessions, and it works out which database to ask, parses what comes back, caches it, and keeps every request within the servers' rate limits. NCBI, UniProt and InterPro all sit behind the same handful of functions, so your code never has to care where a record actually came from.

>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")
>>> manager.get_protein_name("NP_002736")
'mitogen-activated protein kinase 1 [Homo sapiens]'
>>> manager.get_gene_name("P42685")
'FRK'
>>> manager.get_protein_sequence_length("AAB29246")
164

The whole thing is deliberately simple - a limited set of very easy to use tools for getting the data you need, with all the networking, parsing and politeness dealt with for you.

New here? Start with :doc:`installation` and then :doc:`quickstart`. Coming from geeneus 0.1.x? Have a look at :doc:`upgrading` first, because a few things changed in 0.2.0.

.. toctree::
   :maxdepth: 2
   :caption: Getting started

   installation
   quickstart

.. toctree::
   :maxdepth: 2
   :caption: User guide

   guide/accessions
   guide/records
   guide/batches
   guide/datastore
   guide/servers
   guide/how_it_works
   guide/quirks

.. toctree::
   :maxdepth: 2
   :caption: Reference

   api/index

.. toctree::
   :maxdepth: 1
   :caption: About the project

   upgrading
   development
   changelog
