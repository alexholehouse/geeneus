Looking up lots of proteins
===========================

If you only remember one thing from these docs, make it this: **when you've got lots of accessions, use a batch function.**

A loop that looks proteins up one at a time makes one request per protein. NCBI allows about three requests a second, so 1,000 proteins takes over six minutes before you've done anything with them. A batch function sends up to 200 accessions per request to NCBI (and 100 per request to UniProt), so the same 1,000 proteins takes five requests.


Batch functions
---------------

There are four:

* :meth:`~geeneus.Proteome.ProteinManager.batch_get_protein_sequence`
* :meth:`~geeneus.Proteome.ProteinManager.batch_get_protein_name`
* :meth:`~geeneus.Proteome.ProteinManager.batch_get_variants`
* :meth:`~geeneus.Proteome.ProteinManager.batch_get_gene_locus`, which also looks up every gene in NCBI Gene together (up to 200 genes per request)

Each takes a list of accessions and gives back a dictionary of accession to answer:

>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")
>>> ids = ["NP_002736", "P42685", "AAB29246", "1842230"]
>>> names = manager.batch_get_protein_name(ids)       # one request to NCBI for all four
>>> for accession, name in names.items():
...     print(accession, "->", name[:40])
NP_002736 -> mitogen-activated protein kinase 1 [Homo
P42685 -> Tyrosine-protein kinase FRK; AltName: Fu
AAB29246 -> p21 [Homo sapiens]
1842230 -> P53 [Cricetulus griseus]

A batch can mix accession types freely. geeneus sorts out which ones go to NCBI and which to UniProt, and any that can't be found come back as ``None``:

>>> sequences = manager.batch_get_protein_sequence(["NP_002736", "A6NC57", "ZZZ99999"])
>>> {accession: None if sequence is None else len(sequence) for accession, sequence in sequences.items()}
{'NP_002736': 360, 'A6NC57': 917, 'ZZZ99999': None}


The dictionary you get back
---------------------------

Batch results come back as a :class:`~geeneus.backend.DataStructures.CaseInsensitiveDict`, which is a read-only dictionary that doesn't care about the case of its keys. Accessions are case-insensitive, so you can look results up however you typed them:

>>> names["aab29246"]
'p21 [Homo sapiens]'
>>> "np_002736" in names
True
>>> names["P42685"] = "something else"
Traceback (most recent call last):
    ...
TypeError: 'CaseInsensitiveDict' object does not support item assignment

Keys come back upper case when you iterate over them. If you need the key exactly as you originally passed it, use :meth:`~geeneus.backend.DataStructures.CaseInsensitiveDict.actual_key_case`.


Batch first, then ask anything
------------------------------

There are only four batch functions, but there's an easy way to batch anything. A batch call caches every record it fetches, so you can batch-fetch once and then use the ordinary functions, which answer from the cache without making any more requests:

>>> sequences = manager.batch_get_protein_sequence(ids)        # fetch everything in one go...
>>> [manager.get_gene_name(accession) for accession in ids]    # ...then everything else is free
['MAPK1', 'FRK', 'p21', 'p53']

There are two exceptions. :meth:`~geeneus.Proteome.ProteinManager.get_domains` for UniProt-derived records needs one InterPro request per protein, and :meth:`~geeneus.Proteome.ProteinManager.get_gene_locus` needs one NCBI Gene request per gene (so for those, use :meth:`~geeneus.Proteome.ProteinManager.batch_get_gene_locus`). See :doc:`records` for both.


Caching
-------

By default (``cache=True``) every record is downloaded once and kept for the life of the manager. That's almost always what you want. With ``cache=False``, every function call fetches its record again, which is only useful if you're watching for records to change:

.. code-block:: python

   manager = Proteome.ProteinManager("your.email@example.com", cache=False)

Batch functions still fetch each record just once per call, even with caching off.

Records that turned out not to exist are cached too, so geeneus won't keep asking about them. :doc:`datastore` covers inspecting, emptying, saving and loading the cache.
