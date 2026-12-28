Saving, loading and local files
===============================

Each manager keeps every record it's fetched in its *datastore*. You can look inside it, empty it, save it to disk to skip downloading everything next time, and fill it from UniProt files you've downloaded yourself.

.. testsetup::

   # run these examples in a scratch directory, with a small UniProt
   # download already sitting in it
   import os
   import shutil
   import tempfile

   _original_directory = os.getcwd()
   _scratch_directory = tempfile.TemporaryDirectory()
   os.chdir(_scratch_directory.name)
   shutil.copy(os.path.join(TEST_DATA_DIR, "uniprot_entries.xml"), "uniprot_download.xml")

.. testcleanup::

   os.chdir(_original_directory)
   _scratch_directory.cleanup()


What's in there
---------------

>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")
>>> names = manager.batch_get_protein_name(["NP_002736", "AAB29246"])
>>> manager.keys()
['NP_002736', 'AAB29246']
>>> manager.datastore_size()
2
>>> manager.has_key("np_002736")        # case doesn't matter, and this never downloads anything
True
>>> manager.has_key("P42685")
False

Records are stored under the upper-case accession, with two exceptions. UniProt isoform IDs (``P42685-2``) share their canonical record, and PDB IDs are stored under the GI they translate to.


Emptying it
-----------

In a long-running script the datastore keeps growing, so empty it when you're done with a set of proteins:

>>> manager.purge()
>>> manager.datastore_size()
0


Saving and loading
------------------

>>> names = manager.batch_get_protein_name(["NP_002736", "AAB29246"])
>>> saved_path = manager.save_datastore("my_proteins")       # ".pi" is added to the name
>>> print(saved_path)
my_proteins.pi

Later on (or in a different script), load it back into a manager:

>>> later = Proteome.ProteinManager("your.email@example.com")
>>> later.load_datastore("my_proteins.pi")
>>> later.get_protein_name("AAB29246")      # straight from the file, no request needed
'p21 [Homo sapiens]'

Loading replaces whatever was in the datastore already.

.. warning::

   Datastores are saved with Python's :mod:`pickle`, and loading a pickle can run arbitrary code. Only ever load datastore files you made yourself.

Datastores saved by geeneus 0.1.x were written by Python 2 and aren't supported, so just re-fetch those records and save a new one.


Loading UniProt files you've downloaded
---------------------------------------

If you've already got UniProt entries in XML format (from the UniProt website, or its REST API), you can load them straight into the datastore without any requests at all. For example, to download a couple of entries with ``curl``:

.. code-block:: bash

   curl -o uniprot_download.xml \
     "https://rest.uniprot.org/uniprotkb/stream?query=accession:P42685+OR+accession:P05923&format=xml"

Then:

>>> manager.purge()
>>> manager.load_local_uniprot_xml("uniprot_download.xml")      # returns how many entries it loaded
7
>>> manager.get_gene_name("P05923")
'vpu'
>>> manager.get_record_source("P05923")
'UniProt'

The file is read a piece at a time, so even huge downloads don't need to fit in memory. Each entry is stored under its primary accession. Domains still need an InterPro request the first time you ask for them (see :doc:`records`).
