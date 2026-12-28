Rate limits, retries and API keys
=================================

geeneus talks to three public services: NCBI's `E-utilities <https://www.ncbi.nlm.nih.gov/books/NBK25497/>`_, `UniProt's REST API <https://www.uniprot.org/help/api_queries>`_ and the `InterPro API <https://interpro-documentation.readthedocs.io/en/latest/api.html>`_. They're free and they're shared by everyone, so geeneus goes out of its way to be a polite client - you get that for free, without doing anything.


Rate limits
-----------

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - Service
     - Published limit
     - What geeneus does
   * - NCBI
     - 3 requests per second
     - at most one request every 0.37 s (about 2.7 per second)
   * - NCBI, with an API key
     - 10 requests per second
     - at most one request every 0.11 s (about 9.1 per second)
   * - UniProt
     - none published
     - at most 5 requests per second
   * - InterPro
     - none published
     - at most 5 requests per second

geeneus stays about 10% under NCBI's limits (the same margin Biopython uses), so clock jitter and network delays can't tip it over.

The limits are shared by **every manager and every thread in your Python process**. Running five managers side by side, or looking proteins up from several threads, doesn't multiply your request rate - they all queue for the same slots. That means even a loop like this is safe:

.. code-block:: python

   for accession in list_of_ids:
       print(manager.get_protein_name(accession))

(It's slow, though. :doc:`batches` explains why you'd rather not.)

The limits are per process, so separate Python processes running at the same time each get their own. If you're running lots of scripts in parallel against NCBI, that part's up to you.

NCBI also asks that big jobs run on weekends or between 9pm and 5am Eastern time on weekdays. geeneus can't know how big your job is, so that one's up to you too.


NCBI API keys
-------------

If you've got an NCBI account you can get an `API key <https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities/>`_ (it's free), which raises NCBI's limit from 3 to 10 requests per second. Pass it to the manager:

.. code-block:: python

   manager = Proteome.ProteinManager("your.email@example.com", api_key="YOUR_NCBI_API_KEY")

Keep your key out of your code if it's going anywhere public, e.g. by reading it from an environment variable:

.. code-block:: python

   import os

   manager = Proteome.ProteinManager("your.email@example.com", api_key=os.environ.get("NCBI_API_KEY"))


When things go wrong
--------------------

Public servers have bad moments, so geeneus retries anything that looks temporary:

* timeouts and dropped connections
* HTTP 408 (request timeout) and 429 (too many requests)
* HTTP 500, 502, 503 and 504 (server errors)

Each retry waits longer than the last (2 s, then 4 s, then 8 s and so on, up to 60 s). If the server says how long to wait with a ``Retry-After`` header, geeneus waits that long instead, and holds back *every* request to that server for that time (not just the one that got told off).

You set how many retries you want with ``retry`` (the default is 3):

.. code-block:: python

   # more patience, for flaky connections or very long jobs
   manager = Proteome.ProteinManager("your.email@example.com", retry=6)

If every attempt fails, the affected records are marked as errors (see :doc:`records`) and geeneus logs a warning. A failed batch request only affects the accessions in that request.

Every request also has a timeout (10 s to connect, 90 s to read the reply), so a server that stops responding can't hang your script forever.

.. note::

   NCBI occasionally answers 429 (too many requests) even when geeneus is under the published limit - NCBI counts per IP address, so other things on your network can count against you. You'll see a warning, geeneus waits and retries, and everything carries on.


Identifying ourselves
---------------------

Every request carries a ``User-Agent`` header naming geeneus and its version, and every NCBI request includes ``tool=geeneus`` plus your email address, as NCBI asks. If a script ever does cause trouble, that's how the server's operators know who to get in touch with (rather than just blocking you).


Logging
-------

geeneus reports what's going on through Python's :mod:`logging` module, under the ``geeneus`` logger. Out of the box you'll see warnings (invalid accessions, failed lookups, retries, skipped annotations) printed to the terminal, and nothing else.

To see everything geeneus is doing, including when it falls back to UniProt and how many records it loads:

.. code-block:: python

   import logging

   logging.basicConfig(level=logging.INFO)

To hush the warnings instead:

.. code-block:: python

   logging.getLogger("geeneus").setLevel(logging.ERROR)
