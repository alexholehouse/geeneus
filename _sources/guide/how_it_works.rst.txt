How it works
============

You don't need any of this to use geeneus, but if you're curious (or something's behaving oddly) here's what happens between you asking for a record and getting an answer.


1. Working out what you asked for
---------------------------------

The accession is upper-cased and classified by its format (see :doc:`accessions`). Anything that doesn't match a known format, or is an IPI accession, stops here: you get ``None`` and a warning, and no server ever hears about it.

Two kinds of accession get translated before anything else:

* **PDB IDs** are translated into the matching protein's GI. A batch sends all its PDB chains (like ``2YMB_A``) to NCBI's esummary together, up to 200 per request. A single lookup, or a bare entry ID like ``2YMB``, goes to NCBI's esearch instead. Translations are cached, so each PDB ID is only looked up once.
* **UniProt isoform IDs** (``P42685-2``) are trimmed to the canonical accession, so they share its record.

The result is the key the record is stored under in the datastore.


2. Checking the cache
---------------------

If the datastore already has a record for that key (and caching is on), you get your answer straight away.


3. Deciding where to look
-------------------------

Records that aren't cached yet are fetched together, as one group for a batch function or a group of one for a single lookup:

* UniProt accessions NCBI doesn't mirror (type 7) go straight to UniProt, as long as ``uniprotShortcut`` is on.
* Everything else goes to NCBI first.


4. Fetching from NCBI
---------------------

NCBI accessions are sent to efetch in POST requests of up to 200 IDs each. NCBI's reply doesn't line up with the request, though. It leaves out IDs it doesn't know, repeats records for repeated IDs, and answers HTTP 400 when it can't find *anything* in a request. So geeneus never matches records by their position in the reply. Instead, each record is indexed under every identifier it carries (accession, accession.version, GI and so on) and each requested ID is looked up in that index. If two versions of a record turn up, an unversioned request gets the newest.

Anything NCBI couldn't supply is noted. A UniProt accession goes on to step 5, and anything else is stored as "doesn't exist" (or "error", if the request itself failed).


5. Fetching from UniProt
------------------------

UniProt accessions (shortcut ones from step 3 plus any NCBI couldn't supply) are fetched from UniProt's ``/uniprotkb/accessions`` endpoint, 100 at a time. UniProt also leaves out entries it doesn't have, so entries are matched back by their primary accession. UniProt rejects a whole request if any accession in it is malformed, so a rejected request is split in half and each half retried, which isolates the bad one.

That endpoint only knows primary accessions, though, and old accessions get merged into newer entries all the time (``B4DY49`` is now part of ``P42685``, for example). So anything still missing is looked for with one more search, which finds every entry listing those accessions as secondary (up to 100 accessions per search). An accession listed by exactly one entry gets that entry's record. Occasionally an entry gets split up (ubiquitin's old ``P62988`` became four entries), so its accession is listed by several. There's no single right answer for those, so they're treated as missing, with a warning.


6. Parsing
----------

NCBI's GenPept XML is parsed with Biopython's ``Bio.Entrez``, and UniProt's XML with Python's own ElementTree. Both end up in the same record format, so every function behaves the same whichever database a record came from:

* **Variants** come from NCBI's variant regions or UniProt's sequence-variant features, and are classified the same way (see :doc:`records`).
* **Isoforms** are rebuilt locally. Each splice annotation has an ID (``VSP_...``) and each isoform lists the IDs that make it, so geeneus applies exactly those edits to the canonical sequence, checking that each one fits (in range, not overlapping, and matching the residues it says it replaces). Isoforms that don't fit are skipped with a warning.
* **Domains** come from NCBI's Pfam annotations. UniProt records don't carry domain coordinates, so for those it's left until you ask (step 7).


7. Domains on demand
--------------------

The first time you ask for a UniProt-derived record's domains, geeneus asks InterPro for its Pfam matches (following InterPro's pages of results if there are lots) and labels them with the short Pfam names from the UniProt entry. The answer's cached on the record, so you only ever pay for that request once.


8. Gene loci on demand
----------------------

Neither database's protein records say where the gene is in the genome, so the first time you ask for a gene locus, geeneus sends the record's GeneID to NCBI Gene's esummary. A batch sends all its GeneIDs together, up to 200 per request. NCBI Gene gives coordinates 0-based and back to front for minus-strand genes, so geeneus converts them to 1-based, inclusive coordinates plus a strand. Loci are cached by GeneID rather than on each record, so a gene's isoforms share one lookup.


Every request, every time
-------------------------

All of the requests above go through the same HTTP client. Before each attempt it waits for a slot from that server's rate limiter, which is shared by the whole process. Then it sends the request with a timeout, and retries anything temporary with exponential backoff (see :doc:`servers`). A cut-off NCBI reply that won't parse counts as temporary too, so it gets retried as well.
