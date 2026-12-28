# geeneus

**Remote protein record access made simple.**

[![tests](https://github.com/alexholehouse/geeneus/actions/workflows/tests.yml/badge.svg)](https://github.com/alexholehouse/geeneus/actions/workflows/tests.yml)
[![PyPI](https://img.shields.io/pypi/v/geeneus)](https://pypi.org/project/geeneus/)
[![Python versions](https://img.shields.io/pypi/pyversions/geeneus)](https://pypi.org/project/geeneus/)
[![License](https://img.shields.io/github/license/alexholehouse/geeneus)](https://github.com/alexholehouse/geeneus/blob/master/LICENSE.txt)
[![Project status: active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![Ruff](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/astral-sh/ruff/main/assets/badge/v2.json)](https://github.com/astral-sh/ruff)
[![Checked with mypy](https://www.mypy-lang.org/static/mypy_badge.svg)](https://mypy-lang.org/)

geeneus gets you protein information (sequences, names, genes, variants, domains, isoforms and a bunch more) from nothing but an accession number. You hand it an accession, and it works out which database to ask, parses what comes back, caches it, and keeps every request within the servers' rate limits. NCBI, UniProt and InterPro all sit behind the same handful of functions, so your code never has to care where a record actually came from.

## Features

- **One interface, three databases.** NCBI's E-utilities, UniProt and InterPro, with automatic fallback to UniProt when NCBI doesn't have a record.
- **Pretty much any accession.** RefSeq, UniProt, GI, GenBank/EMBL/DDBJ protein IDs and PDB chains, in any case.
- **The whole record.** Sequences, names, genes and their genomic loci, sequence variants, Pfam domains, isoform sequences, cross-references, taxonomy and more, in the same format whichever database it came from.
- **Fast batch lookups.** Up to 200 accessions per request, so 1,000 proteins takes 5 requests instead of 1,000.
- **Caching built in.** Each record is downloaded once, and the whole cache can be saved to disk and loaded back later.
- **A polite client.** Stays under NCBI's rate limits across every manager and thread in your process, and retries temporary failures with exponential backoff.
- **Typed.** Ships type hints and is checked with mypy in strict mode.

## Installation

```bash
pip install geeneus
```

geeneus needs Python 3.11 or newer. pip pulls in its two dependencies, [Biopython](https://biopython.org/) and [requests](https://requests.readthedocs.io/en/latest/), for you.

## Quickstart

Everything goes through a `ProteinManager`. Make one with your email address (NCBI asks for a contact address with every request, so they can get in touch if a script misbehaves rather than just blocking it), then ask it about proteins:

```pycon
>>> from geeneus import Proteome
>>> manager = Proteome.ProteinManager("your.email@example.com")
>>> manager.get_protein_name("NP_002736")
'mitogen-activated protein kinase 1 [Homo sapiens]'
>>> manager.get_gene_name("P42685")
'FRK'
>>> manager.get_protein_sequence("P42685")[:30]
'msnicqrlweylepylpclsteadkstvie'
>>> manager.get_species(1842230)            # GIs work as plain numbers
'Cricetulus griseus'
```

The first call for each protein downloads its record, and everything after that comes straight from the cache.

### Lots of proteins? Use a batch

```pycon
>>> names = manager.batch_get_protein_name(["NP_002736", "P42685", "AAB29246", "1842230"])
>>> names["aab29246"]                       # results are case-insensitive
'p21 [Homo sapiens]'
```

A batch fetches everything it needs in as few requests as possible. Every record it fetches is cached too, so you can batch-fetch once and then use any of the other functions without making another request.

### Variants, domains and isoforms

```pycon
>>> variant = manager.get_variants("P42685")[0]
>>> variant["location"], variant["variant"], variant["type"]
(100, 'I -> V', 'Substitution (single)')
>>> [(domain["label"], domain["start"], domain["stop"]) for domain in manager.get_domains("AAC53040")]
[('P53_TAD', 6, 30), ('P53_tetramer', 319, 357)]
>>> sorted(manager.get_isoforms("Q9UQB8"))
['Q9UQB8-2', 'Q9UQB8-3', 'Q9UQB8-4', 'Q9UQB8-5', 'Q9UQB8-6']
```

### It doesn't matter where a record lives

```pycon
>>> manager.get_ID_type("A6NC57")
[7, 'UniProtKB/Swiss-Prot']
>>> manager.get_record_source("A6NC57")     # NCBI doesn't mirror this one, so it came from UniProt
'UniProt'
>>> manager.get_protein_name("A6NC57")
'Ankyrin repeat domain-containing protein 62'
>>> manager.get_protein_name("2YMB_A")      # PDB chains work too
'Chain A, MIT DOMAIN-CONTAINING PROTEIN 1'
```

### When there's nothing to find

```pycon
>>> manager.get_protein_name("ZZZ99999") is None      # well formed, but not assigned to anything
True
>>> manager.exists("ZZZ99999"), manager.error("ZZZ99999")
(False, False)
```

`error()` is only `True` when a request actually failed (even after retrying), so you can tell "doesn't exist" apart from "try again later". Either way you get `None` back, plus a warning explaining why.

### Save the cache for later

```pycon
>>> print(manager.save_datastore("my_proteins"))
my_proteins.pi
>>> later = Proteome.ProteinManager("your.email@example.com")
>>> later.load_datastore("my_proteins.pi")
>>> later.get_protein_name("AAB29246")      # straight from the file, no request needed
'p21 [Homo sapiens]'
```

Datastores are saved with Python's `pickle`, so only ever load ones you made yourself.

## Rate limits and retries

geeneus deals with server etiquette for you:

- NCBI allows 3 requests a second (10 with an API key), and geeneus stays about 10% under that. UniProt and InterPro are capped at 5 a second each.
- The limits are shared by every manager and thread in your Python process, so running lots of them side by side doesn't multiply your request rate.
- Timeouts, HTTP 429 and server errors are retried with exponential backoff (2, 4, 8 s and so on), or for as long as the server's `Retry-After` header asks.

If you've got an [NCBI API key](https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities/), pass it in for the higher limit:

```python
manager = Proteome.ProteinManager("your.email@example.com", api_key="YOUR_NCBI_API_KEY")
```

geeneus reports problems (invalid accessions, failed lookups and so on) through Python's `logging` module under the `geeneus` logger. Warnings show up in your terminal by default, and to see everything it's doing:

```python
import logging

logging.basicConfig(level=logging.INFO)
```

## Documentation

The full documentation (a user guide, the API reference, notes on how it all works and a page of known quirks) is at **https://alexholehouse.github.io/geeneus/**. It's rebuilt from [`docs/`](https://github.com/alexholehouse/geeneus/tree/master/docs) every time master changes. To build it yourself from a clone of the repository:

```bash
pip install ".[docs]"
make -C docs html        # then open docs/_build/html/index.html
```

Coming from geeneus 0.1.x? Have a look at [what's changed](https://github.com/alexholehouse/geeneus/blob/master/docs/upgrading.rst) first. The full release history is in [CHANGES.txt](https://github.com/alexholehouse/geeneus/blob/master/CHANGES.txt).

## Development

```bash
git clone https://github.com/alexholehouse/geeneus.git
cd geeneus
pip install -e ".[dev,docs]"

pytest                    # the offline test-suite, no network needed
pytest -m network         # the live-server tests, including every example in this README
ruff check && ruff format --check && mypy .
```

Set `GEENEUS_TEST_EMAIL` to your own address before running the live tests, since it's the contact address sent to NCBI. There's more in the [development guide](https://github.com/alexholehouse/geeneus/blob/master/docs/development.rst).

## About

geeneus was developed by [Alex Holehouse](https://holehouse.org) at [Washington University in St. Louis](https://washu.edu/) as part of the Naegle lab. It's licensed under the GNU General Public License, version 2 or (at your option) any later version (GPL-2.0-or-later) - see [LICENSE.txt](https://github.com/alexholehouse/geeneus/blob/master/LICENSE.txt).
