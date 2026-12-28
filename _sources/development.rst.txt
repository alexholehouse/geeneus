Working on geeneus
==================

Bug reports and fixes are very welcome over on `GitHub <https://github.com/alexholehouse/geeneus>`_. Here's how to get set up.


Setting up
----------

Clone the repository and do an editable install with the development and docs extras:

.. code-block:: bash

   git clone https://github.com/alexholehouse/geeneus.git
   cd geeneus
   pip install -e ".[dev,docs]"


How the repository is laid out
------------------------------

geeneus uses the standard ``src/`` layout:

.. code-block:: text

   geeneus/
   ├── pyproject.toml        # packaging, dependencies and tool settings (pytest, ruff, mypy)
   ├── README.md
   ├── CHANGES.txt
   ├── LICENSE.txt
   ├── MANIFEST.in           # extra files for the source distribution
   ├── .readthedocs.yaml     # Read the Docs build settings
   ├── .github/workflows/    # GitHub Actions: tests on Python 3.11-3.15, ruff and mypy, and publishing these docs
   ├── src/
   │   └── geeneus/          # the package itself
   │       ├── Proteome.py   # ProteinManager, the public API
   │       ├── Genome.py     # GeneManager (not implemented)
   │       └── backend/      # networking, parsing and record handling
   ├── tests/
   │   ├── conftest.py       # the replay server and shared fixtures
   │   ├── data/             # recorded server responses
   │   ├── test_*.py         # the offline test-suite (plus test_readme.py, which is live)
   │   └── legacy/           # the original live-server tests
   └── docs/                 # these docs

``pytest`` is set up to import geeneus straight from ``src/``, so the tests always run against your checkout, even if some other copy of geeneus is installed.


Running the tests
-----------------

The default test-suite runs offline against recorded server responses (in ``tests/data``), so it's quick and needs no network connection:

.. code-block:: bash

   pytest

The original tests from 0.1.x (in ``tests/legacy``) talk to the live NCBI, UniProt and InterPro servers. They're marked ``network`` and skipped by default. To run them:

.. code-block:: bash

   GEENEUS_TEST_EMAIL="your.email@example.com" pytest -m network

The same marker covers ``tests/test_readme.py``, which runs every example in ``README.md`` (so the README can't drift out of date without a test noticing).

``GEENEUS_TEST_EMAIL`` is the contact address sent to NCBI. It's optional, but please set it to a real address when running against the live servers. Some of the live tests check values that the databases update from time to time, so a failure there might just mean a record has changed.


Linting and type checking
-------------------------

.. code-block:: bash

   ruff check
   ruff format --check
   mypy .

geeneus is fully type annotated (it ships a ``py.typed`` marker) and ``mypy`` runs in strict mode.


Building the docs
-----------------

From the ``docs`` directory:

.. code-block:: bash

   make html       # builds into docs/_build/html
   make doctest    # runs every example in these docs

Warnings are treated as errors, so a broken cross-reference fails the build.

``make doctest`` runs the examples against the live servers, so it needs a network connection and takes a minute or so. The examples are written with a placeholder email address. When they run it's replaced with ``GEENEUS_TEST_EMAIL`` (or no address at all, if that isn't set), so nothing made up ever gets sent to NCBI. Like the live tests, an example can start failing if a record changes upstream - when that happens, check the new value and update the example.

Every push to master rebuilds the docs and publishes them to the homepage, https://alexholehouse.github.io/geeneus/ (that's ``.github/workflows/docs.yml``, which commits the built site to the ``gh-pages`` branch). They're also set up to build on `Read the Docs <https://readthedocs.org/>`_ from ``.readthedocs.yaml`` in the repository root, if that's ever switched on.


Releasing
---------

1. Bump the version in ``geeneus/_version.py`` (that's the only place it lives).
2. Add an entry to ``CHANGES.txt``.
3. Run the checks above, plus ``pytest -m network`` and ``make doctest``.
4. Build and upload:

   .. code-block:: bash

      pip install build twine
      python -m build
      twine upload dist/*
