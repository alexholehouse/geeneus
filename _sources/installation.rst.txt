Installation
============

geeneus needs **Python 3.11 or newer**. Install it with pip, ideally into a virtual environment (no ``sudo`` needed!):

.. code-block:: bash

   pip install geeneus

That also pulls in the two things geeneus depends on: `Biopython <https://biopython.org/>`_ (1.81 or newer, used to parse NCBI's XML) and `requests <https://requests.readthedocs.io/en/latest/>`_ (for all the actual talking to servers).

To upgrade an existing install:

.. code-block:: bash

   pip install --upgrade geeneus


Installing from source
----------------------

If you want the development version, clone the repository and install from its root directory:

.. code-block:: bash

   git clone https://github.com/alexholehouse/geeneus.git
   cd geeneus
   pip install .

   # or, if you're going to work on geeneus itself, an editable install
   # with the testing/linting tools and the docs toolchain thrown in
   pip install -e ".[dev,docs]"

See :doc:`development` for running the tests and building these docs.


Checking it worked
------------------

.. code-block:: python

   import geeneus
   print(geeneus.__version__)    # e.g. 0.2.1

If that prints a version number you're good to go - head over to :doc:`quickstart`.
