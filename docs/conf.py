"""Sphinx configuration for the geeneus documentation.

Build the HTML with ``make html`` and run every example against the live
servers with ``make doctest`` (both from this directory).
"""

import os
import sys

DOCS_DIR = os.path.dirname(os.path.abspath(__file__))

# build the docs from this checkout of geeneus rather than an installed copy
sys.path.insert(0, os.path.join(DOCS_DIR, "..", "src"))

# recorded server responses, used by examples that need a downloaded file
TEST_DATA_DIR = os.path.normpath(os.path.join(DOCS_DIR, "..", "tests", "data"))

from geeneus._version import __version__  # noqa: E402

project = "geeneus"
author = "Alex Holehouse"
copyright = "2012-2026, Alex Holehouse"
version = __version__
release = __version__

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.intersphinx",
    "sphinx.ext.viewcode",
    "sphinx.ext.doctest",
]

exclude_patterns = ["_build"]

# -- HTML ------------------------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_title = f"geeneus {release}"
html_theme_options = {"navigation_depth": 3}

# -- API docs (NumPy-style docstrings) ---------------------------------------

napoleon_google_docstring = False
napoleon_numpy_docstring = True
autodoc_member_order = "bysource"
autodoc_typehints = "signature"

intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "requests": ("https://requests.readthedocs.io/en/latest/", None),
}

# -- Doctests ----------------------------------------------------------------

# The examples make managers with a placeholder address. When the doctests
# run, the address is swapped for GEENEUS_TEST_EMAIL (or nothing at all) so a
# made-up contact address is never sent to NCBI. Everything else runs exactly
# as written, against the live servers. TEST_DATA_DIR is handed to the examples
# that need a downloaded file to work with.
doctest_global_setup = f"""
import os
from geeneus import Proteome

TEST_DATA_DIR = {TEST_DATA_DIR!r}

if not getattr(Proteome.ProteinManager, "_swaps_docs_email", False):

    class _DocsProteinManager(Proteome.ProteinManager):
        _swaps_docs_email = True

        def __init__(self, email, *args, **kwargs):
            super().__init__(os.environ.get("GEENEUS_TEST_EMAIL"), *args, **kwargs)

    Proteome.ProteinManager = _DocsProteinManager
"""
