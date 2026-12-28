import unittest
import pytest

from tests.settings import TEST_EMAIL

# every test here talks to live servers; run them with `pytest -m network`
pytestmark = pytest.mark.network

import urllib.error
import urllib.request
from Bio import Entrez

from geeneus.backend import Networking

# The bare https://eutils.ncbi.nlm.nih.gov/entrez/eutils/ folder now answers
# HTTP 400 (checked December 2026), so we ask einfo, the lightest real utility.
# Source: https://www.ncbi.nlm.nih.gov/books/NBK25499/ (EInfo)
NCBI_EINFO_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi"

class TestNetworkingFunctions(unittest.TestCase):

    # Build manager object for all tests here
    def setUp(self):
        pass

    def test_internet_is_working_up(self):
        try:
            self.assertEqual(200, urllib.request.urlopen("http://www.google.com").getcode())
        except IOError:
            self.fail("Unable to connect to internet")

    def test_NCBI_is_up(self):
        try:
            self.assertEqual(200, urllib.request.urlopen(NCBI_EINFO_URL).getcode())
        except IOError:
            self.fail("Unable to connect to the eutils base connection")

    def test_ENTREZ_efetch(self):
        Entrez.email = TEST_EMAIL
        try:
            handle = Entrez.efetch(db="protein", id="NP_005566",  retmode="xml")
        except urllib.error.HTTPError:
            self.fail("ENTREZ efetch to the protein database doesn't seem to be work")
            return

