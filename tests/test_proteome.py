"""The public ProteinManager API and the package itself (offline)."""

import os
import subprocess
import sys
from pathlib import Path

import pytest

import geeneus
from geeneus import Genome, Proteome
from geeneus.backend.DataStructures import CaseInsensitiveDict
from geeneus.backend.ProteinParser import ProteinRequestParser
from tests.conftest import ReplayServer


@pytest.fixture
def manager(replay_server: ReplayServer) -> Proteome.ProteinManager:
    """A ProteinManager wired to the replay server."""
    protein_manager = Proteome.ProteinManager("someone@example.com")
    protein_manager.datastore = ProteinRequestParser("someone@example.com", http=replay_server)
    return protein_manager


def test_import_is_quiet(capsys: pytest.CaptureFixture[str]) -> None:
    import importlib

    importlib.reload(geeneus)
    assert capsys.readouterr().out == ""
    assert geeneus.version == geeneus.__version__


def test_warnings_reach_stderr_without_any_logging_setup() -> None:
    # run in a fresh interpreter (pytest installs its own log handlers), importing
    # geeneus from the same place this test did
    script = "from geeneus import Proteome; Proteome.ProteinManager(None).get_protein_sequence('FAKETEST')"
    package_parent_dir = str(Path(geeneus.__file__).resolve().parents[1])
    env = {**os.environ, "PYTHONPATH": package_parent_dir}
    completed = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, check=True, env=env)
    assert "FAKETEST" in completed.stderr


def test_accessions_are_case_insensitive(manager: Proteome.ProteinManager) -> None:
    assert manager.get_protein_sequence("np_002736") == manager.get_protein_sequence("NP_002736")


def test_integer_gis_are_accepted(manager: Proteome.ProteinManager) -> None:
    assert manager.get_protein_sequence_length(1842230) == 393


def test_error_and_exists_dont_download(manager: Proteome.ProteinManager, replay_server: ReplayServer) -> None:
    assert manager.error("NP_002736") is None
    assert manager.exists("NP_002736") is None
    assert replay_server.calls == []

    manager.get_protein_name("NP_002736")

    assert manager.error("NP_002736") is False
    assert manager.exists("NP_002736") is True
    assert manager.has_key("NP_002736")


def test_sequence_length_of_a_missing_record_is_none(manager: Proteome.ProteinManager) -> None:
    assert manager.get_protein_sequence_length("ZZZ99999") is None


def test_batch_functions(manager: Proteome.ProteinManager, replay_server: ReplayServer) -> None:
    sequences = manager.batch_get_protein_sequence(["NP_002736", "aab29246"])
    names = manager.batch_get_protein_name(["NP_002736", "aab29246"])
    variants = manager.batch_get_variants(["Q13480"])

    assert isinstance(sequences, CaseInsensitiveDict)
    assert sequences["AAB29246"] == manager.get_protein_sequence("AAB29246")
    assert names["aab29246"] == "p21 [Homo sapiens]"
    assert len(variants["Q13480"] or []) == 5
    assert len(replay_server.calls) == 2


def test_gene_locus_functions(manager: Proteome.ProteinManager, replay_server: ReplayServer) -> None:
    locus = manager.get_gene_locus("np_002736")
    loci = manager.batch_get_gene_locus(["NP_002736", "p42685"])

    assert locus is not None and locus["chromosome"] == "22"
    assert isinstance(loci, CaseInsensitiveDict)
    assert loci["np_002736"] == locus
    assert (loci["P42685"] or {}).get("map_location") == "6q22.1"


def test_empty_batch(manager: Proteome.ProteinManager, replay_server: ReplayServer) -> None:
    assert manager.batch_get_protein_sequence([]) == {}
    assert replay_server.calls == []


def test_gene_manager_says_its_not_implemented() -> None:
    with pytest.raises(NotImplementedError):
        Genome.GeneManager("someone@example.com")
