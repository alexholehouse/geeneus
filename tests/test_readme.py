"""Check that every interactive example in README.md still works.

The examples query the live servers, so these are ``network`` tests. As with
the docs examples, the README's placeholder email is swapped for
``GEENEUS_TEST_EMAIL`` (or no address at all), so it's never sent to NCBI.
"""

import doctest
import re
from pathlib import Path
from typing import Any

import pytest

from geeneus import Proteome
from tests.settings import TEST_EMAIL

pytestmark = pytest.mark.network

README_PATH = Path(__file__).resolve().parents[1] / "README.md"

# the interactive examples are the ```pycon fenced blocks; other blocks
# (shell commands, the API key placeholder) aren't meant to be run
PYCON_BLOCK_PATTERN = re.compile(r"^```pycon\n(.*?)^```", re.MULTILINE | re.DOTALL)


class ReadmeProteinManager(Proteome.ProteinManager):
    """A ProteinManager that ignores the email it's given and uses GEENEUS_TEST_EMAIL."""

    def __init__(self, email: str | None, *args: Any, **kwargs: Any) -> None:
        super().__init__(TEST_EMAIL, *args, **kwargs)


def readme_doctests(readme_text: str) -> list[doctest.DocTest]:
    """Turn each ```pycon block in the README into a doctest.

    Parameters
    ----------
    readme_text : str
        The contents of README.md.

    Returns
    -------
    list of doctest.DocTest
        One per block, in the order they appear. They all share one namespace,
        because later examples build on earlier ones (e.g. reusing ``manager``).
    """
    parser = doctest.DocTestParser()
    shared_namespace: dict[str, Any] = {}
    tests = []
    for block in PYCON_BLOCK_PATTERN.finditer(readme_text):
        # zero-based line of the block's first example, so failures point at the README
        first_line_index = readme_text.count("\n", 0, block.start(1))
        test = parser.get_doctest(block.group(1), shared_namespace, "README.md", str(README_PATH), first_line_index)
        # DocTest keeps a copy of the namespace it's given, so point it back at the shared one
        test.globs = shared_namespace
        tests.append(test)
    return tests


def test_readme_examples_work(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    tests = readme_doctests(README_PATH.read_text())
    assert tests, "README.md has no ```pycon examples to check"

    # one example saves a datastore to the current directory
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(Proteome, "ProteinManager", ReadmeProteinManager)

    failure_report: list[str] = []
    runner = doctest.DocTestRunner(optionflags=doctest.ELLIPSIS)
    for test in tests:
        runner.run(test, out=failure_report.append, clear_globs=False)

    assert runner.failures == 0, "".join(failure_report)
