# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Small data structures used in geeneus' return values (private)."""

from collections.abc import Iterator, Mapping
from typing import TypeVar

V = TypeVar("V")


class CaseInsensitiveDict(Mapping[str, V]):
    """Read-only dictionary whose string keys are matched case-insensitively.

    Batch functions return one of these so ``results["p42685"]`` and
    ``results["P42685"]`` find the same entry, whatever case the accession was
    passed in with.

    Parameters
    ----------
    d : mapping of str to V
        Contents. If two keys differ only in case, the last one wins.
    """

    def __init__(self, d: Mapping[str, V]) -> None:
        self._d = dict(d)
        self._s = {key.upper(): key for key in self._d}

    def __contains__(self, k: object) -> bool:
        return isinstance(k, str) and k.upper() in self._s

    def __len__(self) -> int:
        return len(self._s)

    def __iter__(self) -> Iterator[str]:
        return iter(self._s)

    def __getitem__(self, k: str) -> V:
        return self._d[self._s[k.upper()]]

    def actual_key_case(self, k: str) -> str | None:
        """Return the key as originally written, or None if it's absent.

        Parameters
        ----------
        k : str
            Key in any case.

        Returns
        -------
        str or None
            The stored key.
        """
        return self._s.get(k.upper())

    def __repr__(self) -> str:
        return repr({key.upper(): value for key, value in self._d.items()})
