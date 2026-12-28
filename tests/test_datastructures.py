"""CaseInsensitiveDict."""

import pytest

from geeneus.backend.DataStructures import CaseInsensitiveDict


def test_lookup_ignores_case() -> None:
    mapping = CaseInsensitiveDict({"Np_002736": 1})
    assert mapping["NP_002736"] == 1
    assert mapping["np_002736"] == 1
    assert "nP_002736" in mapping
    assert mapping.get("missing") is None


def test_keys_are_upper_case_and_original_case_is_kept() -> None:
    mapping = CaseInsensitiveDict({"Np_002736": 1, "P42685": 2})
    assert sorted(mapping) == ["NP_002736", "P42685"]
    assert len(mapping) == 2
    assert mapping.actual_key_case("np_002736") == "Np_002736"
    assert mapping.actual_key_case("absent") is None


def test_is_read_only() -> None:
    mapping = CaseInsensitiveDict({"A": 1})
    with pytest.raises(TypeError):
        mapping["B"] = 2  # type: ignore[index]


def test_non_string_keys_are_never_contained() -> None:
    integer_key: object = 1
    assert integer_key not in CaseInsensitiveDict({"1": 1})
