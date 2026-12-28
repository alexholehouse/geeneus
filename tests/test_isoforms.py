"""Isoform reconstruction from splice events."""

import logging

import pytest

from geeneus.backend.Isoforms import (
    IsoformAnnotationError,
    IsoformDescription,
    SpliceEvent,
    build_isoform_sequence,
    build_isoforms,
)

CANONICAL = "mabcdefghij"


def test_substitution_deletion_and_insertion() -> None:
    events = [
        # replace "bc" (positions 2-3, 0-based 2:4) with "XYZ"
        SpliceEvent("VSP_1", 2, 4, "XYZ", "BC"),
        # delete "fg"
        SpliceEvent("VSP_2", 6, 8, ""),
    ]
    assert build_isoform_sequence(CANONICAL, events) == "maxyzdehij"


def test_events_are_applied_in_sequence_order_whatever_order_they_arrive_in() -> None:
    forwards = [SpliceEvent("VSP_1", 1, 2, "Q"), SpliceEvent("VSP_2", 9, 11, "")]
    assert build_isoform_sequence(CANONICAL, forwards) == build_isoform_sequence(CANONICAL, forwards[::-1])


def test_no_events_gives_the_canonical_sequence() -> None:
    assert build_isoform_sequence(CANONICAL, []) == CANONICAL


def test_overlapping_events_are_rejected() -> None:
    events = [SpliceEvent("VSP_1", 1, 5, ""), SpliceEvent("VSP_2", 4, 6, "")]
    with pytest.raises(IsoformAnnotationError, match="overlap"):
        build_isoform_sequence(CANONICAL, events)


def test_event_past_the_end_is_rejected() -> None:
    with pytest.raises(IsoformAnnotationError):
        build_isoform_sequence(CANONICAL, [SpliceEvent("VSP_1", 8, 20, "")])


def test_event_whose_original_residues_disagree_is_rejected() -> None:
    # the canonical sequence has "bc" here, not "QQ" (e.g. annotation for an older sequence version)
    with pytest.raises(IsoformAnnotationError):
        build_isoform_sequence(CANONICAL, [SpliceEvent("VSP_1", 2, 4, "XY", "QQ")])


def test_build_isoforms_skips_unbuildable_isoforms_loudly(caplog: pytest.LogCaptureFixture) -> None:
    descriptions = [
        IsoformDescription("TEST-2", "Short", ("VSP_1",)),
        IsoformDescription("TEST-3", "Broken", ("VSP_MISSING",)),
    ]
    events = {"VSP_1": SpliceEvent("VSP_1", 0, 1, "")}

    with caplog.at_level(logging.WARNING):
        isoforms = build_isoforms(CANONICAL, descriptions, events, "TEST")

    assert isoforms == {"TEST-2": ["Short", "abcdefghij"]}
    assert "TEST-3" in caplog.text
