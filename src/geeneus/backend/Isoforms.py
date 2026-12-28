# Isoform sequence reconstruction (private)
#
# Copyright 2012-2026 by Alex Holehouse - see LICENSE for more info
# Contact at alex.holehouse@wustl.edu

"""Rebuild isoform sequences from splice-variant annotations.

Both NCBI (GenPept) and UniProt records describe each alternative isoform as
a set of splice events (``VSP_xxxxxx`` IDs) applied to the canonical sequence,
where every event either removes a region ("Missing") or swaps it for new
residues. All event coordinates refer to the *canonical* sequence, so an
isoform is built by walking along the canonical sequence once and splicing in
each event in order. This replaces the original offset-vector algorithm with
something linear in sequence length that's much easier to check.

This module is pure computation; the NCBI and UniProt parsers turn their own
record formats into ``SpliceEvent`` and ``IsoformDescription`` objects.
"""

import logging
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

logger = logging.getLogger(__name__)


class IsoformAnnotationError(Exception):
    """Raised when splice annotations can't be turned into a sequence."""


@dataclass(frozen=True)
class SpliceEvent:
    """One splice event, in canonical-sequence coordinates.

    Attributes
    ----------
    event_id : str
        UniProt splice event ID, e.g. ``"VSP_056496"``.
    start : int
        0-based index of the first canonical residue the event changes.
    stop : int
        0-based, exclusive index of the end of the changed region.
    replacement : str
        Residues found in the isoform in place of ``canonical[start:stop]``.
        An empty string means the region is missing from the isoform.
    original : str or None
        Canonical residues as written in the annotation, used as a sanity
        check. None when the annotation doesn't spell them out (e.g. for
        "Missing" events).
    """

    event_id: str
    start: int
    stop: int
    replacement: str
    original: str | None = None


@dataclass(frozen=True)
class IsoformDescription:
    """An isoform, described as a set of splice events.

    Attributes
    ----------
    isoform_id : str
        Isoform accession, e.g. ``"P42685-2"``.
    name : str
        Isoform name as given by UniProt, e.g. ``"2"`` or ``"Beta-4B"``.
    event_ids : tuple of str
        The splice events that turn the canonical sequence into this isoform.
    """

    isoform_id: str
    name: str
    event_ids: tuple[str, ...]


def _check_event_fits(canonical_sequence: str, event: SpliceEvent) -> None:
    """Check a splice event lies within the sequence and matches it.

    Parameters
    ----------
    canonical_sequence : str
        The canonical sequence the event refers to.
    event : SpliceEvent
        Event to check.

    Raises
    ------
    IsoformAnnotationError
        If the event's coordinates fall outside the sequence or its annotated
        original residues differ from the canonical sequence.
    """
    if not 0 <= event.start < event.stop <= len(canonical_sequence):
        raise IsoformAnnotationError(
            f"{event.event_id} spans residues {event.start + 1}-{event.stop}, "
            f"outside a sequence of length {len(canonical_sequence)}"
        )

    if event.original is None:
        return

    canonical_region = canonical_sequence[event.start : event.stop]
    if canonical_region.upper() != event.original.upper():
        raise IsoformAnnotationError(
            f"{event.event_id} says residues {event.start + 1}-{event.stop} are "
            f"'{event.original}' but the canonical sequence has '{canonical_region}'"
        )


def build_isoform_sequence(canonical_sequence: str, events: Sequence[SpliceEvent]) -> str:
    """Apply a set of splice events to the canonical sequence.

    Parameters
    ----------
    canonical_sequence : str
        The canonical (displayed) protein sequence.
    events : sequence of SpliceEvent
        Events that define the isoform, in any order. They must not overlap,
        because every event's coordinates refer to the canonical sequence.

    Returns
    -------
    str
        The isoform sequence, in the same case as ``canonical_sequence`` for
        unchanged regions and lower case for spliced-in residues.

    Raises
    ------
    IsoformAnnotationError
        If any event doesn't fit the sequence or two events overlap.
    """
    ordered_events = sorted(events, key=lambda event: event.start)

    pieces = []
    position = 0
    for event in ordered_events:
        _check_event_fits(canonical_sequence, event)

        if event.start < position:
            raise IsoformAnnotationError(
                f"{event.event_id} (from residue {event.start + 1}) overlaps an "
                f"earlier splice event ending at residue {position}"
            )

        # keep everything up to the event, then swap in the isoform residues
        pieces.append(canonical_sequence[position : event.start])
        pieces.append(event.replacement.lower())
        position = event.stop

    pieces.append(canonical_sequence[position:])
    return "".join(pieces)


def build_isoforms(
    canonical_sequence: str,
    descriptions: Sequence[IsoformDescription],
    events_by_id: Mapping[str, SpliceEvent],
    accession: str,
) -> dict[str, list[str]]:
    """Build every described isoform for a protein.

    Isoforms that can't be built (missing or inconsistent annotation) are
    skipped with a warning naming the isoform and the problem, rather than
    failing the whole record.

    Parameters
    ----------
    canonical_sequence : str
        The canonical protein sequence (lower case, as stored by geeneus).
    descriptions : sequence of IsoformDescription
        The non-canonical isoforms listed in the record.
    events_by_id : mapping of str to SpliceEvent
        Every splice event in the record, keyed by its VSP ID.
    accession : str
        Accession of the record, used only in warning messages.

    Returns
    -------
    dict of str to list of str
        Maps each isoform ID (e.g. ``"P42685-2"``) to ``[name, sequence]``,
        with the sequence in lower case. This is the format geeneus has always
        returned from ``get_isoforms()``.
    """
    isoforms: dict[str, list[str]] = {}

    for description in descriptions:
        missing_events = [event_id for event_id in description.event_ids if event_id not in events_by_id]
        if missing_events:
            logger.warning(
                "Skipping isoform %s of %s: its splice events %s aren't in the record",
                description.isoform_id,
                accession,
                ", ".join(missing_events),
            )
            continue

        events = [events_by_id[event_id] for event_id in description.event_ids]
        try:
            sequence = build_isoform_sequence(canonical_sequence, events)
        except IsoformAnnotationError as error:
            logger.warning("Skipping isoform %s of %s: %s", description.isoform_id, accession, error)
            continue

        isoforms[description.isoform_id] = [description.name, sequence.lower()]

    return isoforms
