"""Editing a sequence, with the annotations kept honest.

Changing bases is the easy half.  The half that goes wrong is what
happens to the features afterwards: a promoter that should slide along, a
CDS that should grow, a tag that was deleted and should disappear rather
than shrink to nothing, a stored ``/translation`` that is now a protein
the molecule no longer encodes.  Getting that wrong is worse than refusing
to edit at all, because the map still looks right.

Every operation here returns a new :class:`Record` and leaves the one it
was given untouched, so the caller can keep the old one for undo.

Boundaries
----------
An insertion is placed *between* bases, so a position on the boundary of a
feature has to go one way or the other.  The rule, consistently:

* at a feature's start, the insertion goes **before** the feature -- the
  feature slides along;
* at a feature's end, the insertion goes **after** it -- the feature does
  not grow;
* strictly inside, the feature **grows** to contain the new bases.

That is what makes "insert a tag at the start of this CDS" and "insert a
linker at its end" both do what the words say.

Deletions
---------
A feature wholly inside a deletion is removed, not shrunk to zero.  One
partly inside is truncated to what survives.  Both are reported in
:attr:`EditResult.warnings`, because a feature quietly disappearing from a
map is how people lose track of what a construct contains.

Reading frames and stale translations
-------------------------------------
An edit that changes a CDS by other than a multiple of three shifts its
reading frame; the CDS is still there, still drawn, and now nonsense.  It
is reported.

A ``/translation`` qualifier is the submitter's protein, and
``Feature.translation`` returns it in preference to translating the bases
-- which is right until the bases change underneath it.  Any feature
touched by an edit therefore loses its stored translation, and is told so,
rather than displaying a protein the sequence no longer encodes.

Circular molecules
------------------
An edit may cross the origin, and so may a feature.  Both are handled by
rotating the molecule so the edit starts at position 0, doing the work,
and reporting that the numbering moved -- which it must, since base 1 was
part of what changed.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace as _dataclass_replace

from .features import Feature, Record
from .seq import DnaSeq, reverse_complement


@dataclass(frozen=True)
class EditResult:
    """A new record, and everything the user needs to be told about it."""

    record: Record
    warnings: list[str] = field(default_factory=list)
    removed: list[str] = field(default_factory=list)
    truncated: list[str] = field(default_factory=list)
    origin_shift: int = 0

    def __str__(self) -> str:
        if not self.warnings:
            return "edited, no annotations affected"
        return "; ".join(self.warnings)


def _copy_feature(feature: Feature, start: int, end: int) -> Feature:
    return Feature(
        start=start,
        end=end,
        strand=feature.strand,
        type=feature.type,
        label=feature.label,
        qualifiers={k: list(v) for k, v in feature.qualifiers.items()},
        color=feature.color,
    )


def _new_record(
    old: Record, bases: str, features: list[Feature]
) -> Record:
    return Record(
        seq=DnaSeq(bases, old.seq.circular, old.seq.name),
        features=features,
        description=old.description,
        accession=old.accession,
        metadata=dict(old.metadata),
    )


def _drop_stale_translation(feature: Feature, warnings: list[str]) -> None:
    """A stored protein does not survive a change to the bases under it."""
    if feature.qualifiers.pop("translation", None) is not None:
        warnings.append(
            f"{feature.display_label}: stored translation dropped, "
            "it no longer matches the sequence"
        )


def _check_frame(
    feature: Feature, old_length: int, new_length: int, warnings: list[str]
) -> None:
    """Warn when a CDS changed by other than a whole codon.

    The test is on the *change*, not on the new length.  A CDS annotated
    without its stop, or a partial one from a fragment, is not a multiple
    of three to begin with, and refusing to mention a frameshift in it
    would be silence exactly where the edit did the damage.  Equally, an
    edit of three bases leaves the frame alone whatever the length was.
    """
    if feature.type != "CDS":
        return
    if (new_length - old_length) % 3 != 0:
        warnings.append(
            f"{feature.display_label}: changed by "
            f"{new_length - old_length:+d} bp -- the reading frame is shifted"
        )


# ---------------------------------------------------------------------------
# Origin
# ---------------------------------------------------------------------------


def set_origin(record: Record, new_origin: int) -> EditResult:
    """Renumber a circular molecule so ``new_origin`` becomes base 1.

    Nothing about the molecule changes: this is the same DNA with different
    numbers on it.  It is a separate operation from turning the map, which
    changes only the picture -- somebody photographing a feature at the top
    must not silently renumber their plasmid, and somebody renumbering it
    on purpose must get new numbers everywhere, including in an export.
    """
    if not record.seq.circular:
        raise ValueError("only a circular molecule can be renumbered")
    n = len(record.seq)
    if n == 0:
        raise ValueError("an empty molecule has no origin")
    k = new_origin % n
    if k == 0:
        return EditResult(record=_new_record(
            record, record.seq.bases,
            [_copy_feature(f, f.start, f.end) for f in record.features],
        ))

    bases = record.seq.bases[k:] + record.seq.bases[:k]
    features = [
        _copy_feature(f, (f.start - k) % n, (f.end - k) % n)
        for f in record.features
    ]
    return EditResult(
        record=_new_record(record, bases, features),
        warnings=[f"renumbered from base {k + 1}; every coordinate has moved"],
        origin_shift=k,
    )


# ---------------------------------------------------------------------------
# Insertion
# ---------------------------------------------------------------------------


def insert(record: Record, at: int, bases: str) -> EditResult:
    """Insert ``bases`` before position ``at`` (0-based)."""
    seq = record.seq
    n = len(seq)
    addition = "".join(str(bases).split()).upper()
    if not addition:
        raise ValueError("nothing to insert")
    DnaSeq(addition)  # validates the characters, with the usual message

    if seq.circular:
        at %= n or 1
    elif not 0 <= at <= n:
        raise IndexError(f"position {at} outside a {n} bp linear sequence")

    new_bases = seq.bases[:at] + addition + seq.bases[at:]
    new_seq = DnaSeq(new_bases, seq.circular, seq.name)
    added = len(addition)
    warnings: list[str] = []
    features: list[Feature] = []

    def moved(position: int, is_end: bool) -> int:
        """Where an old boundary ends up.

        A start at the insertion point moves with the inserted bases (they
        go before the feature); an end at the insertion point stays (they
        go after it).  Everything strictly past the point shifts.  That one
        asymmetry is the whole boundary rule, and it holds for a wrapping
        feature too, whose two edges are just two positions.
        """
        if is_end:
            return position + added if position > at else position
        return position + added if position >= at else position

    for feature in record.features:
        old_length = feature.length(seq)
        new_feature = _copy_feature(
            feature, moved(feature.start, False), moved(feature.end, True)
        )
        new_length = new_feature.length(new_seq)

        if new_length != old_length:
            _drop_stale_translation(new_feature, warnings)
            _check_frame(feature, old_length, new_length, warnings)
            warnings.append(
                f"{feature.display_label}: grew from {old_length} to "
                f"{new_length} bp"
            )
        features.append(new_feature)

    return EditResult(record=_new_record(record, new_bases, features),
                      warnings=warnings)


# ---------------------------------------------------------------------------
# Deletion
# ---------------------------------------------------------------------------


def delete(record: Record, start: int, end: int) -> EditResult:
    """Delete the half-open span ``[start, end)``.

    On a circular molecule the span may cross the origin, in which case the
    molecule is renumbered first -- base 1 is part of what is being
    deleted, so it cannot survive -- and the result says so.
    """
    seq = record.seq
    n = len(seq)
    if n == 0:
        raise ValueError("nothing to delete")

    prefix_warnings: list[str] = []
    origin_shift = 0
    if seq.circular:
        start %= n
        end %= n
        if start > end:
            # Rotate so the deletion is one contiguous block from base 1.
            rotated = set_origin(record, start)
            record = rotated.record
            origin_shift = rotated.origin_shift
            prefix_warnings = list(rotated.warnings)
            seq = record.seq
            end = (end - start) % n
            start = 0
        elif start == end:
            raise ValueError("an empty span: nothing would be deleted")
    else:
        if not 0 <= start <= end <= n:
            raise ValueError(f"span {start}..{end} is outside a {n} bp sequence")
        if start == end:
            raise ValueError("an empty span: nothing would be deleted")

    removed_length = end - start
    if removed_length >= n:
        raise ValueError("that would delete the whole molecule")

    new_bases = seq.bases[:start] + seq.bases[end:]
    new_seq = DnaSeq(new_bases, seq.circular, seq.name)
    new_n = len(new_bases)

    def shift(position: int) -> int:
        """Map an old boundary onto the shortened molecule.

        A boundary inside the deleted span collapses onto its left edge,
        which is where those bases now meet.  Both edges of a feature are
        mapped the same way, wrapping or not: the span between two mapped
        boundaries always covers exactly the bases of the feature that
        survived.
        """
        if position <= start:
            moved = position
        elif position >= end:
            moved = position - removed_length
        else:
            moved = start
        # A boundary that lands on the new end of a circular molecule is
        # the origin, not a position one past the last base.
        return moved % new_n if seq.circular and new_n else moved

    warnings = list(prefix_warnings)
    removed: list[str] = []
    truncated: list[str] = []
    features: list[Feature] = []

    for feature in record.features:
        old_length = feature.length(seq)
        new_start, new_end = shift(feature.start), shift(feature.end)

        new_feature = _copy_feature(feature, new_start, new_end)
        new_length = new_feature.length(new_seq)
        if new_length == 0 or (not seq.circular and new_start >= new_end):
            removed.append(feature.display_label)
            warnings.append(f"{feature.display_label}: deleted entirely")
            continue

        if new_length != old_length:
            truncated.append(feature.display_label)
            _drop_stale_translation(new_feature, warnings)
            _check_frame(feature, old_length, new_length, warnings)
            warnings.append(
                f"{feature.display_label}: shortened from {old_length} to "
                f"{new_length} bp"
            )
        features.append(new_feature)

    return EditResult(
        record=_new_record(record, new_bases, features),
        warnings=warnings,
        removed=removed,
        truncated=truncated,
        origin_shift=origin_shift,
    )


# ---------------------------------------------------------------------------
# Replacement
# ---------------------------------------------------------------------------


def replace(record: Record, start: int, end: int, bases: str) -> EditResult:
    """Replace ``[start, end)`` with ``bases``.

    Done as a deletion followed by an insertion at the same place, so the
    feature rules are exactly those of the two operations and there is no
    third set to get wrong.  A replacement of equal length still drops a
    stored translation: same length, different protein.
    """
    addition = "".join(str(bases).split()).upper()
    if not addition:
        return delete(record, start, end)

    cut = delete(record, start, end)
    # After the deletion the insertion point is where the span began, in
    # the coordinates of the shortened molecule.
    n = len(record.seq)
    where = start % n if record.seq.circular else start
    if cut.origin_shift:
        where = 0
    added = insert(cut.record, where, addition)

    return EditResult(
        record=added.record,
        warnings=cut.warnings + added.warnings,
        removed=cut.removed,
        truncated=cut.truncated,
        origin_shift=cut.origin_shift,
    )


# ---------------------------------------------------------------------------
# Whole-molecule operations
# ---------------------------------------------------------------------------


def reverse_complement_record(record: Record) -> EditResult:
    """Flip the molecule, carrying the annotations round with it.

    A feature on the plus strand at ``[s, e)`` sits at ``[n - e, n - s)`` on
    the minus strand of the flipped molecule, and its strand flips with it.
    Strand-less features (strand 0) keep their strand, because there is
    nothing to flip.
    """
    seq = record.seq
    n = len(seq)
    features: list[Feature] = []
    for feature in record.features:
        start, end = feature.start, feature.end
        if feature.wraps(seq):
            new_start, new_end = (n - end) % n, (n - start) % n
        else:
            new_start, new_end = n - end, n - start
        new_feature = _copy_feature(feature, new_start, new_end)
        if feature.strand:
            new_feature = _dataclass_replace(new_feature, strand=-feature.strand)
        features.append(new_feature)

    return EditResult(
        record=_new_record(record, reverse_complement(seq.bases), features),
        warnings=["the molecule was flipped; every coordinate is now "
                  "measured from the other end"],
    )
