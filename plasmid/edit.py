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
# The one operation the other three are made of
# ---------------------------------------------------------------------------


def _splice(
    record: Record, start: int, end: int, addition: str
) -> EditResult:
    """Replace ``[start, end)`` with ``addition``.

    The word used when a feature does not survive is worked out here from
    what actually happened, not passed in.  It used to be an argument,
    and ``insert`` passed "deleted" -- harmless only because an insertion
    removes nothing, so the branch could not fire.  A caller cannot be
    trusted to describe an operation it is delegating.

    Insertion, deletion and replacement are this one operation with
    different arguments, and they go through one boundary map so that
    their rules cannot drift apart.  An earlier version built a
    replacement out of a deletion followed by an insertion, which made a
    same-length substitution report a frameshift it had not caused: each
    half was right, their sum was not.

    The map, for a region ``[a, b)`` losing ``removed`` bases and gaining
    ``added``:

    * before ``a``: unmoved;
    * after ``b``: shifted by ``added - removed``;
    * a pure insertion (``a == b``) pushes a feature's start along and
      leaves its end, which is what puts the new bases inside a feature
      only when the position is strictly within it;
    * a boundary at ``a`` stays at ``a``; one at ``b`` lands after the new
      bases, so a feature that contained the whole region keeps containing
      what replaced it;
    * a boundary strictly inside the region collapses to the near edge of
      what is left -- the surviving part of a partly replaced feature,
      without claiming the new bases that a human did not annotate.
    """
    removed_count = (end - start) % len(record.seq) if record.seq.circular \
        else end - start
    if removed_count > 0 and addition:
        verb = "replaced"
    elif removed_count > 0:
        verb = "deleted"
    else:
        # Nothing was taken out, so nothing can have been deleted.  If a
        # feature still fails to survive, say what is true -- that it did
        # not come through -- rather than name an operation that did not
        # happen.
        verb = "lost"
    seq = record.seq
    n = len(seq)
    removed = end - start
    added = len(addition)

    new_bases = seq.bases[:start] + addition + seq.bases[end:]
    new_seq = DnaSeq(new_bases, seq.circular, seq.name)
    new_n = len(new_bases)

    def mapped(position: int, is_end: bool) -> int:
        if position < start:
            moved = position
        elif position > end:
            moved = position - removed + added
        elif removed == 0:                      # pure insertion
            moved = position if is_end else position + added
        elif position == start:
            moved = start
        elif position == end:
            moved = start + added
        else:
            moved = start if is_end else start + added
        return moved % new_n if seq.circular and new_n else moved

    def touched(feature: Feature) -> bool:
        """Did the bases under this feature change?"""
        if removed == 0:
            # Only a feature the insertion landed inside is affected.
            return feature.span(seq).contains(start) and feature.start != start
        span = feature.span(seq)
        return (span.contains(start)
                or span.contains(end - 1)
                or start <= feature.start < end)

    warnings: list[str] = []
    removed_labels: list[str] = []
    truncated: list[str] = []
    features: list[Feature] = []

    for feature in record.features:
        old_length = feature.length(seq)

        # A feature the edit swallowed whole is gone, even when something
        # was put in its place: the replacement is new DNA, and leaving the
        # old name sitting on it is the quiet lie this module exists to
        # avoid.  Only a feature that outlives the region on one side or
        # the other is carried over and resized.
        consumed = (
            not feature.wraps(seq)
            and start <= feature.start
            and feature.end <= end
            and removed > 0
        )
        if consumed:
            removed_labels.append(feature.display_label)
            warnings.append(f"{feature.display_label}: {verb} entirely")
            continue

        new_feature = _copy_feature(
            feature, mapped(feature.start, False), mapped(feature.end, True)
        )
        new_length = new_feature.length(new_seq)

        if new_length == 0 or (
            not seq.circular and new_feature.start >= new_feature.end
        ):
            removed_labels.append(feature.display_label)
            warnings.append(f"{feature.display_label}: {verb} entirely")
            continue

        if touched(feature) or new_length != old_length:
            _drop_stale_translation(new_feature, warnings)
            _check_frame(feature, old_length, new_length, warnings)
        if new_length < old_length:
            truncated.append(feature.display_label)
            warnings.append(
                f"{feature.display_label}: shortened from {old_length} to "
                f"{new_length} bp"
            )
        elif new_length > old_length:
            warnings.append(
                f"{feature.display_label}: grew from {old_length} to "
                f"{new_length} bp"
            )
        features.append(new_feature)

    return EditResult(record=_new_record(record, new_bases, features),
                      warnings=warnings, removed=removed_labels,
                      truncated=truncated)


def _unwrap(record: Record, start: int, end: int):
    """Rotate a circular record so that an origin-crossing edit does not.

    Base 1 is inside the region being changed, so it cannot stay base 1;
    the caller is told the numbering moved.
    """
    if not record.seq.circular:
        return record, start, end, 0, []
    n = len(record.seq)
    start %= n
    end %= n
    if start <= end:
        return record, start, end, 0, []
    rotated = set_origin(record, start)
    return (rotated.record, 0, (end - start) % n, rotated.origin_shift,
            list(rotated.warnings))


def _with_prefix(result: EditResult, prefix: list[str], shift: int) -> EditResult:
    if not prefix and not shift:
        return result
    return EditResult(
        record=result.record,
        warnings=prefix + result.warnings,
        removed=result.removed,
        truncated=result.truncated,
        origin_shift=shift,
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

    return _splice(record, at, at, addition)


# ---------------------------------------------------------------------------
# Deletion
# ---------------------------------------------------------------------------


def _check_span(seq: DnaSeq, start: int, end: int) -> None:
    n = len(seq)
    if n == 0:
        raise ValueError("nothing to delete")
    if seq.circular:
        if start % n == end % n:
            raise ValueError("an empty span: nothing would be deleted")
    else:
        if not 0 <= start <= end <= n:
            raise ValueError(f"span {start}..{end} is outside a {n} bp sequence")
        if start == end:
            raise ValueError("an empty span: nothing would be deleted")


def delete(record: Record, start: int, end: int) -> EditResult:
    """Delete the half-open span ``[start, end)``.

    On a circular molecule the span may cross the origin, in which case the
    molecule is renumbered first -- base 1 is part of what is being
    deleted, so it cannot survive -- and the result says so.
    """
    _check_span(record.seq, start, end)
    record, start, end, shift, prefix = _unwrap(record, start, end)
    if end - start >= len(record.seq):
        raise ValueError("that would delete the whole molecule")
    return _with_prefix(_splice(record, start, end, ""), prefix, shift)


# ---------------------------------------------------------------------------
# Replacement
# ---------------------------------------------------------------------------


def replace(record: Record, start: int, end: int, bases: str) -> EditResult:
    """Replace ``[start, end)`` with ``bases``.

    A substitution of equal length changes no coordinate and no feature's
    length, but it does change the bases under them, so a stored
    ``/translation`` still goes: same length, different protein.
    """
    addition = "".join(str(bases).split()).upper()
    if addition:
        DnaSeq(addition)
    if not addition:
        return delete(record, start, end)

    # Replacing nothing with something is an insertion, and callers that
    # build an edit from a region plus new bases -- mutagenesis, among
    # others -- express it that way.  Refusing it as an empty span would
    # make a one-base insertion the only edit they could not ask for.
    n = len(record.seq)
    if (start % n == end % n) if record.seq.circular else (start == end):
        return insert(record, start, addition)

    _check_span(record.seq, start, end)
    record, start, end, shift, prefix = _unwrap(record, start, end)
    if end - start >= len(record.seq):
        raise ValueError("that would replace the whole molecule")
    return _with_prefix(
        _splice(record, start, end, addition), prefix, shift
    )


# ---------------------------------------------------------------------------
# Changing an annotation rather than the sequence
# ---------------------------------------------------------------------------

#: What :func:`update_feature` will change.  A fixed list, because the
#: request comes from a browser: a free-form setattr would let a page
#: write any attribute at all onto a Feature.
FEATURE_FIELDS = ("label", "type", "strand", "color", "start", "end", "note")


def update_feature(record: Record, index: int, **changes) -> EditResult:
    """Change one feature's annotation, leaving every base alone.

    This is an edit like any other -- it returns a new record and keeps
    the old one intact, so it undoes the same way -- but it is the one
    kind that cannot damage the sequence.  What it can damage is the
    meaning of a stored ``/translation``: moving a CDS, flipping it, or
    turning something else into a CDS all leave the submitter's protein
    describing bases that are no longer the ones underneath.  So the
    stored translation is dropped in exactly those cases, and said so,
    rather than left to be displayed as the protein of a span it no
    longer matches.

    A span is checked against the molecule, not merely accepted: a
    feature running past the end would draw as a stripe that wraps on a
    linear map and export as a location no reader will take.
    """
    if not 0 <= index < len(record.features):
        raise ValueError(f"no feature {index}")
    unknown = set(changes) - set(FEATURE_FIELDS)
    if unknown:
        raise ValueError(f"cannot change {', '.join(sorted(unknown))}")

    old = record.features[index]
    seq = record.seq
    n = len(seq)
    start = old.start if changes.get("start") is None else int(changes["start"])
    end = old.end if changes.get("end") is None else int(changes["end"])
    if not (0 <= start <= n and 0 <= end <= n):
        raise ValueError(f"a feature must lie within 1..{n}")
    if start >= end and not seq.circular:
        raise ValueError("a feature must end after it starts")
    if start == end:
        # start == end is the empty span everywhere else in the engine,
        # and on a circle it is indistinguishable from the whole molecule.
        raise ValueError("a feature must cover at least one base")

    strand = old.strand if changes.get("strand") is None else int(changes["strand"])
    if strand not in (-1, 0, 1):
        raise ValueError("strand must be 1, -1 or 0")

    ftype = old.type if changes.get("type") is None else str(changes["type"]).strip()
    if not ftype:
        raise ValueError("a feature needs a type")
    if " " in ftype:
        # GenBank puts the key in a fixed-width column; a space in it
        # writes a file whose location column is the rest of the key.
        raise ValueError("a feature type cannot contain a space")

    colour = old.color if changes.get("color") is None else (
        str(changes["color"]).strip() or None)
    if colour is not None and not _is_hex_colour(colour):
        raise ValueError("a colour must be written as #rrggbb")

    new = _copy_feature(old, start, end)
    new.strand = strand
    new.type = ftype
    new.color = colour
    if changes.get("label") is not None:
        label = str(changes["label"]).strip()
        new.label = label
        # display_label falls back to the qualifiers, so a name cleared
        # here would come back from /gene or /product on the next draw.
        if label:
            new.qualifiers["label"] = [label]
        else:
            new.qualifiers.pop("label", None)
    if changes.get("note") is not None:
        note = str(changes["note"]).strip()
        if note:
            new.qualifiers["note"] = [note]
        else:
            new.qualifiers.pop("note", None)
        new.qualifiers.pop("_html_note", None)   # the file's styled copy

    warnings: list[str] = []
    name = new.display_label or old.display_label
    moved = (start, end) != (old.start, old.end)
    if moved:
        before, after = old.length(seq), new.length(seq)
        warnings.append(
            f"{name}: moved to {start + 1}..{end}"
            + (f", now {after} bp" if after != before else ""))
    if strand != old.strand:
        warnings.append(f"{name}: now on the {_STRAND_WORD[strand]}")
    if ftype != old.type:
        warnings.append(f"{name}: now a {ftype}, not a {old.type}")
    # The protein no longer describes these bases in this direction.
    if moved or strand != old.strand or ftype != old.type:
        _drop_stale_translation(new, warnings)
    if new.type == "CDS" and new.length(seq) % 3:
        warnings.append(
            f"{name}: {new.length(seq)} bp is not a whole number of codons")

    features = list(record.features)
    features[index] = new
    return EditResult(record=_new_record(record, seq.bases, features),
                      warnings=warnings)


_STRAND_WORD = {1: "plus strand", -1: "minus strand", 0: "neither strand"}


def _is_hex_colour(value: str) -> bool:
    return (len(value) in (4, 7) and value.startswith("#")
            and all(c in "0123456789abcdefABCDEF" for c in value[1:]))


def delete_feature(record: Record, index: int) -> EditResult:
    """Remove one annotation.  The sequence is untouched."""
    if not 0 <= index < len(record.features):
        raise ValueError(f"no feature {index}")
    features = list(record.features)
    gone = features.pop(index)
    return EditResult(
        record=_new_record(record, record.seq.bases, features),
        warnings=[f"{gone.display_label}: annotation removed; "
                  "the sequence is unchanged"],
        removed=[gone.display_label],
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
