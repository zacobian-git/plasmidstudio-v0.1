"""Build the molecule a ligation produces, with its annotations.

``cloning.ligate`` returns the sequence. That is not the same thing as
the construct: a plasmid you would actually use is its sequence plus
what is known about it, and a product map with no features on it tells
you only how long the thing is.

Carrying features across a cut is where the care goes. A feature
wholly inside a fragment survives and moves with it. A feature that
straddles a cut does not survive -- the enzyme went through the middle
of it -- and silently dropping those would be the worst of the three
options, because the product map would simply be missing an annotation
the user put there. They are reported instead.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace

from .cloning import Assembly, Fragment
from .features import Feature
from .io_genbank import Record
from .seq import DnaSeq, reverse_complement

#: The types offered when a piece of DNA is named, in the order a
#: cloning user is likely to want them. They are GenBank feature keys,
#: so the product saves and reopens as a normal annotated plasmid
#: rather than carrying a label this program alone understands.
INSERT_TYPES = (
    ("CDS", "Coding sequence"),
    ("gene", "Gene"),
    ("promoter", "Promoter"),
    ("terminator", "Terminator"),
    ("RBS", "Ribosome binding site"),
    ("regulatory", "Regulatory element"),
    ("rep_origin", "Origin of replication"),
    ("sig_peptide", "Signal peptide"),
    ("primer_bind", "Primer binding site"),
    ("misc_feature", "Other"),
)

TYPE_NAMES = dict(INSERT_TYPES)


@dataclass
class Placement:
    """Where a fragment ended up in the product."""

    fragment: Fragment
    offset: int          # 0-based start in the product sequence
    flipped: bool


@dataclass
class Construct:
    record: Record
    placements: list[Placement]
    #: Features that a cut went through, by the name of the molecule
    #: they came from. The user put them there; losing one without
    #: saying so would make the product map quietly wrong.
    broken: list[tuple[str, Feature]]
    #: Features of the VECTOR that went out with a fragment that was
    #: not kept. Only the vector's, because the vector is the thing
    #: being kept: dropping a poly(A) signal from it changes what the
    #: plasmid does. The insert molecule's other fragments were never
    #: wanted, and listing their annotations would be noise on every
    #: cloning.
    removed: list[Feature] = field(default_factory=list)


def place(assembly: Assembly, fragments: dict[str, Fragment]) -> list[Placement]:
    """Work out where each fragment sits in the assembled sequence.

    ``Assembly`` records the order and the orientations but not the
    offsets, and the product may be written from any rotation. Each
    placement is checked against the product sequence, and a fragment
    whose bases are not where the arithmetic says they should be is
    dropped rather than used to position features: a feature placed
    from a wrong offset is worse than a feature missing, because
    nothing about it looks wrong.
    """
    out: list[Placement] = []
    at = 0
    for name, orientation in zip(assembly.order, assembly.orientations):
        fragment = fragments.get(name)
        if fragment is None:
            return []
        bases = (reverse_complement(fragment.seq) if orientation < 0
                 else fragment.seq)
        if assembly.seq[at:at + len(bases)] != bases:
            return []
        out.append(Placement(fragment, at, orientation < 0))
        at += len(bases)
    return out


def carry(source: DnaSeq, features: list[Feature], origin: tuple[int, int],
          offset: int, flipped: bool, piece_length: int
          ) -> tuple[list[Feature], list[Feature]]:
    """Move a molecule's features onto a fragment cut out of it.

    Returns the ones that survived, already in product coordinates,
    and the ones a cut went through.
    """
    n = len(source)
    start = origin[0] % n
    kept: list[Feature] = []
    broken: list[Feature] = []

    for f in features:
        at = (f.start - start) % n
        length = (f.end - f.start) % n or n
        if at >= piece_length:
            # Starts beyond this piece. It still crosses into it if it
            # runs far enough round the circle to re-enter, which is
            # the cut at the near end going through it; otherwise it
            # simply belongs to another fragment and is not this
            # piece's business.
            if at + length > n:
                broken.append(f)
            continue
        if at + length > piece_length:
            broken.append(f)   # the cut at the far end went through it
            continue
        if flipped:
            # Reading the piece from the other strand reverses the
            # order of everything on it and the sense of each feature.
            new_start = offset + piece_length - at - length
            strand = -f.strand if f.strand else 0
        else:
            new_start = offset + at
            strand = f.strand
        kept.append(replace(f, start=new_start,
                            end=new_start + length, strand=strand))
    return kept, broken


#: Feature types that only mean something when something reads them,
#: so their orientation is a biological question and not a drawing
#: detail.
READ_TYPES = frozenset({"CDS", "gene", "sig_peptide", "mat_peptide",
                        "rRNA", "tRNA", "ncRNA", "mRNA"})

#: Types that drive transcription of whatever is downstream of them.
DRIVER_TYPES = frozenset({"promoter", "regulatory"})

#: Types that stop it. A promoter upstream of a terminator upstream of
#: your insert is not your insert's promoter.
STOP_TYPES = frozenset({"terminator", "polyA_signal"})


@dataclass
class Reading:
    """Whether something upstream would transcribe a feature."""

    promoter: Feature
    gap: int
    #: A terminator between the two. The promoter is then still the
    #: nearest one, and still not driving this.
    blocked_by: Feature | None = None
    #: Something already transcribed between the two. The promoter
    #: reads that, and this is merely further downstream of it --
    #: which is not the same as being expressed from it.
    behind: Feature | None = None

    @property
    def drives(self) -> bool:
        return self.blocked_by is None and self.behind is None


def transcribed_by(record: Record, target: Feature,
                   limit: int = 1200) -> Reading | None:
    """What would read ``target``, if anything.

    An insert in the wrong orientation ligates perfectly, gives the
    right product length and the right map, and is not transcribed.
    Nothing about the sequence looks wrong, which is why orientation
    has to be answered here rather than left to be noticed.

    A promoter reads downstream on its own strand, so it drives
    ``target`` only if the two agree in sense and it comes first in
    reading order. Finding the nearest one is not enough on its own:
    a terminator in between ends the transcript before it arrives, so
    the nearest promoter is reported either way and the terminator
    with it.

    ``limit`` is a distance past which calling one the other's
    promoter would be a guess rather than a reading.
    """
    if target.strand == 0:
        return None
    n = len(record.seq)

    def before(f: Feature) -> int:
        """How far upstream of the target this feature ends, in
        reading order on the target's strand."""
        if target.strand > 0:
            return (target.start - f.end) % n
        return (f.start - target.end) % n

    best: Reading | None = None
    for f in record.features:
        if f.type not in DRIVER_TYPES or f.strand != target.strand:
            continue
        gap = before(f)
        if not 0 <= gap <= limit:
            continue
        if best is not None and gap >= best.gap:
            continue
        stop = next(
            (t for t in record.features
             if t.type in STOP_TYPES and t.strand == target.strand
             and 0 <= before(t) < gap),
            None)
        # A promoter reads the first thing downstream of it. If a gene
        # sits in between, the insert is downstream of that gene, not
        # expressed from this promoter -- and saying "it reads it"
        # would be confidently wrong, which is worse than saying
        # nothing.
        behind = min(
            (g for g in record.features
             if g is not target and g.type in READ_TYPES
             and g.strand == target.strand and 0 < before(g) < gap),
            key=before, default=None)
        best = Reading(promoter=f, gap=gap, blocked_by=stop, behind=behind)
    return best


#: How much of a piece an annotation has to cover before a second
#: feature over the whole piece stops telling anyone anything. Not
#: 1.0: a piece carries its overhangs, so the gene inside it is a
#: few bases shorter than the piece itself and never an exact match.
COVERED = 0.9


def _covers(carried: list[Feature], span: int, whole: int) -> bool:
    """Whether one of these already spans most of a piece ``span``
    bases long, on a molecule ``whole`` bases round."""
    if span <= 0:
        return False
    for f in carried:
        length = (f.end - f.start) % whole if whole else f.end - f.start
        if length >= span * COVERED:
            return True
    return False


def build(assembly: Assembly, sources: dict[str, tuple[Record, Fragment]],
          name: str = "construct",
          insert_from: str = "", insert_type: str = "",
          insert_label: str = "", vector_from: str = "") -> Construct:
    """Assemble the product record, annotations and all.

    ``sources`` maps a fragment name to the record it was cut from and
    the fragment itself. ``insert_from`` names the fragment to label as
    the insert; the whole piece gets one feature of ``insert_type``,
    which is what the user said the DNA is.
    """
    fragments = {n: f for n, (_, f) in sources.items()}
    placements = place(assembly, fragments)

    record = Record(
        DnaSeq(assembly.seq, circular=assembly.circular, name=name),
        description="product of in-silico restriction cloning",
    )

    broken: list[tuple[str, Feature]] = []
    for p in placements:
        source_record, fragment = sources[p.fragment.name]
        if fragment.origin is None:
            continue
        kept, lost = carry(
            source_record.seq, list(source_record.features),
            fragment.origin, p.offset, p.flipped, len(p.fragment.seq))
        record.features.extend(kept)
        broken.extend((source_record.seq.name or "molecule", f) for f in lost)

        if insert_type and p.fragment.name == insert_from:
            # One feature over the whole piece, saying "this came in
            # as the insert".  Worth drawing for a bare synthesised
            # fragment, which arrives with nothing on it.
            #
            # Not worth drawing over a piece that brought its own
            # annotation across: the two then sit on the same bases,
            # and the map draws the gene twice -- once under its own
            # name and once under the name of the molecule it was cut
            # from, which for a piece this program made is a line of
            # its own history ("...-XbaI-XhoI-515bp-amplicon-533bp").
            # An explicit label is a deliberate instruction and is
            # always honoured.
            span = len(p.fragment.seq)
            if insert_label or not _covers(kept, span, len(assembly.seq)):
                record.features.append(Feature(
                    start=p.offset,
                    end=p.offset + span,
                    strand=-1 if p.flipped else 1,
                    type=insert_type,
                    label=insert_label or source_record.seq.name or "insert",
                ))

    # What the vector lost by being cut. A feature is only "removed"
    # if it was neither carried nor cut through: it sat whole on a
    # fragment that was thrown away.
    removed: list[Feature] = []
    if vector_from and vector_from in sources:
        vector_record = sources[vector_from][0]
        survived = {(f.type, f.label, f.end - f.start)
                    for f in record.features}
        cut_through = {id(f) for _, f in broken}
        for f in vector_record.features:
            if id(f) in cut_through:
                continue
            length = (f.end - f.start) % len(vector_record.seq) or len(vector_record.seq)
            if (f.type, f.label, length) not in survived:
                removed.append(f)

    record.features.sort(key=lambda f: (f.start, f.end))
    return Construct(record=record, placements=placements,
                     broken=broken, removed=removed)
