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

from dataclasses import dataclass, replace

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


def build(assembly: Assembly, sources: dict[str, tuple[Record, Fragment]],
          name: str = "construct",
          insert_from: str = "", insert_type: str = "",
          insert_label: str = "") -> Construct:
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
            record.features.append(Feature(
                start=p.offset,
                end=p.offset + len(p.fragment.seq),
                strand=-1 if p.flipped else 1,
                type=insert_type,
                label=insert_label or source_record.seq.name or "insert",
            ))

    record.features.sort(key=lambda f: (f.start, f.end))
    return Construct(record=record, placements=placements, broken=broken)
