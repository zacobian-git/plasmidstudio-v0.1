"""Open reading frames.

What an ORF is taken to be here
------------------------------
A run of codons from a start codon to the first in-frame stop, with the
stop included in the span -- the same convention GenBank uses for a CDS, so
an ORF handed to the annotation machinery lines up with a real CDS rather
than sitting three bases short of one.

One ORF per stop codon
----------------------
Every start codon upstream of the same stop, in the same frame, opens a
reading frame that ends at that stop.  Reporting all of them would list the
same protein a dozen times, each a few residues shorter -- noise that
hides the thing the user is looking for.  So each stop is reported once,
from its most 5' start: the longest form.  The nested starts are still
derivable (``in_frame_starts`` counts them) for anyone who wants to pick an
internal methionine.

Start codons
------------
ATG only, by default.  GTG and TTG do initiate in bacteria, and
``plasmid.seq.START_CODONS`` holds all three, but a map drawn with them
turned on is mostly false positives, so turning them on is the caller's
decision and not the default.

Circular molecules
------------------
A frame on a circle has no end, so an ORF may cross the origin and a frame
may contain no stop at all.  Scanning runs over a doubled sequence to catch
the first case; the second is bounded by the molecule's own length and
reported with ``has_stop`` False rather than being followed round forever.

Why these are not annotations
-----------------------------
An ORF is a prediction, and the program must not quietly mix predictions
with what a submitter curated: a long ORF in a random sequence is ordinary,
and anything claiming to be a CDS on a map gets believed.  So the finder
returns :class:`Orf` objects for display, and :func:`orfs_as_features`
exists separately for the user who has decided to keep one -- the features
it makes carry ``/note`` and ``/inference`` saying where they came from.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

from .features import Feature, Record
from .seq import CODON_TABLE, DnaSeq, reverse_complement, translate

#: Default: the one start codon that is not mostly noise on a plasmid map.
DEFAULT_START_CODONS: tuple[str, ...] = ("ATG",)

#: Stops in the standard genetic code.
STOP_CODONS: frozenset[str] = frozenset(
    codon for codon, aa in CODON_TABLE.items() if aa == "*"
)


@dataclass(frozen=True)
class Orf:
    """One open reading frame, in top-strand coordinates.

    ``start`` and ``end`` are 0-based half-open and follow the engine's
    convention throughout: for a minus-strand ORF they still describe the
    span on the top strand, so ``start`` is the *left* edge on the map, not
    the first base translated.  ``start > end`` means the ORF crosses the
    origin of a circular molecule.
    """

    start: int
    end: int
    strand: int
    length: int               # in bases, including the stop codon if present
    start_codon: str
    stop_codon: str           # "" when the frame ran off the end of a linear molecule
    frame: int                # 0, 1 or 2, counted on the ORF's own strand
    in_frame_starts: int = 1  # how many starts open this same frame
    wraps_origin: bool = False

    @property
    def has_stop(self) -> bool:
        return bool(self.stop_codon)

    @property
    def aa_length(self) -> int:
        """Residues in the protein, not counting the stop."""
        return (self.length - (3 if self.has_stop else 0)) // 3

    def extract(self, mol: DnaSeq) -> str:
        """The ORF's bases, 5'->3' in its own direction."""
        bases = mol.subseq(self.start, self.end)
        return reverse_complement(bases) if self.strand == -1 else bases

    def protein(self, mol: DnaSeq) -> str:
        """The translation, without the trailing stop."""
        peptide = translate(self.extract(mol))
        return peptide[:-1] if peptide.endswith("*") else peptide

    def label(self) -> str:
        return f"ORF {self.aa_length} aa"

    def __str__(self) -> str:
        strand = "+" if self.strand > 0 else "-"
        tail = "" if self.has_stop else ", no stop in frame"
        return f"{self.start + 1}..{self.end}{strand} {self.aa_length} aa{tail}"


def _orfs_on_one_strand(
    bases: str,
    length: int,
    circular: bool,
    strand: int,
    min_aa: int,
    start_codons: frozenset[str],
) -> list[Orf]:
    """Find ORFs in ``bases``, which is already in the ORF's own direction.

    Coordinates come back in that same direction; the caller maps them onto
    the top strand.
    """
    # On a circle a frame continues past the origin, so the scan runs over
    # two copies -- but never further, because an ORF longer than the
    # molecule would be reading the same bases twice.
    space = bases + bases if circular else bases

    found: list[Orf] = []
    for frame in range(3):
        pending_start: int | None = None
        starts_in_frame = 0

        for i in range(frame, len(space) - 2, 3):
            if not circular and i >= len(bases):
                break
            if circular and i >= length and pending_start is None:
                # Past the origin with nothing open: everything from here on
                # was already scanned in the first copy.
                #
                # The cut has to be exactly at the origin, not a codon or
                # two after it.  When the length is not a multiple of three
                # the second copy's codon grid is offset from the first, so
                # a start codon opened at or past the origin is one already
                # found in another frame -- the same ORF, listed twice with
                # two different frame numbers.
                break

            codon = space[i:i + 3]
            if pending_start is None:
                if codon in start_codons:
                    pending_start = i
                    starts_in_frame = 1
                continue

            if codon in start_codons:
                starts_in_frame += 1
                continue

            if codon in STOP_CODONS:
                span = i + 3 - pending_start
                if span // 3 - 1 >= min_aa:
                    found.append((pending_start, span, codon, frame, starts_in_frame))
                pending_start = None
                starts_in_frame = 0
                continue

        # A frame still open when the scan ends ran off the end of a linear
        # molecule: a real result, and the thing to report when somebody
        # sequences into a gene from one side.  It is reported with no stop
        # codon rather than silently extended.
        #
        # On a circle the same state means something else entirely: the scan
        # covered a full lap from the start codon, so there is no stop
        # anywhere in that frame.  Such an ORF has no end to draw and cannot
        # be held in a half-open span, so it is left out.
        if pending_start is not None and not circular:
            span = ((len(bases) - pending_start) // 3) * 3
            if span > 0 and span // 3 >= min_aa:
                found.append((pending_start, span, "", frame, starts_in_frame))

    out: list[Orf] = []
    for begin, span, stop_codon, frame, starts in found:
        if circular and span >= length:
            # An ORF that covers the whole circle cannot be expressed as a
            # half-open span (start would equal end), and a frame with no
            # stop anywhere is a curiosity rather than a result.
            continue
        if strand == 1:
            top_start, top_end = begin, begin + span
        else:
            # A position p in reverse-complement space is top-strand
            # coordinate length - p, so the span flips end for end.
            top_start, top_end = length - (begin + span), length - begin
        if circular:
            # Only a circle wraps.  Reducing a linear span modulo the length
            # would turn an ORF that ends at the last base into one that
            # ends at base 0, which reads as a wrapping span -- and then as
            # an empty one everywhere downstream.
            top_start %= length
            top_end %= length
        out.append(Orf(
            start=top_start,
            end=top_end,
            strand=strand,
            length=span,
            start_codon=space[begin:begin + 3],
            stop_codon=stop_codon,
            frame=frame,
            in_frame_starts=starts,
            wraps_origin=circular and top_start > top_end,
        ))
    return out


def find_orfs(
    mol: DnaSeq | Record,
    min_aa: int = 50,
    start_codons: Iterable[str] = DEFAULT_START_CODONS,
    both_strands: bool = True,
) -> list[Orf]:
    """Open reading frames of at least ``min_aa`` residues, longest first.

    ``min_aa`` counts residues, not bases, and excludes the stop: the
    default of 50 is short enough to catch a small tag or a resistance
    marker fragment and long enough that random sequence does not fill the
    list.

    A :class:`~plasmid.features.Record` may be passed in place of its
    sequence, as elsewhere in the engine.
    """
    if isinstance(mol, Record):
        mol = mol.seq
    if min_aa < 1:
        raise ValueError("min_aa must be at least 1")
    codons = frozenset(c.upper() for c in start_codons)
    unknown = sorted(c for c in codons if len(c) != 3 or c not in CODON_TABLE)
    if unknown:
        raise ValueError(f"not codons: {unknown}")

    length = len(mol)
    if length < 6:
        return []

    results = _orfs_on_one_strand(
        mol.bases, length, mol.circular, 1, min_aa, codons
    )
    if both_strands:
        results += _orfs_on_one_strand(
            reverse_complement(mol.bases), length, mol.circular, -1, min_aa, codons
        )

    results.sort(key=lambda o: (-o.length, o.start, -o.strand))
    return results


def longest_orf(mol: DnaSeq | Record, **kwargs) -> Orf | None:
    """The longest ORF, or None -- the usual question about a new insert."""
    orfs = find_orfs(mol, **kwargs)
    return orfs[0] if orfs else None


def orfs_as_features(orfs: Sequence[Orf], mol: DnaSeq | None = None) -> list[Feature]:
    """Turn ORFs into features, labelled as the predictions they are.

    Typed CDS so that a kept ORF exports as valid GenBank and translates
    like any other coding feature, but carrying ``/note`` and
    ``/inference`` so that nobody downstream mistakes a prediction for
    something a human curated.
    """
    out: list[Feature] = []
    for orf in orfs:
        note = "predicted open reading frame"
        if not orf.has_stop:
            note += "; no stop codon in frame"
        qualifiers = {
            "label": [orf.label()],
            "note": [note],
            "inference": ["plasmid.orfs"],
            "codon_start": ["1"],
        }
        if mol is not None:
            protein = orf.protein(mol)
            if protein:
                qualifiers["translation"] = [protein]
        out.append(Feature(
            start=orf.start,
            end=orf.end,
            strand=orf.strand,
            type="CDS",
            label=orf.label(),
            qualifiers=qualifiers,
        ))
    return out
