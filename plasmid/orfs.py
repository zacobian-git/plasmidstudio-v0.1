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


# ---------------------------------------------------------------------------
# Is this ORF real?  Evidence beyond "it is long"
# ---------------------------------------------------------------------------
#
# A start-to-stop run is cheap.  Stop codons are AT-rich, so in random DNA
# one turns up roughly every 21 codons at 50% GC -- and much less often in
# GC-rich DNA, where chance alone produces ORFs hundreds of codons long.
# Length on its own is therefore a weak filter, and a fixed cutoff is wrong
# in both directions: too strict for an AT-rich insert, far too lenient for
# a GC-rich one.
#
# What separates a real coding sequence from a long accident is the context
# the ribosome needs:
#
#   * bacteria: a Shine-Dalgarno motif a few bases upstream of the start
#   * eukaryotes: a Kozak context, of which -3 and +4 carry most of the
#     weight
#   * either: being in frame with something already annotated -- a tag, a
#     signal peptide, a known CDS
#
# So the finder stays structural and this part scores what it found.  The
# two are kept apart deliberately: the structural rule is a fact about the
# sequence, and everything here is an inference about it.

#: The Shine-Dalgarno consensus.  Real sites are usually a partial match.
SHINE_DALGARNO = "AGGAGG"

#: Bases between the end of the SD motif and the A of the start codon.
#: Below about 4 the ribosome cannot reach, above about 14 the coupling is
#: lost; 5-10 is the usual range quoted for E. coli.
SD_SPACING = (4, 14)

#: Matching bases, out of six, needed before an SD motif is claimed at all.
SD_WEAK, SD_STRONG = 4, 5

#: The Kozak consensus, positions -6..+4 with ATG at 0..2.
KOZAK = "GCCACCATGG"

#: Codons that initiate in bacteria but are mostly noise on a plasmid map
#: unless something else vouches for them.
ALT_START_CODONS: tuple[str, ...] = ("GTG", "TTG")


@dataclass(frozen=True)
class Evidence:
    """Why one might believe an ORF, or not."""

    #: none | weak | strong
    rbs: str = "none"
    rbs_motif: str = ""
    rbs_spacing: int = -1
    #: weak | adequate | strong -- a Kozak context always has some verdict,
    #: because every ATG sits in one.
    kozak: str = "weak"
    kozak_context: str = ""
    #: Labels of annotated features this ORF reads through in frame.
    in_frame_with: tuple[str, ...] = ()
    #: Longer than chance would produce in this molecule.
    above_noise: bool = False
    noise_floor: int = 0
    #: low | medium | high
    confidence: str = "low"
    reasons: tuple[str, ...] = ()


def noise_floor(mol: DnaSeq | Record, expected: float = 1.0) -> int:
    """Length, in residues, at which random ORFs stop being expected.

    Worked out from the molecule's own base composition rather than fixed,
    because the chance of a stop codon depends on it: TAA, TAG and TGA are
    all AT-rich, so a GC-rich plasmid throws up long ORFs by accident that
    an AT-rich one never would.  At 50% GC the figure for a 6 kb plasmid is
    about 170 residues; at 70% GC it is over 400.

    ``expected`` is how many false ORFs one is willing to see across the
    whole molecule, both strands.
    """
    import math

    if isinstance(mol, Record):
        mol = mol.seq
    bases = mol.bases.upper()
    n = len(bases) or 1
    freq = {b: bases.count(b) / n for b in "ACGT"}
    total = sum(freq.values()) or 1.0
    a, t, g = freq["A"] / total, freq["T"] / total, freq["G"] / total
    p_stop = t * a * a + t * a * g + t * g * a      # TAA, TAG, TGA
    if p_stop <= 0:
        return len(bases) // 3
    trials = max(1.0, n / 3 * 2)                    # codon positions, 2 strands
    floor = math.log(expected / trials) / math.log(1 - p_stop)
    return max(1, int(round(floor)))


def _upstream(mol: DnaSeq, orf: Orf, count: int) -> str:
    """The ``count`` bases immediately 5' of the start codon.

    Returned in the ORF's own direction, so the caller can read it left to
    right whichever strand the ORF is on.  Wraps the origin on a circle,
    and is simply short at the end of a linear molecule.
    """
    n = len(mol)
    if orf.strand == 1:
        begin = orf.start - count
        if mol.circular:
            return mol.subseq(begin % n, orf.start % n)
        return mol.bases[max(0, begin):orf.start]
    # The 5' end of a minus-strand ORF is its right-hand edge on the top
    # strand, so upstream runs to the right and then gets flipped.
    finish = orf.end + count
    if mol.circular:
        return reverse_complement(mol.subseq(orf.end % n, finish % n))
    return reverse_complement(mol.bases[orf.end:min(n, finish)])


def _rbs(upstream: str) -> tuple[str, str, int]:
    """Best Shine-Dalgarno match upstream, as (verdict, motif, spacing).

    ``upstream`` ends at the base just before the start codon, so the
    spacing of a motif is how many bases separate its last base from the
    start.  Every placement in the workable window is tried and the best
    match kept; a real site is rarely the full consensus.
    """
    best = ("none", "", -1)
    best_score = 0
    size = len(SHINE_DALGARNO)
    for spacing in range(SD_SPACING[0], SD_SPACING[1] + 1):
        end = len(upstream) - spacing
        if end - size < 0:
            continue
        window = upstream[end - size:end]
        score = sum(1 for a, b in zip(window, SHINE_DALGARNO) if a == b)
        if score > best_score:
            best_score = score
            verdict = ("strong" if score >= SD_STRONG
                       else "weak" if score >= SD_WEAK else "none")
            best = (verdict, window, spacing)
    return best if best_score >= SD_WEAK else ("none", "", -1)


def _kozak(mol: DnaSeq, orf: Orf) -> tuple[str, str]:
    """The Kozak context and how good it is.

    Of the ten positions only two carry most of the weight: a purine at -3
    and a G at +4.  Scoring the whole consensus equally would rank a
    sequence matching six irrelevant positions above one matching the two
    that matter.
    """
    before = _upstream(mol, orf, 6)
    n = len(mol)
    if orf.strand == 1:
        after = (mol.subseq(orf.start % n, (orf.start + 4) % n) if mol.circular
                 else mol.bases[orf.start:orf.start + 4])
    else:
        after = (reverse_complement(mol.subseq((orf.end - 4) % n, orf.end % n))
                 if mol.circular
                 else reverse_complement(mol.bases[max(0, orf.end - 4):orf.end]))
    context = before + after
    minus3 = before[-3] if len(before) >= 3 else ""
    plus4 = after[3] if len(after) >= 4 else ""
    good = (minus3 in "AG") + (plus4 == "G")
    verdict = ("strong" if good == 2 else "adequate" if good == 1 else "weak")
    return verdict, context


def _in_frame_features(record: Record, orf: Orf) -> tuple[str, ...]:
    """Annotated features this ORF reads through in its own frame.

    An ORF has no internal stop by construction, so a tag found in frame
    inside one is a tag the ribosome reaches: this answers "is my insert in
    frame with the C-terminal tag, with nothing stopping it on the way"
    directly, rather than leaving it to be counted out by hand.
    """
    mol = record.seq
    n = len(mol)
    out: list[str] = []
    for feature in record.features:
        if feature.start >= feature.end:
            continue                       # origin-crossing: not worth guessing
        if (feature.strand or 1) != orf.strand:
            continue
        lo, hi = orf.start, orf.end
        inside = (lo <= feature.start and feature.end <= hi) if lo < hi else (
            feature.start >= lo or feature.end <= hi)
        if not inside:
            continue
        # Same reading frame means the gap from the ORF's first base to the
        # feature's first base is a whole number of codons, measured in the
        # ORF's own direction.
        if orf.strand == 1:
            offset = (feature.start - orf.start) % n
        else:
            offset = (orf.end - feature.end) % n
        if offset % 3 == 0:
            out.append(feature.display_label or feature.type)
    return tuple(out)


def evidence_for(record: Record, orf: Orf, floor: int | None = None) -> Evidence:
    """Weigh up one ORF against the signals a ribosome would need."""
    mol = record.seq
    if floor is None:
        floor = noise_floor(mol)

    rbs, motif, spacing = _rbs(_upstream(mol, orf, SD_SPACING[1] + len(SHINE_DALGARNO)))
    kozak, context = _kozak(mol, orf)
    in_frame = _in_frame_features(record, orf)
    above = orf.aa_length >= floor

    reasons: list[str] = []
    points = 0
    if above:
        points += 2
        reasons.append(f"longer than chance would give here ({floor} aa)")
    elif orf.aa_length >= floor // 2:
        points += 1
    if rbs == "strong":
        points += 2
        reasons.append(f"Shine-Dalgarno {motif} {spacing} bp upstream")
    elif rbs == "weak":
        points += 1
        reasons.append(f"partial Shine-Dalgarno {motif} {spacing} bp upstream")
    if kozak == "strong":
        points += 2
        reasons.append("strong Kozak context (purine at -3 and G at +4)")
    elif kozak == "adequate":
        points += 1
        reasons.append("part of a Kozak context")
    if in_frame:
        points += 2
        reasons.append("in frame with " + ", ".join(in_frame[:3]))
    if orf.start_codon != "ATG":
        points -= 1
        reasons.append(f"{orf.start_codon} start, which is uncommon")
    if not orf.has_stop:
        reasons.append("runs off the end with no stop in frame")

    confidence = "high" if points >= 4 else "medium" if points >= 2 else "low"
    return Evidence(
        rbs=rbs, rbs_motif=motif, rbs_spacing=spacing,
        kozak=kozak, kozak_context=context,
        in_frame_with=in_frame, above_noise=above, noise_floor=floor,
        confidence=confidence, reasons=tuple(reasons),
    )


def assess_orfs(record: Record, orfs: Sequence[Orf]) -> list[tuple[Orf, Evidence]]:
    """Attach evidence to each ORF, best first.

    Ranked rather than filtered.  A short ORF with a good ribosome binding
    site is a better bet than a long one in the middle of nowhere, and a
    list sorted by length alone puts them the wrong way round.
    """
    floor = noise_floor(record.seq)
    rank = {"high": 0, "medium": 1, "low": 2}
    pairs = [(o, evidence_for(record, o, floor)) for o in orfs]
    pairs.sort(key=lambda p: (rank[p[1].confidence], -p[0].aa_length, p[0].start))
    return pairs


def find_coding_orfs(
    record: Record,
    min_aa: int | None = None,
    allow_alt_starts: bool = False,
    require_signal: bool = False,
) -> list[tuple[Orf, Evidence]]:
    """ORFs worth showing, with the reasoning, best first.

    ``min_aa`` defaults to the molecule's own noise floor rather than to a
    fixed number -- see :func:`noise_floor`.  Pass one to override it.

    ``allow_alt_starts`` adds GTG and TTG, which do initiate in bacteria.
    They are off by default because on a plasmid map they are mostly false
    positives, and when they are on, an alternative start has to earn its
    place: it is kept only where a Shine-Dalgarno motif or an in-frame
    annotation vouches for it.

    ``require_signal`` drops anything with no ribosome binding evidence and
    no annotation behind it, however long it is.
    """
    starts = list(DEFAULT_START_CODONS)
    if allow_alt_starts:
        starts += list(ALT_START_CODONS)
    floor = noise_floor(record.seq) if min_aa is None else min_aa
    # Search well below the reporting floor so that a short ORF with a real
    # ribosome binding site is still available to be ranked up.
    found = find_orfs(record, min_aa=max(1, min(floor, 30)), start_codons=starts)

    out: list[tuple[Orf, Evidence]] = []
    for orf, ev in assess_orfs(record, found):
        vouched = ev.rbs != "none" or bool(ev.in_frame_with)
        if orf.start_codon != "ATG" and not vouched:
            continue
        if require_signal and not vouched:
            continue
        if orf.aa_length < floor and not vouched:
            continue
        out.append((orf, ev))
    return out
