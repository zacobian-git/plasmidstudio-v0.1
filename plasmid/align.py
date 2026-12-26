"""Alignment and clone validation.

Purpose
-------
Given a construct you intended to build and a set of Sanger reads from
colonies, say whether each clone is right, and if not, exactly where it
differs.  This is the job labs do weekly and that costs the most time when
done by eye.

Method
------
A Sanger read is a substring of a much longer plasmid, usually with a few
sequencing errors and no real indels.  Aligning it with full
Needleman-Wunsch over the whole plasmid would be correct but wasteful:
900 x 5500 cells per read, in Python, for every colony.

So: seed, then band.

1. **Seed.**  Index the read's k-mers and look them up in the reference.
   Each hit votes for a diagonal (``ref_position - query_position``).  The
   diagonal with the most votes is where the read sits.  Both strands are
   tried, because half of all sequencing primers read the other way.
2. **Band.**  Align only within ``band`` bases of that diagonal.  The cost
   falls from ``n*m`` to ``n*(2*band+1)`` -- for a 900-base read against a
   5.5 kb plasmid that is 55,000 cells instead of 5 million.

The alignment is semi-global: gaps before and after the read in the
reference are free, since the read genuinely covers only part of the
plasmid, while the read itself is aligned end to end.

Quality-aware reporting
-----------------------
A mismatch at Q10 is a sequencing error; the same mismatch at Q50 is a real
difference in the clone.  Every reported difference carries the read's
Phred score at that base, and :func:`validate_clone` separates confident
differences from the rest instead of presenting one list and leaving the
judgement to the reader.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable, Sequence

from .features import Feature, Record
from .io_ab1 import Trace, trimmed_bases
from .seq import DnaSeq, reverse_complement

MATCH = 2
MISMATCH = -3
GAP = -5


@dataclass(frozen=True)
class Difference:
    """One disagreement between a read and the reference."""

    kind: str            # "mismatch", "insertion" or "deletion"
    ref_position: int    # 0-based reference coordinate
    ref_base: str        # "-" for an insertion in the read
    read_base: str       # "-" for a deletion in the read
    read_position: int   # 0-based position in the (trimmed) read
    quality: int | None = None   # Phred score of the read base; None if unknown
    read_index: int | None = None
    """Where this base sits in the full, untrimmed read, or None.

    ``read_position`` counts along the aligned sequence, which for a
    reverse-strand read runs the other way and starts after the trimmed
    head.  Turning it into a position in the file is the arithmetic that
    picks the peak a chromatogram draws, and getting it wrong shows the
    operator the wrong peak for the right base -- so it is computed once,
    in :func:`read_index_of`, and carried rather than recomputed.
    """

    @property
    def is_confident(self) -> bool:
        """True when this difference must be taken at face value.

        A low Phred score is positive evidence that the read, not the clone,
        is wrong, so it may be dismissed.  *No* score is not that evidence:
        a read supplied as plain bases (a FASTA, a pasted sequence) carries
        no quality at all, and treating absent quality as bad quality would
        pass every such clone whatever it says.  Unknown therefore counts,
        and the operator is told the confidence is unknown rather than told
        the clone is fine.
        """
        if self.quality is None:
            return True
        return self.quality >= 30

    def _quality_tag(self) -> str:
        return "Q?" if self.quality is None else f"Q{self.quality}"

    def describe(self) -> str:
        at = f"{self.ref_position + 1}"
        if self.kind == "mismatch":
            return f"{self.ref_base}{at}{self.read_base} ({self._quality_tag()})"
        if self.kind == "insertion":
            return (f"insertion of {self.read_base} after {at} "
                    f"({self._quality_tag()})")
        return f"deletion of {self.ref_base} at {at} ({self._quality_tag()})"

    def __str__(self) -> str:
        return self.describe()


@dataclass
class Alignment:
    """Where a read sits on a reference, and how well it fits."""

    ref_start: int
    ref_end: int
    query_start: int
    query_end: int
    strand: int
    score: int
    matches: int
    differences: list[Difference] = field(default_factory=list)

    @property
    def aligned_length(self) -> int:
        return self.matches + len(self.differences)

    @property
    def identity(self) -> float:
        if self.aligned_length == 0:
            return 0.0
        return self.matches / self.aligned_length

    def __str__(self) -> str:
        strand = "+" if self.strand > 0 else "-"
        return (f"{self.ref_start + 1}..{self.ref_end}{strand} "
                f"{self.identity * 100:.1f}% identity, "
                f"{len(self.differences)} difference"
                f"{'' if len(self.differences) == 1 else 's'}")


# ---------------------------------------------------------------------------
# Seeding
# ---------------------------------------------------------------------------


def _kmer_index(seq: str, k: int) -> dict[str, list[int]]:
    index: dict[str, list[int]] = {}
    for i in range(len(seq) - k + 1):
        index.setdefault(seq[i:i + k], []).append(i)
    return index


def find_diagonal(
    reference: str, query: str, k: int = 12, min_votes: int = 3
) -> tuple[int, int] | None:
    """Best ``(diagonal, votes)`` for this query, or None if it does not fit.

    The diagonal is ``ref_position - query_position``.  Requiring several
    votes rather than one stops a single repeated k-mer from dictating the
    placement, which matters on a plasmid full of repeats.
    """
    if len(query) < k or len(reference) < k:
        return None
    index = _kmer_index(reference, k)
    votes: dict[int, int] = {}
    # Step through the query rather than taking every k-mer: one vote every
    # k/2 bases is ample to find the diagonal and halves the work.
    step = max(1, k // 2)
    for position in range(0, len(query) - k + 1, step):
        for hit in index.get(query[position:position + k], ()):
            diagonal = hit - position
            votes[diagonal] = votes.get(diagonal, 0) + 1
    if not votes:
        return None
    # An indel splits the vote between two neighbouring diagonals; taking
    # the winner is enough, because the band around it is wide enough to
    # cover the other.
    best = max(votes.items(), key=lambda item: item[1])
    if best[1] < min_votes:
        return None
    return best


# ---------------------------------------------------------------------------
# Banded semi-global alignment
# ---------------------------------------------------------------------------


def banded_align(
    reference: str, query: str, offset: int, band: int = 30
) -> Alignment | None:
    """Align ``query`` to ``reference`` within ``band`` of a known diagonal.

    ``offset`` is the expected reference coordinate of the query's first
    base.  Gaps at the ends of the reference are free; the query is aligned
    in full.
    """
    n = len(query)
    if n == 0:
        return None

    window_start = max(0, offset - band)
    window_end = min(len(reference), offset + n + band)
    window = reference[window_start:window_end]
    m = len(window)
    if m == 0:
        return None

    # The band must be centred on the column where the query is expected to
    # start, which is `anchor`, not on column 0.  Centre it on 0 and a
    # perfectly accurate seed already sits at the edge of the band, so a
    # seed that underestimates the start by even one base puts the true
    # alignment outside the band -- the DP then forces a shifted path and
    # returns hundreds of spurious differences for a single inserted base.
    anchor = offset - window_start

    width = 2 * band + 1
    negative = float("-inf")

    # row[k] corresponds to window index j = i + anchor + k - band.
    previous = [negative] * width
    pointers: list[list[int]] = []

    # i = 0: no query consumed.  A free leading gap in the reference means
    # every starting column within the band costs nothing.
    for k in range(width):
        j = anchor + k - band
        previous[k] = 0.0 if 0 <= j <= m else negative

    for i in range(1, n + 1):
        current = [negative] * width
        row_pointers = [0] * width
        query_base = query[i - 1]
        for k in range(width):
            j = i + anchor + k - band
            if j < 0 or j > m:
                continue

            best = negative
            move = 0

            # Diagonal: consume one query base and one reference base.
            if j >= 1:
                diagonal = previous[k]
                if diagonal > negative:
                    score = diagonal + (
                        MATCH if window[j - 1] == query_base else MISMATCH
                    )
                    if score > best:
                        best, move = score, 1

            # Up: consume a query base against a reference gap (insertion).
            if k + 1 < width:
                up = previous[k + 1]
                if up > negative:
                    score = up + GAP
                    if score > best:
                        best, move = score, 2

            # Left: consume a reference base against a query gap (deletion).
            if k >= 1 and current[k - 1] > negative:
                score = current[k - 1] + GAP
                if score > best:
                    best, move = score, 3

            current[k] = best
            row_pointers[k] = move
        pointers.append(row_pointers)
        previous = current

    # Free trailing gap: take the best cell in the final row.
    best_k, best_score = -1, negative
    for k in range(width):
        j = n + anchor + k - band
        if 0 <= j <= m and previous[k] > best_score:
            best_k, best_score = k, previous[k]
    if best_k < 0:
        return None

    # Traceback.
    differences: list[Difference] = []
    matches = 0
    i, k = n, best_k
    end_j = i + anchor + k - band
    while i > 0:
        move = pointers[i - 1][k]
        j = i + anchor + k - band
        if move == 1:
            ref_base = window[j - 1]
            read_base = query[i - 1]
            if ref_base == read_base:
                matches += 1
            else:
                differences.append(Difference(
                    "mismatch", window_start + j - 1, ref_base, read_base, i - 1
                ))
            i -= 1
        elif move == 2:
            differences.append(Difference(
                "insertion", window_start + j - 1, "-", query[i - 1], i - 1
            ))
            i -= 1
            k += 1
        elif move == 3:
            differences.append(Difference(
                "deletion", window_start + j - 1, window[j - 1], "-", i - 1
            ))
            k -= 1
        else:
            break
    start_j = i + anchor + k - band

    differences.reverse()
    return Alignment(
        ref_start=window_start + max(start_j, 0),
        ref_end=window_start + end_j,
        query_start=0,
        query_end=n,
        strand=1,
        score=int(best_score),
        matches=matches,
        differences=differences,
    )


def align(
    reference: DnaSeq | str,
    query: str,
    k: int = 12,
    band: int = 30,
    try_reverse: bool = True,
) -> Alignment | None:
    """Align a read to a reference, trying both strands.

    For a circular reference the sequence is extended by its own start so a
    read crossing the origin still aligns as one block; coordinates are
    mapped back into range afterwards.
    """
    circular = isinstance(reference, DnaSeq) and reference.circular
    bases = reference.bases if isinstance(reference, DnaSeq) else str(reference).upper()
    length = len(bases)
    if not bases or not query:
        return None

    search_space = bases
    if circular:
        # Enough overlap for any Sanger read to cross the origin intact.
        pad = min(len(query) + band, length)
        search_space = bases + bases[:pad]

    candidates: list[tuple[str, int]] = [(query.upper(), 1)]
    if try_reverse:
        candidates.append((reverse_complement(query.upper()), -1))

    best: Alignment | None = None
    for sequence, strand in candidates:
        seed = find_diagonal(search_space, sequence, k=k)
        if seed is None:
            continue
        result = banded_align(search_space, sequence, seed[0], band=band)
        if result is None:
            continue
        result.strand = strand
        if best is None or result.score > best.score:
            best = result

    if best is not None and circular:
        best.ref_start %= length
        best.ref_end = best.ref_end % length or length
        best.differences = [
            Difference(d.kind, d.ref_position % length, d.ref_base,
                       d.read_base, d.read_position, d.quality)
            for d in best.differences
        ]
    return best


# ---------------------------------------------------------------------------
# Clone validation
# ---------------------------------------------------------------------------


@dataclass
class ReadResult:
    """The verdict on one trace."""

    name: str
    alignment: Alignment | None
    differences: list[Difference] = field(default_factory=list)
    trimmed_length: int = 0
    trim_start: int = 0
    """Where the trimmed read begins in the file, so a peak can be found."""
    mean_quality: float = 0.0
    note: str = ""
    identity_ok: bool = True
    """False when the read matched too poorly to be read as this construct.

    Kept as its own flag rather than inferred from ``note``: the verdict is
    the thing a bench decision hangs on, and it must not depend on the
    wording of a message.
    """

    @property
    def confident_differences(self) -> list[Difference]:
        return [d for d in self.differences if d.is_confident]

    @property
    def passed(self) -> bool:
        """A clone passes only when it matched *and* nothing it disagrees on
        is dismissable.

        A read that aligned below the identity threshold never passes, even
        though its hundreds of differences may individually sit in
        low-quality stretches: at that point the honest statement is "this
        does not look like the construct", not "no believable differences".
        False "OK" is the expensive direction of this call -- a wrong clone
        carried forward costs a week, a re-pick costs an afternoon.
        """
        return (
            self.alignment is not None
            and self.identity_ok
            and not self.confident_differences
        )

    @property
    def coverage(self) -> tuple[int, int]:
        if self.alignment is None:
            return (0, 0)
        return (self.alignment.ref_start, self.alignment.ref_end)

    def __str__(self) -> str:
        if self.alignment is None:
            return f"{self.name}: did not align ({self.note})"
        verdict = "OK" if self.passed else "DIFFERS"
        return (f"{self.name}: {verdict} -- {self.alignment}, "
                f"{len(self.confident_differences)} confident")


@dataclass
class CloneReport:
    """The result of checking a set of reads against an intended construct."""

    reference: str
    results: list[ReadResult] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        return bool(self.results) and all(r.passed for r in self.results)

    def covered_positions(self) -> set[int]:
        positions: set[int] = set()
        for result in self.results:
            if result.alignment is None:
                continue
            start, end = result.alignment.ref_start, result.alignment.ref_end
            if start <= end:
                positions.update(range(start, end))
            else:
                positions.update(range(start, len(self.reference)))
                positions.update(range(0, end))
        return positions

    def coverage_fraction(self) -> float:
        if not self.reference:
            return 0.0
        return len(self.covered_positions()) / len(self.reference)

    def summary(self) -> str:
        lines = [f"{len(self.results)} read(s), "
                 f"{self.coverage_fraction() * 100:.1f}% of the construct covered"]
        for result in self.results:
            lines.append(f"  {result}")
            for difference in result.confident_differences:
                lines.append(f"      {difference.describe()}")
        if self.coverage_fraction() < 1.0:
            lines.append("  note: uncovered regions were not checked at all")
        return "\n".join(lines)


def read_index_of(difference: Difference, strand: int, trimmed_length: int) -> int:
    """Where a difference sits in the trimmed read, counting along the file.

    A reverse-strand read is reverse complemented before alignment, so
    ``read_position`` counts from the other end.  Add a ReadResult's
    ``trim_start`` to the answer to get a position in the whole read.
    """
    if strand == -1:
        return trimmed_length - 1 - difference.read_position
    return difference.read_position


def validate_clone(
    record: Record | DnaSeq,
    traces: Iterable[Trace | tuple[str, str]],
    quality_cutoff: int = 20,
    min_identity: float = 0.90,
    band: int = 30,
) -> CloneReport:
    """Check Sanger reads against the construct they should match.

    Accepts :class:`~plasmid.io_ab1.Trace` objects or plain ``(name,
    sequence)`` pairs.  Reads are quality-trimmed first, because the
    low-quality head and tail of a Sanger read generate mismatches that are
    artefacts of the chemistry and would otherwise swamp the real ones.

    The report distinguishes confident differences from likely sequencing
    error, and states how much of the construct the reads actually cover --
    a clone is not verified where nobody looked.
    """
    molecule = record.seq if isinstance(record, Record) else record
    report = CloneReport(reference=molecule.bases)

    for item in traces:
        if isinstance(item, Trace):
            name = item.sample_name or item.path or "read"
            sequence, trim_start, _end = trimmed_bases(item, cutoff=quality_cutoff)
            qualities = item.qualities[trim_start:trim_start + len(sequence)]
            mean_quality = (sum(qualities) / len(qualities)) if qualities else 0.0
        else:
            name, sequence = item
            sequence = sequence.upper()
            qualities = []
            trim_start = 0
            mean_quality = 0.0

        if not sequence:
            report.results.append(ReadResult(
                name, None, note="nothing left after quality trimming"
            ))
            continue

        alignment = align(molecule, sequence, band=band)
        if alignment is None:
            report.results.append(ReadResult(
                name, None, trimmed_length=len(sequence),
                mean_quality=mean_quality,
                note="no matching region found in the construct",
            ))
            continue

        # Attach the read's quality at each difference, and where it sits in
        # the file.  This happens before the identity check so that a poorly
        # matching read is reported with the same evidence as a good one,
        # rather than with a list of quality-less differences that nothing
        # can act on.
        enriched: list[Difference] = []
        for difference in alignment.differences:
            index = read_index_of(difference, alignment.strand, len(sequence))
            quality = qualities[index] if 0 <= index < len(qualities) else None
            enriched.append(Difference(
                difference.kind, difference.ref_position, difference.ref_base,
                difference.read_base, difference.read_position, quality,
                read_index=trim_start + index,
            ))

        identity_ok = alignment.identity >= min_identity
        report.results.append(ReadResult(
            name=name,
            alignment=alignment,
            differences=enriched,
            trimmed_length=len(sequence),
            trim_start=trim_start,
            mean_quality=mean_quality,
            identity_ok=identity_ok,
            note="" if identity_ok else (
                f"only {alignment.identity * 100:.1f}% identical; "
                "is this the right reference?"
            ),
        ))

    return report


def differences_as_features(report: CloneReport) -> list[Feature]:
    """Confident differences as features, so they appear on the map."""
    out: list[Feature] = []
    for result in report.results:
        for difference in result.confident_differences:
            out.append(Feature(
                start=difference.ref_position,
                end=difference.ref_position + 1,
                strand=0,
                type="variation",
                label=difference.describe(),
                qualifiers={
                    "label": [difference.describe()],
                    "note": [f"from read {result.name}"],
                    "inference": ["plasmid.align"],
                },
            ))
    return out
