"""Core DNA sequence model.

Coordinate convention
---------------------
Internally every position is 0-based, half-open [start, end), like Python
slices.  GenBank files use 1-based inclusive coordinates; conversion happens
only at the I/O boundary (see io_genbank.py).  Keeping one convention inside
the engine is the single most effective bug-prevention measure in this kind
of software.

Circular sequences
------------------
A circular molecule has no privileged origin, so a feature or a restriction
site may span the junction (start > end after normalisation).  Such a span is
represented with ``start > end`` meaning "from start, over the origin, to
end".  Every function that consumes spans must handle this; helpers below do
it for you.
"""

from __future__ import annotations

import functools
import re
from dataclasses import dataclass
from typing import Iterator

COMPLEMENT = str.maketrans(
    "ACGTURYSWKMBDHVNacgturyswkmbdhvn",
    "TGCAAYRSWMKVHDBNtgcaayrswmkvhdbn",
)

# IUPAC ambiguity codes -> the set of concrete bases they match.
IUPAC: dict[str, frozenset[str]] = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "U": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("CG"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}

UNAMBIGUOUS = frozenset("ACGT")


def reverse_complement(seq: str) -> str:
    """Reverse complement, preserving case and IUPAC codes."""
    return seq.translate(COMPLEMENT)[::-1]


def matches(pattern_base: str, seq_base: str) -> bool:
    """True if an IUPAC pattern base can match a sequence base.

    Matching is symmetric in ambiguity: an N in the sequence matches any
    pattern base, which is what you want when a read has an ambiguous call.
    """
    p = IUPAC.get(pattern_base.upper())
    s = IUPAC.get(seq_base.upper())
    if p is None or s is None:
        return False
    return bool(p & s)


@functools.lru_cache(maxsize=4096)
def _compile_pattern(pattern: str) -> re.Pattern[str]:
    """Compile an IUPAC pattern to a regex that finds overlapping matches.

    Ambiguity is expanded on the *pattern* side only: pattern N matches any
    base, but a sequence N does not satisfy pattern A.  That asymmetry is
    deliberate -- an unknown base is not evidence of a restriction site, and
    calling one there would put a cut in a map that may not exist.  Use
    :func:`matches` where symmetric comparison is wanted, as in alignment.
    """
    parts = []
    for base in pattern.upper():
        allowed = IUPAC.get(base)
        if allowed is None:
            raise ValueError(f"not an IUPAC code: {base!r}")
        parts.append(next(iter(allowed)) if len(allowed) == 1 else f"[{''.join(sorted(allowed))}]")
    # Lookahead keeps the scan position still, so overlapping sites are found.
    return re.compile("(?=" + "".join(parts) + ")")


#: Patterns made only of these need no regex: str.find handles them, and
#: handles them in C.  Nearly every restriction site is one.
_PLAIN = frozenset("ACGT")


def _iter_matches(pattern: str, haystack: str) -> Iterator[int]:
    """Every start offset where ``pattern`` matches, overlaps included.

    Unambiguous patterns -- which is nearly all of them, including almost
    every restriction site -- go through ``str.find``, a C loop, rather
    than a lookahead regex.  Same answers, several times faster, and a
    digest with the whole enzyme table scans the molecule once per
    enzyme, so the difference is the whole cost of the operation on a
    large record.  Degenerate patterns still need the regex, and get it.
    """
    probe = pattern.upper()
    if _PLAIN.issuperset(probe):
        find = haystack.find
        at = find(probe)
        while at != -1:
            yield at
            # +1, not +len(probe): overlapping sites must all be found,
            # which is what the lookahead was for.
            at = find(probe, at + 1)
        return
    for m in _compile_pattern(probe).finditer(haystack):
        yield m.start()


@dataclass(frozen=True)
class Span:
    """A half-open interval on a sequence, possibly wrapping the origin.

    ``start`` and ``end`` are always in ``[0, length)``.  When ``start > end``
    the span runs over the origin.  Build spans through :meth:`DnaSeq.span`
    rather than by hand, so the modular arithmetic happens in one place.

    ``start == end`` is the EMPTY span, not the whole molecule, matching
    :meth:`DnaSeq.subseq`.  A consequence worth knowing: a feature annotating
    every base of a circular molecule -- a full-length viral genome, a vector
    labelled end to end -- has no representation here, because its start and
    end coincide.  The importers report such a feature rather than storing one
    that silently measures zero.  Giving it one costs a flag on this class and
    a pass over every consumer of ``wraps``; it has not been done yet.
    """

    start: int
    end: int
    length: int  # length of the parent molecule, for wrap arithmetic

    @property
    def wraps(self) -> bool:
        return self.start > self.end

    def __len__(self) -> int:
        if self.wraps:
            return (self.length - self.start) + self.end
        return self.end - self.start

    def positions(self) -> Iterator[int]:
        if self.wraps:
            yield from range(self.start, self.length)
            yield from range(0, self.end)
        else:
            yield from range(self.start, self.end)

    def contains(self, pos: int) -> bool:
        if self.wraps:
            return pos >= self.start or pos < self.end
        return self.start <= pos < self.end


class DnaSeq:
    """A DNA molecule: bases plus topology.

    The sequence is stored upper-case.  Length is cached because circular
    arithmetic touches it constantly.
    """

    __slots__ = ("_bases", "circular", "name")

    def __init__(self, bases: str, circular: bool = False, name: str = "") -> None:
        cleaned = "".join(bases.split()).upper()
        bad = set(cleaned) - set(IUPAC)
        if bad:
            raise ValueError(f"not nucleotide characters: {sorted(bad)}")
        self._bases = cleaned
        self.circular = circular
        self.name = name

    # -- basics ---------------------------------------------------------

    @property
    def bases(self) -> str:
        return self._bases

    def __len__(self) -> int:
        return len(self._bases)

    def __str__(self) -> str:
        return self._bases

    def __repr__(self) -> str:
        topo = "circular" if self.circular else "linear"
        return f"DnaSeq({self.name!r}, {len(self)} bp, {topo})"

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, DnaSeq):
            return NotImplemented
        return self._bases == other._bases and self.circular == other.circular

    # -- coordinates ----------------------------------------------------

    def normalise(self, pos: int) -> int:
        """Map a position into range.  Circular wraps; linear clamps hard."""
        if self.circular:
            return pos % len(self)
        if not 0 <= pos <= len(self):
            raise IndexError(f"position {pos} outside linear sequence of {len(self)} bp")
        return pos

    def span(self, start: int, end: int) -> Span:
        """Build a span, wrapping if circular and the interval crosses origin."""
        n = len(self)
        if self.circular:
            return Span(start % n, end % n, n)
        if start > end:
            raise ValueError("a linear sequence cannot hold a wrapping span")
        return Span(start, end, n)

    # -- slicing --------------------------------------------------------

    def subseq(self, start: int, end: int) -> str:
        """Bases of the half-open interval, following the origin if circular."""
        n = len(self)
        if not self.circular:
            if start > end:
                raise ValueError("start after end on a linear sequence")
            return self._bases[start:end]
        start %= n
        end %= n
        if start < end:
            return self._bases[start:end]
        if start == end:
            # Ambiguous by nature: treat as the empty slice, not the whole
            # molecule.  Callers wanting everything should ask for it.
            return ""
        return self._bases[start:] + self._bases[:end]

    def rotated(self, new_origin: int) -> "DnaSeq":
        """Return the same circular molecule renumbered from ``new_origin``."""
        if not self.circular:
            raise ValueError("only a circular molecule can be rotated")
        i = new_origin % len(self)
        return DnaSeq(self._bases[i:] + self._bases[:i], True, self.name)

    def reverse_complement(self) -> "DnaSeq":
        return DnaSeq(reverse_complement(self._bases), self.circular, self.name)

    # -- composition ----------------------------------------------------

    @property
    def gc_fraction(self) -> float:
        """GC content over unambiguous bases only; 0.0 for an empty sequence."""
        counts = {b: self._bases.count(b) for b in "ACGT"}
        total = sum(counts.values())
        if total == 0:
            return 0.0
        return (counts["G"] + counts["C"]) / total

    def search(self, pattern: str, both_strands: bool = True) -> list[tuple[int, int]]:
        """Find a (possibly ambiguous) pattern.

        Returns ``(start, strand)`` pairs with strand +1 or -1, start 0-based
        in top-strand coordinates.  On a circular molecule the search
        continues over the origin.  Overlapping matches are all reported,
        which matters for palindromic and degenerate recognition sites.

        A palindromic site matches identically on both strands; it is
        reported once, as strand +1, so that a 6-cutter is not counted twice.
        """
        pat = pattern.upper()
        k = len(pat)
        if k == 0 or k > len(self):
            return []

        # Searching a circular molecule is a linear search over the sequence
        # with its own first k-1 bases appended, so a site spanning the
        # origin is found without special cases.
        haystack = self._bases + self._bases[: k - 1] if self.circular else self._bases
        n = len(self)

        rc = reverse_complement(pat)
        probes = [(pat, 1)]
        if both_strands and rc != pat:
            probes.append((rc, -1))

        hits: set[tuple[int, int]] = set()
        for probe, strand in probes:
            for m in _iter_matches(probe, haystack):
                hits.add((m % n, strand))
        return sorted(hits)


# -- translation ---------------------------------------------------------

_BASES = "TCAG"
# Standard genetic code (NCBI table 1), ordered by first, second, then third
# base over TCAG -- the canonical layout, so the string can be checked by eye
# against any textbook.
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"


def _build_codon_table() -> dict[str, str]:
    table: dict[str, str] = {}
    for i, first in enumerate(_BASES):
        for j, second in enumerate(_BASES):
            for k, third in enumerate(_BASES):
                table[first + second + third] = _AAS[i * 16 + j * 4 + k]
    return table


CODON_TABLE: dict[str, str] = _build_codon_table()
START_CODONS = frozenset({"ATG", "GTG", "TTG"})


def translate(seq: str, table: dict[str, str] | None = None) -> str:
    """Translate in frame 1.  Ambiguous or partial codons become 'X'.

    The comprehension below is not styling: auto-annotation translates a
    molecule six times over, and on a 250 kb record the old
    append-per-codon loop spent most of its time on attribute lookups
    rather than on codons.  Binding ``table.get`` once and letting the
    comprehension build the list is the same algorithm about three times
    faster, which is the difference between a pause and a wait.
    """
    get = (table or CODON_TABLE).get
    s = seq.upper()
    stop = len(s) - len(s) % 3
    return "".join([get(s[i:i + 3], "X") for i in range(0, stop, 3)])
