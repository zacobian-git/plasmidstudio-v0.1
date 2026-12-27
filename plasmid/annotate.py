"""Automatic feature annotation.

What this does
--------------
Scans a molecule for known sequence elements and returns them as features,
the way SnapGene's "auto-annotate" does.  Matching works on both strands,
honours IUPAC ambiguity, and spans the origin of a circular molecule.

Two kinds of match
------------------
*Nucleotide* matching finds elements whose DNA sequence is fixed: promoters,
operators, recombinase sites, priming sites, terminators.

*Peptide* matching finds elements that are defined by the protein they
encode, not by one DNA spelling: affinity tags and protease sites.  A His6
tag can be written ``CATCACCATCACCATCAC`` or ``CACCACCACCACCACCAC`` or any
of 6**6 other synonyms, so searching DNA for one spelling finds almost
nothing.  These are instead found by translating all six frames and
searching the protein, then mapping the hit back to nucleotide coordinates.
That is the difference between finding a tag and missing it.

HONEST LIMITS OF THE BUILT-IN LIBRARY
-------------------------------------
The library below holds short, standard elements whose sequences are
unambiguous and widely published.  It deliberately does NOT contain long
elements -- the CMV promoter, AmpR, EGFP, pUC ori -- because those run
600-1000 bp and no useful purpose is served by an approximate copy.  A
wrong 800-base "AmpR" would annotate confidently and be wrong, which is
worse than annotating nothing.

For those, build a library from sequences you already trust:

    library = load_library_from_genbank(Path("vectors").glob("*.gb"))
    features = annotate(record, extra=library)

That is also the better long-term answer: a lab's own validated constructs
are a more reliable reference than any list shipped in source code.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

from .features import Feature, Record
from .seq import DnaSeq, reverse_complement, translate


@dataclass(frozen=True)
class KnownFeature:
    """A library entry: something to look for, and what to call it."""

    name: str
    sequence: str                 # DNA, or peptide when kind == "peptide"
    type: str = "misc_feature"
    kind: str = "dna"             # "dna" or "peptide"
    note: str = ""
    #: Minimum fraction of bases that must match, 1.0 meaning exact.
    identity: float = 1.0

    @property
    def length(self) -> int:
        return len(self.sequence)


# ---------------------------------------------------------------------------
# Built-in library.  Short, standard, unambiguous elements only -- see the
# module docstring for why the long ones are not here.
# ---------------------------------------------------------------------------

_LIBRARY: list[KnownFeature] = [
    # --- phage promoters, also used as sequencing primer sites ----------
    KnownFeature("T7 promoter", "TAATACGACTCACTATAG", "promoter",
                 note="phage T7 RNA polymerase promoter"),
    KnownFeature("T3 promoter", "AATTAACCCTCACTAAAG", "promoter"),
    KnownFeature("SP6 promoter", "ATTTAGGTGACACTATAG", "promoter"),

    # --- terminators -----------------------------------------------------
    KnownFeature(
        "T7 terminator",
        "CTAGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG",
        "terminator", note="phi-10 terminator from pET vectors",
    ),

    # --- bacterial regulatory --------------------------------------------
    KnownFeature("lac operator", "GGAATTGTGAGCGGATAACAATT", "protein_bind",
                 note="LacI binding site"),
    KnownFeature("lac promoter -10", "TTTACACTTTATGCTTCCGGCTCG", "promoter",
                 note="lac promoter region"),
    KnownFeature("RBS", "AGGAGG", "RBS",
                 note="Shine-Dalgarno consensus; short, expect many hits"),

    # --- eukaryotic regulatory -------------------------------------------
    KnownFeature("Kozak sequence", "GCCRCCATGG", "regulatory",
                 note="translation initiation consensus"),
    KnownFeature("polyA signal", "AATAAA", "polyA_signal",
                 note="consensus hexamer; short, expect many hits"),

    # --- recombinase sites ------------------------------------------------
    KnownFeature("loxP", "ATAACTTCGTATAATGTATGCTATACGAAGTTAT",
                 "protein_bind", note="Cre recombinase site"),
    KnownFeature("FRT", "GAAGTTCCTATTCTCTAGAAAGTATAGGAACTTC",
                 "protein_bind", note="Flp recombinase site"),

    # --- common sequencing / priming sites --------------------------------
    KnownFeature("M13 fwd", "GTAAAACGACGGCCAGT", "primer_bind"),
    KnownFeature("M13 rev", "CAGGAAACAGCTATGAC", "primer_bind"),
    KnownFeature("BGH rev", "TAGAAGGCACAGTCGAGG", "primer_bind"),

    # --- affinity tags, matched as protein ---------------------------------
    KnownFeature("6xHis", "HHHHHH", "tag", kind="peptide",
                 note="polyhistidine tag"),
    KnownFeature("FLAG", "DYKDDDDK", "tag", kind="peptide"),
    KnownFeature("3xFLAG", "DYKDHDGDYKDHDIDYKDDDDK", "tag", kind="peptide"),
    KnownFeature("HA", "YPYDVPDYA", "tag", kind="peptide"),
    KnownFeature("Myc", "EQKLISEEDL", "tag", kind="peptide"),
    KnownFeature("V5", "GKPIPNPLLGLDST", "tag", kind="peptide"),
    KnownFeature("Strep-II", "WSHPQFEK", "tag", kind="peptide"),
    KnownFeature("AviTag", "GLNDIFEAQKIEWHE", "tag", kind="peptide"),
    KnownFeature("S-tag", "KETAAAKFERQHMDS", "tag", kind="peptide"),

    # --- protease cleavage sites, matched as protein ------------------------
    KnownFeature("TEV site", "ENLYFQ", "misc_feature", kind="peptide",
                 note="TEV protease cleaves after Q"),
    KnownFeature("PreScission site", "LEVLFQGP", "misc_feature", kind="peptide",
                 note="HRV 3C protease"),
    KnownFeature("Thrombin site", "LVPRGS", "misc_feature", kind="peptide"),
    KnownFeature("Factor Xa site", "IEGR", "misc_feature", kind="peptide"),
    KnownFeature("Enterokinase site", "DDDDK", "misc_feature", kind="peptide"),

    # --- linkers ------------------------------------------------------------
    KnownFeature("GS linker", "GGGGSGGGGS", "misc_feature", kind="peptide"),
    KnownFeature("P2A", "GSGATNFSLLKQAGDVEENPGP", "misc_feature", kind="peptide",
                 note="self-cleaving 2A peptide"),
    KnownFeature("T2A", "GSGEGRGSLLTCGDVEENPGP", "misc_feature", kind="peptide"),
]


def library() -> list[KnownFeature]:
    """The built-in library, as a fresh list."""
    return list(_LIBRARY)


# ---------------------------------------------------------------------------
# Matching
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Hit:
    """One match of a library entry on a molecule."""

    known: KnownFeature
    start: int
    end: int
    strand: int
    identity: float

    @property
    def length(self) -> int:
        return self.end - self.start


def _find_dna(mol: DnaSeq, known: KnownFeature) -> list[Hit]:
    """Exact (IUPAC-aware) search on both strands, wrapping the origin."""
    hits: list[Hit] = []
    n = len(mol)
    for start, strand in mol.search(known.sequence, both_strands=True):
        end = (start + known.length) % n if mol.circular else start + known.length
        if not mol.circular and end > n:
            continue
        hits.append(Hit(known, start, end, strand, 1.0))
    return hits


def _six_frame(mol: DnaSeq, pad: int = 0) -> tuple[list[tuple[str, int, int]], int]:
    """Translations of all six frames, and the length of the padded string.

    Returns ``([(protein, frame_offset, strand), ...], padded_length)``.

    For a circular molecule the sequence is extended by ``pad`` bases from
    its own start, so an element lying across the origin appears intact in
    the padded string.  ``pad`` must be at least the length of what is being
    searched for: padding by a codon only lets a codon straddle the origin,
    which was a bug -- an 18-base tag spanning the junction was missed.
    """
    bases = mol.bases
    if mol.circular and pad:
        extension = (bases * (pad // len(bases) + 1))[:pad]
        bases = bases + extension

    out: list[tuple[str, int, int]] = []
    for offset in range(3):
        out.append((translate(bases[offset:]), offset, 1))
    rc = reverse_complement(bases)
    for offset in range(3):
        out.append((translate(rc[offset:]), offset, -1))
    return out, len(bases)


def _find_peptide(
    mol: DnaSeq,
    known: KnownFeature,
    frames: tuple[list[tuple[str, int, int]], int] | None = None,
) -> list[Hit]:
    """Find a peptide in any of the six frames, mapped back to DNA coords.

    This is what makes tags findable at all: the DNA spelling of a His6 tag
    is not fixed, but the protein is.

    ``frames`` is a six-frame translation already computed by the caller,
    with whatever padding it chose.  Translating a molecule six times per
    library entry was most of the cost of auto-annotation -- seventeen
    peptides meant a hundred and two translations of the same sequence --
    and the padding only has to be at least as long as the element being
    searched for, so one translation padded for the longest serves them
    all.  Passing nothing keeps the function usable on its own.
    """
    n = len(mol)
    peptide = known.sequence.upper()
    nt_len = len(peptide) * 3
    hits: list[Hit] = []

    # Pad by the full length of the element plus a codon, so a tag lying
    # across the origin is present whole in at least one frame.
    if frames is None:
        frames, padded = _six_frame(mol, pad=nt_len + 2 if mol.circular else 0)
    else:
        frames, padded = frames

    for protein, offset, strand in frames:
        for match in re.finditer(f"(?={re.escape(peptide)})", protein):
            # Position within the (possibly reverse-complemented) string.
            local = offset + match.start() * 3

            if strand == 1:
                start_linear = local
            else:
                # An index i in the reverse complement corresponds to
                # padded - 1 - i on the forward strand, so a match of
                # nt_len bases starts at padded - local - nt_len.
                start_linear = padded - local - nt_len

            if mol.circular:
                start = start_linear % n
                end = (start_linear + nt_len) % n
            else:
                start, end = start_linear, start_linear + nt_len
                if start < 0 or end > n:
                    continue
            hits.append(Hit(known, start, end, strand, 1.0))

    # The same tag can be found in more than one frame only by coincidence;
    # de-duplicate identical spans.
    unique = {(h.start, h.end, h.strand): h for h in hits}
    return list(unique.values())


def find_known(
    mol: DnaSeq, entries: Sequence[KnownFeature] | None = None
) -> list[Hit]:
    """All library matches on a molecule, sorted by position."""
    entries = list(entries) if entries is not None else library()
    usable = [k for k in entries
              if k.length and k.length <= len(mol)]

    # One six-frame translation for every peptide in the library, padded
    # for the longest of them.  A shorter element searched in a
    # longer-padded string is still found; the extra tail only repeats
    # bases that are already there, and every hit is reduced modulo the
    # molecule's length and de-duplicated, so the padding cannot invent a
    # site.
    peptides = [k for k in usable if k.kind == "peptide"]
    frames = None
    if peptides:
        longest = max(len(k.sequence) for k in peptides) * 3
        frames = _six_frame(mol, pad=longest + 2 if mol.circular else 0)

    hits: list[Hit] = []
    for known in usable:
        if known.kind == "peptide":
            hits.extend(_find_peptide(mol, known, frames))
        else:
            hits.extend(_find_dna(mol, known))
    return sorted(hits, key=lambda h: (h.start, -h.length))


# ---------------------------------------------------------------------------
# Annotation
# ---------------------------------------------------------------------------


def _overlaps(a: Feature, b: Hit, length: int) -> bool:
    """True if an existing feature already covers most of this hit."""
    def positions(start: int, end: int) -> set[int]:
        if start > end:  # wraps the origin
            return set(range(start, length)) | set(range(0, end))
        return set(range(start, end))

    existing = positions(a.start, a.end)
    found = positions(b.start, b.end)
    if not found:
        return False
    return len(existing & found) / len(found) > 0.8


def annotate(
    record: Record,
    extra: Sequence[KnownFeature] | None = None,
    only_builtin: bool = False,
    replace: bool = False,
    max_hits_per_entry: int = 20,
) -> list[Feature]:
    """Add features for every library match not already annotated.

    Returns the features that were added.  Existing annotations win: if the
    record already calls a span "AmpR", a library hit covering the same span
    is skipped rather than duplicated.

    ``max_hits_per_entry`` guards against short consensus motifs -- a 6-base
    RBS or polyA hexamer occurs by chance every few hundred bases, and
    annotating 400 of them helps nobody.  Entries exceeding the limit are
    dropped with a note in the returned features' absence, not silently
    truncated to an arbitrary subset.
    """
    entries = library()
    if extra and not only_builtin:
        entries = entries + list(extra)
    elif extra and only_builtin:
        entries = list(extra)

    mol = record.seq
    hits = find_known(mol, entries)

    # Drop entries that hit so often they are noise rather than annotation.
    counts: dict[str, int] = {}
    for hit in hits:
        counts[hit.known.name] = counts.get(hit.known.name, 0) + 1
    hits = [h for h in hits if counts[h.known.name] <= max_hits_per_entry]

    if replace:
        record.features = [
            f for f in record.features
            if f.qualifiers.get("inference", [""])[0] != "plasmid.annotate"
        ]

    added: list[Feature] = []
    for hit in hits:
        if any(_overlaps(f, hit, len(mol)) for f in record.features):
            continue
        qualifiers: dict[str, list[str]] = {
            "label": [hit.known.name],
            # Mark provenance so a user can tell a guess from a curation,
            # and so re-annotating can replace only what it added.
            "inference": ["plasmid.annotate"],
        }
        if hit.known.note:
            qualifiers["note"] = [hit.known.note]
        if hit.known.kind == "peptide":
            qualifiers["note"] = qualifiers.get("note", []) + [
                "found by peptide match; DNA spelling may vary"
            ]
        feature = Feature(
            start=hit.start,
            end=hit.end,
            strand=hit.strand,
            type=hit.known.type,
            label=hit.known.name,
            qualifiers=qualifiers,
        )
        record.add(feature)
        added.append(feature)
    return added


# ---------------------------------------------------------------------------
# Building a library from files you already trust
# ---------------------------------------------------------------------------


def load_library_from_genbank(
    paths: Iterable[str | Path], min_length: int = 15
) -> list[KnownFeature]:
    """Build a library from annotated GenBank files.

    Every named feature in every file becomes a library entry, keyed by its
    label.  This is how to get the long elements the built-in library
    deliberately omits: point it at vectors whose annotation you trust, and
    the next construct gets annotated from them.

    Duplicate labels keep the first occurrence, so the earliest file in the
    sequence wins -- put your most trusted reference first.
    """
    from .io_genbank import read_genbank_file

    seen: dict[str, KnownFeature] = {}
    for path in paths:
        try:
            record = read_genbank_file(path)
        except (OSError, ValueError):
            continue
        for feature in record.features:
            label = feature.display_label
            if not label or label == feature.type:
                continue
            sequence = feature.extract(record.seq)
            if len(sequence) < min_length:
                continue
            if label in seen:
                continue
            seen[label] = KnownFeature(
                name=label,
                sequence=sequence,
                type=feature.type,
                kind="dna",
                note=f"from {Path(path).name}",
            )
    return list(seen.values())
