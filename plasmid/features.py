"""Sequence features (annotations).

A feature is a named span with a strand and a type.  Types follow the INSDC
feature-key vocabulary used by GenBank, because interoperating with GenBank
is the whole point of this format; the renderer maps types to colours.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .seq import DnaSeq, Span

#: Rough grouping used for colouring and for deciding what to draw first.
FEATURE_STYLES: dict[str, str] = {
    "CDS": "cds",
    "gene": "cds",
    "promoter": "regulatory",
    "terminator": "regulatory",
    "RBS": "regulatory",
    "enhancer": "regulatory",
    "polyA_signal": "regulatory",
    "rep_origin": "origin",
    "oriT": "origin",
    "primer_bind": "primer",
    "misc_feature": "misc",
    "protein_bind": "misc",
    "LTR": "misc",
    "sig_peptide": "tag",
    "misc_RNA": "rna",
    "ncRNA": "rna",
    "tRNA": "rna",
    "rRNA": "rna",
}


#: Feature types that are a file's bookkeeping rather than a part of the
#: molecule.  Every GenBank file carries a ``source`` spanning base 1 to
#: the end, holding the organism and the molecule type; a ``.dna`` file
#: carries none.  Drawing it puts a full-circle arc with a leader line on
#: every map read from GenBank, and a row naming no part of the construct
#: at the top of every feature list.  It is kept on the Record, so that
#: writing the file back writes it back unchanged, and left out of what
#: is shown.
BOOKKEEPING_TYPES = frozenset({"source"})


@dataclass
class Feature:
    """An annotation on a molecule.

    ``start`` and ``end`` are 0-based half-open in top-strand coordinates.
    On a circular molecule ``start > end`` means the feature crosses the
    origin -- common for a replication origin placed at position 1.
    """

    start: int
    end: int
    strand: int = 1          # +1, -1, or 0 for strand-less
    type: str = "misc_feature"
    label: str = ""
    qualifiers: dict[str, list[str]] = field(default_factory=dict)
    color: str | None = None

    def span(self, mol: DnaSeq) -> Span:
        return mol.span(self.start, self.end)

    def length(self, mol: DnaSeq) -> int:
        return len(self.span(mol))

    def wraps(self, mol: DnaSeq) -> bool:
        return mol.circular and self.start > self.end

    @property
    def style(self) -> str:
        return FEATURE_STYLES.get(self.type, "misc")

    @property
    def display_label(self) -> str:
        if self.label:
            return self.label
        for key in ("gene", "product", "label", "note", "standard_name"):
            vals = self.qualifiers.get(key)
            if vals:
                return vals[0]
        return self.type

    def extract(self, mol: DnaSeq) -> str:
        """The feature's sequence, reverse-complemented if on the minus strand."""
        s = mol.subseq(self.start, self.end)
        if self.strand == -1:
            from .seq import reverse_complement

            return reverse_complement(s)
        return s

    def translation(self, mol: DnaSeq) -> str | None:
        """Translate a CDS.  Returns None for a non-coding feature.

        If the record carries a /translation qualifier, that is returned
        unchanged -- the submitter's translation is authoritative, and
        silently recomputing it would hide a disagreement worth seeing.
        """
        if self.type != "CDS":
            return None
        given = self.qualifiers.get("translation")
        if given:
            return given[0]
        from .seq import translate

        return translate(self.extract(mol))


class Record:
    """A molecule plus its annotations: what a .gb or .dna file holds."""

    def __init__(
        self,
        seq: DnaSeq,
        features: list[Feature] | None = None,
        description: str = "",
        accession: str = "",
        metadata: dict[str, str] | None = None,
    ) -> None:
        self.seq = seq
        self.features: list[Feature] = features or []
        self.description = description
        self.accession = accession
        self.metadata = metadata or {}

    @property
    def name(self) -> str:
        return self.seq.name or self.accession or "unnamed"

    def __len__(self) -> int:
        return len(self.seq)

    def __repr__(self) -> str:
        topo = "circular" if self.seq.circular else "linear"
        return (f"Record({self.name!r}, {len(self.seq)} bp, {topo}, "
                f"{len(self.features)} features)")

    def add(self, feature: Feature) -> Feature:
        self.features.append(feature)
        return feature

    def shown_features(self) -> list[Feature]:
        """The features that name a part of the molecule.

        Everything but the file's own bookkeeping -- see
        ``BOOKKEEPING_TYPES``.  ``features`` still holds all of them, so
        writing the record back out loses nothing.
        """
        return [f for f in self.features if f.type not in BOOKKEEPING_TYPES]

    def feature_at(self, index: int) -> int:
        """Where in ``features`` the ``index``-th shown feature lives.

        Everything outside the engine counts features the way they are
        shown -- the map's ``data-feature``, the rows of the feature
        list, the index the edit and sequence routes take.  The
        bookkeeping is not shown and so is not counted, and this is the
        one place that turns the one numbering into the other.
        """
        shown = self.shown_features()
        if not 0 <= index < len(shown):
            raise IndexError(f"no feature {index}")
        wanted = shown[index]
        return next(i for i, f in enumerate(self.features) if f is wanted)

    def sorted_features(self) -> list[Feature]:
        """Largest first, so small features draw on top of the ones enclosing them."""
        return sorted(self.shown_features(), key=lambda f: -f.length(self.seq))

    def features_of_type(self, *types: str) -> list[Feature]:
        wanted = set(types)
        return [f for f in self.features if f.type in wanted]
