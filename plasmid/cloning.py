"""Cloning simulation: restriction/ligation, Golden Gate and Gibson.

Representation of an end
------------------------
Every cut leaves two ends.  An end is described by the *top-strand* bases
lying between the two cut positions, plus whether the single strand that
protrudes is the 5' or the 3' one::

    EcoRI   G^AATTC          5' overhang, top-strand span "AATT"
            CTTAA^G

    KpnI    GGTAC^C          3' overhang, top-strand span "GTAC"
            C^CATGG

    SmaI    CCC^GGG          blunt, span ""

Reading both ends of a junction in top-strand coordinates is what makes
compatibility a plain equality test: two ends ligate when they are the same
kind and their spans are identical.  Represent one end on the top strand and
the other on the bottom and you get a reverse-complement comparison that is
easy to write backwards -- the classic Golden Gate bug where every overhang
comes out mirrored and nothing assembles.

Fragment coordinates
--------------------
A fragment's ``seq`` runs from its left top-strand cut to its right
top-strand cut, matching :mod:`plasmid.digest`.  Concatenating fragments in
order therefore reproduces the molecule exactly, which is the invariant the
tests check.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterable, Sequence

from .digest import find_sites
from .enzymes import Enzyme, get as get_enzyme
from .features import Feature, Record
from .seq import DnaSeq, reverse_complement

BLUNT = "blunt"
FIVE_PRIME = "5'"
THREE_PRIME = "3'"


@dataclass(frozen=True)
class End:
    """One end of a fragment."""

    overhang: str = ""       # top-strand bases of the single-stranded region
    kind: str = BLUNT        # BLUNT, FIVE_PRIME or THREE_PRIME
    enzyme: str | None = None

    @property
    def is_blunt(self) -> bool:
        return self.kind == BLUNT or not self.overhang

    def flipped(self) -> "End":
        """The same physical end, read from the other side of the molecule."""
        return End(reverse_complement(self.overhang), self.kind, self.enzyme)

    def compatible_with(self, other: "End") -> bool:
        """True if these two ends can be ligated to each other.

        Blunt ends always join (inefficiently, but they do).  Sticky ends
        join when the protruding strand is the same kind and the sequences
        are identical in the shared top-strand reading.
        """
        if self.is_blunt and other.is_blunt:
            return True
        if self.is_blunt != other.is_blunt:
            return False
        return self.kind == other.kind and self.overhang == other.overhang

    def __str__(self) -> str:
        if self.is_blunt:
            return "blunt"
        return f"{self.overhang} ({self.kind})"


@dataclass
class Fragment:
    """A double-stranded piece of DNA with defined ends."""

    seq: str
    left: End = field(default_factory=End)
    right: End = field(default_factory=End)
    name: str = ""
    features: list[Feature] = field(default_factory=list)
    #: Where this piece came from in the molecule it was cut out of,
    #: as a half-open span in that molecule's own coordinates, with
    #: start > end meaning it crosses the origin. Without it a
    #: fragment is just bases, and the annotations on the DNA it was
    #: cut from cannot be carried into whatever it is ligated into.
    origin: tuple[int, int] | None = None

    def __len__(self) -> int:
        return len(self.seq)

    def __str__(self) -> str:
        return f"{self.name or 'fragment'} {len(self.seq)} bp [{self.left} | {self.right}]"

    def flipped(self) -> "Fragment":
        """The same fragment in the opposite orientation."""
        n = len(self.seq)
        return Fragment(
            seq=reverse_complement(self.seq),
            left=self.right.flipped(),
            right=self.left.flipped(),
            name=self.name,
            # Turning the piece over turns every annotation on it over
            # too: last becomes first, and each one changes sense.
            features=[replace(f, start=n - f.end, end=n - f.start,
                              strand=-f.strand if f.strand else 0)
                      for f in reversed(self.features)],
            origin=self.origin,
        )


@dataclass
class Assembly:
    """A product of a ligation or assembly reaction."""

    seq: str
    circular: bool
    order: tuple[str, ...]        # fragment names, in assembled order
    orientations: tuple[int, ...]  # +1 or -1 per fragment

    def __len__(self) -> int:
        return len(self.seq)

    def to_record(self, name: str = "assembly") -> Record:
        return Record(
            DnaSeq(self.seq, circular=self.circular, name=name),
            description="product of in-silico assembly",
        )

    def __str__(self) -> str:
        topology = "circular" if self.circular else "linear"
        parts = ", ".join(
            f"{n}{'' if o > 0 else ' (rev)'}"
            for n, o in zip(self.order, self.orientations)
        )
        return f"{len(self.seq)} bp {topology}: {parts}"


# ---------------------------------------------------------------------------
# Digestion into ligatable fragments
# ---------------------------------------------------------------------------


def _end_at(mol: DnaSeq, site) -> End:
    """Describe the end created by one cut site."""
    low = min(site.top_cut, site.bottom_cut)
    high = max(site.top_cut, site.bottom_cut)
    overhang = mol.subseq(low % len(mol), high % len(mol)) if high > low else ""
    if site.bottom_cut > site.top_cut:
        kind = FIVE_PRIME
    elif site.bottom_cut < site.top_cut:
        kind = THREE_PRIME
    else:
        kind = BLUNT
    return End(overhang, kind, site.name)


def restriction_fragments(
    mol: DnaSeq, enzymes: Sequence[Enzyme | str], name: str = "",
    features: Sequence[Feature] | None = None,
) -> list[Fragment]:
    """Cut a molecule and return fragments carrying their end chemistry.

    This is the cloning-aware counterpart of :func:`plasmid.digest.digest`,
    which reports lengths for a gel.  Here the overhangs are kept, because
    they decide what can be ligated to what.

    ``features`` is the molecule's annotations, if the caller has them.
    A :class:`DnaSeq` carries none, so without this each fragment came
    back as anonymous bases and "what is on this piece" -- the question
    that tells one 2 kb fragment from another -- had no answer. The ones
    a cut went through are left off: a half promoter is not a promoter.
    """
    from .construct import carry
    sites = find_sites(mol, enzymes)
    n = len(mol)
    if not sites:
        return []

    # Collapse sites sharing a top-strand cut; keep one end description.
    by_cut: dict[int, object] = {}
    for site in sites:
        by_cut.setdefault(site.top_cut % n if mol.circular else site.top_cut, site)
    cuts = sorted(by_cut)

    base = name or mol.name or "frag"
    fragments: list[Fragment] = []

    if mol.circular:
        for i, cut in enumerate(cuts):
            nxt = cuts[(i + 1) % len(cuts)]
            seq = mol.subseq(cut, nxt) if len(cuts) > 1 else mol.bases
            fragments.append(
                Fragment(
                    seq=seq,
                    left=_end_at(mol, by_cut[cut]),
                    right=_end_at(mol, by_cut[nxt]),
                    name=f"{base}_{i + 1}",
                    origin=(cut, nxt if len(cuts) > 1 else cut),
                    features=(
                        [] if not features else
                        carry(mol, list(features), (cut, nxt), 0, False,
                              len(seq))[0]),
                )
            )
    else:
        boundaries = [0, *cuts, n]
        for i in range(len(boundaries) - 1):
            start, stop = boundaries[i], boundaries[i + 1]
            if stop <= start:
                continue
            left = End() if start == 0 else _end_at(mol, by_cut[start])
            right = End() if stop == n else _end_at(mol, by_cut[stop])
            fragments.append(
                Fragment(mol.bases[start:stop], left, right,
                         f"{base}_{i + 1}",
                         features=(
                             [] if not features else
                             carry(mol, list(features), (start, stop), 0,
                                   False, stop - start)[0]),
                         origin=(start, stop))
            )
    return fragments


# ---------------------------------------------------------------------------
# Ligation
# ---------------------------------------------------------------------------


def ligate(
    fragments: Sequence[Fragment],
    circular: bool = True,
    allow_flip: bool = True,
    require_all: bool = True,
    max_products: int = 200,
) -> list[Assembly]:
    """Enumerate the products that the given fragments can ligate into.

    Searches orderings and orientations whose adjacent ends are compatible.
    With ``circular`` the last fragment must also close onto the first,
    which is what makes a plasmid rather than a linear concatamer.

    Rotations and whole-assembly flips of the same circular product are the
    same molecule, so they are reported once.
    """
    if not fragments:
        return []

    pieces = list(fragments)
    products: list[Assembly] = []
    seen: set[str] = set()

    def canonical(seq: str, is_circular: bool) -> str:
        """A key identifying the molecule regardless of how it is written."""
        if not is_circular:
            return min(seq, reverse_complement(seq))
        rotations = {seq[i:] + seq[:i] for i in range(len(seq))}
        rc = reverse_complement(seq)
        rotations |= {rc[i:] + rc[:i] for i in range(len(rc))}
        return min(rotations) if rotations else seq

    def extend(chain: list[tuple[int, int, Fragment]], used: set[int]) -> None:
        if len(products) >= max_products:
            return

        if (not require_all or len(used) == len(pieces)) and len(chain) >= 1:
            first = chain[0][2]
            last = chain[-1][2]
            if circular:
                if last.right.compatible_with(first.left):
                    seq = "".join(f.seq for _, _, f in chain)
                    key = canonical(seq, True)
                    if key not in seen:
                        seen.add(key)
                        products.append(Assembly(
                            seq, True,
                            tuple(f.name for _, _, f in chain),
                            tuple(o for _, o, _ in chain),
                        ))
            elif len(used) == len(pieces):
                seq = "".join(f.seq for _, _, f in chain)
                key = canonical(seq, False)
                if key not in seen:
                    seen.add(key)
                    products.append(Assembly(
                        seq, False,
                        tuple(f.name for _, _, f in chain),
                        tuple(o for _, o, _ in chain),
                    ))

        for index, piece in enumerate(pieces):
            if index in used:
                continue
            options = [(piece, 1)]
            if allow_flip:
                options.append((piece.flipped(), -1))
            for candidate, orientation in options:
                if chain and not chain[-1][2].right.compatible_with(candidate.left):
                    continue
                chain.append((index, orientation, candidate))
                used.add(index)
                extend(chain, used)
                used.discard(index)
                chain.pop()

    extend([], set())
    products.sort(key=lambda a: (-len(a.seq), a.order))
    return products


# ---------------------------------------------------------------------------
# Golden Gate
# ---------------------------------------------------------------------------


def golden_gate(
    inputs: Sequence[Record | DnaSeq],
    enzyme: Enzyme | str = "BsaI",
    max_products: int = 50,
) -> list[Assembly]:
    """Simulate a one-pot Type IIS assembly.

    Each input is cut with the enzyme; fragments that still contain a
    recognition site are discarded, since in a real one-pot reaction they
    are re-cut until they no longer are.  That is exactly what makes the
    method work: only the pieces whose sites were cut away survive, so the
    backbone's dropout cannot come back.
    """
    enz = enzyme if isinstance(enzyme, Enzyme) else get_enzyme(enzyme)

    surviving: list[Fragment] = []
    for i, item in enumerate(inputs):
        mol = item.seq if isinstance(item, Record) else item
        label = (item.name if isinstance(item, Record) else mol.name) or f"part{i + 1}"
        for fragment in restriction_fragments(mol, [enz], name=label):
            piece = DnaSeq(fragment.seq, circular=False)
            # Test for the recognition sequence itself, not for a cuttable
            # site. A Type IIS enzyme cuts well outside its site, so a short
            # arm can carry GGTCTC while find_sites() reports nothing --
            # the cut position falls off the end of the isolated fragment.
            # In the pot that arm is still substrate, so it must not survive.
            if piece.search(enz.site, both_strands=True):
                continue
            surviving.append(fragment)

    return ligate(surviving, circular=True, allow_flip=True,
                  require_all=True, max_products=max_products)


# ---------------------------------------------------------------------------
# Gibson / overlap assembly
# ---------------------------------------------------------------------------


def _overlap_length(a: str, b: str, minimum: int, maximum: int) -> int:
    """Longest suffix of ``a`` that is a prefix of ``b``, within bounds."""
    limit = min(len(a), len(b), maximum)
    for size in range(limit, minimum - 1, -1):
        if a[-size:] == b[:size]:
            return size
    return 0


def gibson(
    fragments: Sequence[Fragment | str],
    min_overlap: int = 15,
    max_overlap: int = 60,
    circular: bool = True,
    allow_flip: bool = True,
    max_products: int = 50,
) -> list[Assembly]:
    """Simulate Gibson / HiFi assembly by sequence overlap.

    Joins fragments whose ends share identical sequence of at least
    ``min_overlap`` bases.  The shared region appears once in the product,
    not twice -- getting that wrong inflates every assembly by the overlap
    length times the number of junctions, which is the easiest way to
    produce a plausible-looking but wrong construct.
    """
    pieces: list[Fragment] = []
    for i, item in enumerate(fragments):
        if isinstance(item, str):
            pieces.append(Fragment(item.upper(), name=f"frag{i + 1}"))
        else:
            pieces.append(item)
    if not pieces:
        return []

    products: list[Assembly] = []
    seen: set[str] = set()

    def canonical(seq: str, is_circular: bool) -> str:
        if not is_circular:
            return min(seq, reverse_complement(seq))
        rotations = {seq[i:] + seq[:i] for i in range(len(seq))}
        rc = reverse_complement(seq)
        rotations |= {rc[i:] + rc[:i] for i in range(len(rc))}
        return min(rotations)

    def extend(chain: list[tuple[int, Fragment]], used: set[int], seq: str) -> None:
        if len(products) >= max_products:
            return

        if len(used) == len(pieces):
            final = seq
            ok = True
            if circular:
                # The product must also close on itself.
                closing = _overlap_length(final, final, min_overlap, max_overlap)
                if closing:
                    final = final[:-closing]
                else:
                    ok = False
            if ok:
                key = canonical(final, circular)
                if key not in seen:
                    seen.add(key)
                    products.append(Assembly(
                        final, circular,
                        tuple(f.name for _, f in chain),
                        tuple(o for o, _ in chain),
                    ))

        for index, piece in enumerate(pieces):
            if index in used:
                continue
            options = [(piece, 1)]
            if allow_flip:
                options.append((piece.flipped(), -1))
            for candidate, orientation in options:
                if not chain:
                    chain.append((orientation, candidate))
                    used.add(index)
                    extend(chain, used, candidate.seq)
                    used.discard(index)
                    chain.pop()
                    continue
                size = _overlap_length(seq, candidate.seq, min_overlap, max_overlap)
                if not size:
                    continue
                chain.append((orientation, candidate))
                used.add(index)
                # The overlap is shared, so it is written once.
                extend(chain, used, seq + candidate.seq[size:])
                used.discard(index)
                chain.pop()

    extend([], set(), "")
    products.sort(key=lambda a: (-len(a.seq), a.order))
    return products
