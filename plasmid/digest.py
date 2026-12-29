"""Restriction site finding and digestion.

Reverse-strand cut geometry
---------------------------
When a recognition site is found on the bottom strand at top-strand position
``p`` for an enzyme of site length ``L``, the enzyme's own frame runs the
other way.  Enzyme-frame offset ``c`` maps to top-strand bond index
``p + L - c``, which gives

    top_cut    = p + L - cut_bottom
    bottom_cut = p + L - cut_top

For a palindromic enzyme this reduces to the forward-strand result, as it
must.  For a Type IIS enzyme it correctly places the cut *upstream* of the
site.  Getting this wrong is the classic Golden Gate bug: the overhang comes
out reverse-complemented and nothing ligates.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

from .enzymes import ENZYMES, Enzyme, common_set, get
from .seq import DnaSeq, reverse_complement


@dataclass(frozen=True)
class Site:
    """One occurrence of a recognition site, with its cut positions."""

    enzyme: Enzyme
    start: int           # 0-based start of the recognition site, top coords
    strand: int          # +1 or -1
    top_cut: int         # bond index on the top strand
    bottom_cut: int      # bond index on the bottom strand

    @property
    def name(self) -> str:
        return self.enzyme.name

    @property
    def overhang_length(self) -> int:
        return abs(self.bottom_cut - self.top_cut)

    def overhang_seq(self, mol: DnaSeq) -> str:
        """The single-stranded overhang this cut leaves, 5'->3'.

        Empty for a blunt cut.  For a 5' overhang it is read off the top
        strand between the two cuts; for a 3' overhang, off the bottom.
        """
        lo, hi = sorted((self.top_cut, self.bottom_cut))
        if lo == hi:
            return ""
        frag = mol.subseq(lo % len(mol), hi % len(mol)) if mol.circular else mol.bases[lo:hi]
        if self.bottom_cut > self.top_cut:
            return frag                      # 5' overhang, top strand
        return reverse_complement(frag)      # 3' overhang, bottom strand

    def label_position(self, mol: DnaSeq) -> int:
        """Where a map should draw this enzyme's label: at the top-strand cut."""
        return self.top_cut % len(mol) if mol.circular else self.top_cut


def find_sites(
    mol: DnaSeq,
    enzymes: Iterable[Enzyme | str] | None = None,
    source: str | None = None,
) -> list[Site]:
    """All cut sites for the given enzymes, sorted by top-strand cut.

    Sites whose cut would fall off the end of a *linear* molecule are
    omitted: the enzyme binds but cannot cut, so reporting a cut there would
    invent a fragment that does not exist.

    ``source`` names where the DNA came from -- see
    :mod:`plasmid.methylation`.  Given one, sites that host methylation
    blocks are left out, because they are sequence matches at which nothing
    is cut.  Left as ``None`` the search is purely sequence-based, which is
    what callers wanting every match (the enzyme dialog, say) are asking
    for.
    """
    chosen: list[Enzyme] = []
    for item in enzymes if enzymes is not None else common_set():
        chosen.append(item if isinstance(item, Enzyme) else get(item))

    n = len(mol)
    found: list[Site] = []
    for enz in chosen:
        L = enz.site_length
        for start, strand in mol.search(enz.site, both_strands=True):
            if strand == 1:
                top = start + enz.cut_top
                bottom = start + enz.cut_bottom
            else:
                top = start + L - enz.cut_bottom
                bottom = start + L - enz.cut_top
            if not mol.circular:
                if min(top, bottom) < 0 or max(top, bottom) > n:
                    continue  # binds near the end but cannot cut
            found.append(Site(enz, start, strand, top, bottom))

    found.sort(key=lambda s: (s.top_cut % n if mol.circular else s.top_cut, s.name))
    if source is not None:
        from .methylation import cutting_sites
        found = cutting_sites(mol, found, source)
    return found


def site_counts(mol: DnaSeq, enzymes: Iterable[Enzyme | str] | None = None,
                source: str | None = None) -> dict[str, int]:
    counts: dict[str, int] = {}
    for site in find_sites(mol, enzymes, source):
        counts[site.name] = counts.get(site.name, 0) + 1
    return counts


def unique_cutters(
    mol: DnaSeq, enzymes: Iterable[Enzyme | str] | None = None,
    source: str | None = None,
) -> list[Site]:
    """Enzymes cutting exactly once -- the ones worth putting on a map.

    With a ``source``, counted from the cuts that really happen.  An enzyme
    with two matches of which methylation kills one cuts once, and belongs
    here; an enzyme whose only match is methylated cuts not at all, and does
    not.
    """
    sites = find_sites(mol, enzymes, source)
    counts: dict[str, int] = {}
    for s in sites:
        counts[s.name] = counts.get(s.name, 0) + 1
    return [s for s in sites if counts[s.name] == 1]


def non_cutters(
    mol: DnaSeq, enzymes: Iterable[Enzyme | str] | None = None,
    source: str | None = None,
) -> list[str]:
    """Enzymes with no site -- what you need when choosing a new cloning site.

    With a ``source`` this includes enzymes whose every site is methylated:
    for the purpose the list is for, an enzyme that cannot cut is as good as
    one with nowhere to cut.
    """
    chosen = [e if isinstance(e, Enzyme) else get(e)
              for e in (enzymes if enzymes is not None else common_set())]
    present = {s.name for s in find_sites(mol, chosen, source)}
    return sorted(e.name for e in chosen if e.name not in present)


@dataclass(frozen=True)
class Fragment:
    """A product of a digest."""

    start: int           # top-strand cut that opens this fragment
    end: int             # top-strand cut that closes it
    length: int
    left_enzyme: str | None
    right_enzyme: str | None
    wraps_origin: bool = False

    def __str__(self) -> str:
        left = self.left_enzyme or "end"
        right = self.right_enzyme or "end"
        return f"{self.length} bp ({left} -> {right})"


def digest(
    mol: DnaSeq, enzymes: Sequence[Enzyme | str],
    source: str | None = None,
) -> list[Fragment]:
    """Digest with one or more enzymes and return the fragments.

    Fragment lengths are measured between top-strand cuts, which is what a
    gel reports.  A circular molecule cut once yields one linear fragment of
    full length; cut n times it yields n fragments.  An uncut circle yields
    no fragments, and the caller should say "uncut" rather than "0 bands".

    Pass a ``source`` to have host methylation taken into account.  It
    changes the answer: a blocked site produces no cut, so the gel has fewer
    and longer bands than the sequence alone predicts.
    """
    sites = find_sites(mol, enzymes, source)
    n = len(mol)

    # Several enzymes can cut at the same bond; collapse to unique positions
    # so a shared cut does not produce a phantom zero-length fragment.
    by_pos: dict[int, list[str]] = {}
    for s in sites:
        pos = s.top_cut % n if mol.circular else s.top_cut
        by_pos.setdefault(pos, []).append(s.name)
    cuts = sorted(by_pos)

    if not cuts:
        return []

    frags: list[Fragment] = []
    if mol.circular:
        for i, pos in enumerate(cuts):
            nxt = cuts[(i + 1) % len(cuts)]
            length = (nxt - pos) % n
            if len(cuts) == 1:
                length = n  # single cut linearises the whole molecule
            frags.append(
                Fragment(
                    start=pos,
                    end=nxt,
                    length=length,
                    left_enzyme="/".join(sorted(by_pos[pos])),
                    right_enzyme="/".join(sorted(by_pos[nxt])),
                    wraps_origin=nxt < pos or len(cuts) == 1,
                )
            )
    else:
        bounds = [0, *cuts, n]
        names: list[str | None] = [None, *["/".join(sorted(by_pos[c])) for c in cuts], None]
        for i in range(len(bounds) - 1):
            a, b = bounds[i], bounds[i + 1]
            if b - a == 0:
                continue
            frags.append(
                Fragment(
                    start=a,
                    end=b,
                    length=b - a,
                    left_enzyme=names[i],
                    right_enzyme=names[i + 1],
                )
            )
    return frags


def gel_band_groups(fragments: Sequence[Fragment]) -> list[list[int]]:
    """Group fragment lengths into the bands a gel would show.

    Fragments within 2% of each other run as one band, because that is
    roughly what an agarose gel can resolve.  Returns the lengths in each
    band, largest band first, so a caller that has to point back at the
    fragments -- a table row lighting up its band -- can.
    """
    sizes = sorted((f.length for f in fragments), reverse=True)
    bands: list[list[int]] = []
    for size in sizes:
        if bands and abs(bands[-1][0] - size) <= max(1, 0.02 * bands[-1][0]):
            bands[-1].append(size)
        else:
            bands.append([size])
    return bands


def gel_bands(fragments: Sequence[Fragment]) -> list[tuple[int, int]]:
    """Collapse fragments into gel bands: (size, how many co-migrate).

    Fragments within 2% of each other are reported as one band, because that
    is roughly what an agarose gel can resolve -- a report claiming two
    distinguishable bands at 1000 and 1010 bp would mislead.
    """
    return [(round(sum(g) / len(g)), len(g))
            for g in gel_band_groups(fragments)]
