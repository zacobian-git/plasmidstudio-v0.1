"""Host methylation, and what it does to a restriction map.

Why a map needs this
--------------------
Nearly every plasmid prep comes out of a ``dam+ dcm+`` strain of *E. coli*
(DH5-alpha, TOP10, XL1-Blue, JM109 and the rest all are).  Those strains
methylate their own DNA, and a methylated base inside a recognition site
stops the enzyme binding.  So a map that prints

    XbaI (1,204) -- unique cutter

next to a site the enzyme will not touch is not a cosmetic problem: somebody
sets up that digest, runs a gel, and sees an uncut plasmid.

The catch is that blocking is *contextual*.  XbaI's site ``TCTAGA`` is only
methylated when it happens to overlap a Dam site, which needs ``GA`` in front
of it or ``TC`` behind it:

    GA TCTAGA      -> the GATC straddles the start, blocked
       TCTAGA TC   -> the GATC straddles the end, blocked
    TT TCTAGA AA   -> no GATC anywhere near, cuts fine

An enzyme-level "XbaI is Dam sensitive" flag is therefore the wrong shape to
warn from.  It is true of the enzyme and false of most of its sites, so a
warner built on it cries wolf.  This module asks the only question that
actually decides the matter: *in this molecule, at this position, does a
methylated base fall inside the recognition site?*

How the overlap is worked out
-----------------------------
Each methylase gets its recognition sequence and the offsets, within that
sequence, of the bases whose methylation matters.  Both strands are
accounted for, because these systems methylate both:

    Dam   GATC     marks (1, 2)   N6-methyladenine
                   index 1 is the top-strand A; index 2 is the T whose
                   partner on the bottom strand is the other A.
    Dcm   CCWGG    marks (1, 3)   C5-methylcytosine
    CpG   CG       marks (0, 1)   C5-methylcytosine
    EcoKI AACNNNNNNGTGC   marks (1, 10)
    EcoBI TGANNNNNNNNTGCT marks (2, 11)

For a pattern of length ``L``, an occurrence found on the bottom strand has
its marks mirrored to ``L - 1 - k``, which is what :func:`_marked_bases` does.
A palindrome is unaffected by the mirroring, as it must be.

A site is reported as affected when any marked base lands inside the
*recognition* sequence.  Not the cut position: Type IIS enzymes cut well
outside their site, and it is binding that methylation interferes with.

What the verdict means
----------------------
Whether a methylated site is merely slower or completely dead is an
empirical question, so the consequence comes from the enzyme's own record
rather than from this module guessing.  REBASE's wording is kept:

    blocked, some blocked        -> will not cut
    impaired, some impaired     -> cuts poorly
    variable                     -> reported as unsure, not as safe
    cut                          -> methylation makes no difference

"some blocked" is REBASE saying "only in certain contexts", which is the
same thing the overlap test decides.  An enzyme with no record at all for a
system is left alone: "never tested" and "not blocked" are different
answers, and only one of them is safe to act on.

DpnI runs the other way: it needs Dam methylation and cuts nothing without
it, so on a PCR product or a prep from a ``dam-`` strain every DpnI site on
the map is dead.  That is the single most common version of this mistake,
and it gets its own verdict.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

from .seq import DnaSeq


# ---------------------------------------------------------------------------
# The methylase systems
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Methylase:
    """A methyltransferase: what it recognises and what it marks.

    ``marks`` are offsets into ``site`` whose methylation blocks a
    restriction enzyme, counting both strands -- see the module docstring
    for how the bottom-strand offsets are arrived at.
    """

    name: str
    site: str
    marks: tuple[int, ...]
    base: str
    note: str = ""

    @property
    def length(self) -> int:
        return len(self.site)


DAM = Methylase(
    "Dam", "GATC", (1, 2), "N6-methyladenine",
    note="Dam methylates the adenine in GATC. Present in almost every "
         "common cloning strain; absent in JM110, SCS110 and INV110.",
)
DCM = Methylase(
    "Dcm", "CCWGG", (1, 3), "C5-methylcytosine",
    note="Dcm methylates the inner cytosine of CCAGG and CCTGG. Absent in "
         "JM110, SCS110 and INV110.",
)
CPG = Methylase(
    "CpG", "CG", (0, 1), "C5-methylcytosine",
    note="CpG methylation comes from mammalian cells or from treating DNA "
         "with M.SssI. E. coli does not do it.",
)
ECOKI = Methylase(
    "EcoKI", "AACNNNNNNGTGC", (1, 10), "N6-methyladenine",
    note="The EcoKI methylase of K-12 strains. Most laboratory strains are "
         "restriction-minus but methylase-plus (rK- mK+), so the "
         "methylation is there even where the restriction is not.",
)
ECOBI = Methylase(
    "EcoBI", "TGANNNNNNNNTGCT", (2, 11), "N6-methyladenine",
    note="The EcoBI methylase of B strains, including the BL21 family.",
)

SYSTEMS: dict[str, Methylase] = {
    m.name: m for m in (DAM, DCM, CPG, ECOKI, ECOBI)
}


# ---------------------------------------------------------------------------
# Where the DNA came from
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class DnaSource:
    """A provenance for the DNA, and the methylation it implies.

    This is a property of the *tube*, not of the sequence, so it cannot be
    worked out from the bases and has to be chosen.  The default is the one
    that is nearly always right for a plasmid prep.
    """

    key: str
    label: str
    systems: tuple[str, ...]
    note: str

    def methylases(self) -> list[Methylase]:
        return [SYSTEMS[name] for name in self.systems]


SOURCES: tuple[DnaSource, ...] = (
    DnaSource(
        "dam+dcm+", "E. coli, dam+ dcm+ (standard strains)",
        ("Dam", "Dcm", "EcoKI"),
        "DH5-alpha, TOP10, XL1-Blue, JM109, Stbl3 and most other cloning "
        "strains. Assume this unless you know otherwise.",
    ),
    DnaSource(
        "dam-dcm-", "E. coli, dam- dcm- (JM110, SCS110, INV110)",
        ("EcoKI",),
        "Grown specifically to avoid Dam and Dcm methylation. These strains "
        "are still mK+, so EcoKI methylation remains.",
    ),
    DnaSource(
        "bl21", "E. coli B strain (BL21 and relatives)",
        ("Dam", "Dcm", "EcoBI"),
        "B strains carry EcoBI rather than EcoKI. Expression preps often "
        "come from here.",
    ),
    DnaSource(
        "unmethylated", "Unmethylated (PCR product, gBlock, in vitro)",
        (),
        "Nothing has methylated this DNA. Note that DpnI, which is used to "
        "destroy the template after site-directed mutagenesis, needs Dam "
        "methylation and so will not cut it.",
    ),
    DnaSource(
        "mammalian", "Mammalian genomic or CpG-methylated",
        ("CpG",),
        "DNA from mammalian cells, or anything treated with M.SssI. Many "
        "enzymes with a CG in their site are blocked.",
    ),
)

SOURCES_BY_KEY: dict[str, DnaSource] = {s.key: s for s in SOURCES}

#: What to assume when nobody has said.  A plasmid prep from a standard
#: strain is overwhelmingly the common case, and assuming "unmethylated"
#: would quietly reintroduce exactly the error this module exists to stop.
DEFAULT_SOURCE = "dam+dcm+"


def source(key: str | DnaSource | None) -> DnaSource:
    """Resolve a source key, falling back to the default for anything odd."""
    if isinstance(key, DnaSource):
        return key
    return SOURCES_BY_KEY.get(key or DEFAULT_SOURCE, SOURCES_BY_KEY[DEFAULT_SOURCE])


# ---------------------------------------------------------------------------
# Enzymes that need methylation rather than being stopped by it
# ---------------------------------------------------------------------------

#: Enzyme -> the system whose methylation it *requires*.  Short and
#: hand-kept because REBASE records these as a note rather than as a
#: verdict, and there are only a handful.  DpnI is the one that matters:
#: it is in every site-directed mutagenesis protocol.
REQUIRES_METHYLATION: dict[str, str] = {
    "DpnI": "Dam",
    "MalI": "Dam",
}

#: How REBASE's verdicts translate into what happens at the bench.
_CONSEQUENCE: dict[str, str] = {
    "blocked": "blocked",
    "some blocked": "blocked",
    "impaired": "impaired",
    "some impaired": "impaired",
    "variable": "unsure",
    "cut": "cuts",
}

#: Order of seriousness, for picking one verdict out of several systems.
_RANK: dict[str, int] = {"cuts": 0, "unsure": 1, "impaired": 2,
                         "blocked": 3, "needs-methylation": 4}


def sensitivity(enzyme, system: str) -> str | None:
    """What methylation by ``system`` does to ``enzyme``.

    Returns one of ``blocked``, ``impaired``, ``unsure``, ``cuts``, or
    ``None`` when the combination has never been tested -- which is not the
    same as "fine", and is reported as silence rather than as reassurance.
    """
    for recorded, verdict in enzyme.methylation:
        if recorded == system:
            return _CONSEQUENCE.get(verdict, "unsure")
    # The curated table's blocked_by is a union of sources and is believed
    # even where no per-system verdict was recorded.
    if system in getattr(enzyme, "blocked_by", ()):
        return "blocked"
    return None


# ---------------------------------------------------------------------------
# Finding the methylated bases
# ---------------------------------------------------------------------------


def _marked_bases(mol: DnaSeq, met: Methylase,
                  cache: dict | None = None) -> dict[int, int]:
    """Map every methylated base position to where its methylase site starts.

    Positions are top-strand, 0-based, taken modulo the length so that a
    methylase site spanning the origin of a circular molecule is found like
    any other.

    Scanning the molecule once per methylase is cheap; doing it once per
    *site* is not, and a map of all 652 enzymes has ten thousand sites.
    Callers working through a list share one ``cache`` dict.
    """
    if cache is not None and met.name in cache:
        return cache[met.name]
    n = len(mol)
    out: dict[int, int] = {}
    last = met.length - 1
    for start, strand in mol.search(met.site, both_strands=True):
        offsets = met.marks if strand == 1 else tuple(last - k for k in met.marks)
        for k in offsets:
            out.setdefault((start + k) % n, start)
    if cache is not None:
        cache[met.name] = out
    return out


def _spans(start: int, length: int, n: int) -> list[int]:
    """The positions a site covers, wrapping at the origin."""
    return [(start + i) % n for i in range(length)]


# ---------------------------------------------------------------------------
# The verdict for one site
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class SiteVerdict:
    """What methylation does to one occurrence of one recognition site."""

    status: str                 # cuts | impaired | blocked | unsure | needs-methylation
    system: str = ""            # the methylase responsible, if any
    reason: str = ""            # a sentence for a person to read
    context: str = ""           # the sequence around the site, overlap marked
    #: Where the overlapping methylase site starts, 0-based, or -1.
    methylase_at: int = -1

    @property
    def cuts(self) -> bool:
        """Will this site be cut?  ``unsure`` counts as no."""
        return self.status in ("cuts", "impaired")

    @property
    def certain(self) -> bool:
        return self.status in ("cuts", "blocked", "needs-methylation")


_CUTS = SiteVerdict("cuts")


def _context_text(mol: DnaSeq, start: int, length: int,
                  met_at: int, met_len: int, pad: int = 4) -> str:
    """The site in its neighbourhood, with the methylase site bracketed.

    Reads like ``ga[GATC]tctaga`` -- lower case for context, upper case and
    brackets for the methylase site, so the overlap is visible rather than
    merely asserted.
    """
    n = len(mol)
    lo = min(start, met_at) if met_at >= 0 else start
    hi = max(start + length, met_at + met_len) if met_at >= 0 else start + length
    lo -= pad
    hi += pad
    if not mol.circular:
        lo = max(0, lo)
        hi = min(n, hi)
    out: list[str] = []
    for i in range(lo, hi):
        base = mol.bases[i % n]
        inside = met_at >= 0 and 0 <= (i - met_at) % n < met_len
        if inside and (i == met_at or (i - met_at) % n == 0):
            out.append("[")
        out.append(base.upper() if inside else base.lower())
        if inside and (i - met_at) % n == met_len - 1:
            out.append("]")
    return "".join(out)


def verdict_for(mol: DnaSeq, site, src: DnaSource | str | None = None,
                cache: dict | None = None) -> SiteVerdict:
    """Decide whether ``site`` will actually be cut in DNA from ``src``.

    ``site`` is a :class:`plasmid.digest.Site`.  ``cache`` is an optional
    dict shared across a run of sites; see :func:`_marked_bases`.
    """
    src = source(src)
    enz = site.enzyme
    n = len(mol)

    # -- enzymes that need methylation --------------------------------
    needed = REQUIRES_METHYLATION.get(enz.name)
    if needed:
        if needed not in src.systems:
            return SiteVerdict(
                "needs-methylation", needed,
                f"{enz.name} cuts only methylated DNA and this DNA has no "
                f"{needed} methylation, so it will not cut here.",
            )
        marked = _marked_bases(mol, SYSTEMS[needed], cache)
        covered = _spans(site.start, enz.site_length, n)
        if not any(p in marked for p in covered):
            return SiteVerdict(
                "needs-methylation", needed,
                f"{enz.name} needs a methylated {needed} site and this one "
                f"is not methylated, so it will not cut here.",
            )
        return SiteVerdict(
            "cuts", needed,
            f"{enz.name} needs {needed} methylation and this site has it.",
        )

    # -- enzymes stopped by methylation --------------------------------
    worst = _CUTS
    for met in src.methylases():
        effect = sensitivity(enz, met.name)
        if effect in (None, "cuts"):
            continue
        marked = _marked_bases(mol, met, cache)
        hit = next((p for p in _spans(site.start, enz.site_length, n)
                    if p in marked), None)
        if hit is None:
            continue
        met_at = marked[hit]
        if effect == "blocked":
            reason = (f"{met.name} methylation overlaps this site, and "
                      f"{enz.name} is blocked by it: it will not cut here.")
        elif effect == "impaired":
            reason = (f"{met.name} methylation overlaps this site, which "
                      f"slows {enz.name} down: expect a partial digest.")
        else:
            reason = (f"{met.name} methylation overlaps this site. "
                      f"{enz.name}'s response to it is recorded as variable, "
                      f"so whether it cuts here is not known.")
        cand = SiteVerdict(
            effect, met.name, reason,
            _context_text(mol, site.start, enz.site_length, met_at, met.length),
            met_at,
        )
        if _RANK[cand.status] > _RANK[worst.status]:
            worst = cand
    return worst


# ---------------------------------------------------------------------------
# Whole-molecule surveys
# ---------------------------------------------------------------------------


def survey(mol: DnaSeq, sites: Sequence, src: DnaSource | str | None = None
           ) -> list[SiteVerdict]:
    """A verdict for every site, in the order given."""
    src = source(src)
    cache: dict = {}
    return [verdict_for(mol, s, src, cache) for s in sites]


def cutting_sites(mol: DnaSeq, sites: Sequence,
                  src: DnaSource | str | None = None) -> list:
    """Only the sites that will really be cut.

    What a digest actually produces, and what "unique cutter" ought to be
    counted from.
    """
    return [s for s, v in zip(sites, survey(mol, sites, src)) if v.cuts]


def blocked_sites(mol: DnaSeq, sites: Sequence,
                  src: DnaSource | str | None = None) -> list[tuple]:
    """``(site, verdict)`` for every site that will not cut cleanly."""
    return [(s, v) for s, v in zip(sites, survey(mol, sites, src))
            if not v.cuts or v.status == "impaired"]


def effective_unique_cutters(mol: DnaSeq, sites: Sequence,
                             src: DnaSource | str | None = None) -> list:
    """Enzymes that cut exactly once *after* methylation is accounted for.

    An enzyme with two sites of which one is methylated is a unique cutter
    in practice, and an enzyme whose only site is methylated is not a cutter
    at all.  Counting the sequence matches instead of the real cuts gets
    both of those wrong.
    """
    live = cutting_sites(mol, sites, src)
    counts: dict[str, int] = {}
    for s in live:
        counts[s.name] = counts.get(s.name, 0) + 1
    return [s for s in live if counts[s.name] == 1]


def summary(mol: DnaSeq, sites: Sequence, src: DnaSource | str | None = None
            ) -> dict:
    """A short report on what methylation changes about this map.

    Built for a person to read at a glance: which enzymes lost sites, which
    gained an apparent uniqueness they do not really have, and which are
    dead altogether.
    """
    src = source(src)
    verdicts = survey(mol, sites, src)

    raw_counts: dict[str, int] = {}
    live_counts: dict[str, int] = {}
    for s, v in zip(sites, verdicts):
        raw_counts[s.name] = raw_counts.get(s.name, 0) + 1
        if v.cuts:
            live_counts[s.name] = live_counts.get(s.name, 0) + 1

    affected = [
        {
            "enzyme": s.name,
            "position": s.label_position(mol) + 1,
            "status": v.status,
            "system": v.system,
            "reason": v.reason,
            "context": v.context,
        }
        for s, v in zip(sites, verdicts) if v.status != "cuts"
    ]

    dead = sorted(name for name, total in raw_counts.items()
                  if live_counts.get(name, 0) == 0)
    newly_unique = sorted(name for name, total in raw_counts.items()
                          if total > 1 and live_counts.get(name, 0) == 1)

    notes: list[str] = []
    if dead:
        notes.append(
            f"{_join(dead)} {'has' if len(dead) == 1 else 'have'} no usable "
            f"site in this DNA, though the sequence matches."
        )
    if newly_unique:
        notes.append(
            f"{_join(newly_unique)} {'cuts' if len(newly_unique) == 1 else 'cut'} "
            f"only once here because methylation blocks the other sites -- "
            f"workable, but it depends on the strain the DNA came from."
        )
    return {
        "source": src.key,
        "source_label": src.label,
        "source_note": src.note,
        "systems": list(src.systems),
        "site_count": len(sites),
        "cutting": sum(1 for v in verdicts if v.cuts),
        "blocked": sum(1 for v in verdicts if v.status == "blocked"),
        "impaired": sum(1 for v in verdicts if v.status == "impaired"),
        "unsure": sum(1 for v in verdicts if v.status == "unsure"),
        "needs_methylation": sum(1 for v in verdicts
                                 if v.status == "needs-methylation"),
        "affected": affected,
        "dead_enzymes": dead,
        "newly_unique": newly_unique,
        "notes": notes,
    }


def _join(names: Sequence[str]) -> str:
    names = list(names)
    if len(names) == 1:
        return names[0]
    if len(names) == 2:
        return f"{names[0]} and {names[1]}"
    return ", ".join(names[:-1]) + f" and {names[-1]}"
