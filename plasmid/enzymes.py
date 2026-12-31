"""Restriction enzymes.

Cut-site model
--------------
For an enzyme with recognition site ``site`` (length L), cut positions are
offsets from the first base of the site, in top-strand coordinates:

* ``cut_top``    -- the bond broken on the top strand
* ``cut_bottom`` -- the bond broken on the bottom strand

``overhang = cut_bottom - cut_top``:  positive is a 5' overhang, negative a
3' overhang, zero is blunt.  This single representation covers ordinary
palindromic cutters and Type IIS enzymes that cut outside their recognition
site, so downstream cloning code needs no special cases.

    EcoRI   G^AATTC    cut_top=1  cut_bottom=5   ->  4 nt 5' overhang
    KpnI    GGTAC^C    cut_top=5  cut_bottom=1   ->  4 nt 3' overhang
    SmaI    CCC^GGG    cut_top=3  cut_bottom=3   ->  blunt
    BsaI    GGTCTC(1/5) cut_top=7 cut_bottom=11  ->  4 nt 5' overhang, outside

PROVENANCE AND VALIDATION
-------------------------
The table below is a curated working set of enzymes in common laboratory use.
It is NOT a substitute for REBASE, which is the authoritative source for
recognition sequences, cut positions, isoschizomers and methylation
sensitivity.

Before this engine is used to plan real cloning, run
``tools/validate_enzymes.py`` to check every entry against a REBASE download.
An incorrect cut position here becomes a failed ligation at the bench, so the
table carries ``verified=False`` until that check has run, and the UI should
surface that state rather than hide it.

REBASE is free for academic use and asks for citation:
Roberts RJ, Vincze T, Posfai J, Macelis D. REBASE -- a database for DNA
restriction and modification.  http://rebase.neb.com
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field

from .seq import DnaSeq, IUPAC, reverse_complement

#: The REBASE release every ``verified=True`` entry below was checked
#: against, by ``tools/validate_enzymes.py``.  A bare "verified" flag with
#: no provenance is worth little: a cut position is only as current as the
#: reference it was compared with.  Re-run the validator against a newer
#: release before trusting this for work that matters, and update this
#: string when you do.
VALIDATED_AGAINST = "REBASE 612 (bionet.612, dated 30 Nov 2026)"


@dataclass(frozen=True)
class Enzyme:
    name: str
    site: str
    cut_top: int
    cut_bottom: int
    #: Enzymes recognising the same site.  Informational only.
    isoschizomers: tuple[str, ...] = ()
    #: True once checked against REBASE by tools/validate_enzymes.py.
    verified: bool = False
    #: Blocked by Dam/Dcm/CpG methylation; None means not recorded yet.
    blocked_by: tuple[str, ...] = ()
    supplier_note: str = ""
    #: Companies that sell it, in full. Empty means no supplier is on
    #: record -- which for most of REBASE means the enzyme exists in the
    #: literature and cannot be bought. That is worth saying out loud:
    #: of the 6,113 enzymes REBASE lists, 590 are available at all.
    suppliers: tuple[str, ...] = ()
    #: The organism it was isolated from.
    organism: str = ""
    #: (methylation system, verdict) pairs, empirically determined.
    #: Verdicts are REBASE's: cut, blocked, some blocked, impaired,
    #: some impaired, variable. A system that was never tested is not
    #: listed at all, because "not tested" and "not blocked" are
    #: different answers and only one of them is safe to act on.
    methylation: tuple[tuple[str, str], ...] = ()
    #: (supplier, recommended buffer) pairs. Each company names its own
    #: buffers, so the supplier has to travel with the name.
    buffers: tuple[tuple[str, str], ...] = ()
    #: Star activity has been SEEN for this enzyme, experimentally.
    #: False is not a claim that the enzyme is well behaved: most have
    #: never been tested, and REBASE's own note says most, if not all,
    #: enzymes can be persuaded to cut non-canonical sites under
    #: extreme enough conditions.
    star_activity: bool = False

    @property
    def methylation_tested(self) -> tuple[str, ...]:
        """Systems with a recorded verdict, blocking or not.

        "Dam was tested and it still cuts" is worth saying: it is the
        answer to the question someone is actually asking when they
        look, and it is not the same as silence.
        """
        return tuple(system for system, _ in self.methylation)

    @property
    def available(self) -> bool:
        """Can you actually order it?

        Not the same question as "is it in the table". A list of 652
        names in which 444 cannot be bought is a list that wastes the
        reader's time unless it says which is which.
        """
        return bool(self.suppliers)

    def __post_init__(self) -> None:
        bad = set(self.site.upper()) - set(IUPAC)
        if bad:
            raise ValueError(f"{self.name}: bad site characters {sorted(bad)}")

    @property
    def site_length(self) -> int:
        return len(self.site)

    @property
    def overhang(self) -> int:
        """Positive = 5' overhang, negative = 3' overhang, 0 = blunt."""
        return self.cut_bottom - self.cut_top

    @property
    def end_type(self) -> str:
        if self.overhang > 0:
            return "5' overhang"
        if self.overhang < 0:
            return "3' overhang"
        return "blunt"

    @property
    def is_palindromic(self) -> bool:
        return reverse_complement(self.site) == self.site

    @property
    def cuts_outside_site(self) -> bool:
        """Type IIS behaviour: both cuts fall beyond the recognition site."""
        return min(self.cut_top, self.cut_bottom) >= self.site_length

    @property
    def is_nicking(self) -> bool:
        """A nicking endonuclease: it cuts one strand, not both.

        Read from the name, because that is where REBASE puts it --
        Nb. nicks the bottom strand, Nt. the top -- and because this
        table's cut model has a position for each strand and no way to
        say "this one does not happen".  The curated table has none of
        them today; the test is here so that the day one arrives it is
        recognised rather than listed as an ordinary cutter.
        """
        return self.name.startswith(("Nb.", "Nt."))

    @property
    def is_degenerate(self) -> bool:
        return any(len(IUPAC[b]) > 1 for b in self.site.upper())

    def __str__(self) -> str:
        return self.name


def _e(name, site, top, bottom, **kw) -> Enzyme:
    return Enzyme(name=name, site=site, cut_top=top, cut_bottom=bottom, **kw)


# ---------------------------------------------------------------------------
# Curated working set.  Grouped the way a bench scientist thinks about them.
# ---------------------------------------------------------------------------

_ENZYME_LIST: list[Enzyme] = [
    # --- workhorse 6-cutters, 5' overhang -------------------------------
    _e("EcoRI", "GAATTC", 1, 5, verified=True),
    _e("BamHI", "GGATCC", 1, 5, verified=True),
    _e("HindIII", "AAGCTT", 1, 5, verified=True),
    _e("XhoI", "CTCGAG", 1, 5, verified=True),
    _e("SalI", "GTCGAC", 1, 5, verified=True),
    _e("XbaI", "TCTAGA", 1, 5, blocked_by=("Dam",), verified=True),
    _e("BglII", "AGATCT", 1, 5, verified=True),
    _e("NheI", "GCTAGC", 1, 5, verified=True),
    _e("SpeI", "ACTAGT", 1, 5, verified=True),
    _e("AvrII", "CCTAGG", 1, 5, verified=True),
    _e("MluI", "ACGCGT", 1, 5, verified=True),
    _e("AgeI", "ACCGGT", 1, 5, verified=True),
    _e("AflII", "CTTAAG", 1, 5, verified=True),
    _e("BsrGI", "TGTACA", 1, 5, verified=True),
    _e("MfeI", "CAATTG", 1, 5, verified=True),
    _e("EagI", "CGGCCG", 1, 5, verified=True),
    _e("BspEI", "TCCGGA", 1, 5, verified=True),
    _e("BclI", "TGATCA", 1, 5, blocked_by=("Dam",), verified=True),
    _e("PciI", "ACATGT", 1, 5, isoschizomers=("AflIII",), verified=True),
    _e("NcoI", "CCATGG", 1, 5, verified=True),
    _e("Acc65I", "GGTACC", 1, 5, isoschizomers=("KpnI",), verified=True),
    _e("BsiWI", "CGTACG", 1, 5, verified=True),
    _e("BstBI", "TTCGAA", 2, 4, verified=True),
    _e("ClaI", "ATCGAT", 2, 4, blocked_by=("Dam",), verified=True),
    _e("NdeI", "CATATG", 2, 4, verified=True),
    # --- 6-cutters, 3' overhang -----------------------------------------
    _e("KpnI", "GGTACC", 5, 1, isoschizomers=("Acc65I",), verified=True),
    _e("SacI", "GAGCTC", 5, 1, verified=True),
    _e("PstI", "CTGCAG", 5, 1, verified=True),
    _e("SphI", "GCATGC", 5, 1, verified=True),
    _e("ApaI", "GGGCCC", 5, 1, verified=True),
    _e("AatII", "GACGTC", 5, 1, verified=True),
    # --- blunt cutters ---------------------------------------------------
    _e("SmaI", "CCCGGG", 3, 3, isoschizomers=("XmaI", "TspMI"), verified=True),
    _e("XmaI", "CCCGGG", 1, 5, isoschizomers=("SmaI", "TspMI"), verified=True),
    _e("EcoRV", "GATATC", 3, 3, verified=True),
    _e("PvuII", "CAGCTG", 3, 3, verified=True),
    _e("ScaI", "AGTACT", 3, 3, verified=True),
    _e("StuI", "AGGCCT", 3, 3, verified=True),
    _e("HpaI", "GTTAAC", 3, 3, verified=True),
    _e("NruI", "TCGCGA", 3, 3, verified=True),
    _e("SnaBI", "TACGTA", 3, 3, verified=True),
    _e("SspI", "AATATT", 3, 3, verified=True),
    _e("DraI", "TTTAAA", 3, 3, verified=True),
    _e("HincII", "GTYRAC", 3, 3, verified=True),
    _e("PmlI", "CACGTG", 3, 3, verified=True),
    # --- rare / 8-cutters, for linearising big constructs ----------------
    _e("NotI", "GCGGCCGC", 2, 6, verified=True),
    _e("AscI", "GGCGCGCC", 2, 6, verified=True),
    _e("PacI", "TTAATTAA", 5, 3, verified=True),
    _e("FseI", "GGCCGGCC", 6, 2, verified=True),
    _e("SbfI", "CCTGCAGG", 6, 2, verified=True),
    _e("SwaI", "ATTTAAAT", 4, 4, verified=True),
    _e("PmeI", "GTTTAAAC", 4, 4, verified=True),
    _e("SrfI", "GCCCGGGC", 4, 4, verified=True),
    # --- Type IIS, for Golden Gate / MoClo --------------------------------
    _e("BsaI", "GGTCTC", 7, 11, supplier_note="BsaI-HFv2", verified=True),
    _e("BsmBI", "CGTCTC", 7, 11, isoschizomers=("Esp3I",), verified=True),
    _e("Esp3I", "CGTCTC", 7, 11, isoschizomers=("BsmBI",), verified=True),
    _e("BbsI", "GAAGAC", 8, 12, isoschizomers=("BpiI",), verified=True),
    _e("SapI", "GCTCTTC", 8, 11, isoschizomers=("BspQI",), verified=True),
    # --- frequent cutters, for diagnostic digests and fingerprinting ------
    _e("AluI", "AGCT", 2, 2, verified=True),
    _e("HaeIII", "GGCC", 2, 2, verified=True),
    _e("RsaI", "GTAC", 2, 2, verified=True),
    _e("MseI", "TTAA", 1, 3, verified=True),
    _e("MspI", "CCGG", 1, 3, isoschizomers=("HpaII",), verified=True),
    _e("HpaII", "CCGG", 1, 3, isoschizomers=("MspI",), blocked_by=("CpG",), verified=True),
    _e("TaqI", "TCGA", 1, 3, verified=True),
    _e("HinfI", "GANTC", 1, 4, verified=True),
    _e("Sau3AI", "GATC", 0, 4, isoschizomers=("MboI", "DpnII"), verified=True),
    _e("MboI", "GATC", 0, 4, isoschizomers=("Sau3AI",), blocked_by=("Dam",), verified=True),
    _e("DpnI", "GATC", 2, 2, supplier_note="requires Dam methylation; cuts only methylated DNA", verified=True),
    _e("NlaIII", "CATG", 4, 0, verified=True),
    _e("BfaI", "CTAG", 1, 3, verified=True),
    _e("HhaI", "GCGC", 3, 1, verified=True),

    # ---- names the generated table loses to a prototype --------------
    # REBASE names one enzyme per specificity as the prototype and files
    # the rest as isoschizomers, so a table built from prototypes alone
    # drops whichever name a bench happens to use. This list is here for
    # exactly the reason the curated set exists: it is the record of
    # which names people type. Each lost out to the enzyme named beside
    # it, and every one appears on NEB's compatible-ends chart, which is
    # how the gap was found.
    #
    # Cut positions parsed from REBASE 612 and checked by
    # tools/validate_enzymes.py, not typed from memory.
    _e("DpnII", "GATC", 0, 4, isoschizomers=("MboI", "Sau3AI"),
       verified=True),                                       # to MboI
    _e("AlwI", "GGATC", 9, 10, isoschizomers=("BinI",),
       verified=True),                                       # to BinI
    _e("AseI", "ATTAAT", 2, 4, isoschizomers=("VspI",),
       verified=True),                                       # to VspI
    _e("NsiI", "ATGCAT", 5, 1, verified=True),
    _e("KasI", "GGCGCC", 1, 5, verified=True),
    _e("NciI", "CCSGG", 2, 3, isoschizomers=("CauII",),
       verified=True),                                       # to CauII
    _e("BanI", "GGYRCC", 1, 5, isoschizomers=("HgiCI",),
       verified=True),                                       # to HgiCI
    _e("BanII", "GRGCYC", 5, 1, isoschizomers=("HgiJII",),
       verified=True),                                       # to HgiJII
    _e("Bsp1286I", "GDGCHC", 5, 1, isoschizomers=("SduI",),
       verified=True),                                       # to SduI
    _e("Bsp120I", "GGGCCC", 1, 5, verified=True),
    _e("Csp6I", "GTAC", 1, 3, verified=True),
    _e("EaeI", "YGGCCR", 1, 5, isoschizomers=("CfrI",),
       verified=True),                                       # to CfrI
    _e("FatI", "CATG", 0, 4, verified=True),
    _e("Sau96I", "GGNCC", 1, 4, isoschizomers=("AsuI",),
       verified=True),                                       # to AsuI
    _e("SfcI", "CTRYAG", 1, 5, isoschizomers=("SfeI",),
       verified=True),                                       # to SfeI
    # NEB's chart also lists TliI, Tsp509I and TaqI-v2, which are not
    # here. REBASE 612 records no supplier for the first two: they
    # cannot be bought, and the curated set is the practical one. Their
    # specificities are covered anyway, by XhoI and TspEI. TaqI-v2 is
    # NEB's recombinant TaqI and not a REBASE name at all: adding it
    # would mean inventing an entry rather than restoring one, and TaqI
    # itself is in the table and cuts the same site.
]

ENZYMES: dict[str, Enzyme] = {e.name: e for e in _ENZYME_LIST}
if len(ENZYMES) != len(_ENZYME_LIST):
    raise RuntimeError("duplicate enzyme name in the table")


def get(name: str) -> Enzyme:
    """Look up an enzyme by name, case-insensitively.

    Searches the expanded table too when one has been generated, so that
    naming an enzyme the built-in 71 does not carry works without every
    caller having to know which table it is in.  The built-in entry still
    wins a collision; see :func:`all_enzymes`.
    """
    table = all_enzymes()
    try:
        return table[name]
    except KeyError:
        lowered = name.lower()
        for key, enz in table.items():
            if key.lower() == lowered:
                return enz
        raise KeyError(
            f"unknown enzyme {name!r}; {len(table)} in the table"
        ) from None


def common_set() -> list[Enzyme]:
    """The enzymes most cloning work actually uses -- a sane map default.

    Deliberately still the built-in two dozen even when the expanded table
    is present: scanning all 652 costs 80 ms on a 5.5 kb plasmid against
    0.7 ms for these, and it is the default for every map redraw.  The big
    table is for when you ask a question that needs it.
    """
    names = [
        "EcoRI", "BamHI", "HindIII", "XhoI", "SalI", "XbaI", "NotI", "NcoI",
        "NdeI", "KpnI", "SacI", "PstI", "SphI", "SmaI", "EcoRV", "PvuII",
        "BglII", "NheI", "SpeI", "MluI", "AgeI", "ApaI", "AscI", "PacI",
    ]
    return [ENZYMES[n] for n in names if n in ENZYMES]


def unverified() -> list[str]:
    """Names still awaiting a REBASE check."""
    return sorted(name for name, e in ENZYMES.items() if not e.verified)


# ---------------------------------------------------------------------------
# The optional expanded table
# ---------------------------------------------------------------------------
# tools/build_enzyme_table.py writes plasmid/enzymes_rebase.py from the
# REBASE downloads in data/rebase.  That file used to be left out of version
# control; it is checked in now, so the expanded table works without anyone
# downloading anything, and the downloads themselves are build-time only.
# Everything below still degrades to the curated built-ins when it is absent.
#
# The import is *inside* a try rather than guarded by a path check so that a
# half-written or syntactically broken generated file cannot stop the engine
# from loading.  A broken table should cost you the extra enzymes, not the
# program.  The cost of that is silence: an import error here leaves a
# working program with a smaller table and says nothing, so when the count
# looks low this is the first place to look.
try:  # pragma: no cover - exercised by tests/test_enzyme_table.py
    from .enzymes_rebase import REBASE_ENZYMES as _REBASE
    from .enzymes_rebase import SOURCE as _REBASE_SOURCE
except Exception:  # noqa: BLE001 - any failure means "not available"
    _REBASE: dict[str, Enzyme] = {}
    _REBASE_SOURCE = ""


def expanded_available() -> bool:
    """Whether a generated REBASE table was found."""
    return bool(_REBASE)


def expanded_source() -> str:
    """Which REBASE release the generated table came from, if any."""
    return _REBASE_SOURCE


#: What a curated entry is authoritative about: what the enzyme IS, as
#: against what is known about it.  These are never taken from the
#: generated table -- they were typed by a person and then checked
#: against REBASE -- and a cut_top of 0 is a real value, so "is it
#: empty" is not a usable test for them.
IDENTITY_FIELDS = frozenset({"name", "site", "cut_top", "cut_bottom",
                             "verified"})

#: Fields where the two sources are pooled rather than one preferred.
#: Only blocked_by, and for one reason: understating what blocks an
#: enzyme is the dangerous direction of error, and neither source is
#: complete.  REBASE records CpG blocking for ClaI and EcoBI for MboI
#: that the hand-curated entries miss; the hand-curated entry for BclI
#: records Dam, which REBASE has never tested.  Preferring either one
#: wholesale drops a real hazard that the other knows about.
UNION_FIELDS = frozenset({"blocked_by"})


#: The Type IIS enzymes that Golden Gate is actually run with.
#:
#: Not every Type IIS enzyme: there are 107 in this table and nobody
#: assembles with most of them.  What puts an enzyme on this list is
#: that kits and published standards use it -- BsaI for MoClo and
#: Golden Braid, BsmBI (and its isoschizomer Esp3I) for the level
#: above, BbsI for domesticating parts, SapI and AarI for three- and
#: four-base overhangs.  It is a judgement, so it is written down in
#: one place rather than inferred somewhere in the interface.
GOLDEN_GATE = (
    "AarI",
    "BbsI",
    "BsaI",
    "BsmAI",
    "BsmBI",
    "BspMI",
    "BtgZI",
    "Esp3I",
    "SapI",
)


def golden_gate_set() -> list[Enzyme]:
    """Those of GOLDEN_GATE that this table actually holds."""
    table = all_enzymes()
    return [table[name] for name in GOLDEN_GATE if name in table]


def nonredundant(commercial_only: bool = True) -> list[Enzyme]:
    """One enzyme per distinct behaviour: same site, same two cuts.

    Isoschizomers are the same reagent under different labels -- BsmBI
    and Esp3I cut identically -- and a list that shows all of them
    spends its length saying one thing several times.  Where several
    match, the one with the most suppliers wins, because a name you
    can order from four companies is more use than one you cannot
    order at all; ties go alphabetically, so the answer does not
    change between runs.
    """
    table = all_enzymes().values()
    pool = [e for e in table if e.available] if commercial_only else list(table)
    best: dict[tuple[str, int, int], Enzyme] = {}
    for enzyme in sorted(pool, key=lambda e: (-len(e.suppliers), e.name)):
        best.setdefault((enzyme.site, enzyme.cut_top, enzyme.cut_bottom),
                        enzyme)
    return sorted(best.values(), key=lambda e: e.name.lower())


def all_enzymes() -> dict[str, Enzyme]:
    """Every enzyme available: the generated table if present, else the 71.

    A collision is resolved field by field, not record by record.  The
    built-in entry wins on everything it actually states -- it is
    hand-curated, carries methylation sensitivity that REBASE's flat
    files do not, and the validator has shown the two agree on site and
    cut position.  But "the built-in wins" taken wholesale threw away
    the fields the built-in has nothing to say about: with the
    reference data loaded, EcoRI, BamHI and NotI came out marked as not
    commercially available, which is both false and worse than silence,
    because they are among the most widely sold enzymes there are.

    The rule is derived from the dataclass rather than written out, so
    a field added later cannot be left out by forgetting to mention it
    here.  That has now happened twice, the same way both times: the
    curated entry, which has nothing to say about availability or about
    reaction conditions, silently erased the generated entry's answer.
    First it marked EcoRI and BamHI as not commercially available; then
    it emptied the buffer and methylation columns for all 71.
    """
    if not _REBASE:
        return dict(ENZYMES)
    merged = dict(_REBASE)
    annotations = [f.name for f in dataclasses.fields(Enzyme)
                   if f.name not in IDENTITY_FIELDS]
    for name, curated in ENZYMES.items():
        generated = _REBASE.get(name)
        if generated is None:
            merged[name] = curated
            continue
        filled = {}
        for field in annotations:
            mine, theirs = getattr(curated, field), getattr(generated, field)
            if field in UNION_FIELDS:
                filled[field] = tuple(sorted(set(mine) | set(theirs)))
            else:
                filled[field] = mine or theirs
        merged[name] = dataclasses.replace(curated, **filled)
    return merged
