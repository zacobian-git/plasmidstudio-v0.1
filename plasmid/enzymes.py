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
]

ENZYMES: dict[str, Enzyme] = {e.name: e for e in _ENZYME_LIST}
if len(ENZYMES) != len(_ENZYME_LIST):
    raise RuntimeError("duplicate enzyme name in the table")


def get(name: str) -> Enzyme:
    """Look up an enzyme by name, case-insensitively."""
    try:
        return ENZYMES[name]
    except KeyError:
        for key, enz in ENZYMES.items():
            if key.lower() == name.lower():
                return enz
        raise KeyError(f"unknown enzyme {name!r}; {len(ENZYMES)} in the table") from None


def common_set() -> list[Enzyme]:
    """The enzymes most cloning work actually uses -- a sane map default."""
    names = [
        "EcoRI", "BamHI", "HindIII", "XhoI", "SalI", "XbaI", "NotI", "NcoI",
        "NdeI", "KpnI", "SacI", "PstI", "SphI", "SmaI", "EcoRV", "PvuII",
        "BglII", "NheI", "SpeI", "MluI", "AgeI", "ApaI", "AscI", "PacI",
    ]
    return [ENZYMES[n] for n in names if n in ENZYMES]


def unverified() -> list[str]:
    """Names still awaiting a REBASE check."""
    return sorted(name for name, e in ENZYMES.items() if not e.verified)
