"""Primer design, melting temperature and in-silico PCR.

Melting temperature
-------------------
Tm comes from the nearest-neighbour model with the unified parameter set of
SantaLucia (1998), PNAS 95:1460, which is what every current primer tool
uses.  The %GC "rule of thumb" formulas (``4*GC + 2*AT``) are not used:
they disagree with the nearest-neighbour value by several degrees on
ordinary primers, which is enough to pick the wrong annealing temperature.

    Tm = dH / (dS + R ln(C/x)) - 273.15

with dH in cal/mol, dS in cal/(mol K), R = 1.987, C the total strand
concentration and x = 4 for a non-self-complementary duplex (1 if the
oligo is self-complementary, where both strands are the same species).

Salt matters: the correction below is SantaLucia's,
``dS += 0.368 (N-1) ln[Na+]``.  Reporting a Tm without stating the salt and
primer concentration it assumes is close to meaningless, so
:class:`Conditions` carries them and :func:`tm` requires them.

Primer binding in PCR
---------------------
A primer anneals through its 3' end.  Its 5' end may disagree completely --
that is exactly how restriction sites, overhangs and tags are added during
cloning.  So :func:`find_binding_sites` requires an exact match over the
last ``anchor`` bases and allows mismatches further 5', rather than
demanding a perfect match over the whole oligo, which would fail to find
the very primers people design.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Iterable, Sequence

from .features import Feature, Record
from .seq import DnaSeq, reverse_complement

R_GAS = 1.987  # cal/(mol K)

# SantaLucia (1998) unified nearest-neighbour parameters.
# key: the two-base step on the top strand.  dH kcal/mol, dS cal/(mol K).
NN_PARAMS: dict[str, tuple[float, float]] = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}

# Helix initiation, by the identity of the terminal base pair.
INIT_GC = (0.1, -2.8)
INIT_AT = (2.3, 4.1)


@dataclass(frozen=True)
class Conditions:
    """Reaction conditions a Tm depends on.

    Defaults are an ordinary Taq PCR: 500 nM primer, 50 mM monovalent salt,
    1.5 mM Mg2+ and 0.2 mM dNTPs.  State them whenever you quote a Tm.

    Magnesium is not a detail.  Divalent cations stabilise a duplex far more
    than monovalent ones, and leaving them out puts Tm several degrees low --
    enough to choose an annealing temperature that does not work.  dNTPs
    chelate Mg2+, so the free concentration is what counts, which is why both
    appear here.
    """

    primer_molar: float = 0.5e-6
    sodium_molar: float = 0.05
    magnesium_molar: float = 0.0015
    dntp_molar: float = 0.0002

    @property
    def monovalent_equivalent(self) -> float:
        """Divalent-corrected salt, in molar.

        Uses the established equivalence
        ``[Na+]eq = [Na+] + 120 * sqrt([Mg2+] - [dNTP])`` with
        concentrations in mM (von Ahsen et al. 2001; Owczarzy et al. 2008),
        which lets one monovalent correction stand for both ion species.
        """
        free_mg = max(self.magnesium_molar - self.dntp_molar, 0.0)
        extra_mm = 120.0 * math.sqrt(free_mg * 1000.0) if free_mg > 0 else 0.0
        return self.sodium_molar + extra_mm / 1000.0

    def __str__(self) -> str:
        return (f"{self.primer_molar * 1e9:.0f} nM primer, "
                f"{self.sodium_molar * 1e3:.0f} mM Na+, "
                f"{self.magnesium_molar * 1e3:.1f} mM Mg2+, "
                f"{self.dntp_molar * 1e3:.1f} mM dNTP "
                f"(= {self.monovalent_equivalent * 1e3:.0f} mM monovalent)")


DEFAULT_CONDITIONS = Conditions()


def gc_fraction(seq: str) -> float:
    s = seq.upper()
    counted = sum(s.count(b) for b in "ACGT")
    if counted == 0:
        return 0.0
    return (s.count("G") + s.count("C")) / counted


def is_self_complementary(seq: str) -> bool:
    return seq.upper() == reverse_complement(seq.upper())


def tm(seq: str, conditions: Conditions = DEFAULT_CONDITIONS) -> float:
    """Nearest-neighbour melting temperature in degrees Celsius.

    Returns ``float('nan')`` for a sequence shorter than two bases or
    containing anything but A/C/G/T -- an ambiguous base has no defined
    stacking energy, and inventing one would quietly corrupt the answer.
    """
    s = seq.upper()
    if len(s) < 2 or any(b not in "ACGT" for b in s):
        return float("nan")

    dh = 0.0  # kcal/mol
    ds = 0.0  # cal/(mol K)

    for i in range(len(s) - 1):
        step = s[i:i + 2]
        params = NN_PARAMS.get(step)
        if params is None:
            return float("nan")
        dh += params[0]
        ds += params[1]

    for terminal in (s[0], s[-1]):
        init = INIT_GC if terminal in "GC" else INIT_AT
        dh += init[0]
        ds += init[1]

    # Salt correction (SantaLucia 1998), applied to the divalent-corrected
    # equivalent so Mg2+ is accounted for rather than ignored.
    salt = conditions.monovalent_equivalent
    if salt > 0:
        ds += 0.368 * (len(s) - 1) * math.log(salt)

    divisor = 4.0
    if is_self_complementary(s):
        divisor = 1.0

    concentration = conditions.primer_molar / divisor
    if concentration <= 0:
        return float("nan")

    denominator = ds + R_GAS * math.log(concentration)
    if denominator == 0:
        return float("nan")
    return (dh * 1000.0) / denominator - 273.15


# ---------------------------------------------------------------------------
# Secondary structure
# ---------------------------------------------------------------------------


def mismatch_penalty(length: int, mismatched: int) -> float:
    """How much a mismatch bubble costs the melting temperature, in C.

    ``100 * mismatched / length``: the %mismatch term from the Stratagene
    QuikChange formula, which is where this rule of thumb comes from.  It
    is a rule of thumb -- the real cost depends on which bases mispair and
    what surrounds them -- but a mutagenic primer whose Tm is quoted as if
    its bubble were not there is wrong by several degrees in the direction
    that makes a reaction fail, and a rough correction in the right
    direction beats a precise answer to the wrong question.

    Applied on top of the nearest-neighbour Tm rather than replacing it,
    so the number stays comparable with every other Tm in the program.
    """
    if length <= 0 or mismatched <= 0:
        return 0.0
    return 100.0 * min(mismatched, length) / length


def _complement_run(a: str, b: str) -> int:
    """Longest run of complementary bases between two sequences, aligned."""
    best = run = 0
    pairs = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}
    for x, y in zip(a, b):
        if (x, y) in pairs:
            run += 1
            best = max(best, run)
        else:
            run = 0
    return best


def self_dimer_score(seq: str) -> int:
    """Longest complementary run between the primer and a second copy of itself.

    The partner is the *same* sequence, laid antiparallel -- which is why it
    is compared against ``seq`` reversed, not against its reverse
    complement.  Comparing a primer with its reverse complement measures how
    well it binds its intended target, which is perfect by construction and
    says nothing about dimerisation: by that measure poly-A would score a
    maximum, when in truth two poly-A strands cannot pair at all.
    """
    s = seq.upper()
    partner = s[::-1]
    best = 0
    for offset in range(-len(s) + 1, len(s)):
        if offset >= 0:
            a, b = s[offset:], partner[: len(s) - offset]
        else:
            a, b = s[: len(s) + offset], partner[-offset:]
        best = max(best, _complement_run(a, b))
    return best


def hairpin_score(seq: str, min_loop: int = 3) -> int:
    """Longest stem a primer can form by folding back on itself."""
    s = seq.upper()
    best = 0
    for i in range(len(s)):
        for j in range(i + min_loop + 1, len(s) + 1):
            stem = _complement_run(s[:i][::-1], s[j:])
            best = max(best, stem)
    return best


def three_prime_gc_clamp(seq: str, window: int = 5) -> int:
    """Number of G or C in the last ``window`` bases.

    One or two is wanted: it stabilises the 3' end where extension starts.
    Four or five promotes mispriming, so this is reported, not maximised.
    """
    tail = seq.upper()[-window:]
    return sum(1 for b in tail if b in "GC")


# ---------------------------------------------------------------------------
# Primers
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Primer:
    """An oligonucleotide, with the properties that decide whether it works."""

    seq: str
    name: str = ""
    strand: int = 1              # which strand it primes on the template
    start: int = -1              # 0-based binding start in template coords
    tail: str = ""               # 5' addition that does not match the template

    @property
    def full(self) -> str:
        """The oligo as ordered: 5' tail plus annealing region."""
        return self.tail + self.seq

    @property
    def length(self) -> int:
        return len(self.full)

    def three_prime(self, n: int) -> int:
        """Where this primer's 3' end sits, in top-strand coordinates.

        The same convention as ``Binding.three_prime``, so a designed
        primer can be matched against the sites a scan finds.  It lives
        here because two callers needed it and a second copy of this
        arithmetic is a second chance to get the strand backwards -- which
        would report every primer's own site as an off-target, and teach
        everyone to ignore the warnings.

        The tail is excluded: it does not pair, so it is not part of the
        footprint a scan reports.
        """
        if self.start < 0:
            raise ValueError("this primer has no recorded binding position")
        return ((self.start + len(self.seq)) % n if self.strand == 1
                else self.start % n)

    def tm(self, conditions: Conditions = DEFAULT_CONDITIONS) -> float:
        """Tm of the annealing region only.

        The 5' tail does not pair with the template in the first cycles, so
        including it overstates the annealing temperature -- the usual
        reason a cloning PCR designed on paper fails on the block.
        """
        return tm(self.seq, conditions)

    @property
    def gc(self) -> float:
        return gc_fraction(self.seq)

    @property
    def gc_clamp(self) -> int:
        return three_prime_gc_clamp(self.seq)

    @property
    def self_dimer(self) -> int:
        return self_dimer_score(self.full)

    @property
    def hairpin(self) -> int:
        return hairpin_score(self.full)

    def warnings(self, conditions: Conditions = DEFAULT_CONDITIONS) -> list[str]:
        """Human-readable problems, in the order they matter."""
        out: list[str] = []
        value = self.tm(conditions)
        if math.isnan(value):
            out.append("Tm undefined (ambiguous base in the annealing region)")
        elif value < 50:
            out.append(f"Tm {value:.1f} C is low; expect weak priming")
        elif value > 72:
            out.append(f"Tm {value:.1f} C is above typical extension temperature")
        if self.gc < 0.35:
            out.append(f"GC {self.gc * 100:.0f}% is low")
        elif self.gc > 0.70:
            out.append(f"GC {self.gc * 100:.0f}% is high")
        if self.gc_clamp == 0:
            out.append("no G/C in the last 5 bases; 3' end may breathe")
        elif self.gc_clamp >= 4:
            out.append("4+ G/C in the last 5 bases; risks mispriming")
        if self.self_dimer >= 5:
            out.append(f"self-complementary run of {self.self_dimer} (primer-dimer)")
        if self.hairpin >= 5:
            out.append(f"hairpin stem of {self.hairpin}")
        if self.seq[-1:].upper() == "T":
            out.append("3' T is the most mismatch-tolerant base; A/G/C preferred")
        return out

    def __str__(self) -> str:
        return f"{self.name or 'primer'} {self.full} ({self.length} nt)"


# ---------------------------------------------------------------------------
# Binding and in-silico PCR
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Binding:
    """Where a primer anneals on a template.

    ``start`` and ``end`` bound the *annealed footprint* on the template,
    not the whole oligo.  ``tail`` counts the 5' bases that hang off the
    template without pairing -- a restriction site or tag added for
    cloning.  Keeping those two apart is the point: a tail is not a
    mismatch, and scoring it as one makes every tailed cloning primer look
    like it binds nowhere.
    """

    primer: str
    start: int        # annealed footprint start, 0-based top-strand coords
    end: int          # annealed footprint end, exclusive
    strand: int       # +1 primes rightwards, -1 leftwards
    mismatches: int   # mismatches inside the annealed footprint
    tail: int         # unpaired 5' bases of the oligo
    annealed: int     # bases of the oligo that do pair

    @property
    def three_prime(self) -> int:
        """Where extension starts, in top-strand coordinates."""
        return self.end if self.strand == 1 else self.start


def _count_mismatches(a: str, b: str) -> int:
    return sum(1 for x, y in zip(a, b) if x != y)


def _extend(
    probe: str, mol: DnaSeq, origin: int, step: int, anchor: int, budget: int
) -> tuple[int, int]:
    """Extend an anchored match 5'-wards along ``probe``.

    ``probe`` is written so that ``probe[:anchor]`` is the exactly-matching
    3' anchor.  Base ``k`` of the probe sits at template position
    ``origin + step * (k - anchor)``, so a 3' anchor on either strand is
    walked by the same routine: ``step`` is +1 where the oligo's 5' end
    lies at higher coordinates and -1 where it lies at lower ones.
    Returns ``(annealed, mismatches)``.

    Both strands come through here.  The forward branch used to carry its
    own copy of this loop -- the same arithmetic written twice, which is
    how the two came to disagree once one of them was corrected.
    """
    n = len(mol)
    annealed = anchor
    mismatches = 0
    # The 5' boundary goes where extending still pays, not as far as the
    # mismatch budget can reach.  Each matching base earns one, each
    # mismatch costs one, and the footprint ends at the best score.
    #
    # Taking every base the budget allowed instead meant a run that was
    # mostly mismatch could still be swallowed, as long as a base at the
    # far end happened to match.  A BamHI-tailed cloning primer -- the
    # commonest oligo there is -- then read as a 23 base annealing region
    # with 4 mismatches rather than an exact 18 with a 6 base tail: the
    # very confusion this function's tail/mismatch split exists to
    # prevent, and several degrees of error in the Tm of the part that
    # actually anneals.
    best = 0
    score = 0
    seen = 0
    for k in range(anchor, len(probe)):
        where = origin + step * (k - anchor)
        if not mol.circular and not 0 <= where < n:
            break
        position = where % n
        if probe[k] != mol.bases[position]:
            if seen + 1 > budget:
                break
            seen += 1
            score -= 1
            continue
        score += 1
        if score > best:
            best = score
            annealed = k + 1
            mismatches = seen
    return annealed, mismatches


def find_binding_sites(
    mol: DnaSeq,
    primer: str,
    anchor: int = 12,
    max_mismatches: int = 4,
) -> list[Binding]:
    """Find where a primer anneals.

    The last ``anchor`` bases of the primer must match exactly, because a
    polymerase extends from the 3' end and will not do so off a mismatched
    terminus.  Going 5' from there, up to ``max_mismatches`` mismatches are
    tolerated; anything beyond that point is reported as an unpaired 5'
    tail rather than rejected.  That is how a primer carrying a restriction
    site is found at all.
    """
    oligo = primer.upper()
    if anchor <= 0 or len(oligo) < anchor:
        return []

    n = len(mol)
    results: list[Binding] = []

    # Reverse the oligo so the 3' anchor comes first; then both strands are
    # handled by one extension routine walking in increasing coordinates.
    reversed_oligo = oligo[::-1]
    rc_oligo = reverse_complement(oligo)

    for position, strand in mol.search(oligo[-anchor:], both_strands=True):
        if strand == 1:
            # Anchor occupies [position, position+anchor); the oligo's 5'
            # end lies at lower coordinates, so walk the reversed sequence
            # from the anchor's last base backwards.  Equivalent: align the
            # reversed oligo against the reversed template.
            annealed, mismatches = _extend(
                reversed_oligo, mol, position - 1, -1, anchor, max_mismatches)
            lead = annealed - anchor
            start = (position - lead) % n
            end = (position + anchor) % n if mol.circular else position + anchor
            results.append(Binding(primer, start, end, 1, mismatches,
                                   len(oligo) - annealed, annealed))
        else:
            # The anchor matched the bottom strand, so the oligo reads
            # along the top strand as its reverse complement, starting at
            # `position`, and its 3' end is the low-coordinate side.
            # rc_oligo already runs 3'-anchor-first along increasing
            # coordinates, so extension needs no reordering.
            annealed, mismatches = _extend(
                rc_oligo, mol, position + anchor, 1, anchor, max_mismatches)
            end = (position + annealed) % n if mol.circular else position + annealed
            results.append(Binding(primer, position % n, end, -1, mismatches,
                                   len(oligo) - annealed, annealed))

    return sorted(results, key=lambda b: (b.start, b.strand))


@dataclass(frozen=True)
class PcrProduct:
    """An amplicon predicted from a primer pair."""

    seq: str
    start: int
    end: int
    forward: Binding
    reverse: Binding

    def __len__(self) -> int:
        return len(self.seq)

    def to_record(self, name: str = "amplicon") -> Record:
        return Record(DnaSeq(self.seq, circular=False, name=name),
                      description="in-silico PCR product")

    def __str__(self) -> str:
        return f"{len(self.seq)} bp ({self.start + 1}..{self.end})"


class TooRepetitive(ValueError):
    """A primer binds in too many places to enumerate its products.

    Raised rather than returning a shortened list, because ``pcr``
    promises *every* product the pair can make.  A truncated list of
    bands looks exactly like a complete one, and a caller deciding
    whether a pair is specific would read it as good news.
    """


#: Above this many sites on one side, give up rather than grind.  The
#: work is sites-forward times sites-reverse, so a primer that lands
#: everywhere -- a poly-A tail, a microsatellite, a tandem repeat --
#: turns a lookup into millions of substring builds.  Found by a test
#: that handed the designer a poly-A molecule and watched it consume
#: the machine.
MAX_BINDING_SITES = 400


def pcr(
    mol: DnaSeq,
    forward: str,
    reverse: str,
    anchor: int = 12,
    max_mismatches: int = 4,
    max_product: int = 20000,
    max_sites: int = MAX_BINDING_SITES,
) -> list[PcrProduct]:
    """Predict the products of a PCR.

    Reports every product the pair can make, not just the intended one --
    a second band is usually the thing you wanted to know about.  Primer
    5' tails are included in the product, because they end up in the
    amplicon, which is the whole point of adding them.

    Raises :class:`TooRepetitive` when either primer has more than
    ``max_sites`` binding sites.  Such a primer has no useful product
    list -- it would prime everywhere -- and the honest answer is to say
    so, not to spend a minute building millions of strings nobody can
    read.
    """
    n = len(mol)
    forward_sites = [b for b in find_binding_sites(mol, forward, anchor, max_mismatches)
                     if b.strand == 1]
    reverse_sites = [b for b in find_binding_sites(mol, reverse, anchor, max_mismatches)
                     if b.strand == -1]

    for sites, side in ((forward_sites, "forward"), (reverse_sites, "reverse")):
        if len(sites) > max_sites:
            raise TooRepetitive(
                f"the {side} primer binds at {len(sites):,} places on this "
                f"molecule; it is not specific enough to predict products for"
            )

    products: list[PcrProduct] = []
    for f in forward_sites:
        for r in reverse_sites:
            # The amplicon spans the two annealed footprints.  A 5' tail
            # sits outside the template, so it is added to the product
            # rather than looked for in it.
            start, end = f.start, r.end
            if mol.circular:
                span = (end - start) % n or n
            else:
                span = end - start
                if span <= 0:
                    continue
            if span > max_product or span < f.annealed + r.annealed:
                continue

            template = mol.subseq(start, end % n) if mol.circular \
                else mol.bases[start:end]
            if len(template) != span:
                continue

            body = template[f.annealed:span - r.annealed]
            seq = forward.upper() + body + reverse_complement(reverse.upper())
            products.append(PcrProduct(
                seq, start, end % n if mol.circular else end, f, r
            ))

    products.sort(key=lambda p: (len(p.seq), p.start))
    return products


# ---------------------------------------------------------------------------
# Design
# ---------------------------------------------------------------------------


@dataclass
class PrimerPair:
    """A forward/reverse pair and the amplicon it makes."""

    forward: Primer
    reverse: Primer
    product_length: int
    penalty: float = 0.0
    #: Where else these two bind, once design_primers has looked.  None
    #: means nobody looked, which is not the same as "nowhere else" --
    #: the display has to be able to tell those apart.
    specificity: object | None = None

    @property
    def tm_difference(self) -> float:
        a, b = self.forward.tm(), self.reverse.tm()
        if math.isnan(a) or math.isnan(b):
            return float("inf")
        return abs(a - b)

    def __str__(self) -> str:
        return (f"{self.product_length} bp  "
                f"F {self.forward.seq} ({self.forward.tm():.1f} C)  "
                f"R {self.reverse.seq} ({self.reverse.tm():.1f} C)")


def _score(primer: Primer, target_tm: float,
           conditions: Conditions) -> float:
    """Lower is better.  Weights reflect what actually ruins a PCR."""
    value = primer.tm(conditions)
    if math.isnan(value):
        return float("inf")
    penalty = abs(value - target_tm) * 1.0
    gc = primer.gc
    if gc < 0.4:
        penalty += (0.4 - gc) * 20
    elif gc > 0.6:
        penalty += (gc - 0.6) * 20
    clamp = primer.gc_clamp
    if clamp == 0:
        penalty += 2.0
    elif clamp >= 4:
        penalty += 1.5
    penalty += max(0, primer.self_dimer - 4) * 1.5
    penalty += max(0, primer.hairpin - 4) * 1.0
    if primer.seq[-1:].upper() == "T":
        penalty += 0.5
    return penalty


def score(
    primer: Primer,
    target_tm: float = 60.0,
    conditions: Conditions = DEFAULT_CONDITIONS,
) -> float:
    """The ranking penalty for one primer; lower is better.

    Public so that other designers -- mutagenesis, and whatever comes
    next -- rank their candidates on the same scale rather than inventing
    a second opinion about what makes a primer good.
    """
    return _score(primer, target_tm, conditions)


def design_primers(
    mol: DnaSeq,
    start: int,
    end: int,
    min_length: int = 18,
    max_length: int = 27,
    target_tm: float = 60.0,
    max_tm_difference: float = 3.0,
    forward_tail: str = "",
    reverse_tail: str = "",
    conditions: Conditions = DEFAULT_CONDITIONS,
    limit: int = 10,
    check_specificity: bool = True,
) -> list[PrimerPair]:
    """Design primer pairs that amplify ``[start, end)``.

    The forward primer begins at ``start`` and the reverse primer ends at
    ``end``, so the product contains the requested region exactly; lengths
    are varied to find the best Tm match.  Tails are carried through to the
    ordered oligo but excluded from Tm, as they must be.

    With ``check_specificity`` the survivors are screened against the whole
    molecule and a pair that also primes elsewhere is ranked below one that
    does not, with the second sites attached for display.  Pass False only
    when the caller is screening itself; a pair ranked without the check
    carries ``specificity=None`` so nothing can mistake "not looked at" for
    "clean".
    """
    n = len(mol)
    if not mol.circular and not (0 <= start < end <= n):
        raise ValueError("region outside the linear molecule")

    forwards: list[Primer] = []
    reverses: list[Primer] = []

    for length in range(min_length, max_length + 1):
        f_seq = mol.subseq(start % n, (start + length) % n) if mol.circular \
            else mol.bases[start:start + length]
        if len(f_seq) == length:
            forwards.append(Primer(f_seq, "F", 1, start, forward_tail))

        r_region_start = (end - length) % n if mol.circular else end - length
        r_seq = mol.subseq(r_region_start, end % n) if mol.circular \
            else mol.bases[r_region_start:end]
        if len(r_seq) == length and r_region_start >= 0:
            reverses.append(
                Primer(reverse_complement(r_seq), "R", -1, r_region_start,
                       reverse_tail)
            )

    product_length = (end - start) % n if mol.circular else end - start

    # Score each candidate once.  Scoring the reverses inside the forward
    # loop re-derived the same Tm for every one of them, once per forward
    # primer -- a hundred nearest-neighbour calculations where ten would
    # do, and the count is the product of the two lists, so it got worse
    # the more candidates there were.
    scored_forwards = [
        (f, penalty) for f in forwards
        if not math.isinf(penalty := _score(f, target_tm, conditions))
    ]
    scored_reverses = [
        (r, penalty) for r in reverses
        if not math.isinf(penalty := _score(r, target_tm, conditions))
    ]

    pairs: list[PrimerPair] = []
    for f, f_penalty in scored_forwards:
        for r, r_penalty in scored_reverses:
            pair = PrimerPair(f, r, product_length)
            if pair.tm_difference > max_tm_difference:
                continue
            # A pair can also dimerise with each other, not just itself.
            cross = _complement_run(f.full, reverse_complement(r.full))
            pair.penalty = (f_penalty + r_penalty
                            + pair.tm_difference * 1.5
                            + max(0, cross - 4) * 1.5)
            pairs.append(pair)

    pairs.sort(key=lambda p: p.penalty)
    if not check_specificity or not pairs:
        return pairs[:limit]

    # Imported here, not at the top: specificity builds on this module, so
    # importing it at module scope would be a cycle.  The alternative --
    # making the caller apply the screen -- was rejected because then the
    # ranking this function returns would be a ranking that ignores the
    # worst fault a primer can have.
    from .specificity import pair_specificity, specificity_penalty

    # Screen the best few rather than every candidate: scanning is cheap
    # but not free, and a pair that was already ranked 200th is not going
    # to win because the top ones turned out to be promiscuous.
    shortlist = pairs[:max(limit * 2, 10)]
    for pair in shortlist:
        report = pair_specificity(
            mol, pair.forward.full, pair.reverse.full,
            intended_length=pair.product_length,
            forward_3prime=pair.forward.three_prime(n),
            reverse_3prime=pair.reverse.three_prime(n),
            forward_tail=len(pair.forward.tail),
            reverse_tail=len(pair.reverse.tail),
            conditions=conditions,
        )
        pair.specificity = report
        pair.penalty += specificity_penalty(report)
    shortlist.sort(key=lambda p: p.penalty)
    return shortlist[:limit]


def primers_as_features(pairs: Iterable[PrimerPair], mol: DnaSeq) -> list[Feature]:
    """Turn designed primers into features, for display on a map."""
    out: list[Feature] = []
    n = len(mol)
    for index, pair in enumerate(pairs, start=1):
        for primer, label in ((pair.forward, "F"), (pair.reverse, "R")):
            if primer.start < 0:
                continue
            end = (primer.start + len(primer.seq)) % n if mol.circular \
                else primer.start + len(primer.seq)
            out.append(Feature(
                start=primer.start % n,
                end=end,
                strand=primer.strand,
                type="primer_bind",
                label=f"{label}{index}",
                qualifiers={
                    "label": [f"{label}{index}"],
                    "note": [f"Tm {primer.tm():.1f} C, "
                             f"GC {primer.gc * 100:.0f}%"],
                    "inference": ["plasmid.primers"],
                },
            ))
    return out
