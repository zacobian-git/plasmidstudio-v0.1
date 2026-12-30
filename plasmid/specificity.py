"""Where else a primer binds, and what it would make there.

Every designed primer in this project used to be reported as though its
intended site were its only site. On a 5 kb plasmid that is a guess, and
for the mutagenesis designer it is a dangerous one: a back-to-back pair
that also primes somewhere else makes a deletion nobody asked for, and
the result sequences cleanly, so the mistake survives until someone
wonders why the protein is short.

What a polymerase actually needs
--------------------------------
Extension starts at the 3' end, and a mismatched terminus does not
extend. So the thing that decides whether a second site primes is not
overall identity -- the figure a BLAST-style search reports -- but the
length of the *perfectly matched run at the 3' end*, and then how much
of the rest is paired. A primer with ten mismatches in its 5' half and a
clean 3' dozen will prime; a primer with one mismatch at its last base
will not. This module is built around that asymmetry.

What this is and is not
-----------------------
This is a screen, not a prediction. It reports sites and says which look
plausible; it does not model annealing temperature, cycling conditions,
polymerase or salt beyond what `primers.tm` already does, and it does
not know what else is in the tube. The Tm it reports for a site is the
Tm of the annealed stretch *as if perfectly matched*, which is an upper
bound -- deliberately, because the useful error for a screen is to flag
something harmless, not to stay quiet about something real.

It also only ever looks at the molecule it is given. A primer unique on
the plasmid is not unique in the genome the plasmid is going into, and
nothing here can tell you otherwise.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .primers import (
    Binding,
    Conditions,
    DEFAULT_CONDITIONS,
    MAX_BINDING_SITES,
    PcrProduct,
    TooRepetitive,
    find_binding_sites,
    pcr,
    tm,
)
from .seq import DnaSeq, reverse_complement

# The shortest 3' run this module will look for. Eight exact bases is
# already loose: on a random 5 kb circle both strands together offer
# about 10,000 positions and a given 8-mer turns up at roughly 0.15 of
# them, so a handful of hits is expected and most are noise. Going
# shorter buys nothing but noise; going longer starts missing real
# off-target priming, which is the failure that matters.
SCREEN_ANCHOR = 8

# Beyond this, the 5' end has stopped being a primer and started being a
# tail. find_binding_sites reports the unpaired part as `tail` rather
# than refusing the site, so the budget only governs mismatches *inside*
# the footprint.
SCREEN_MISMATCHES = 6

# Risk thresholds, stated here rather than buried in the code so they
# can be argued with.
#
# Two gates, not one. A long clean 3' end says the polymerase *can*
# extend; enough overall pairing says the oligo is *there* to extend
# from. Gate only on the 3' run and a chance eight-mer with six
# mismatches elsewhere gets reported, which on a 4 kb plasmid happens
# often enough to bury the real hits -- and a warning list nobody reads
# is worse than no warning list.
LIKELY_ANCHOR = 12       # exact 3' bases that will prime on their own
LIKELY_MISMATCHES = 3    # ...tolerating this much slop further 5'
LIKELY_UNPAIRED = 2      # ...and this much of the oligo not pairing at all
POSSIBLE_ANCHOR = 8
POSSIBLE_MISMATCHES = 3
POSSIBLE_UNPAIRED = 4

#: Risk levels, worst first.
RISK_ORDER = ("likely", "possible", "unlikely")


@dataclass(frozen=True)
class PrimingSite:
    """One place a primer could prime, and how convincing it looks.

    Not ``Site``: that name is already a restriction site in
    ``digest``, and in this field an unqualified "site" means a
    restriction site to nearly everybody.

    ``exact_3prime`` is the length of the perfectly matched run ending at
    the 3' terminus -- the number that decides whether anything happens
    at all. ``mismatches`` counts the rest of the footprint. ``tm`` is the
    annealed stretch's melting temperature as if perfectly matched: an
    upper bound, see the module docstring.
    """

    binding: Binding
    intended: bool
    exact_3prime: int
    mismatches: int
    unpaired: int
    tm: float
    risk: str

    @property
    def start(self) -> int:
        return self.binding.start

    @property
    def end(self) -> int:
        return self.binding.end

    @property
    def strand(self) -> int:
        return self.binding.strand

    @property
    def three_prime(self) -> int:
        """Where extension would start, in top-strand coordinates."""
        return self.binding.three_prime

    def describe(self) -> str:
        where = f"{self.start + 1}..{self.end}{'+' if self.strand > 0 else '−'}"
        if self.intended:
            return f"{where}, the intended site"
        bits = [f"{self.exact_3prime} exact at the 3' end"]
        if self.mismatches:
            bits.append(f"{self.mismatches} mismatch"
                        f"{'' if self.mismatches == 1 else 'es'} further 5'")
        if self.unpaired:
            bits.append(f"{self.unpaired} base"
                        f"{'' if self.unpaired == 1 else 's'} not pairing")
        return f"{where}, {self.risk}: " + ", ".join(bits)

    def __str__(self) -> str:
        return self.describe()


@dataclass
class Specificity:
    """Every site one primer has on one molecule."""

    primer: str
    sites: list[PrimingSite] = field(default_factory=list)
    #: Set when the primer binds in more places than are worth listing.
    #: ``sites`` then holds only the worst few, and nothing here may be
    #: read as "these are all of them".
    too_many: int = 0

    @property
    def intended(self) -> PrimingSite | None:
        for site in self.sites:
            if site.intended:
                return site
        return None

    @property
    def off_targets(self) -> list[PrimingSite]:
        return [s for s in self.sites if not s.intended]

    @property
    def plausible(self) -> list[PrimingSite]:
        """Off-target sites worth showing somebody."""
        return [s for s in self.off_targets if s.risk in ("likely", "possible")]

    @property
    def unique(self) -> bool:
        return not self.plausible and not self.too_many

    def warnings(self) -> list[str]:
        """Plain sentences, for the places that show warnings."""
        out: list[str] = []
        if self.too_many:
            return [f"binds at {self.too_many:,} places on this molecule; "
                    f"it is not a specific primer"]
        likely = [s for s in self.plausible if s.risk == "likely"]
        possible = [s for s in self.plausible if s.risk == "possible"]
        for site in likely:
            out.append(f"also binds strongly at {site.describe()}")
        if possible:
            where = ", ".join(
                f"{s.start + 1}..{s.end}{'+' if s.strand > 0 else '−'}"
                for s in possible[:3])
            more = "" if len(possible) <= 3 else f" and {len(possible) - 3} more"
            out.append(f"{len(possible)} weaker second site"
                       f"{'' if len(possible) == 1 else 's'} ({where}{more})")
        return out

    def __str__(self) -> str:
        if self.unique:
            return f"{self.primer}: one site"
        return f"{self.primer}: {len(self.plausible) + 1} sites"


def _exact_3prime_run(mol: DnaSeq, oligo: str, binding: Binding) -> int:
    """How many bases match perfectly, counting back from the 3' end.

    find_binding_sites guarantees at least its anchor, but the real run is
    usually longer, and the real run is what decides whether a polymerase
    starts. Counting it here rather than trusting the anchor is the
    difference between "8 exact bases" on everything and the truth.
    """
    n = len(mol)
    oligo = oligo.upper()
    run = 0
    if binding.strand == 1:
        # The oligo reads along the top strand, 3' end at binding.end - 1.
        for k in range(1, binding.annealed + 1):
            if oligo[-k] != mol.bases[(binding.end - k) % n]:
                break
            run += 1
    else:
        # The oligo is the reverse complement of the top strand, its 3'
        # end over binding.start.
        rc = reverse_complement(oligo)
        for k in range(binding.annealed):
            if rc[k] != mol.bases[(binding.start + k) % n]:
                break
            run += 1
    return run


@dataclass(frozen=True)
class Alignment:
    """An oligo laid against its template, base over base.

    Both strings read 5'->3' *along the oligo*, which is how a primer is
    written, ordered and thought about. For a reverse primer that means
    the template string is the reverse complement of the top strand
    under the footprint, so position ``j`` of one faces position ``j``
    of the other and a reader can run an eye down the pair.

    The alternative -- always reading along the top strand -- draws the
    reverse primer backwards, and every mismatch then has to be counted
    from the wrong end. That is the arithmetic people get wrong at the
    bench, so the diagram should not ask them to do it.

    ``tail`` is the 5' addition that pairs with nothing. It is kept out
    of the two aligned strings rather than padded into them, because a
    tail is not a mismatch and anything that renders it as one makes
    every cloning primer look broken.
    """

    template: str
    primer: str
    tail: str
    mismatches: tuple[int, ...]
    exact_3prime: int

    @property
    def length(self) -> int:
        return len(self.primer)


def align(mol: DnaSeq, binding: Binding) -> Alignment:
    """Lay a binding's oligo against the template it anneals to.

    The drawing data for an annealing diagram, worked out once here
    rather than in the page: the browser cannot see the molecule, and a
    second implementation of this arithmetic is a second chance to put
    a reverse primer the wrong way round.
    """
    oligo = binding.primer.upper()
    annealed = oligo[binding.tail:]
    footprint = _footprint(mol, binding)
    template = footprint if binding.strand == 1 \
        else reverse_complement(footprint)

    mismatches = tuple(j for j, (t, p) in enumerate(zip(template, annealed))
                       if t != p)

    # Counting back from the 3' end, which is the end that decides
    # whether a polymerase starts at all.
    run = 0
    for t, p in zip(reversed(template), reversed(annealed)):
        if t != p:
            break
        run += 1

    return Alignment(template=template, primer=annealed,
                     tail=oligo[:binding.tail],
                     mismatches=mismatches, exact_3prime=run)


def _footprint(mol: DnaSeq, binding: Binding) -> str:
    n = len(mol)
    if mol.circular:
        return mol.subseq(binding.start % n, binding.end % n)
    return mol.bases[binding.start:binding.end]


def classify(exact_3prime: int, mismatches: int, unpaired: int = 0) -> str:
    """Turn the three numbers that matter into a word.

    ``unpaired`` is the part of the oligo that does not pair and was not
    declared as a tail. A real 5' tail -- a restriction site added for
    cloning -- is not a defect and must not be counted here; that is why
    the caller subtracts it before this is reached.

    Separate and public so the thresholds can be tested, and overridden
    by anyone who disagrees with them, without reaching into the scan.
    """
    if (exact_3prime >= LIKELY_ANCHOR
            and mismatches <= LIKELY_MISMATCHES
            and unpaired <= LIKELY_UNPAIRED):
        return "likely"
    if (exact_3prime >= POSSIBLE_ANCHOR
            and mismatches <= POSSIBLE_MISMATCHES
            and unpaired <= POSSIBLE_UNPAIRED):
        return "possible"
    return "unlikely"


def specificity(
    mol: DnaSeq,
    primer: str,
    *,
    intended_3prime: int | None = None,
    intended_strand: int | None = None,
    tail: int = 0,
    anchor: int = SCREEN_ANCHOR,
    max_mismatches: int = SCREEN_MISMATCHES,
    conditions: Conditions = DEFAULT_CONDITIONS,
) -> Specificity:
    """Find every site a primer has on ``mol``.

    ``intended_3prime`` and ``intended_strand`` name the site the primer
    was designed for, in top-strand coordinates, so it can be told apart
    from the rest. Without them every site is reported as off-target,
    which is the right default for a primer somebody typed in: we were
    not told what it was for, so we do not get to assume.

    ``tail`` is how many 5' bases are *meant* not to pair -- a cloning
    tag or restriction site. Those are not evidence against a site;
    anything unpaired beyond them is.
    """
    oligo = primer.upper()
    if len(oligo) < anchor:
        return Specificity(oligo, [])

    found = find_binding_sites(mol, oligo, anchor, max_mismatches)
    # A primer with hundreds of sites is not a primer with a second site;
    # it is a primer that binds everywhere, and listing them all buries
    # that one fact in several hundred lines.
    too_many = len(found) if len(found) > MAX_BINDING_SITES else 0
    if too_many:
        found = found[:20]

    sites: list[PrimingSite] = []
    for binding in found:
        run = _exact_3prime_run(mol, oligo, binding)
        matched = _footprint(mol, binding)
        # Tm of the annealed stretch, as if it matched perfectly.
        melting = tm(matched, conditions) if matched else float("nan")
        intended = (
            intended_3prime is not None
            and binding.three_prime % len(mol) == intended_3prime % len(mol)
            and (intended_strand is None or binding.strand == intended_strand)
        )
        unpaired = max(0, binding.tail - tail)
        sites.append(PrimingSite(
            binding=binding,
            intended=intended,
            exact_3prime=run,
            mismatches=binding.mismatches,
            unpaired=unpaired,
            tm=melting,
            risk=("intended" if intended
                  else classify(run, binding.mismatches, unpaired)),
        ))

    # Worst first: the thing somebody needs to see should not be third.
    sites.sort(key=lambda s: (
        not s.intended,
        RISK_ORDER.index(s.risk) if s.risk in RISK_ORDER else 0,
        -s.exact_3prime,
        s.start,
    ))
    return Specificity(oligo, sites, too_many)


@dataclass
class PairSpecificity:
    """What a pair does on the whole molecule, together and apart."""

    forward: Specificity
    reverse: Specificity
    products: list[PcrProduct] = field(default_factory=list)
    intended_length: int | None = None
    #: Why the product list is empty, when it is empty for a reason other
    #: than there being no products.  Never left unsaid: an empty list
    #: and an unanswerable question look identical otherwise.
    products_unknown: str = ""

    @property
    def extra_products(self) -> list[PcrProduct]:
        """Products other than the one that was asked for.

        Matched by length, not by position: a band on a gel is a length,
        and two products of the same size are the same band whatever the
        designer intended.
        """
        if self.intended_length is None:
            return list(self.products)
        return [p for p in self.products if len(p) != self.intended_length]

    @property
    def clean(self) -> bool:
        return (self.forward.unique and self.reverse.unique
                and not self.extra_products
                and not self.products_unknown)

    def warnings(self) -> list[str]:
        out = [f"forward primer {w}" for w in self.forward.warnings()]
        out += [f"reverse primer {w}" for w in self.reverse.warnings()]
        if self.products_unknown:
            out.append(self.products_unknown)
        for product in self.extra_products[:3]:
            out.append(f"the pair would also make a {len(product)} bp product "
                       f"at {product.start + 1}..{product.end}")
        extra = len(self.extra_products) - 3
        if extra > 0:
            out.append(f"and {extra} further unintended product"
                       f"{'' if extra == 1 else 's'}")
        return out


def pair_specificity(
    mol: DnaSeq,
    forward: str,
    reverse: str,
    *,
    intended_length: int | None = None,
    forward_3prime: int | None = None,
    reverse_3prime: int | None = None,
    forward_tail: int = 0,
    reverse_tail: int = 0,
    anchor: int = SCREEN_ANCHOR,
    max_mismatches: int = SCREEN_MISMATCHES,
    max_product: int = 20000,
    conditions: Conditions = DEFAULT_CONDITIONS,
) -> PairSpecificity:
    """Screen a pair: each primer alone, and the bands they make together.

    Two primers can each be perfectly unique and still give a second band,
    because a product needs only one site of each facing the right way at
    a workable distance. Checking them separately and stopping there is
    the mistake this function exists to avoid.
    """
    f = specificity(mol, forward, intended_3prime=forward_3prime,
                    intended_strand=1, tail=forward_tail, anchor=anchor,
                    max_mismatches=max_mismatches, conditions=conditions)
    r = specificity(mol, reverse, intended_3prime=reverse_3prime,
                    intended_strand=-1, tail=reverse_tail, anchor=anchor,
                    max_mismatches=max_mismatches, conditions=conditions)
    try:
        products = pcr(mol, forward, reverse, anchor=anchor,
                       max_mismatches=max_mismatches, max_product=max_product)
        unknown = ""
    except TooRepetitive as exc:
        # Say that the products are unknown rather than return none.  An
        # empty list reads as "no unintended products", which is the
        # opposite of what a primer binding in thousands of places means.
        products, unknown = [], f"products could not be predicted: {exc}"
    return PairSpecificity(f, r, products, intended_length, unknown)


def specificity_penalty(report: Specificity | PairSpecificity) -> float:
    """What a second site costs in the design ranking.

    A likely second site is worse than any Tm imperfection a candidate
    could have, so it is priced above the range the other terms occupy
    rather than added as another small nudge. Ranking is the only place
    this changes behaviour on its own: everywhere else the sites are
    shown and the person decides.
    """
    if isinstance(report, PairSpecificity):
        return (specificity_penalty(report.forward)
                + specificity_penalty(report.reverse)
                + 40.0 * len(report.extra_products))
    penalty = 0.0
    for site in report.plausible:
        penalty += 60.0 if site.risk == "likely" else 12.0
    return penalty
