"""Site-directed mutagenesis primer design.

The job
-------
"Change this codon, delete this loop, add this tag" -- and get back the
two oligos to order, with the Tm they will actually anneal at and the
sequence of the plasmid you should end up with.

One model for three changes
---------------------------
A point mutation, an insertion and a deletion are the same operation with
different arguments: replace the template's ``[start, end)`` with some new
bases.  Empty new bases is a deletion; an empty region is an insertion.
Keeping one model means the primer geometry is written once, and the
preview of the product comes straight from :mod:`plasmid.edit`, so what
the design claims you will get is produced by the same code that would
make it.

Two strategies, and why back-to-back is the default
---------------------------------------------------
**back_to_back** -- the change rides on the 5' end of the forward primer,
whose annealing region matches the template downstream of the edit
perfectly; the reverse primer anneals immediately 5' of the edit, pointing
the other way.  The pair amplifies the whole plasmid as one linear
product, which is then recircularised (kinase/ligase, DpnI the template).
Because neither annealing region contains a mismatch, the Tm you compute
is the Tm you get.  This is the modern protocol and the default here.

**overlapping** -- the QuikChange arrangement: two complementary primers
that both span the change and anneal to opposite strands of the same
site.  It still has its uses, but the mutation sits in the middle of the
annealing region as a mismatch bubble, so the quoted Tm is an
overestimate, and two fully complementary primers are a primer-dimer by
construction.  Both facts are reported rather than left to be discovered
on the bench.

A linear template cannot be mutagenised back-to-back: the product would
be two pieces with nothing to join them.  That is refused with a message
that names the alternative, rather than quietly designing something that
cannot work.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .edit import EditResult, replace as _edit_replace
from .features import Record
from .primers import (
    Conditions,
    DEFAULT_CONDITIONS,
    Primer,
    _complement_run,
    score,
)
from .seq import DnaSeq, reverse_complement

#: NEB's floor for the annealing region of a back-to-back primer.
MIN_ANNEAL = 10
MAX_ANNEAL = 30


@dataclass(frozen=True)
class Mutation:
    """What to change: replace ``[start, end)`` with ``new_bases``."""

    start: int
    end: int
    new_bases: str = ""

    @property
    def kind(self) -> str:
        removed = self.end - self.start
        if removed == 0:
            return "insertion"
        if not self.new_bases:
            return "deletion"
        if len(self.new_bases) == removed:
            return "substitution"
        return "replacement"

    @property
    def net_change(self) -> int:
        return len(self.new_bases) - (self.end - self.start)

    def describe(self, mol: DnaSeq | None = None) -> str:
        at = self.start + 1
        if self.kind == "insertion":
            return f"insertion of {self.new_bases} after {at - 1}"
        old = mol.subseq(self.start, self.end) if mol is not None else ""
        if len(old) > 12:
            # Past a dozen bases the sequence stops informing and starts
            # pushing everything else off the line.
            old = f"{len(old)} bp"
        if self.kind == "deletion":
            removed = f"{old} " if old else ""
            return f"deletion of {removed}at {at}..{self.end}"
        if self.kind == "substitution" and len(self.new_bases) == 1:
            return f"{old or '?'}{at}{self.new_bases}"
        return f"{old or '?'}{at}..{self.end} -> {self.new_bases}"


def substitution(start: int, bases: str) -> Mutation:
    """Replace the bases from ``start`` with ``bases`` of the same length."""
    cleaned = "".join(str(bases).split()).upper()
    return Mutation(start, start + len(cleaned), cleaned)


def insertion(at: int, bases: str) -> Mutation:
    cleaned = "".join(str(bases).split()).upper()
    return Mutation(at, at, cleaned)


def deletion(start: int, end: int) -> Mutation:
    return Mutation(start, end, "")


@dataclass
class MutagenesisDesign:
    """One pair of oligos, and what they will produce."""

    mutation: Mutation
    strategy: str
    forward: Primer
    reverse: Primer
    product_length: int
    penalty: float = 0.0
    warnings: list[str] = field(default_factory=list)

    @property
    def tm_difference(self) -> float:
        return abs(self.forward.tm() - self.reverse.tm())

    def all_warnings(self, conditions: Conditions = DEFAULT_CONDITIONS) -> list[str]:
        """Everything worth saying, the primers' own problems included."""
        out = list(self.warnings)
        for primer, side in ((self.forward, "forward"), (self.reverse, "reverse")):
            out += [f"{side}: {w}" for w in primer.warnings(conditions)]
        return out

    def __str__(self) -> str:
        return (f"{self.strategy} {self.mutation.kind}: "
                f"F {self.forward.full} / R {self.reverse.full}, "
                f"product {self.product_length} bp")


def mutant_record(record: Record, mutation: Mutation) -> EditResult:
    """The plasmid this design is meant to produce.

    Built with :func:`plasmid.edit.replace`, so the preview cannot drift
    from what the program would do if the same change were made by hand --
    and the feature warnings come with it, since a mutagenesis that
    silently truncates a tag is worth knowing about before ordering oligos.
    """
    return _edit_replace(record, mutation.start, mutation.end, mutation.new_bases)


def _validate(mol: DnaSeq, mutation: Mutation) -> None:
    n = len(mol)
    if mutation.start < 0 or mutation.end < mutation.start:
        raise ValueError("the region to change is back to front")
    if mutation.end > n:
        raise ValueError(f"position {mutation.end} is past the end of {n} bp")
    if mutation.new_bases:
        DnaSeq(mutation.new_bases)  # validates the characters
    if mutation.start == mutation.end and not mutation.new_bases:
        raise ValueError("that changes nothing: no bases removed and none added")
    if mutation.end > mutation.start:
        current = mol.subseq(mutation.start, mutation.end)
        if current == mutation.new_bases:
            raise ValueError(
                f"that is already what is there ({current}); nothing to change"
            )


def _window(mol: DnaSeq, start: int, length: int) -> str:
    """``length`` bases from ``start``, following the origin if circular."""
    n = len(mol)
    if mol.circular:
        return mol.subseq(start % n, (start + length) % n)
    if start < 0 or start + length > n:
        return ""
    return mol.bases[start:start + length]


def _back_to_back(
    mol: DnaSeq,
    mutation: Mutation,
    target_tm: float,
    conditions: Conditions,
    min_anneal: int,
    max_anneal: int,
) -> list[MutagenesisDesign]:
    if not mol.circular:
        raise ValueError(
            "a back-to-back design amplifies the whole plasmid, so it needs "
            "a circular template; use strategy='overlapping' for a linear one"
        )

    n = len(mol)
    product = n + mutation.net_change
    designs: list[MutagenesisDesign] = []

    for forward_length in range(min_anneal, max_anneal + 1):
        # The forward primer starts where the changed region ends, so its
        # annealing region matches the template exactly; the new bases are
        # a 5' tail, which is why the Tm below is the real one.
        anneal = _window(mol, mutation.end, forward_length)
        if len(anneal) != forward_length:
            continue
        forward = Primer(anneal, "F", 1, mutation.end % n, mutation.new_bases)
        forward_penalty = score(forward, target_tm, conditions)

        for reverse_length in range(min_anneal, max_anneal + 1):
            # The reverse primer's 3' end sits on the base immediately 5'
            # of the change, pointing away from it.
            footprint_start = mutation.start - reverse_length
            template = _window(mol, footprint_start, reverse_length)
            if len(template) != reverse_length:
                continue
            reverse = Primer(reverse_complement(template), "R", -1,
                             footprint_start % n)
            penalty = (
                forward_penalty
                + score(reverse, target_tm, conditions)
                + abs(forward.tm(conditions) - reverse.tm(conditions)) * 1.5
                + max(0, _complement_run(
                    forward.full, reverse_complement(reverse.full)) - 4) * 1.5
            )
            designs.append(MutagenesisDesign(
                mutation=mutation,
                strategy="back_to_back",
                forward=forward,
                reverse=reverse,
                product_length=product,
                penalty=penalty,
                warnings=_strategy_warnings("back_to_back", mutation),
            ))
    return designs


def _overlapping(
    mol: DnaSeq,
    mutation: Mutation,
    target_tm: float,
    conditions: Conditions,
    min_anneal: int,
    max_anneal: int,
) -> list[MutagenesisDesign]:
    n = len(mol)
    product = n + mutation.net_change
    designs: list[MutagenesisDesign] = []

    for flank in range(min_anneal, max_anneal + 1):
        upstream = _window(mol, mutation.start - flank, flank)
        downstream = _window(mol, mutation.end, flank)
        if len(upstream) != flank or len(downstream) != flank:
            continue

        oligo = upstream + mutation.new_bases + downstream
        # The whole oligo anneals here, mismatch bubble and all, so it is
        # the annealing region rather than a tail.  That is also why the
        # Tm is optimistic, which the warnings say.
        forward = Primer(oligo, "F", 1, (mutation.start - flank) % n)
        reverse = Primer(reverse_complement(oligo), "R", -1,
                         (mutation.start - flank) % n)
        penalty = score(forward, target_tm, conditions) * 2
        designs.append(MutagenesisDesign(
            mutation=mutation,
            strategy="overlapping",
            forward=forward,
            reverse=reverse,
            product_length=product,
            penalty=penalty,
            warnings=_strategy_warnings("overlapping", mutation),
        ))
    return designs


def _strategy_warnings(strategy: str, mutation: Mutation) -> list[str]:
    out: list[str] = []
    if strategy == "overlapping":
        out.append(
            "the two primers are fully complementary, so they will also "
            "anneal to each other"
        )
        changed = len(mutation.new_bases) or (mutation.end - mutation.start)
        out.append(
            f"the quoted Tm ignores the {changed} mismatched base"
            f"{'' if changed == 1 else 's'} in the middle; the real Tm is lower"
        )
    else:
        out.append(
            "linear product: recircularise it (kinase/ligase) and digest the "
            "template with DpnI"
        )
        if len(mutation.new_bases) > 6:
            out.append(
                f"{len(mutation.new_bases)} bases on the 5' tail; above about "
                "six, split the change between the two primers or order a "
                "synthetic fragment"
            )
    return out


def design_mutagenesis(
    mol: DnaSeq | Record,
    mutation: Mutation,
    strategy: str = "back_to_back",
    target_tm: float = 60.0,
    conditions: Conditions = DEFAULT_CONDITIONS,
    min_anneal: int = MIN_ANNEAL,
    max_anneal: int = MAX_ANNEAL,
    limit: int = 5,
) -> list[MutagenesisDesign]:
    """Primer pairs that make ``mutation``, best first.

    ``target_tm`` is for the annealing regions, which for a back-to-back
    design is the whole truth and for an overlapping one is an
    overestimate the design says so about.
    """
    if isinstance(mol, Record):
        mol = mol.seq
    if strategy not in ("back_to_back", "overlapping"):
        raise ValueError(
            f"no such strategy: {strategy!r} "
            "(back_to_back or overlapping)"
        )
    if min_anneal < 8:
        raise ValueError("an annealing region under 8 bases will not prime")
    if max_anneal < min_anneal:
        raise ValueError("max_anneal is below min_anneal")

    _validate(mol, mutation)

    build = _back_to_back if strategy == "back_to_back" else _overlapping
    designs = build(mol, mutation, target_tm, conditions, min_anneal, max_anneal)
    designs.sort(key=lambda d: d.penalty)
    return designs[:limit]
