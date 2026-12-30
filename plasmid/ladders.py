"""DNA size ladders, and picking the one that suits a digest.

A gel photograph without a marker lane tells you how many fragments
there are and nothing about how big they are. The point of choosing a
ladder is resolution where it matters: a 1 kb ladder next to a 180 bp
and a 240 bp fragment puts both below its lowest useful rung, and the
two bands that need telling apart are exactly the two the marker
cannot help with.

Band sizes are New England Biolabs', from their published ladder
specifications.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Ladder:
    name: str
    #: Band sizes in bp, largest first, as the gel runs them.
    bands: tuple[int, ...]
    note: str = ""

    @property
    def smallest(self) -> int:
        return min(self.bands)

    @property
    def largest(self) -> int:
        return max(self.bands)

    def covers(self, size: int) -> bool:
        return self.smallest <= size <= self.largest


LADDERS: tuple[Ladder, ...] = (
    Ladder(
        "1 kb DNA Ladder",
        (10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500),
        "The usual choice for a plasmid digest.",
    ),
    Ladder(
        "1 kb Plus DNA Ladder",
        (10000, 8000, 7000, 6000, 5000, 4000, 3000, 2000, 1500, 1000,
         700, 500, 400, 300, 200, 100),
        "Rungs all the way down, when fragments span a wide range.",
    ),
    Ladder(
        "100 bp DNA Ladder",
        (1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100),
        "For small fragments and PCR-sized products.",
    ),
    Ladder(
        "50 bp DNA Ladder",
        (1350, 916, 766, 700, 650, 600, 550, 500, 450, 400, 350, 300,
         250, 200, 150, 100, 50),
        "The finest rungs, for fragments under a few hundred bases.",
    ),
    Ladder(
        "Lambda DNA-HindIII Digest",
        (23130, 9416, 6557, 4361, 2322, 2027, 564, 125),
        "Reaches furthest up, for large fragments.",
    ),
)

BY_NAME = {ladder.name: ladder for ladder in LADDERS}


def _rungs_near(ladder: Ladder, size: int) -> int:
    """How many bands sit within a factor of two of this fragment.

    A fragment is readable when there are rungs just above and just
    below it. Counting them is a rough proxy for that, and rough is
    honest here: where a gel actually resolves two bands depends on
    the gel, which this program knows nothing about.
    """
    return sum(1 for band in ladder.bands
               if size / 2 <= band <= size * 2)


def score(ladder: Ladder, sizes: list[int]) -> tuple[int, int]:
    """How well a ladder suits these fragments. Higher is better.

    Covering a fragment at all comes first, because a fragment off
    the end of the ladder cannot be sized from the gel no matter how
    many rungs the ladder has elsewhere.
    """
    if not sizes:
        return (0, 0)
    covered = sum(1 for size in sizes if ladder.covers(size))
    nearby = sum(_rungs_near(ladder, size) for size in sizes)
    return (covered, nearby)


def best_for(sizes: list[int]) -> Ladder:
    """The ladder to run beside these fragments.

    Ties break towards the earlier entry, which is the more commonly
    stocked one -- a marginally better ladder nobody has in the
    freezer is not better.
    """
    if not sizes:
        return LADDERS[0]
    return max(LADDERS, key=lambda l: (score(l, sizes), -LADDERS.index(l)))


def why(ladder: Ladder, sizes: list[int], thing: str = "fragment") -> str:
    """What the choice does and does not do for these bands.

    ``thing`` names what is being run, because the same gel is used
    for two different reactions and "2 of 3 fragments fall above its
    rung" is the wrong noun for a PCR -- which makes products, and
    whose reader is counting bands, not pieces of a digest.
    """
    if not sizes:
        return ""
    plural = f"{thing}s"
    off = [s for s in sizes if not ladder.covers(s)]
    if not off:
        return (f"Every {thing} falls within the {ladder.name}, "
                f"between {ladder.smallest:,} and {ladder.largest:,} bp.")
    biggest, smallest = max(off), min(off)
    if smallest < ladder.smallest and biggest > ladder.largest:
        where = "above and below"
    elif smallest < ladder.smallest:
        where = f"below its {ladder.smallest:,} bp rung"
    else:
        where = f"above its {ladder.largest:,} bp rung"
    return (f"{len(off)} of {len(sizes)} {plural} fall {where}, so the "
            f"gel will not size them. No ladder here covers them all.")
