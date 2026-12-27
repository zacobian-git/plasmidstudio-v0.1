"""NEB's buffer performance chart: the numbers REBASE does not carry.

Kept apart from the REBASE table on purpose. Everything here is one
company's measurement of its own enzymes in its own four buffers.
"NEBuffer r3.1" means nothing to someone holding a SibEnzyme tube, and
208 of the enzymes in this program are sold by fourteen companies. A
field on Enzyme would quietly invite the reader to apply a NEB number
to a Promega reaction; a separate table keyed by name does not.

This is also the only source here that can answer the double digest
question, because it is the only one that says how well an enzyme
works in a buffer that is NOT its recommended one.
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass

#: NEB's four buffers, in the order the chart prints them.
BUFFERS = ("NEBuffer r1.1", "NEBuffer r2.1", "NEBuffer r3.1",
           "rCutSmart Buffer")

#: What the chart's methylation icons mean. "Overlapping" verdicts are
#: conditional on sequence context -- the site has to overlap a Dam,
#: Dcm or CpG site for the effect to happen -- so they are a different
#: claim from the plain ones and are kept distinct.
VERDICTS = {
    "not_sensitive": "not sensitive",
    "blocked": "blocked",
    "blocked_by_overlapping": "blocked by overlapping methylation",
    "blocked_by_some_combo_overlapping":
        "blocked by some overlapping combinations",
    "impaired": "impaired",
    "impaired_by_overlapping": "impaired by overlapping methylation",
    "impaired_by_some_combo_overlapping":
        "impaired by some overlapping combinations",
}

#: The chart's footnote keys, spelled out.
NOTES = {
    "1": "Star activity may result from extended digestion, high enzyme "
         "concentration or a glycerol concentration above 5%.",
    "2": "Star activity may result from extended digestion.",
    "3": "Star activity may result from a glycerol concentration "
         "above 5%.",
    "a": "Ligation is less than 10%.",
    "b": "Ligation is 25-75%.",
    "c": "Recutting after ligation is less than 5%.",
    "d": "Recutting after ligation is 50-75%.",
    "e": "Ligation and recutting do not apply: the enzyme either nicks, "
         "is affected by methylation, or cuts outside its recognition "
         "sequence.",
}


@dataclass(frozen=True)
class Activity:
    """How well one enzyme works in one buffer.

    `percent` is a number so two enzymes can be compared. The rest of
    the fields are what the chart said around that number, and they
    are kept because dropping them changes the advice:

    `below` -- the chart said "<10", not 10. Rounding that up to a
    number makes an unusable buffer look merely poor.

    `star` -- the chart's "*": may exhibit star activity IN THIS
    BUFFER. An enzyme can read 75% somewhere and still be the wrong
    choice, which is exactly the trap a bare percentage sets.
    """

    buffer: str
    percent: int
    below: bool = False
    star: bool = False
    #: The chart's "+": NEB sells an isoschizomer or HF version that
    #: comes with CutSmart, so the awkward buffer may be avoidable.
    alternative: bool = False

    @property
    def label(self) -> str:
        return f"<{self.percent}%" if self.below else f"{self.percent}%"

    @property
    def usable(self) -> bool:
        """Enough activity to digest in, by NEB's own rule of thumb.

        NEB treats 50% and up as workable in a double digest. It is a
        threshold, not a cliff, and star activity overrides it -- a
        buffer the enzyme misbehaves in is not a buffer to pick.
        """
        return self.percent >= 50 and not self.below and not self.star


@dataclass(frozen=True)
class NebEntry:
    """One row of NEB's chart."""

    name: str
    site: str
    #: The buffer the enzyme ships with.
    supplied: str
    activity: tuple[Activity, ...] = ()
    #: NEB sells a high-fidelity version too, charted under its own
    #: name. HF enzymes are engineered to resist star activity, so
    #: where this row carries a star warning the HF one may not.
    hf_available: bool = False
    #: 65 or 80; None means the chart said "No" -- this enzyme cannot
    #: be heat inactivated, which is a fact and not a missing value.
    heat_inactivation: int | None = None
    incubation_c: int = 37
    diluent: str = ""
    methylation: tuple[tuple[str, str], ...] = ()
    unit_substrate: str = ""
    #: Raw footnote keys, e.g. ("1", "b"). Spelled out via NOTES.
    notes: tuple[str, ...] = ()

    def in_buffer(self, buffer: str) -> Activity | None:
        for entry in self.activity:
            if entry.buffer == buffer:
                return entry
        return None

    @property
    def note_text(self) -> tuple[str, ...]:
        return tuple(NOTES[key] for key in self.notes if key in NOTES)

    @property
    def heat_inactivation_label(self) -> str:
        if self.heat_inactivation is None:
            return "cannot be heat inactivated"
        return f"{self.heat_inactivation}\u00b0C for 20 min"


try:  # pragma: no cover - the generated table may not be built yet
    from .neb_chart import CHART
except ImportError:  # pragma: no cover
    CHART: dict[str, NebEntry] = {}


def get(name: str) -> NebEntry | None:
    """NEB's row for this enzyme, or None.

    None means NEB does not sell it, or does not chart it. It does not
    mean the enzyme is unavailable: fourteen companies sell the
    enzymes in this program and only one of them is NEB.
    """
    return CHART.get(name)


def available() -> bool:
    return bool(CHART)


def shared_buffers(first: str, second: str) -> list[tuple[Activity, Activity]]:
    """Every NEB buffer both enzymes cut in, best pair first.

    Returns pairs rather than a single winner. The chart's numbers are
    approximate by NEB's own statement, so where two buffers are close
    the choice can turn on something this table does not know -- what
    is already on the bench, what the next step needs.
    """
    one, two = get(first), get(second)
    if one is None or two is None:
        return []
    pairs = []
    for buffer in BUFFERS:
        a, b = one.in_buffer(buffer), two.in_buffer(buffer)
        if a is not None and b is not None:
            pairs.append((a, b))
    pairs.sort(key=lambda p: (min(p[0].percent, p[1].percent),
                              p[0].percent + p[1].percent), reverse=True)
    return pairs
