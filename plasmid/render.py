"""Plasmid map rendering to SVG.

Conventions follow what molecular biologists already read without being
taught: position 1 at twelve o'clock, coordinates increasing clockwise,
features as arrows pointing in the direction of transcription, and cut sites
labelled outside the circle with leader lines.

SVG is the output format because it is resolution independent (a map goes
into a thesis at any size), it is text (so it diffs and tests), and every
desktop shell can display it without an extra dependency.

Three things separate a readable map from an amateur one, and all three are
handled here rather than left to the user:

*Tracks.*  Overlapping features are assigned to concentric rings by greedy
interval colouring, so a CDS nested inside a larger annotation stays visible
instead of being painted over.

*Label rows.*  Every outside label -- cut site or short feature -- goes on
the side of the map its anchor is on, in a row of its own, in the order the
anchors come round the circle.  One row each means no two names can touch;
keeping the order, along a convex outline that the leaders stay inside and
the names stay outside, means no leader crosses another or runs through a
name.  The rows are moved off their anchors by the least total amount.

*Names on their feature.*  A feature wide enough to hold its own name gets
it set along the arc with ``textPath``, inside the band, in whichever ink
reads against the fill.  A feature too narrow for that is sent to the label
rows instead of having its name spill over its neighbours.

Geometry is built around an origin at (0, 0) and the viewBox is computed
from the finished label boxes, so the canvas always fits the map -- long
enzyme names cannot run off the edge.
"""

from __future__ import annotations

import html
import math
from dataclasses import dataclass

from .digest import Site, unique_cutters
from .features import Feature, Record
from .seq import reverse_complement

# A muted, print-safe palette.  Distinct in hue and in lightness, so the map
# survives greyscale printing and the common forms of colour blindness.
STYLE_COLORS: dict[str, str] = {
    "cds": "#4a7fb5",
    "regulatory": "#d98f3c",
    "origin": "#6aa84f",
    "primer": "#1f6fd6",
    "rna": "#3c9aa0",
    "tag": "#c05a5a",
    "misc": "#9aa0a6",
}

# What a primer pair makes. The same blue as the primer arrows, on
# purpose: an amplicon is not a part of the molecule, it is what those
# two reagents produce, and giving it a colour of its own would put a
# third thing on a map that already has features in six.
AMPLICON = "#1f6fd6"
# A primer base that does not pair with the one under it. Red against
# the primer's own blue, because at this zoom the question is not
# "where is the primer" but "does it fit here", and one base is the
# whole answer.
PRIMER_OFF = "#c0392b"

BACKBONE = "#333333"
# The selection, drawn on the map as well as in the sequence view.
# Without it the two views disagree about what is selected, and
# the map -- the view people navigate by -- is the one that is
# silent.
# Darker and more saturated than the accent it started as. At 0.3
# opacity over a 1.6px backbone the old one was a tint you had to look
# for, and a selection you have to look for is one you stop trusting
# the moment the map gets busy.
SELECTION = "#17513a"
#: Behind the bases of whatever is pointed at on a zoomed linear map, and
#: the line an enzyme cuts along. Neither is a colour the map uses already.
GLOW = "#ffd54a"
CUT = "#c0392b"
TICK = "#9aa0a6"
LEADER = "#aeb3b8"
#: Stands in for a feature colour too close to white to see.
PALE = "#c9ced6"
#: Predicted reading frames, by how much there is to believe them. Drawn
#: in one muted hue rather than in the feature palette: an ORF is an
#: inference, and anything on a map that looks like an annotation gets
#: read as one.
# Darker than they were. Six lanes inside the backbone had to whisper
# or they drowned the map; one ring outside has room to be read, and at
# the old weight the arrows looked like smudges on the paper.
# One colour each, so two arrows near each other read as two things
# and not one broken one. Deeper and less saturated than STYLE_COLORS
# above: a prediction drawn in the annotation's own palette gets read
# as annotation, which is the one mistake this feature must not
# invite, and keeping the two families apart is what stops it.
ORF_COLOURS = (
    "#2f5d8a", "#8a5a2f", "#3f7a3f", "#6b4a8a",
    "#2f7a7a", "#8a3f4f", "#5a5f6b", "#7a6a2f",
)
# Colour says which ORF now, so confidence moves to weight. It stays
# visible at its faintest: "weak evidence" is not "ignore this".
ORF_ALPHA = {"high": 1.0, "medium": 0.78, "low": 0.58}
TEXT = "#1a1a1a"
SUBTLE = "#777777"

TAU = 2 * math.pi


@dataclass
class MapStyle:
    backbone_radius: float = 210.0
    feature_thickness: float = 23.0
    track_gap: float = 3.5
    font_family: str = "Helvetica, Arial, sans-serif"
    label_font_size: float = 12.0
    feature_font_size: float = 11.0
    title_font_size: float = 19.0
    tick_font_size: float = 9.0
    #: Radial gap between the outermost feature track and the label outline.
    leader_length: float = 36.0
    #: How far the outline may grow, as a multiple of its resting radius, to
    #: keep the leaders of a crowded map from cutting back across the circle.
    max_outline_growth: float = 1.6
    #: Gap between the end of a leader and the first glyph of its text.
    label_pad: float = 5.0
    #: Length of the horizontal run the text sits on at the end of a leader.
    label_shoulder: float = 9.0
    margin: float = 16.0
    #: Row pitch for outside labels: a line of text and a hair of air.
    min_label_gap: float = 15.5
    #: How far out a label's tip must be, as a share of the map's own
    #: radius, before it joins its side's column rather than sitting
    #: over the top or bottom of the map.  Measured against the circle
    #: rather than the outline the labels sit on, because the question
    #: is whether the name is beside the drawing or above it, and the
    #: outline grows when the labels are crowded.  One half is sin 30
    #: degrees: the band within thirty degrees of twelve and of six
    #: o'clock goes above and below, and the other two thirds of the
    #: circle goes into the columns.
    pole_fraction: float = 0.5
    #: A feature gets its name set along its own arc only if the arc is this
    #: much longer than the text; otherwise the name goes in the label rows.
    inline_label_min_fraction: float = 0.03
    #: Average glyph width as a fraction of font size, for sizing text boxes.
    glyph_width_ratio: float = 0.58
    #: Predicted reading frames ride a single thin ring just inside the
    #: backbone -- one line, not the six frame lanes they started as,
    #: which charged the whole middle of the map to show at a glance
    #: that two ORFs shared a frame.  The frame is on every arrow, a
    #: hover away.  Inside rather than outside, because a prediction
    #: drawn among the curated annotation gets read as curated.
    orf_thickness: float = 3.0
    #: Across the arrowhead, which has to be wider than the shaft or
    #: there is no arrow -- only a line that gets thinner.
    orf_head_width: float = 9.0
    #: Between stacked rings, when ORFs overlap and the one underneath
    #: has to shift inwards. Measured head to head, the widest part.
    orf_lane_gap: float = 3.0
    #: Clear space between the innermost feature edge and the ring.
    orf_inset: float = 10.0
    #: Primers are straight arrows. Twenty bases of a plasmid is a speck, so
    #: an arrow is never drawn shorter than this, about its true middle.
    primer_min_length: float = 18.0
    primer_shaft: float = 3.0
    primer_head: float = 9.0
    #: Between rings of primers on the circular map.
    primer_pitch: float = 12.0
    #: The amplicon bar: how thick, how far clear of everything else,
    #: and how far its end ticks reach either side of it.
    amplicon_width: float = 7.0
    amplicon_gap: float = 9.0
    amplicon_cap: float = 5.0
    #: The linear map spells out the bases once each has this many pixels:
    #: any less and neighbouring letters touch.
    min_base_width: float = 7.0
    base_font_size: float = 12.0
    #: The selected span, as a band under everything on the backbone.
    #:
    #: Wider than the inner feature track, deliberately. Centred on the
    #: backbone and narrower than ``feature_thickness`` it vanished the
    #: moment a feature sat on it, which on a real plasmid is most of
    #: the way round -- you saw the selection in the gaps and nowhere
    #: else. Wider, it reads as a wash behind the annotation, which is
    #: what a highlight should look like, and its two ends are visible
    #: whatever they land on.
    selection_width: float = 31.0
    #: The same band on the linear map, which needs less of it. There
    #: the features are in rows below the axis rather than on it, so
    #: nothing has to be cleared; at the circle's width it swallowed
    #: the base numbers printed under the axis.
    axis_selection_width: float = 15.0
    selection_opacity: float = 0.7
    #: A caret is a position, so it is drawn across the backbone rather
    #: than along it, and long enough to find.
    caret_reach: float = 10.0
    caret_width: float = 2.6


def _esc(text: str) -> str:
    return html.escape(text, quote=True)


def _text_width(text: str, font_size: float, ratio: float) -> float:
    return len(text) * font_size * ratio


#: Methylation verdicts at which the enzyme does not cut.  Drawn struck
#: through rather than dropped: a reader who can see the site in the
#: sequence needs to be told why it is not a site here, and an absence
#: tells them nothing.
_STRUCK = frozenset({"blocked", "needs-methylation", "unsure"})


def _is_struck(mark: str) -> bool:
    return mark in _STRUCK


def _site_text(name: str, position: int, mark: str) -> str:
    """The label for a cut site, carrying its methylation state.

    The strikethrough says "not here" but not why, and a map read on paper
    or pasted into a slide has no dialog to open, so the system responsible
    is spelled out next to the name.
    """
    base = f"{name} ({position})"
    if mark in ("", "cuts"):
        return base
    if mark == "needs-methylation":
        return f"{base} - unmethylated"
    if mark == "impaired":
        return f"{base} - partial"
    if mark == "unsure":
        return f"{base} - uncertain"
    return f"{base} - methylated"


def _lightness(fill: str) -> float | None:
    """0 (black) to 255 (white), or None for anything but a hex colour."""
    code = fill.lstrip("#")
    if len(code) == 3:
        code = "".join(ch * 2 for ch in code)
    if len(code) != 6:
        return None
    try:
        r, g, b = (int(code[i:i + 2], 16) for i in (0, 2, 4))
    except ValueError:
        return None
    return 0.299 * r + 0.587 * g + 0.114 * b


def _ink_for(fill: str) -> str:
    """Black or white, whichever reads against this fill colour."""
    light = _lightness(fill)
    return TEXT if light is None or light > 150 else "#ffffff"


def feature_colors(feature: Feature) -> tuple[str, str]:
    """A feature's fill, and the ink that reads against it.

    Some files colour promoters and terminators white.  Here that is
    white on white: the feature vanishes, takes the stretch of backbone
    under it along, and leaves its leader pointing at nothing.  Those are
    drawn in a pale grey; the record keeps the colour it came with.
    """
    fill = feature.color or STYLE_COLORS.get(feature.style, STYLE_COLORS["misc"])
    if (_lightness(fill) or 0) > 240:
        fill = PALE
    return fill, _ink_for(fill)


@dataclass
class _Label:
    """One outside label, with the box the layout pass reserves for it."""

    pos: int
    text: str
    anchor_radius: float
    subtle: bool = False
    #: Index of the feature this names, or -1 for a cut site.
    feature: int = -1
    #: For a cut site: the enzyme's name and where it cuts. Carried into
    #: the SVG so the page can open the enzyme without having to parse
    #: the label text back apart -- "AlwNI (1,204)" is for reading, not
    #: for a program to take positions out of.
    enzyme: str = ""
    site_position: int = -1
    #: For a cut site: what host methylation does to it. Empty or "cuts"
    #: means the enzyme cuts here; "blocked", "impaired", "unsure" and
    #: "needs-methylation" each get their own treatment, because a name
    #: printed plainly is a promise that the enzyme will cut there.
    methylation: str = ""
    #: What this label names, as :func:`_key` spells it. The shape, this
    #: name and the leader between them all carry it, so the page can
    #: light the three together without working out which names which.
    #: Last, and defaulted, because callers build these positionally.
    key: str = ""
    # -- filled in by the layout pass ---------------------------------
    angle: float = 0.0      # of the leader's tip, clockwise from the top
    side: int = 1
    width: float = 0.0
    x: float = 0.0          # where the text is anchored
    y: float = 0.0
    #: True for a label over the top or bottom of the map rather than
    #: in one of the side columns: it keeps the x its own leader
    #: reached instead of being squared up with the rest.
    polar: bool = False
    tip_x: float = 0.0      # where the leader meets the label
    tip_y: float = 0.0
    x0: float = 0.0         # text box
    x1: float = 0.0
    y0: float = 0.0
    y1: float = 0.0


def _key(kind: str, index: int) -> str:
    """Name one thing on the map: f1 a feature, s1 a site, o1 an ORF."""
    return f"{kind}{index}"


def _spread(wanted: list[float], pitch: float) -> list[float]:
    """Positions at least ``pitch`` apart, in order, nearest to ``wanted``.

    Least-squares, by pooling: a run that is too tight becomes a block
    centred on the mean of where its members wanted to be, and blocks that
    then touch are merged.  Exact in one pass, so unlike pushing neighbours
    apart until they settle there is no crowding at which it gives up.
    """
    blocks: list[list[float]] = []          # [sum of offsets, count]
    for i, want in enumerate(wanted):
        blocks.append([want - i * pitch, 1])
        while (len(blocks) > 1
               and blocks[-2][0] / blocks[-2][1] >= blocks[-1][0] / blocks[-1][1]):
            total, count = blocks.pop()
            blocks[-1][0] += total
            blocks[-1][1] += count
    out: list[float] = []
    for total, count in blocks:
        for _ in range(int(count)):
            out.append(total / count + len(out) * pitch)
    return out


def _cross(a, b) -> bool:
    """Whether two segments, each a pair of points, properly cross."""
    def turn(p, q, r) -> float:
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
    return (turn(*a, b[0]) * turn(*a, b[1]) < 0
            and turn(*b, a[0]) * turn(*b, a[1]) < 0)


def _orf_facts(orf, ev, n: int) -> str:
    """What the hover card reads, written onto the arrow itself.

    On the arrow rather than fetched again: a card built from a second
    call is a card that can disagree with the mark it describes, and
    the reasons are already in hand by the time this is drawn.

    Takes the verdict or the whole assessment, so a caller holding
    only a confidence string still gets a usable arrow.
    """
    confidence = getattr(ev, "confidence", ev)
    reasons = "; ".join(getattr(ev, "reasons", ()) or ())
    length = (orf.end - orf.start) % n or n
    return (
        f'data-confidence="{confidence}" '
        f'data-aa="{orf.aa_length}" data-bp="{length}" '
        f'data-from="{orf.start % n + 1}" '
        f'data-to="{orf.end % n or n}" '
        f'data-strand="{"forward" if orf.strand == 1 else "reverse"}" '
        f'data-frame="{orf.frame + 1}" '
        f'data-start-codon="{_esc(orf.start_codon)}" '
        f'data-stop-codon="{_esc(orf.stop_codon or "")}" '
        f'data-why="{_esc(reasons)}" '
    )


def _orf_label(orf, ev) -> str:
    """The accessible name, which is the card in one line."""
    confidence = getattr(ev, "confidence", ev)
    return (f"{orf.aa_length} aa, "
            f"{'forward' if orf.strand == 1 else 'reverse'} frame "
            f"{orf.frame + 1}, {confidence} confidence")


def _primer_arrow(length: float, strand: int, st: MapStyle) -> list[tuple[float, float]]:
    """Outline of a straight arrow centred on (0, 0), pointing 5' to 3'.

    One of no known strand gets no head, rather than a direction made up.
    """
    half, shaft, wing = length / 2, st.primer_shaft / 2, st.primer_head / 2
    if strand == 0:
        return [(-half, -shaft), (half, -shaft), (half, shaft), (-half, shaft)]
    neck = half - min(st.primer_head, length / 2)
    points = [(-half, -shaft), (neck, -shaft), (neck, -wing), (half, 0.0),
              (neck, wing), (neck, shaft), (-half, shaft)]
    return [(px * strand, py) for px, py in points]


def _polygon(points) -> str:
    return "M " + " L ".join(f"{px:.2f} {py:.2f}" for px, py in points) + " Z"


def assign_tracks(features: list[Feature], n: int, pad: int = 0) -> dict[int, int]:
    """Assign each feature to a concentric track so none overlaps on a ring.

    Greedy interval colouring: features are taken largest first and each goes
    on the innermost ring where it does not collide.  Largest-first keeps the
    big backbone annotations on the inner ring, where readers expect them,
    and pushes the small nested ones outward.

    Returns a mapping from ``id(feature)`` to track index.  Identity is used
    as the key because two features can legitimately be equal in value --
    duplicate annotations do occur in real GenBank files.
    """
    def intervals(f: Feature) -> list[tuple[int, int]]:
        start, end = f.start % n, f.end % n
        # start == end (0..n included, once reduced modulo n) is drawn by
        # _feature_path as the full circle, so it has to collide as one:
        # read as empty it would be painted over every feature on its ring.
        if (end - start) % n + 2 * pad >= n or start == end:
            return [(0, n)]
        lo = (start - pad) % n
        hi = (end + pad) % n
        if lo <= hi:
            return [(lo, hi)]
        return [(lo, n), (0, hi)]      # wraps the origin

    def collides(a: Feature, b: Feature) -> bool:
        return any(
            x0 < y1 and y0 < x1
            for x0, x1 in intervals(a)
            for y0, y1 in intervals(b)
        )

    tracks: list[list[Feature]] = []
    placement: dict[int, int] = {}
    for feat in sorted(features, key=lambda f: -((f.end - f.start) % n or n)):
        for t, members in enumerate(tracks):
            if not any(collides(feat, other) for other in members):
                members.append(feat)
                placement[id(feat)] = t
                break
        else:
            tracks.append([feat])
            placement[id(feat)] = len(tracks) - 1
    return placement


class CircularMap:
    """Render a circular record as an SVG plasmid map."""

    def __init__(
        self,
        record: Record,
        style: MapStyle | None = None,
        rotation: float = 0.0,
    ) -> None:
        """``rotation`` turns the whole map, in degrees clockwise.

        It is a property of the view, not of the molecule: coordinates,
        the origin and every number on the map are untouched, so turning
        a feature to the top cannot quietly renumber somebody's plasmid.
        Because all the geometry here derives from :meth:`theta`, adding
        the offset there turns the backbone, the features, the ticks and
        the label rows together -- and the labels are then laid out
        afresh for the new angles rather than being spun with the
        picture, so they stay horizontal and still do not collide.
        """
        if not record.seq.circular:
            raise ValueError("CircularMap needs a circular record; use a linear map")
        self.record = record
        self.st = style or MapStyle()
        self.rotation = math.radians(rotation)
        self.n = len(record.seq)
        # No padding: a feature leaves the backbone only when it shares
        # bases with one already there.  Padding sends neighbours that do
        # not overlap -- the promoter, operator, RBS and tags of an
        # expression cassette -- up a staircase of rings off the molecule.
        # Primers ride rings of their own beyond the features: they are
        # reagents, not parts of the molecule.
        shown = record.shown_features()
        primers = [f for f in shown if f.style == "primer"]
        self.tracks = assign_tracks(
            [f for f in shown if f.style != "primer"], self.n)
        # Room for the length each is drawn at, not only its bases.
        drawn = self.st.primer_min_length / (TAU * self.st.backbone_radius)
        self.primer_rings = assign_tracks(
            primers, self.n, pad=max(1, round(self.n * drawn / 2)))
        self.track_count = (max(self.tracks.values()) + 1) if self.tracks else 1
        #: Set while rendering a map that carries reading frames, so the
        #: canvas and the label leaders allow for the ring they ride.
        self._drawing_orfs = False
        #: How far each piece of a cut molecule is pushed out from the
        #: centre, set while rendering a digest. The canvas has to
        #: allow for it or the outermost piece is clipped.
        self._explode = 0.0
        #: The span a primer pair amplifies, set while rendering it.
        #: Held on the instance because the canvas has to allow for
        #: the bar, and the canvas is worked out before the drawing.
        self._amplicon: tuple[int, int] | None = None
        #: How many rings deep the frames went, so the tick numbers
        #: clear the innermost one rather than the outermost.
        self._orf_depth = 0

    # -- geometry (origin at 0,0) ---------------------------------------

    def theta(self, pos: int) -> float:
        """Angle in radians, clockwise from twelve o'clock."""
        return TAU * (pos % self.n) / self.n + self.rotation

    def point(self, pos: int, radius: float) -> tuple[float, float]:
        return self.polar(self.theta(pos), radius)

    @staticmethod
    def polar(angle: float, radius: float) -> tuple[float, float]:
        return (radius * math.sin(angle), -radius * math.cos(angle))

    def track_radius(self, feature: Feature) -> float:
        ring = self.primer_rings.get(id(feature))
        if ring is not None:
            return self.feature_outer_radius + (ring + 0.75) * self.st.primer_pitch
        t = self.tracks.get(id(feature), 0)
        return self.st.backbone_radius + t * (self.st.feature_thickness + self.st.track_gap)

    @property
    def ring_edge(self) -> float:
        """Past the features and any rings of primers beyond them."""
        rings = 1 + max(self.primer_rings.values(), default=-1)
        return self.feature_outer_radius + self._explode + (
            (rings + 0.25) * self.st.primer_pitch if rings else 0.0)

    @property
    def outer_radius(self) -> float:
        """The edge of the drawing, which the labels are placed beyond.

        The reading-frame ring is inside the backbone, so it never
        pushes this out.  Primers, outside the features, do -- and so
        does an amplicon, which rides beyond them.
        """
        return self.ring_edge + (
            self.st.amplicon_gap + self.st.amplicon_width
            if self._amplicon else 0.0)

    def _amplicon_arc(self) -> str:
        """What the pair makes, as a bar outside everything else.

        Not the selection band. That lies on the backbone, where the
        features are, and an amplicon spanning a gene is then four
        pixels of edge showing round a block of colour -- which is
        fine for "this is selected" and useless for the one thing
        this panel is about. Out here nothing covers it, and it sits
        beside the two arrows that produce it.

        The ends get short radial ticks, because a bar that simply
        stops reads as a bar that ran out of room.
        """
        if self._amplicon is None:
            return ""
        start, end = self._amplicon
        n = self.n
        if not (0 <= start <= n and 0 <= end <= n) or start == end:
            return ""
        st = self.st
        r = self.ring_edge + st.amplicon_gap + st.amplicon_width / 2
        extent = (end - start) % n or n
        large = 1 if extent > n / 2 else 0
        p1, p2 = self.point(start, r), self.point(end, r)
        parts = [f'<path class="amplicon" fill="none" stroke="{AMPLICON}" '
                 f'stroke-width="{st.amplicon_width:g}" stroke-opacity="0.75" '
                 f'stroke-linecap="butt" '
                 f'd="M {p1[0]:.2f} {p1[1]:.2f} '
                 f'A {r:.2f} {r:.2f} 0 {large} 1 {p2[0]:.2f} {p2[1]:.2f}"/>']
        cap = st.amplicon_cap
        for at in (start, end):
            inner = self.point(at, r - st.amplicon_width / 2 - cap)
            outer = self.point(at, r + st.amplicon_width / 2 + cap)
            parts.append(
                f'<line class="amplicon-end" x1="{inner[0]:.2f}" '
                f'y1="{inner[1]:.2f}" x2="{outer[0]:.2f}" y2="{outer[1]:.2f}" '
                f'stroke="{AMPLICON}" stroke-width="2"/>')
        return "".join(parts)

    def _arc_flags(self, start: int, end: int) -> tuple[int, int]:
        extent = (end - start) % self.n
        return (1 if extent > self.n / 2 else 0, 1)

    def _selection_arc(self, selection: tuple[int, int] | None) -> str:
        """The selected span, thickened onto the backbone.

        An empty selection -- a caret, where start == end -- is drawn as
        a tick rather than as nothing, because "the cursor is here" is
        exactly what somebody looking at the map wants to know.  A whole
        molecule cannot be told from an empty one in this coordinate
        system, which is a limitation of Span recorded in seq.py; the
        caller resolves it, not this method.
        """
        if selection is None:
            return ""
        start, end = selection
        n = self.n
        if not (0 <= start <= n and 0 <= end <= n):
            return ""
        st = self.st
        r = st.backbone_radius
        if start == end:
            reach = st.caret_reach
            inner = self.point(start, r - reach)
            outer = self.point(start, r + reach)
            return (f'<line class="selection-caret" x1="{inner[0]:.2f}" '
                    f'y1="{inner[1]:.2f}" x2="{outer[0]:.2f}" y2="{outer[1]:.2f}" '
                    f'stroke="{SELECTION}" stroke-width="{st.caret_width}"/>')
        extent = (end - start) % n or n
        large = 1 if extent > n / 2 else 0
        p1, p2 = self.point(start, r), self.point(end, r)
        return (f'<path class="selection" fill="none" stroke="{SELECTION}" '
                f'stroke-width="{st.selection_width:g}" '
                f'stroke-opacity="{st.selection_opacity:g}" stroke-linecap="butt" '
                f'd="M {p1[0]:.2f} {p1[1]:.2f} '
                f'A {r:.2f} {r:.2f} 0 {large} 1 {p2[0]:.2f} {p2[1]:.2f}"/>')

    # -- feature arrows -------------------------------------------------

    # -- predicted reading frames ---------------------------------------

    @property
    def feature_outer_radius(self) -> float:
        """Where the outermost feature track ends."""
        st = self.st
        last = (self.track_count - 1) * (st.feature_thickness + st.track_gap)
        return st.backbone_radius + last + st.feature_thickness / 2

    def orf_lane_radius(self, lane: int) -> float:
        """Mid-radius of one ring of the stack, counting inwards.

        Spaced head to head, not shaft to shaft: the arrowhead is the
        widest part, and two heads that meet are what a reader sees as
        a single mark.
        """
        st = self.st
        step = st.orf_head_width + st.orf_lane_gap
        return self.orf_ring_radius - lane * step

    @property
    def orf_ring_radius(self) -> float:
        """Mid-radius of the single ring the reading frames ride.

        Measured from the inner edge of the feature tracks, not from
        the backbone line: a feature on track 0 reaches half its own
        thickness inside the backbone, and a ring set from the line
        alone is drawn underneath it.
        """
        st = self.st
        return (st.backbone_radius - st.feature_thickness / 2
                - st.orf_inset - st.orf_thickness / 2)

    def _orf_path(self, orf, radius: float) -> str:
        """A thin shaft with a proper arrowhead at the 3' end.

        The head is wider than the shaft and has a length of its own.
        Tapering the shaft to a point instead -- which is what this
        did at first -- gives no arrow at all: at a few units thick it
        reads as a scratch, and the direction, which is the whole
        reason the mark is an arrow, is lost.

        The head keeps its width when the ORF is too short to give it
        a full length, so a 150 bp prediction still points somewhere.
        """
        st = self.st
        shaft = st.orf_thickness
        wing = st.orf_head_width
        r_out, r_in = radius + shaft / 2, radius - shaft / 2
        r_wing_out, r_wing_in = radius + wing / 2, radius - wing / 2

        start, end = orf.start % self.n, orf.end % self.n
        extent = (end - start) % self.n or self.n
        # Long enough to read as a head, never more than half the ORF.
        head = min(max(self.n * 0.009, 1), extent / 2)

        if orf.strand == -1:
            tip_pos, neck, tail = start, (start + head) % self.n, end
        else:
            tip_pos, neck, tail = end, (end - head) % self.n, start

        tip = self.point(tip_pos, radius)
        wing_out = self.point(neck, r_wing_out)
        wing_in = self.point(neck, r_wing_in)
        neck_out, neck_in = self.point(neck, r_out), self.point(neck, r_in)
        tail_out, tail_in = self.point(tail, r_out), self.point(tail, r_in)
        la, sw = self._arc_flags(*((neck, tail) if orf.strand == -1
                                   else (tail, neck)))

        if orf.strand == -1:
            # Tip, out through the wing, along the shaft and back.
            return (
                f"M {tip[0]:.2f} {tip[1]:.2f} "
                f"L {wing_out[0]:.2f} {wing_out[1]:.2f} "
                f"L {neck_out[0]:.2f} {neck_out[1]:.2f} "
                f"A {r_out:.2f} {r_out:.2f} 0 {la} {sw} "
                f"{tail_out[0]:.2f} {tail_out[1]:.2f} "
                f"L {tail_in[0]:.2f} {tail_in[1]:.2f} "
                f"A {r_in:.2f} {r_in:.2f} 0 {la} {1 - sw} "
                f"{neck_in[0]:.2f} {neck_in[1]:.2f} "
                f"L {wing_in[0]:.2f} {wing_in[1]:.2f} Z"
            )
        return (
            f"M {tail_out[0]:.2f} {tail_out[1]:.2f} "
            f"A {r_out:.2f} {r_out:.2f} 0 {la} {sw} "
            f"{neck_out[0]:.2f} {neck_out[1]:.2f} "
            f"L {wing_out[0]:.2f} {wing_out[1]:.2f} "
            f"L {tip[0]:.2f} {tip[1]:.2f} "
            f"L {wing_in[0]:.2f} {wing_in[1]:.2f} "
            f"L {neck_in[0]:.2f} {neck_in[1]:.2f} "
            f"A {r_in:.2f} {r_in:.2f} 0 {la} {1 - sw} "
            f"{tail_in[0]:.2f} {tail_in[1]:.2f} Z"
        )

    def _orf_lanes(self, orfs) -> list[str]:
        """Draw the predicted frames, stacking them when they collide.

        ``orfs`` is a sequence of ``(orf, confidence)``.  The faint
        ring behind them is what makes "nothing here" legible as
        nothing rather than as a ring that failed to draw.

        One ring where the ORFs allow it.  Two that overlap cannot
        share it -- drawn on one line they read as a single broken
        arrow -- so the shorter one steps inwards onto a ring of its
        own.  Largest first, so the long frames keep the outer ring
        where the eye starts.

        Each gets its own colour for the same reason: two arrows that
        meet end to end are two things, and one ink makes them look
        like one.  Confidence moves to weight, which still leaves it
        readable at its faintest.
        """
        if not orfs:
            self._orf_depth = 0
            return []

        # A little padding, in bases, so two arrows that merely touch
        # still get rings of their own: abutting heads read as one
        # long arrow, which is the thing being avoided.
        pad = max(1, round(self.n * 0.004))
        lanes = assign_tracks([o for o, _ in orfs], self.n, pad=pad)
        self._orf_depth = max(lanes.values()) if lanes else 0

        body = ['<g class="orf-lanes">']
        # Only the outer ring gets a rule. The inner ones exist only
        # where something sits on them, so a rule there would draw a
        # lane that is not a lane.
        body.append(
            f'<circle class="orf-lane" cx="0" cy="0" '
            f'r="{self.orf_ring_radius:.2f}" fill="none" stroke="{TICK}" '
            f'stroke-width="0.4" stroke-dasharray="1 4" opacity="0.5"/>'
        )
        for index, (orf, ev) in enumerate(orfs):
            confidence = getattr(ev, "confidence", ev)
            lane = lanes.get(id(orf), 0)
            ink = ORF_COLOURS[index % len(ORF_COLOURS)]
            alpha = ORF_ALPHA.get(confidence, ORF_ALPHA["low"])
            # Focusable and named: the card is the only place these
            # details live now, and reaching it by pointer alone would
            # put them out of reach of anyone navigating by keyboard.
            body.append(
                f'<path class="orf" data-orf="{index}" data-lane="{lane}" '
                f'data-hl="{_key("o", index)}" '
                f'{_orf_facts(orf, ev, self.n)}'
                f'tabindex="0" role="img" '
                f'aria-label="{_esc(_orf_label(orf, ev))}" '
                f'd="{self._orf_path(orf, self.orf_lane_radius(lane))}" '
                f'fill="{ink}" opacity="{alpha:g}"></path>'
            )
        body.append("</g>")
        return body

    def _primer_path(self, feature: Feature) -> str:
        """A straight arrow lying along the ring at the primer's middle."""
        length = feature.length(self.record.seq)
        r = self.track_radius(feature)
        angle = self.theta(feature.start + length / 2)
        drawn = max(self.st.primer_min_length, r * TAU * length / self.n)
        cx, cy = self.polar(angle, r)
        cos, sin = math.cos(angle), math.sin(angle)
        return _polygon((cx + px * cos - py * sin, cy + px * sin + py * cos)
                        for px, py in _primer_arrow(drawn, feature.strand, self.st))

    def _feature_path(self, feature: Feature) -> str:
        """An annular sector with an arrowhead at the 3' end."""
        if id(feature) in self.primer_rings:
            return self._primer_path(feature)
        st = self.st
        r_mid = self.track_radius(feature)
        r_out = r_mid + st.feature_thickness / 2
        r_in = r_mid - st.feature_thickness / 2

        start, end = feature.start % self.n, feature.end % self.n
        extent_bp = (end - start) % self.n or self.n

        # The arrowhead takes a fixed angular bite, but never more than a
        # third of a short feature, or it swallows the body and the direction
        # becomes ambiguous.
        head_bp = min(max(self.n * 0.013, 1), extent_bp / 3)

        if feature.strand == 0:
            a, b = start, end
            la, sw = self._arc_flags(a, b)
            o1, o2 = self.point(a, r_out), self.point(b, r_out)
            i2, i1 = self.point(b, r_in), self.point(a, r_in)
            return (
                f"M {o1[0]:.2f} {o1[1]:.2f} "
                f"A {r_out:.2f} {r_out:.2f} 0 {la} {sw} {o2[0]:.2f} {o2[1]:.2f} "
                f"L {i2[0]:.2f} {i2[1]:.2f} "
                f"A {r_in:.2f} {r_in:.2f} 0 {la} {1-sw} {i1[0]:.2f} {i1[1]:.2f} Z"
            )

        if feature.strand == -1:
            tip_pos = start
            body_a, body_b = (start + head_bp) % self.n, end
        else:
            tip_pos = end
            body_a, body_b = start, (end - head_bp) % self.n

        tip = self.point(tip_pos, r_mid)
        la, sw = self._arc_flags(body_a, body_b)
        o1, o2 = self.point(body_a, r_out), self.point(body_b, r_out)
        i2, i1 = self.point(body_b, r_in), self.point(body_a, r_in)

        if feature.strand == -1:
            return (
                f"M {tip[0]:.2f} {tip[1]:.2f} "
                f"L {o1[0]:.2f} {o1[1]:.2f} "
                f"A {r_out:.2f} {r_out:.2f} 0 {la} {sw} {o2[0]:.2f} {o2[1]:.2f} "
                f"L {i2[0]:.2f} {i2[1]:.2f} "
                f"A {r_in:.2f} {r_in:.2f} 0 {la} {1-sw} {i1[0]:.2f} {i1[1]:.2f} Z"
            )
        return (
            f"M {o1[0]:.2f} {o1[1]:.2f} "
            f"A {r_out:.2f} {r_out:.2f} 0 {la} {sw} {o2[0]:.2f} {o2[1]:.2f} "
            f"L {tip[0]:.2f} {tip[1]:.2f} "
            f"L {i2[0]:.2f} {i2[1]:.2f} "
            f"A {r_in:.2f} {r_in:.2f} 0 {la} {1-sw} {i1[0]:.2f} {i1[1]:.2f} Z"
        )

    # -- label layout ----------------------------------------------------

    @property
    def stub_radius(self) -> float:
        """Where leaders stop running radially: just clear of every track."""
        return self.outer_radius + 7

    def _place_side(self, seq: list[_Label], side: int, radius: float) -> bool:
        """Lay one side's labels out in rows against an outline ``radius`` wide.

        ``seq`` runs top to bottom.  Returns whether every leader stays
        outside the circle and clear of its neighbours; one that has to
        travel far round the map would otherwise take the short way.
        """
        st = self.st
        rows = _spread([-radius * math.cos(self.theta(lab.pos)) for lab in seq],
                       st.min_label_gap)
        # An ellipse, stretched at whichever end the rows run past the
        # circle.  It has to be convex -- that is what keeps the leaders,
        # inside it, off the names, outside it.
        top, bottom = max(radius, -rows[0]), max(radius, rows[-1])
        clear = True
        previous = None
        for lab, y in zip(seq, rows):
            reach = y / (bottom if y > 0 else top)
            lab.side = side
            # Never quite at the middle, where the two sides would meet.
            out = max(4.0, radius * math.sqrt(max(0.0, 1 - reach * reach)))
            lab.tip_x = side * out
            lab.tip_y = lab.y = y
            swing = math.atan2(out, -y)
            lab.angle = swing if side > 0 else TAU - swing
            lab.x = lab.tip_x + side * (st.label_shoulder + st.label_pad)

            sx, sy = self.point(lab.pos, self.stub_radius)
            dx, dy = lab.tip_x - sx, lab.tip_y - sy
            along = -(sx * dx + sy * dy) / ((dx * dx + dy * dy) or 1.0)
            along = min(max(along, 0.0), 1.0)
            nearest = math.hypot(sx + along * dx, sy + along * dy)
            run = ((sx, sy), (lab.tip_x, lab.tip_y))
            clear = (clear and nearest >= self.outer_radius
                     and not (previous and _cross(previous, run)))
            previous = run

        # One column per side.  Each label's own tip sits where the
        # outline put it, so left to themselves the names start at a
        # different x each and the column's inner edge comes out
        # ragged -- the thing that makes a figure look computed rather
        # than drawn.  Squaring them off costs only a longer horizontal
        # run on the leader, which already ends with one.
        #
        # Except at the poles.  A label near twelve or six o'clock has
        # its tip near the middle, because that is where the outline
        # is narrowest.  Pushed out to the column it trails a long
        # horizontal line past the whole drawing to reach text that
        # is nowhere near the thing it names.  Those are centred above
        # or below the map, over their own feature, which is both
        # shorter and where a reader looks for them.
        if seq:
            edge = max(lab.x * side for lab in seq)
            half = st.label_font_size * 0.62
            for lab in seq:
                if abs(lab.tip_x) >= self.outer_radius * st.pole_fraction:
                    lab.x = side * edge
                else:
                    # Over the pole, and still anchored to its side, so
                    # two neighbours there lean away from each other.
                    # Centring them on their own tips put both over the
                    # middle and printed one on top of the other.
                    lab.polar = True
                lab.y0, lab.y1 = lab.y - half, lab.y + half
                lab.x0, lab.x1 = sorted((lab.x, lab.x + side * lab.width))
        return clear

    def _place_labels(self, labels: list[_Label]) -> list[_Label]:
        """Give every label a row beside the map, clear of all the others.

        Returned in angular order, clockwise from twelve o'clock, each with
        its text box, its text anchor and the point its leader runs to.
        """
        st = self.st
        for lab in labels:
            lab.width = _text_width(lab.text, st.label_font_size, st.glyph_width_ratio)
        seq = sorted(labels, key=lambda la: self.theta(la.pos) % TAU)
        right = [la for la in seq if self.theta(la.pos) % TAU <= math.pi]
        left = [la for la in seq if self.theta(la.pos) % TAU > math.pi]

        rest = self.outer_radius + st.leader_length
        growth = 1.0
        while True:
            clear = [self._place_side(part, side, rest * growth)
                     for part, side in ((right, 1), (left[::-1], -1)) if part]
            if all(clear) or growth >= st.max_outline_growth:
                return seq
            growth += 0.05

    def _leader_path(self, lab: _Label) -> str:
        """Radial stub, straight run, then a short shoulder up to the text."""
        points = [
            self.point(lab.pos, lab.anchor_radius),
            self.point(lab.pos, self.stub_radius),
            (lab.tip_x, lab.tip_y),
            (lab.x - lab.side * 2, lab.y),
        ]
        head, *rest = points
        return (
            f"M {head[0]:.1f} {head[1]:.1f} "
            + " ".join(f"L {x:.1f} {y:.1f}" for x, y in rest)
        )

    # -- rendering ------------------------------------------------------

    def _piece_spans(self, cuts: list[int] | None) -> list[tuple[int, int]]:
        """The molecule's pieces as (start, end) in base coordinates.

        Empty when nothing cuts, and empty for a single cut too: one
        cut opens a circle without dividing it, so there is one piece
        and nothing to pull it away from.
        """
        if not cuts:
            return []
        at = sorted({c % self.n for c in cuts})
        if len(at) < 2:
            return []
        return [(at[i], at[(i + 1) % len(at)]) for i in range(len(at))]

    def _explode_distance(self, pieces: int) -> float:
        """How far to push each piece out from the centre.

        Enough to read as separate, never enough to make the molecule
        look like a different shape. Pieces move along their own
        bisector, so two pieces separate by twice this and twenty
        barely separate at all -- past a dozen the gaps at the cuts do
        the work and the offset is only clutter, so it stops.
        """
        if pieces < 2 or pieces > 12:
            return 0.0
        return 7.0 if pieces <= 4 else (5.0 if pieces <= 8 else 3.5)

    def _piece_shift(self, start: int, end: int) -> tuple[float, float]:
        """The offset for the piece running from ``start`` to ``end``."""
        extent = (end - start) % self.n or self.n
        mid = self.theta(start) + TAU * (extent / 2) / self.n
        return self.polar(mid, self._explode)

    def _piece_wedge(self, start: int, end: int) -> str:
        """A pie sector covering everything drawn within one piece.

        Cut at the cuts themselves rather than at the drawn gap, so
        the wedges tile the map with no seam: a feature running
        through a cut is torn along the cut line, which is where the
        enzyme tore it.
        """
        extent = (end - start) % self.n or self.n
        r = self.outer_radius + 80.0
        a0, a1 = self.theta(start), self.theta(end)
        p0, p1 = self.polar(a0, r), self.polar(a1, r)
        large = 1 if extent > self.n / 2 else 0
        return (f"M 0 0 L {p0[0]:.2f} {p0[1]:.2f} "
                f"A {r:.2f} {r:.2f} 0 {large} 1 {p1[0]:.2f} {p1[1]:.2f} Z")

    def _backbone(self, cuts: list[int] | None) -> list[str]:
        """The circle, drawn as arcs with a gap at every cut.

        A digest is easier to read as a broken ring than as an intact
        one with markers on it: the pieces you would run on a gel are
        the arcs, and where one ends the next begins. An intact circle
        with cut marks shows where the enzyme binds, which is not the
        same question.

        The gap is angular and fixed, so on a molecule with many cuts
        close together the pieces stay visibly separate rather than
        the gaps scaling away to nothing.
        """
        st = self.st
        r = st.backbone_radius
        whole = (f'<circle class="backbone" cx="0" cy="0" r="{r:.1f}" '
                 f'fill="none" stroke="{BACKBONE}" stroke-width="1.6"/>')
        if not cuts:
            return [whole]

        at = sorted({c % self.n for c in cuts})

        # The gap at a cut is sized from the arcs it separates, not
        # from a count. A fixed gap swallows a short fragment whole;
        # a gap that only scales with the number of cuts still does
        # when the cuts are unevenly spaced, which they usually are.
        def arc_angle(i: int) -> float:
            extent = (at[(i + 1) % len(at)] - at[i]) % self.n or self.n
            return TAU * extent / self.n

        if len(at) == 1:
            # One cut opens the ring without dividing it: a single arc
            # that starts and ends just either side of the cut.
            a0 = self.theta(at[0]) + 0.055
            a1 = self.theta(at[0]) - 0.055
            p0, p1 = self.polar(a0, r), self.polar(a1, r)
            return [f'<path class="backbone cut" fill="none" '
                    f'stroke="{BACKBONE}" stroke-width="1.6" stroke-linecap="round" '
                    f'd="M {p0[0]:.2f} {p0[1]:.2f} A {r:.2f} {r:.2f} 0 1 1 '
                    f'{p1[0]:.2f} {p1[1]:.2f}"/>']

        # Half-width of the gap at each cut: small enough not to eat
        # either of the two pieces meeting there.
        half = [min(0.055, 0.16 * min(arc_angle(i - 1), arc_angle(i)))
                for i in range(len(at))]

        arcs = []
        for i, start in enumerate(at):
            end = at[(i + 1) % len(at)]
            extent = (end - start) % self.n or self.n
            a0 = self.theta(start) + half[i]
            a1 = self.theta(end) - half[(i + 1) % len(at)]
            large = 1 if extent > self.n / 2 else 0
            p0, p1 = self.polar(a0, r), self.polar(a1, r)
            arcs.append(
                f'<path class="backbone cut" data-piece="{i}" fill="none" '
                f'stroke="{BACKBONE}" stroke-width="1.6" stroke-linecap="round" '
                f'd="M {p0[0]:.2f} {p0[1]:.2f} A {r:.2f} {r:.2f} 0 {large} 1 '
                f'{p1[0]:.2f} {p1[1]:.2f}"/>')
        return arcs

    def render(
        self,
        sites: list[Site] | None = None,
        show_ticks: bool = True,
        tick_count: int = 12,
        selection: tuple[int, int] | None = None,
        cuts: list[int] | None = None,
        methylation: list[str] | None = None,
        orfs: list[tuple] | None = None,
        amplicon: tuple[int, int] | None = None,
    ) -> str:
        """``selection`` is a half-open span in the molecule's own
        coordinates, ``start > end`` meaning it crosses the origin --
        the same convention as everywhere else, so a selection that
        wraps is drawn wrapping rather than inside out.

        ``amplicon`` is the span a primer pair produces, drawn as a bar
        beyond the primer rings.  It is recorded on the instance before
        anything else happens, because the canvas is sized from
        ``outer_radius`` and the bar is outside it.

        ``methylation`` runs parallel to ``sites`` and carries what host
        methylation does to each one.  A site the enzyme cannot cut is
        still drawn -- hiding it would leave the reader wondering why a
        site they can see in the sequence is missing from the map -- but
        struck through, so the map does not promise a cut that will not
        happen.

        ``orfs`` is a sequence of ``(orf, confidence)`` drawn on
        one thin ring just inside the backbone.  They are kept off the
        feature tracks on purpose: a prediction that sits among the
        curated annotation gets read as curated.
        """
        st = self.st
        rec = self.record
        if sites is None:
            sites = unique_cutters(rec.seq)

        # Set before anything reads outer_radius: the canvas and the
        # label leaders have to allow for the ring, and for the bar.
        self._drawing_orfs = bool(orfs)
        self._amplicon = amplicon
        # Likewise: a digest is drawn as its pieces, pulled a little
        # apart, and the outermost of them has to fit on the canvas.
        pieces = self._piece_spans(cuts)
        self._explode = self._explode_distance(len(pieces))

        body: list[str] = []
        defs: list[str] = []

        # -- backbone ---------------------------------------------------
        arcs = self._backbone(cuts)
        # Exploded, the arcs travel with the features of their own
        # piece, so they are held back and drawn in those groups.
        if not self._explode:
            body.extend(arcs)

        # -- what a primer pair makes, outside everything ---------------
        body.append(self._amplicon_arc())

        # -- predicted reading frames, on their ring inside -------------
        body.extend(self._orf_lanes(orfs or []))

        # -- selection, over the backbone and under everything else -----
        # On an exploded digest it travels with the piece it lies on,
        # or a highlighted fragment sits beside the fragment it names.
        arc = self._selection_arc(selection)
        if arc and self._explode and selection:
            first, last = selection
            extent = (last - first) % self.n or self.n
            mid = (first + extent // 2) % self.n
            for a_, b_ in pieces:
                if ((mid - a_) % self.n) < ((b_ - a_) % self.n or self.n):
                    dx, dy = self._piece_shift(a_, b_)
                    arc = (f'<g transform="translate({dx:.2f} {dy:.2f})">'
                           f'{arc}</g>')
                    break
        body.append(arc)

        # -- coordinate ticks, drawn inside the backbone ----------------
        if show_ticks:
            raw = self.n / max(tick_count, 1)
            step = max(100, int(round(raw / 100.0)) * 100)
            body.append(f'<g stroke="{TICK}" stroke-width="1">')
            pos = 0
            while pos < self.n:
                p1 = self.point(pos, st.backbone_radius - 5)
                p2 = self.point(pos, st.backbone_radius + 3)
                body.append(
                    f'<line x1="{p1[0]:.1f}" y1="{p1[1]:.1f}" '
                    f'x2="{p2[0]:.1f}" y2="{p2[1]:.1f}"/>'
                )
                pos += step
            body.append("</g>")
            # Numbers sit well inside the innermost feature ring; placing them
            # just under the backbone looks tidy on an empty map and then
            # disappears under the first feature drawn there.
            label_r = st.backbone_radius - st.feature_thickness / 2 - 13
            if orfs:
                # A number under an ORF arc is unreadable, and the
                # rings sit exactly where these would otherwise go.
                # Measured from the innermost ring actually used, not
                # the outer one, or a stacked arrow lands on a number.
                label_r = min(
                    label_r,
                    self.orf_lane_radius(self._orf_depth)
                    - st.orf_head_width / 2 - 11)
            pos = 0
            while pos < self.n:
                tx, ty = self.point(pos, label_r)
                body.append(
                    f'<text x="{tx:.1f}" y="{ty:.1f}" font-size="{st.tick_font_size}" '
                    f'fill="{TICK}" text-anchor="middle" '
                    f'dominant-baseline="middle">{pos if pos else 1}</text>'
                )
                pos += step

        # -- origin marker ----------------------------------------------
        # A wedge at position 1 so the reader can see where numbering starts
        # without hunting for the smallest tick label.
        r0 = st.backbone_radius
        tip = self.polar(self.rotation, r0 + 7)
        foot_a = self.polar(self.rotation - 5 / r0, r0 - 1)
        foot_b = self.polar(self.rotation + 5 / r0, r0 - 1)
        body.append(
            f'<path d="M {tip[0]:.1f} {tip[1]:.1f} '
            f'L {foot_a[0]:.1f} {foot_a[1]:.1f} '
            f'L {foot_b[0]:.1f} {foot_b[1]:.1f} Z" '
            f'fill="{BACKBONE}"><title>position 1</title></path>'
        )

        # Leaders go in here, underneath the features, once the labels have
        # been placed.  That is what lets every one of them start on the
        # molecule itself: where a feature covers the line the leader comes
        # out from behind it, arrowhead or not, and where nothing does it
        # is seen to touch.
        leaders_at = len(body)

        # -- features ---------------------------------------------------
        outside: list[_Label] = []
        inline: list[str] = []
        # Held apart from the rest of the drawing: on a cut molecule
        # each piece gets its own copy, clipped to its own wedge and
        # shifted out, so a feature the enzyme cut through is drawn in
        # two halves that travel with the two pieces it ended up on.
        features: list[str] = []
        # Index features by identity so each drawn path can name the feature
        # it came from.  An interactive viewer needs that back-reference;
        # a static SVG simply ignores the extra attribute.
        index_of = {id(f): i for i, f in enumerate(rec.shown_features())}
        for feat in rec.sorted_features():
            index = index_of.get(id(feat), -1)
            color, _ = feature_colors(feat)
            length = feat.length(rec.seq)
            title = _esc(
                f"{feat.display_label} - {feat.type}, {length} bp, "
                f"{'+' if feat.strand >= 0 else '-'} strand, "
                f"{feat.start + 1}..{feat.end}"
            )
            primer = id(feat) in self.primer_rings
            # As a number of feature tracks, which is how the unroll reads it.
            track = (round((self.track_radius(feat) - st.backbone_radius)
                           / (st.feature_thickness + st.track_gap), 3)
                     if primer else self.tracks.get(id(feat), 0))
            features.append(
                f'<path class="feature{" primer" if primer else ""}" '
                f'data-feature="{index}" data-track="{track}" '
                f'data-hl="{_key("f", index)}" '
                f'd="{self._feature_path(feat)}" fill="{color}" '
                f'fill-opacity="0.9" stroke="{color}" stroke-width="0.5">'
                f"<title>{title}</title></path>"
            )
            mid = (feat.start + length // 2) % self.n
            drawn = self._inline_label(feat, index, color, length, defs)
            if drawn:
                inline.append(drawn)
            else:
                outside.append(
                    _Label(
                        mid,
                        feat.display_label,
                        self.track_radius(feat),
                        feature=index,
                        key=_key("f", index),
                    )
                )
        if not self._explode:
            body.extend(features)
            body.extend(inline)
        else:
            for number, (first, last) in enumerate(pieces):
                dx, dy = self._piece_shift(first, last)
                defs.append(
                    f'<clipPath id="cut-piece-{number}">'
                    f'<path d="{self._piece_wedge(first, last)}"/></clipPath>')
                body.append(
                    f'<g class="piece" data-piece="{number}" '
                    f'data-from="{first}" data-to="{last}" '
                    f'transform="translate({dx:.2f} {dy:.2f})" '
                    f'clip-path="url(#cut-piece-{number})">')
                body.append(arcs[number])
                body.extend(features)
                body.extend(inline)
                body.append("</g>")

        # -- cut-site and short-feature labels --------------------------
        marks = list(methylation or [])
        marks += [""] * (len(sites) - len(marks))
        site_labels = [
            _Label(s.label_position(rec.seq),
                   _site_text(s.name, s.label_position(rec.seq) + 1, mark),
                   st.backbone_radius,
                   enzyme=s.name,
                   site_position=s.label_position(rec.seq),
                   methylation=mark,
                   key=_key("s", number))
            for number, (s, mark) in enumerate(zip(sites, marks))
        ]
        placed = self._place_labels(site_labels + outside)

        live = [lab for lab in placed if not _is_struck(lab.methylation)]
        dead = [lab for lab in placed if _is_struck(lab.methylation)]
        body[leaders_at:leaders_at] = [
            f'<g class="leaders" stroke="{LEADER}" stroke-width="0.9" '
            f'fill="none" stroke-linejoin="round">',
            *(f'<path class="leader" data-hl="{lab.key}" '
              f'd="{self._leader_path(lab)}"/>' for lab in live),
            "</g>",
            # A leader to a site that will not cut is dashed, so the eye
            # sorts the real sites from the dead ones before it reads a
            # single name.
            f'<g class="leaders blocked-leader" stroke="{PALE}" '
            f'stroke-width="0.9" stroke-dasharray="2 2.5" fill="none" '
            f'stroke-linejoin="round">',
            *(f'<path class="leader" data-hl="{lab.key}" '
              f'd="{self._leader_path(lab)}"/>' for lab in dead),
            "</g>",
        ]

        for lab in placed:
            anchor = "start" if lab.side > 0 else "end"
            if lab.feature >= 0:
                tag = (f' class="feature-label" data-feature="{lab.feature}"'
                       f' data-hl="{lab.key}"')
            elif lab.enzyme:
                tag = (f' class="site-label" data-enzyme="{_esc(lab.enzyme)}"'
                       f' data-site="{lab.site_position}"'
                       f' data-hl="{lab.key}"')
                if lab.methylation and lab.methylation != "cuts":
                    tag += f' data-methylation="{_esc(lab.methylation)}"'
            else:
                tag = ""
            struck = _is_struck(lab.methylation)
            extra = ' text-decoration="line-through"' if struck else ""
            if struck:
                fill = PALE
            elif lab.methylation == "impaired":
                fill = SUBTLE
            else:
                fill = SUBTLE if lab.subtle else TEXT
            body.append(
                f'<text{tag} x="{lab.x:.1f}" y="{lab.y:.1f}" '
                f'font-size="{st.label_font_size}" '
                f'fill="{fill}"{extra} '
                f'text-anchor="{anchor}" dominant-baseline="middle">'
                f"{_esc(lab.text)}</text>"
            )

        # -- centre caption ----------------------------------------------
        # Outside the group that turns, so the viewer can spin the molecule
        # and its annotation while the name stays put and upright.
        body.insert(0, '<g class="map-turns">')
        body.append("</g>")
        body.append(
            f'<text x="0" y="-8" font-size="{st.title_font_size}" fill="{TEXT}" '
            f'text-anchor="middle" font-weight="600">{_esc(rec.name)}</text>'
        )
        body.append(
            f'<text x="0" y="14" font-size="13" fill="{SUBTLE}" '
            f'text-anchor="middle">{self.n:,} bp</text>'
        )
        body.append(
            f'<text x="0" y="32" font-size="11" fill="#999" text-anchor="middle">'
            f"{rec.seq.gc_fraction * 100:.1f}% GC</text>"
        )

        # -- canvas sized to the finished content -------------------------
        # Centred on the molecule and sized for the widest name on either
        # side, so that turning the map does not also slide it about.
        half_w = half_h = self.outer_radius
        if placed:
            half_w = max(abs(la.tip_x) for la in placed)
            half_w = max(half_w, self.outer_radius + st.leader_length)
            half_w += (st.label_shoulder + st.label_pad
                       + max(la.width for la in placed))
            half_h = max(half_h + st.leader_length,
                         max(max(-la.y0, la.y1) for la in placed))
        maxx, maxy = half_w + st.margin, half_h + st.margin
        minx, miny = -maxx, -maxy
        width, height = maxx - minx, maxy - miny

        # The viewer reads these to draw the unroll animation.  They are
        # the renderer's own numbers, so a transient animation cannot
        # drift from the map it starts and ends on.
        metrics = (
            f'data-backbone="{st.backbone_radius:.2f}" '
            f'data-thickness="{st.feature_thickness:.2f}" '
            f'data-track-step="{st.feature_thickness + st.track_gap:.2f}" '
            f'data-rotation="{math.degrees(self.rotation):.3f}" '
            f'data-length="{self.n}" '
        )
        header = (
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'xmlns:xlink="http://www.w3.org/1999/xlink" '
            f'{metrics}'
            f'width="{width:.0f}" height="{height:.0f}" '
            f'viewBox="{minx:.1f} {miny:.1f} {width:.1f} {height:.1f}" '
            f'font-family="{st.font_family}">'
            f'<rect x="{minx:.1f}" y="{miny:.1f}" width="{width:.1f}" '
            f'height="{height:.1f}" fill="white"/>'
        )
        block = [header]
        if defs:
            block.append("<defs>" + "".join(defs) + "</defs>")
        block.extend(body)
        return "\n".join(block) + "\n</svg>"

    def _inline_label(
        self,
        feat: Feature,
        index: int,
        color: str,
        length: int,
        defs: list[str],
    ) -> str | None:
        """Set a feature's name along its own arc, or decline if it will not fit.

        Declining is the point of this method.  A name crammed onto an arc
        shorter than the name is what produces the overlapping, unreadable
        maps that other tools accept; here the caller sends the name to the
        label rows instead.
        """
        st = self.st
        fraction = length / self.n
        if id(feat) in self.primer_rings:
            return None                 # no band to write on
        if fraction < st.inline_label_min_fraction:
            return None
        r = self.track_radius(feat)
        extent = TAU * fraction
        text = feat.display_label
        needed = _text_width(text, st.feature_font_size, st.glyph_width_ratio) + 12
        if r * extent < needed:
            return None

        start, end = feat.start % self.n, feat.end % self.n
        large = 1 if fraction > 0.5 else 0
        mid_angle = self.theta((feat.start + length // 2) % self.n)
        # Text follows the path's own direction, so an arc running clockwise
        # through the bottom of the circle would come out upside down.  Draw
        # that one backwards instead.
        if math.cos(mid_angle) < 0:
            p1, p2, sweep = self.point(end, r), self.point(start, r), 0
        else:
            p1, p2, sweep = self.point(start, r), self.point(end, r), 1
        path_id = f"arc{index}"
        defs.append(
            f'<path id="{path_id}" fill="none" '
            f'd="M {p1[0]:.2f} {p1[1]:.2f} '
            f'A {r:.2f} {r:.2f} 0 {large} {sweep} {p2[0]:.2f} {p2[1]:.2f}"/>'
        )
        return (
            f'<text class="feature-label" data-feature="{index}" '
            f'data-hl="{_key("f", index)}" '
            f'font-size="{st.feature_font_size}" fill="{_ink_for(color)}" '
            f'dominant-baseline="middle">'
            f'<textPath href="#{path_id}" xlink:href="#{path_id}" '
            f'startOffset="50%" text-anchor="middle">'
            f"{_esc(text)}</textPath></text>"
        )


def _pack_rows(spans: list[tuple[float, float]], gap: float = 6.0) -> list[int]:
    """Assign each span the lowest row in which it clears everything already there."""
    rows: list[list[tuple[float, float]]] = []
    out: list[int] = []
    for lo, hi in spans:
        for index, members in enumerate(rows):
            if all(hi + gap <= a or lo - gap >= b for a, b in members):
                members.append((lo, hi))
                out.append(index)
                break
        else:
            rows.append([(lo, hi)])
            out.append(len(rows) - 1)
    return out


def render_map(record: Record, style: MapStyle | None = None, **kw) -> str:
    """Render a record, choosing the right map type for its topology."""
    if record.seq.circular:
        return CircularMap(record, style).render(**kw)
    return LinearMap(record, style).render(**kw)


def _tick_step(scale: float, room: float = 90.0) -> int:
    """The roundest ruler step leaving ``room`` pixels between numbers."""
    power = 10
    while True:
        for step in (power, 2 * power, 5 * power):
            if step * scale >= room:
                return step
        power *= 10


class LinearMap:
    """Render a linear record as a compact sequence-axis SVG.

    The whole molecule by default, or with ``window`` a stretch of it
    filling the same canvas, which is how the map is zoomed.  It is laid
    out again for the stretch, not magnified, so text keeps its size and
    names gain room.  Close enough in, the two strands are spelled out.
    """

    def __init__(self, record: Record, style: MapStyle | None = None) -> None:
        if record.seq.circular:
            raise ValueError("LinearMap needs a linear record")
        self.record = record
        self.st = style or MapStyle()

    def render(self, sites: list[Site] | None = None,
               selection: tuple[int, int] | None = None,
               methylation: list[str] | None = None,
               orfs: list[tuple] | None = None,
               window: tuple[float, float] | None = None,
               width: float = 900.0,
               amplicon: tuple[int, int] | None = None,
               primer_bases: list[tuple[int, int, int, str]] | None = None,
               **_kwargs) -> str:
        """``window`` is (first base, number of bases), 0-based.

        ``amplicon`` is the span a primer pair makes, drawn as a bar in
        the clear strip between the axis and the features -- out of the
        way of both, and of the sequence letters when the map is zoomed
        far enough in to show them.

        ``primer_bases`` are oligos to spell out letter by letter once
        the map is zoomed in far enough to show the sequence, as
        ``(start, end, strand, bases)`` with the bases in left-to-right
        order along the top strand.  Each gets a row of its own just
        outside the strand it binds, rather than being painted over the
        template: the point of showing it at this zoom is to compare
        the two, and one letter on top of another compares nothing.
        Bases that differ from the strand underneath are drawn in the
        mismatch colour, so a primer that nearly fits is visibly a
        primer that nearly fits.
        """
        st = self.st
        rec = self.record
        n = len(rec.seq)
        left, right = 48.0, 48.0
        first, span = 0.0, float(n)
        if window is not None and n:
            span = min(max(float(window[1]), 1.0), float(n))
            first = min(max(float(window[0]), 0.0), n - span)
        scale = (width - left - right) / span if n else 1.0
        # A row of site names too long for the axis widens the drawing
        # instead of spilling.
        needed = len(sites or []) * st.min_label_gap
        if n and n * scale < needed:
            scale = needed / n
            width = span * scale + left + right
        zoomed = span < n
        lettered = scale >= st.min_base_width
        # How far the strands reach either side of the axis line.
        strand = 20.0 if lettered else 0.0
        # A reverse primer spelt out takes a row of its own under the
        # bottom strand, and everything below the axis has to move
        # down by it: the base numbers sat exactly there, and a
        # coordinate printed through an oligo is two unreadable things
        # instead of one of each.
        below = 15.0 if lettered and any(
            sense < 0 for _, _, sense, _ in (primer_bases or [])) else 0.0
        row = 17.0

        def x(pos: float) -> float:
            return left + (pos - first) * scale

        # The canvas the whole molecule would need at this scale. Everything
        # is laid out on it, so names do not reshuffle as the window slides.
        canvas_left, canvas_right = x(0) - left, x(n) + right

        def shows(lo: float, hi: float) -> bool:
            return hi >= -20 and lo <= width + 20

        def held(centre: float, half: float) -> float:
            """``centre``, moved in just enough to keep the text on the canvas."""
            return min(max(centre, canvas_left + half + 4),
                       max(canvas_right - half - 4,
                           (canvas_left + canvas_right) / 2))

        # Cut-site names stand on end in one row above the axis, in order and
        # spread just far enough apart to clear each other.  Names lying flat
        # have to be stacked, and then the leader of an upper one runs down
        # through the names below it.
        # The verdicts arrive parallel to the sites, so they are sorted
        # together; sorting one of two parallel lists is how a map ends up
        # striking through the wrong name.
        marks = list(methylation or [])
        marks += [""] * (len(sites or []) - len(marks))
        paired = sorted(zip(sites or [], marks),
                        key=lambda pair: pair[0].label_position(rec.seq))
        sites = [s for s, _ in paired]
        marks = [m for _, m in paired]
        pitch = st.min_label_gap
        site_x = _spread([x(s.label_position(rec.seq)) for s in sites], pitch)
        if site_x:
            # The row fits the canvas, so sliding it back on is always enough.
            low, high = canvas_left + left / 2, canvas_right - right / 2
            site_x = [max(v, low + i * pitch) for i, v in enumerate(site_x)]
            last = len(site_x) - 1
            site_x = [min(v, high - (last - i) * pitch)
                      for i, v in enumerate(site_x)]

        feature_spans = []
        feature_names = []
        # The file's own bookkeeping names no part of the molecule; it
        # would otherwise take a full-width bar and a row of its own.
        shown = rec.shown_features()
        for feature in shown:
            start, end = max(0, feature.start), min(n, feature.end)
            half = _text_width(feature.display_label, st.feature_font_size,
                               st.glyph_width_ratio) / 2
            middle = (x(start) + x(end)) / 2
            centre = held(middle, half)
            # A bar running off the window keeps its name in sight. The name
            # stays within its own bar, where it cannot meet another.
            name_x = centre
            lo, hi = x(start) + half, x(end) - half
            if zoomed and lo < hi:
                seen = (max(x(start), 0.0) + min(x(end), width)) / 2
                name_x = min(max(seen, lo), hi)
            feature_names.append(name_x)
            # The bar's round ends reach 5 past the bases it covers, and a
            # primer has a least length.
            reach = (max(st.primer_min_length, x(end) - x(start)) / 2
                     if feature.style == "primer"
                     else (x(end) - x(start)) / 2 + 5)
            feature_spans.append((min(centre - half, middle - reach),
                                  max(centre + half, middle + reach)))
        feature_rows = _pack_rows(feature_spans)

        name_height = max((_text_width(s.name, st.label_font_size,
                                       st.glyph_width_ratio) for s in sites),
                          default=0.0)
        feature_tiers = (max(feature_rows) + 1) if feature_rows else 0
        axis_y = 44.0 + name_height + (44 if sites else 24) + strand
        number_y = axis_y + 20 + strand * 0.6 + below
        features_top = axis_y + 48 + strand + below
        height = features_top + max(feature_tiers, 1) * (row + 8) + 34
        # One line under the features, to match the circular map. The
        # frame is on each arrow rather than in a lane label.
        orf_row, orf_top = 12.0, height - 10
        if orfs:
            rows = 1 + max(
                assign_tracks([o for o, _ in orfs], n,
                              pad=max(1, round(n * 0.004))).values() or [0])
            height = orf_top + rows * orf_row + 24

        body = [
            f'<rect x="0" y="0" width="{width:.0f}" height="{height:.0f}" fill="white"/>',
            f'<text x="{width / 2:.1f}" y="28" font-size="{st.title_font_size}" '
            f'fill="{TEXT}" text-anchor="middle" font-weight="600">{_esc(rec.name)}</text>',
            f'<line x1="{x(0):.1f}" y1="{axis_y:.1f}" x2="{x(n):.1f}" y2="{axis_y:.1f}" '
            f'stroke="{BACKBONE}" stroke-width="3"/>',
            f'<text x="{width / 2:.1f}" y="{height - 12:.1f}" font-size="12" '
            f'fill="{SUBTLE}" text-anchor="middle">'
            + (f'{math.floor(first) + 1:,}–{min(n, math.ceil(first + span)):,} of '
               if zoomed else '')
            + f'{n:,} bp  {rec.seq.gc_fraction * 100:.1f}% GC</text>',
        ]

        # The selection, over the axis and under everything else.
        #
        # A span given backwards is the origin crossing: this view is a
        # circle unrolled at base 1, and a stretch that runs past the
        # end and back in is two pieces here, not one. It used to be
        # drawn as nothing, which left the map saying "no selection"
        # about a span the rest of the window was reporting the length
        # of -- most easily reached by measuring between two cut sites
        # the short way round.
        if selection is not None:
            start, end = selection
            if 0 <= start <= n and 0 <= end <= n:
                reach = st.caret_reach
                half = st.axis_selection_width / 2
                if start == end:
                    body.append(
                        f'<line class="selection-caret" x1="{x(start):.1f}" '
                        f'y1="{axis_y - reach - strand:.1f}" x2="{x(start):.1f}" '
                        f'y2="{axis_y + reach + strand:.1f}" stroke="{SELECTION}" '
                        f'stroke-width="{st.caret_width}"/>')
                else:
                    pieces = ([(start, end)] if end > start
                              else [(start, n), (0, end)])
                    for from_, to in pieces:
                        if to <= from_:
                            continue
                        body.append(
                            f'<rect class="selection" x="{x(from_):.1f}" '
                            f'y="{axis_y - half - strand:.1f}" '
                            f'width="{x(to) - x(from_):.1f}" '
                            f'height="{st.axis_selection_width + 2 * strand:.1f}" '
                            f'fill="{SELECTION}" '
                            f'fill-opacity="{st.selection_opacity:g}"/>')
        # -- what a primer pair makes -----------------------------------
        # Below the axis and above the features, where nothing else is.
        # Two bars when it crosses the origin: this map is the circle
        # unrolled at base 1, and a span running off the end and back
        # in is two pieces here, not one.
        if amplicon is not None:
            a_start, a_end = amplicon
            if 0 <= a_start <= n and 0 <= a_end <= n and a_start != a_end:
                # Under the base numbers, which are the lowest thing
                # above the features at every zoom. Level with them it
                # struck the digits through on an unzoomed map, which
                # is where it was first drawn and last looked at.
                bar_y = number_y + 6.0
                cap = st.amplicon_cap
                for from_, to in ([(a_start, a_end)] if a_end > a_start
                                  else [(a_start, n), (0, a_end)]):
                    if to <= from_:
                        continue
                    body.append(
                        f'<rect class="amplicon" x="{x(from_):.1f}" '
                        f'y="{bar_y:.1f}" width="{x(to) - x(from_):.1f}" '
                        f'height="{st.amplicon_width:g}" fill="{AMPLICON}" '
                        f'fill-opacity="0.75"/>')
                # The ticks mark the real ends, so a wrapped span gets
                # one at each primer and none where the drawing stops.
                for at in (a_start, a_end):
                    body.append(
                        f'<line class="amplicon-end" x1="{x(at):.1f}" '
                        f'y1="{bar_y - cap:.1f}" x2="{x(at):.1f}" '
                        f'y2="{bar_y + st.amplicon_width + cap:.1f}" '
                        f'stroke="{AMPLICON}" stroke-width="2"/>')

        if zoomed or lettered:
            # A number names a base, so it stands under the middle of one.
            step = _tick_step(scale)
            from_ = max(1, math.floor(first - left / scale))
            to = min(n, math.ceil(first + span + right / scale))
            ticks = [(p, x(p - 0.5)) for p in
                     range(math.ceil(from_ / step) * step, to + 1, step)]
            if from_ == 1:
                ticks.insert(0, (1, x(0.5)))
        else:
            ticks = [(i or 1, x(i)) for i in range(0, n + 1, max(1, n // 10))]
        for number, px in ticks:
            body.append(
                f'<line x1="{px:.1f}" y1="{axis_y - 5:.1f}" x2="{px:.1f}" '
                f'y2="{axis_y + 5:.1f}" stroke="{TICK}"/>'
            )
            body.append(
                f'<text x="{px:.1f}" y="{number_y:.1f}" '
                f'font-size="{st.tick_font_size}" '
                f'fill="{TICK}" text-anchor="middle">{number}</text>'
            )

        def glow(key: str, pieces, cut: str = "") -> None:
            """Mark the bases ``key`` covers, unseen until it is pointed at.

            Drawn here and only revealed by the page, so the band cannot
            disagree with the letters it lies behind.  There is nothing to
            mark until the bases are spelled out, so below that zoom this
            draws nothing -- the shape, its name and its leader still carry
            the key, and still light up together.
            """
            if not lettered:
                return
            bands = "".join(
                f'<rect x="{x(a):.1f}" y="{axis_y - strand:.1f}" '
                f'width="{(b - a) * scale:.1f}" height="{2 * strand:.0f}" '
                f'fill="{GLOW}"/>' for a, b in pieces if b > a)
            glows.append(f'<g class="glow" data-hl-of="{key}" '
                         f'visibility="hidden">{bands}{cut}</g>')

        # Filled in as things are drawn, and put in here, under the letters.
        glows: list[str] = []
        glows_at = len(body)

        if lettered:
            # Every letter is given its own x, so a base sits exactly over
            # its coordinate whatever monospace font the reader has.
            lo = max(0, math.floor(first - left / scale))
            hi = min(n, math.ceil(first + span + right / scale))
            top = rec.seq.bases[lo:hi]
            xs = " ".join(f"{x(p + 0.5):.1f}" for p in range(lo, hi))
            rows = {}
            for name, letters, y, fill in (
                    ("top", top, axis_y - 9, TEXT),
                    ("bottom", reverse_complement(top)[::-1], axis_y + 17, SUBTLE)):
                rows[name] = (letters, y)
                body.append(
                    f'<text class="bases" data-strand="{name}" x="{xs}" y="{y:.1f}" '
                    f'font-family="Consolas, Menlo, monospace" '
                    f'font-size="{st.base_font_size}" fill="{fill}" '
                    f'text-anchor="middle">{letters}</text>')

            # -- the oligos, spelt out beside the strand they bind ---
            # One letter per <text>, because each needs its own colour
            # and a run of them is a handful of elements at this zoom.
            for p_start, _p_end, p_strand, bases in (primer_bases or []):
                which = "top" if p_strand >= 0 else "bottom"
                against, row_y = rows[which]
                y = row_y - 13 if which == "top" else row_y + 13
                for k, base in enumerate(bases):
                    at = (p_start + k) % n
                    if not lo <= at < hi:
                        continue
                    fits = base == against[at - lo]
                    body.append(
                        f'<text class="primer-base'
                        f'{"" if fits else " is-off"}" '
                        f'x="{x(at + 0.5):.1f}" y="{y:.1f}" '
                        f'font-family="Consolas, Menlo, monospace" '
                        f'font-size="{st.base_font_size}" '
                        f'font-weight="600" '
                        f'fill="{AMPLICON if fits else PRIMER_OFF}" '
                        f'text-anchor="middle">{base}</text>')

        for number, (site, sx, mark) in enumerate(zip(sites, site_x, marks)):
            position = site.label_position(rec.seq)
            px = x(position)
            if not shows(min(px, sx), max(px, sx)):
                continue
            foot = axis_y - 38 - strand
            key = _key("s", number)
            struck = _is_struck(mark)
            dash = ' stroke-dasharray="2 2.5"' if struck else ""
            body.append(
                f'<path class="leader" data-hl="{key}" fill="none" '
                f'stroke="{PALE if struck else LEADER}"{dash} '
                f'd="M {px:.1f} {axis_y:.1f} '
                f'L {px:.1f} {axis_y - 9 - strand:.1f} L {sx:.1f} {foot + 8:.1f} '
                f'L {sx:.1f} {foot + 2:.1f}"/>'
            )
            extra = ' text-decoration="line-through"' if struck else ""
            if struck:
                fill = PALE
            elif mark == "impaired":
                fill = SUBTLE
            else:
                fill = TEXT
            tag = ""
            if mark and mark != "cuts":
                tag = f' data-methylation="{_esc(mark)}"'
            # What the enzyme recognises, which on a circle opened at the
            # origin can be in two pieces, and the line it cuts along.
            stop = site.start + site.enzyme.site_length
            pieces = [(site.start, min(stop, n)), (0, stop - n)]
            below = x(position + site.bottom_cut - site.top_cut)
            cut = "" if struck else (
                f'<path class="cut-line" fill="none" stroke="{CUT}" '
                f'stroke-width="1.6" d="M {px:.1f} {axis_y - strand:.1f} '
                f'V {axis_y:.1f} H {below:.1f} V {axis_y + strand:.1f}"/>')
            tag += f' data-hl="{key}"'
            glow(key, pieces, cut)
            body.append(
                f'<text class="site-label" data-enzyme="{_esc(site.name)}" '
                f'data-site="{position}"{tag} '
                f'transform="translate({sx:.1f} {foot:.1f}) rotate(-90)" '
                f'font-size="{st.label_font_size}" fill="{fill}"{extra} '
                f'dominant-baseline="middle">{_esc(site.name)}</text>'
            )

        if orfs:
            body.append('<g class="orf-lanes">')
            # Same packing as the circular map: overlapping ORFs step
            # down a row rather than sharing one, where two arrows end
            # to end would read as a single broken one.
            lanes = assign_tracks([o for o, _ in orfs], n,
                                  pad=max(1, round(n * 0.004)))
            depth = max(lanes.values()) if lanes else 0
            body.append(
                f'<line class="orf-lane" x1="{x(0):.1f}" y1="{orf_top:.1f}" '
                f'x2="{x(n):.1f}" y2="{orf_top:.1f}" stroke="{TICK}" '
                f'stroke-width="0.4" stroke-dasharray="1 4" opacity="0.5"/>'
            )
            body.append(
                f'<text x="{x(0) - 7:.1f}" y="{orf_top:.1f}" font-size="8" '
                f'fill="{TICK}" text-anchor="end" '
                f'dominant-baseline="middle">ORFs</text>'
            )
            for index, (orf, ev) in enumerate(orfs):
                confidence = getattr(ev, "confidence", ev)
                lane = lanes.get(id(orf), 0)
                ly = orf_top + lane * orf_row
                a, b = x(max(0, min(orf.start, orf.end))), x(min(n, max(orf.start, orf.end)))
                if not shows(a, b):
                    continue
                head = min(6.0, max(1.0, (b - a) / 3))
                h = st.orf_thickness / 2
                wing = st.orf_head_width / 2
                if orf.strand == 1:
                    d = (f'M {a:.1f} {ly - h:.1f} L {b - head:.1f} {ly - h:.1f} '
                         f'L {b - head:.1f} {ly - wing:.1f} '
                         f'L {b:.1f} {ly:.1f} '
                         f'L {b - head:.1f} {ly + wing:.1f} '
                         f'L {b - head:.1f} {ly + h:.1f} '
                         f'L {a:.1f} {ly + h:.1f} Z')
                else:
                    d = (f'M {b:.1f} {ly - h:.1f} L {a + head:.1f} {ly - h:.1f} '
                         f'L {a + head:.1f} {ly - wing:.1f} '
                         f'L {a:.1f} {ly:.1f} '
                         f'L {a + head:.1f} {ly + wing:.1f} '
                         f'L {a + head:.1f} {ly + h:.1f} '
                         f'L {b:.1f} {ly + h:.1f} Z')
                key = _key("o", index)
                glow(key, [(max(0, min(orf.start, orf.end)),
                            min(n, max(orf.start, orf.end)))])
                body.append(
                    f'<path class="orf" data-orf="{index}" data-lane="{lane}" '
                    f'data-hl="{key}" {_orf_facts(orf, ev, n)}'
                    f'tabindex="0" role="img" '
                    f'aria-label="{_esc(_orf_label(orf, ev))}" '
                    f'd="{d}" '
                    f'fill="{ORF_COLOURS[index % len(ORF_COLOURS)]}" '
                    f'opacity="{ORF_ALPHA.get(confidence, ORF_ALPHA["low"]):g}">'
                    f'</path>'
                )
            body.append("</g>")

        for index, feature in enumerate(shown):
            y = features_top + feature_rows[index] * (row + 8)
            start, end = max(0, feature.start), min(n, feature.end)
            if not shows(*feature_spans[index]):
                continue
            color, _ = feature_colors(feature)
            # Round ends reach past the bases covered, which is a lie once
            # the bases are there to be counted.
            cap = "butt" if lettered else "round"
            tag = f' data-hl="{_key("f", index)}"'
            glow(_key("f", index), [(start, end)])
            if feature.style == "primer":
                middle = (x(start) + x(end)) / 2
                drawn = max(st.primer_min_length, x(end) - x(start))
                outline = _polygon(
                    (middle + px, y + py) for px, py in
                    _primer_arrow(drawn, feature.strand, st))
                body.append(
                    f'<path class="feature primer" data-feature="{index}"{tag} '
                    f'd="{outline}" fill="{color}"/>')
            else:
                body.append(
                    f'<line class="feature" data-feature="{index}"{tag} '
                    f'x1="{x(start):.1f}" y1="{y:.1f}" x2="{x(end):.1f}" y2="{y:.1f}" '
                    f'stroke="{color}" stroke-width="10" stroke-linecap="{cap}"/>'
                )
            body.append(
                f'<text class="feature-label" data-feature="{index}"{tag} '
                f'x="{feature_names[index]:.1f}" y="{y - 10:.1f}" '
                f'font-size="{st.feature_font_size}" fill="{TEXT}" text-anchor="middle">'
                f'{_esc(feature.display_label)}</text>'
            )
        body[glows_at:glows_at] = glows
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" '
            f'height="{height:.0f}" viewBox="0 0 {width:.0f} {height:.0f}" '
            f'data-first="{first:.3f}" data-scale="{scale:.6f}" '
            f'font-family="{st.font_family}">'
            + "".join(body)
            + "</svg>"
        )
