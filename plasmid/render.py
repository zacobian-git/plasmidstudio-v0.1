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

*Label rings.*  Every outside label -- cut site or short feature -- is hung
on a ring around the map at the angle of the thing it names, then slid
along that ring until its text box clears its neighbours'.  Sliding keeps
the angular order of the anchors, so each leader is a chord between two
concentric circles taken in order, and chords taken in order cannot cross.
What will not fit on one ring is promoted to the next ring out, the way a
crowded figure grows a second tier rather than letting two names collide.

*Names on their feature.*  A feature wide enough to hold its own name gets
it set along the arc with ``textPath``, inside the band, in whichever ink
reads against the fill.  A feature too narrow for that is sent to the label
ring instead of having its name spill over its neighbours.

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

# A muted, print-safe palette.  Distinct in hue and in lightness, so the map
# survives greyscale printing and the common forms of colour blindness.
STYLE_COLORS: dict[str, str] = {
    "cds": "#4a7fb5",
    "regulatory": "#d98f3c",
    "origin": "#6aa84f",
    "primer": "#8e7cc3",
    "rna": "#3c9aa0",
    "tag": "#c05a5a",
    "misc": "#9aa0a6",
}

BACKBONE = "#333333"
# The selection, drawn on the map as well as in the sequence view.
# Without it the two views disagree about what is selected, and
# the map -- the view people navigate by -- is the one that is
# silent.
SELECTION = "#2f6f4f"
TICK = "#9aa0a6"
LEADER = "#aeb3b8"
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
    #: Clear space demanded between two neighbouring label boxes.
    label_gap_x: float = 10.0
    label_gap_y: float = 3.0
    #: Radial gap between the outermost feature track and the first label ring.
    leader_length: float = 36.0
    #: Radial step between label rings when one ring cannot hold them all.
    ring_step: float = 22.0
    #: How many rings a crowded map may grow before overlap is accepted.
    max_rings: int = 14
    #: Gap between the end of a leader and the first glyph of its text.
    label_pad: float = 5.0
    #: Length of the horizontal run the text sits on at the end of a leader.
    label_shoulder: float = 9.0
    margin: float = 16.0
    #: Row pitch for stacked labels on the linear map.
    min_label_gap: float = 15.0
    #: A feature gets its name set along its own arc only if the arc is this
    #: much longer than the text; otherwise the name goes on the label ring.
    inline_label_min_fraction: float = 0.03
    #: Average glyph width as a fraction of font size, for sizing text boxes.
    glyph_width_ratio: float = 0.58


def _esc(text: str) -> str:
    return html.escape(text, quote=True)


def _text_width(text: str, font_size: float, ratio: float) -> float:
    return len(text) * font_size * ratio


def _ink_for(fill: str) -> str:
    """Black or white, whichever reads against this fill colour."""
    code = fill.lstrip("#")
    if len(code) == 3:
        code = "".join(ch * 2 for ch in code)
    if len(code) != 6:
        return TEXT
    try:
        r, g, b = (int(code[i:i + 2], 16) for i in (0, 2, 4))
    except ValueError:
        return TEXT
    return TEXT if 0.299 * r + 0.587 * g + 0.114 * b > 150 else "#ffffff"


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
    # -- filled in by the layout pass ---------------------------------
    angle: float = 0.0
    ring: int = 0
    side: int = 1
    width: float = 0.0
    x: float = 0.0          # where the text is anchored
    y: float = 0.0
    tip_x: float = 0.0      # where the leader meets the label
    tip_y: float = 0.0
    x0: float = 0.0         # text box
    x1: float = 0.0
    y0: float = 0.0
    y1: float = 0.0


def _boxes_clash(a: _Label, b: _Label, gap_x: float, gap_y: float) -> tuple[float, float]:
    """Overlap of two label boxes, inflated by the demanded clear space.

    Returns ``(dx, dy)``; the boxes are in conflict only when both are
    positive, and each then says how much separation is still missing in
    that direction.
    """
    dx = min(a.x1, b.x1) - max(a.x0, b.x0) + gap_x
    dy = min(a.y1, b.y1) - max(a.y0, b.y0) + gap_y
    return dx, dy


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
        the label ring together -- and the labels are then laid out
        afresh for the new angles rather than being spun with the
        picture, so they stay horizontal and still do not collide.
        """
        if not record.seq.circular:
            raise ValueError("CircularMap needs a circular record; use a linear map")
        self.record = record
        self.st = style or MapStyle()
        self.rotation = math.radians(rotation)
        self.n = len(record.seq)
        # Pad overlap tests by ~1% of the molecule so features that merely
        # abut do not get stacked onto separate rings for the sake of a
        # single base pair.
        self.tracks = assign_tracks(record.features, self.n, pad=max(1, self.n // 150))
        self.track_count = (max(self.tracks.values()) + 1) if self.tracks else 1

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
        t = self.tracks.get(id(feature), 0)
        return self.st.backbone_radius + t * (self.st.feature_thickness + self.st.track_gap)

    @property
    def outer_radius(self) -> float:
        st = self.st
        last = (self.track_count - 1) * (st.feature_thickness + st.track_gap)
        return st.backbone_radius + last + st.feature_thickness / 2

    def radius_at(self, pos: int) -> float:
        """Outer edge of whatever is actually drawn at this position.

        A cut site's leader has to start on the DNA, not on the radius of
        the busiest part of the map: anchoring every site at ``outer_radius``
        leaves the tick floating in white space wherever the molecule
        happens to carry no feature.
        """
        st = self.st
        r = st.backbone_radius + 4
        here = pos % self.n
        for feat in self.record.features:
            start, end = feat.start % self.n, feat.end % self.n
            if (here - start) % self.n < ((end - start) % self.n or self.n):
                r = max(r, self.track_radius(feat) + st.feature_thickness / 2)
        return r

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
        r = self.st.backbone_radius
        if start == end:
            inner, outer = self.point(start, r - 7), self.point(start, r + 7)
            return (f'<line class="selection-caret" x1="{inner[0]:.2f}" '
                    f'y1="{inner[1]:.2f}" x2="{outer[0]:.2f}" y2="{outer[1]:.2f}" '
                    f'stroke="{SELECTION}" stroke-width="2"/>')
        extent = (end - start) % n or n
        large = 1 if extent > n / 2 else 0
        p1, p2 = self.point(start, r), self.point(end, r)
        return (f'<path class="selection" fill="none" stroke="{SELECTION}" '
                f'stroke-width="7" stroke-opacity="0.3" stroke-linecap="butt" '
                f'd="M {p1[0]:.2f} {p1[1]:.2f} '
                f'A {r:.2f} {r:.2f} 0 {large} 1 {p2[0]:.2f} {p2[1]:.2f}"/>')

    # -- feature arrows -------------------------------------------------

    def _feature_path(self, feature: Feature) -> str:
        """An annular sector with an arrowhead at the 3' end."""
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

    def ring_radius(self, ring: int) -> float:
        return self.outer_radius + self.st.leader_length + ring * self.st.ring_step

    def _set_geometry(self, lab: _Label) -> None:
        """Recompute a label's text box from its current angle and ring.

        ``side`` is deliberately *not* recomputed here.  It is fixed once,
        from the anchor's own angle, so that nudging a label past twelve
        o'clock does not flip its text box across the leader and set the
        relaxation oscillating.
        """
        st = self.st
        r = self.ring_radius(lab.ring)
        lab.tip_x, lab.tip_y = self.polar(lab.angle, r)
        lab.x = lab.tip_x + lab.side * st.label_pad
        lab.y = lab.tip_y
        half = st.label_font_size * 0.62
        lab.y0, lab.y1 = lab.y - half, lab.y + half
        if lab.side > 0:
            lab.x0, lab.x1 = lab.x, lab.x + lab.width
        else:
            lab.x0, lab.x1 = lab.x - lab.width, lab.x

    def _slide_apart(self, seq: list[_Label], passes: int = 250) -> None:
        """Slide neighbouring labels along their rings until the boxes clear.

        Only adjacent pairs are pushed, and a push always separates them, so
        the angular order of the sequence survives -- which is what keeps the
        leaders from crossing.  Each push is converted from pixels of missing
        separation into radians using the local rate of change of the ring,
        so a label near three o'clock (where a small angle buys a lot of
        vertical room) moves much less than one near twelve.
        """
        st = self.st
        max_step = 0.03
        for lab in seq:
            self._set_geometry(lab)
        # The ring is closed, so the last label and the first are neighbours
        # too.  Leaving that pair out lets the chain spread until its tail
        # is pushed round onto its own head -- labels two apart on the
        # circle ending up on the same spot.  Including it gives the chain
        # something to push back against, and the crowding then shows up as
        # a ring promotion, which is the honest answer.
        wrap = [(seq[-1], seq[0])] if len(seq) > 2 else []
        for _ in range(passes):
            moved = False
            for a, b in list(zip(seq, seq[1:])) + wrap:
                dx, dy = _boxes_clash(a, b, st.label_gap_x, st.label_gap_y)
                if dx <= 0 or dy <= 0:
                    continue
                mid = (a.angle + b.angle) / 2
                r = self.ring_radius(max(a.ring, b.ring))
                rate_x, rate_y = abs(r * math.cos(mid)), abs(r * math.sin(mid))
                options = [max_step]
                if rate_x > 1.0:
                    options.append(dx / rate_x)
                if rate_y > 1.0:
                    options.append(dy / rate_y)
                step = min(min(options), max_step)
                a.angle -= step / 2
                b.angle += step / 2
                self._set_geometry(a)
                self._set_geometry(b)
                moved = True
            if not moved:
                break
        # A push separates the pair it acts on, but it can carry a label past
        # the *next* one along, and a run that stops before it settles can
        # leave that inversion in place.  Order is the no-crossing guarantee,
        # so it is restored here even at the cost of a hair of separation;
        # whatever overlap that reintroduces is caught by the ring pass.
        for a, b in zip(seq, seq[1:]):
            if b.angle <= a.angle:
                b.angle = a.angle + 1e-4
                self._set_geometry(b)

    def _place_labels(self, labels: list[_Label]) -> list[_Label]:
        """Hang every label on a ring and resolve the collisions.

        Returned in angular order, each with its text box, its text anchor
        and the point where its leader should meet it.
        """
        st = self.st
        if not labels:
            return []
        for lab in labels:
            lab.width = _text_width(lab.text, st.label_font_size, st.glyph_width_ratio)
            lab.ring = 0

        seq = sorted(labels, key=lambda la: self.theta(la.pos))
        # Open the circle at the widest empty arc, so the two ends of the
        # sequence are the pair least likely to need separating -- that is
        # what lets the relaxation treat a ring as a straight line.
        if len(seq) > 1:
            angles = [self.theta(la.pos) for la in seq]
            gaps = [(angles[i] - angles[i - 1]) % TAU for i in range(len(seq))]
            cut = max(range(len(seq)), key=lambda i: gaps[i])
            seq = seq[cut:] + seq[:cut]

        # Unwrap so the start angles increase monotonically, and fix each
        # label's side from where its anchor actually is.
        start: list[float] = []
        previous = None
        for lab in seq:
            t = self.theta(lab.pos)
            while previous is not None and t < previous:
                t += TAU
            start.append(t)
            previous = t
            lab.side = 1 if math.sin(self.theta(lab.pos)) >= 0 else -1

        # Two tests, deliberately different.  Sliding aims at a comfortable
        # gap, so it uses the padded one and keeps nudging while labels are
        # merely close.  A second ring is a real cost -- it lengthens every
        # leader under it and widens the canvas -- so it is bought only
        # against the bare test, when text genuinely sits on text.
        best: list[tuple[float, int]] | None = None
        best_score = (float("inf"), float("inf"))
        for _ in range(max(1, st.max_rings) + 4):
            for lab, t0 in zip(seq, start):
                lab.angle = t0
            self._slide_apart(seq)
            overlaps = [
                (a, b)
                for i, a in enumerate(seq)
                for b in seq[i + 1:]
                if all(v > 0 for v in _boxes_clash(a, b, 0.0, 0.0))
            ]
            score = (len(overlaps),
                     sum(lab.ring for lab in seq)
                     + sum(abs(lab.angle - t0) for lab, t0 in zip(seq, start)))
            if score < best_score:
                best_score = score
                best = [(lab.angle, lab.ring) for lab in seq]
            if not overlaps:
                break

            # Two labels a whole ring apart are 22 px apart radially, which
            # is more than a line of text is tall, so the tier beyond is
            # genuinely free -- at least where the ring runs vertically.
            promoted = False
            for a, b in overlaps:
                target = b if b.ring <= a.ring else a
                if target.ring + 1 < st.max_rings:
                    target.ring += 1
                    promoted = True
            if not promoted:
                break           # out of rings; a crowded map beats a wrong one

        if best is not None:
            for lab, (angle, ring) in zip(seq, best):
                lab.angle, lab.ring = angle, ring
                self._set_geometry(lab)
        return seq

    def _leader_path(self, lab: _Label) -> str:
        """Radial stub, straight run, then a short shoulder under the text."""
        st = self.st
        ax, ay = self.point(lab.pos, lab.anchor_radius + 2)
        points = [(ax, ay)]
        stub_r = self.outer_radius + 7
        if stub_r > lab.anchor_radius + 4:
            points.append(self.polar(self.theta(lab.pos), stub_r))
        shoulder = lab.tip_x - lab.side * st.label_shoulder
        points.append((shoulder, lab.tip_y))
        points.append((lab.x - lab.side * 2, lab.y))
        head, *rest = points
        return (
            f"M {head[0]:.1f} {head[1]:.1f} "
            + " ".join(f"L {x:.1f} {y:.1f}" for x, y in rest)
        )

    # -- rendering ------------------------------------------------------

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
    ) -> str:
        """``selection`` is a half-open span in the molecule's own
        coordinates, ``start > end`` meaning it crosses the origin --
        the same convention as everywhere else, so a selection that
        wraps is drawn wrapping rather than inside out.
        """
        st = self.st
        rec = self.record
        if sites is None:
            sites = unique_cutters(rec.seq)

        body: list[str] = []
        defs: list[str] = []

        # -- backbone ---------------------------------------------------
        body.extend(self._backbone(cuts))

        # -- selection, over the backbone and under everything else -----
        body.append(self._selection_arc(selection))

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

        # -- features ---------------------------------------------------
        outside: list[_Label] = []
        inline: list[str] = []
        # Index features by identity so each drawn path can name the feature
        # it came from.  An interactive viewer needs that back-reference;
        # a static SVG simply ignores the extra attribute.
        index_of = {id(f): i for i, f in enumerate(rec.features)}
        for feat in rec.sorted_features():
            index = index_of.get(id(feat), -1)
            color = feat.color or STYLE_COLORS.get(feat.style, STYLE_COLORS["misc"])
            length = feat.length(rec.seq)
            title = _esc(
                f"{feat.display_label} - {feat.type}, {length} bp, "
                f"{'+' if feat.strand >= 0 else '-'} strand, "
                f"{feat.start + 1}..{feat.end}"
            )
            body.append(
                f'<path class="feature" data-feature="{index}" '
                f'data-track="{self.tracks.get(id(feat), 0)}" '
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
                        self.track_radius(feat) + st.feature_thickness / 2,
                        feature=index,
                    )
                )
        body.extend(inline)

        # -- cut-site and short-feature labels --------------------------
        site_labels = [
            _Label(s.label_position(rec.seq),
                   f"{s.name} ({s.label_position(rec.seq) + 1})",
                   self.radius_at(s.label_position(rec.seq)),
                   enzyme=s.name,
                   site_position=s.label_position(rec.seq))
            for s in sites
        ]
        placed = self._place_labels(site_labels + outside)

        body.append(
            f'<g stroke="{LEADER}" stroke-width="0.9" fill="none" '
            f'stroke-linejoin="round">'
        )
        for lab in placed:
            body.append(f'<path d="{self._leader_path(lab)}"/>')
        body.append("</g>")

        for lab in placed:
            anchor = "start" if lab.side > 0 else "end"
            if lab.feature >= 0:
                tag = f' class="feature-label" data-feature="{lab.feature}"'
            elif lab.enzyme:
                tag = (f' class="site-label" data-enzyme="{_esc(lab.enzyme)}"'
                       f' data-site="{lab.site_position}"')
            else:
                tag = ""
            body.append(
                f'<text{tag} x="{lab.x:.1f}" y="{lab.y:.1f}" '
                f'font-size="{st.label_font_size}" '
                f'fill="{SUBTLE if lab.subtle else TEXT}" '
                f'text-anchor="{anchor}" dominant-baseline="middle">'
                f"{_esc(lab.text)}</text>"
            )

        # -- centre caption ----------------------------------------------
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
        r = self.outer_radius
        xs = [-r, r] + [v for la in placed for v in (la.x0, la.x1)]
        ys = [-r, r] + [v for la in placed for v in (la.y0, la.y1)]
        minx, maxx = min(xs) - st.margin, max(xs) + st.margin
        miny, maxy = min(ys) - st.margin, max(ys) + st.margin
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
        label ring instead.
        """
        st = self.st
        fraction = length / self.n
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


class LinearMap:
    """Render a linear record as a compact sequence-axis SVG."""

    def __init__(self, record: Record, style: MapStyle | None = None) -> None:
        if record.seq.circular:
            raise ValueError("LinearMap needs a linear record")
        self.record = record
        self.st = style or MapStyle()

    def render(self, sites: list[Site] | None = None,
               selection: tuple[int, int] | None = None, **_kwargs) -> str:
        st = self.st
        rec = self.record
        n = len(rec.seq)
        left, right = 48.0, 48.0
        width = 900.0
        axis_width = width - left - right
        scale = axis_width / n if n else 1.0
        row = st.min_label_gap + 2

        def x(pos: int) -> float:
            return left + pos * scale

        # Cut-site names stack upward from the axis, feature names downward,
        # each in the lowest row that is still free -- the same rule the
        # circular map applies around its rings.
        sites = list(sites or [])
        site_spans = []
        for site in sites:
            px = x(site.label_position(rec.seq))
            half = _text_width(site.name, st.label_font_size, st.glyph_width_ratio) / 2
            site_spans.append((px - half, px + half))
        site_rows = _pack_rows(site_spans)

        feature_spans = []
        for feature in rec.features:
            start, end = max(0, feature.start), min(n, feature.end)
            centre = (x(start) + x(end)) / 2
            half = max(
                _text_width(feature.display_label, st.feature_font_size,
                            st.glyph_width_ratio) / 2,
                (x(end) - x(start)) / 2,
            )
            feature_spans.append((centre - half, centre + half))
        feature_rows = _pack_rows(feature_spans)

        site_tiers = (max(site_rows) + 1) if site_rows else 0
        feature_tiers = (max(feature_rows) + 1) if feature_rows else 0
        axis_y = 52.0 + site_tiers * row + 16
        features_top = axis_y + 48
        height = features_top + max(feature_tiers, 1) * (row + 8) + 34

        body = [
            f'<rect x="0" y="0" width="{width:.0f}" height="{height:.0f}" fill="white"/>',
            f'<text x="{width / 2:.1f}" y="28" font-size="{st.title_font_size}" '
            f'fill="{TEXT}" text-anchor="middle" font-weight="600">{_esc(rec.name)}</text>',
            f'<line x1="{left:.1f}" y1="{axis_y:.1f}" x2="{x(n):.1f}" y2="{axis_y:.1f}" '
            f'stroke="{BACKBONE}" stroke-width="3"/>',
            f'<text x="{width / 2:.1f}" y="{height - 12:.1f}" font-size="12" '
            f'fill="{SUBTLE}" text-anchor="middle">'
            f'{n:,} bp  {rec.seq.gc_fraction * 100:.1f}% GC</text>',
        ]

        # The selection, over the axis and under everything else.  A
        # linear molecule has no origin to wrap around, so a span given
        # backwards is a caller's mistake rather than a wrap, and is
        # drawn as the empty thing it describes.
        if selection is not None:
            start, end = selection
            if 0 <= start <= n and 0 <= end <= n:
                if start == end:
                    body.append(
                        f'<line class="selection-caret" x1="{x(start):.1f}" '
                        f'y1="{axis_y - 8:.1f}" x2="{x(start):.1f}" '
                        f'y2="{axis_y + 8:.1f}" stroke="{SELECTION}" '
                        f'stroke-width="2"/>')
                elif end > start:
                    body.append(
                        f'<rect class="selection" x="{x(start):.1f}" '
                        f'y="{axis_y - 5:.1f}" width="{x(end) - x(start):.1f}" '
                        f'height="10" fill="{SELECTION}" fill-opacity="0.3"/>')
        for i in range(0, n + 1, max(1, n // 10)):
            px = x(i)
            body.append(
                f'<line x1="{px:.1f}" y1="{axis_y - 5:.1f}" x2="{px:.1f}" '
                f'y2="{axis_y + 5:.1f}" stroke="{TICK}"/>'
            )
            body.append(
                f'<text x="{px:.1f}" y="{axis_y + 20:.1f}" font-size="{st.tick_font_size}" '
                f'fill="{TICK}" text-anchor="middle">{i or 1}</text>'
            )

        for site, tier in zip(sites, site_rows):
            position = site.label_position(rec.seq)
            px = x(position)
            top = axis_y - 12 - (site_tiers - tier) * row
            body.append(
                f'<line x1="{px:.1f}" y1="{axis_y - 6:.1f}" x2="{px:.1f}" '
                f'y2="{top + 4:.1f}" stroke="{LEADER}"/>'
            )
            body.append(
                f'<text class="site-label" data-enzyme="{_esc(site.name)}" '
                f'data-site="{position}" '
                f'x="{px:.1f}" y="{top:.1f}" font-size="{st.label_font_size}" '
                f'fill="{TEXT}" text-anchor="middle">{_esc(site.name)}</text>'
            )

        for index, feature in enumerate(rec.features):
            y = features_top + feature_rows[index] * (row + 8)
            start, end = max(0, feature.start), min(n, feature.end)
            color = feature.color or STYLE_COLORS.get(feature.style, STYLE_COLORS["misc"])
            body.append(
                f'<line class="feature" data-feature="{index}" '
                f'x1="{x(start):.1f}" y1="{y:.1f}" x2="{x(end):.1f}" y2="{y:.1f}" '
                f'stroke="{color}" stroke-width="10" stroke-linecap="round"/>'
            )
            body.append(
                f'<text class="feature-label" data-feature="{index}" '
                f'x="{(x(start) + x(end)) / 2:.1f}" y="{y - 10:.1f}" '
                f'font-size="{st.feature_font_size}" fill="{TEXT}" text-anchor="middle">'
                f'{_esc(feature.display_label)}</text>'
            )
        return (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" '
            f'height="{height:.0f}" viewBox="0 0 {width:.0f} {height:.0f}" '
            f'font-family="{st.font_family}">'
            + "".join(body)
            + "</svg>"
        )
