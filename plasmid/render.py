"""Plasmid map rendering to SVG.

Conventions follow what molecular biologists already read without being
taught: position 1 at twelve o'clock, coordinates increasing clockwise,
features as arrows pointing in the direction of transcription, and cut sites
labelled outside the circle with leader lines.

SVG is the output format because it is resolution independent (a map goes
into a thesis at any size), it is text (so it diffs and tests), and every
desktop shell can display it without an extra dependency.

Two things separate a readable map from an amateur one, and both are handled
here rather than left to the user:

*Tracks.*  Overlapping features are assigned to concentric rings by greedy
interval colouring, so a CDS nested inside a larger annotation stays visible
instead of being painted over.

*Label relaxation.*  Crowded cut-site labels are split into left and right
columns, sorted by vertical position, then pushed apart until each clears
its neighbour and joined back to its tick with a leader.  With many sites
the column grows taller rather than overlapping.

Geometry is built around an origin at (0, 0) and the viewBox is computed
from the finished content, so the canvas always fits the map -- long enzyme
names cannot run off the edge.
"""

from __future__ import annotations

import html
import math
from dataclasses import dataclass, field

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
TICK = "#9aa0a6"
TEXT = "#1a1a1a"
SUBTLE = "#777777"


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
    min_label_gap: float = 15.0
    #: Radial gap between the outermost feature track and the label column.
    leader_length: float = 52.0
    margin: float = 18.0
    #: Features shorter than this fraction of the molecule get an outside label.
    inline_label_min_fraction: float = 0.06
    #: Average glyph width as a fraction of font size, for sizing the canvas.
    glyph_width_ratio: float = 0.56


def _esc(text: str) -> str:
    return html.escape(text, quote=True)


def _text_width(text: str, font_size: float, ratio: float) -> float:
    return len(text) * font_size * ratio


@dataclass
class _Label:
    pos: int
    text: str
    anchor_radius: float
    x: float = 0.0
    y: float = 0.0
    side: int = 1
    subtle: bool = False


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

    def __init__(self, record: Record, style: MapStyle | None = None) -> None:
        if not record.seq.circular:
            raise ValueError("CircularMap needs a circular record; use a linear map")
        self.record = record
        self.st = style or MapStyle()
        self.n = len(record.seq)
        # Pad overlap tests by ~1% of the molecule so features that merely
        # abut do not get stacked onto separate rings for the sake of a
        # single base pair.
        self.tracks = assign_tracks(record.features, self.n, pad=max(1, self.n // 150))
        self.track_count = (max(self.tracks.values()) + 1) if self.tracks else 1

    # -- geometry (origin at 0,0) ---------------------------------------

    def theta(self, pos: int) -> float:
        """Angle in radians, clockwise from twelve o'clock."""
        return 2 * math.pi * (pos % self.n) / self.n

    def point(self, pos: int, radius: float) -> tuple[float, float]:
        t = self.theta(pos)
        return (radius * math.sin(t), -radius * math.cos(t))

    def track_radius(self, feature: Feature) -> float:
        t = self.tracks.get(id(feature), 0)
        return self.st.backbone_radius + t * (self.st.feature_thickness + self.st.track_gap)

    @property
    def outer_radius(self) -> float:
        st = self.st
        last = (self.track_count - 1) * (st.feature_thickness + st.track_gap)
        return st.backbone_radius + last + st.feature_thickness / 2

    def _arc_flags(self, start: int, end: int) -> tuple[int, int]:
        extent = (end - start) % self.n
        return (1 if extent > self.n / 2 else 0, 1)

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

    # -- labels ---------------------------------------------------------

    def _place_labels(self, labels: list[_Label]) -> list[_Label]:
        st = self.st
        column_x = self.outer_radius + st.leader_length
        left: list[_Label] = []
        right: list[_Label] = []
        for lab in labels:
            t = self.theta(lab.pos)
            lab.y = -(self.outer_radius + st.leader_length * 0.55) * math.cos(t)
            (right if math.sin(t) >= 0 else left).append(lab)

        for side, group in ((1, right), (-1, left)):
            group.sort(key=lambda la: la.y)
            for lab, y in zip(group, _relax([la.y for la in group], st.min_label_gap)):
                lab.y = y
                lab.x = side * column_x
                lab.side = side
        return right + left

    # -- rendering ------------------------------------------------------

    def render(
        self,
        sites: list[Site] | None = None,
        show_ticks: bool = True,
        tick_count: int = 12,
    ) -> str:
        st = self.st
        rec = self.record
        if sites is None:
            sites = unique_cutters(rec.seq)

        body: list[str] = []

        # -- backbone ---------------------------------------------------
        body.append(
            f'<circle cx="0" cy="0" r="{st.backbone_radius:.1f}" fill="none" '
            f'stroke="{BACKBONE}" stroke-width="1.6"/>'
        )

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
        body.append(
            f'<path d="M 0 {-r0 - 7:.1f} L -5 {-r0 + 1:.1f} L 5 {-r0 + 1:.1f} Z" '
            f'fill="{BACKBONE}"><title>position 1</title></path>'
        )

        # -- features ---------------------------------------------------
        outside: list[_Label] = []
        inline: list[str] = []
        for feat in rec.sorted_features():
            color = feat.color or STYLE_COLORS.get(feat.style, STYLE_COLORS["misc"])
            length = feat.length(rec.seq)
            title = _esc(
                f"{feat.display_label} - {feat.type}, {length} bp, "
                f"{'+' if feat.strand >= 0 else '-'} strand, "
                f"{feat.start + 1}..{feat.end}"
            )
            body.append(
                f'<path d="{self._feature_path(feat)}" fill="{color}" '
                f'fill-opacity="0.9" stroke="{color}" stroke-width="0.5">'
                f"<title>{title}</title></path>"
            )
            mid = (feat.start + length // 2) % self.n
            if length / self.n >= st.inline_label_min_fraction:
                inline.append(self._curved_label(feat, mid))
            else:
                outside.append(
                    _Label(mid, feat.display_label, self.track_radius(feat)
                           + st.feature_thickness / 2)
                )
        body.extend(inline)

        # -- cut-site and small-feature labels --------------------------
        site_labels = [
            _Label(s.label_position(rec.seq),
                   f"{s.name} ({s.label_position(rec.seq) + 1})",
                   self.outer_radius)
            for s in sites
        ]
        placed = self._place_labels(site_labels + outside)

        body.append(f'<g stroke="{TICK}" stroke-width="0.9" fill="none">')
        for lab in placed:
            ax, ay = self.point(lab.pos, lab.anchor_radius + 2)
            elbow_x = lab.x - lab.side * 12
            body.append(
                f'<path d="M {ax:.1f} {ay:.1f} L {elbow_x:.1f} {lab.y:.1f} '
                f'L {lab.x - lab.side * 5:.1f} {lab.y:.1f}"/>'
            )
        body.append("</g>")

        for lab in placed:
            anchor = "start" if lab.side > 0 else "end"
            body.append(
                f'<text x="{lab.x:.1f}" y="{lab.y:.1f}" '
                f'font-size="{st.label_font_size}" fill="{TEXT}" '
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
        column_x = self.outer_radius + st.leader_length
        widest = max(
            (_text_width(la.text, st.label_font_size, st.glyph_width_ratio)
             for la in placed),
            default=0.0,
        )
        half_w = column_x + widest + st.margin
        ys = [la.y for la in placed] or [0.0]
        half_h = max(self.outer_radius, abs(min(ys)), abs(max(ys))) + st.margin
        vb = (-half_w, -half_h, 2 * half_w, 2 * half_h)

        header = (
            f'<svg xmlns="http://www.w3.org/2000/svg" '
            f'width="{2 * half_w:.0f}" height="{2 * half_h:.0f}" '
            f'viewBox="{vb[0]:.1f} {vb[1]:.1f} {vb[2]:.1f} {vb[3]:.1f}" '
            f'font-family="{st.font_family}">'
            f'<rect x="{vb[0]:.1f}" y="{vb[1]:.1f}" width="{vb[2]:.1f}" '
            f'height="{vb[3]:.1f}" fill="white"/>'
        )
        return header + "\n" + "\n".join(body) + "\n</svg>"

    def _curved_label(self, feat: Feature, mid: int) -> str:
        """Feature name set along its arc, flipped where it would read upside down."""
        st = self.st
        t = self.theta(mid)
        upside_down = math.sin(t) < 0
        r_mid = self.track_radius(feat)
        offset = st.feature_thickness / 2 + 11
        r = r_mid - offset if upside_down else r_mid + offset
        x, y = self.point(mid, r)
        deg = math.degrees(t)
        rot = deg + 90 if upside_down else deg - 90
        return (
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{st.feature_font_size}" '
            f'fill="{TEXT}" text-anchor="middle" dominant-baseline="middle" '
            f'transform="rotate({rot:.1f} {x:.1f} {y:.1f})">'
            f"{_esc(feat.display_label)}</text>"
        )


def _relax(values: list[float], min_gap: float, passes: int = 80) -> list[float]:
    """Push sorted values apart until each clears its neighbour by min_gap.

    Each overlapping pair is nudged apart by half the overlap, rather than
    shifting everything below down, so labels stay near their true angular
    position instead of error accumulating down a crowded column.
    """
    ys = list(values)
    for _ in range(passes):
        moved = False
        for i in range(len(ys) - 1):
            overlap = min_gap - (ys[i + 1] - ys[i])
            if overlap > 0:
                ys[i] -= overlap / 2
                ys[i + 1] += overlap / 2
                moved = True
        if not moved:
            break
    return ys


def render_map(record: Record, style: MapStyle | None = None, **kw) -> str:
    """Render a record, choosing the right map type for its topology."""
    if record.seq.circular:
        return CircularMap(record, style).render(**kw)
    raise NotImplementedError("linear maps are not implemented yet")
