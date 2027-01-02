"""The cloning, drawn as one picture.

A map answers "where is everything on this molecule". It does not
answer "what is about to happen", and that is the question a person
has while they are still choosing enzymes: a piece comes out of the
vector, a piece comes out of the insert, and one goes where the
other was.

Deliberately schematic. The backbone is a stadium rather than a
circle because the cut is the subject and a circle with a gap in it
reads as a drawing error; the gap and the insert are drawn to a
clamped proportion, because a 294 bp insert in a 5 kb vector is
three pixels wide at true scale and three pixels is not a picture.
Sizes are written on, so nothing has to be measured off the shape.
"""

from __future__ import annotations

from dataclasses import dataclass
from html import escape as _esc

#: The blue of a backbone and the red of an insert, which are what
#: every cloning diagram in every catalogue uses. Worth matching:
#: the reader has seen this picture before.
BACKBONE = "#1b9bd1"
INSERT = "#ee3b24"
ARROW = "#7fd4e8"
LEAD = "#b9c2cc"
LABEL_INK = "#5a6672"

#: How wide the gap and the insert may get, in pixels, whatever the
#: true ratio says. Below the first they vanish; above the second
#: the backbone stops reading as the bigger thing.
MIN_PIECE = 38.0
MAX_PIECE = 150.0


@dataclass(frozen=True)
class Piece:
    """One molecule in the diagram, as the picture needs it.

    The strands are given rather than worked out from the overhang's
    kind. Which one protrudes is a convention this module would get
    wrong half the time on its own, and it is already settled, and
    tested, where the fragments are cut.
    """

    length: int
    left: str = ""          # the enzyme that made the left end
    right: str = ""         # and the right
    name: str = ""
    left_strand: str = ""   # "top", "bottom", or "" for blunt
    right_strand: str = ""
    left_over: str = ""     # the protruding bases, top-strand reading
    right_over: str = ""


def _scaled(part: int, whole: int, span: float) -> float:
    """How wide to draw ``part`` of ``whole``, kept legible."""
    if whole <= 0:
        return MIN_PIECE
    return max(MIN_PIECE, min(MAX_PIECE, span * part / whole))


def _stadium(x: float, y: float, w: float, h: float,
             gap_at: float, gap_w: float, stroke: str) -> str:
    """A rounded bar with a bite out of its top edge.

    Drawn as a path rather than a rect, because the gap is the point
    and a rect cannot have one.
    """
    r = h / 2
    left, right, bottom = x, x + w, y + h
    g0, g1 = gap_at, gap_at + gap_w
    return (
        f'<path d="M {g0:.1f} {y:.1f} '
        f'L {left + r:.1f} {y:.1f} '
        f'A {r:.1f} {r:.1f} 0 0 0 {left + r:.1f} {bottom:.1f} '
        f'L {right - r:.1f} {bottom:.1f} '
        f'A {r:.1f} {r:.1f} 0 0 0 {right - r:.1f} {y:.1f} '
        f'L {g1:.1f} {y:.1f}" '
        f'fill="none" stroke="{stroke}" stroke-width="9" '
        f'stroke-linecap="round" stroke-linejoin="round"/>'
    )


def _leader(x: float, top: float, bottom: float, text: str,
            anchor: str = "middle", lean: float = 0.0) -> str:
    """A thin line from a cut up to the name of what made it.

    ``lean`` moves the name sideways while the line stays on the cut,
    so that two cuts a few pixels apart do not print their names on
    top of each other -- which is exactly the case a double digest
    makes, and exactly where the names matter most.
    """
    if not text:
        return ""
    tx = x + lean
    kink = (f'<line x1="{x:.1f}" y1="{top + 6:.1f}" x2="{tx:.1f}" '
            f'y2="{top + 6:.1f}" stroke="{LEAD}" stroke-width="1.2"/>'
            if lean else "")
    return (
        f'<line x1="{x:.1f}" y1="{top + 6:.1f}" x2="{x:.1f}" '
        f'y2="{bottom:.1f}" stroke="{LEAD}" stroke-width="1.2"/>'
        + kink
        + f'<text x="{tx:.1f}" y="{top:.1f}" text-anchor="{anchor}" '
          f'font-size="11" fill="{LABEL_INK}">{_esc(text)}</text>'
    )


#: Below this, two names side by side collide, so they lean apart.
CROWDED = 78.0


def _pair(x0: float, x1: float, top: float, bottom: float,
          left: str, right: str) -> str:
    """Two leaders that know about each other."""
    crowded = (x1 - x0) < CROWDED
    lean = (CROWDED - (x1 - x0)) / 2 + 6 if crowded else 0.0
    return (_leader(x0, top, bottom, left,
                    "end" if crowded else "middle", -lean)
            + _leader(x1, top, bottom, right,
                      "start" if crowded else "middle", lean))


#: How far a protruding strand sticks out, and how thick each of
#: the two strands is drawn. Half of the 9 px the duplex gets.
TOOTH = 12.0
STRAND = 4.2


def _tooth(x: float, y: float, strand: str, over: str, out: float,
           ink: str, label_out: float = 0.0) -> str:
    """The stagger at a cut, drawn as the thing it is.

    A sticky end is one strand running on past the other, so the
    picture is two strands of different lengths. Drawn as a clean
    butt end -- which is what a single line gives you -- a 5' and a
    3' overhang look identical, and telling them apart is the whole
    reason anyone looks at the ends of a fragment.

    ``out`` is +1 where the strand runs to the right of ``x`` and -1
    where it runs to the left.

    ``label_out`` is which way the bases are written. The leader
    carrying the enzyme's name comes straight down onto ``x``, so a
    label centred on the tooth is printed through that line -- and
    the two teeth of a pair are close enough together that centring
    both can also print one set of bases over the other. Sent away
    from the cut and away from the partner, the label clears both.
    """
    if strand not in ("top", "bottom"):
        return ""
    y0 = y - STRAND if strand == "top" else y + 0.6
    x0 = x if out > 0 else x - TOOTH
    bits = [f'<rect x="{x0:.1f}" y="{y0:.1f}" width="{TOOTH:.1f}" '
            f'height="{STRAND:.1f}" fill="{ink}" rx="1"/>']
    if over:
        ty = y - STRAND - 4 if strand == "top" else y + STRAND + 12
        if label_out < 0:
            tx, anchor = x - 3.0, "end"
        elif label_out > 0:
            tx, anchor = x + 3.0, "start"
        else:
            tx, anchor = x0 + TOOTH / 2, "middle"
        bits.append(
            f'<text x="{tx:.1f}" y="{ty:.1f}" '
            f'text-anchor="{anchor}" font-size="9" letter-spacing="0.5" '
            f'font-family="ui-monospace, SFMono-Regular, Menlo, monospace" '
            f'fill="{ink}">{_esc(over)}</text>')
    return "".join(bits)


def _size(x: float, y: float, bp: int, ink: str) -> str:
    return (f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="middle" '
            f'font-size="10.5" fill="{ink}">{bp:,} bp</text>')


def _glyph(x: float, y: float, kind: str) -> str:
    """The + and the → between the three molecules."""
    if kind == "plus":
        return (f'<path d="M {x - 11:.1f} {y:.1f} h 22 M {x:.1f} '
                f'{y - 11:.1f} v 22" stroke="{ARROW}" stroke-width="7" '
                f'stroke-linecap="round"/>')
    return (f'<path d="M {x - 13:.1f} {y:.1f} h 20" stroke="{ARROW}" '
            f'stroke-width="7" stroke-linecap="round"/>'
            f'<path d="M {x + 3:.1f} {y - 9:.1f} L {x + 15:.1f} {y:.1f} '
            f'L {x + 3:.1f} {y + 9:.1f} Z" fill="{ARROW}"/>')


def cloning_scheme(backbone: Piece | None, insert: Piece | None,
                   product_length: int | None = None,
                   dropped: int = 0) -> str:
    """The whole operation in one row: vector + insert → product.

    Each part appears as it is decided. Before an insert is chosen
    the row is the cut vector alone, which is the true state of the
    experiment and not a placeholder for one.
    """
    W, H = 920.0, 196.0
    bar_h, bar_y = 46.0, 86.0
    mid = bar_y + bar_h / 2
    label_y, lead_to = 34.0, bar_y

    body: list[str] = []
    if backbone is None:
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W:.0f}" '
                f'height="{H:.0f}" viewBox="0 0 {W:.0f} {H:.0f}"></svg>')

    whole = backbone.length + dropped
    #: Three molecules across, with room between for the glyphs.
    vec_w = 290.0
    gap_w = _scaled(dropped, whole, vec_w) if dropped else MIN_PIECE
    vec_x = 24.0
    # The bite sits two thirds along, which is where the eye lands.
    gap_at = vec_x + vec_w * 0.52

    body.append(_stadium(vec_x, bar_y, vec_w, bar_h, gap_at, gap_w, BACKBONE))
    # The gap's left lip is the backbone's right end and its right
    # lip the left end: the circle was opened out, so the two ends
    # that face each other across the gap are its two extremes.
    body.append(_tooth(gap_at, bar_y, backbone.right_strand,
                       backbone.right_over, +1, BACKBONE, -1))
    body.append(_tooth(gap_at + gap_w, bar_y, backbone.left_strand,
                       backbone.left_over, -1, BACKBONE, +1))
    body.append(_pair(gap_at, gap_at + gap_w, label_y, lead_to,
                      backbone.right, backbone.left))
    body.append(_size(vec_x + vec_w / 2, bar_y + bar_h + 22,
                      backbone.length, LABEL_INK))
    if backbone.name:
        body.append(
            f'<text x="{vec_x + vec_w / 2:.1f}" y="{bar_y + bar_h + 38:.1f}" '
            f'text-anchor="middle" font-size="11" font-weight="600" '
            f'fill="{LABEL_INK}">{_esc(backbone.name)}</text>')

    if insert is None:
        return _wrap(body, W, H)

    # ── the insert, lying flat between the two circles ──
    ins_w = max(MIN_PIECE, min(MAX_PIECE,
                               vec_w * insert.length / max(whole, 1)))
    plus_x = vec_x + vec_w + 34.0
    ins_x = plus_x + 34.0
    body.append(_glyph(plus_x, mid, "plus"))
    body.append(
        f'<line x1="{ins_x:.1f}" y1="{mid:.1f}" x2="{ins_x + ins_w:.1f}" '
        f'y2="{mid:.1f}" stroke="{INSERT}" stroke-width="9" '
        f'stroke-linecap="butt"/>')
    body.append(_tooth(ins_x, mid - 4.5, insert.left_strand,
                       insert.left_over, -1, INSERT, -1))
    body.append(_tooth(ins_x + ins_w, mid - 4.5, insert.right_strand,
                       insert.right_over, +1, INSERT, +1))
    body.append(_pair(ins_x, ins_x + ins_w, label_y + 20, mid,
                      insert.left, insert.right))
    body.append(_size(ins_x + ins_w / 2, mid + 30, insert.length, INSERT))
    if insert.name:
        body.append(
            f'<text x="{ins_x + ins_w / 2:.1f}" y="{mid + 46:.1f}" '
            f'text-anchor="middle" font-size="11" font-weight="600" '
            f'fill="{INSERT}">{_esc(insert.name)}</text>')

    if product_length is None:
        return _wrap(body, W, H)

    # ── the product, with the insert where the gap was ──
    arrow_x = ins_x + ins_w + 40.0
    out_x = arrow_x + 40.0
    out_w = min(vec_w, W - out_x - 24.0)
    body.append(_glyph(arrow_x, mid, "arrow"))
    out_gap_w = _scaled(insert.length, whole, out_w)
    out_gap_at = out_x + out_w * 0.52
    body.append(_stadium(out_x, bar_y, out_w, bar_h,
                         out_gap_at, out_gap_w, BACKBONE))
    # The insert sitting in the gap, drawn last so it reads as filling it.
    body.append(
        f'<line x1="{out_gap_at:.1f}" y1="{bar_y:.1f}" '
        f'x2="{out_gap_at + out_gap_w:.1f}" y2="{bar_y:.1f}" '
        f'stroke="{INSERT}" stroke-width="9" stroke-linecap="butt"/>')
    body.append(_pair(out_gap_at, out_gap_at + out_gap_w, label_y,
                      lead_to, backbone.right, backbone.left))
    body.append(_size(out_x + out_w / 2, bar_y + bar_h + 22,
                      product_length, LABEL_INK))
    return _wrap(body, W, H)


def _wrap(body: list[str], w: float, h: float) -> str:
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{w:.0f}" '
            f'height="{h:.0f}" viewBox="0 0 {w:.0f} {h:.0f}" '
            f'font-family="system-ui, -apple-system, Segoe UI, sans-serif" '
            f'role="img" aria-label="the cloning, as a diagram">'
            + "".join(body) + "</svg>")
