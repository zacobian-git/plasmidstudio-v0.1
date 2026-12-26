"""Sanger chromatogram rendering to SVG.

Why draw it at all
------------------
Clone checking is the thing most likely to make a lab switch to this
program, and until now it asked the operator to trust a Phred score. A
score is a summary; the trace is the evidence. A single clean peak and a
double peak under the same base call mean completely different things --
a real variant versus a mixed colony -- and no number distinguishes them.
The traces were already parsed and sitting unused in
``io_ab1.Trace.channels``.

Why on the server, in Python
----------------------------
The same reason the plasmid map is drawn here: the output is text, so it
diffs and it can be tested. Peak-to-base arithmetic is exactly the kind
of off-by-one that looks plausible on screen -- the wrong peak under the
right letter -- and a test is the only thing that catches it.

Conventions
-----------
The four channels keep the colours every sequencer and viewer has used
since ABI's own software: A green, C blue, G black, T red. A biologist
reads those without being told, and inventing a nicer palette would make
this the one viewer whose traces they have to think about.

The trimmed ends are drawn, greyed, rather than hidden. The low-quality
head and tail of a read are where a doubtful call most often sits, and a
viewer that silently crops them tells the operator that nothing is there.
"""

from __future__ import annotations

import html
from dataclasses import dataclass

from .io_ab1 import Trace, mott_trim

#: The channel colours, as every Sanger viewer draws them.
CHANNEL_COLOURS: dict[str, str] = {
    "A": "#1d9e4b",
    "C": "#1f5fd0",
    "G": "#1c1c1c",
    "T": "#d4342c",
}

#: Drawn in this order so the darker channels do not bury the lighter ones.
CHANNEL_ORDER = ("A", "C", "G", "T")

GRID = "#e6e9ec"
MUTED = "#8a9199"
TEXT = "#1c2024"
TRIMMED_FILL = "#f4f5f6"
MARK = "#b3261e"


class TraceRenderError(ValueError):
    """Raised when a trace cannot be drawn at all."""


@dataclass(frozen=True)
class TraceStyle:
    """How much room the drawing gets."""

    #: Horizontal pixels per sample point.
    sample_width: float = 2.2
    #: Height of the trace band itself.
    trace_height: float = 120.0
    #: Height of the quality bars under it; 0 leaves them out.
    quality_height: float = 26.0
    #: Room above the trace for the base letters and numbers.
    header_height: float = 34.0
    left_pad: float = 8.0
    right_pad: float = 8.0
    font_size: float = 11.0
    #: Phred score drawn as a full-height bar.
    quality_ceiling: int = 60


def _esc(text: str) -> str:
    return html.escape(text, quote=True)


def window_for(trace: Trace, centre: int, bases: int) -> tuple[int, int]:
    """A window of base calls around ``centre``, clamped to the read.

    ``centre`` is an index into the full, untrimmed read -- the same thing
    ``Difference.read_index`` holds -- so a caller can go from a reported
    difference to the peaks under it without arithmetic of its own.
    """
    if not trace.bases:
        raise TraceRenderError("this read has no base calls to draw")
    half = max(bases, 1) // 2
    start = max(0, min(centre - half, len(trace.bases) - bases))
    start = max(0, start)
    end = min(len(trace.bases), start + max(bases, 1))
    return start, end


def _sample_span(trace: Trace, first: int, last: int) -> tuple[int, int]:
    """The sample range covering base calls ``first``..``last`` inclusive."""
    peaks = trace.peak_locations
    if not peaks:
        raise TraceRenderError(
            "this read has base calls but no peak positions, so there is "
            "nothing to draw under them"
        )
    first = max(0, min(first, len(peaks) - 1))
    last = max(0, min(last, len(peaks) - 1))
    left = peaks[first]
    right = peaks[last]
    # Reach half a base past each edge so the outermost peaks are whole.
    pad = 0
    if last > first:
        pad = max(1, (right - left) // (2 * (last - first)))
    else:
        pad = 6
    return max(0, left - pad), right + pad


def chromatogram_svg(
    trace: Trace,
    centre: int = 0,
    bases: int = 40,
    *,
    mark: int | None = None,
    quality_cutoff: int = 20,
    style: TraceStyle | None = None,
) -> str:
    """Draw a window of a trace.

    ``centre`` and ``mark`` are indexes into the full read.  ``mark`` is the
    base under scrutiny; it gets a line through the trace and its letter
    boxed, because the whole point of opening this is to look at one base
    and a window of forty all look alike.
    """
    st = style or TraceStyle()
    if not trace.channels:
        raise TraceRenderError(
            "this read carries no channel data; it was not read from an "
            ".ab1 file, or the file held only base calls"
        )

    first, end = window_for(trace, centre, bases)
    last = max(first, end - 1)
    sample_from, sample_to = _sample_span(trace, first, last)
    span = max(1, sample_to - sample_from)

    width = st.left_pad + span * st.sample_width + st.right_pad
    quality_top = st.header_height + st.trace_height
    height = quality_top + (st.quality_height if trace.qualities else 0.0)

    def x_of(sample: float) -> float:
        return st.left_pad + (sample - sample_from) * st.sample_width

    # One scale for all four channels: the relative heights of the peaks
    # are the signal.  Scaling each channel to its own maximum would make a
    # faint contaminating peak look as tall as the real call.
    ceiling = 1
    for name in CHANNEL_ORDER:
        values = trace.channels.get(name) or []
        for i in range(max(0, sample_from), min(len(values), sample_to)):
            if values[i] > ceiling:
                ceiling = values[i]

    def y_of(value: float) -> float:
        top = st.header_height
        return top + st.trace_height * (1 - min(value, ceiling) / ceiling)

    parts: list[str] = []
    mark_x: float | None = None

    # The trimmed head and tail, drawn behind everything and greyed.
    trim_start, trim_end = (0, len(trace.bases))
    if trace.qualities:
        trim_start, trim_end = mott_trim(trace.qualities, cutoff=quality_cutoff)
        if trim_end <= trim_start:          # nothing survived the trim
            trim_start, trim_end = 0, 0
    peaks = trace.peak_locations
    for lo, hi in ((first, min(trim_start, end)), (max(trim_end, first), end)):
        if hi <= lo:
            continue
        x1 = x_of(peaks[lo] if lo < len(peaks) else sample_from)
        x2 = x_of(peaks[hi - 1] if hi - 1 < len(peaks) else sample_to)
        parts.append(
            f'<rect class="trimmed" x="{x1:.1f}" y="{st.header_height:.1f}" '
            f'width="{max(x2 - x1, 1):.1f}" height="{st.trace_height:.1f}" '
            f'fill="{TRIMMED_FILL}"/>'
        )

    parts.append(
        f'<line x1="0" y1="{quality_top:.1f}" x2="{width:.1f}" '
        f'y2="{quality_top:.1f}" stroke="{GRID}"/>'
    )

    # Quality bars, one per base call.
    if trace.qualities:
        bar_floor = quality_top + st.quality_height
        for index in range(first, end):
            score = trace.quality_at(index)
            if score <= 0:
                continue
            tall = st.quality_height * min(score, st.quality_ceiling) / st.quality_ceiling
            centre_x = x_of(peaks[index]) if index < len(peaks) else 0.0
            half = max(st.sample_width * 1.4, 2.0)
            shade = MUTED if score >= quality_cutoff else MARK
            parts.append(
                f'<rect x="{centre_x - half:.1f}" y="{bar_floor - tall:.1f}" '
                f'width="{half * 2:.1f}" height="{tall:.1f}" fill="{shade}" '
                f'opacity="{0.55 if score >= quality_cutoff else 0.8}"/>'
            )

    # The four traces.
    for name in CHANNEL_ORDER:
        values = trace.channels.get(name) or []
        if not values:
            continue
        points: list[str] = []
        for sample in range(max(0, sample_from), min(len(values), sample_to + 1)):
            points.append(f"{x_of(sample):.1f},{y_of(values[sample]):.1f}")
        if len(points) < 2:
            continue
        parts.append(
            f'<polyline class="channel channel-{name}" points="{" ".join(points)}" '
            f'fill="none" stroke="{CHANNEL_COLOURS[name]}" stroke-width="1.3" '
            f'stroke-linejoin="round"/>'
        )

    # Base letters, and a number every ten bases.
    for index in range(first, end):
        if index >= len(peaks):
            break
        centre_x = x_of(peaks[index])
        base = trace.bases[index]
        colour = CHANNEL_COLOURS.get(base.upper(), MUTED)
        if index == mark:
            mark_x = centre_x
            parts.append(
                f'<line x1="{centre_x:.1f}" y1="{st.header_height:.1f}" '
                f'x2="{centre_x:.1f}" y2="{quality_top:.1f}" stroke="{MARK}" '
                f'stroke-width="1" stroke-dasharray="3 2"/>'
            )
            parts.append(
                f'<rect x="{centre_x - 6:.1f}" y="{st.header_height - 17:.1f}" '
                f'width="12" height="15" rx="2" fill="none" stroke="{MARK}"/>'
            )
        parts.append(
            f'<text x="{centre_x:.1f}" y="{st.header_height - 5:.1f}" '
            f'text-anchor="middle" font-size="{st.font_size:.1f}" '
            f'font-family="ui-monospace, monospace" fill="{colour}">'
            f'{_esc(base)}</text>'
        )
        if (index + 1) % 10 == 0:
            parts.append(
                f'<text x="{centre_x:.1f}" y="{st.font_size:.1f}" '
                f'text-anchor="middle" font-size="{st.font_size - 2:.1f}" '
                f'font-family="ui-monospace, monospace" fill="{MUTED}">'
                f'{index + 1}</text>'
            )

    body = "".join(parts)
    # The viewer is narrower than the window, and the reason it was opened
    # is the marked base, so say where that base is and let the page scroll
    # to it.  Landing on the left edge of a forty-base window shows the
    # operator forty bases, none of them the one they clicked.
    marker = f' data-mark-x="{mark_x:.1f}"' if mark_x is not None else ""
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" '
        f'height="{height:.0f}" viewBox="0 0 {width:.1f} {height:.1f}" '
        f'role="img" aria-label="Sanger trace, bases {first + 1} to {end}"'
        f'{marker}>{body}</svg>'
    )
