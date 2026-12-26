"""Tests for chromatogram rendering and the peak arithmetic behind it.

The point of drawing a trace is to let somebody judge one disputed base,
so the thing that must be right is which peak sits under which call --
and on a reverse-strand read that is not the obvious arithmetic.  A wrong
answer there shows a confident peak under a base it does not belong to,
which is worse than showing nothing: it is evidence for the wrong
conclusion.  Hence the end-to-end tests at the bottom, which go from a
built read through validate_clone to the sample the renderer marks.
"""

from __future__ import annotations

import random
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.align import read_index_of, validate_clone  # noqa: E402
from plasmid.features import Record  # noqa: E402
from plasmid.io_ab1 import Trace  # noqa: E402
from plasmid.render_trace import (  # noqa: E402
    CHANNEL_COLOURS,
    _sample_span,
    TraceRenderError,
    TraceStyle,
    chromatogram_svg,
    window_for,
)
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402

SPACING = 12          # samples between one base call and the next


def synthetic_trace(bases: str, qualities: list[int] | None = None,
                    name: str = "read") -> Trace:
    """A trace with one clean peak per base, at a regular spacing.

    Regular spacing is not what a sequencer produces, and that is the
    point: it makes the expected geometry arithmetic, so a test can say
    which sample a peak should be at instead of eyeballing a picture.
    """
    peaks = [SPACING // 2 + i * SPACING for i in range(len(bases))]
    total = len(bases) * SPACING + SPACING
    channels = {b: [20] * total for b in "ACGT"}
    for index, base in enumerate(bases):
        at = peaks[index]
        for offset in range(-4, 5):
            sample = at + offset
            if 0 <= sample < total:
                channels[base][sample] = 1000 - abs(offset) * 180
    return Trace(
        bases=bases,
        qualities=qualities if qualities is not None else [50] * len(bases),
        sample_name=name,
        channels=channels,
        peak_locations=peaks,
    )


def sample_of_x(x: float, style: TraceStyle, sample_from: int) -> float:
    return (x - style.left_pad) / style.sample_width + sample_from


class TestWindow(unittest.TestCase):
    def setUp(self):
        self.trace = synthetic_trace("ACGT" * 50)

    def test_a_window_is_centred_on_the_base_asked_for(self):
        start, end = window_for(self.trace, 100, 40)
        self.assertEqual(end - start, 40)
        self.assertLessEqual(start, 100)
        self.assertLess(100, end)

    def test_a_window_at_the_start_does_not_run_off_the_front(self):
        start, end = window_for(self.trace, 2, 40)
        self.assertEqual((start, end), (0, 40))

    def test_a_window_at_the_end_does_not_run_off_the_back(self):
        start, end = window_for(self.trace, 199, 40)
        self.assertEqual(end, 200)
        self.assertEqual(start, 160)

    def test_a_window_wider_than_the_read_is_the_whole_read(self):
        short = synthetic_trace("ACGTACG")
        self.assertEqual(window_for(short, 3, 40), (0, 7))

    def test_a_read_with_no_bases_cannot_be_drawn(self):
        with self.assertRaises(TraceRenderError):
            window_for(Trace(bases=""), 0, 40)


class TestWhatIsRefused(unittest.TestCase):
    def test_a_trace_with_no_channels_says_what_is_missing(self):
        trace = Trace(bases="ACGT", qualities=[40] * 4)
        with self.assertRaises(TraceRenderError) as caught:
            chromatogram_svg(trace)
        self.assertIn("no channel data", str(caught.exception))

    def test_channels_without_peak_positions_say_so(self):
        trace = Trace(bases="ACGT", channels={"A": [1, 2, 3]}, peak_locations=[])
        with self.assertRaises(TraceRenderError) as caught:
            chromatogram_svg(trace)
        self.assertIn("peak positions", str(caught.exception))


class TestDrawing(unittest.TestCase):
    def setUp(self):
        self.trace = synthetic_trace("ACGT" * 25)
        self.svg = chromatogram_svg(self.trace, centre=20, bases=20)

    def test_it_is_an_svg(self):
        self.assertTrue(self.svg.startswith("<svg "))
        self.assertTrue(self.svg.endswith("</svg>"))
        self.assertIn('xmlns="http://www.w3.org/2000/svg"', self.svg)

    def test_all_four_channels_are_drawn(self):
        for base in "ACGT":
            self.assertIn(f'class="channel channel-{base}"', self.svg)

    def test_the_channels_keep_the_colours_every_viewer_uses(self):
        """A green, C blue, G black, T red -- not ours to redesign."""
        self.assertEqual(CHANNEL_COLOURS["A"], "#1d9e4b")
        self.assertEqual(CHANNEL_COLOURS["C"], "#1f5fd0")
        self.assertEqual(CHANNEL_COLOURS["G"], "#1c1c1c")
        self.assertEqual(CHANNEL_COLOURS["T"], "#d4342c")
        for base in "ACGT":
            self.assertIn(CHANNEL_COLOURS[base], self.svg)

    def test_the_window_is_labelled_for_a_screen_reader(self):
        self.assertIn('aria-label="Sanger trace, bases 11 to 30"', self.svg)

    def test_one_letter_is_drawn_per_base_in_the_window(self):
        letters = re.findall(r'<text [^>]*monospace[^>]*>([ACGT])</text>', self.svg)
        self.assertEqual(len(letters), 20)
        self.assertEqual("".join(letters), self.trace.bases[10:30])

    def test_a_number_appears_every_ten_bases(self):
        self.assertIn(">20</text>", self.svg)
        self.assertIn(">30</text>", self.svg)

    def test_the_width_follows_the_number_of_bases(self):
        narrow = chromatogram_svg(self.trace, centre=20, bases=10)
        wide = chromatogram_svg(self.trace, centre=20, bases=40)
        self.assertLess(_width(narrow), _width(wide))


class TestTheMark(unittest.TestCase):
    """The reason the window is open is one base; it has to be findable."""

    def test_the_marked_base_gets_a_line_and_a_box(self):
        trace = synthetic_trace("ACGT" * 25)
        svg = chromatogram_svg(trace, centre=50, bases=20, mark=50)
        self.assertIn('stroke-dasharray="3 2"', svg)
        self.assertEqual(svg.count('stroke-dasharray="3 2"'), 1)

    def test_the_marks_position_is_published_so_the_page_can_scroll_to_it(self):
        """Landing on the left edge shows forty bases, none of them the one."""
        trace = synthetic_trace("ACGT" * 25)
        style = TraceStyle()
        svg = chromatogram_svg(trace, centre=50, bases=41, mark=50, style=style)
        found = re.search(r'data-mark-x="([\d.]+)"', svg)
        self.assertIsNotNone(found)
        first, end = window_for(trace, 50, 41)
        sample_from, _to = _sample_span(trace, first, end - 1)
        self.assertAlmostEqual(
            sample_of_x(float(found.group(1)), style, sample_from),
            trace.peak_locations[50], delta=0.6)

    def test_an_unmarked_window_publishes_no_position(self):
        trace = synthetic_trace("ACGT" * 25)
        self.assertNotIn("data-mark-x", chromatogram_svg(trace, centre=50, bases=20))

    def test_nothing_is_marked_when_nothing_was_asked_for(self):
        trace = synthetic_trace("ACGT" * 25)
        self.assertNotIn('stroke-dasharray',
                         chromatogram_svg(trace, centre=50, bases=20))

    def test_the_mark_sits_over_the_peak_of_that_base(self):
        """The whole feature is worthless if the line is one peak out."""
        trace = synthetic_trace("ACGT" * 25)
        style = TraceStyle()
        svg = chromatogram_svg(trace, centre=50, bases=21, mark=50, style=style)
        line = re.search(r'<line x1="([\d.]+)" y1="[\d.]+" x2="[\d.]+" '
                         r'y2="[\d.]+" stroke="#b3261e"', svg)
        self.assertIsNotNone(line)
        first, end = window_for(trace, 50, 21)
        sample_from, _to = _sample_span(trace, first, end - 1)
        drawn = sample_of_x(float(line.group(1)), style, sample_from)
        self.assertAlmostEqual(drawn, trace.peak_locations[50], delta=0.6)
        # And it is NOT over either neighbour, which is the failure mode
        # that would otherwise look perfectly convincing.
        self.assertNotAlmostEqual(drawn, trace.peak_locations[49], delta=1.0)
        self.assertNotAlmostEqual(drawn, trace.peak_locations[51], delta=1.0)


class TestTrimmedEnds(unittest.TestCase):
    """Hiding them would tell the operator nothing is there."""

    def setUp(self):
        self.bases = "ACGT" * 50
        qualities = [5] * 30 + [50] * 140 + [5] * 30
        self.trace = synthetic_trace(self.bases, qualities)

    def test_the_trimmed_head_is_shaded(self):
        svg = chromatogram_svg(self.trace, centre=10, bases=40)
        self.assertIn('class="trimmed"', svg)

    def test_the_confident_middle_is_not(self):
        svg = chromatogram_svg(self.trace, centre=100, bases=40)
        self.assertNotIn('class="trimmed"', svg)

    def test_the_trimmed_tail_is_shaded(self):
        svg = chromatogram_svg(self.trace, centre=190, bases=40)
        self.assertIn('class="trimmed"', svg)


class TestQualityBars(unittest.TestCase):
    def test_bars_are_drawn_when_the_file_has_scores(self):
        trace = synthetic_trace("ACGT" * 25)
        self.assertIn('opacity="0.55"', chromatogram_svg(trace, centre=20, bases=20))

    def test_a_bad_base_is_flagged_in_the_warning_colour(self):
        bases = "ACGT" * 25
        qualities = [50] * 100
        qualities[20] = 6
        trace = synthetic_trace(bases, qualities)
        svg = chromatogram_svg(trace, centre=20, bases=20)
        self.assertIn('fill="#b3261e" opacity="0.8"', svg)

    def test_a_read_without_scores_gets_no_bar_strip(self):
        trace = synthetic_trace("ACGT" * 25, qualities=[])
        svg = chromatogram_svg(trace, centre=20, bases=20)
        self.assertLess(_height(svg), _height(
            chromatogram_svg(synthetic_trace("ACGT" * 25), centre=20, bases=20)))


class TestReadIndexArithmetic(unittest.TestCase):
    """Which base of the file a reported difference refers to."""

    def test_a_forward_read_counts_straight_through(self):
        from plasmid.align import Difference

        d = Difference("mismatch", 100, "A", "G", read_position=17)
        self.assertEqual(read_index_of(d, 1, 200), 17)

    def test_a_reverse_read_counts_from_the_other_end(self):
        from plasmid.align import Difference

        d = Difference("mismatch", 100, "A", "G", read_position=17)
        self.assertEqual(read_index_of(d, -1, 200), 182)


class TestEndToEnd(unittest.TestCase):
    """From a built read, through validate_clone, to the peak drawn."""

    def setUp(self):
        rng = random.Random(7)
        self.reference = "".join(rng.choice("ACGT") for _ in range(900))
        self.record = Record(DnaSeq(self.reference, circular=True, name="p"))
        # Pick a base that is actually different from the one there, or
        # the "mutant" is the reference and the test proves nothing.
        self.at = 300
        self.new_base = next(b for b in "ACGT" if b != self.reference[self.at])
        self.mutated = (self.reference[:self.at] + self.new_base
                        + self.reference[self.at + 1:])

    def build(self, read_bases: str, reverse: bool) -> Trace:
        """A trace with poor ends, so trimming really happens."""
        if reverse:
            read_bases = reverse_complement(read_bases)
        qualities = ([5] * 25 + [55] * (len(read_bases) - 50) + [5] * 25)
        return synthetic_trace(read_bases, qualities, name="r")

    def check(self, trace: Trace):
        report = validate_clone(self.record, [trace])
        self.assertEqual(len(report.results), 1)
        return report.results[0]

    def test_a_forward_read_points_at_the_base_it_called(self):
        read = self.mutated[200:500]
        trace = self.build(read, reverse=False)
        result = self.check(trace)
        confident = result.confident_differences
        self.assertEqual(len(confident), 1)
        difference = confident[0]
        self.assertEqual(difference.ref_position, self.at)
        self.assertIsNotNone(difference.read_index)
        # The base at that index in the FILE is what the read called.
        self.assertEqual(trace.bases[difference.read_index], difference.read_base)

    def test_a_reverse_read_points_at_the_base_it_called(self):
        """The case the arithmetic exists for."""
        read = self.mutated[200:500]
        trace = self.build(read, reverse=True)
        result = self.check(trace)
        self.assertEqual(result.alignment.strand, -1)
        confident = result.confident_differences
        self.assertEqual(len(confident), 1)
        difference = confident[0]
        self.assertEqual(difference.ref_position, self.at)
        # Read on the bottom strand, so the file holds the complement of
        # the base reported against the top strand.
        self.assertEqual(trace.bases[difference.read_index],
                         reverse_complement(difference.read_base))

    def test_the_peak_under_that_index_can_be_drawn_and_marked(self):
        trace = self.build(self.mutated[200:500], reverse=True)
        difference = self.check(trace).confident_differences[0]
        svg = chromatogram_svg(trace, centre=difference.read_index, bases=21,
                               mark=difference.read_index)
        self.assertIn('stroke-dasharray="3 2"', svg)
        self.assertTrue(svg.startswith("<svg "))

    def test_the_trim_start_is_reported_so_the_index_can_be_rebuilt(self):
        trace = self.build(self.reference[200:500], reverse=False)
        result = self.check(trace)
        self.assertGreater(result.trim_start, 0)
        self.assertEqual(result.trim_start + result.trimmed_length <= len(trace.bases),
                         True)


def _width(svg: str) -> float:
    return float(re.search(r'width="([\d.]+)"', svg).group(1))


def _height(svg: str) -> float:
    return float(re.search(r'height="([\d.]+)"', svg).group(1))


if __name__ == "__main__":
    unittest.main()
