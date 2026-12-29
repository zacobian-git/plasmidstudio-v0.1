"""Zooming the linear map: down to where the bases can be read.

The window is a second set of coordinates laid over the molecule's own,
which is where an off-by-one hides: a map can look right and name the base
next door. So the letters are checked against the sequence by position.
"""

import re
import unittest

from app import api
from app.server import _window_from
from plasmid import DnaSeq, Feature, Record, find_sites
from plasmid.render import LinearMap

BASES = "ACGTTGCAAGGCTTACCGAT" * 50


def record(circular=False):
    rec = Record(DnaSeq(BASES, circular=circular, name="z"))
    rec.features.append(Feature(100, 900, 1, "CDS", "longgene"))
    rec.features.append(Feature(950, 990, 1, "CDS", "faraway"))
    return rec


def strand(svg, name):
    found = re.search(
        rf'<text class="bases" data-strand="{name}" x="([^"]*)"[^>]*>(\w+)<', svg)
    return [float(v) for v in found[1].split()], found[2]


class TestLinearZoom(unittest.TestCase):

    def test_the_whole_map_has_no_letters(self):
        self.assertNotIn('class="bases"', LinearMap(record()).render())

    def test_a_little_zoom_is_not_enough_for_letters(self):
        svg = LinearMap(record()).render(window=(200, 400))
        self.assertNotIn('class="bases"', svg)

    def test_close_in_the_letters_are_the_right_ones(self):
        svg = LinearMap(record()).render(window=(200, 50), width=896)
        scale = (896 - 96) / 50
        xs, letters = strand(svg, "top")
        self.assertEqual(len(xs), len(letters))
        for x, letter in zip(xs, letters):
            at = 200 + (x - 48) / scale - 0.5
            self.assertAlmostEqual(at, round(at), places=1)
            self.assertEqual(letter, BASES[round(at)])

    def test_the_bottom_strand_is_the_complement(self):
        svg = LinearMap(record()).render(window=(200, 50))
        top_x, top = strand(svg, "top")
        bottom_x, bottom = strand(svg, "bottom")
        self.assertEqual(top_x, bottom_x)
        self.assertEqual(bottom, top.translate(str.maketrans("ACGT", "TGCA")))

    def test_the_letters_stop_at_the_ends(self):
        for window, wanted in (((0, 50), BASES[:53]), ((950, 50), BASES[947:])):
            svg = LinearMap(record()).render(window=window, width=896)
            self.assertEqual(strand(svg, "top")[1], wanted)

    def test_a_window_past_the_end_is_brought_back(self):
        svg = LinearMap(record()).render(window=(5000, 50))
        self.assertIn("951\u20131,000 of 1,000 bp", svg)

    def test_a_long_feature_keeps_its_name_in_sight(self):
        svg = LinearMap(record()).render(window=(200, 50))
        x = re.search(r'class="feature-label"[^>]* x="([-\d.]+)"', svg)[1]
        self.assertTrue(0 < float(x) < 900)

    def test_what_is_out_of_sight_is_not_drawn(self):
        self.assertNotIn("faraway", LinearMap(record()).render(window=(200, 50)))

    def test_a_site_out_of_the_window_is_left_out(self):
        bases = "A" * 300 + "GAATTC" + "A" * 300 + "GGATCC" + "A" * 300
        rec = Record(DnaSeq(bases, name="s"))
        svg = LinearMap(rec).render(
            sites=find_sites(rec.seq, ["EcoRI", "BamHI"]), window=(280, 50))
        self.assertIn('data-enzyme="EcoRI"', svg)
        self.assertNotIn('data-enzyme="BamHI"', svg)

    def test_a_circular_record_zooms_in_its_linear_view(self):
        svg = api.map_svg(record(circular=True), [], linear=True, window=(200, 50))
        self.assertIn('class="bases"', svg)

    def test_the_query_needs_all_of_the_window_or_none(self):
        full = {"win_first": ["5"], "win_span": ["50"], "win_width": ["800"]}
        self.assertEqual(_window_from(full), {"window": (5.0, 50.0), "width": 800.0})
        self.assertEqual(_window_from({"win_first": ["5"]}), {})
        self.assertEqual(_window_from({**full, "win_span": ["nan"]}), {})


if __name__ == "__main__":
    unittest.main()
