"""Primers as blue arrows, and the bases that light up when pointed at."""

import re
import unittest

from app import api
from plasmid import DnaSeq, Feature, Record, find_sites
from plasmid.render import CircularMap, LinearMap

BLUE = "#1f6fd6"
BASES = "ACGTTGCAAGGCTTACCGATCGATTAGCCATGCAAGTCTGAACCTGATCG" * 40


def record(strand=1, circular=True):
    rec = Record(DnaSeq(BASES, circular=circular, name="p"))
    rec.features.append(Feature(100, 900, 1, "CDS", "gene"))
    rec.features.append(Feature(300, 320, strand, "primer_bind", "F1"))
    return rec


def primer(svg):
    tag = re.search(r'<path class="feature primer"[^>]*>', svg)[0]
    path = re.search(r' d="M ([^"]*) Z"', tag)[1]
    return tag, [tuple(map(float, p.split())) for p in path.split(" L ")]


def band(svg, key):
    group = re.search(rf'data-hl-of="{key}"[^>]*>(.*?)</g>', svg)[1]
    first = float(re.search(r'data-first="([^"]*)"', svg)[1])
    scale = float(re.search(r'data-scale="([^"]*)"', svg)[1])
    base = lambda px: round((float(px) - 48) / scale + first)
    spans = [(base(x), base(float(x) + float(w))) for x, w in
             re.findall(r'<rect x="([^"]*)"[^>]*? width="([^"]*)"', group)]
    return spans, group, base


class TestPrimerArrows(unittest.TestCase):

    def test_blue_on_both_maps(self):
        for svg in (CircularMap(record()).render(sites=[]),
                    LinearMap(record(circular=False)).render()):
            self.assertIn(f'fill="{BLUE}"', primer(svg)[0])

    def test_the_head_points_the_way_the_primer_extends(self):
        for strand in (1, -1):
            _, points = primer(
                LinearMap(record(strand, circular=False)).render())
            tip = [p for p in points if [q[0] for q in points].count(p[0]) == 1]
            self.assertEqual(len(tip), 1)
            others = [p[0] for p in points if p != tip[0]]
            self.assertTrue(all((tip[0][0] - o) * strand > 0 for o in others))

    def test_a_short_primer_can_still_be_seen(self):
        _, points = primer(LinearMap(record(circular=False)).render())
        xs = [p[0] for p in points]
        self.assertAlmostEqual(max(xs) - min(xs), 18, places=1)

    def test_it_sits_outside_the_features_and_inside_the_labels(self):
        view = CircularMap(record())
        _, points = primer(view.render(sites=[]))
        radii = [(px * px + py * py) ** 0.5 for px, py in points]
        self.assertGreater(min(radii), view.feature_outer_radius)
        self.assertLess(max(radii), view.outer_radius)

    def test_a_map_without_primers_is_no_bigger(self):
        rec = record()
        rec.features.pop()
        view = CircularMap(rec)
        self.assertEqual(view.outer_radius, view.feature_outer_radius)


class TestKeepingAPair(unittest.TestCase):

    def test_the_pair_shown_is_the_pair_kept(self):
        import random
        rec = Record(DnaSeq("".join(random.Random(4).choices("ACGT", k=2000)),
                            circular=True, name="r"))
        shown = api.design_json(rec, 300, 900, limit=2)["pairs"][1]
        self.assertEqual(
            api.keep_primers_json(rec, 300, 900, 2, 1)["added"], ["F1", "R1"])
        for feature, side in zip(rec.features, ("forward", "reverse")):
            self.assertEqual(feature.extract(rec.seq), shown[side]["seq"])
        self.assertEqual(
            api.keep_primers_json(rec, 300, 900, 2, 1)["added"], [])
        with self.assertRaises(ValueError):
            api.keep_primers_json(rec, 300, 900, 2, 9)


class TestPointingAtThings(unittest.TestCase):

    def test_the_bands_wait_for_the_letters(self):
        """Nothing to mark until the bases are spelled out -- but the
        shapes still carry their keys, so red still works."""
        svg = LinearMap(record(circular=False)).render()
        self.assertNotIn("data-hl-of", svg)
        self.assertIn('data-hl="f1"', svg)

    def test_a_primer_lights_its_own_bases(self):
        svg = LinearMap(record(circular=False)).render(window=(290, 50))
        self.assertEqual(band(svg, "f1")[0], [(300, 320)])
        self.assertEqual(svg.count('data-hl="f1"'), 2)      # arrow and name

    def test_an_enzyme_lights_its_site_and_its_cut(self):
        rec = Record(DnaSeq("A" * 100 + "GAATTC" + "A" * 100, name="e"))
        svg = LinearMap(rec).render(
            sites=find_sites(rec.seq, ["EcoRI"]), window=(80, 50))
        spans, group, base = band(svg, "s0")
        self.assertEqual(spans, [(100, 106)])
        top, bottom = re.search(r'd="M (\S+) \S+ V \S+ H (\S+)', group).groups()
        self.assertEqual((base(top), base(bottom)), (101, 105))   # G^AATT_C

    def test_a_blocked_site_shows_no_cut(self):
        rec = Record(DnaSeq("A" * 100 + "GAATTC" + "A" * 100, name="e"))
        svg = LinearMap(rec).render(
            sites=find_sites(rec.seq, ["EcoRI"]), window=(80, 50),
            methylation=["blocked"])
        self.assertNotIn("cut-line", svg)

    def test_a_site_across_the_origin_lights_at_both_ends(self):
        seq = "TTC" + "A" * 60 + "GAA"
        rec = Record(DnaSeq(seq, circular=True, name="o"))
        sites = find_sites(rec.seq, ["EcoRI"])
        svg = LinearMap(api.linear_view(rec)).render(sites=sites)
        self.assertEqual(band(svg, "s0")[0], [(63, 66), (0, 3)])


class TestOneKeyPerThing(unittest.TestCase):
    """A shape, its name and the leader between them share a key, which is
    what lets the page turn all three red at once."""

    def cut_record(self, circular=True):
        rec = record(circular=circular)
        rec.features.append(Feature(1500, 1530, 1, "CDS", "tiny"))
        rec.seq = DnaSeq(BASES[:800] + "GAATTC" + BASES[806:],
                         circular=circular, name="p")
        return rec

    def test_the_circular_shape_name_and_leader_agree(self):
        rec = self.cut_record()
        svg = CircularMap(rec).render(sites=find_sites(rec.seq, ["EcoRI"]))
        # "tiny" is too short to be named on its own arc, so it is named
        # outside: shape, name, leader.
        self.assertEqual(svg.count('data-hl="f2"'), 3)
        self.assertEqual(svg.count('data-hl="s0"'), 2)   # name and leader

    def test_a_name_set_on_its_own_arc_still_carries_the_key(self):
        """It has no leader, so two mentions rather than three."""
        svg = CircularMap(record()).render(sites=[])
        self.assertEqual(svg.count('data-hl="f0"'), 2)

    def test_the_linear_map_agrees_with_the_circular_one(self):
        rec = self.cut_record(circular=False)
        svg = LinearMap(rec).render(sites=find_sites(rec.seq, ["EcoRI"]))
        self.assertEqual(svg.count('data-hl="f0"'), 2)   # bar and name
        self.assertEqual(svg.count('data-hl="s0"'), 2)   # name and leader

    def test_every_shape_a_pointer_can_land_on_is_named(self):
        from plasmid.orfs import find_orfs

        rec = self.cut_record()
        # Any prediction will do here; what is being checked is that each
        # one is named, not how believable it is.
        orfs = [(orf, "low") for orf in find_orfs(rec, min_aa=20)[:3]]
        for svg in (CircularMap(rec).render(
                        sites=find_sites(rec.seq, ["EcoRI"]), orfs=orfs),
                    LinearMap(self.cut_record(circular=False)).render(
                        sites=find_sites(rec.seq, ["EcoRI"]), orfs=orfs)):
            for tag in ("feature", "site-label", "feature-label", "orf",
                        "leader"):
                found = re.findall(
                    rf'<\w+ class="{tag}(?: \w+)?"[^>]*>', svg)
                self.assertTrue(found, tag)
                for element in found:
                    self.assertIn("data-hl=", element, tag)


if __name__ == "__main__":
    unittest.main()


class TestOligosThatAreNotOnTheMolecule(unittest.TestCase):
    """The PCR window's pair lives in a text box and nowhere else,
    and it still has to appear on the map -- which is the view people
    navigate by, and the one that answers "where does this land"
    without reading a number."""

    def setUp(self):
        self.rec = Record(DnaSeq(BASES, circular=True, name="p"))
        self.rec.features.append(Feature(100, 900, 1, "CDS", "gene"))
        self.pair = [(300, 322, 1, "Mine-F", BASES[300:322]),
                     (800, 822, -1, "Mine-R", BASES[800:822])]

    def test_they_are_drawn_on_both_shapes(self):
        for linear in (False, True):
            with self.subTest(linear=linear):
                svg = api.map_svg(self.rec, linear=linear, primers=self.pair)
                self.assertIn("Mine-F", svg)
                self.assertIn("Mine-R", svg)

    def test_the_molecule_is_not_quietly_annotated(self):
        """A map is a view. Asking to see something must not add it to
        the record, or the next export carries primers nobody saved."""
        before = len(self.rec.features)
        api.map_svg(self.rec, primers=self.pair)
        self.assertEqual(len(self.rec.features), before)

    def test_the_amplicon_rides_clear_of_the_features(self):
        """Not the selection band. That lies on the backbone, where
        the features are, so an amplicon spanning a gene is a few
        pixels of edge showing round a block of colour."""
        svg = api.map_svg(self.rec, primers=self.pair, amplicon=(300, 822))
        arc = re.search(r'<path class="amplicon"[^>]*d="[^"]*"', svg)
        self.assertIsNotNone(arc)
        radius = float(re.search(r'A ([\d.]+) ', arc[0])[1])
        outer = CircularMap(self.rec).feature_outer_radius
        self.assertGreater(radius, outer)

    def test_an_amplicon_crossing_the_origin_is_two_bars_on_a_line(self):
        """This view is the circle unrolled at base 1, and a span that
        runs off the end and back in is two pieces here, not one."""
        svg = api.map_svg(self.rec, linear=True, amplicon=(1900, 100))
        self.assertEqual(len(re.findall(r'class="amplicon"', svg)), 2)
        # One tick at each real end, not at the edges of the drawing.
        self.assertEqual(len(re.findall(r'class="amplicon-end"', svg)), 2)

    def test_the_canvas_grows_for_the_bar_rather_than_clipping_it(self):
        plain = CircularMap(self.rec)
        plain.render()
        with_bar = CircularMap(self.rec)
        with_bar.render(amplicon=(300, 822))
        self.assertGreater(with_bar.outer_radius, plain.outer_radius)


class TestSpellingAnOligoOutOverTheSequence(unittest.TestCase):
    """Zoomed in far enough to read the bases, the question stops
    being "where is the primer" and becomes "does it fit here", and
    one base is the whole answer."""

    def setUp(self):
        self.rec = Record(DnaSeq(BASES, circular=True, name="p"))

    def spelt(self, svg):
        return re.findall(r'<text class="primer-base[^"]*"[^>]*>(.)</text>',
                          svg)

    def zoomed(self, primers):
        return api.map_svg(self.rec, linear=True, primers=primers,
                           window=(290.0, 60.0), width=900.0)

    def test_a_forward_oligo_is_spelt_out_base_for_base(self):
        bases = BASES[300:322]
        svg = self.zoomed([(300, 322, 1, "F", bases)])
        self.assertEqual("".join(self.spelt(svg)), bases)

    def test_a_reverse_oligo_lies_along_the_bottom_strand(self):
        """It is written 3'-to-5' across the page, so the caller
        hands it over in left-to-right order and it stands over the
        bases it actually pairs with."""
        from plasmid.seq import reverse_complement

        oligo = reverse_complement(BASES[300:322])
        svg = self.zoomed([(300, 322, -1, "R", oligo[::-1])])
        bottom = re.search(r'data-strand="bottom"[^>]*>([ACGT]+)<', svg)[1]
        self.assertIn("".join(self.spelt(svg)), bottom)

    def test_a_base_that_does_not_pair_is_marked(self):
        bases = list(BASES[300:322])
        bases[5] = "A" if bases[5] != "A" else "C"
        svg = self.zoomed([(300, 322, 1, "F", "".join(bases))])
        self.assertEqual(len(re.findall(r'primer-base is-off', svg)), 1)

    def test_it_sits_beside_the_template_rather_than_over_it(self):
        """One letter on top of another compares nothing, and
        comparing them is the point of this zoom."""
        svg = self.zoomed([(300, 322, 1, "F", BASES[300:322])])
        top = float(re.search(
            r'data-strand="top" x="[^"]*" y="(-?[\d.]+)"', svg)[1])
        rows = {float(y) for y in re.findall(
            r'class="primer-base[^"]*" x="-?[\d.]+" y="(-?[\d.]+)"', svg)}
        self.assertEqual(len(rows), 1)
        self.assertNotEqual(rows.pop(), top)

    def test_nothing_is_spelt_out_before_the_bases_are(self):
        """Below that zoom there is no letter to stand over."""
        svg = api.map_svg(self.rec, linear=True,
                          primers=[(300, 322, 1, "F", BASES[300:322])])
        self.assertEqual(self.spelt(svg), [])

    def test_the_numbers_move_down_for_a_reverse_oligo(self):
        """They sat exactly where its row goes, and a coordinate
        printed through an oligo is two unreadable things instead of
        one of each."""
        from plasmid.seq import reverse_complement

        oligo = reverse_complement(BASES[300:322])[::-1]
        plain = self.zoomed([(300, 322, 1, "F", BASES[300:322])])
        under = self.zoomed([(300, 322, -1, "R", oligo)])
        y_of = lambda svg: min(float(y) for y in re.findall(  # noqa: E731
            r'<text x="-?[\d.]+" y="(-?[\d.]+)" font-size="9.0"', svg))
        self.assertGreater(y_of(under), y_of(plain))
