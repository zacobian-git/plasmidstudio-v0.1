"""Drawing a digest as the pieces it makes."""

import unittest

import demo.build_demo as build_demo
from app import api
from plasmid.render import CircularMap


class TestTheBrokenBackbone(unittest.TestCase):
    """A digest reads as a broken ring, not an intact one with marks
    on it. Where the enzyme binds and what pieces you get are
    different questions, and the gel answers the second."""

    def setUp(self):
        self.record = build_demo.build()

    def svg(self, cuts):
        return CircularMap(self.record).render(cuts=cuts)

    def test_without_cuts_the_backbone_is_one_circle(self):
        svg = self.svg(None)
        self.assertIn('<circle class="backbone"', svg)
        self.assertNotIn('class="backbone cut"', svg)

    def test_each_cut_divides_the_ring_into_one_more_piece(self):
        for cuts in ([2016], [2016, 2247], [100, 900, 1800, 2700]):
            with self.subTest(cuts=cuts):
                svg = self.svg(cuts)
                self.assertEqual(svg.count('class="backbone cut"'), len(cuts))
                self.assertNotIn('<circle class="backbone"', svg)

    def test_a_repeated_cut_position_counts_once(self):
        self.assertEqual(
            self.svg([2016, 2016, 2247]).count('class="backbone cut"'), 2)

    def test_many_close_cuts_still_leave_visible_pieces(self):
        """A fixed gap swallows a short fragment whole. Every arc has
        to survive, or the map loses a piece the gel will show."""
        svg = self.svg([0, 5, 10, 15, 20, 2000])
        self.assertEqual(svg.count('class="backbone cut"'), 6)


class TestTheDigestMapUsesEverySite(unittest.TestCase):

    def setUp(self):
        self.record = build_demo.build()

    def test_a_digest_map_is_broken_where_the_enzymes_cut(self):
        svg = api.map_svg(self.record, ["EcoRI", "BamHI"], cut=True)
        self.assertEqual(svg.count('class="backbone cut"'), 2)

    def test_an_ordinary_map_is_not_broken(self):
        svg = api.map_svg(self.record, ["EcoRI", "BamHI"])
        self.assertIn('<circle class="backbone"', svg)

    def test_it_counts_every_site_not_only_unique_cutters(self):
        """An enzyme that cuts twice makes two pieces. An ordinary
        map shows only the enzymes that cut once, because those are
        the ones you navigate by; a map of a digest that hid the rest
        would be showing the wrong molecule."""
        from plasmid.digest import find_sites, unique_cutters

        sites = find_sites(self.record.seq, ["AluI"])   # 17 of them
        self.assertGreater(len(sites), 1)
        self.assertEqual(unique_cutters(self.record.seq, ["AluI"]), [])

        svg = api.map_svg(self.record, ["AluI"], cut=True)
        places = {s.top_cut % len(self.record.seq) for s in sites}
        self.assertEqual(svg.count('class="backbone cut"'), len(places))


class TestTheProductMap(unittest.TestCase):

    def test_the_product_is_drawn_whole(self):
        """Those joints are the ligated ones. Drawing them broken
        would say the opposite of what happened."""
        record = build_demo.build()
        svg = api.cloning_product_svg(
            record, ["EcoRI", "BamHI"], None,
            record, ["EcoRI", "BamHI"], None, insert_type="CDS")
        self.assertTrue(svg)
        self.assertIn('<circle class="backbone"', svg)
        self.assertNotIn('class="backbone cut"', svg)

    def test_no_enzymes_means_no_map_rather_than_a_blank_one(self):
        record = build_demo.build()
        self.assertEqual(api.cloning_product_svg(
            record, [], None, record, [], None), "")
