"""The cloning, drawn as one picture.

The band is the only place the three steps are shown as one
operation, so what it leaves out it leaves out everywhere.
"""

import re
import unittest

from plasmid.scheme import CROWDED, MIN_PIECE, Piece, cloning_scheme

VECTOR = Piece(5269, "EcoRI", "BamHI", "pKSAS-IgG1-HC")
INSERT = Piece(294, "EcoRI", "BamHI", "GFP")


class TestItDrawsWhatHasBeenDecided(unittest.TestCase):
    """And only that. A product drawn before the ends are known to
    join would be a promise rather than a result."""

    def test_nothing_chosen_is_an_empty_frame(self):
        svg = cloning_scheme(None, None)
        self.assertIn("<svg", svg)
        self.assertNotIn("<path", svg)

    def test_a_cut_vector_alone_is_a_complete_picture(self):
        svg = cloning_scheme(VECTOR, None)
        self.assertIn("EcoRI", svg)
        self.assertIn("5,269 bp", svg)
        self.assertNotIn("GFP", svg)

    def test_the_insert_joins_it_when_chosen(self):
        svg = cloning_scheme(VECTOR, INSERT)
        self.assertIn("GFP", svg)
        self.assertIn("294 bp", svg)

    def test_the_product_appears_only_once_it_is_real(self):
        without = cloning_scheme(VECTOR, INSERT)
        with_it = cloning_scheme(VECTOR, INSERT, 5563, 231)
        self.assertNotIn("5,563 bp", without)
        self.assertIn("5,563 bp", with_it)


class TestTheSizesAreWrittenOn(unittest.TestCase):
    """Because the shapes are not to scale, and a reader who measures
    a schematic gets a wrong answer confidently."""

    def test_every_molecule_carries_its_length(self):
        svg = cloning_scheme(VECTOR, INSERT, 5563, 231)
        for bp in ("5,269 bp", "294 bp", "5,563 bp"):
            self.assertIn(bp, svg)

    def test_a_tiny_insert_is_still_visible(self):
        """At true scale a 60 bp insert in a 10 kb vector is under a
        pixel, and a picture of nothing is not a picture."""
        svg = cloning_scheme(Piece(10000, "A", "B"), Piece(60, "A", "B"))
        self.assertIn("60 bp", svg)
        widths = [abs(float(b) - float(a)) for a, b in
                  re.findall(r'<line x1="([\d.]+)"[^>]*x2="([\d.]+)"[^>]*'
                             r'stroke="#ee3b24"', svg)]
        self.assertTrue(any(w >= MIN_PIECE for w in widths), widths)

    def test_a_huge_insert_does_not_dwarf_the_backbone(self):
        svg = cloning_scheme(Piece(500, "A", "B"), Piece(40000, "A", "B"))
        self.assertIn("40,000 bp", svg)


class TestTwoCutsCloseTogetherStayReadable(unittest.TestCase):
    """A double digest puts two names a few pixels apart, which is
    exactly where the names matter most."""

    def test_crowded_names_lean_apart(self):
        svg = cloning_scheme(VECTOR, None, dropped=10)
        self.assertIn('text-anchor="end"', svg)
        self.assertIn('text-anchor="start"', svg)

    def test_names_with_room_stay_centred(self):
        svg = cloning_scheme(Piece(1000, "EcoRI", "BamHI"), None,
                             dropped=900)
        self.assertNotIn('text-anchor="end"', svg)

    def test_the_line_still_points_at_the_cut(self):
        """Leaning the name must not move the leader off the site it
        names, or the picture says the cut is somewhere it is not."""
        svg = cloning_scheme(VECTOR, None, dropped=10)
        verticals = re.findall(
            r'<line x1="([\d.]+)" y1="[\d.]+" x2="([\d.]+)" y2="([\d.]+)"',
            svg)
        upright = [(a, b) for a, b, y in verticals if a == b]
        self.assertTrue(upright)

    def test_an_unnamed_end_draws_no_leader(self):
        """A blunt end from no enzyme has nothing to point at."""
        svg = cloning_scheme(Piece(900, "", ""), None)
        # Only the size is written: no name, so no leader and no label.
        self.assertEqual(svg.count("<text"), 1)
        self.assertIn("900 bp", svg)


class TestTheStaggerIsDrawn(unittest.TestCase):
    """Drawn as a clean butt end -- which is what a single line
    gives you -- a 5' and a 3' overhang look identical, and telling
    them apart is the whole reason anyone looks at an end."""

    STICKY = Piece(5269, "EcoRI", "BamHI", "v", "top", "bottom",
                   "AATT", "GATC")

    def test_each_sticky_end_gets_a_protruding_strand(self):
        svg = cloning_scheme(self.STICKY, None, dropped=231)
        self.assertEqual(svg.count("<rect"), 2)

    def test_the_protruding_bases_are_written_on(self):
        svg = cloning_scheme(self.STICKY, None, dropped=231)
        self.assertIn("AATT", svg)
        self.assertIn("GATC", svg)

    def test_a_blunt_end_has_no_stagger_to_draw(self):
        svg = cloning_scheme(Piece(900, "SmaI", "SmaI", "v"), None)
        self.assertNotIn("<rect", svg)

    def test_the_two_strands_sit_on_opposite_sides_of_the_duplex(self):
        """Which is what makes them two strands and not one."""
        svg = cloning_scheme(self.STICKY, None, dropped=231)
        ys = [float(y) for y in re.findall(r'<rect [^>]*y="([\d.]+)"', svg)]
        self.assertEqual(len(ys), 2)
        self.assertNotEqual(ys[0], ys[1])

    def test_a_ligated_product_has_no_free_ends(self):
        """Teeth on the product would draw a join that did not
        happen."""
        svg = cloning_scheme(self.STICKY, INSERT, 5563, 231)
        product = svg[svg.rindex("5,563 bp") - 2000:]
        self.assertNotIn("<rect", product)


class TestItIsLegibleOnItsOwn(unittest.TestCase):

    def test_it_says_what_it_is(self):
        self.assertIn('role="img"', cloning_scheme(VECTOR, None))
        self.assertIn("aria-label", cloning_scheme(VECTOR, None))

    def test_names_are_escaped(self):
        """A molecule called <script> is a name, not markup."""
        svg = cloning_scheme(Piece(900, "<i>", "", "<script>"), None)
        self.assertNotIn("<script>", svg)
        self.assertIn("&lt;script&gt;", svg)

    def test_the_backbone_and_the_insert_are_told_apart_by_colour(self):
        svg = cloning_scheme(VECTOR, INSERT, 5563, 231)
        self.assertIn("#1b9bd1", svg)
        self.assertIn("#ee3b24", svg)

    def test_the_crowding_threshold_is_wider_than_the_smallest_piece(self):
        """Otherwise the narrowest gap it can draw never triggers the
        leaning it exists for."""
        self.assertGreater(CROWDED, MIN_PIECE)


class TestTheRouteTakesNumbersNotMolecules(unittest.TestCase):
    """The three parts are decided in three different steps, and a
    step has to draw what it knows without waiting for the rest."""

    def setUp(self):
        from app import api

        self.svg = api.cloning_scheme_svg

    def test_nothing_known_is_still_valid(self):
        self.assertIn("<svg", self.svg({}))

    def test_a_vector_alone(self):
        out = self.svg({"blen": ["5269"], "bleft": ["EcoRI"],
                        "bright": ["BamHI"], "dropped": ["231"]})
        self.assertIn("EcoRI", out)

    def test_junk_does_not_raise(self):
        for bad in ({"blen": ["abc"]}, {"blen": ["-5"]},
                    {"blen": ["99"], "ilen": ["x"]}):
            self.assertIn("<svg", self.svg(bad))


class TestTheBasesAtACutAreReadable(unittest.TestCase):
    """The overhang was written centred on the tooth, and the leader
    carrying the enzyme's name comes straight down onto that same
    point: the name's line was drawn through the bases."""

    CUT = Piece(5269, "EcoRI", "BamHI", "pKSAS-IgG1-HC",
                left_strand="top", right_strand="top",
                left_over="AATT", right_over="GATC")

    def labels(self, svg):
        """Every bit of text, with where it sits and which way it
        runs from there."""
        return [(float(x), anchor, body) for x, anchor, body in re.findall(
            r'<text x="([-\d.]+)"[^>]*text-anchor="(\w+)"[^>]*>([^<]*)</text>',
            svg)]

    def leaders(self, svg):
        """Where each vertical leader line stands."""
        return [float(x) for x in re.findall(
            r'<line x1="([-\d.]+)" y1="[\d.]+" x2="\1" ', svg)]

    def test_no_overhang_is_written_under_a_leader(self):
        svg = cloning_scheme(self.CUT, None)
        stems = self.leaders(svg)
        self.assertTrue(stems)
        for x, anchor, body in self.labels(svg):
            if body not in ("AATT", "GATC"):
                continue
            with self.subTest(bases=body):
                self.assertNotEqual(anchor, "middle")
                self.assertTrue(
                    all(abs(x - stem) >= 2.0 for stem in stems),
                    f"{body} sits on a leader at {x}")

    def test_the_two_overhangs_are_written_away_from_each_other(self):
        """Set between the cuts they can print one over the other:
        the gap a double digest leaves is only a few pixels wide."""
        svg = cloning_scheme(self.CUT, None)
        written = {body: (x, anchor)
                   for x, anchor, body in self.labels(svg)
                   if body in ("AATT", "GATC")}
        self.assertEqual(len(written), 2)
        anchors = {anchor for _, anchor in written.values()}
        self.assertEqual(anchors, {"start", "end"})
        # The one anchored "end" runs leftwards, so it must be the
        # one standing to the left.
        left = next(x for x, a in written.values() if a == "end")
        right = next(x for x, a in written.values() if a == "start")
        self.assertLess(left, right)

    def test_the_insert_keeps_its_bases_off_its_own_leaders(self):
        insert = Piece(294, "EcoRI", "BamHI", "GFP",
                       left_strand="top", right_strand="top",
                       left_over="AATT", right_over="GATC")
        svg = cloning_scheme(self.CUT, insert)
        stems = self.leaders(svg)
        for x, _, body in self.labels(svg):
            if body in ("AATT", "GATC"):
                self.assertTrue(
                    all(abs(x - stem) >= 2.0 for stem in stems))

    def test_a_tooth_on_its_own_still_centres_its_bases(self):
        """Nothing asked it to lean, so nothing moves: the default
        is the picture as it was."""
        from plasmid.scheme import _tooth

        svg = _tooth(100.0, 50.0, "top", "AATT", +1, "#000")
        self.assertIn('text-anchor="middle"', svg)


if __name__ == "__main__":
    unittest.main()
