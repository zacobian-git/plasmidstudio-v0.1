"""Restriction cloning: the two ways a ligation succeeds and is wrong.

Cut-and-ligate already enumerates products. What it cannot tell you
is that a reaction will work and give you something you did not want,
because every product it lists is real. That is what this view is
for.
"""

import unittest

import demo.build_demo as build_demo
from app import api
from plasmid import DnaSeq, Record


class TestRestrictionCloning(unittest.TestCase):

    def setUp(self):
        self.record = build_demo.build()

    def clone(self, venz, ienz, vpiece=None, ipiece=None):
        return api.restriction_cloning_json(
            self.record, venz, vpiece, self.record, ienz, ipiece)

    def test_two_different_enzymes_give_one_orientation(self):
        d = self.clone(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertTrue(d["ready"])
        self.assertTrue(d["directional"])
        self.assertIn("one orientation only", d["summary"])

    def test_one_enzyme_warns_that_the_vector_closes_on_itself(self):
        """The colonies you would pick carry empty vector. The
        product list cannot show this: re-circularised vector is not
        among the products of vector-plus-insert."""
        d = self.clone(["EcoRI"], ["EcoRI"])
        kinds = {w["kind"] for w in d["warnings"]}
        self.assertIn("self-ligation", kinds)
        text = next(w["text"] for w in d["warnings"]
                    if w["kind"] == "self-ligation")
        self.assertIn("Dephosphorylate", text)

    def test_one_enzyme_warns_about_orientation(self):
        """Both products are real, so neither is an error -- but half
        the clones carry the insert backwards and that is worth
        saying before the ligation, not after the sequencing."""
        d = self.clone(["EcoRI"], ["EcoRI"])
        self.assertFalse(d["directional"])
        self.assertIn("orientation", {w["kind"] for w in d["warnings"]})
        self.assertIn("either orientation", d["summary"])

    def test_incompatible_ends_say_which_ends(self):
        """Rather than an empty product list."""
        d = self.clone(["EcoRI"], ["HindIII"])
        self.assertFalse(d["ready"])
        self.assertIn("do not match", d["why"])
        self.assertIn("AATT", d["why"])
        self.assertIn("AGCT", d["why"])

    def test_the_self_ligation_warning_survives_a_failed_ligation(self):
        """The vector still closes on itself whether or not the
        insert fits, and that is the reaction that will dominate."""
        d = self.clone(["EcoRI"], ["HindIII"])
        self.assertIn("self-ligation", {w["kind"] for w in d["warnings"]})

    def test_enzymes_that_do_not_cut_say_which_side(self):
        d = self.clone([], ["EcoRI"])
        self.assertFalse(d["ready"])
        self.assertIn("vector", d["why"].lower())

    def test_the_chosen_pieces_are_reported(self):
        """"Largest" is a guess about intent -- a fair default for a
        backbone and a weak one for an insert, which is usually the
        smaller piece when excised from a carrier. So the choice is
        shown, not applied quietly."""
        d = self.clone(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertIn("chosen", d)
        self.assertIn("vector", d["chosen"])
        self.assertIn("insert", d["chosen"])

    def test_a_different_piece_can_be_asked_for(self):
        d = self.clone(["EcoRI", "BamHI"], ["EcoRI", "BamHI"], ipiece=0)
        self.assertEqual(d["chosen"]["insert"], 0)

    def test_a_piece_that_is_not_there_is_refused(self):
        d = self.clone(["EcoRI", "BamHI"], ["EcoRI", "BamHI"], ipiece=99)
        self.assertFalse(d["ready"])
        self.assertIn("not in the digest", d["why"])

    def test_both_sides_list_every_piece_with_its_ends(self):
        d = self.clone(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        for side in ("vector", "insert"):
            with self.subTest(side=side):
                self.assertTrue(d[side]["fragments"])
                first = d[side]["fragments"][0]
                for key in ("index", "length", "left", "right"):
                    self.assertIn(key, first)
                self.assertTrue(first["left"]["label"])


class TestTwoDifferentMolecules(unittest.TestCase):
    """The ordinary case: a piece of one plasmid into another."""

    def setUp(self):
        self.vector = build_demo.build()
        # GAATTC ... GGATCC, so EcoRI and BamHI each cut once.
        bases = ("TTGAATTCGG" + "ACGT" * 40 + "GGATCCTT" + "TACG" * 40)
        self.insert = Record(DnaSeq(bases, circular=True, name="pSmall"))

    def test_a_directional_clone_across_two_molecules(self):
        d = api.restriction_cloning_json(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None)
        self.assertTrue(d["ready"])
        self.assertEqual(d["vector"]["name"], self.vector.seq.name)
        self.assertEqual(d["insert"]["name"], "pSmall")
        self.assertTrue(d["products"])

    def test_the_product_is_as_long_as_its_parts(self):
        d = api.restriction_cloning_json(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None)
        pieces = (d["vector"]["fragments"][d["chosen"]["vector"]]["length"]
                  + d["insert"]["fragments"][d["chosen"]["insert"]]["length"])
        self.assertEqual(d["products"][0]["length"], pieces)
