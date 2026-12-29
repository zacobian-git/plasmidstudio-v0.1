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


class TestWhatTheWindowSaysBeforeYouChoose(unittest.TestCase):
    """A window that warns you about a choice you have not made yet
    teaches you to ignore its warnings."""

    def setUp(self):
        self.record = build_demo.build()

    def clone(self, venz, ienz, insert=None):
        return api.restriction_cloning_json(
            self.record, venz, None, insert or self.record, ienz, None)

    def test_nothing_chosen_is_not_a_failure(self):
        d = self.clone([], [])
        self.assertTrue(d["waiting"])
        self.assertFalse(d["ready"])

    def test_it_names_the_side_still_missing(self):
        self.assertIn("the insert", self.clone(["EcoRI"], [])["why"])
        self.assertIn("the vector", self.clone([], ["EcoRI"])["why"])
        both = self.clone([], [])["why"]
        self.assertIn("the vector", both)
        self.assertIn("the insert", both)

    def test_a_choice_that_does_not_cut_is_a_failure(self):
        """Chosen and useless is a different state from unchosen, and
        the window colours them differently."""
        # A site the demo does not carry.
        d = self.clone(["AbsI"], ["AbsI"])
        self.assertFalse(d["waiting"])
        self.assertIn("not cut", d["why"])

    def test_one_molecule_on_both_sides_is_called_out(self):
        self.assertTrue(self.clone([], [])["same_molecule"])

    def test_two_molecules_are_not(self):
        other = Record(DnaSeq("GAATTC" + "ACGT" * 50 + "GAATTC", False,
                              "donor"))
        self.assertFalse(self.clone(["EcoRI"], ["EcoRI"], other)
                         ["same_molecule"])


class TestTheCloningWindowsEnzymePickers(unittest.TestCase):
    """Six hundred enzymes in alphabetical order is not a list anyone
    clones from."""

    def setUp(self):
        import pathlib as _p

        self.static = (_p.Path(__file__).resolve().parent.parent
                       / "app" / "static")
        self.html = (self.static / "index.html").read_text()
        self.js = (self.static / "app.js").read_text()

    def test_each_side_has_a_named_set_picker(self):
        for ident in ('id="rc-vset"', 'id="rc-iset"'):
            self.assertIn(ident, self.html)

    def test_the_sets_are_the_main_windows_and_not_a_second_copy(self):
        """Written out again, the two would drift apart the first time
        a set was added to one of them."""
        self.assertIn("source.innerHTML", self.js)

    def test_each_side_counts_against_its_own_molecule(self):
        """Unique in the vector is not unique in the insert, and a
        count from the wrong molecule is a wrong answer stated
        confidently."""
        self.assertIn("labelCloningSets", self.js)
        self.assertIn("cloningCounts", self.js)

    def test_the_search_narrows_what_the_set_left(self):
        """Not back to all six hundred."""
        self.assertIn("fillCloningList(side)", self.js)

    def test_narrowing_a_set_does_not_unpick_an_enzyme(self):
        self.assertIn("const chosen = new Set(selectedMulti(list));", self.js)

    def test_the_fields_below_are_not_inside_the_enzyme_label(self):
        """They were: clicking "What is the insert?" focused the
        enzyme list, because the label above it never closed."""
        start = self.html.index('id="ws-rc"')
        end = self.html.index('id="rc-hint"', start)
        block = self.html[start:end]
        self.assertEqual(block.count("<label"), block.count("</label>"))


class TestTheSitesCallCanAnswerAboutAnyMolecule(unittest.TestCase):

    def test_it_takes_a_key(self):
        """The cloning window asks about the vector and the insert,
        neither of which need be the molecule on screen."""
        import pathlib as _p

        server = (_p.Path(__file__).resolve().parent.parent / "app"
                  / "server.py").read_text()
        route = server[server.index('if route == "/api/sites":'):]
        self.assertIn("SESSION.get(int(key))", route[:600])
