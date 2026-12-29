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
        """Rebuilding the options would drop the choice the filter
        hides, so narrowing the set would un-pick it silently."""
        self.assertIn("const had = select.value;", self.js)

    def test_a_double_digest_is_two_named_slots(self):
        """Not "pick several from a list of 652", which does not say
        that a double digest is two enzymes."""
        for ident in ('id="rc-venz1"', 'id="rc-venz2"',
                      'id="rc-ienz1"', 'id="rc-ienz2"'):
            self.assertIn(ident, self.html)

    def test_a_slot_greys_out_what_the_other_holds(self):
        """The same enzyme twice is one digest written as two."""
        self.assertIn("taken: held[1 - i]", self.js)

    def test_a_single_digest_can_still_be_asked_for(self):
        """One cut on a circle is a real, if non-directional,
        cloning, and the blank entry is how you ask for it."""
        self.assertIn("blank: true", self.js)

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


class TestCuttingOneSideOfACloning(unittest.TestCase):
    """Step 1 and step 2 ask the same question of two molecules: what
    did these enzymes do to this one. An enzyme that does nothing is
    the failure the step exists to catch -- left to the fragment list
    it shows up as "one piece, the whole plasmid", which is the right
    answer to a question nobody asked."""

    def setUp(self):
        self.record = build_demo.build()

    def test_a_real_double_digest_is_ready(self):
        d = api.cloning_cut_json(self.record, ["EcoRI", "BamHI"])
        self.assertTrue(d["ready"])
        self.assertEqual(len(d["fragments"]), 2)
        self.assertEqual(d["absent"], [])

    def test_an_enzyme_with_no_site_is_named(self):
        d = api.cloning_cut_json(self.record, ["AbsI"])
        self.assertFalse(d["ready"])
        self.assertEqual(d["absent"], ["AbsI"])
        self.assertEqual(d["warnings"][0]["kind"], "absent")
        self.assertIn("AbsI", d["warnings"][0]["text"])

    def test_one_dud_spoils_a_pair(self):
        """Half a digest is not a digest."""
        d = api.cloning_cut_json(self.record, ["EcoRI", "AbsI"])
        self.assertFalse(d["ready"])
        self.assertEqual(d["absent"], ["AbsI"])

    def test_a_methylated_site_is_not_a_cut(self):
        """And the reason is worth naming: the same enzyme works on
        DNA from a strain without the methylase."""
        d = api.cloning_cut_json(self.record, ["MboI"], dna_source="dam+dcm+")
        self.assertEqual(d["blocked"], ["MboI"])
        self.assertEqual(d["warnings"][0]["kind"], "blocked")
        self.assertIn("methylation", d["warnings"][0]["text"])

    def test_a_single_cut_is_allowed_but_called_out(self):
        """One cut on a circle is a real, if non-directional,
        cloning. Blocking it would turn a caveat into a refusal."""
        d = api.cloning_cut_json(self.record, ["EcoRI"])
        self.assertTrue(d["ready"])
        self.assertIn("single", [w["kind"] for w in d["warnings"]])


class TestWhatAStickyEndLooksLike(unittest.TestCase):
    """Which strand sticks out is the whole point: two 5' ends
    anneal, a 5' and a 3' do not, however alike the letters look
    written out in one line."""

    def cut(self, names):
        seq = DnaSeq("AAAAGAATTCTTTTTTCTGCAGAAAACCCC" * 3, True, "t")
        return api.cloning_cut_json(Record(seq), names)

    def test_a_five_prime_overhang_protrudes_on_top_at_the_left(self):
        f = self.cut(["EcoRI"])["fragments"][0]
        self.assertEqual(f["left"]["sticky"]["strand"], "top")
        self.assertEqual(f["left"]["sticky"]["overhang"], "AATT")

    def test_and_on_the_bottom_at_the_right(self):
        f = self.cut(["EcoRI"])["fragments"][0]
        self.assertEqual(f["right"]["sticky"]["strand"], "bottom")

    def test_a_three_prime_overhang_does_the_opposite(self):
        f = self.cut(["PstI"])["fragments"][0]
        self.assertEqual(f["left"]["sticky"]["strand"], "bottom")
        self.assertEqual(f["right"]["sticky"]["strand"], "top")

    def test_the_protruding_bases_are_the_pieces_own(self):
        """Where its top strand runs on, the overhang is the start of
        its own sequence -- drawn from anywhere else the picture
        would not be of this piece."""
        d = self.cut(["EcoRI"])
        f = d["fragments"][0]
        sticky = f["left"]["sticky"]
        self.assertTrue(sticky["flank"])
        self.assertEqual(len(sticky["flank"]), 6)

    def test_a_blunt_end_has_no_stagger_to_draw(self):
        f = self.cut(["SmaI"])["fragments"]
        if f:
            self.assertEqual(f[0]["left"]["sticky"]["strand"], "")


class TestTheJoinsAreAnsweredNotRedrawn(unittest.TestCase):

    def setUp(self):
        self.vector = build_demo.build()
        self.insert = Record(DnaSeq(
            "GAATTC" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "GGATCC",
            False, "GFP"))

    def test_both_joins_anneal_on_a_real_directional_clone(self):
        d = api.restriction_cloning_json(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None)
        self.assertTrue(d["ready"])
        self.assertEqual(len(d["junctions"]), 2)
        for join in d["junctions"]:
            self.assertTrue(join["anneals"], join)

    def test_the_join_follows_the_orientation_actually_chosen(self):
        """The piece is flipped in one of the two products. A diagram
        that always drew the unflipped pairing would call a ligation
        that works a mismatch."""
        d = api.restriction_cloning_json(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None)
        self.assertEqual(d["product"]["sense"], -1)
        self.assertTrue(all(j["anneals"] for j in d["junctions"]))

    def test_each_side_of_a_join_carries_its_own_picture(self):
        d = api.restriction_cloning_json(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None)
        join = d["junctions"][0]
        self.assertIn("sticky", join["left"])
        self.assertIn("sticky", join["right"])
        # One of each, which is what annealing is.
        self.assertNotEqual(join["left"]["sticky"]["strand"],
                            join["right"]["sticky"]["strand"])


class TestTheProductCanBeOpened(unittest.TestCase):
    """A product you can see but not open is a picture of an
    experiment, not its result."""

    def setUp(self):
        self.vector = build_demo.build()
        self.insert = Record(DnaSeq(
            "GAATTC" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "GGATCC",
            False, "GFP"))

    def test_it_comes_back_as_a_record(self):
        rec = api.cloning_product_record(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None,
            insert_type="CDS", insert_label="GFP")
        self.assertTrue(rec.seq.circular)
        self.assertEqual(len(rec.seq), 5563)
        self.assertIn("GFP", [f.label for f in rec.features])

    def test_the_sizes_add_up(self):
        """5,269 bp of backbone and a 294 bp insert, and nothing
        else, is what 5,563 means."""
        cut = api.cloning_cut_json(self.vector, ["EcoRI", "BamHI"])
        backbone = max(f["length"] for f in cut["fragments"])
        piece = max(f["length"] for f in
                    api.cloning_cut_json(self.insert,
                                         ["EcoRI", "BamHI"])["fragments"])
        rec = api.cloning_product_record(
            self.vector, ["EcoRI", "BamHI"], None,
            self.insert, ["EcoRI", "BamHI"], None)
        self.assertEqual(len(rec.seq), backbone + piece)

    def test_ends_that_do_not_meet_are_refused_rather_than_guessed(self):
        with self.assertRaises(ValueError):
            api.cloning_product_record(
                self.vector, ["EcoRI"], None,
                self.insert, ["AbsI"], None)


class TestTheWizardIsThreeSteps(unittest.TestCase):

    def setUp(self):
        import pathlib as _p

        static = _p.Path(__file__).resolve().parent.parent / "app" / "static"
        self.html = (static / "index.html").read_text()
        self.js = (static / "app.js").read_text()

    def test_there_are_three_stages_and_a_stepper(self):
        self.assertIn('id="rc-steps"', self.html)
        self.assertEqual(self.html.count('class="rc-stage"'), 3)

    def test_a_step_cannot_be_skipped_before_it_is_done(self):
        """Its own decision is the point of the step; carried past
        unmade it becomes a default nobody chose."""
        self.assertIn("function rcStepDone(", self.js)
        self.assertIn("next.disabled = !rcStepDone(RC.step)", self.js)

    def test_a_blocked_step_says_what_is_missing(self):
        self.assertIn("function rcWhyBlocked(", self.js)

    def test_the_insert_can_be_pasted_rather_than_opened_first(self):
        """A PCR product or a synthesised gene was never a tab."""
        self.assertIn('id="rc-paste-seq"', self.html)
        self.assertIn("rcPasteInsert", self.js)

    def test_a_pasted_insert_becomes_a_real_molecule(self):
        """Not a string this one window holds privately."""
        self.assertIn("openInTab(", self.js)

    def test_the_product_can_be_opened_and_exported(self):
        for ident in ('id="rc-save"', 'id="rc-export"'):
            self.assertIn(ident, self.html)

    def test_the_sizes_are_given_rather_than_left_to_be_subtracted(self):
        self.assertIn("function rcSizes(", self.js)
        for row in ("Vector, whole", "Backbone kept", "Insert piece",
                    "Product"):
            self.assertIn(row, self.js)

    def test_one_writer_owns_the_nav_hint(self):
        """Two would fight over it."""
        self.assertEqual(self.js.count("$('rc-hint')"), 1)
