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
        self.html = (self.static / "index.html").read_text(encoding="utf-8")
        self.js = (self.static / "app.js").read_text(encoding="utf-8")

    def test_every_slot_is_a_combobox(self):
        """It was a search box over two shut dropdowns, with a set
        filter above that. Typing in the box changed nothing anyone
        could see, because the matches were inside a list that was
        closed. The popup is under the typing now."""
        for slot in ("rc-venz1", "rc-venz2", "rc-ienz1", "rc-ienz2"):
            with self.subTest(slot=slot):
                self.assertIn(f'id="{slot}-search"', self.html)
                self.assertIn(f'id="{slot}-list"', self.html)
                self.assertIn(f'aria-controls="{slot}-list"', self.html)

    def test_the_select_behind_each_one_is_hidden(self):
        """It is the model, not the control: showing both would be
        two pickers over one value, which is how they disagree."""
        import re

        for slot in ("rc-venz1", "rc-venz2", "rc-ienz1", "rc-ienz2"):
            with self.subTest(slot=slot):
                tag = re.search(r'<select id="' + slot + r'"[^>]*>', self.html)
                self.assertIsNotNone(tag)
                self.assertIn("hidden", tag.group(0))

    def test_the_set_filter_and_the_search_box_are_gone(self):
        """A third place to ask which enzymes are worth considering,
        after the main window and the digest window, about a third
        molecule again."""
        for gone in ('id="rc-vset"', 'id="rc-iset"',
                     'id="rc-venz-search"', 'id="rc-ienz-search"'):
            with self.subTest(gone=gone):
                self.assertNotIn(gone, self.html)
        for gone in ("cloningSet", "labelCloningSets", "countCloningEnzymes",
                     "chooseCloningSet", "cloningKeep"):
            with self.subTest(gone=gone):
                self.assertNotIn(gone, self.js)

    def test_the_window_opens_with_nothing_chosen(self):
        """It opened on the first two tabs open, which is a cloning
        nobody asked for: two names already sitting in the boxes read
        as a decision made rather than one waiting to be."""
        fill = self.js.split("async function refreshWorkspaceMolecules")[1]
        fill = fill.split("\n}")[0]
        self.assertIn("fill('rc-vector', { blank: true })", fill)
        self.assertIn("fill('rc-insert', { blank: true })", fill)
        # And the piece columns say what to do rather than sitting
        # empty, which under a heading reads as "no pieces".
        self.assertIn("and the pieces appear here", self.js)

    def test_the_hidden_select_holds_the_whole_catalogue(self):
        """Which is what lets the popup narrow freely: the choice
        underneath it can never be filtered away."""
        self.assertIn("fillCloningList(side)", self.js)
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
                  / "server.py").read_text(encoding="utf-8")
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
        self.html = (static / "index.html").read_text(encoding="utf-8")
        self.js = (static / "app.js").read_text(encoding="utf-8")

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
        """Through the window's Save menu, which every window has.
        They were three buttons of this window's own -- Open as a new
        molecule, Download GenBank, Download the protocol -- beside a
        menu already holding the same three things for the other two
        windows."""
        for ident in ('id="ws-product"', 'id="ws-piece"', 'id="ws-report"'):
            self.assertIn(ident, self.html)
        for gone in ('id="rc-save"', 'id="rc-export"', 'id="rc-report"'):
            self.assertNotIn(gone, self.html)

    def test_the_menu_knows_what_this_window_makes(self):
        body = self.js[self.js.index("function wsPieceList("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("'construct'", body)
        self.assertIn("/api/cloning/piece.gb", body)
        self.assertIn("/api/cloningsave", body)

    def test_the_sizes_are_given_rather_than_left_to_be_subtracted(self):
        self.assertIn("function rcSizes(", self.js)
        for row in ("Vector, whole", "Backbone kept", "Insert piece",
                    "Product"):
            self.assertIn(row, self.js)

    def test_one_writer_owns_the_nav_hint(self):
        """Two would fight over it."""
        self.assertEqual(self.js.count("$('rc-hint')"), 1)


class TestWhatToDoAtTheBench(unittest.TestCase):
    """The window asks for two enzymes, and the chart that says
    whether two enzymes can share a tube was already in the repo.
    Not asking it sent people to the bench without a buffer."""

    def setUp(self):
        self.record = build_demo.build()

    def tips(self, names, **kw):
        return api.cloning_cut_json(self.record, names, **kw)["tips"]

    def kinds(self, names, **kw):
        return [t["kind"] for t in self.tips(names, **kw)]

    def test_a_workable_pair_names_its_buffer(self):
        tip = self.tips(["EcoRI", "BamHI"])[0]
        self.assertEqual(tip["kind"], "buffer")
        self.assertIn("NEBuffer", tip["head"])
        self.assertIn("37", tip["text"])

    def test_the_buffer_is_the_one_the_chart_recommends(self):
        """Not the highest pair of percentages: EcoRI and BamHI both
        read 100% in r2.1 and both carry a star warning there."""
        both = api.double_digest_json("EcoRI", "BamHI")
        self.assertIn(both["recommended"], self.tips(["EcoRI", "BamHI"])[0]["head"])

    def test_one_enzyme_on_a_circle_asks_for_a_phosphatase(self):
        """A warning without its remedy is half a message: without
        this the plate is mostly empty vector."""
        tip = [t for t in self.tips(["EcoRI"]) if t["kind"] == "phosphatase"]
        self.assertTrue(tip)
        self.assertIn("rSAP", tip[0]["text"])

    def test_the_insert_is_not_dephosphorylated(self):
        """It needs its phosphates to be joined. Advice that stops
        the ligation is worse than no advice."""
        self.assertNotIn("phosphatase", self.kinds(["EcoRI"], side="insert"))

    def test_a_digest_that_is_not_happening_gets_no_advice(self):
        """Bench advice beside "this enzyme has no site" reads as
        though the digest were going ahead."""
        self.assertEqual(self.tips(["EcoRI", "AbsI"]), [])

    def test_no_enzymes_is_not_an_occasion_for_advice(self):
        self.assertEqual(self.tips([]), [])


class TestTheSuggestedProtocol(unittest.TestCase):

    def setUp(self):
        self.vector = build_demo.build()
        self.insert = Record(DnaSeq(
            "GAATTC" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "GGATCC",
            False, "GFP"))

    def run_it(self, venz, ienz, insert=None):
        return api.restriction_cloning_json(
            self.vector, venz, None, insert or self.insert, ienz, None)

    def test_a_working_cloning_gets_one(self):
        d = self.run_it(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        titles = [s["title"] for s in d["protocol"]]
        self.assertEqual(titles[0], "Digest the vector")
        self.assertIn("Ligate", titles)
        self.assertIn("Transform and check", titles)

    def test_the_digest_step_names_the_whole_molecule(self):
        """You digest the plasmid, not the backbone. A protocol that
        names the backbone's length tells you to cut something you
        do not have yet."""
        d = self.run_it(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertIn("5,500 bp", d["protocol"][0]["text"])
        self.assertNotIn("5,269 bp", d["protocol"][0]["text"])

    def test_the_mass_of_insert_follows_from_the_two_lengths(self):
        """The one number here that is genuinely about these
        molecules, and the one a person writes down."""
        d = self.run_it(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        ligate = [s for s in d["protocol"] if s["title"] == "Ligate"][0]
        want = round(api.LIGATION_VECTOR_NG * 294 / 5269
                     * api.LIGATION_RATIO)
        self.assertIn(f"{want} ng", ligate["text"])

    def test_a_self_closing_vector_is_told_to_dephosphorylate(self):
        insert = Record(DnaSeq(
            "GAATTC" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "GAATTC",
            False, "GFP"))
        d = self.run_it(["EcoRI"], ["EcoRI"], insert)
        self.assertIn("Dephosphorylate the vector",
                      [s["title"] for s in d["protocol"]])

    def test_a_directional_cloning_is_not(self):
        """Dephosphorylating a backbone whose ends cannot meet costs
        yield for nothing."""
        d = self.run_it(["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertNotIn("Dephosphorylate the vector",
                         [s["title"] for s in d["protocol"]])

    def test_a_cloning_that_cannot_work_gets_no_protocol(self):
        """A recipe for an experiment nobody can run."""
        d = self.run_it(["EcoRI"], ["AbsI"])
        self.assertEqual(d.get("protocol", []), [])

    def test_the_page_marks_it_as_advice(self):
        import pathlib as _p

        js = (_p.Path(__file__).resolve().parent.parent / "app" / "static"
              / "app.js").read_text(encoding="utf-8")
        self.assertIn("not a validated protocol", js)


class TestWhetherTheCheckDigestWillWork(unittest.TestCase):
    """Two enzymes leaving the same overhang ligate happily and can
    leave a junction neither one reads. Told to check such a clone
    with the enzyme you cut with, you get one band and bin a correct
    construct."""

    def setUp(self):
        self.vector = build_demo.build()

    def clone(self, venz, ienz, insert_seq):
        return api.restriction_cloning_json(
            self.vector, venz, None,
            Record(DnaSeq(insert_seq, False, "GFP")), ienz, None)

    def check_step(self, d):
        return [s for s in d["protocol"]
                if s["title"] == "Transform and check"][0]["text"]

    def test_a_surviving_junction_gets_the_ordinary_advice(self):
        """The plasmid's own two halves go back together as they
        came apart."""
        d = api.restriction_cloning_json(
            self.vector, ["EcoRI", "BamHI"], 0,
            self.vector, ["EcoRI", "BamHI"], 1)
        self.assertIn("two bands", self.check_step(d))

    def test_a_destroyed_junction_says_so(self):
        """BamHI and BglII both leave GATC; the junction reads
        GGATCT, which is neither of them."""
        d = self.clone(["BamHI"], ["BglII"],
                       "AGATCT" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "AGATCT")
        text = self.check_step(d)
        self.assertNotIn("two bands", text)
        self.assertIn("will not cut this clone back open", text)

    def test_it_asks_about_the_junctions_not_the_molecule(self):
        """An enzyme can have sites elsewhere on the product and
        still not cut the insert out. Counting sites anywhere
        answers a different question, reassuringly."""
        d = self.clone(["BamHI"], ["BglII"],
                       "AGATCT" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "AGATCT")
        self.assertNotIn("two bands", self.check_step(d))

    def test_with_nothing_usable_it_sends_you_to_pcr(self):
        d = self.clone(["BamHI"], ["BglII"],
                       "AGATCT" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "AGATCT")
        self.assertIn("colony PCR", self.check_step(d))


class TestAnEnzymeWithNoSiteIsNotADeadEnd(unittest.TestCase):
    """Ligation cares about the overhang, not the name above it."""

    INSERT = Record(DnaSeq(
        "TTAGATCTAA" + "ATGGCTAGCAAAGGTGAAGAACTG" * 12 + "TTTGATCAAA",
        False, "GFP"))

    def test_it_offers_what_leaves_the_same_end(self):
        found = api.compatible_partners(self.INSERT, ["BamHI"])
        names = [r["name"] for r in found]
        for partner in ("BglII", "BclI"):
            self.assertIn(partner, names)

    def test_every_one_of_them_actually_cuts_this_molecule(self):
        """A compatible end you cannot make is not a route."""
        for r in api.compatible_partners(self.INSERT, ["BamHI"]):
            self.assertGreater(r["cuts"], 0)

    def test_the_overhang_is_what_they_share(self):
        for r in api.compatible_partners(self.INSERT, ["BamHI"]):
            self.assertEqual(r["overhang"], "GATC")
            self.assertEqual(r["kind"], "5'")

    def test_the_fewest_sites_come_first(self):
        """One site is what a cloning wants; a six-cutter is noise."""
        counts = [r["cuts"] for r in api.compatible_partners(
            self.INSERT, ["BamHI"])]
        self.assertEqual(counts, sorted(counts))

    def test_a_three_prime_end_is_not_offered_for_a_five_prime_one(self):
        """They look alike written in one line and do not anneal."""
        for r in api.compatible_partners(self.INSERT, ["KpnI"]):
            self.assertEqual(r["kind"], "3'")

    def test_the_warning_carries_the_offer(self):
        d = api.cloning_cut_json(self.INSERT, ["BamHI"], side="insert")
        text = [w for w in d["warnings"] if w["kind"] == "absent"][0]["text"]
        self.assertIn("BglII", text)
        self.assertIn("GATC", text)

    def test_an_enzyme_nothing_matches_still_says_pick_another(self):
        found = api.compatible_partners(
            Record(DnaSeq("ATGC" * 60, False, "flat")), ["NotI"])
        self.assertEqual(found, [])


class TestTheNamesABenchTypes(unittest.TestCase):
    """REBASE files one enzyme per specificity as the prototype, so a
    table built from prototypes drops whichever name people use."""

    def test_the_restored_names_are_there(self):
        from plasmid import enzymes

        for name in ("DpnII", "AlwI", "NsiI", "KasI", "NciI", "BanI"):
            self.assertIsNotNone(enzymes.get(name))

    def test_each_agrees_with_the_enzyme_that_displaced_it(self):
        """DpnII lost to MboI, and they cut the same site the same
        way -- which is why one of them vanished."""
        from plasmid import enzymes

        a, b = enzymes.get("DpnII"), enzymes.get("MboI")
        self.assertEqual((a.site, a.cut_top, a.cut_bottom),
                         (b.site, b.cut_top, b.cut_bottom))

    def test_the_curated_set_is_one_you_can_buy(self):
        """TliI and Tsp509I are on NEB's chart and have no supplier
        in REBASE 612, so they are not here."""
        from plasmid import enzymes

        every = enzymes.all_enzymes()
        if not any(e.suppliers for e in enzymes._REBASE.values()):
            self.skipTest("table built without --with-references")
        for name in enzymes.ENZYMES:
            self.assertTrue(every[name].available, name)


class TestTheProductSaysWhatIsOnIt(unittest.TestCase):
    """A GenBank file usually leaves ``label`` empty.

    The name is in ``/gene``, ``/product`` or ``/label``, and
    ``display_label`` is what reads it. The product panel read the raw
    field instead, so a real pET-28a listed sixteen features carried
    over and called fifteen of them "(unnamed)" -- every one of which
    the map beside it was naming correctly.
    """

    def setUp(self):
        from plasmid import Feature

        seq = DnaSeq("GAATTC" + "ACGT" * 60 + "GGATCC" + "TTGA" * 60,
                     circular=True, name="named-in-qualifiers")
        self.record = Record(seq=seq)
        # Named the way readers actually name things: nothing in the
        # label field, the name in a qualifier.
        self.record.features.append(Feature(
            start=10, end=70, strand=1, type="CDS",
            qualifiers={"gene": ["KanR"]}))
        self.record.features.append(Feature(
            start=250, end=330, strand=1, type="rep_origin",
            qualifiers={"label": ["ori"]}))
        self.record.features.append(Feature(
            start=340, end=400, strand=-1, type="promoter",
            qualifiers={"product": ["T7 promoter"]}))

    def clone(self):
        return api.restriction_cloning_json(
            self.record, ["EcoRI", "BamHI"], None,
            self.record, ["EcoRI", "BamHI"], None)

    def test_carried_over_features_keep_their_names(self):
        product = self.clone().get("product")
        self.assertIsNotNone(product)
        named = {f["label"] for f in product["features"]}
        self.assertFalse(
            any(not name for name in named),
            f"a carried-over feature came through nameless: {named}")
        self.assertTrue({"KanR", "ori", "T7 promoter"} & named)

    def test_a_feature_a_cut_went_through_is_named(self):
        """It is the one the user most needs to recognise: it is the
        annotation the reaction destroyed."""
        for entry in self.clone().get("product", {}).get("broken", []):
            with self.subTest(type=entry["type"]):
                self.assertTrue(entry["label"])

    def test_a_feature_that_went_out_with_the_other_piece_is_named(self):
        for entry in self.clone().get("product", {}).get("removed", []):
            with self.subTest(type=entry["type"]):
                self.assertTrue(entry["label"])

    def test_the_fragment_list_says_what_is_on_each_piece(self):
        """Which it could not before: restriction_fragments is handed a
        DnaSeq, which carries no annotations, so Fragment.features was
        declared and never filled and every piece came back anonymous.
        Two 2 kb fragments are told apart by what is on them."""
        data = api.cloning_cut_json(self.record, ["EcoRI", "BamHI"])
        listed = {name for f in data["fragments"] for name in f["features"]}
        self.assertTrue({"KanR", "ori", "T7 promoter"} & listed)
        self.assertNotIn("CDS", listed)       # the type, standing in for a name

    def test_a_feature_a_cut_runs_through_is_on_neither_piece(self):
        """Half a promoter is not a promoter, and listing it on the
        piece that holds half of it would say the piece still works."""
        from plasmid import Feature

        self.record.features.append(Feature(
            start=100, end=400, strand=1, type="misc_feature",
            qualifiers={"label": ["straddles the BamHI site"]}))
        data = api.cloning_cut_json(self.record, ["EcoRI", "BamHI"])
        listed = {name for f in data["fragments"] for name in f["features"]}
        self.assertNotIn("straddles the BamHI site", listed)

    def test_turning_a_fragment_over_turns_its_features_over(self):
        """Orientation is decided by flipping pieces about. If the
        annotations did not come with them, the product map would
        describe the fragment's other face."""
        from plasmid import cloning

        piece = cloning.restriction_fragments(
            self.record.seq, ["EcoRI", "BamHI"],
            features=self.record.features)[0]
        self.assertTrue(piece.features)
        flipped = piece.flipped()
        self.assertEqual(len(flipped.features), len(piece.features))
        n = len(piece.seq)
        for before, after in zip(piece.features, reversed(flipped.features)):
            with self.subTest(name=before.display_label):
                self.assertEqual(after.start, n - before.end)
                self.assertEqual(after.end, n - before.start)
                self.assertEqual(after.strand, -before.strand)


class TestThePanelsFillAsSoonAsAMoleculeIsPicked(unittest.TestCase):
    """Choosing a vector from the list changed nothing you could see:
    the map waited for an enzyme as well.  An empty panel beside a
    chosen plasmid reads as "no molecule", not "no enzymes yet"."""

    def setUp(self):
        import pathlib as _p

        static = (_p.Path(__file__).resolve().parent.parent
                  / "app" / "static")
        self.js = (static / "app.js").read_text(encoding="utf-8")

    def cut_body(self):
        body = self.js[self.js.index("async function rcCut(side) {"):]
        return body[:body.index("\n}\n")]

    def test_the_map_is_drawn_before_any_enzyme_is_chosen(self):
        body = self.cut_body()
        before = body[:body.index("let d;")]
        self.assertIn("rcDrawMap(side, key, [])", before)

    def test_letting_go_of_the_molecule_takes_the_map_away(self):
        """Left standing it would be a map of something no longer
        chosen, which is worse than none."""
        body = self.cut_body()
        empty = body[body.index("if (!key) {"):body.index("if (!names.length)")]
        self.assertIn("mapBox.innerHTML = ''", empty)

    def test_a_circular_insert_is_told_to_cut_itself_out(self):
        note = self.js[self.js.index("function rcUncutNote(side, known) {"):]
        note = note[:note.index("\n}\n")]
        self.assertIn("circular", note)
        self.assertIn("cut out", note)

    def test_a_linear_insert_is_told_it_is_already_linear(self):
        note = self.js[self.js.index("function rcUncutNote(side, known) {"):]
        note = note[:note.index("\n}\n")]
        self.assertIn("already linear", note)

    def test_the_note_knows_which_of_the_two_it_has(self):
        """Saying "choose an enzyme" under both told you nothing
        about the molecule you had just chosen."""
        note = self.js[self.js.index("function rcUncutNote(side, known) {"):]
        note = note[:note.index("\n}\n")]
        self.assertIn("known.circular", note)


class TestEachEndSaysWhoCutIt(unittest.TestCase):
    """The two ends of a piece were two blocks of bases set side by
    side, with the enzymes named together on a line underneath."""

    def setUp(self):
        import pathlib as _p

        static = (_p.Path(__file__).resolve().parent.parent
                  / "app" / "static")
        self.js = (static / "app.js").read_text(encoding="utf-8")
        self.css = (static / "style.css").read_text(encoding="utf-8")

    def test_the_caption_names_the_enzyme_and_the_end(self):
        body = self.js[self.js.index("function endCaption(end) {"):]
        body = body[:body.index("\n}\n")]
        self.assertIn("end.enzyme", body)
        self.assertIn("end.kind", body)
        self.assertIn("blunt", body)
        self.assertIn("-base", body)

    def test_an_end_nothing_cut_is_called_an_end(self):
        body = self.js[self.js.index("function endCaption(end) {"):]
        body = body[:body.index("\n}\n")]
        self.assertIn("'end'", body)

    def test_the_pieces_pass_a_caption_for_each_end(self):
        self.assertIn("endCaption(f.left)", self.js)
        self.assertIn("endCaption(f.right)", self.js)

    def test_the_old_shared_line_is_gone(self):
        """It said "EcoRI … BamHI" and left you to match each name to
        the block above it."""
        self.assertNotIn(
            "`${f.left.enzyme || 'end'} … ${f.right.enzyme || 'end'}`",
            self.js)

    def test_the_two_ends_are_ruled_apart(self):
        self.assertIn(".rc-piece-ends > .sticky + .sticky", self.css)
        self.assertIn(".sticky-cap", self.css)


if __name__ == "__main__":
    unittest.main()
