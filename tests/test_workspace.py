"""The double digestion workspace: what it serves and how it is built."""

import pathlib
import re
import unittest

import demo.build_demo as build_demo
from app import api
from plasmid import ladders

STATIC = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
HTML = (STATIC / "index.html").read_text()
JS = (STATIC / "app.js").read_text()
CSS = (STATIC / "style.css").read_text()


class TestTheWorkbenchCall(unittest.TestCase):
    """One call, because the pieces have to agree.

    The gel, the fragment table, the ladder and the map highlight are
    four views of one digest. Fetched separately, a slow response lets
    the user see a gel from one pair of enzymes beside a map from
    another.
    """

    def setUp(self):
        self.record = build_demo.build()

    def test_it_carries_every_piece_the_view_shows(self):
        d = api.workbench_json(self.record, ["EcoRI", "BamHI"])
        for key in ("molecule", "enzymes", "fragments", "bands",
                    "ladder", "conditions", "uncut"):
            self.assertIn(key, d)

    def test_bands_run_largest_first(self):
        d = api.workbench_json(self.record, ["EcoRI", "BamHI"])
        self.assertEqual(d["bands"], sorted(d["bands"], reverse=True))

    def test_the_ladder_is_chosen_for_these_fragments(self):
        d = api.workbench_json(self.record, ["EcoRI", "BamHI"])
        expected = ladders.best_for([f["length"] for f in d["fragments"]])
        self.assertEqual(d["ladder"]["name"], expected.name)
        self.assertTrue(d["ladder"]["why"])

    def test_every_ladder_is_offered_for_overriding(self):
        """Auto-choosing is a starting point, not a decision taken
        away: what a gel resolves depends on the gel."""
        d = api.workbench_json(self.record, ["EcoRI", "BamHI"])
        offered = {l["name"] for l in d["ladder"]["choices"]}
        self.assertEqual(offered, {l.name for l in ladders.LADDERS})

    def test_buffer_advice_only_where_the_question_applies(self):
        """It answers "which buffer for these two". For one enzyme,
        or five, there is no such question and a reply would be
        invented."""
        self.assertIsNone(
            api.workbench_json(self.record, ["EcoRI"])["conditions"])
        self.assertIsNotNone(
            api.workbench_json(self.record,
                               ["EcoRI", "BamHI"])["conditions"])

    def test_one_cut_in_a_circle_opens_it_rather_than_dividing_it(self):
        """Which is usually the whole point of a single digest --
        checking a plasmid's size, or opening it at one site. "1
        fragment" does not say it."""
        d = api.workbench_json(self.record, ["EcoRI"])
        self.assertTrue(d["linearised"])
        self.assertEqual(len(d["fragments"]), 1)
        self.assertEqual(d["fragments"][0]["length"], len(self.record.seq))

    def test_two_cuts_are_not_a_linearisation(self):
        self.assertFalse(
            api.workbench_json(self.record, ["EcoRI", "BamHI"])["linearised"])

    def test_an_enzyme_cutting_many_times_is_not_either(self):
        d = api.workbench_json(self.record, ["AluI"])
        self.assertGreater(len(d["fragments"]), 2)
        self.assertFalse(d["linearised"])

    def test_a_molecule_that_is_already_linear_is_not_linearised(self):
        """Nothing was opened. Saying so would be reporting an event
        that did not happen."""
        from plasmid.io_genbank import Record
        from plasmid.seq import DnaSeq

        flat = Record(DnaSeq(self.record.seq.bases, circular=False,
                             name="linear"))
        self.assertFalse(api.workbench_json(flat, ["EcoRI"])["linearised"])

    def test_a_digest_applies_the_methylation_of_the_chosen_strain(self):
        """Otherwise the view predicts bands the gel will not show."""
        standard = api.workbench_json(self.record, ["MboI"], "dam+dcm+")
        clean = api.workbench_json(self.record, ["MboI"], "dam-dcm-")
        self.assertEqual(standard["fragments"], [])
        self.assertGreater(len(clean["fragments"]), 1)

    def test_a_blocked_digest_carries_the_reason(self):
        """"Does not cut" and "cannot cut here" are different facts,
        and the second one is actionable: another strain and the same
        enzyme works. The summary has to carry enough to say which."""
        d = api.workbench_json(self.record, ["MboI"], "dam+dcm+")
        m = d["methylation"]
        self.assertTrue(d["uncut"])
        self.assertGreater(m["site_count"], 0)
        self.assertEqual(m["cutting"], 0)
        self.assertEqual(m["blocked"], m["site_count"])
        self.assertIn("Dam", {a["system"] for a in m["affected"]})

    def test_the_window_says_which_rather_than_just_uncut(self):
        js = (STATIC / "app.js").read_text()
        self.assertIn("m.site_count && !m.cutting", js)

    def test_an_uncut_molecule_says_so(self):
        quiet = next(
            n for n in ("AscI", "PacI", "SwaI", "FseI", "SbfI")
            if not api.workbench_json(self.record, [n])["fragments"])
        d = api.workbench_json(self.record, [quiet])
        self.assertTrue(d["uncut"])
        self.assertEqual(d["bands"], [])


class TestTheStaticFiles(unittest.TestCase):

    def test_the_workspace_markup_comes_before_the_script(self):
        """It did not, once, and the wiring silently did nothing.

        wireWorkspaces() runs when app.js is evaluated. Markup placed
        after the script tag does not exist yet, so every lookup
        returns null, the function returns early, and the menu item
        does nothing at all -- with no error anywhere.
        """
        self.assertLess(HTML.index('id="workspace"'),
                        HTML.index("<script src="))

    def test_the_two_gels_do_not_share_class_names(self):
        """The side panel's gel is HTML divs with a fixed lane height.
        The workspace's is an SVG. They shared class names once, and
        `.gel-lane { height: 170px }` quietly cut the SVG's lanes off
        halfway down -- valid CSS beating the rect's own attribute.
        """
        old = set(re.findall(r"'(gel-[a-z-]+)'", JS))
        self.assertFalse(
            old & {"gel-lane", "gel-svg", "gel-rung", "gel-size"},
            f"the SVG gel is using the old gel's class names: {old}")

    def test_the_workspace_gel_styles_its_own_classes(self):
        for name in (".wsg-lane", ".wsg-band", ".wsg-rung", ".wsg-size"):
            with self.subTest(rule=name):
                self.assertIn(name, CSS)

    def test_both_menu_entries_exist(self):
        self.assertIn('id="open-dd"', HTML)
        self.assertIn('id="open-rc"', HTML)

    def test_the_long_enzyme_lists_have_a_search_box(self):
        """652 names in a plain dropdown is a list you scroll past,
        not one you choose from."""
        for box in ("ws-enz-search",
                    "rc-venz-search", "rc-ienz-search"):
            with self.subTest(box=box):
                self.assertIn(f'id="{box}"', HTML)
                self.assertIn(box, JS)

    def test_the_gel_axis_is_logarithmic(self):
        """What a gel does. A linear axis heaps every plasmid-sized
        band at the top."""
        self.assertIn("Math.log10", JS)
