"""The double digestion workspace: what it serves and how it is built."""

import math
import pathlib
import re
import unittest

import demo.build_demo as build_demo
from app import api
from plasmid import ladders

STATIC = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")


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

    def test_buffer_advice_follows_how_many_enzymes_there_are(self):
        """One enzyme and two ask different questions -- which buffer
        this one is supplied with, against whether a single buffer
        runs both -- and each answer says which it is. Five ask
        neither, and a reply there would be invented."""
        one = api.workbench_json(self.record, ["EcoRI"])["conditions"]
        self.assertEqual(one["kind"], "single")
        self.assertEqual(one["recommended"], one["supplied"])

        two = api.workbench_json(self.record,
                                 ["EcoRI", "BamHI"])["conditions"]
        self.assertEqual(two["kind"], "double")

        self.assertIsNone(api.workbench_json(
            self.record, ["EcoRI", "BamHI", "HindIII"])["conditions"])

    def test_a_single_digest_is_told_the_buffer_it_ships_with(self):
        """Not the best of the four on the chart. EcoRI ships with
        NEBuffer EcoRI/SspI and manages 50% in the best of the four,
        so reading the chart alone gives the wrong answer."""
        d = api.single_digest_json("EcoRI")
        self.assertTrue(d["answerable"])
        self.assertEqual(d["supplied"], "NEBuffer EcoRI/SspI")
        self.assertTrue(d["own_buffer"])
        self.assertIn("NEBuffer EcoRI/SspI", d["verdict"])
        self.assertFalse(any(o["supplied"] for o in d["options"]))

    def test_a_single_digest_marks_the_chart_row_it_ships_in(self):
        d = api.single_digest_json("AluI")
        self.assertFalse(d["own_buffer"])
        supplied = [o for o in d["options"] if o["supplied"]]
        self.assertEqual([o["buffer"] for o in supplied],
                         ["rCutSmart Buffer"])

    def test_a_single_digest_carries_its_temperature_and_kill(self):
        """Both are part of setting the reaction up, and BamHI's
        "cannot be heat inactivated" is the kind of thing found out
        after the gel otherwise."""
        d = api.single_digest_json("BamHI")
        self.assertEqual(d["temperature"]["incubation"], "37\u00b0C")
        self.assertEqual(d["heat_inactivation"], "cannot be heat inactivated")

    def test_an_uncharted_enzyme_says_so_rather_than_guessing(self):
        d = api.single_digest_json("NotAnEnzyme")
        self.assertFalse(d["answerable"])
        self.assertEqual(d["kind"], "single")
        self.assertIn("NotAnEnzyme", d["why"])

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

    def test_it_counts_cuts_as_well_as_fragments(self):
        """On a circle the two numbers are equal, so "4 fragments"
        never says that one enzyme cut four times -- which is the
        question a single digest is asked."""
        one = api.workbench_json(self.record, ["EcoRI"])
        self.assertEqual(one["cuts"], 1)
        self.assertEqual(len(one["fragments"]), 1)

        many = api.workbench_json(self.record, ["AluI"])
        self.assertGreater(many["cuts"], 2)
        self.assertEqual(many["cuts"], len(many["fragments"]))

    def test_a_cut_shared_by_two_enzymes_is_counted_once(self):
        """Two enzymes cutting the same bond make one cut, and a
        phantom second would promise a band that is not there."""
        d = api.workbench_json(self.record, ["EcoRI", "BamHI"])
        self.assertEqual(d["cuts"], len(d["fragments"]))

    def test_a_blocked_site_is_not_counted_as_a_cut(self):
        """Methylation decides what the gel shows, so it has to decide
        what the digest is said to have cut."""
        self.assertEqual(
            api.workbench_json(self.record, ["MboI"], "dam+dcm+")["cuts"], 0)
        self.assertGreater(
            api.workbench_json(self.record, ["MboI"], "dam-dcm-")["cuts"], 1)

    def test_the_gel_reports_what_it_can_tell_apart(self):
        """Fragments within 2% run together. Two bands drawn on top of
        each other claim a resolution no agarose gel has."""
        d = api.workbench_json(self.record, ["AluI"])
        self.assertEqual(sum(b["fragments"] for b in d["gel"]),
                         len(d["fragments"]))
        self.assertLessEqual(len(d["gel"]), len(d["bands"]))
        self.assertEqual([b["size"] for b in d["gel"]],
                         sorted((b["size"] for b in d["gel"]), reverse=True))

    def test_each_band_carries_the_lengths_that_run_in_it(self):
        """A co-migrating pair is drawn at their mean, which is
        neither length. Without the members, clicking one of those
        fragments lights no band."""
        d = api.workbench_json(self.record, ["AluI"])
        shared = [b for b in d["gel"] if b["fragments"] > 1]
        self.assertTrue(shared, "the demo plasmid should co-migrate here")
        for b in d["gel"]:
            self.assertEqual(len(b["lengths"]), b["fragments"])
        self.assertEqual(
            sorted(x for b in d["gel"] for x in b["lengths"]),
            sorted(f["length"] for f in d["fragments"]))

    def test_the_gel_looks_a_band_up_by_its_lengths(self):
        """The row-to-band link, which breaks silently: a highlight
        that lights nothing looks like a gel with no such band."""
        self.assertIn("data-sizes", JS)
        self.assertNotIn("dataset.size ===", JS)

    def test_a_single_enzyme_cutting_often_still_gets_a_marker(self):
        """The thing you run the gel against. Chosen for the sizes
        actually on it, not for a double digest."""
        d = api.workbench_json(self.record, ["AluI"])
        self.assertIn(d["ladder"]["name"], {l.name for l in ladders.LADDERS})
        self.assertTrue(d["ladder"]["bands"])
        self.assertTrue(d["ladder"]["why"])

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
        js = (STATIC / "app.js").read_text(encoding="utf-8")
        self.assertIn("m.site_count && !m.cutting", js)

    def test_an_uncut_molecule_says_so(self):
        quiet = next(
            n for n in ("AscI", "PacI", "SwaI", "FseI", "SbfI")
            if not api.workbench_json(self.record, [n])["fragments"])
        d = api.workbench_json(self.record, [quiet])
        self.assertTrue(d["uncut"])
        self.assertEqual(d["bands"], [])


class TestTheCutMapPullsThePiecesApart(unittest.TestCase):
    """A digest is a molecule in pieces. Drawn at one radius with
    hairline gaps, four fragments still read as one ring with four
    nicks in it -- the thing the gel beside it is a picture of does
    not come across.
    """

    def setUp(self):
        from plasmid.render import CircularMap
        self.record = build_demo.build()
        self.map = CircularMap(self.record)

    def svg(self, cuts):
        from plasmid.render import CircularMap
        return CircularMap(self.record).render(cuts=cuts)

    def test_each_piece_is_drawn_in_its_own_group(self):
        svg = self.svg([300, 1500, 2600, 4200])
        self.assertEqual(svg.count('class="piece"'), 4)
        for number in range(4):
            with self.subTest(piece=number):
                self.assertIn(f'data-piece="{number}"', svg)
                self.assertIn(f'id="cut-piece-{number}"', svg)
                self.assertIn(f'url(#cut-piece-{number})', svg)

    def test_every_piece_moves_somewhere_different(self):
        """All of them pushed the same way is the ring, moved."""
        svg = self.svg([300, 1500, 2600, 4200])
        shifts = re.findall(r'class="piece"[^>]*transform="translate\(([^)]+)\)"',
                            svg)
        self.assertEqual(len(shifts), 4)
        self.assertEqual(len(set(shifts)), 4)
        for shift in shifts:
            x, y = (float(v) for v in shift.split())
            self.assertGreater(math.hypot(x, y), 1.0)
            self.assertLess(math.hypot(x, y), 12.0)

    def test_a_piece_moves_along_its_own_middle(self):
        """Outward from the centre of the arc, so two pieces separate
        at the cut they share rather than sliding along each other."""
        from plasmid.render import CircularMap
        cmap = CircularMap(self.record)
        cmap._explode = 7.0
        n = len(self.record.seq)
        for first, last in [(0, n // 2), (n // 2, 0), (100, 400)]:
            with self.subTest(piece=(first, last)):
                dx, dy = cmap._piece_shift(first, last)
                extent = (last - first) % n or n
                mid = (first + extent // 2) % n
                wx, wy = cmap.point(mid, 7.0)
                self.assertAlmostEqual(dx, wx, places=1)
                self.assertAlmostEqual(dy, wy, places=1)

    def test_one_cut_is_not_pulled_apart(self):
        """It opens the circle without dividing it: there is one
        piece, and nothing for it to be separated from."""
        svg = self.svg([300])
        self.assertNotIn('class="piece"', svg)
        self.assertIn('class="backbone cut"', svg)

    def test_an_uncut_molecule_is_a_whole_ring(self):
        self.assertNotIn('class="piece"', self.svg(None))

    def test_many_pieces_stop_being_pushed_out(self):
        """Twenty pieces each move a fraction of a degree apart, so
        the offset buys nothing and costs a map that is no longer a
        circle. The gaps at the cuts carry it from there."""
        svg = self.svg(list(range(100, 5000, 250)))
        self.assertNotIn('class="piece"', svg)
        self.assertGreater(svg.count('class="backbone cut"'), 12)

    def test_the_canvas_allows_for_the_offset(self):
        """Or the piece pushed towards the edge is drawn off it."""
        from plasmid.render import CircularMap
        plain = CircularMap(self.record)
        plain.render()
        wide = CircularMap(self.record)
        wide.render(cuts=[300, 2600])
        self.assertGreater(wide.outer_radius, plain.outer_radius)

    def test_a_feature_across_a_cut_is_drawn_in_both_pieces(self):
        """The enzyme cut through it. One copy left whole on one
        piece would be a gene that survived its own digestion."""
        svg = self.svg([300, 2600])
        # The CMV promoter spans 300 in the demo plasmid.
        self.assertEqual(svg.count('class="piece"'), 2)
        drawn = re.findall(
            r'<path class="feature[^"]*" data-feature="(\d+)"', svg)
        self.assertTrue(drawn)
        # Every feature path is emitted once per piece and clipped.
        for index in set(drawn):
            self.assertEqual(drawn.count(index), 2)

    def test_a_highlighted_fragment_travels_with_its_piece(self):
        """Otherwise the band you clicked is drawn beside the piece
        it names, which is the one thing the highlight is for."""
        svg = self.svg([300, 2600])
        selected = CircularMapSelection(self.record, [300, 2600], (300, 2600))
        self.assertIn("selection", selected)
        self.assertRegex(
            selected,
            r'<g transform="translate\([-\d. ]+\)"><path class="selection"')


def CircularMapSelection(record, cuts, selection):
    from plasmid.render import CircularMap
    return CircularMap(record).render(cuts=cuts, selection=selection)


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

    def test_the_enzymes_are_chosen_in_two_dropdowns(self):
        """A digest is one enzyme or two. A list you can multi-select
        answers a question nobody asked, and hides the one that
        matters: single or double."""
        for box in ("ws-enz1", "ws-enz2"):
            with self.subTest(box=box):
                self.assertIn(f'id="{box}"', HTML)
        self.assertNotIn('id="ws-enzymes"', HTML)
        self.assertNotIn("ws-enzymes", JS)

    def test_neither_dropdown_takes_more_than_one(self):
        for box in ("ws-enz1", "ws-enz2"):
            with self.subTest(box=box):
                tag = re.search(rf'<select id="{box}"[^>]*>', HTML).group(0)
                self.assertNotIn("multiple", tag)

    def test_what_one_dropdown_holds_the_other_does_not_offer(self):
        """Or the same enzyme can be chosen twice, which reads as a
        double digest and is a single one."""
        self.assertIn("syncWorkbenchPickers", JS)
        body = JS.split("function syncWorkbenchPickers")[1].split(
            "\n}")[0]
        self.assertIn("taken: second.value", body)
        self.assertIn("taken: first.value", body)
        self.assertIn("opt.disabled = true", JS)

    def test_the_pickers_are_rebuilt_whenever_one_changes(self):
        wiring = JS.split("function wireWorkspaces")[1]
        self.assertIn("'ws-molecule', 'ws-enz1', 'ws-enz2'", wiring)
        self.assertIn("wireCombo(id)", wiring)

    def test_a_switch_between_them_says_single_or_double(self):
        """Between the two pickers, because that is the question it
        answers: whether there is a second enzyme at all."""
        self.assertIn('id="ws-double"', HTML)
        switch = re.search(r'<button id="ws-double"[^>]*>', HTML).group(0)
        self.assertIn('role="switch"', switch)
        self.assertIn('aria-checked="false"', switch)
        self.assertIn("switch-knob", HTML)
        first = HTML.index('id="ws-enz1"')
        mode = HTML.index('id="ws-double"')
        second = HTML.index('id="ws-enz2"')
        self.assertLess(first, mode)
        self.assertLess(mode, second)

    def test_the_digest_starts_single(self):
        """Off is a single digest, and off is where it starts: most
        digests are one enzyme, and the second picker switched on
        with nothing in it is a question you did not ask."""
        self.assertIn("let workbenchDouble = false;", JS)
        self.assertIn("setWorkbenchDouble(false);", JS)
        field = re.search(r'<div id="ws-enz2-field"[^>]*>', HTML).group(0)
        self.assertIn("is-off", field)
        self.assertIn('<select id="ws-enz2" hidden disabled', HTML)
        self.assertIn('id="ws-enz2-search"', HTML)
        self.assertIn("disabled",
                      HTML.split('id="ws-enz2-search"')[1][:400])

    def test_switching_off_lets_the_second_enzyme_go(self):
        """A digest quietly holding an enzyme it is not showing is a
        gel you cannot account for."""
        body = JS.split("function setWorkbenchDouble")[1].split("\n}")[0]
        self.assertIn("second.value = ''", body)
        self.assertIn("el.disabled = !workbenchDouble", body)

    def test_a_single_digest_ignores_the_second_picker(self):
        body = JS.split("function workbenchEnzymes")[1].split("\n}")[0]
        self.assertIn("workbenchDouble ? $('ws-enz2') : null", body)

    def test_nothing_is_chosen_to_begin_with(self):
        """A digest that runs itself on two enzymes you did not pick
        is a result you have to check before you can trust it, and
        the first thing it teaches is to ignore it."""
        fill = JS.split("function fillWorkspaceEnzymes")[1].split("\n}")[0]
        self.assertNotIn("EcoRI", fill)
        self.assertNotIn("BamHI", fill)

    def test_an_empty_picker_says_what_to_do_rather_than_nothing(self):
        """And keeps the map, which is the molecule you are about to
        cut -- but not a fragment table, a gel or a buffer verdict
        for no enzymes."""
        run = JS.split("async function runWorkbench")[1].split(
            "\nasync function")[0]
        self.assertIn("if (!names.length)", run)
        self.assertIn("Pick an enzyme to digest with", run)
        self.assertIn("Nothing to run yet.", run)
        self.assertIn("row.hidden = true", run)

    def test_an_empty_choice_is_offered_so_a_digest_can_be_single(self):
        """Without a way back to nothing, the second enzyme can be
        changed but never taken off."""
        self.assertIn("blank: true", JS)
        self.assertIn("— none —", JS)

    def test_the_digest_reads_both_dropdowns(self):
        body = JS.split("function workbenchEnzymes")[1].split("\n}")[0]
        self.assertIn("ws-enz1", body)
        self.assertIn("ws-enz2", body)
        self.assertIn("filter(Boolean)", body)

    def test_one_enzyme_is_named_a_single_digest(self):
        """The window used to call everything a double digest. A gel
        labelled for the wrong experiment is worse than an unlabelled
        one."""
        self.assertIn("single digest", JS)
        self.assertIn("double digest", JS)
        self.assertIn("single digest", HTML)

    def test_a_single_digest_says_how_many_times_it_cut(self):
        self.assertIn("d.cuts", JS)
        self.assertIn("countWord", JS)

    def test_the_gel_lane_is_named_for_the_enzymes(self):
        """So a printed gel says which digest it is a picture of.

        The drawing moved into drawGel, which the PCR window shares --
        two copies would have drifted until the two windows disagreed
        about what an agarose gel looks like. What stayed behind is
        what makes this gel this digest's."""
        gel = JS.split("function renderWorkbenchGel")[1]
        self.assertIn("d.enzymes.join(' + ')", gel)
        self.assertIn("shortLadder(ladder.name)", gel)
        shared = JS.split("function drawGel(")[1]
        self.assertIn("lane(MARKER_X, LANE_W, markerLane)", shared)

    def test_one_gel_is_drawn_for_both_windows(self):
        self.assertIn("function drawGel(", JS)
        self.assertEqual(JS.count("const MARKER_X"), 1)

    def test_the_fragment_table_opens_with_what_the_digest_came_to(self):
        """The numbers you would write in a notebook, above the
        fifteen rows you would not."""
        self.assertIn("ws-digest-summary", JS)
        self.assertIn("ws-digest-summary", CSS)
        for word in ("'largest'", "'smallest'", "'in all'"):
            self.assertIn(word, JS)

    def test_each_fragment_shows_its_share_of_the_molecule(self):
        """Drawn, not described: which band is the backbone and which
        is the insert is the first thing read off a gel."""
        self.assertIn("frag-bar", JS)
        self.assertIn(".frag-bar", CSS)
        self.assertIn("% of the molecule", JS)

    def test_the_buffer_panel_answers_a_single_digest_too(self):
        self.assertIn("renderSingleDigestConditions", JS)
        self.assertIn("kind === 'single'", JS)
        body = JS.split("function renderSingleDigestConditions")[1]
        self.assertIn("supplied in this", body)
        self.assertIn("Heat inactivation", body)
        self.assertIn("Incubate at", body)

    def test_the_buffer_panel_still_refuses_three(self):
        """There is no single recommendation for three enzymes, and
        a panel that went quiet would look broken instead."""
        body = JS.split("function renderWorkbenchConditions")[1].split(
            "\n}")[0]
        self.assertIn("no single recommendation", body)

    def test_the_digest_window_has_room_for_the_gel(self):
        """A 300px column wraps the buffer chart's own verdicts and
        squeezes the gel narrower than its labels."""
        self.assertIn("#ws-dd {", CSS)
        self.assertIn("@media (max-width: 900px)", CSS)

    def test_the_dropdowns_are_this_windows_own(self):
        """A browser select beside the rest of this window reads as
        something pasted into it."""
        self.assertIn("appearance: none", CSS)
        self.assertIn("select:not([size]):not([multiple])", CSS)
        self.assertIn("text-overflow: ellipsis", CSS)

    def test_the_list_boxes_keep_their_own_chrome(self):
        """A multi-select needs its scrollbar and its arrows; taking
        them away leaves a box that cannot be used."""
        rule = CSS.split(".ws-field select:not([size]):not([multiple]),")[1]
        self.assertNotIn("[multiple] {", rule.split("}")[0])

    def test_a_dropdown_cannot_push_its_column_open(self):
        """A grid item will not shrink below its longest option
        unless it is told to, and the molecule names are long."""
        self.assertIn(".ws-field select, .ws-field input", CSS)

    def test_both_menu_entries_exist(self):
        self.assertIn('id="open-dd"', HTML)
        self.assertIn('id="open-rc"', HTML)

    def test_every_long_enzyme_list_is_a_combobox(self):
        """652 names in a plain dropdown is a list you scroll past,
        not one you choose from -- and a search box above a shut
        dropdown searches nothing you can see. Each picker, in the
        digest window and in the cloning window, types into its own
        list."""
        for box in ("ws-enz1", "ws-enz2",
                    "rc-venz1", "rc-venz2", "rc-ienz1", "rc-ienz2"):
            with self.subTest(box=box):
                self.assertIn(f'id="{box}-search"', HTML)
                self.assertIn('role="combobox"',
                              HTML.split(f'id="{box}-search"')[1][:300])

    def test_typing_in_a_picker_drops_the_matches_into_view(self):
        """A search box over a shut dropdown filters a list nobody
        can see, so typing reads as a search that does nothing."""
        self.assertIn("function openCombo", JS)
        self.assertIn('role="listbox"', HTML)
        self.assertIn('<select id="ws-enz1" hidden', HTML)
        for word in ("combo-list", "combo-option", "combo-input"):
            with self.subTest(part=word):
                self.assertIn(f".{word}", CSS)
        for word in ("combo-list", "combo-input"):
            with self.subTest(markup=word):
                self.assertIn(f'class="{word}"', HTML)
        self.assertIn("combo-option", JS)

    def test_the_picker_can_be_driven_from_the_keyboard(self):
        """It replaces a native dropdown, which could be."""
        keys = JS.split("function wireCombo")[1]
        for key in ("'ArrowDown'", "'ArrowUp'", "'Enter'", "'Escape'"):
            with self.subTest(key=key):
                self.assertIn(key, keys)
        self.assertIn("aria-activedescendant", JS)

    def test_the_search_narrows_the_list_not_the_select(self):
        """Filtering the select too meant an enzyme could be chosen
        and then hidden by the next keystroke."""
        body = JS.split("function syncWorkbenchPickers")[1].split("\n}")[0]
        self.assertIn("enzymeOptionsFor(first, {", body)
        self.assertIn("enzymeOptionsFor(second, {", body)
        # No filter argument left to pass: the select holds the whole
        # catalogue and only the popup narrows.
        maker = JS.split("function enzymeOptionsFor")[1].split("\n}")[0]
        self.assertNotIn("filter", maker)

    def test_a_name_the_other_picker_holds_cannot_be_clicked(self):
        self.assertIn("is-taken", JS)
        self.assertIn(".combo-option.is-taken", CSS)
        pick = JS.split("function pickCombo")[1].split("\n}")[0]
        self.assertIn("option.disabled", pick)

    def test_the_gel_axis_is_logarithmic(self):
        """What a gel does. A linear axis heaps every plasmid-sized
        band at the top."""
        self.assertIn("Math.log10", JS)
