"""Tests for the tuning pass: the small things that were wrong.

Each of these was a note in ROADMAP.md rather than a bug report, which
is exactly why they are worth tests -- nobody was going to notice them
coming back.
"""

from __future__ import annotations

import sys
import pathlib
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from app import api  # noqa: E402
from plasmid.edit import delete, insert, replace  # noqa: E402
from plasmid.features import Feature, Record  # noqa: E402
from plasmid.render import CircularMap, LinearMap  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402

STATIC = ROOT / "app" / "static"


def plasmid() -> Record:
    seq = DnaSeq("ACGTAGGCTA" * 200, circular=True, name="p")
    record = Record(seq)
    record.features.append(Feature(100, 400, 1, "CDS", "thing"))
    return record


class TestTheVerbIsNotTakenOnTrust(unittest.TestCase):
    """_splice used to be told what it was doing; insert lied to it."""

    def test_a_deletion_says_deleted(self):
        record = plasmid()
        result = delete(record, 100, 400)
        self.assertTrue(any("deleted entirely" in w for w in result.warnings),
                        result.warnings)

    def test_a_replacement_says_replaced(self):
        record = plasmid()
        result = replace(record, 100, 400, "AC")
        self.assertTrue(any("replaced entirely" in w for w in result.warnings),
                        result.warnings)

    def test_an_insertion_never_claims_a_deletion(self):
        """It removes nothing, so nothing it says may be "deleted"."""
        record = plasmid()
        result = insert(record, 200, "ACGTACGT")
        self.assertFalse(any("deleted" in w for w in result.warnings),
                         result.warnings)


class TestTheSelectionIsOnTheMap(unittest.TestCase):
    """The map and the sequence view used to disagree silently."""

    def test_a_circular_selection_is_drawn(self):
        svg = CircularMap(plasmid()).render(selection=(100, 400))
        self.assertIn('class="selection"', svg)

    def test_a_caret_is_drawn_rather_than_nothing(self):
        svg = CircularMap(plasmid()).render(selection=(100, 100))
        self.assertIn("selection-caret", svg)

    def test_an_absent_selection_draws_nothing(self):
        self.assertNotIn("selection", CircularMap(plasmid()).render())

    def test_a_selection_across_the_origin_is_drawn(self):
        svg = CircularMap(plasmid()).render(selection=(1900, 100))
        self.assertIn('class="selection"', svg)

    def test_an_out_of_range_selection_is_ignored_not_drawn_wrong(self):
        svg = CircularMap(plasmid()).render(selection=(100, 99999))
        self.assertNotIn('class="selection"', svg)

    def test_a_linear_selection_is_drawn(self):
        record = Record(DnaSeq("ACGTAGGCTA" * 50, circular=False, name="l"))
        svg = LinearMap(record).render(selection=(100, 300))
        self.assertIn('class="selection"', svg)

    def test_a_backwards_linear_selection_is_the_origin_crossing(self):
        """This view is a circle unrolled at base 1, so a stretch that
        runs off the end and back in is two pieces here rather than
        none. Drawn as none, the map said "nothing selected" about a
        span the rest of the window was reporting the length of --
        which is what you get measuring between two cut sites the
        short way round."""
        record = Record(DnaSeq("ACGTAGGCTA" * 50, circular=False, name="l"))
        svg = LinearMap(record).render(selection=(300, 100))
        self.assertEqual(svg.count('class="selection"'), 2)

    def test_the_two_pieces_are_the_right_way_round(self):
        """Origin to the end of the span, and the start of it to the
        far end -- not the stretch in between, which is the bit that
        is NOT selected."""
        import re

        record = Record(DnaSeq("ACGTAGGCTA" * 50, circular=False, name="l"))
        wrapped = LinearMap(record).render(selection=(300, 100))
        inner = LinearMap(record).render(selection=(100, 300))
        widths = [float(w) for w in re.findall(
            r'class="selection"[^>]*width="([\d.]+)"', wrapped)]
        one = [float(w) for w in re.findall(
            r'class="selection"[^>]*width="([\d.]+)"', inner)]
        self.assertEqual(len(widths), 2)
        self.assertEqual(len(one), 1)
        # 300 bases selected against 200, so the pair is the wider.
        self.assertGreater(sum(widths), one[0])

    def test_the_api_passes_it_through(self):
        self.assertIn('class="selection"',
                      api.map_svg(plasmid(), selection=(100, 400)))
        self.assertIn('class="selection"',
                      api.map_svg(plasmid(), linear=True, selection=(100, 400)))


class TestEditLabels(unittest.TestCase):
    """An edit history of "insert, insert, insert" names nothing."""

    def test_an_insertion_says_how_many_and_where(self):
        self.assertEqual(
            api.describe_edit("insert", {"start": 299, "bases": "ACGT"}),
            "insert 4 at 300")

    def test_a_deletion_names_its_span(self):
        self.assertEqual(
            api.describe_edit("delete", {"start": 99, "end": 400}),
            "delete 100..400")

    def test_a_replacement_names_both_sides(self):
        self.assertEqual(
            api.describe_edit("replace",
                              {"start": 99, "end": 400, "bases": "ACG"}),
            "replace 100..400 with 3")

    def test_rubbish_in_the_payload_does_not_raise(self):
        """A label is cosmetic; it must never be the thing that fails."""
        self.assertIsInstance(
            api.describe_edit("insert", {"start": "nonsense"}), str)
        self.assertIsInstance(api.describe_edit("", {}), str)

    def test_the_route_payload_carries_the_label(self):
        record = plasmid()
        result = insert(record, 200, "ACGT")
        payload = api.edit_json(result, "insert", False, "insert 4 at 201")
        self.assertEqual(payload["label"], "insert 4 at 201")

    def test_an_unlabelled_edit_falls_back_to_the_operation(self):
        result = insert(plasmid(), 200, "ACGT")
        self.assertEqual(api.edit_json(result, "insert")["label"], "insert")


class TestTheStaticFilesThemselves(unittest.TestCase):
    """Markup and stylesheet facts that no Python test would catch."""

    def setUp(self):
        self.html = (STATIC / "index.html").read_text(encoding="utf-8")
        self.css = (STATIC / "style.css").read_text(encoding="utf-8")
        self.js = (STATIC / "app.js").read_text(encoding="utf-8")

    def test_there_is_a_favicon_so_the_browser_stops_asking(self):
        self.assertIn('rel="icon"', self.html)

    def test_the_favicon_is_inline_not_another_file_to_lose(self):
        self.assertIn('href="data:image/svg+xml', self.html)

    def test_every_details_is_closed(self):
        self.assertEqual(self.html.count("<details"),
                         self.html.count("</details>"))

    def test_no_tool_pane_ships_visible(self):
        """Collapsible sections became a tool picker, and then a
        window.

        Eight <details> open at once was a column you scrolled past
        rather than a panel you read. One visible pane replaced them.
        Now every tool opens in the full-screen shell, so the right
        number on load is none: a pane visible in the side panel would
        be a second copy of a tool whose home is the window.
        """
        import re

        tags = re.findall(r'<section class="tool-pane"[^>]*>', self.html)
        # Some, so a regex that has stopped matching is not read as
        # a clean bill of health. Not a count: how many panes there
        # are keeps changing as tools grow into windows of their own,
        # and this test is about whether any of them ships open.
        self.assertTrue(tags, "no tool panes found at all")
        visible = [t for t in tags if "hidden" not in t]
        self.assertEqual(visible, [], f"visible on load: {visible}")

    def test_every_tool_pane_has_a_menu_item_and_a_title(self):
        """A pane nobody can open is a pane nobody will find."""
        import re

        panes = set(re.findall(r'<section class="tool-pane" data-tool="(\w+)"',
                               self.html))
        items = set(re.findall(r'role="menuitemradio" data-tool="(\w+)"',
                               self.html))
        # The primer panes reach the user as tabs of one Tools
        # window rather than as three entries of their own.
        gathered = set(re.findall(r'data-pd="(\w+)"', self.html))
        self.assertEqual(panes, items | gathered)
        titles = set(re.findall(r"^\s+(\w+): '", self.js, re.M))
        self.assertTrue(panes <= titles | set(),
                        f"no title for {panes - titles}")

    def test_the_tools_that_were_unreachable_are_in_the_menu(self):
        """Cut & ligate, PCR and the assemblies had no way in at all.

        The engine implemented and tested every one of them; the
        interface simply never called the routes.  This is the test that
        says so out loud, so the next tool to be wired up is noticed
        when it is not.
        """
        self.assertIn('data-tool="assembly"', self.html)
        # PCR outgrew a pane: it is a window of its own now, reached
        # from the Action menu. Named here so that removing the entry
        # is noticed rather than read as one less pane.
        self.assertIn('id="ws-pcr"', self.html)
        self.assertIn('id="open-pcr"', self.html)

    def test_cut_and_ligate_is_gone_rather_than_half_wired(self):
        """It cut with whatever was ticked on the left and listed the
        pieces, then tried to close them -- which is Restriction
        cloning\u2019s first two steps done blind, with no vector, no
        insert and nothing to say which piece you meant. The window
        that asks those questions does the same work and answers
        them, so this was one route too many to one operation."""
        self.assertNotIn('data-tool="cloning"', self.html)
        for gone in ("btn-fragments", "btn-ligate", "cloning-results"):
            with self.subTest(gone=gone):
                self.assertNotIn(gone, self.html)
                self.assertNotIn(gone, self.js)

    def test_the_stored_state_is_read_before_anything_can_write_it(self):
        """restoreUiState must not read localStorage itself.

        showTool() persists the tool it opens, and the page wires
        itself -- that opening call included -- at script load, which
        runs before DOMContentLoaded and so before boot(). Reading the
        key inside restoreUiState therefore read the defaults that had
        been written over the real state a moment earlier, and the
        restore faithfully restored them. The symptom was "my tab and
        my ticked enzymes don't come back", which looks like a feature
        nobody wrote rather than one being erased milliseconds after
        load. The snapshot is taken at load, so the restore no longer
        depends on what order the rest of the file runs in.
        """
        import re

        body = re.search(r"function restoreUiState\(\) \{(.*?)\n\}",
                         self.js, re.S).group(1)
        self.assertNotIn("localStorage", body)
        self.assertIn("SAVED_UI", body)
        # And the snapshot itself is a plain read, not inside a function
        # that something would have to remember to call first.
        self.assertIn("const SAVED_UI", self.js)

    def test_everything_worth_keeping_is_in_the_stored_state(self):
        import re

        saved = re.search(r"localStorage\.setItem\(UI_KEY, JSON\.stringify\(\{(.*?)\}\)",
                          self.js, re.S).group(1)
        # enzymeSet replaced buyableOnly: the toggle became one entry
        # of a dropdown that offers a dozen ways to narrow the list.
        for key in ("view", "panels", "rotation", "enzymes", "tool",
                    "enzymeSet"):
            with self.subTest(key=key):
                self.assertIn(f"{key}:", saved)

    def test_the_show_dropdown_offers_every_set_the_code_knows(self):
        """The markup and ENZYME_SETS have to list the same values. An
        option with no set behind it silently shows everything; a set
        with no option is unreachable."""
        import re

        body = re.search(r"const ENZYME_SETS = \{(.*?)\n\};",
                         self.js, re.S).group(1)
        coded = set(re.findall(r"^  '?([a-z-]+)'?: \{", body, re.M))
        picker = re.search(r'<select id="enzyme-set">(.*?)</select>',
                           self.html, re.S).group(1)
        offered = set(re.findall(r'<option value="([a-z-]+)">', picker))
        self.assertTrue(coded)
        self.assertEqual(coded, offered)

    def test_the_sets_about_the_molecule_say_they_need_counting(self):
        """Four of them ask how often an enzyme cuts what is open, which
        no catalogue field can answer. Marked needsCounts, they wait for
        the scan rather than filtering on a count of zero."""
        import re

        body = re.search(r"const ENZYME_SETS = \{(.*?)\n\};",
                         self.js, re.S).group(1)
        for name in ("unique", "unique-dual", "unique-six"):
            with self.subTest(set=name):
                entry = re.search(
                    r"^  '?" + name + r"'?: \{(.*?)^  \},",
                    body, re.S | re.M).group(1)
                self.assertIn("needsCounts: true", entry)

    def test_a_ticked_enzyme_survives_a_change_of_set(self):
        """Hiding one would leave sites on the map with no row to
        untick them from."""
        import re

        body = re.search(r"function renderEnzymes\(\) \{(.*?)\n\}",
                         self.js, re.S).group(1)
        self.assertIn("state.selected.has(e.name) || inEnzymeSet(e)", body)

    def test_the_ones_you_ticked_come_first(self):
        """Alphabetical, the table opens AarI, AatII, Aba1056II --
        names nobody has asked for -- and runs for sixteen thousand
        pixels with the two dozen enzymes actually on the map
        scattered down the whole of it."""
        import re

        body = re.search(r"function renderEnzymes\(\) \{(.*?)\n\}",
                         self.js, re.S).group(1)
        self.assertIn("const picked = shown.filter", body)
        self.assertIn("['chosen', picked], ['rest', rest]", body)
        self.assertIn("On the map", body)

    def test_and_the_list_scrolls_inside_the_panel(self):
        """Otherwise the panel itself is the scroller, and the source,
        the filter and the presets you reach for while reading the
        list have gone off the top of the screen."""
        import re

        css = (pathlib.Path(__file__).resolve().parent.parent
               / "app" / "static" / "style.css").read_text(encoding="utf-8")
        rule = re.search(r"\.enzyme-list \{(.*?)\}", css, re.S).group(1)
        self.assertIn("overflow-y: auto", rule)
        self.assertIn(".panel-left {", css)

    def test_the_whole_table_scan_is_cached_against_what_it_counted(self):
        """652 enzymes against the sequence is one request, and the
        answer changes with the molecule and with the host strain --
        methylation decides whether a site is a cut at all."""
        self.assertIn("state.allCountsFor", self.js)
        self.assertIn("state.dnaSource", self.js)
        self.assertIn("/api/sites?enzymes=*", self.js)

    def test_the_start_screen_offers_both_ways_in(self):
        self.assertIn('id="start-open"', self.html)
        self.assertIn('id="start-paste"', self.html)
        self.assertIn('id="paste-text"', self.html)

    def test_the_paste_flow_asks_about_topology(self):
        """Bare bases cannot say circular or linear, so the program asks."""
        self.assertIn('data-topology="circular"', self.html)
        self.assertIn('data-topology="linear"', self.html)

    def test_the_markup_nests_correctly(self):
        """<details> replaced <div>; the closing tags had to follow."""
        from html.parser import HTMLParser

        void = {"br", "img", "input", "link", "meta", "hr", "source", "area",
                "base", "col", "embed", "param", "track", "wbr"}
        problems: list[str] = []

        class Check(HTMLParser):
            def __init__(self):
                super().__init__()
                self.stack: list[str] = []

            def handle_starttag(self, tag, attrs):
                if tag not in void:
                    self.stack.append(tag)

            def handle_endtag(self, tag):
                if not self.stack:
                    problems.append(f"stray </{tag}>")
                    return
                top = self.stack.pop()
                if top != tag:
                    problems.append(f"</{tag}> closes <{top}>")

        checker = Check()
        checker.feed(self.html)
        self.assertEqual(problems, [])
        self.assertEqual(checker.stack, [])

    def test_hidden_cannot_be_overridden_by_a_layout_rule(self):
        """A display rule once beat the attribute and showed a dead toolbar."""
        self.assertIn("[hidden] { display: none !important; }", self.css)

    def test_the_trace_sits_under_the_difference_that_opened_it(self):
        """It used to take over the main canvas, reached from a pane
        of the right-hand panel. Clone check is a window now, and you
        work down a list of differences: the peaks belong beside the
        row you clicked, with the list still in front of you."""
        self.assertNotIn('id="trace-holder"', self.html)
        self.assertIn('id="cc-canvas"', self.html)
        self.assertIn('id="cc-peaks"', self.html)
        self.assertNotIn("class=\"chromatogram\"", self.js)

    def test_there_is_one_function_that_draws_a_trace(self):
        """There were two. Only one of them knew about scoped(), so
        with several plasmids open the other would have drawn peaks
        against whichever molecule the session was last told about."""
        self.assertEqual(self.js.count("async function drawTraceInto"), 1)
        self.assertNotIn("function drawTrace(", self.js)
        self.assertNotIn("function renderClones", self.js)

    def test_every_element_the_script_wires_exists_in_the_markup(self):
        """A typo'd id is a silent no-op until somebody clicks it."""
        import re

        ids = set(re.findall(r'id="([^"]+)"', self.html))
        wired = set(re.findall(r"\$\('([a-z0-9-]+)'\)", self.js))
        self.assertEqual(wired - ids, set(),
                         "script reaches for ids the page does not have")


if __name__ == "__main__":
    unittest.main()


class TestTheSidePanelHandles(unittest.TestCase):
    """Folding a panel away was two entries of the View menu.

    Nobody opens a menu to make room; they drag a window wider
    instead. The toggle belongs at the edge it folds.
    """

    @classmethod
    def setUpClass(cls):
        static = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
        cls.html = (static / "index.html").read_text(encoding="utf-8")
        cls.css = (static / "style.css").read_text(encoding="utf-8")
        cls.js = (static / "app.js").read_text(encoding="utf-8")

    def test_there_is_a_handle_for_each_side(self):
        self.assertIn('class="panel-tab" data-panel="left"', self.html)
        self.assertIn('class="panel-tab right" data-panel="right"', self.html)

    def test_they_ride_the_toggle_that_was_already_there(self):
        """[data-panel] is wired generically, so a second control for
        the same thing is markup and nothing else -- and the menu
        entry and the handle cannot drift apart."""
        self.assertIn("state.panels[side] = !state.panels[side]", self.js)
        self.assertEqual(self.js.count("state.panels[side] ="), 1)

    def test_the_handle_shows_which_way_it_is(self):
        """Hollow is folded away, filled is there. A toggle that looks
        the same in both states is a button you press twice to find
        out what it did."""
        self.assertIn(".panel-tab.on .panel-tab-art", self.css)
        self.assertIn(".panel-tab-art::before", self.css)

    def test_the_handle_sits_at_the_edge_it_folds(self):
        centre = self.html[self.html.index('<section class="panel panel-centre">'):]
        head = centre[:centre.index('<div id="map-holder"')]
        # The left handle before the view tabs, the right one after
        # everything else: each at the side it belongs to.
        self.assertLess(head.index('data-panel="left"'), head.index('class="tabs"'))
        self.assertLess(head.index('id="record-title"'),
                        head.index('data-panel="right"'))

    def test_no_handle_before_anything_is_open(self):
        self.assertIn(".layout.empty-state .panel-tab", self.css)
