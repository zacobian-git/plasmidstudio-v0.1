"""How many bases is that?

A map answers "where" by drawing. It cannot answer "how many bases"
by drawing, and counting them off the ruler by eye is how people
arrive at a primer in the wrong place. Pick a thing and the bar at
the foot of the canvas says how big it is; shift-pick a second and
it says how far apart they are.

These are about the page: the markup the gesture needs, and the
arithmetic behind the number. The drawing of the span itself is
tested with the rest of the renderer.
"""

from __future__ import annotations

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
HTML = (ROOT / "app" / "static" / "index.html").read_text(encoding="utf-8")
JS = (ROOT / "app" / "static" / "app.js").read_text(encoding="utf-8")
CSS = (ROOT / "app" / "static" / "style.css").read_text(encoding="utf-8")


def body_of(name: str) -> str:
    """One function out of app.js, by name."""
    head = f"function {name}("
    at = JS.index(head)
    return JS[at:JS.index("\n}", at)]


class TestTheBarIsThere(unittest.TestCase):

    def test_the_canvas_has_a_measure_bar(self):
        for ident in ("measure", "measure-what", "measure-size",
                      "measure-extra", "measure-tip", "measure-clear"):
            with self.subTest(ident=ident):
                self.assertIn(f'id="{ident}"', HTML)

    def test_it_starts_blank(self):
        """Nothing is selected when the page opens, and a bar reporting
        on nothing is a row of furniture."""
        tag = re.search(r'<div id="measure"[^>]*>', HTML)
        self.assertIsNotNone(tag)
        self.assertIn("is-empty", tag.group(0))

    def test_it_keeps_its_box_when_it_is_blank(self):
        """`hidden` would take it out of the layout, and the view above
        it would resize every time anything was picked or dropped --
        the map jumping under the click that chose a feature.  It goes
        invisible instead, so the space stays spoken for."""
        rule = re.search(r"\.measure\.is-empty\s*\{([^}]*)\}", CSS)
        self.assertIsNotNone(rule, "no rule blanks the bar")
        self.assertIn("visibility", rule.group(1))
        self.assertNotIn("display", rule.group(1))
        tag = re.search(r'<div id="measure"[^>]*>', HTML)
        self.assertNotIn("hidden", tag.group(0))


    def test_it_is_under_the_canvas_and_not_in_a_tool_panel(self):
        """The question is the same under the map and under the
        sequence, and an answer that moves between views is one you
        hunt for. It used to live inside the Edit pane, where you saw
        it only if you had opened Edit."""
        canvas = HTML[HTML.index('class="panel panel-centre"'):
                      HTML.index('class="panel panel-right"')]
        self.assertIn('id="measure"', canvas)

    def test_the_bar_is_styled_not_just_present(self):
        self.assertIn(".measure {", CSS)
        self.assertIn(".measured", CSS)


class TestTheHighlightCanBeSeen(unittest.TestCase):
    """A selection you have to look for is one you stop trusting."""

    def test_all_three_views_use_one_colour(self):
        """The maps draw it, the sequence paints it, and the two
        drifting apart would be the same selection in two colours."""
        render = (ROOT / "plasmid" / "render.py").read_text(encoding="utf-8")
        colour = re.search(r'^SELECTION = "(#[0-9a-f]{6})"', render,
                           re.M).group(1)
        self.assertIn(f"--selection:   {colour};", CSS)
        self.assertIn("background: var(--selection)", CSS)

    def test_the_band_clears_the_feature_track_it_sits_under(self):
        """Centred on the backbone and narrower than a feature, it
        vanished the moment one sat on it -- which on a real plasmid
        is most of the way round."""
        from plasmid.render import MapStyle

        st = MapStyle()
        self.assertGreater(st.selection_width, st.feature_thickness)

    def test_the_axis_band_is_narrower_than_the_circles(self):
        """The linear map has its features in rows below the axis, so
        there is no track to clear; at the circle's width the band
        swallowed the base numbers printed under it."""
        from plasmid.render import MapStyle

        st = MapStyle()
        self.assertLess(st.axis_selection_width, st.selection_width)


class TestWhatCountsAsAThing(unittest.TestCase):

    def test_a_cut_site_is_read_as_a_bond_not_a_base(self):
        """data-site is the number of bases before the cut, so the cut
        sits between base `at` and `at + 1` and the map draws `at + 1`
        beside the tick. Read as a base number, every measurement came
        out one base short and the bar disagreed with the label the
        reader had just clicked."""
        body = body_of("measurePoint")
        self.assertIn("Number(el.dataset.site)", body)
        self.assertNotIn("Number(el.dataset.site) - 1", body)

    def test_a_site_is_a_point_and_a_feature_is_a_span(self):
        body = body_of("measurePoint")
        self.assertIn("kind: 'site'", body)
        self.assertIn("kind: 'feature'", body)
        # A point has no length of its own: both ends are the same base.
        self.assertIn("at, to: at", body)

    def test_the_name_is_carried_with_the_position(self):
        """Two numbers cannot say "EcoRI to BamHI", and that, not a
        pair of numbers, was the question."""
        body = body_of("measurePoint")
        self.assertIn("name:", body)
        self.assertIn("dataset.enzyme", body)


class TestTheArithmetic(unittest.TestCase):
    """The forward span in Python, so the wrap is checked and not
    assumed."""

    @staticmethod
    def forward(frm: int, to: int, n: int) -> int:
        return ((to - frm) % n + n) % n

    def test_the_short_way_and_the_long_way_add_up_to_the_molecule(self):
        n = 5500
        for frm, to in ((2246, 2015), (0, 1), (100, 4000), (4000, 100)):
            with self.subTest(frm=frm, to=to):
                there = self.forward(frm, to, n)
                back = self.forward(to, frm, n)
                self.assertEqual(there + back, n)

    def test_going_forward_past_the_origin_is_the_long_way(self):
        """EcoRI at 2247 to BamHI at 2016 on a 5,500 bp circle is 5,269
        bases forward, not 231: forward means forward."""
        self.assertEqual(self.forward(2246, 2015, 5500), 5269)
        self.assertEqual(self.forward(2015, 2246, 5500), 231)

    def test_the_js_does_the_same_thing(self):
        """Measured against the function the page actually calls.

        This used to read spanForward, which nothing called: the live
        arithmetic had moved into selectionLength and was written a
        different way, so the guard was watching a copy while the
        working one went unchecked.
        """
        body = body_of("selectionLength")
        self.assertIn("state.record.length - sel.start + sel.end", body)

    def test_and_the_two_spellings_agree(self):
        """selectionLength subtracts where the Python takes a modulus.
        They are the same only because a selection's ends are already
        inside the molecule, which is worth stating rather than
        trusting."""
        n = 5500
        def as_the_js_does(start, end):
            return end - start if start <= end else n - start + end
        for start, end in ((2246, 2015), (0, 1), (100, 4000), (4000, 100),
                           (0, 0), (5499, 0)):
            with self.subTest(start=start, end=end):
                self.assertEqual(as_the_js_does(start, end),
                                 self.forward(start, end, n))


class TestTheGestures(unittest.TestCase):

    def test_a_cut_site_can_be_clicked_on_the_map(self):
        """It could not before: only features answered to a click, so
        a map could tell you where EcoRI cuts and not how far that was
        from anything."""
        body = body_of("wireMapFeatures")
        self.assertIn(".site-label", body)

    def test_shift_measures_from_what_is_already_picked(self):
        body = body_of("wireMapFeatures")
        self.assertIn("event.shiftKey", body)
        self.assertIn("extend: event.shiftKey", body)

    def test_the_sequence_view_takes_the_same_two_gestures(self):
        """One gesture that works on the map and not in the sequence
        is a gesture nobody trusts."""
        body = body_of("wireSequenceAnnotations")
        self.assertIn("seq-site", body)
        self.assertIn("extend: event.shiftKey", body)

    def test_a_dragged_span_drops_the_names(self):
        """It was dragged, not picked, so there is no "EcoRI to BamHI"
        behind it; the old names left up would caption the new span."""
        body = body_of("setSelection")
        self.assertIn("state.measure = null", body)

    def test_escape_and_clear_both_let_go(self):
        self.assertIn("clearMeasure", body_of("wireMeasureBar"))
        self.assertIn("measure-clear", body_of("wireMeasureBar"))

    def test_the_far_end_is_marked_again_after_a_redraw(self):
        """The map is replaced wholesale on every redraw, so the ring
        on the second thing goes with it."""
        self.assertIn("markMeasured();", body_of("renderView"))


class TestWhatTheBarSays(unittest.TestCase):

    def test_a_circle_is_told_about_both_ways_round(self):
        """There are two answers and only one is on screen. Saying the
        other costs a clause and saves a cloning."""
        body = body_of("renderMeasureBar")
        self.assertIn("the other way round", body)
        self.assertIn("state.record.circular", body)

    def test_a_lone_cut_site_says_what_to_do_next(self):
        """One cut has no length. Left saying "0 bp" it reads as a
        measurement that failed."""
        body = body_of("renderMeasureBar")
        self.assertIn("cuts at", body)
        self.assertIn("Shift-click another", body)

    def test_it_goes_blank_when_nothing_is_selected(self):
        """Blank, not gone: see
        TestTheBarIsThere.test_it_keeps_its_box_when_it_is_blank."""
        body = body_of("renderMeasureBar")
        self.assertIn("is-empty", body)
        self.assertNotIn("bar.hidden", body)


class TestTheProvenanceNoteGoesAway(unittest.TestCase):
    """It says where the cut positions came from, which is worth
    saying once. Said across the top of every screen for the rest of
    the session it is furniture, and a reader who has stopped seeing
    it has stopped seeing it on the day it says something else."""

    def test_it_retires_itself_after_ten_seconds(self):
        self.assertIn("const BANNER_SHOWN = 10000;", JS)
        self.assertIn("BANNER_SHOWN", body_of("startBannerClock"))

    def test_the_ten_seconds_are_ten_seconds_on_screen(self):
        """body.no-record hides the note while nothing is open, and
        the catalogue loads long before anybody has opened a
        molecule. A clock started then runs out behind the start
        screen, and the note is never read at all."""
        self.assertIn("body.no-record #banner", CSS)
        self.assertIn("no-record", body_of("bannerShowing"))
        self.assertIn("if (!bannerArmed || !bannerShowing()) return;",
                      body_of("startBannerClock"))
        # And opening a molecule is what starts it.
        self.assertIn("startBannerClock()", body_of("setEmptyState"))

    def test_the_warning_version_stays_put(self):
        """"These cut positions have not been checked" is the one
        thing on this screen that must still be there when you come
        back to it: a map drawn from a wrong cut looks right, and the
        ligation is what fails."""
        shown = JS[JS.index("const banner = $('banner');"):]
        shown = shown[:shown.index("renderEnzymes();")]
        self.assertIn("if (data.unverified_count === 0) retireBanner();", shown)

    def test_reading_it_stops_the_clock(self):
        """A note that vanishes mid-sentence is worse than one that
        stays."""
        body = body_of("retireBanner")
        self.assertIn("mouseenter", body)
        self.assertIn("mouseleave", body)
        self.assertIn("clearTimeout", body)
        # Attached once, not on every catalogue load: the listeners
        # would stack up and each would clear the same timer again.
        self.assertIn("if (!bannerArmed)", body)

    def test_it_fades_rather_than_being_cut(self):
        """The row above the map closing up without warning reads as
        the page having jumped."""
        self.assertIn(".banner.going", CSS)
        self.assertIn("opacity: 0;", CSS)
        self.assertIn("$('banner').classList.add('going')", JS)

    def test_the_close_button_and_the_clock_do_one_thing(self):
        """Two ways to hide it that forgot different halves of the
        job -- the layout class, the pending timer -- is how a hidden
        banner comes back on the next redraw."""
        self.assertIn("close.addEventListener('click', hideBanner)", JS)
        body = body_of("hideBanner")
        self.assertIn("clearTimeout(bannerTimer)", body)
        self.assertIn("has-banner", body)


if __name__ == "__main__":
    unittest.main()
