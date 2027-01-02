"""Primer design, gathered into one window.

Designing a pair, checking what a pair will actually amplify, and
designing the oligos for a point change are three questions about
one thing. They were three menu entries opening three windows, and
a person who had just designed a pair had to go back to a menu to
check it, which makes the two look unrelated.
"""

import pathlib
import unittest

STATIC = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")


class TestTheToolsMenuHasIt(unittest.TestCase):

    def test_there_is_an_entry(self):
        self.assertIn('id="open-pd"', HTML)
        self.assertIn("Primer design", HTML)

    def test_the_menu_is_no_longer_empty(self):
        self.assertNotIn("Nothing here yet", HTML)

    def test_it_opens_a_window_of_its_own(self):
        """Every tool opens in the full-screen shell, the way double
        digestion does."""
        self.assertIn('id="ws-primers"', HTML)
        self.assertIn("pd: { pane: 'ws-primers'", JS)

    def test_the_old_entries_are_gone(self):
        """One window, one way in. Two routes to the same tool is
        the duplication the Tools menu was meant to end."""
        for old in ('data-tool="primers">Primer design',
                    'data-tool="mutagenesis">Mutagenesis primers'):
            self.assertNotIn(old, HTML)


class TestTheThreePartsAreTogether(unittest.TestCase):
    """Three when this window was built; two now. Checking a pair
    grew a window of its own -- a diagram, a ribbon and a band list
    do not fit in a tab -- and leaving the tab behind would have been
    the duplication this window was made to end."""

    def test_the_remaining_parts_are_offered(self):
        for which in ("primers", "inspect", "mutagenesis"):
            self.assertIn(f'data-pd="{which}"', HTML)

    def test_checking_a_pair_moved_out_rather_than_being_copied(self):
        self.assertNotIn('data-pd="pcr"', HTML)
        self.assertNotIn('data-tool="pcr"', HTML)
        self.assertIn('id="ws-pcr"', HTML)
        self.assertIn("pcr: { pane: 'ws-pcr'", JS)

    def test_each_says_what_it_answers(self):
        for blurb in ("Design a pair", "Inspect an oligo", "Mutagenesis"):
            self.assertIn(blurb, HTML)

    def test_the_panes_are_moved_rather_than_rebuilt(self):
        """Two copies of every field and every renderer would drift
        apart, and the one on screen would be the stale one."""
        self.assertIn("function pdShow(", JS)
        self.assertIn('.tool-pane[data-tool="${which}"]', JS)
        # The originals still exist exactly once each.
        for which in ("primers", "inspect", "mutagenesis"):
            self.assertEqual(
                HTML.count(f'<section class="tool-pane" data-tool="{which}"'),
                1)

    def test_a_pane_is_put_back_when_the_window_closes(self):
        """Left in a hidden window it would be gone from the page."""
        self.assertIn("if (openWorkspaceName === 'pd')", JS)

    def test_only_one_pane_is_shown_at_a_time(self):
        """Moved without clearing, a pane would be in two places."""
        self.assertIn("for (const pane of [...host.children])", JS)


class TestOnlyMenuItemsSwitchTools(unittest.TestCase):
    """The tool panes carry data-tool as well. A click listener on
    those made every click inside a pane re-open the pane's own
    window -- harmless while a pane only ever lived in that window,
    and a way out of any other window that shows one."""

    def test_the_listener_is_on_buttons_not_on_everything(self):
        self.assertIn("querySelectorAll('button[data-tool]')", JS)
        self.assertNotIn("querySelectorAll('[data-tool]')", JS)

    def test_the_panes_are_sections_so_they_are_not_caught(self):
        for which in ("primers", "inspect", "mutagenesis"):
            self.assertIn(f'<section class="tool-pane" data-tool="{which}"',
                          HTML)


class TestItSaysWhatItIsWorkingOn(unittest.TestCase):
    """The primer tools read the molecule the rest of the page has
    open, so a picker here has to switch that rather than pretend
    the window keeps its own."""

    def test_there_is_a_molecule_picker(self):
        self.assertIn('id="pd-molecule"', HTML)
        self.assertIn("fill('pd-molecule')", JS)

    def test_choosing_one_switches_the_open_molecule(self):
        self.assertIn("function pdPick(", JS)
        self.assertIn("/api/switch?key=", JS)

    def test_it_names_what_is_open(self):
        self.assertIn("function pdNote(", JS)

    def test_and_says_so_when_nothing_is(self):
        self.assertIn("Nothing is open.", JS)


class TestTheConditionsPanel(unittest.TestCase):
    """Tm is a function of the reaction. The window quoted one as a
    footnote and gave no way to change it."""

    def test_the_four_that_matter_are_offered(self):
        for box in ("cond-primer", "cond-na", "cond-mg", "cond-dntp"):
            self.assertIn(f'id="{box}"', HTML)

    def test_it_is_folded_away_by_default(self):
        """Most runs are an ordinary Taq PCR and the defaults are
        right; four spin boxes permanently open are four chances to
        mistype a number nobody meant to change."""
        self.assertIn('<details id="pd-conditions"', HTML)

    def test_they_ride_along_on_every_call_that_quotes_a_tm(self):
        """Named rather than counted.  A count says nothing about
        which caller was forgotten, and it fails every time a new
        route is added whether or not that route got it right --
        which is the opposite of what this is here to catch."""
        self.assertIn("function conditionsQuery(", JS)
        routes = ("/api/primers/design", "/api/primers/inspect",
                  "/api/pcr?", "/api/pcr/save", "/api/pcr/piece.gb",
                  "/api/pcr/report")
        for route in routes:
            found = [i for i in range(len(JS))
                     if JS.startswith(route, i)]
            self.assertTrue(found, f"{route} is not called at all")
            for at in found:
                # Either side of the route, not only after it: where
                # two routes share one query they build it once, above
                # them both, so the conditions can be appended before
                # the route that carries them is written down.
                near = JS[max(0, at - 500):at + 700]
                self.assertIn("conditionsQuery()", near,
                              f"{route} quotes a melting temperature but "
                              f"does not say which reaction it is for")

    def test_the_panel_shows_its_own_arithmetic(self):
        """Magnesium stabilises a duplex far more than sodium, and
        dNTPs chelate it, so the free magnesium is what counts."""
        self.assertIn("function showEquivalent(", JS)
        self.assertIn("120 * Math.sqrt(free)", JS)

    def test_there_is_a_way_back(self):
        self.assertIn('id="cond-reset"', HTML)
        self.assertIn("function resetConditions(", JS)

    def test_resetting_does_not_submit_the_details(self):
        self.assertIn("event.preventDefault();", JS)


class TestInspectingAnOligo(unittest.TestCase):

    def test_it_is_one_of_the_tabs(self):
        self.assertIn('data-pd="inspect"', HTML)
        self.assertIn('data-tool="inspect"', HTML)

    def test_it_has_somewhere_to_paste_and_something_to_press(self):
        self.assertIn('id="oligo-seq"', HTML)
        self.assertIn('id="btn-oligo"', HTML)

    def test_enter_works_as_well_as_the_button(self):
        self.assertIn("event.key === 'Enter'", JS)

    def test_the_properties_are_laid_out_as_a_strip(self):
        self.assertIn(".oligo-props", CSS)
        self.assertIn(".oligo-sites", CSS)

    def test_an_exact_site_reads_differently_from_a_loose_one(self):
        self.assertIn(".oligo-sites .exact", CSS)
        self.assertIn(".oligo-sites .loose", CSS)


class TestTheScreenDoesNotContradictItself(unittest.TestCase):

    def test_a_tail_puts_both_tms_up_labelled(self):
        """Quoting the whole-oligo Tm beside a sentence saying only
        the annealed part counts is two answers to one question."""
        self.assertIn("'Tm, whole oligo' : 'Tm'", JS)
        self.assertIn("Tm, annealing part", JS)


class TestTheWindowDoesNotSayThingsTwice(unittest.TestCase):
    """The window writes each tab's blurb, so a pane repeating it
    below is the same sentence twice on one screen."""

    def test_the_moved_panes_dropped_their_own(self):
        self.assertNotIn("Predicts every product this pair can make", HTML)
        self.assertIn("One primer you already have", HTML)  # the tab says it

    def test_the_main_column_is_a_reading_width(self):
        """Six properties stretched across a wide screen are six
        labels nobody can pair with a value."""
        self.assertIn("max-width: 940px", CSS)


class TestTheHelpWasUpdated(unittest.TestCase):

    def test_it_points_at_the_new_place(self):
        self.assertIn("Tools \u2192 Primer design", HTML)
        self.assertNotIn("Action \u2192 Primer design", HTML)


class TestItIsStyled(unittest.TestCase):

    def test_the_window_has_its_own_layout(self):
        self.assertIn(".pd-body", CSS)
        self.assertIn(".pd-tabs", CSS)

    def test_the_moved_panes_lose_the_sidebar_width(self):
        """They were written for a narrow column and still carry it."""
        self.assertIn("#pd-host .tool-pane", CSS)


if __name__ == "__main__":
    unittest.main()
