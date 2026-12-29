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
HTML = (STATIC / "index.html").read_text()
JS = (STATIC / "app.js").read_text()
CSS = (STATIC / "style.css").read_text()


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
                    'data-tool="pcr">PCR product',
                    'data-tool="mutagenesis">Mutagenesis primers'):
            self.assertNotIn(old, HTML)


class TestTheThreePartsAreTogether(unittest.TestCase):

    def test_all_three_are_offered(self):
        for which in ("primers", "pcr", "mutagenesis"):
            self.assertIn(f'data-pd="{which}"', HTML)

    def test_each_says_what_it_answers(self):
        for blurb in ("Design a pair", "Check a pair", "Mutagenesis"):
            self.assertIn(blurb, HTML)

    def test_the_panes_are_moved_rather_than_rebuilt(self):
        """Two copies of every field and every renderer would drift
        apart, and the one on screen would be the stale one."""
        self.assertIn("function pdShow(", JS)
        self.assertIn('.tool-pane[data-tool="${which}"]', JS)
        # The originals still exist exactly once each.
        for which in ("primers", "pcr", "mutagenesis"):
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
        for which in ("primers", "pcr", "mutagenesis"):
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
