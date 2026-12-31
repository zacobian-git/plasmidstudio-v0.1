"""The shell every tool window sits in.

It is fixed over the whole page, menu bar included, so once you are
in one the Back button is the only control there is. And the windows
were state in a variable and nothing else: the browser had no idea
any of them existed, so a reload lost the one you were working in and
the browser's own Back arrow -- the obvious way out of a screen with
a Back button on it -- left the application.
"""

import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
STATIC = ROOT / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")


class TestAWindowIsSomewhereYouCanBe(unittest.TestCase):

    def test_every_window_has_a_name_in_the_address(self):
        slugs = re.search(r"const WORKSPACE_SLUGS = \{(.*?)\};", JS, re.S)
        self.assertIsNotNone(slugs)
        for which in ("dd", "pcr", "rc", "pd", "cc", "help"):
            with self.subTest(which=which):
                self.assertIn(f"{which}:", slugs.group(1))

    def test_the_generic_tool_window_says_which_tool(self):
        """One pane is moved into it, so "a tool window is open" is
        not enough to put you back where you were."""
        self.assertIn("return tool ? `#tool/${tool}` : ''", JS)

    def test_opening_one_is_somewhere_new(self):
        self.assertIn("history.pushState({ ws: which, tool }, '', hash)", JS)

    def test_a_reload_lands_back_in_it(self):
        self.assertIn("await followTheAddress();", JS)
        boot = re.search(r"async function boot\(\) \{(.*?)\n\}", JS, re.S)
        # After restoreRecord, or the window opens onto pickers with
        # no molecule behind them.
        body = boot.group(1)
        self.assertLess(body.index("restoreRecord"), body.index("followTheAddress"))

    def test_the_browsers_own_back_arrow_works(self):
        self.assertIn("window.addEventListener('popstate'", JS)

    def test_and_answering_it_does_not_push_another_entry(self):
        """Or Back would never get you anywhere: each press would
        record the place it had just taken you from."""
        self.assertIn("if (followingHistory) return;", JS)
        self.assertIn("followingHistory = true;", JS)
        self.assertIn("followingHistory = false;", JS)

    def test_a_name_that_means_nothing_is_ignored(self):
        self.assertIn("return [null, null];", JS)

    def test_a_window_needing_a_molecule_will_not_open_without_one(self):
        self.assertIn("which === 'help' || state.record", JS)


class TestTheWindowsOwnBar(unittest.TestCase):

    def test_it_covers_the_menu_bar(self):
        """Which is why what is in the bar is all there is."""
        rule = re.search(r"\.workspace \{(.*?)\}", CSS, re.S).group(1)
        self.assertIn("position: fixed", rule)
        self.assertIn("inset: 0", rule)

    def test_it_says_which_molecule(self):
        """Every window asks you to pick one and then never says
        which you picked, and the title bar that would have said is
        behind the window."""
        self.assertIn("$('ws-sub').textContent = state.record", JS)
        self.assertIn("circular ? 'circular' : 'linear'", JS)

    def test_you_can_go_straight_to_another_window(self):
        self.assertIn('id="ws-goto"', HTML)
        self.assertIn("fillWorkspaceJump(which)", JS)
        self.assertIn(".ws-jump select", CSS)

    def test_the_list_is_read_off_the_menus(self):
        """Written out a second time, it would be a list of the tools
        that existed on the day it was written."""
        self.assertIn("document.querySelectorAll(sel)", JS)
        self.assertIn("'.menu-list button[data-tool]'", JS)

    def test_and_going_there_is_what_the_menu_entry_does(self):
        """One path into each window, not two."""
        self.assertIn("if (target) target.button.click();", JS)

    def test_a_tool_nobody_has_built_is_not_offered(self):
        self.assertIn("if (button.disabled) continue;", JS)

    def test_two_entries_for_one_window_are_listed_once(self):
        """Gibson and Golden Gate open the same window, under the
        name of the window rather than of either method."""
        self.assertIn("TOOL_TITLES[tool] || button.textContent.trim()", JS)
        self.assertIn("seen.has(key)", JS)

    def test_where_you_are_is_the_entry_that_is_showing(self):
        self.assertIn("function currentJumpKey", JS)
        self.assertIn("target.key === here", JS)


if __name__ == "__main__":
    unittest.main()
