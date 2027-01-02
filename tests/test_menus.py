"""The menu bar and the guide.

The Action menu is where everything that works on the open molecule
lives; Tools is empty on purpose, kept for tools that work on sequence in
general. Neither fact is visible from Python, and both are the sort of
thing a later edit undoes without noticing, so they are asserted here.
"""

from __future__ import annotations

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STATIC = ROOT / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")


def menu(title: str) -> str:
    """The markup of one menu of the bar, by the name on its button."""
    found = re.search(
        rf'<div class="menu">\s*<button class="menu-title"[^>]*>{title}</button>'
        r'(.*?)</div>', HTML, re.S)
    assert found, f"no {title} menu"
    return found[1]


class TestTheMenuBar(unittest.TestCase):

    def test_the_bar_reads_left_to_right_as_expected(self):
        """The page's bar, not every bar on the page: a tool window
        carries a Save menu of its own, because it is drawn over this
        one."""
        bar = re.search(r'<nav id="menubar".*?</nav>', HTML, re.S)
        assert bar, "no menu bar"
        titles = re.findall(
            r'class="menu-title"[^>]*>([^<]+)</button>', bar[0])
        self.assertEqual(
            titles,
            ["File", "Edit", "View", "Action", "Tools", "Help"])

    def test_every_tool_pane_can_be_reached(self):
        """A pane whose way in moved out of a menu is a pane nobody
        finds. Most are an Action entry of their own; the three
        primer panes are tabs of one Tools window instead, because
        they are three questions about the same thing."""
        panes = set(re.findall(
            r'<section class="tool-pane" data-tool="(\w+)"', HTML))
        action = set(re.findall(r'data-tool="(\w+)"', menu("Action")))
        gathered = set(re.findall(r'data-pd="(\w+)"', HTML))
        self.assertEqual(panes, action | gathered)
        # And the windows that are not panes.
        for item in ("open-dd", "open-rc"):
            self.assertIn(item, menu("Action"))

    def test_the_digest_window_has_one_way_in(self):
        """It had three: "Restriction digest...", "Double digestion..."
        which opened the very same window, and a "Double digest buffer"
        pane that asked for two enzymes again to answer one question
        the window now answers beside the digest it is about."""
        action = menu("Action")
        self.assertNotIn("open-dd-alias", action)
        self.assertNotIn('data-tool="doubledigest"', action)
        self.assertNotIn('data-tool="doubledigest"', HTML)

    def test_the_methods_still_to_build_are_named_and_disabled(self):
        """The menu is the plan. A reader who cannot see what is
        coming assumes it is not coming -- and an entry that looks
        live and does nothing teaches them to distrust the rest."""
        action = menu("Action")
        planned = ("Overlap Extension PCR", "Gateway", "In-Fusion",
                   "NEBuilder", "TA or GC Cloning", "TOPO")
        for name in planned:
            with self.subTest(name=name):
                self.assertIn(name, action)
        # Every one of them disabled, and none of them wired.
        for item in re.findall(r"<button[^>]*>.*?</button>", action, re.S):
            label = re.sub(r"<[^>]+>", "", item)
            if any(name in label for name in planned):
                with self.subTest(label=label.strip()):
                    self.assertIn("disabled", item)
                    self.assertIn('class="soon"', item)

    def test_nothing_enabled_in_the_menu_is_a_dead_button(self):
        """Either an id the page wires, a data-tool that names a pane,
        or disabled. There is no fourth kind."""
        js = (ROOT / "app" / "static" / "app.js").read_text(encoding="utf-8")
        for item in re.findall(r"<button[^>]*>.*?</button>",
                               menu("Action"), re.S):
            if "disabled" in item:
                continue
            label = re.sub(r"<[^>]+>", "", item).strip()
            with self.subTest(label=label):
                ident = re.search(r'id="([\w-]+)"', item)
                tool = re.search(r'data-tool="(\w+)"', item)
                self.assertTrue(ident or tool, "neither an id nor a tool")
                if ident:
                    self.assertIn(f"'{ident.group(1)}'", js)

    def test_each_primer_entry_opens_the_thing_that_exists(self):
        """Not a second copy of it: two implementations of one
        question is how the two come to disagree. PCR has a window of
        its own; Mutagenesis is still a tab of Primer design."""
        js = (ROOT / "app" / "static" / "app.js").read_text(encoding="utf-8")
        self.assertIn("pcr: { pane: 'ws-pcr'", js)
        self.assertIn("pdShow('mutagenesis')", js)
        self.assertIn("openWorkspace('pd')", js)

    def test_a_gathered_pane_is_not_also_an_action_entry(self):
        """Two routes to one tool is the duplication the menus were
        tidied to end."""
        action = set(re.findall(r'data-tool="(\w+)"', menu("Action")))
        gathered = set(re.findall(r'data-pd="(\w+)"', HTML))
        self.assertEqual(action & gathered, set())

    def test_the_tools_menu_holds_primer_design_and_says_what_else_comes(self):
        """BLAST, alignment and the like go here too. A menu that
        explains what is still missing is a promise; a silent one is
        a bug."""
        tools = menu("Tools")
        self.assertIn('id="open-pd"', tools)
        self.assertIn("menu-note", tools)
        self.assertIn("Action", tools)       # it still points at the rest

    def test_the_help_menu_offers_the_guide_the_keys_and_the_version(self):
        help_menu = menu("Help")
        for item in ("mi-help-guide", "mi-help-keys", "mi-help-about"):
            with self.subTest(item=item):
                self.assertIn(f'id="{item}"', help_menu)
                self.assertIn(f"$('{item}')", JS)


class TestWhatIsHeldBack(unittest.TestCase):
    """Built but not offered in this release. A menu entry marked
    "soon" with another door left open beside it is not held back."""

    HELD = re.search(r"const HELD_BACK = \{(.*?)\n\};", JS, re.S)[1]

    def test_every_entry_named_exists(self):
        """A misspelt selector holds nothing back and says nothing."""
        menu_part = re.search(r"menu: \[(.*?)\],\n", self.HELD, re.S)[1]
        for ident in re.findall(r"'#([\w-]+)'", menu_part):
            with self.subTest(ident=ident):
                self.assertIn(f'id="{ident}"', HTML)
        for tool in re.findall(r'data-tool="(\w+)"', menu_part):
            with self.subTest(tool=tool):
                self.assertIn(f'data-tool="{tool}"', menu("Action"))

    def test_every_way_in_asks(self):
        for name in ("showTool", "openWorkspace", "workspaceFromHash",
                     "onSequenceKey", "wireSequenceKeys"):
            with self.subTest(function=name):
                body = re.search(rf"function {name}\(.*?\n\}}", JS, re.S)[0]
                self.assertIn("HELD_BACK", body)

    def test_opening_a_molecule_does_not_enable_them(self):
        body = re.search(r"function syncMenuState\(.*?\n\}", JS, re.S)[0]
        self.assertIn("contains('soon')", body)


class TestTheGuide(unittest.TestCase):

    def topics(self) -> list[str]:
        return re.findall(r'<section class="help-topic" id="(help-[\w-]+)"', HTML)

    def test_every_entry_in_the_list_leads_somewhere(self):
        listed = re.findall(r'class="help-link" data-topic="(help-[\w-]+)"', HTML)
        self.assertEqual(listed, self.topics())
        self.assertGreaterEqual(len(listed), 10)

    def test_every_topic_is_titled(self):
        for section in re.findall(
                r'<section class="help-topic".*?</section>', HTML, re.S):
            self.assertRegex(section, r"<h2>[^<]+</h2>")

    def test_the_menu_can_reach_the_shortcuts_directly(self):
        """Help -> Keyboard shortcuts names a topic that exists."""
        wanted = re.search(r"openHelp\('(help-[\w-]+)'\)", JS)[1]
        self.assertIn(wanted, self.topics())

    def test_the_guide_is_in_the_page_not_fetched(self):
        """It has to match the version you are running, and a help page
        that can fail to load is one you cannot trust."""
        self.assertNotIn("help.html", JS)
        self.assertIn('id="ws-help"', HTML)

    def test_the_shortcuts_listed_are_the_shortcuts_wired(self):
        """A guide that teaches a key the program does not answer to is
        worse than no guide."""
        table = re.search(r'<table class="help-keys">(.*?)</table>', HTML, re.S)[1]
        taught = set(re.findall(r"<kbd>Ctrl (\w)</kbd>", table))
        body = re.search(r"const actions = \{(.*?)\n    \};", JS, re.S)[1]
        wired = set(re.findall(r"^\s*(\w):", body, re.M))
        self.assertEqual({k.lower() for k in taught}, wired)


class TestAboutHasOneDoor(unittest.TestCase):
    """It had a title of its own at the end of the bar as well as an
    entry in Help, a thumb's width apart, both opening the same
    dialog."""

    def test_the_bar_has_no_about_of_its_own(self):
        self.assertNotIn('id="btn-about"', HTML)
        self.assertNotIn("btn-about", JS)

    def test_help_still_opens_it(self):
        self.assertIn('id="mi-help-about"', HTML)
        self.assertIn("$('mi-help-about').addEventListener('click', showAbout)",
                      JS)


if __name__ == "__main__":
    unittest.main()
