"""Every tool opens in the full-screen shell.

A tool squeezed into a side column beside a map and a sequence is a
tool you squint at. Double digestion got its own window first; the
rest followed rather than staying in the column.
"""

import pathlib
import re
import unittest

STATIC = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")

TOOLS = sorted(set(re.findall(
    r'<section class="tool-pane" data-tool="([a-z]+)"', HTML)))


class TestTheSharedShell(unittest.TestCase):

    def test_there_are_tools_to_test(self):
        self.assertGreater(len(TOOLS), 5)

    GATHERED = {"primers", "inspect", "mutagenesis"}

    def test_every_tool_has_a_way_in(self):
        """An Action entry of its own, or a tab of the one window
        that gathers the primer tools: designing a pair, checking a
        pair and mutagenesis are three questions about one thing."""
        for tool in TOOLS:
            with self.subTest(tool=tool):
                if tool in self.GATHERED:
                    self.assertIn(f'data-pd="{tool}"', HTML)
                else:
                    self.assertIn(
                        f'<button class="checkable" role="menuitemradio" '
                        f'data-tool="{tool}"', HTML)

    def test_the_shell_has_a_place_to_put_a_tool(self):
        self.assertIn('id="ws-tool"', HTML)
        self.assertIn('id="ws-tool-main"', HTML)
        self.assertIn('id="ws-tool-side"', HTML)

    def test_the_shell_markup_comes_before_the_script(self):
        self.assertLess(HTML.index('id="ws-tool"'), HTML.index("<script src="))

    def test_opening_a_tool_opens_the_window(self):
        self.assertIn("openToolWorkspace", JS)
        body = JS[JS.index("function showTool("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("openToolWorkspace", body)

    def test_the_pane_is_moved_rather_than_rebuilt(self):
        """Rebuilding each tool inside the shell would mean two of
        every element id, so every lookup becomes ambiguous, and two
        copies of the markup to keep in step."""
        self.assertIn("returnToolHome", JS)
        self.assertIn("$('ws-tool-main').append(pane)", JS)

    def test_closing_the_window_puts_everything_back(self):
        body = JS[JS.index("function closeWorkspace("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("returnToolHome", body)

    def test_the_enzyme_list_can_travel_with_a_tool_that_reads_it(self):
        """The same list, moved, not a second one rendered there: two
        pickers over one selection is how they end up disagreeing.

        No tool needs it today -- the digest table and the gel were
        the two, and both became panels of the digest workspace, which
        has a picker of its own. The machinery is kept so that naming
        a tool is all the next one would take.
        """
        self.assertIn("TOOLS_NEEDING_ENZYMES", JS)
        self.assertIn("TOOLS_NEEDING_ENZYMES.has(name)", JS)
        self.assertIn("#ws-tool-side .panel-left", CSS)

    def test_marking_a_tool_is_separate_from_opening_it(self):
        """The page wires itself at load and marks the remembered
        tool then. If that opened a window, every visit would start
        in a tool chosen on some other day, hiding the plasmid the
        person just opened."""
        self.assertIn("function markTool(", JS)
        body = JS[JS.index("function markTool("):]
        body = body[:body.index("\n}\n")]
        self.assertNotIn("openToolWorkspace", body)
        self.assertIn("markTool(state.tool)", JS)

    def test_the_constant_is_declared_before_the_load_time_call(self):
        """It was not, once: the wiring at the end of the file called
        into code holding a const declared further down, and the whole
        script died on `Cannot access ... before initialization`."""
        self.assertLess(JS.index("const TOOLS_NEEDING_ENZYMES"),
                        JS.index("markTool(state.tool)"))

    def test_each_column_scrolls_on_its_own(self):
        """The column can hold 652 enzymes. With the body scrolling as
        one, the list pushed the tool itself off the bottom of the
        page."""
        block = CSS[CSS.index(".ws-tool {"):]
        self.assertIn("#ws-tool-side #enzyme-list", block)
        self.assertIn("overflow-y: auto", block)
