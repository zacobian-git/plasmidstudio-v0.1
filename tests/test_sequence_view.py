"""The sequence view, and the width of one line of it.

A fixed sixty bases left most of a maximised window empty, and every base
that does not fit on the screen is a scroll. The count is measured from
the panel instead, which means it also has to survive the panel changing
size underneath it.

The arithmetic runs in the browser, so what can be checked from here is
that the pieces are present and that the three places which have to agree
about the width of the number gutter still do. The behaviour itself was
driven in a real browser.
"""

from __future__ import annotations

import re
import unittest


class TestTheSequenceViewFillsItsPanel(unittest.TestCase):
    """The line width is measured, not fixed at sixty.

    These are source-level checks: the arithmetic lives in the browser,
    and what can be asserted from here is that the pieces it needs are
    present and that the three places which have to agree about the
    gutter still do.
    """

    @classmethod
    def setUpClass(cls):
        import pathlib
        here = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
        cls.js = (here / "app.js").read_text(encoding="utf-8")
        cls.css = (here / "style.css").read_text(encoding="utf-8")

    def test_the_width_is_measured_rather_than_assumed(self):
        self.assertIn("function seqLineWidth", self.js)
        # Measured from the font in use: a hard-coded character ratio
        # would wrap the line on whichever platform set it widest.
        self.assertIn("getBoundingClientRect().width / 100", self.js)

    def test_every_caller_asks_for_a_measured_width(self):
        """A caller left on the default would be the one narrow block."""
        calls = re.findall(r"sequenceBlock\((.*?)\)\)?;", self.js, re.S)
        used = [c for c in calls if "residues" not in c]
        self.assertEqual(len(used), 3, used)
        for call in used:
            # Either measured on the spot or handed a width that was.
            self.assertIn("width", call, call[:60])

    def test_the_width_stays_a_whole_number_of_groups(self):
        """The annotation rows are positioned in character columns that
        assume a space after every tenth base. A part-group at the end of
        a line puts every flag after it over the wrong base."""
        self.assertRegex(self.js, r"groups \* SEQ_GROUP")

    def test_the_gutter_is_named_once_and_matches_the_stylesheet(self):
        match = re.search(r"const SEQ_GUTTER = (\d+);", self.js)
        self.assertIsNotNone(match)
        gutter = int(match.group(1))
        # .seq-num's min-width plus .seq-line's gap, and .seq-ann's left
        # margin, all have to come to the same number.
        self.assertIn(f"margin-left: {gutter}px", self.css)
        width = int(re.search(r"\.seq-num \{[^}]*min-width: (\d+)px",
                              self.css).group(1))
        gap = int(re.search(r"\.seq-line \{[^}]*gap: (\d+)px",
                            self.css).group(1))
        self.assertEqual(gutter, width + gap)

    def test_it_relays_out_when_the_panel_changes_size(self):
        self.assertIn("ResizeObserver", self.js)
        self.assertIn("function layoutSequence", self.js)

    def test_a_relayout_does_not_go_back_to_the_server(self):
        """Nothing about the molecule changed, only how much fits."""
        self.assertIn("holder._seqData", self.js)

    def test_the_reader_keeps_their_place_across_a_relayout(self):
        self.assertIn("firstVisibleBase", self.js)
        self.assertIn("scrollBaseIntoView", self.js)

    def test_scroll_positions_are_measured_against_the_holder(self):
        """offsetTop is measured from the nearest positioned ancestor,
        which is not the holder, so mixing it with scrollTop scrolls to
        the wrong line."""
        self.assertIn("function lineOffset", self.js)
        self.assertNotRegex(self.js, r"scrollTop = line\.offsetTop")


if __name__ == "__main__":
    unittest.main()
