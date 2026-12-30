"""Tests for the PCR window's markup and wiring.

The window exists because three things have to be read together, and
each of them has a way of being quietly wrong:

A length alone cannot say whether the pair is any good. A count of
mismatches cannot say whether the PCR will work, because a mismatch
four bases from the 3' end kills it and the same mismatch four bases
from the 5' end does nothing. And a full-length Tm is the wrong number
for every tailed cloning primer.

Most of what follows guards those three, and the column alignment the
diagram depends on.
"""

from __future__ import annotations

import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

STATIC = ROOT / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")
SERVER = (ROOT / "app" / "server.py").read_text(encoding="utf-8")

WINDOW = HTML[HTML.index('id="ws-pcr"'):HTML.index('<!-- Restriction cloning.')]


class TestItIsAWindowAndNotAPane(unittest.TestCase):

    def test_the_window_is_registered_under_its_own_name(self):
        self.assertIn("pcr: { pane: 'ws-pcr', title: 'PCR' }", JS)

    def test_the_action_entry_opens_it(self):
        self.assertIn("pcr.addEventListener('click', () => openWorkspace('pcr'))",
                      JS)

    def test_the_tab_it_replaced_is_gone_rather_than_left_beside_it(self):
        """Two routes to one tool is the duplication the menus were
        tidied to end, and the second one would be the stale one."""
        self.assertNotIn('data-pd="pcr"', HTML)
        self.assertNotIn('data-tool="pcr"', HTML)
        self.assertNotIn("function runPcr(", JS)

    def test_every_id_the_window_uses_exists_in_the_markup(self):
        for name in ("pcr-molecule", "pcr-fwd", "pcr-rev", "pcr-fwd-strip",
                     "pcr-rev-strip", "pcr-swap", "pcr-clear", "pcr-verdict",
                     "pcr-ribbon", "pcr-anneal", "pcr-products"):
            with self.subTest(name=name):
                self.assertIn(f'id="{name}"', WINDOW)

    def test_it_opens_saying_what_to_do(self):
        """An empty Amplicon heading reads as "no product", which is an
        answer, and nothing has been asked yet."""
        self.assertIn("if (which === 'pcr') await pcrRun();", JS)
        self.assertIn("Paste a forward and a reverse primer.", JS)


class TestTheOligoBoxes(unittest.TestCase):

    def test_they_are_boxes_not_lines(self):
        """A cloning primer with a tail runs past 50 bases, and a
        single-line field scrolls the 5' end out of sight -- which is
        exactly where the tail is."""
        self.assertEqual(WINDOW.count("<textarea"), 2)
        self.assertIn('id="pcr-fwd"', WINDOW)
        self.assertIn('id="pcr-rev"', WINDOW)

    def test_the_reverse_one_says_it_is_not_reverse_complemented(self):
        """The commonest way to get no product at all."""
        self.assertIn("not reverse", WINDOW.lower())

    def test_digits_are_stripped_as_well_as_whitespace(self):
        """Sequences are pasted out of papers with their positions
        down the margin, and the numbers are not bases."""
        self.assertIn(r"replace(/[\s\d]/g, '')", JS)

    def test_the_strip_quotes_no_melting_temperature(self):
        """Which part of an oligo anneals is not known until it has
        been laid against a template. A number beside the box would be
        the one that is wrong for every tailed primer; the diagram
        quotes the annealed-only Tm, where the tail is known."""
        body = JS[JS.index("async function pcrStrip("):
                  JS.index("async function pcrRun(")]
        self.assertNotIn("d.tm", body)
        self.assertIn("% GC", body)

    def test_the_server_is_not_asked_on_every_keystroke(self):
        self.assertIn("const PCR_WAIT", JS)
        self.assertIn("pcrTimer = setTimeout(pcrRun, PCR_WAIT)", JS)


class TestTheAnnealingDiagram(unittest.TestCase):

    def test_it_draws_three_rows(self):
        body = JS[JS.index("function annealBlock("):JS.index("function wirePcrWindow(")]
        for cls in ("is-primer", "is-ties", "is-template"):
            with self.subTest(cls=cls):
                self.assertIn(cls, body)

    def test_the_rows_line_up_because_every_cell_is_one_character_wide(self):
        """Three rows that disagree by a fraction of a character are
        three rows nobody can read a mismatch off."""
        self.assertIn(".anneal-base { width: 1ch; }", CSS)
        self.assertIn("white-space: nowrap", CSS)

    def test_the_tail_is_spaced_out_of_the_other_two_rows(self):
        """Padding it with dashes would read as a run of mismatches.
        It pairs with nothing, so there is nothing under it."""
        self.assertIn("const pad = '\\u00a0'.repeat(binding.tail);", JS)
        self.assertIn("anneal-tail", JS)

    def test_the_3_prime_end_is_marked_rather_than_left_to_be_counted(self):
        self.assertIn("const PCR_CLAMP", JS)
        self.assertIn("is-clamp", JS)
        self.assertIn(".anneal-base.is-clamp", CSS)

    def test_one_clamp_rule_serves_both_primers(self):
        """Both rows read along the oligo, so the 3' end is on the
        right for the reverse primer as well. Reading along the top
        strand instead would need two rules and would draw the reverse
        primer backwards."""
        self.assertIn("i >= n - PCR_CLAMP", JS)
        # One expression decides it, with no branch on strand: the
        # same end of the drawn row is the 3' end either way.
        block = JS[JS.index("function annealBlock("):
                   JS.index("function wirePcrWindow(")]
        self.assertEqual(block.count("is-clamp"), 1)
        self.assertNotIn("strand ===", block)

    def test_a_mismatch_is_coloured_and_its_tie_dropped(self):
        self.assertIn("anneal-base.is-off", CSS)
        self.assertIn("el.textContent = tiesOf ? (bad ? '\\u00a0' : '|')", JS)


class TestWhatTheWindowSays(unittest.TestCase):

    def test_the_verdict_has_three_states_and_so_does_its_styling(self):
        for tone in ("ok", "warn", "bad"):
            with self.subTest(tone=tone):
                self.assertIn(f".pcr-verdict.{tone}", CSS)
                self.assertIn(f"pcrSay('{tone}'", JS)

    def test_more_than_one_band_is_said_first_and_said_as_a_problem(self):
        self.assertIn("products.length > 1", JS)
        self.assertIn("More than one band", JS)

    def test_a_feature_the_primers_cut_through_is_called_out(self):
        """Half a gene in an amplicon is invisible on a gel."""
        self.assertIn("product.broken.length", JS)
        self.assertIn("Cut through:", JS)

    def test_the_tails_are_drawn_apart_from_the_body(self):
        self.assertIn(".pcr-tail", CSS)
        self.assertIn("in the product, not on", JS)


class TestItAsksAboutTheMoleculeItIsShowing(unittest.TestCase):
    """The window carries its own template picker, so the pair being
    checked need not be against whatever the main window happens to
    have open."""

    def test_the_picker_is_filled_with_the_others(self):
        self.assertIn("fill('pcr-molecule')", JS)

    def test_the_key_rides_on_both_calls(self):
        for route in ("/api/pcr?forward=", "/api/primers/inspect?seq="):
            with self.subTest(route=route):
                at = JS.index(route)
                self.assertIn("key=", JS[at:at + 400])

    def test_the_server_falls_back_rather_than_refusing(self):
        """Every older caller sends no key and must keep working
        against the active record exactly as before."""
        self.assertIn("def _keyed(query)", SERVER)
        self.assertIn("else SESSION.require()", SERVER)
        for route in ('if route == "/api/pcr":',
                      'if route == "/api/primers/inspect":'):
            with self.subTest(route=route):
                at = SERVER.index(route)
                self.assertIn("_keyed(query)", SERVER[at:at + 300])


if __name__ == "__main__":
    unittest.main()
