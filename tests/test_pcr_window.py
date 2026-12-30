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


class TestThePrimersHaveNames(unittest.TestCase):
    """A primer in a freezer has a name, and that name is how it is
    asked for, written in a notebook and read off a map. "Forward" is
    a fallback, not an answer: with two pairs under consideration it
    says nothing about which one you are looking at."""

    def test_there_is_a_box_for_each(self):
        for name in ("pcr-fwd-name", "pcr-rev-name"):
            with self.subTest(name=name):
                self.assertIn(f'id="{name}"', WINDOW)

    def test_the_name_falls_back_rather_than_being_required(self):
        self.assertIn("function pcrName(", JS)
        self.assertIn("'Forward' : 'Reverse'", JS)

    def test_it_is_what_the_map_and_the_diagram_say(self):
        self.assertIn("pcrName(which)}`", JS)        # the map arrow
        self.assertIn("annealBlock(pcrName('fwd')", JS)

    def test_naming_redraws_without_predicting_again(self):
        """A name changes what is drawn, not what comes out of the
        tube."""
        at = JS.index("'pcr-fwd-name', 'pcr-rev-name'")
        self.assertIn("renderPcr()", JS[at:at + 300])
        self.assertNotIn("pcrRun()", JS[at:at + 300])

    def test_a_swap_carries_the_names_with_the_oligos(self):
        self.assertIn("['pcr-fwd-name', 'pcr-rev-name']", JS)


class TestSeeingItOnTheSequence(unittest.TestCase):
    """Zoomed in far enough, the question stops being "where is the
    primer" and becomes "does it fit here"."""

    def test_the_zoom_row_is_only_on_the_line(self):
        """A circle cannot be zoomed to single bases without becoming
        a line, and offering it there is offering to switch view
        without saying so."""
        self.assertIn('id="pcr-focus"', WINDOW)
        self.assertIn("row.hidden = pcrView !== 'linear'", JS)

    def test_it_offers_each_primer_and_the_way_back(self):
        for which in ('data-pcrfocus=""', 'data-pcrfocus="fwd"',
                      'data-pcrfocus="rev"'):
            with self.subTest(which=which):
                self.assertIn(which, WINDOW)

    def test_the_buttons_are_relabelled_when_the_primers_are_named(self):
        self.assertIn("button.textContent = pcrName(which)", JS)

    def test_the_oligo_is_sent_in_top_strand_order(self):
        """A reverse primer is written 3'-to-5' across the page, so
        it is reversed before it goes, and the renderer can stand
        each base over the one it pairs with without knowing about
        strands."""
        body = JS[JS.index("function pcrLetters("):
                  JS.index("function pcrZoomSpan(")]
        self.assertIn("binding.strand > 0", body)
        self.assertIn("[...binding.primer].reverse().join('')", body)

    def test_the_tail_is_not_sent(self):
        """It pairs with nothing, so there is no base under it, and a
        letter over a base it does not touch is a lie about the
        template."""
        body = JS[JS.index("function pcrLetters("):
                  JS.index("function pcrZoomSpan(")]
        self.assertNotIn("tail", body)

    def test_the_zoom_stays_inside_what_the_renderer_will_letter(self):
        """Past about one base per seven pixels it stops drawing
        letters, and a zoom landing the wrong side of that shows
        nothing it promised."""
        self.assertIn("function pcrZoomSpan(", JS)
        self.assertIn("/ 7)", JS)

    def test_the_tabs_that_choose_a_view_are_the_only_ones_that_do(self):
        """A .tab without data-view belongs to another group. The
        page used to call setView(undefined) on every click in one,
        and clear its mark whenever the main view changed."""
        self.assertIn("querySelectorAll('.tab[data-view]')", JS)
        self.assertNotIn("querySelectorAll('.tab')", JS)


class TestTheGelIsBesideTheProducts(unittest.TestCase):
    """Two views of one answer: the list says what came out, the gel
    says what you will see. Clicking either shows that product
    everywhere else in the window."""

    def test_it_is_in_the_right_hand_column(self):
        side = WINDOW[WINDOW.index('<aside class="ws-side">'):]
        for name in ("pcr-gel", "pcr-ladder", "pcr-ladder-why"):
            with self.subTest(name=name):
                self.assertIn(f'id="{name}"', side)

    def test_it_is_drawn_by_the_same_function_as_the_digest_gel(self):
        """Two copies would drift apart until the two windows
        disagreed about what an agarose gel looks like."""
        self.assertIn("function drawGel(", JS)
        self.assertEqual(JS.count("const MARKER_X"), 1)
        for caller in ("function renderPcrGel(", "function renderWorkbenchGel("):
            at = JS.index(caller)
            with self.subTest(caller=caller):
                self.assertIn("drawGel(box, {", JS[at:at + 1200])

    def test_clicking_a_band_shows_that_product(self):
        self.assertIn("pcrShown = bands[i].index[0]", JS)

    def test_the_band_being_read_is_marked_but_not_in_the_hover_colour(self):
        """.lit is the digest window's word for what the pointer is
        on, and it is red. Which band you are reading is a choice,
        not a warning."""
        self.assertIn("'is-on' : ''", JS)
        self.assertIn(".wsg-band.sample.is-on", CSS)

    def test_a_chosen_marker_is_not_overridden_by_the_suggestion(self):
        """Re-suggesting on every keystroke would move the lane out
        from under a reader who had chosen."""
        self.assertIn("pcrLadder || pcrData.ladder.name", JS)

    def test_the_gel_is_cleared_when_there_is_nothing_to_run(self):
        at = JS.index("function pcrIdle(")
        self.assertIn("'pcr-gel'", JS[at:at + 500])
