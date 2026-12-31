"""The window for checking a clone against what you meant to build.

The engine could align Sanger reads, quality-trim them, tell a
confident difference from a noisy peak and say how much of the
construct anybody actually looked at. The Help described all of
it. There was no way into any of it from the page.
"""

import pathlib
import re
import sys
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo                                   # noqa: E402
from app import api                                 # noqa: E402

STATIC = ROOT / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")


class TestThereIsAWayIn(unittest.TestCase):

    def test_the_tools_menu_offers_it(self):
        self.assertIn('id="open-cc"', HTML)
        self.assertIn("Clone check", HTML)

    def test_it_opens_a_window_of_its_own(self):
        self.assertIn('id="ws-clone"', HTML)
        self.assertIn("cc: { pane: 'ws-clone'", JS)

    def test_the_help_now_says_where(self):
        """It described the feature while there was no way to reach
        it, which is worse than not mentioning it."""
        self.assertIn("Tools \u2192 Clone check", HTML)


class TestWhatTheWindowAsksFor(unittest.TestCase):

    def test_files_can_be_chosen_or_dropped(self):
        self.assertIn('id="cc-files"', HTML)
        self.assertIn('id="cc-drop"', HTML)
        self.assertIn("dataTransfer", JS)

    def test_a_file_can_be_taken_back_out(self):
        """Choosing the wrong one should not mean starting again."""
        self.assertIn("cc-drop-one", JS)
        self.assertIn("ccFiles.splice", JS)

    def test_the_same_file_can_be_chosen_twice_running(self):
        """A file input keeps its value, so re-picking the same file
        fires no change event and looks like nothing happened."""
        self.assertIn("input.value = ''", JS)

    def test_reads_can_be_pasted_instead(self):
        self.assertIn('id="cc-paste"', HTML)
        self.assertIn("pasted", JS)

    def test_which_construct_is_a_choice(self):
        self.assertIn('id="cc-molecule"', HTML)
        self.assertIn("fill('cc-molecule')", JS)


class TestPastedReads(unittest.TestCase):
    """Not every provider sends .ab1."""

    def test_fasta_is_split_into_reads(self):
        reads, bad = api.parse_pasted_reads(
            ">one\n" + "ACGT" * 20 + "\n>two\n" + "TTGA" * 20)
        self.assertEqual([n for n, _ in reads], ["one", "two"])
        self.assertEqual(bad, [])

    def test_bare_bases_are_one_read(self):
        reads, bad = api.parse_pasted_reads("ACGT" * 20)
        self.assertEqual(len(reads), 1)
        self.assertEqual(bad, [])

    def test_whitespace_and_case_do_not_matter(self):
        reads, _ = api.parse_pasted_reads("acgt " * 20)
        self.assertEqual(reads[0][1], "ACGT" * 20)

    def test_something_that_is_not_dna_is_named_not_swallowed(self):
        reads, bad = api.parse_pasted_reads("hello world, this is an email")
        self.assertEqual(reads, [])
        self.assertIn("not a base", bad[0]["error"])

    def test_a_primer_pasted_into_the_wrong_box(self):
        reads, bad = api.parse_pasted_reads("GGATCCTTAGCTGAGCGGTGCAAG")
        self.assertEqual(reads, [])
        self.assertIn("too short", bad[0]["error"])

    def test_nothing_pasted_is_not_a_failure(self):
        self.assertEqual(api.parse_pasted_reads("   "), ([], []))


class TestTheVerdict(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()
        cls.bases = str(cls.record.seq)

    def report(self, *reads):
        return api.validate_json(self.record, traces=list(reads), failures=[])

    def test_a_matching_read_passes(self):
        out = self.report(("f", self.bases[1000:1700]))
        self.assertTrue(out["passed"])

    def test_a_changed_base_fails_and_is_named(self):
        read = self.bases[2000:2600]
        read = read[:300] + ("A" if read[300] != "A" else "C") + read[301:]
        out = self.report(("r", read))
        self.assertFalse(out["passed"])
        self.assertEqual(out["results"][0]["differences"][0]
                         ["display_position"], 2301)

    def test_coverage_is_reported_beside_the_verdict(self):
        """"No differences" over a quarter of the molecule is not a
        clone that passed; it is a clone that was mostly not
        checked, and with one number on screen the two read the
        same."""
        out = self.report(("f", self.bases[1000:1700]))
        self.assertTrue(out["passed"])
        self.assertLess(out["coverage"], 0.2)

    def test_the_window_says_so_in_words(self):
        self.assertIn("A clone is not verified where nobody looked", JS)
        self.assertIn("the rest was not checked at all", JS)

    def test_passing_on_part_of_it_is_its_own_verdict(self):
        """Not the same banner as a construct read end to end."""
        self.assertIn("cc-pass", JS)
        self.assertIn("cc-part", JS)
        self.assertIn("cc-fail", JS)
        for name in ("cc-pass", "cc-part", "cc-fail"):
            self.assertIn(f".cc-verdict.{name}", CSS)


class TestTheChromatogram(unittest.TestCase):

    def test_a_difference_can_be_looked_at(self):
        self.assertIn("/api/trace.svg?", JS)
        self.assertIn("query.set('mark'", JS)

    def test_it_comes_from_the_trace_that_reported_it(self):
        """Not a second upload that may not be the same file."""
        self.assertIn("data-read=", JS)

    def test_it_asks_for_the_molecule_whose_tab_is_in_front(self):
        """The window drew its own peaks at first, from a second copy
        of the request that left scoped() off. With several plasmids
        open that asks for whichever molecule the session was last
        told about."""
        self.assertIn("scoped(`/api/trace.svg", JS)

    def test_a_wall_of_differences_is_capped(self):
        """A read taken off the wrong reference disagrees in hundreds
        of places, and printing them all pushes the other colonies off
        the screen."""
        self.assertIn("const SHOWN = 12", JS)
        self.assertIn("and ${over} more", JS)

    def test_and_the_noisy_ones_are_counted_not_listed(self):
        self.assertIn("low-quality mismatch", JS)


class TestNoSecondCopy(unittest.TestCase):
    """The panel had its own clone checker, reached from the File
    menu, that knew nothing of coverage, pasted reads or which
    construct you meant to check against -- and the Tools menu
    offered its stub under the same name, so "Clone check" appeared
    twice and one of the two only said to use the File menu."""

    def test_the_tools_menu_says_it_once(self):
        self.assertEqual(
            len(re.findall(r"<button[^>]*>Clone check", HTML)), 1)

    def test_the_old_pane_is_gone(self):
        self.assertNotIn('data-tool="clone"', HTML)
        self.assertNotIn("clone-results", HTML)
        self.assertNotIn("clone-results", JS)

    def test_the_file_menu_opens_the_window(self):
        """Its traces used to render into the panel."""
        self.assertIn("openWorkspace('cc')", JS)
        self.assertNotIn("checkClones", JS)

    def test_one_function_reads_a_file_as_base64(self):
        self.assertEqual(JS.count("function readAsBase64"), 1)
        self.assertNotIn("function ccEncode", JS)

    def test_the_css_for_the_old_one_went_with_it(self):
        for gone in (".clone.pass", ".coverage-note",
                     "button.diff.trace-link", ".trace-holder"):
            with self.subTest(gone=gone):
                self.assertNotIn(gone, CSS)

    def test_a_pasted_read_offers_no_peaks(self):
        self.assertIn("r.has_trace ?", JS)

    def test_nor_does_it_print_an_unknown_quality(self):
        """describe() ends in the base's quality. A pasted read has
        none, and "(Q?)" beside every difference is a question the
        panel has already answered."""
        self.assertIn("replace(' (Q?)', '')", JS)


if __name__ == "__main__":
    unittest.main()
