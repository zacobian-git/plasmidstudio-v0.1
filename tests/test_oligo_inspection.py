"""Reading one oligo, and the conditions a Tm depends on.

The primer window could design a pair and run a pair, and could say
nothing at all about an oligo somebody already has -- which is most
of them, because primers arrive in emails and order confirmations
rather than being designed fresh each time.
"""

import unittest

from app import api
from demo import build_demo
from plasmid import primers, reverse_complement


class TestWhatAnOligoIs(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()
        cls.exact = "TTAGCTGAGCGGTGCAAG"      # 1,000..1,017, forward

    def test_it_reports_the_properties_that_decide_whether_it_works(self):
        d = api.inspect_primer_json(self.record, self.exact)
        self.assertTrue(d["ok"])
        for key in ("length", "tm", "gc", "gc_clamp", "self_dimer",
                    "hairpin", "warnings"):
            self.assertIn(key, d)
        self.assertEqual(d["length"], 18)

    def test_where_it_lands_is_part_of_the_answer(self):
        """Whether it anneals and whether it anneals in three places
        are the same decision, not two questions."""
        d = api.inspect_primer_json(self.record, self.exact)
        self.assertEqual(len(d["sites"]), 1)
        site = d["sites"][0]
        self.assertEqual((site["from"], site["to"]), (1000, 1017))
        self.assertEqual(site["strand"], "forward")
        self.assertTrue(site["perfect"])

    def test_the_positions_are_the_ones_on_screen(self):
        """1-based and inclusive, like everything else the app shows."""
        site = api.inspect_primer_json(self.record, self.exact)["sites"][0]
        self.assertEqual(
            str(self.record.seq)[site["from"] - 1:site["to"]], self.exact)

    def test_it_says_what_the_sites_mean(self):
        d = api.inspect_primer_json(self.record, self.exact)
        self.assertIn("One site", d["verdict"])

    def test_no_site_is_an_answer_not_an_error(self):
        """Expected of a cloning primer, fatal in a sequencing one."""
        d = api.inspect_primer_json(self.record, "GGGGCCCCGGGGCCCCAAAA")
        self.assertTrue(d["ok"])
        self.assertEqual(d["sites"], [])
        self.assertIn("No site", d["verdict"])

    def test_it_quotes_the_conditions_it_used(self):
        d = api.inspect_primer_json(self.record, self.exact)
        self.assertIn("mM", d["conditions"])


class TestWhichTmBelongsOnScreen(unittest.TestCase):
    """A tailed primer has two. The whole-oligo number is not the one
    that sets the first annealing step: the tail has nothing to pair
    with until the second cycle, and the gap is big enough to pick an
    annealing temperature that does not work."""

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()
        cls.exact = "TTAGCTGAGCGGTGCAAG"

    def test_a_tailed_oligo_reports_both(self):
        d = api.inspect_primer_json(self.record, "GGATCC" + self.exact)
        self.assertIsNotNone(d["sites"][0]["annealing_tm"])
        self.assertGreater(d["tm"], d["sites"][0]["annealing_tm"] + 3)

    def test_the_annealing_tm_is_the_untailed_one(self):
        plain = api.inspect_primer_json(self.record, self.exact)
        tailed = api.inspect_primer_json(self.record, "GGATCC" + self.exact)
        self.assertEqual(tailed["sites"][0]["annealing_tm"], plain["tm"])

    def test_an_untailed_oligo_has_only_one(self):
        """A second number that always equals the first is noise."""
        d = api.inspect_primer_json(self.record, self.exact)
        self.assertIsNone(d["sites"][0]["annealing_tm"])

    def test_both_follow_the_chosen_conditions(self):
        hot = api.inspect_primer_json(
            self.record, "GGATCC" + self.exact,
            api._conditions_from({"na_mm": ["500"]}))
        cool = api.inspect_primer_json(self.record, "GGATCC" + self.exact)
        self.assertGreater(hot["sites"][0]["annealing_tm"],
                           cool["sites"][0]["annealing_tm"])


class TestWhatItRefuses(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()

    def test_nothing_pasted(self):
        d = api.inspect_primer_json(self.record, "   ")
        self.assertFalse(d["ok"])
        self.assertIn("Nothing", d["why"])

    def test_not_dna(self):
        d = api.inspect_primer_json(self.record, "HELLO WORLD")
        self.assertFalse(d["ok"])
        self.assertIn("not a base", d["why"])

    def test_too_short_to_mean_anything(self):
        d = api.inspect_primer_json(self.record, "GATC")
        self.assertFalse(d["ok"])
        self.assertIn("too short", d["why"])

    def test_whitespace_is_not_an_obstacle(self):
        """People paste primers out of tables and emails."""
        d = api.inspect_primer_json(self.record, "TTAGCTGAG CGGTGC AAG\n")
        self.assertTrue(d["ok"])
        self.assertEqual(d["length"], 18)


class TestTheConditionsAreTheirs(unittest.TestCase):
    """Tm is a function of the reaction, not a property of the
    sequence. A window that quotes one and will not let you change
    the conditions is quoting a number for somebody else's PCR."""

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()
        cls.exact = "TTAGCTGAGCGGTGCAAG"

    def test_salt_moves_the_tm(self):
        low = api.inspect_primer_json(
            self.record, self.exact, api._conditions_from({"na_mm": ["50"]}))
        high = api.inspect_primer_json(
            self.record, self.exact, api._conditions_from({"na_mm": ["500"]}))
        self.assertGreater(high["tm"], low["tm"] + 3)

    def test_the_design_honours_them_too(self):
        """A Tm quoted on a designed pair under one set of conditions
        and on a pasted oligo under another is two scales."""
        hot = api.design_json(
            self.record, 999, 1600,
            conditions=api._conditions_from({"na_mm": ["500"]}))
        self.assertGreater(hot["pairs"][0]["forward"]["tm"], 65)

    def test_a_half_typed_number_does_not_blank_the_panel(self):
        self.assertEqual(
            api._conditions_from({"na_mm": ["abc"]}).sodium_molar, 0.05)

    def test_nor_does_an_impossible_one(self):
        self.assertEqual(
            api._conditions_from({"na_mm": ["-5"]}).sodium_molar, 0.05)

    def test_the_defaults_are_an_ordinary_taq_pcr(self):
        plain = api._conditions_from({})
        self.assertEqual(plain, primers.DEFAULT_CONDITIONS)


class TestATailIsNotAMismatch(unittest.TestCase):
    """A cloning primer carries a restriction site on its 5' end.
    That tail does not pair, and scoring it as mismatches makes the
    oligo look like a bad match to its own template -- and puts the
    Tm of the part that actually anneals several degrees out.

    The scanner used to take every base its mismatch budget allowed,
    so a run that was mostly mismatch was still swallowed whenever a
    base at the far end happened to match.
    """

    @classmethod
    def setUpClass(cls):
        cls.mol = build_demo.build().seq
        cls.exact = "TTAGCTGAGCGGTGCAAG"

    def test_a_bamhi_tail_is_reported_as_a_tail(self):
        site, = primers.find_binding_sites(self.mol, "GGATCC" + self.exact)
        self.assertEqual(site.tail, 6)
        self.assertEqual(site.mismatches, 0)
        self.assertEqual(site.annealed, 18)

    def test_the_footprint_is_the_part_that_pairs(self):
        site, = primers.find_binding_sites(self.mol, "GGATCC" + self.exact)
        self.assertEqual(site.end - site.start, 18)
        self.assertEqual(str(self.mol)[site.start:site.end], self.exact)

    def test_an_untailed_primer_is_unchanged(self):
        site, = primers.find_binding_sites(self.mol, self.exact)
        self.assertEqual((site.tail, site.mismatches, site.annealed),
                         (0, 0, 18))

    def test_both_strands_are_measured_the_same_way(self):
        """The forward branch carried its own copy of the extension
        loop. Two copies of one piece of arithmetic is how they came
        to disagree."""
        back = reverse_complement(str(self.mol)[2000:2018])
        site, = primers.find_binding_sites(self.mol, "GGATCC" + back)
        self.assertEqual((site.tail, site.mismatches, site.annealed),
                         (6, 0, 18))
        self.assertEqual(site.strand, -1)

    def test_a_genuine_internal_mismatch_is_still_found(self):
        """Tolerating mismatches is the point; the budget still works."""
        probe = "TTAGCTGAGCGGTGCAAG"
        altered = probe[:4] + ("A" if probe[4] != "A" else "C") + probe[5:]
        sites = primers.find_binding_sites(self.mol, altered)
        self.assertTrue(sites)
        self.assertGreaterEqual(sites[0].annealed, 13)


if __name__ == "__main__":
    unittest.main()
