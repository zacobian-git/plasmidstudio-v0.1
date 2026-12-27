"""NEB's buffer chart: the parse, and the advice built on it."""

import unittest

from app import api
from plasmid import neb
from tools import build_neb_chart

# One real row, reduced to the parts that are easy to get wrong.
ROW = """
<table>
<tr><td>Enzyme</td><td></td><td>Sequence</td><td>Supplied</td>
    <td>r1.1</td><td>r2.1</td><td>r3.1</td><td>rCutSmart</td>
    <td>Heat</td><td>Temp</td><td>Dil</td><td>Dam</td><td>Dcm</td>
    <td>CpG</td><td>Sub</td><td>Notes</td></tr>
<tr><td><a href="#">AatII &sect;</a></td>
    <td><img src="/icons/recombinant.svg"></td>
    <td>GACGT/C</td><td>rCutSmart&trade; Buffer</td>
    <td> &lt;10</td><td> 50*</td><td> 50</td><td> 100</td>
    <td><span style="color: red;">80&deg;C</span></td><td>37&deg;C</td>
    <td>B</td>
    <td><img src="/x/re_performance_not_sensitive.svg"></td>
    <td><img src="/x/re_performance_blocked_by_overlapping.svg"></td>
    <td><img src="/x/re_performance_blocked.svg"></td>
    <td>&lambda; DNA</td><td>1, b</td></tr>
<tr><td>NoHeat</td><td></td><td>GG/CC</td><td>rCutSmart Buffer</td>
    <td>100</td><td>100</td><td>100</td><td>100</td>
    <td>No</td><td>65&deg;C</td><td></td>
    <td></td><td></td><td></td><td>pBR322</td><td></td></tr>
</table>
"""


class TestTheParse(unittest.TestCase):

    def setUp(self):
        self.chart = build_neb_chart.read_chart(ROW)

    def test_the_footnote_marker_is_not_part_of_the_name(self):
        """"AatII §" means an HF version exists -- a note about a
        different product. Left glued on, every lookup misses."""
        self.assertIn("AatII", self.chart)
        self.assertTrue(self.chart["AatII"]["hf_available"])

    def test_less_than_ten_does_not_become_ten(self):
        """The column exists to rule buffers out. Rounding "<10" up
        turns an unusable buffer into a merely poor one."""
        entry = self.chart["AatII"]["activity"][0]
        self.assertEqual(entry["percent"], 10)
        self.assertTrue(entry["below"])

    def test_the_asterisk_survives_the_number(self):
        """50* is 50% AND a star-activity warning for that buffer.

        This is the one that matters most. An enzyme can read 75%
        somewhere and still be the wrong choice, and a parser that
        strips the marker to get a clean integer keeps the number
        that makes the buffer look fine and throws away the reason
        not to use it.
        """
        starred = self.chart["AatII"]["activity"][1]
        self.assertEqual(starred["percent"], 50)
        self.assertTrue(starred["star"])
        self.assertFalse(self.chart["AatII"]["activity"][2]["star"])

    def test_methylation_is_read_from_the_images(self):
        """Those cells hold no text. A text-only parser records three
        empty strings and the enzyme looks untested."""
        verdicts = dict(self.chart["AatII"]["methylation"])
        self.assertEqual(verdicts["Dam"], "not sensitive")
        self.assertEqual(verdicts["CpG"], "blocked")

    def test_overlapping_stays_a_different_claim(self):
        """"Blocked by overlapping" is conditional on sequence
        context. Flattening it to "blocked" overstates it."""
        verdicts = dict(self.chart["AatII"]["methylation"])
        self.assertEqual(verdicts["Dcm"],
                         "blocked by overlapping methylation")

    def test_cannot_be_inactivated_is_not_a_missing_value(self):
        self.assertIsNone(self.chart["NoHeat"]["heat_inactivation"])
        self.assertEqual(self.chart["AatII"]["heat_inactivation"], 80)

    def test_notes_are_kept_as_keys(self):
        self.assertEqual(self.chart["AatII"]["notes"], ["1", "b"])

    def test_a_page_that_is_not_the_chart_yields_nothing(self):
        self.assertEqual(build_neb_chart.read_chart("<p>hello</p>"), {})


class TestTheLabels(unittest.TestCase):

    def test_below_ten_reads_as_below_ten(self):
        self.assertEqual(neb.Activity("b", 10, below=True).label, "<10%")
        self.assertEqual(neb.Activity("b", 50).label, "50%")

    def test_a_starred_buffer_is_never_usable(self):
        """Even at 100%. The threshold is about yield; the star is
        about cutting the wrong sites, and no yield fixes that."""
        self.assertFalse(neb.Activity("b", 100, star=True).usable)
        self.assertTrue(neb.Activity("b", 100).usable)
        self.assertFalse(neb.Activity("b", 10, below=True).usable)
        self.assertFalse(neb.Activity("b", 25).usable)


@unittest.skipUnless(neb.available(), "chart not built")
class TestTheRealChart(unittest.TestCase):

    def test_the_classic_pair_avoids_the_trap(self):
        """EcoRI and BamHI both read 100% in NEBuffer r2.1, and both
        carry a star warning there. Picking the highest pair of
        numbers gives r2.1 and is wrong; the answer is r3.1, where
        one of them manages only 50%."""
        d = api.double_digest_json("EcoRI", "BamHI")
        self.assertTrue(d["answerable"])
        self.assertEqual(d["recommended"], "NEBuffer r3.1")
        r21 = next(o for o in d["options"]
                   if o["buffer"] == "NEBuffer r2.1")
        self.assertEqual(r21["first"]["percent"], 100)
        self.assertEqual(r21["second"]["percent"], 100)
        self.assertFalse(r21["both_work"])

    def test_temperature_is_checked_apart_from_the_buffer(self):
        """A shared buffer does not make two enzymes one reaction."""
        hot = next(n for n, e in neb.CHART.items()
                   if e.incubation_c != 37)
        d = api.double_digest_json("BamHI", hot)
        self.assertFalse(d["temperature"]["agree"])
        self.assertIn("digest in sequence", d["temperature"]["note"])

    def test_an_enzyme_neb_does_not_sell_says_so_plainly(self):
        every = set(neb.CHART)
        from plasmid.enzymes import all_enzymes
        other = next(n for n in all_enzymes() if n not in every)
        d = api.double_digest_json("BamHI", other)
        self.assertFalse(d["answerable"])
        self.assertEqual(d["missing"], [other])

    def test_the_numbers_are_labelled_with_whose_they_are(self):
        """208 of these enzymes come from fourteen companies, and
        "r3.1" is a buffer only one of them sells."""
        d = api.double_digest_json("EcoRI", "BamHI")
        self.assertEqual(d["supplier"], "New England Biolabs")
        self.assertIn("approximate", d["approximate"])

    def test_the_dialog_carries_the_chart_without_merging_it(self):
        import demo.build_demo as build_demo
        detail = api.enzyme_detail_json(build_demo.build(), "BamHI")
        self.assertTrue(detail["neb"]["charted"])
        self.assertEqual(detail["neb"]["supplier"],
                         "New England Biolabs")
        # REBASE's own buffer list is still its own.
        self.assertTrue(detail["buffers"]["known"])

    def test_an_uncharted_enzyme_does_not_read_as_unavailable(self):
        """NEB not charting it says nothing about the other
        thirteen suppliers."""
        from plasmid.enzymes import all_enzymes
        other = next(n for n, e in all_enzymes().items()
                     if n not in neb.CHART and e.suppliers)
        import demo.build_demo as build_demo
        detail = api.enzyme_detail_json(build_demo.build(), other)
        self.assertFalse(detail["neb"]["charted"])
        self.assertIn("thirteen suppliers", detail["neb"]["why"])
        self.assertTrue(detail["available"])
