"""Host methylation, and the map that has to account for it.

The cases below are mostly taken from the published context rules rather
than invented: an enzyme is blocked when a methylated base lands inside its
recognition sequence, and the point of the tests is that the engine works
that out from the sequence instead of carrying a hand-written list of
"XbaI is Dam sensitive", which is true of the enzyme and false of most of
its sites.
"""

from __future__ import annotations

import re
import unittest

from app import api
from plasmid import methylation as meth
from plasmid.digest import digest, find_sites, non_cutters, unique_cutters
from plasmid.enzymes import get
from plasmid import Record
from plasmid.render import CircularMap, LinearMap
from plasmid.seq import DnaSeq


def verdict(bases: str, enzyme: str, src: str = "dam+dcm+", circular=False):
    """The verdict for the first site of ``enzyme`` in ``bases``."""
    mol = DnaSeq(bases, circular=circular)
    sites = find_sites(mol, [enzyme])
    assert sites, f"no {enzyme} site in {bases}"
    return mol, sites[0], meth.verdict_for(mol, sites[0], src)


class TestTheContextRules(unittest.TestCase):
    """Blocking depends on the flanking bases, not on the enzyme alone."""

    def test_xbai_is_blocked_when_a_dam_site_runs_into_its_front(self):
        # GA before TCTAGA makes GATCTAGA, and the GATC straddles the start.
        _, _, v = verdict("TTTTGATCTAGATTTT", "XbaI")
        self.assertEqual(v.status, "blocked")
        self.assertEqual(v.system, "Dam")
        self.assertFalse(v.cuts)

    def test_xbai_is_blocked_when_a_dam_site_runs_off_its_back(self):
        _, _, v = verdict("TTTTTCTAGATCTTTT", "XbaI")
        self.assertEqual(v.status, "blocked")

    def test_xbai_cuts_an_xbai_site_with_no_gatc_near_it(self):
        """The enzyme is Dam sensitive; this site is not Dam methylated.

        An enzyme-level flag would warn here, and warning about a site that
        cuts perfectly well is how a warning gets ignored.
        """
        _, _, v = verdict("TTTTTTCTAGAAATTT", "XbaI")
        self.assertEqual(v.status, "cuts")
        self.assertTrue(v.cuts)
        self.assertEqual(v.system, "")

    def test_clai_is_blocked_by_an_overlapping_gatc(self):
        _, _, v = verdict("TTTATCGATCTTT", "ClaI")
        self.assertEqual(v.status, "blocked")

    def test_clai_cuts_when_nothing_overlaps(self):
        _, _, v = verdict("TTTTATCGATTTTT", "ClaI")
        self.assertEqual(v.status, "cuts")

    def test_a_dcm_site_blocks_stui(self):
        # CCAGG / CCTGG is the Dcm target; StuI's AGGCCT overlaps it here.
        _, _, v = verdict("TTCCAGGCCTGGTT", "StuI")
        self.assertEqual(v.status, "blocked")
        self.assertEqual(v.system, "Dcm")

    def test_the_context_shows_the_overlap_rather_than_asserting_it(self):
        """A reader has to be able to check the claim."""
        _, _, v = verdict("TTTTTCTAGATCTTTT", "XbaI")
        self.assertIn("[GATC]", v.context)
        self.assertRegex(v.context, r"^[a-z]*\[GATC\][a-z]*$")

    def test_the_reason_names_the_system_and_the_enzyme(self):
        _, _, v = verdict("TTTTGATCTAGATTTT", "XbaI")
        self.assertIn("Dam", v.reason)
        self.assertIn("XbaI", v.reason)


class TestBothStrandsAreMethylated(unittest.TestCase):
    """These systems mark both strands, so either one blocks."""

    def test_a_dam_site_marks_two_positions(self):
        mol = DnaSeq("AAAGATCAAA", circular=False)
        marks = meth._marked_bases(mol, meth.DAM)
        # GATC starts at 3: the A at 4 and the T at 5, whose partner is the
        # other strand's adenine.
        self.assertEqual(sorted(marks), [4, 5])

    def test_an_asymmetric_system_mirrors_its_marks_on_the_bottom_strand(self):
        forward = DnaSeq("TT" + "AACGGGGGGGTGC" + "TT", circular=False)
        reverse = DnaSeq("TT" + "GCACCCCCCCGTT" + "TT", circular=False)
        a = sorted(x - 2 for x in meth._marked_bases(forward, meth.ECOKI))
        b = sorted(x - 2 for x in meth._marked_bases(reverse, meth.ECOKI))
        self.assertEqual(a, [1, 10])
        # The same two bases of the duplex, counted from the other end.
        self.assertEqual(b, [2, 11])


class TestEnzymesThatNeedMethylation(unittest.TestCase):
    """DpnI runs the other way, and it is in every mutagenesis protocol."""

    def test_dpni_cuts_methylated_dna(self):
        _, _, v = verdict("TTTTGATCTTTT", "DpnI", "dam+dcm+")
        self.assertEqual(v.status, "cuts")

    def test_dpni_cuts_nothing_in_a_pcr_product(self):
        _, _, v = verdict("TTTTGATCTTTT", "DpnI", "unmethylated")
        self.assertEqual(v.status, "needs-methylation")
        self.assertFalse(v.cuts)
        self.assertIn("not", v.reason)

    def test_dpni_cuts_nothing_from_a_dam_minus_strain(self):
        _, _, v = verdict("TTTTGATCTTTT", "DpnI", "dam-dcm-")
        self.assertEqual(v.status, "needs-methylation")


class TestTheSourceDecides(unittest.TestCase):

    def test_a_dam_minus_strain_restores_a_blocked_site(self):
        bases = "TTTTGATCTAGATTTT"
        self.assertEqual(verdict(bases, "XbaI", "dam+dcm+")[2].status, "blocked")
        self.assertEqual(verdict(bases, "XbaI", "dam-dcm-")[2].status, "cuts")
        self.assertEqual(verdict(bases, "XbaI", "unmethylated")[2].status, "cuts")

    def test_an_unknown_source_falls_back_to_the_cautious_default(self):
        """Being wrong towards "check this" is the safe direction."""
        self.assertEqual(meth.source("nonsense").key, meth.DEFAULT_SOURCE)
        self.assertEqual(meth.source(None).key, meth.DEFAULT_SOURCE)

    def test_the_default_is_the_strain_most_preps_come_from(self):
        self.assertEqual(meth.DEFAULT_SOURCE, "dam+dcm+")
        self.assertIn("Dam", meth.SOURCES_BY_KEY["dam+dcm+"].systems)
        self.assertIn("Dcm", meth.SOURCES_BY_KEY["dam+dcm+"].systems)

    def test_a_dam_minus_strain_still_methylates_with_ecoki(self):
        """JM110 is dam- dcm-, not mK-. Claiming otherwise would be wrong."""
        self.assertEqual(meth.SOURCES_BY_KEY["dam-dcm-"].systems, ("EcoKI",))


class TestUntestedIsNotTheSameAsSafe(unittest.TestCase):

    def test_an_enzyme_with_no_record_for_a_system_is_left_alone(self):
        # EcoRI has been tested against CpG and EcoBI and against nothing
        # else. Silence about Dam is silence, not an all-clear.
        self.assertIsNone(meth.sensitivity(get("EcoRI"), "Dam"))
        self.assertIsNone(meth.sensitivity(get("NotI"), "Dcm"))

    def test_a_recorded_variable_verdict_is_not_silence(self):
        self.assertEqual(meth.sensitivity(get("EcoRI"), "CpG"), "unsure")

    def test_a_recorded_cut_verdict_is_reported_as_cutting(self):
        # Sau3AI was tested against Dam and still cuts; MboI does not.
        self.assertEqual(meth.sensitivity(get("Sau3AI"), "Dam"), "cuts")
        self.assertEqual(meth.sensitivity(get("MboI"), "Dam"), "blocked")

    def test_bamhi_always_overlaps_a_gatc_and_is_never_flagged(self):
        """GGATCC contains GATC, so every BamHI site is Dam methylated.
        BamHI cuts it anyway, and REBASE records that. Warning from the
        overlap alone would put a warning on every BamHI site there is."""
        mol, site, v = verdict("TTTTGGATCCTTTT", "BamHI")
        self.assertEqual(v.status, "cuts")
        # The overlap is real; it is the consequence that is not.
        marks = meth._marked_bases(mol, meth.DAM)
        self.assertTrue(any(site.start <= p < site.start + 6 for p in marks))

    def test_sau3ai_and_mboi_differ_on_the_same_sequence(self):
        """Isoschizomers, same site, opposite answers. If the engine got
        this from the sequence alone it could not tell them apart."""
        bases = "TTTTGATCTTTT"
        self.assertEqual(verdict(bases, "MboI")[2].status, "blocked")
        self.assertEqual(verdict(bases, "Sau3AI")[2].status, "cuts")

    def test_a_variable_verdict_is_reported_as_unsure_not_as_fine(self):
        v = meth.SiteVerdict("unsure")
        self.assertFalse(v.cuts)
        self.assertFalse(v.certain)


class TestWhatTheMapCounts(unittest.TestCase):
    """Uniqueness has to be counted from cuts, not from matches."""

    def two_xbai(self, blocked_second: bool):
        live = "TTTTTTCTAGAAATTT"          # cuts
        dead = "TTTTGATCTAGATTTT"          # Dam blocked
        tail = dead if blocked_second else live
        return DnaSeq(live + "GGGGGGGGGG" + tail, circular=True)

    def test_an_enzyme_whose_second_site_is_blocked_is_a_unique_cutter(self):
        mol = self.two_xbai(blocked_second=True)
        self.assertEqual(len(find_sites(mol, ["XbaI"])), 2)
        plain = {s.name for s in unique_cutters(mol, ["XbaI"])}
        real = {s.name for s in unique_cutters(mol, ["XbaI"], "dam+dcm+")}
        self.assertEqual(plain, set())      # two matches, so not unique
        self.assertEqual(real, {"XbaI"})    # one cut, so it is

    def test_both_sites_live_is_still_not_unique(self):
        mol = self.two_xbai(blocked_second=False)
        self.assertEqual(unique_cutters(mol, ["XbaI"], "dam+dcm+"), [])

    def test_an_enzyme_whose_only_site_is_blocked_does_not_cut(self):
        mol = DnaSeq("TTTTGATCTAGATTTT" + "G" * 40, circular=True)
        self.assertEqual(len(find_sites(mol, ["XbaI"])), 1)
        self.assertEqual(find_sites(mol, ["XbaI"], "dam+dcm+"), [])
        self.assertIn("XbaI", non_cutters(mol, ["XbaI"], "dam+dcm+"))

    def test_a_blocked_site_makes_no_band(self):
        """The gel is what this is finally about."""
        mol = DnaSeq("TTTTGATCTAGATTTT" + "G" * 40 + "TTTTTTCTAGAAATTT"
                     + "C" * 40, circular=True)
        plain = digest(mol, ["XbaI"])
        real = digest(mol, ["XbaI"], "dam+dcm+")
        self.assertEqual(len(plain), 2)
        self.assertEqual(len(real), 1)
        self.assertEqual(real[0].length, len(mol))


class TestTheSummary(unittest.TestCase):

    def setUp(self):
        self.mol = DnaSeq("TTTTGATCTAGATTTT" + "G" * 60, circular=True)
        self.sites = find_sites(self.mol, ["XbaI"])

    def test_it_names_the_enzymes_that_cannot_cut(self):
        s = meth.summary(self.mol, self.sites, "dam+dcm+")
        self.assertEqual(s["dead_enzymes"], ["XbaI"])
        self.assertEqual(s["blocked"], 1)
        self.assertEqual(s["cutting"], 0)
        self.assertTrue(s["notes"])

    def test_it_says_which_assumption_it_made(self):
        """A warning that does not say what it assumed cannot be argued
        with, and this one is an assumption rather than a measurement."""
        s = meth.summary(self.mol, self.sites, "dam+dcm+")
        self.assertIn("dam+", s["source_label"])
        self.assertTrue(s["source_note"])

    def test_a_clean_molecule_produces_no_warning(self):
        mol = DnaSeq("TTTTTTCTAGAAATTT" + "G" * 60, circular=True)
        s = meth.summary(mol, find_sites(mol, ["XbaI"]), "dam+dcm+")
        self.assertEqual(s["affected"], [])
        self.assertEqual(s["notes"], [])

    def test_it_flags_a_uniqueness_that_depends_on_the_strain(self):
        mol = DnaSeq("TTTTTTCTAGAAATTT" + "G" * 30
                     + "TTTTGATCTAGATTTT" + "C" * 30, circular=True)
        s = meth.summary(mol, find_sites(mol, ["XbaI"]), "dam+dcm+")
        self.assertEqual(s["newly_unique"], ["XbaI"])
        self.assertTrue(any("strain" in n for n in s["notes"]))


class TestTheMapShowsIt(unittest.TestCase):

    def blocked_record(self, circular=True):
        return Record(DnaSeq("TTTTGATCTAGATTTT" + "G" * 400,
                             circular=circular, name="p"), features=[])

    def test_a_blocked_site_is_struck_through_not_dropped(self):
        """Removing it would leave a reader who can see the site in the
        sequence wondering why the map disagrees, and say nothing."""
        rec = self.blocked_record()
        svg = api.map_svg(rec, ["XbaI"], dna_source="dam+dcm+")
        self.assertIn("XbaI", svg)
        self.assertIn("line-through", svg)
        self.assertIn('data-methylation="blocked"', svg)

    def test_the_label_says_why_without_a_dialog(self):
        """A map gets printed and pasted into slides."""
        rec = self.blocked_record()
        svg = api.map_svg(rec, ["XbaI"], dna_source="dam+dcm+")
        self.assertRegex(svg, r"XbaI \(\d+\) - methylated")

    def test_the_same_site_is_plain_when_the_dna_is_unmethylated(self):
        rec = self.blocked_record()
        svg = api.map_svg(rec, ["XbaI"], dna_source="dam-dcm-")
        self.assertNotIn("line-through", svg)
        self.assertNotIn("data-methylation", svg)

    def test_a_blocked_leader_is_dashed(self):
        rec = self.blocked_record()
        svg = api.map_svg(rec, ["XbaI"], dna_source="dam+dcm+")
        self.assertIn("blocked-leader", svg)
        self.assertIn('stroke-dasharray', svg)

    def test_the_linear_map_marks_it_too(self):
        rec = self.blocked_record(circular=False)
        svg = api.map_svg(rec, ["XbaI"], dna_source="dam+dcm+")
        self.assertIn('data-methylation="blocked"', svg)
        self.assertIn("line-through", svg)

    def test_the_verdicts_stay_with_their_own_labels(self):
        """The linear map sorts its sites; sorting one of two parallel
        lists is how a map strikes through the wrong name."""
        mol = DnaSeq("TTTTTTCTAGAAATTT" + "G" * 60
                     + "TTTTGATCTAGATTTT" + "C" * 60, circular=False)
        rec = Record(mol, features=[])
        svg = api.map_svg(rec, ["XbaI"], dna_source="dam+dcm+")
        labels = re.findall(r'<text class="site-label"[^>]*?'
                            r'data-site="(\d+)"([^>]*)>', svg)
        marked = {int(at) for at, rest in labels if "data-methylation" in rest}
        blocked_at = {s.label_position(mol)
                      for s, v in zip(find_sites(mol, ["XbaI"]),
                                      meth.survey(mol, find_sites(mol, ["XbaI"]),
                                                  "dam+dcm+"))
                      if not v.cuts}
        self.assertEqual(marked, blocked_at)
        self.assertEqual(len(marked), 1)

    def test_a_digest_map_breaks_the_backbone_only_at_real_cuts(self):
        mol = DnaSeq("TTTTGATCTAGATTTT" + "G" * 200 + "TTTTTTCTAGAAATTT"
                     + "C" * 200, circular=True)
        rec = Record(mol, features=[])
        plain = api.map_svg(rec, ["XbaI"], cut=True, dna_source="dam-dcm-")
        real = api.map_svg(rec, ["XbaI"], cut=True, dna_source="dam+dcm+")
        self.assertNotEqual(plain, real)

    def test_a_frequent_cutter_does_not_flood_the_map_with_dead_sites(self):
        """Thirty struck-through names would cost more than they tell."""
        mol = DnaSeq("GATC" * 40 + "A" * 200, circular=True)
        rec = Record(mol, features=[])
        svg = api.map_svg(rec, ["MboI"], dna_source="dam+dcm+")
        self.assertLessEqual(svg.count('data-methylation'), 1)


class TestTheApi(unittest.TestCase):

    def setUp(self):
        self.rec = Record(DnaSeq("TTTTGATCTAGATTTT" + "G" * 400,
                                 circular=True, name="p"), features=[])

    def test_every_site_carries_its_verdict(self):
        data = api.sites_json(self.rec, ["XbaI"], "dam+dcm+")
        self.assertEqual(len(data["sites"]), 1)
        block = data["sites"][0]["methylation"]
        self.assertEqual(block["status"], "blocked")
        self.assertFalse(block["cuts"])
        self.assertEqual(block["system"], "Dam")
        self.assertTrue(block["reason"])
        self.assertIn("[GATC]", block["context"])

    def test_the_unique_list_leaves_out_what_cannot_cut(self):
        data = api.sites_json(self.rec, ["XbaI"], "dam+dcm+")
        self.assertEqual(data["unique"], [])
        self.assertIn("XbaI", data["non_cutters"])

    def test_the_same_record_is_cuttable_from_a_dam_minus_strain(self):
        data = api.sites_json(self.rec, ["XbaI"], "dam-dcm-")
        self.assertEqual([s["name"] for s in data["unique"]], ["XbaI"])
        self.assertNotIn("XbaI", data["non_cutters"])

    def test_the_digest_reports_what_methylation_changed(self):
        data = api.digest_json(self.rec, ["XbaI"], "dam+dcm+")
        self.assertTrue(data["uncut"])
        self.assertEqual(data["methylation"]["dead_enzymes"], ["XbaI"])

    def test_the_source_catalogue_is_offered_with_its_reasoning(self):
        data = api.methylation_sources_json()
        keys = [s["key"] for s in data["sources"]]
        self.assertIn(data["default"], keys)
        self.assertIn("unmethylated", keys)
        for entry in data["sources"]:
            self.assertTrue(entry["label"])
            self.assertTrue(entry["note"])
        for system in data["systems"]:
            self.assertTrue(system["site"])
            self.assertTrue(system["note"])


class TestItDoesNotChangeTheOldAnswers(unittest.TestCase):
    """Without a source, every call behaves exactly as it did."""

    def setUp(self):
        self.mol = DnaSeq("TTTTGATCTAGATTTT" + "G" * 400, circular=True)

    def test_find_sites_still_reports_every_sequence_match(self):
        self.assertEqual(len(find_sites(self.mol, ["XbaI"])), 1)

    def test_unique_cutters_is_unchanged(self):
        self.assertEqual([s.name for s in unique_cutters(self.mol, ["XbaI"])],
                         ["XbaI"])

    def test_the_map_is_unchanged_when_no_source_is_named(self):
        """The renderer keeps its old output, so the one caller that wants
        the sequence-only view still gets it."""
        rec = Record(self.mol, features=[])
        svg = CircularMap(rec).render(sites=find_sites(self.mol, ["XbaI"]))
        self.assertNotIn("line-through", svg)
        self.assertIn("XbaI", svg)


class TestThePage(unittest.TestCase):
    """The ids the script reaches for have to exist in the HTML."""

    @classmethod
    def setUpClass(cls):
        import pathlib
        here = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
        cls.html = (here / "index.html").read_text(encoding="utf-8")
        cls.js = (here / "app.js").read_text(encoding="utf-8")
        cls.css = (here / "style.css").read_text(encoding="utf-8")

    def test_the_picker_and_the_warning_are_in_the_page(self):
        for ident in ("dna-source", "meth-warning"):
            self.assertIn(f'id="{ident}"', self.html, ident)
            self.assertIn(f"'{ident}'", self.js, ident)

    def test_which_strains_an_option_covers_is_on_the_picker(self):
        """It was three permanent lines under the select: read once,
        and in the way of the enzyme list for the rest of the
        session. The warning still gets its own block, because that
        one is news."""
        self.assertIn("select.title = src ? src.note", self.js)
        self.assertNotIn('id="dna-note"', self.html)

    def test_the_source_travels_on_every_enzyme_query(self):
        """Otherwise the map and the site list disagree about what cuts."""
        self.assertRegex(self.js, r"parts\.push\(`dna=")

    def test_the_styles_the_script_sets_exist(self):
        for cls in (".meth-warning", ".meth-enzyme", ".meth-context",
                    ".dna-source", ".count.blocked"):
            self.assertIn(cls, self.css, cls)


if __name__ == "__main__":
    unittest.main()
