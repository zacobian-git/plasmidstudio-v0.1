"""One enzyme, in full.

Double-clicking a cut site asks "what is this and what will it do to my
DNA". That is four questions -- how it cuts, what ends it leaves, where
it cuts here, and what to set the reaction up with -- and the fourth has
an honest answer of "not recorded", which these tests pin down just as
firmly as the three that do have data behind them.
"""

from __future__ import annotations

import re
import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Before app.server is imported, and before any route runs: opening a
# fixture must not land in the recent list of whoever ran the tests.
os.environ.setdefault(
    "PLASMIDSTUDIO_DATA_DIR",
    str(Path(tempfile.gettempdir()) / "plasmidstudio-tests"))
sys.path.insert(0, str(ROOT))

from app import api  # noqa: E402
from plasmid import enzymes as enzyme_table  # noqa: E402
from plasmid.enzymes import ENZYMES, get  # noqa: E402
from plasmid.render import CircularMap, LinearMap  # noqa: E402
from plasmid.digest import find_sites  # noqa: E402
from plasmid.features import Record  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402

import demo.build_demo as build_demo  # noqa: E402


class TestTheCutDiagram(unittest.TestCase):
    """The picture is the point: "cut_top=1" is a fact about a data
    structure, "G^AATTC / CTTAA^G" is a fact about the molecule."""

    def diagram(self, name):
        return api._cut_diagram(get(name))

    def test_the_textbook_cases(self):
        for name, top, bottom in (
            ("EcoRI", "5'-G^AATTC-3'", "3'-CTTAA^G-5'"),
            ("BamHI", "5'-G^GATCC-3'", "3'-CCTAG^G-5'"),
            ("HindIII", "5'-A^AGCTT-3'", "3'-TTCGA^A-5'"),
            ("NotI", "5'-GC^GGCCGC-3'", "3'-CGCCGG^CG-5'"),
            # A 3' overhang: the bottom strand is cut to the LEFT of the
            # top one, which is what makes the end recessed.
            ("KpnI", "5'-GGTAC^C-3'", "3'-C^CATGG-5'"),
            ("PstI", "5'-CTGCA^G-3'", "3'-G^ACGTC-5'"),
            ("SmaI", "5'-CCC^GGG-3'", "3'-GGG^CCC-5'"),
        ):
            with self.subTest(enzyme=name):
                d = self.diagram(name)
                self.assertEqual(d["top"], top)
                self.assertEqual(d["bottom"], bottom)

    def test_the_bottom_strand_is_the_complement_not_the_reverse(self):
        """Written 3'->5' under the top, the strands line up base for
        base, so the lower line is the plain complement.

        Reverse-complementing draws a palindromic site as its own mirror
        image -- EcoRI comes out "G^AATTC" twice -- which hides the
        stagger the picture exists to show. The bug is invisible on
        every palindrome until you look at where the carets are.
        """
        d = self.diagram("EcoRI")
        self.assertNotEqual(d["top"].replace("^", ""),
                            d["bottom"].replace("^", "").replace("3'", "5'"))
        self.assertIn("CTTAAG", d["bottom"].replace("^", ""))

    def test_the_strands_stay_in_step(self):
        """Same number of columns, or the stagger is drawn wrong."""
        for name in ENZYMES:
            enzyme = get(name)
            if enzyme.cuts_outside_site:
                continue
            with self.subTest(enzyme=name):
                d = self.diagram(name)
                self.assertEqual(len(d["top"]), len(d["bottom"]))

    def test_the_drawn_stagger_matches_the_engine(self):
        """The diagram and digest() must not be able to disagree."""
        for name in ENZYMES:
            enzyme = get(name)
            if enzyme.cuts_outside_site:
                continue
            with self.subTest(enzyme=name):
                d = self.diagram(name)
                top = re.search(r"5'-(.*)-3'", d["top"]).group(1)
                bottom = re.search(r"3'-(.*)-5'", d["bottom"]).group(1)
                gap = abs(top.index("^") - bottom.index("^"))
                self.assertEqual(gap, abs(enzyme.overhang))
                if enzyme.overhang > 0:      # 5' overhang: top cuts first
                    self.assertLess(top.index("^"), bottom.index("^"))
                elif enzyme.overhang < 0:    # 3' overhang: bottom first
                    self.assertGreater(top.index("^"), bottom.index("^"))

    def test_a_type_iis_enzyme_says_how_far_away_it_cuts(self):
        d = self.diagram("BsaI")
        self.assertEqual(d["top"], "5'-GGTCTC(N)1-3'")
        self.assertEqual(d["bottom"], "3'-CCAGAG(N)5-5'")
        self.assertIn("past the recognition site", d["note"])

    def test_only_type_iis_carries_a_note(self):
        self.assertFalse(self.diagram("EcoRI")["note"])


class TestTheOverhangBases(unittest.TestCase):
    def test_they_agree_with_the_engine(self):
        for name in ENZYMES:
            enzyme = get(name)
            with self.subTest(enzyme=name):
                seq = api._overhang_seq(enzyme)
                if enzyme.cuts_outside_site:
                    # No fixed answer: the overhang is whatever sequence
                    # the enzyme happens to land in.
                    self.assertEqual(seq, "")
                else:
                    self.assertEqual(len(seq), abs(enzyme.overhang))

    def test_blunt_is_empty(self):
        self.assertEqual(api._overhang_seq(get("SmaI")), "")

    def test_the_bases_are_the_ones_that_stick_out(self):
        self.assertEqual(api._overhang_seq(get("EcoRI")), "AATT")
        self.assertEqual(api._overhang_seq(get("BamHI")), "GATC")
        self.assertEqual(api._overhang_seq(get("KpnI")), "GTAC")


class TestTheDetailView(unittest.TestCase):
    def setUp(self):
        self.rec = build_demo.build()

    def test_it_reports_where_the_enzyme_cuts_here(self):
        d = api.enzyme_detail_json(self.rec, "BamHI")
        self.assertEqual(d["site_count"], 1)
        self.assertEqual(len(d["sites"]), 1)
        self.assertEqual(d["sites"][0]["recognition"], "GGATCC")

    def test_positions_are_one_based_for_reading(self):
        """Everything on screen counts from 1; only the engine uses 0."""
        d = api.enzyme_detail_json(self.rec, "BamHI")
        self.assertEqual(d["sites"][0]["position"], 2016)

    def test_the_context_really_surrounds_the_site(self):
        d = api.enzyme_detail_json(self.rec, "EcoRI")
        bases = self.rec.seq.bases
        for site in d["sites"]:
            whole = site["left"] + site["recognition"] + site["right"]
            self.assertIn(whole, bases + bases)   # + itself: may wrap

    def test_context_wraps_the_origin_on_a_circle(self):
        """A site near base 1 has flanking sequence from the far end."""
        bases = self.rec.seq.bases
        # Put a site across the origin and check both flanks come back.
        moved = DnaSeq("AATTC" + bases[5:-1] + "G", circular=True, name="w")
        record = Record(moved, features=[])
        d = api.enzyme_detail_json(record, "EcoRI")
        self.assertTrue(d["site_count"] >= 1)
        for site in d["sites"]:
            self.assertEqual(len(site["left"]), 12)
            self.assertEqual(len(site["right"]), 12)

    def test_an_enzyme_that_does_not_cut_says_so_without_an_error(self):
        d = api.enzyme_detail_json(self.rec, "SmaI")
        self.assertEqual(d["site_count"], 0)
        self.assertEqual(d["sites"], [])
        self.assertEqual(d["fragments"], [])

    def test_a_single_cut_in_a_circle_gives_one_linear_piece(self):
        d = api.enzyme_detail_json(self.rec, "BamHI")
        self.assertEqual([f["length"] for f in d["fragments"]], [5500])

    def test_provenance_is_per_enzyme_not_per_table(self):
        """The curated 71 and the generated rest are different claims."""
        curated = api.enzyme_detail_json(self.rec, "EcoRI")
        self.assertTrue(curated["curated"])
        self.assertIn("bionet", curated["source"])

    @unittest.skipUnless(enzyme_table.expanded_available(),
                         "built-in table only")
    def test_a_generated_entry_does_not_claim_to_be_curated(self):
        generated = api.enzyme_detail_json(self.rec, "AarI")
        self.assertFalse(generated["curated"])

    def test_methylation_sensitivity_is_carried_through(self):
        self.assertEqual(api.enzyme_detail_json(self.rec, "XbaI")["blocked_by"],
                         ["Dam"])

    def test_an_unknown_name_is_refused_by_name(self):
        with self.assertRaises(KeyError) as caught:
            api.enzyme_detail_json(self.rec, "NoSuchI")
        self.assertIn("NoSuchI", str(caught.exception))


class TestReactionConditions(unittest.TestCase):
    """What the buffer table gives, and what it still does not."""

    def setUp(self):
        self.rec = build_demo.build()
        if not any(e.buffers for e in enzyme_table.all_enzymes().values()):
            self.skipTest("table built without --with-buffers")

    def test_the_recommended_buffer_is_reported_per_supplier(self):
        """Each company names its own buffers, so the name alone is
        not an instruction -- "r3.1" means nothing without "NEB"."""
        d = api.enzyme_detail_json(self.rec, "BamHI")
        self.assertTrue(d["buffers"]["known"])
        for entry in d["buffers"]["buffers"]:
            self.assertTrue(entry["supplier"])
            self.assertTrue(entry["buffer"])

    def test_what_is_missing_is_named(self):
        """A recommended buffer is not the whole answer.

        Temperature, heat inactivation and activity in the OTHER
        buffers -- the number a double digest turns on -- are not in
        REBASE's table. Showing one buffer and saying nothing else
        would read as though the question were settled.
        """
        d = api.enzyme_detail_json(self.rec, "BamHI")
        self.assertIn("double digest", d["buffers"]["missing"])

    def test_an_enzyme_with_no_recorded_buffer_claims_nothing(self):
        every = enzyme_table.all_enzymes()
        bare = next(n for n, e in every.items() if not e.buffers)
        d = api.enzyme_detail_json(self.rec, bare)
        self.assertFalse(d["buffers"]["known"])
        self.assertIn("supplier", d["buffers"]["why"])


class TestMethylation(unittest.TestCase):
    """The question the sequence cannot answer.

    GGATCC always contains GATC, so overlap alone marks BamHI as
    Dam-sensitive. It is not. This is empirical, per enzyme, and the
    only honest way to have it is to look it up.
    """

    def setUp(self):
        self.rec = build_demo.build()
        if not any(e.methylation
                   for e in enzyme_table.all_enzymes().values()):
            self.skipTest("table built without --with-buffers")

    def verdicts(self, name):
        d = api.enzyme_detail_json(self.rec, name)
        return {t["system"]: t["verdict"] for t in d["methylation"]["tested"]}

    def test_bamhi_cuts_dam_methylated_dna(self):
        """The false positive that overlap would produce, refuted."""
        self.assertEqual(self.verdicts("BamHI")["Dam"], "cut")
        self.assertEqual(
            api.enzyme_detail_json(self.rec, "BamHI")["blocked_by"], [])

    def test_two_enzymes_with_the_same_site_can_differ(self):
        """MboI and Sau3AI both recognise GATC and disagree.

        No property of the recognition sequence distinguishes them,
        which is the whole argument for looking this up rather than
        working it out.
        """
        self.assertEqual(enzyme_table.get("MboI").site,
                         enzyme_table.get("Sau3AI").site)
        self.assertEqual(self.verdicts("MboI")["Dam"], "blocked")
        self.assertEqual(self.verdicts("Sau3AI")["Dam"], "cut")

    def test_an_untested_system_is_absent_not_reported_safe(self):
        """REBASE writes "-" for not tested, and its own header says so.

        Recording that as "not blocked" turns silence into a claim, and
        the two readings lead to opposite decisions at the bench.
        """
        for name, verdicts in ((n, self.verdicts(n))
                               for n in ("BamHI", "MboI", "AatII")):
            with self.subTest(enzyme=name):
                self.assertNotIn("-", verdicts.values())
        d = api.enzyme_detail_json(self.rec, "BamHI")
        self.assertIn("not the same as", d["methylation"]["note"])

    def test_blocked_by_holds_only_the_blocking_verdicts(self):
        """"impaired" and "variable" are real answers and not "blocked"."""
        for name, e in enzyme_table.all_enzymes().items():
            with self.subTest(enzyme=name):
                recorded = dict(e.methylation)
                for system in e.blocked_by:
                    if system in recorded:
                        self.assertIn(recorded[system],
                                      ("blocked", "some blocked"))

    def test_an_enzyme_nobody_tested_says_so(self):
        every = enzyme_table.all_enzymes()
        bare = next(n for n, e in every.items() if not e.methylation)
        d = api.enzyme_detail_json(self.rec, bare)
        self.assertEqual(d["methylation"]["tested"], [])
        self.assertEqual(d["methylation"]["note"], "")


class TestStarActivity(unittest.TestCase):
    """Cleavage at the wrong site, under the wrong conditions."""

    def setUp(self):
        self.rec = build_demo.build()
        if not any(e.star_activity
                   for e in enzyme_table.all_enzymes().values()):
            self.skipTest("table built without --with-star")

    def test_the_classic_case_is_recorded(self):
        """Star activity was first described for EcoRI."""
        d = api.enzyme_detail_json(self.rec, "EcoRI")
        self.assertTrue(d["star_activity"])
        self.assertIn("one base off", d["star_note"])

    def test_absence_is_not_a_clean_bill_of_health(self):
        """The note says so, and this is why it has to.

        REBASE's own preamble: not all enzymes have been tested, and
        "it is probable that under sufficiently extreme buffer
        conditions, most, if not all, restriction enzymes can be
        persuaded to cleave at non-canonical sites". An enzyme missing
        from the list was not cleared -- it was not looked at.
        """
        self.assertIn("never been tested", api.STAR_NOTE)
        self.assertIn("means nothing either way", api.STAR_NOTE)

    def test_nothing_is_said_about_an_enzyme_not_on_the_list(self):
        """Rather than a reassuring "no star activity reported"."""
        every = enzyme_table.all_enzymes()
        quiet = next(n for n, e in every.items() if not e.star_activity)
        d = api.enzyme_detail_json(self.rec, quiet)
        self.assertFalse(d["star_activity"])
        self.assertEqual(d["star_note"], "")


class TestTheMapCarriesTheHandles(unittest.TestCase):
    """A label the page cannot identify is a label nobody can click."""

    def tagged(self, svg):
        return re.findall(r'class="site-label" data-enzyme="([^"]+)" '
                          r'data-site="(\d+)"', svg)

    def test_the_circular_map_tags_every_site(self):
        rec = build_demo.build()
        sites = find_sites(rec.seq, [get(n) for n in
                                     ("EcoRI", "BamHI", "HindIII", "NotI")])
        found = self.tagged(CircularMap(rec).render(sites=sites))
        self.assertEqual(len(found), len(sites))
        self.assertEqual({n for n, _ in found},
                         {"EcoRI", "BamHI", "HindIII", "NotI"})

    def test_the_linear_map_tags_them_too(self):
        rec = build_demo.build()
        linear = Record(DnaSeq(rec.seq.bases, circular=False,
                               name=rec.seq.name), features=rec.features)
        sites = find_sites(linear.seq, [get(n) for n in ("EcoRI", "BamHI")])
        self.assertEqual(len(self.tagged(LinearMap(linear).render(sites=sites))),
                         len(sites))

    def test_the_tagged_position_is_the_one_the_label_shows(self):
        """The label reads "AlwNI (1,204)" for a person. The program must
        not have to parse that back apart to find out where it points."""
        rec = build_demo.build()
        sites = find_sites(rec.seq, [get("BamHI")])
        svg = CircularMap(rec).render(sites=sites)
        name, position = self.tagged(svg)[0]
        self.assertEqual(name, "BamHI")
        self.assertEqual(int(position), sites[0].label_position(rec.seq))
        # The label is written for a person and counts from 1; the
        # attribute is written for the program and counts from 0.
        self.assertIn(f"BamHI ({int(position) + 1})", svg)


class TestTheRoute(unittest.TestCase):
    """Through HTTP, as the double-click reaches it."""

    @classmethod
    def setUpClass(cls):
        import threading
        from http.server import ThreadingHTTPServer

        from app.server import Handler

        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.port = cls.server.server_address[1]
        threading.Thread(target=cls.server.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()

    def setUp(self):
        import json
        import urllib.request

        body = json.dumps({"text": build_demo.build().seq.bases,
                           "circular": True}).encode()
        request = urllib.request.Request(
            f"http://127.0.0.1:{self.port}/api/paste/open", body,
            {"Content-Type": "application/json"})
        urllib.request.urlopen(request).read()

    def get(self, query):
        import json
        import urllib.request

        url = f"http://127.0.0.1:{self.port}/api/enzyme?{query}"
        with urllib.request.urlopen(url) as response:
            return json.loads(response.read())

    def test_it_answers_for_a_named_enzyme(self):
        d = self.get("name=BamHI")
        self.assertEqual(d["name"], "BamHI")
        self.assertEqual(d["diagram"]["bottom"], "3'-CCTAG^G-5'")

    def test_a_position_rides_along(self):
        self.assertEqual(self.get("name=BamHI&at=2015")["selected_position"],
                         2015)

    @unittest.skipUnless(enzyme_table.expanded_available(),
                         "built-in table only")
    def test_the_generated_half_of_the_table_is_reachable_too(self):
        """652 enzymes are in the list; all 652 open."""
        d = self.get("name=AarI")
        self.assertEqual(d["name"], "AarI")
        self.assertTrue(d["type_iis"])

    def test_an_unknown_name_is_a_404_not_a_crash(self):
        import urllib.error

        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get("name=NoSuchI")
        self.assertEqual(caught.exception.code, 404)

    def test_no_name_is_a_400(self):
        import urllib.error

        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get("name=")
        self.assertEqual(caught.exception.code, 400)


if __name__ == "__main__":
    unittest.main()
