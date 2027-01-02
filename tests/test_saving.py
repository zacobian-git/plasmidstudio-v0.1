"""Keeping what a tool window worked out.

Every one of these windows used to end at the screen.  A digest said
which bands would run; a PCR said which product a pair makes; both
then offered no way to carry either into the next experiment but
copying two coordinates out by hand and cutting the sequence again
somewhere else, which is where the mistakes are.  And because a window
is drawn over the whole page, menu bar included, the File menu behind
it could not be reached either, so not even the molecule itself could
be saved while one was open.

Three separate things, kept separate here: the molecule a window is
about, the result it worked out, and a result that is itself a
molecule.
"""

from __future__ import annotations

import json
import os
import re
import sys
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
os.environ.setdefault(
    "PLASMIDSTUDIO_DATA_DIR",
    str(Path(tempfile.gettempdir()) / "plasmidstudio-tests"))
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo  # noqa: E402
from app import api  # noqa: E402
from app.server import SESSION, Handler  # noqa: E402
from plasmid import DnaSeq, Feature, Record, digest  # noqa: E402
from plasmid.io_genbank import read_genbank, write_genbank  # noqa: E402
from plasmid.seq import reverse_complement  # noqa: E402

STATIC = ROOT / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
CSS = (STATIC / "style.css").read_text(encoding="utf-8")


def an_amplicon(record, start=1000, end=1600, tails=True):
    """A primer pair that amplifies a named stretch of a molecule."""
    forward = ("GGAATTC" if tails else "") + record.seq.bases[start:start + 22]
    reverse = ("GGGGATCC" if tails else "") + reverse_complement(
        record.seq.bases[end - 22:end])
    return forward, reverse


class TestAFragmentIsKeptAsAMolecule(unittest.TestCase):
    """A band you can read but not keep is a photograph of a gel."""

    def setUp(self):
        self.record = build_demo.build()

    def keep(self, names, index, **kw):
        return api.digest_fragment_record(self.record, names, index, **kw)

    def test_it_comes_back_linear_whatever_the_molecule_was(self):
        """Cutting the circle is what opened it.  A fragment handed
        back as circular would re-close in silico and nowhere else."""
        self.assertTrue(self.record.seq.circular)
        self.assertFalse(self.keep(["EcoRI", "BamHI"], 0).seq.circular)

    def test_the_bases_are_the_fragment_s_own(self):
        pieces = [self.keep(["EcoRI", "BamHI"], i) for i in range(2)]
        cuts = digest(self.record.seq, ["EcoRI", "BamHI"])
        for piece, cut in zip(pieces, cuts):
            self.assertEqual(len(piece.seq), cut.length)
        # And together they are the molecule again, read from the
        # first cut: nothing lost between the pieces, nothing counted
        # twice.
        self.assertEqual("".join(p.seq.bases for p in pieces),
                         self.record.seq.rotated(cuts[0].start).bases)

    def test_a_circle_cut_once_keeps_all_of_itself(self):
        """subseq(n, n) is the empty slice by design, so the one case
        where the fragment runs the whole way round had to be read the
        long way or it came back empty."""
        kept = self.keep(["EcoRI"], 0)
        cut = digest(self.record.seq, ["EcoRI"])[0]
        self.assertEqual(len(kept.seq), len(self.record.seq))
        self.assertEqual(kept.seq.bases,
                         self.record.seq.rotated(cut.start).bases)

    def test_the_features_on_it_come_with_it_unchanged(self):
        kept = self.keep(["EcoRI", "BamHI"], 1)
        by_name = {f.display_label: f for f in self.record.shown_features()}
        self.assertTrue(kept.features)
        for carried in kept.features:
            original = by_name[carried.display_label]
            self.assertEqual(carried.extract(kept.seq),
                             original.extract(self.record.seq),
                             f"{carried.display_label} moved but changed")

    def test_a_feature_a_cut_went_through_is_left_off(self):
        """Half a CDS annotated as a whole one is worse than no
        annotation: it reads as intact and it is not.

        Two sites, so that there are two pieces for a feature to
        straddle.  One site on a circle opens it instead, and then
        nothing is cut through at all."""
        record = Record(
            DnaSeq("GAATTC" + "A" * 40 + "GAATTC" + "T" * 40, True, "spans"),
            [Feature(40, 55, 1, "CDS", "across the cut"),
             Feature(8, 40, 1, "misc_feature", "inside one piece")])
        pieces = [api.digest_fragment_record(record, ["EcoRI"], i)
                  for i in range(len(digest(record.seq, ["EcoRI"])))]
        kept = {f.display_label for p in pieces for f in p.features}
        self.assertIn("inside one piece", kept)
        self.assertNotIn("across the cut", kept)

    def test_the_index_means_the_fragment_the_window_listed(self):
        """The table is sorted the way the gel runs and the engine is
        not, so the row has to say which of the engine's fragments it
        is rather than counting itself."""
        cuts = digest(self.record.seq, ["EcoRI", "BamHI"])
        for i, cut in enumerate(cuts):
            self.assertEqual(len(self.keep(["EcoRI", "BamHI"], i).seq),
                             cut.length)

    def test_the_name_says_which_band_it_was(self):
        kept = self.keep(["EcoRI", "BamHI"], 0)
        self.assertIn("BamHI", kept.name)
        self.assertIn("EcoRI", kept.name)
        self.assertIn("231bp", kept.name)

    def test_a_shared_cut_does_not_put_a_slash_in_a_file_name(self):
        """Two enzymes reading the same site cut the same bond, and
        that cut is named "HpaII/MspI".  A molecule's name becomes the
        name of a file, and a slash is a path separator."""
        record = Record(DnaSeq("CCGG" + "A" * 40 + "CCGG" + "T" * 40,
                               True, "shared"))
        kept = api.digest_fragment_record(record, ["MspI", "HpaII"], 0)
        self.assertNotIn("/", kept.name)
        self.assertIn("+", kept.name)

    def test_an_enzyme_that_does_not_cut_is_refused_not_guessed(self):
        with self.assertRaises(ValueError) as caught:
            self.keep(["AbsI"], 0)
        self.assertIn("does not cut", str(caught.exception))

    def test_a_fragment_that_is_not_there_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.keep(["EcoRI", "BamHI"], 9)
        self.assertIn("no fragment", str(caught.exception))

    def test_methylation_decides_which_fragments_there_are(self):
        """The fragment you can keep has to be one the gel would show.
        A blocked site makes no cut, so it is not a boundary."""
        record = Record(DnaSeq("GGATCC".join(["ACGT" * 20] * 4), True, "dam"))
        free = len(digest(record.seq, ["MboI"], "dam-dcm-"))
        blocked = len(digest(record.seq, ["MboI"], "dam+dcm+"))
        if free == blocked:
            self.skipTest("this fixture is not dam-sensitive after all")
        with self.assertRaises(ValueError):
            api.digest_fragment_record(record, ["MboI"], free - 1,
                                       dna_source="dam+dcm+")

    def test_it_writes_out_and_reads_back_as_the_same_molecule(self):
        kept = self.keep(["EcoRI", "BamHI"], 1)
        again = read_genbank(write_genbank(kept))
        self.assertEqual(again.seq.bases, kept.seq.bases)
        self.assertEqual(again.seq.circular, kept.seq.circular)
        self.assertEqual({f.display_label for f in again.shown_features()},
                         {f.display_label for f in kept.shown_features()})


class TestAnAmpliconIsKeptAsAMolecule(unittest.TestCase):
    """What the reaction gives you, and what the next step clones."""

    def setUp(self):
        self.record = build_demo.build()
        self.forward, self.reverse = an_amplicon(self.record)

    def keep(self, index=0, **kw):
        return api.pcr_product_record(
            self.record, self.forward, self.reverse, index, **kw)

    def test_it_is_the_product_the_window_drew(self):
        listed = api.pcr_json(self.record, self.forward, self.reverse)
        kept = self.keep(0)
        self.assertEqual(kept.seq.bases, listed["products"][0]["seq"])
        self.assertFalse(kept.seq.circular)

    def test_the_tails_are_in_it(self):
        """They end up in the amplicon.  That is what a tail is for,
        and it is the site the next step cuts."""
        kept = self.keep(0)
        self.assertTrue(kept.seq.bases.startswith(self.forward))
        self.assertTrue(
            kept.seq.bases.endswith(reverse_complement(self.reverse)))

    def test_both_primers_are_annotated_where_they_sit_on_it(self):
        """A band on a gel does not say which end was which, and a
        record that will be cut with the site in a tail should."""
        kept = self.keep(0, forward_name="HC-F", reverse_name="HC-R")
        primers = [f for f in kept.features if f.type == "primer_bind"]
        names = {f.display_label for f in primers}
        self.assertEqual(names, {"HC-F", "HC-R"})
        fwd = next(f for f in primers if f.display_label == "HC-F")
        rev = next(f for f in primers if f.display_label == "HC-R")
        self.assertEqual(fwd.start, 0)
        self.assertEqual(fwd.strand, 1)
        self.assertEqual(rev.end, len(kept.seq))
        self.assertEqual(rev.strand, -1)
        # Whole oligo, tail included: the tail is part of the primer.
        self.assertEqual(fwd.extract(kept.seq), self.forward)
        self.assertEqual(rev.extract(kept.seq), self.reverse)

    def test_the_primers_are_named_even_when_nobody_named_them(self):
        primers = [f.display_label for f in self.keep(0).features
                   if f.type == "primer_bind"]
        self.assertEqual(sorted(primers),
                         ["forward primer", "reverse primer"])

    def test_the_template_s_features_come_across_unchanged(self):
        """Offset by the forward tail, which is in the product and
        nowhere on the molecule, so a feature moved by the wrong
        amount holds the wrong bases and still looks right."""
        forward, reverse = an_amplicon(self.record, 3200, 3960)
        kept = api.pcr_product_record(self.record, forward, reverse, 0)
        carried = [f for f in kept.features if f.type != "primer_bind"]
        self.assertTrue(carried, "this stretch has no whole feature in it")
        by_name = {f.display_label: f for f in self.record.shown_features()}
        for f in carried:
            self.assertEqual(f.extract(kept.seq),
                             by_name[f.display_label].extract(self.record.seq),
                             f"{f.display_label} landed in the wrong place")

    def test_the_index_means_the_product_the_window_listed(self):
        listed = api.pcr_json(self.record, self.forward, self.reverse)
        for i, product in enumerate(listed["products"]):
            self.assertEqual(self.keep(i).seq.bases, product["seq"])

    def test_a_pair_that_makes_nothing_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            api.pcr_product_record(self.record, "A" * 22, "T" * 22, 0)
        self.assertIn("no product", str(caught.exception))

    def test_a_product_that_is_not_there_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.keep(7)
        self.assertIn("no product", str(caught.exception))

    def test_it_writes_out_and_reads_back_as_the_same_molecule(self):
        kept = self.keep(0, forward_name="HC-F", reverse_name="HC-R")
        again = read_genbank(write_genbank(kept))
        self.assertEqual(again.seq.bases, kept.seq.bases)
        self.assertIn("HC-F", [f.display_label for f in again.features])


class TestTheReports(unittest.TestCase):
    """Text, for a notebook.  Each is built from the same call the
    window draws itself from, so the file says what was on screen."""

    def setUp(self):
        self.record = build_demo.build()

    def lines(self, text):
        return text.splitlines()

    def test_the_digest_report_quotes_the_window_s_own_numbers(self):
        data = api.workbench_json(self.record, ["EcoRI", "BamHI"])
        report = api.digest_report(self.record, ["EcoRI", "BamHI"])
        for fragment in data["fragments"]:
            self.assertIn(f"{fragment['length']:,}", report)
        self.assertIn(data["ladder"]["name"], report)
        self.assertIn(data["conditions"]["verdict"], report)

    def test_it_names_every_fragment_s_two_ends(self):
        report = api.digest_report(self.record, ["EcoRI", "BamHI"])
        self.assertIn("Left end", report)
        self.assertIn("Right end", report)

    def test_it_says_when_nothing_was_cut_rather_than_printing_a_gel(self):
        report = api.digest_report(self.record, ["AbsI"])
        self.assertIn("does not cut", report)
        self.assertNotIn("Fragments\n---", report)

    def test_the_pcr_report_lists_every_product_not_just_the_first(self):
        """A second band is usually the thing worth writing down, and
        a report that quietly kept the first would read as clean."""
        forward, reverse = an_amplicon(self.record)
        data = api.pcr_json(self.record, forward, reverse)
        report = api.pcr_report(self.record, forward, reverse)
        self.assertIn(f"Products", report)
        for product in data["products"]:
            self.assertIn(f"{product['length']:,} bp", report)

    def test_the_pcr_report_quotes_the_reaction_its_tms_are_for(self):
        """A melting temperature without its salt is a number, not a
        measurement."""
        forward, reverse = an_amplicon(self.record)
        report = api.pcr_report(self.record, forward, reverse)
        self.assertIn("mM Na+", report)
        self.assertIn("mM Mg2+", report)

    def test_the_pcr_report_names_the_primers_as_the_user_did(self):
        forward, reverse = an_amplicon(self.record)
        report = api.pcr_report(self.record, forward, reverse,
                                forward_name="HC-F", reverse_name="HC-R")
        self.assertIn("HC-F", report)
        self.assertIn("HC-R", report)

    def test_the_cloning_report_carries_the_warnings_with_the_protocol(self):
        """They are the part that decides whether it works.  A
        protocol printed without them is the protocol somebody
        follows."""
        report = api.cloning_report(
            self.record, ["EcoRI"], None, self.record, ["EcoRI"], None)
        data = api.restriction_cloning_json(
            self.record, ["EcoRI"], None, self.record, ["EcoRI"], None)
        self.assertTrue(data["warnings"])
        self.assertIn("Dephosphorylate", report)
        self.assertIn("Protocol", report)

    def test_the_cloning_report_says_when_the_design_is_unfinished(self):
        report = api.cloning_report(
            self.record, [], None, self.record, [], None)
        self.assertNotIn("Protocol", report)
        self.assertIn("nothing yet", report)

    def test_every_report_says_which_program_and_when(self):
        """A page in a notebook that cannot be placed is not
        evidence."""
        from plasmid import __version__

        forward, reverse = an_amplicon(self.record)
        for report in (api.digest_report(self.record, ["EcoRI"]),
                       api.pcr_report(self.record, forward, reverse),
                       api.cloning_report(self.record, ["EcoRI"], None,
                                          self.record, ["EcoRI"], None)):
            self.assertIn(f"PlasmidStudio {__version__}", report)

    def test_the_two_that_quote_enzyme_data_say_whose_it_is(self):
        """Buffer percentages printed without a name read as
        measurements made here.  Read with the line breaks taken out,
        because the credit is prose and wraps like the rest of it."""
        for report in (api.digest_report(self.record, ["EcoRI"]),
                       api.cloning_report(self.record, ["EcoRI"], None,
                                          self.record, ["EcoRI"], None)):
            flat = " ".join(report.split())
            self.assertIn("REBASE", flat)
            self.assertIn("New England Biolabs", flat)

    def test_nothing_runs_off_the_page_it_is_pasted_into(self):
        """Except a value with nowhere to break.  A sequence is left
        over-long rather than cut, because a broken sequence is a
        wrong sequence."""
        forward, reverse = an_amplicon(self.record)
        reports = [
            api.digest_report(self.record, []),          # every common enzyme
            api.digest_report(self.record, ["EcoRI", "BamHI"]),
            api.pcr_report(self.record, forward, reverse),
            api.cloning_report(self.record, ["EcoRI"], None,
                               self.record, ["EcoRI"], None),
        ]
        for report in reports:
            for line in self.lines(report):
                if len(line) <= api.REPORT_WIDTH:
                    continue
                longest = max(line.split(), key=len)
                self.assertGreater(
                    len(longest), api.REPORT_WIDTH - len(line) + len(longest),
                    f"this line could have wrapped and did not: {line!r}")

    def test_a_long_last_column_wraps_under_itself(self):
        """Twenty enzyme names on the Enzymes line used to set the
        width of every row and push the report off the page."""
        report = api.digest_report(self.record, [])
        self.assertIn("Enzymes", report)
        self.assertLessEqual(max(len(l) for l in self.lines(report)),
                             api.REPORT_WIDTH)

    def test_the_tables_keep_their_shape(self):
        """The columns are the information.  A table re-flowed as
        prose says nothing."""
        report = api.digest_report(self.record, ["EcoRI", "BamHI"])
        rows = [l for l in self.lines(report)
                if re.match(r"^  \d+ +[\d,]+ ", l)]
        self.assertTrue(rows, "no fragment rows in the report")
        at = {l.index(re.search(r"[A-Za-z]", l)[0]) for l in rows}
        self.assertEqual(len(at), 1, "the enzyme column does not line up")


class TestTheRoutes(unittest.TestCase):
    """Over HTTP, because the windows reach these by URL."""

    @classmethod
    def setUpClass(cls):
        cls.httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.port = cls.httpd.server_address[1]
        cls.thread = threading.Thread(target=cls.httpd.serve_forever,
                                      daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        cls.thread.join(timeout=5)

    def setUp(self):
        self.key = SESSION.set(build_demo.build(), "test")
        SESSION.bind(self.key)

    def get(self, path):
        with urllib.request.urlopen(
                f"http://127.0.0.1:{self.port}{path}", timeout=10) as reply:
            return reply.status, reply.read().decode("utf-8"), reply.headers

    def refused(self, path):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get(path)
        return caught.exception.code, json.loads(
            caught.exception.read().decode("utf-8"))["error"]

    def test_a_fragment_opens_as_a_tab_of_its_own(self):
        """Leaving it behind the window that found it means exporting
        it is a puzzle."""
        status, body, _ = self.get(
            f"/api/digest/save?key={self.key}&enzymes=EcoRI&enzymes=BamHI"
            f"&piece=0")
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertEqual(data["length"], 231)
        self.assertFalse(data["circular"])
        self.assertNotEqual(data["key"], self.key)
        # Asked for rather than read off SESSION: a binding is held per
        # request thread, so from here SESSION.key is this test's own.
        # What matters is that the next request with no molecule named
        # is answered about the fragment.
        _, after, _ = self.get("/api/record")
        self.assertEqual(json.loads(after)["key"], data["key"])

    def test_an_amplicon_opens_as_a_tab_of_its_own(self):
        forward, reverse = an_amplicon(build_demo.build())
        status, body, _ = self.get(
            f"/api/pcr/save?key={self.key}&forward={forward}"
            f"&reverse={reverse}&product=0&fname=HC-F&rname=HC-R")
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertFalse(data["circular"])
        self.assertIn("HC-F", [f["label"] for f in data["features"]])

    def test_each_report_comes_back_as_text(self):
        """Not wrapped in JSON: both the browser and the desktop
        window have to turn it into a file, and a string that has been
        through JSON has to be unwrapped by each of them first."""
        forward, reverse = an_amplicon(build_demo.build())
        for path in (
            f"/api/digest/report?key={self.key}&enzymes=EcoRI",
            f"/api/pcr/report?key={self.key}&forward={forward}"
            f"&reverse={reverse}",
            f"/api/cloning/report?vector={self.key}&venz=EcoRI"
            f"&insert={self.key}&ienz=EcoRI",
        ):
            status, body, headers = self.get(path)
            self.assertEqual(status, 200, path)
            self.assertEqual(headers["Content-Type"],
                             "text/plain; charset=utf-8", path)
            self.assertIn("PlasmidStudio", body)

    def test_a_request_for_a_band_that_is_not_there_is_refused(self):
        code, why = self.refused(
            f"/api/digest/save?key={self.key}&enzymes=EcoRI&piece=9")
        self.assertEqual(code, 400)
        self.assertIn("no fragment", why)

    def test_a_request_for_a_product_that_is_not_there_is_refused(self):
        forward, reverse = an_amplicon(build_demo.build())
        code, why = self.refused(
            f"/api/pcr/save?key={self.key}&forward={forward}"
            f"&reverse={reverse}&product=9")
        self.assertEqual(code, 400)
        self.assertIn("no product", why)

    def test_an_unfinished_window_gets_a_report_rather_than_an_error(self):
        """Nothing picked yet is a state, not a fault.  The windows
        disable the entry, and the route still has to answer."""
        for path in (f"/api/digest/report?key={self.key}&enzymes=AbsI",
                     f"/api/pcr/report?key={self.key}&forward=&reverse=",
                     f"/api/cloning/report?vector={self.key}"
                     f"&insert={self.key}"):
            status, body, _ = self.get(path)
            self.assertEqual(status, 200, path)
            self.assertTrue(body.strip(), path)

    def test_what_a_window_saved_can_then_be_exported(self):
        status, body, _ = self.get(
            f"/api/digest/save?key={self.key}&enzymes=EcoRI&enzymes=BamHI"
            f"&piece=0")
        saved = json.loads(body)
        status, text, _ = self.get(f"/api/export/genbank?mol={saved['key']}")
        self.assertEqual(status, 200)
        again = read_genbank(text)
        self.assertEqual(len(again.seq), saved["length"])


class TestOnePieceAsAFile(unittest.TestCase):
    """Over HTTP, and checking the side effect that is the point:
    none.  Asking for a file must not open a tab."""

    @classmethod
    def setUpClass(cls):
        cls.httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.port = cls.httpd.server_address[1]
        cls.thread = threading.Thread(target=cls.httpd.serve_forever,
                                      daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()
        cls.thread.join(timeout=5)

    def setUp(self):
        self.key = SESSION.set(build_demo.build(), "test")
        SESSION.bind(self.key)

    def get(self, path):
        with urllib.request.urlopen(
                f"http://127.0.0.1:{self.port}{path}", timeout=10) as reply:
            return reply.status, reply.read().decode("utf-8"), reply.headers

    def tabs(self):
        return len(json.loads(self.get("/api/molecules")[1])["molecules"])

    def test_a_fragment_comes_back_as_genbank(self):
        status, body, headers = self.get(
            f"/api/digest/piece.gb?key={self.key}"
            "&enzymes=EcoRI&enzymes=BamHI&piece=0")
        self.assertEqual(status, 200)
        self.assertEqual(headers["Content-Type"], "chemical/seq-na-genbank")
        self.assertTrue(body.startswith("LOCUS"))
        self.assertIn(" linear ", body)

    def test_asking_for_the_file_opens_no_tab(self):
        before = self.tabs()
        self.get(f"/api/digest/piece.gb?key={self.key}"
                 "&enzymes=EcoRI&enzymes=BamHI&piece=1")
        self.assertEqual(self.tabs(), before)

    def test_a_piece_that_is_not_there_is_refused(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get(f"/api/digest/piece.gb?key={self.key}"
                     "&enzymes=EcoRI&piece=9")
        self.assertEqual(caught.exception.code, 400)

    def test_a_product_comes_back_as_genbank(self):
        forward, reverse = an_amplicon(build_demo.build())
        status, body, _ = self.get(
            f"/api/pcr/piece.gb?key={self.key}&product=0"
            f"&forward={forward}&reverse={reverse}")
        self.assertEqual(status, 200)
        self.assertTrue(body.startswith("LOCUS"))
        self.assertIn("primer_bind", body)

    def test_asking_for_a_product_opens_no_tab_either(self):
        forward, reverse = an_amplicon(build_demo.build())
        before = self.tabs()
        self.get(f"/api/pcr/piece.gb?key={self.key}&product=0"
                 f"&forward={forward}&reverse={reverse}")
        self.assertEqual(self.tabs(), before)


class TestTheWindowsOwnSaveMenu(unittest.TestCase):
    """A window is fixed over the whole page, menu bar included."""

    def test_the_bar_carries_one(self):
        self.assertIn('id="ws-menubar"', HTML)
        bar = re.search(r'<nav id="ws-menubar".*?</nav>', HTML, re.S)[0]
        self.assertIn("menu-title", bar)
        for entry in ("ws-export", "ws-export-fasta", "ws-report"):
            self.assertIn(f'id="{entry}"', bar)

    def test_it_opens_leftwards_so_it_stays_on_the_page(self):
        self.assertIn("menu-right", HTML)
        self.assertIn(".ws-menubar .menu-list.menu-right", CSS)

    def test_both_bars_are_wired_by_the_same_function(self):
        """Two copies of the behaviour is how a menu comes to act
        differently depending on which bar it is in."""
        self.assertIn("function wireMenus(bar)", JS)
        self.assertIn("wireMenus($('menubar'))", JS)
        self.assertIn("wireMenus($('ws-menubar'))", JS)

    def test_its_entries_start_disabled(self):
        bar = re.search(r'<nav id="ws-menubar".*?</nav>', HTML, re.S)[0]
        for entry in ("ws-export", "ws-export-fasta", "ws-report"):
            found = re.search(rf'id="{entry}"[^>]*>', bar)
            self.assertIn("disabled", found[0], entry)

    def test_what_it_can_do_is_resynced_as_each_window_redraws(self):
        """An entry that looks live and does nothing teaches people to
        distrust the whole menu."""
        self.assertIn("function syncWorkspaceSave(", JS)
        self.assertGreaterEqual(JS.count("syncWorkspaceSave()"), 5)

    def test_it_means_the_molecule_the_window_is_working_on(self):
        """Not whichever tab happens to be in front: the digest and
        PCR windows have pickers of their own."""
        self.assertIn("function wsMolecule(", JS)
        for picker in ("ws-molecule", "pcr-molecule"):
            self.assertIn(picker, JS[JS.index("function wsMolecule("):
                                     JS.index("function wsMolecule(") + 900])

    def test_a_name_is_looked_up_rather_than_read_back_off_a_label(self):
        """An <option> reads "name - 5,500 bp circular", and taking
        the name back out means guessing where it ends, which fails on
        the first molecule with a dash in its name."""
        self.assertIn("workspaceMolecules", JS)
        self.assertIn("workspaceMolecules.set(String(m.key), m)", JS)

    def test_control_s_in_a_window_saves_what_the_window_is_about(self):
        at = JS.index("// Ctrl+S must not save the page")
        head = JS[max(0, at - 900):at]
        self.assertIn("openWorkspaceName", head)
        self.assertIn("ws-export", head)

    def test_the_desktop_dialog_knows_what_a_report_is(self):
        from app.desktop import SAVE_TYPES

        self.assertIn("txt", SAVE_TYPES)

    def test_a_report_is_not_counted_as_saving_the_molecule(self):
        """It is about a molecule, not a copy of one.  Marking the
        molecule saved would make unsaved edits look written to
        disk."""
        body = JS[JS.index("async function saveFetched("):]
        body = body[:body.index("\n}\n")]
        self.assertNotIn("api/saved", body)
        self.assertNotIn("saveGenbankHere", body)
        # Both the report and the fragment FASTA go out through it.
        self.assertIn("const saveReport =", JS)
        self.assertIn("const saveFasta =", JS)


class TestTheResultsThatAreMolecules(unittest.TestCase):
    """Opened beside the thing they are, not from a menu: which
    fragment or which band is meant is a choice made there."""

    def test_every_fragment_row_can_open_its_fragment(self):
        self.assertIn("'frag-keep'", JS)
        self.assertIn("async function keepFragment(", JS)
        self.assertIn("/api/digest/save", JS)
        self.assertIn(".ws-frags .frag-keep", CSS)

    def test_the_button_is_quiet_until_the_row_is_under_the_pointer(self):
        """Eleven bright buttons down a table is a column of noise,
        and the row itself is the thing being read."""
        self.assertIn(".ws-frags .frag-row:hover .frag-keep", CSS)
        self.assertIn(".ws-frags .frag-keep:focus-visible", CSS)

    def test_the_row_numbers_itself_by_the_digest_not_by_the_table(self):
        """The table is sorted the way the gel runs; the engine is
        not.  Counting rows would open the wrong band."""
        body = JS[JS.index("function renderWorkbenchFragments("):]
        body = body[:body.index("\nfunction ")]
        self.assertIn("d.fragments.indexOf(f)", body)

    def test_opening_a_fragment_does_not_also_move_the_map(self):
        """The row's own click shows the piece apart on the map, and
        the button sits inside the row."""
        at = JS.index("open.className = 'frag-keep'")
        self.assertIn("event.stopPropagation()", JS[at:at + 500])

    def test_the_pcr_window_can_open_its_amplicon(self):
        self.assertIn('id="pcr-open"', HTML)
        self.assertIn('id="pcr-download"', HTML)
        self.assertIn("async function keepAmplicon(", JS)
        self.assertIn("/api/pcr/save", JS)

    def test_it_opens_the_band_that_is_picked(self):
        body = JS[JS.index("async function keepAmplicon("):]
        body = body[:body.index("\nfunction ")]
        self.assertIn("product=${pcrShown}", body)

    def test_the_two_buttons_are_off_until_there_is_a_product(self):
        self.assertIn("function syncPcrKeep(", JS)
        body = JS[JS.index("function syncPcrKeep("):]
        body = body[:body.index("\nfunction ")]
        for id_ in ("pcr-open", "pcr-download"):
            self.assertIn(id_, body)

    def test_the_cloning_window_can_keep_its_protocol_too(self):
        """It could already keep the product.  What it could not keep
        was the design and the warnings printed beside it.  Both are
        in the window's Save menu now, with its own buttons gone."""
        self.assertIn('id="ws-report"', HTML)
        self.assertIn("/api/cloning/report", JS)
        self.assertNotIn('id="rc-report"', HTML)


class TestTheGuideSaysSo(unittest.TestCase):
    """A way in nobody is told about is a way in nobody finds."""

    def test_it_says_where_the_save_menu_is(self):
        topic = re.search(r'<section class="help-topic" id="help-export".*?'
                          r'</section>', HTML, re.S)[0]
        self.assertIn("Save", topic)
        self.assertIn("result", topic)

    def test_it_says_a_result_can_become_a_molecule(self):
        topic = re.search(r'<section class="help-topic" id="help-export".*?'
                          r'</section>', HTML, re.S)[0]
        self.assertIn("Open", topic)
        self.assertIn("fragment", topic)


class TestWhatTheWindowMadeComesOutWhole(unittest.TestCase):
    """Exporting from a tool window used to hand back the molecule the
    window was pointed at.  After a digest that is the uncut circle --
    the one thing the person had just finished not wanting."""

    def setUp(self):
        self.record = build_demo.build()

    def test_every_fragment_is_in_the_file(self):
        text = api.digest_fragments_fasta(
            self.record, ["EcoRI", "BamHI"])
        heads = [line for line in text.splitlines() if line.startswith(">")]
        self.assertEqual(len(heads), 2)
        self.assertTrue(all("fragment of" in h for h in heads))

    def test_the_bases_add_up_to_the_molecule(self):
        from plasmid.io_fasta import read_fasta_records

        records = read_fasta_records(api.digest_fragments_fasta(
            self.record, ["EcoRI", "BamHI"]))
        self.assertEqual(sum(len(r.seq) for r in records),
                         len(self.record.seq))

    def test_one_cut_gives_the_molecule_opened_out(self):
        from plasmid.io_fasta import read_fasta_records

        records = read_fasta_records(api.digest_fragments_fasta(
            self.record, ["EcoRI"]))
        self.assertEqual(len(records), 1)
        self.assertEqual(len(records[0].seq), len(self.record.seq))
        self.assertFalse(records[0].seq.circular)

    def test_an_enzyme_that_does_not_cut_says_so(self):
        with self.assertRaises(ValueError) as caught:
            api.digest_fragments_fasta(self.record, ["AbsI"])
        self.assertIn("does not cut", str(caught.exception))

    def test_every_product_is_in_the_file(self):
        forward, reverse = an_amplicon(self.record)
        text = api.pcr_products_fasta(self.record, forward, reverse)
        heads = [line for line in text.splitlines() if line.startswith(">")]
        self.assertEqual(len(heads), 1)
        self.assertIn("PCR product of", heads[0])

    def test_a_pair_that_makes_nothing_says_so(self):
        with self.assertRaises(ValueError) as caught:
            api.pcr_products_fasta(self.record, "ACGTACGTACGTACGTACGT",
                                   "TTTTTTTTTTTTTTTTTTTT")
        self.assertIn("no product", str(caught.exception))

    def test_the_menu_has_an_entry_for_it(self):
        self.assertIn('id="ws-pieces"', HTML)
        self.assertIn("function wsPieces(", JS)

    def test_the_entry_names_which_pieces_it_means(self):
        body = JS[JS.index("function wsPieces("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("Export the fragments (FASTA)", body)
        self.assertIn("Export the products (FASTA)", body)

    def test_the_molecule_entries_say_they_are_the_whole_molecule(self):
        """Side by side with the pieces, "Export GenBank" gave no
        hint which of the two it was."""
        menu = re.search(r'<nav id="ws-menubar".*?</nav>', HTML, re.S)[0]
        self.assertIn("whole molecule (GenBank)", menu)
        self.assertIn("whole molecule (FASTA)", menu)


class TestAFragmentIsStillAFragmentWhenItComesBack(unittest.TestCase):
    """Written out and opened again is the round trip that matters:
    it is how a piece gets from this window into the next session."""

    def setUp(self):
        self.record = build_demo.build()

    def written(self, **kwargs):
        from plasmid.io_genbank import read_genbank, write_genbank

        frag = api.digest_fragment_record(
            self.record, ["EcoRI", "BamHI"], 0, **kwargs)
        return frag, read_genbank(write_genbank(frag))

    def test_it_comes_back_linear(self):
        frag, back = self.written()
        self.assertFalse(back.seq.circular)
        self.assertEqual(back.seq.bases, frag.seq.bases)

    def test_it_keeps_the_whole_name(self):
        """LOCUS holds sixteen characters, and the name of a piece is
        longer than that by the time it says what cut it.  The name
        written in full to ACCESSION is the one to read back."""
        frag, back = self.written()
        self.assertEqual(back.name, frag.name)
        self.assertIn("EcoRI", back.name)
        self.assertIn("bp", back.name)

    def test_it_still_says_what_made_it(self):
        _, back = self.written()
        self.assertIn("fragment of", back.description)
        self.assertIn("cut with", back.description)

    def test_the_file_of_pieces_opens_again(self):
        """A program that cannot open what it just wrote has not
        finished writing it."""
        from plasmid.io_fasta import read_fasta_records

        text = api.digest_fragments_fasta(
            self.record, ["EcoRI", "BamHI"])
        back = read_fasta_records(text)
        self.assertEqual(len(back), 2)
        self.assertTrue(all(not r.seq.circular for r in back))

    def test_an_ordinary_name_is_left_alone(self):
        """The rule only lengthens a name that was cut short.  A
        record whose ACCESSION is something else keeps its LOCUS."""
        from plasmid.io_genbank import read_genbank

        text = read_genbank.__doc__ and ""
        text = ("LOCUS       pUC19               50 bp    DNA     circular\n"
                "ACCESSION   L09137\n"
                "ORIGIN\n"
                "        1 " + "a" * 50 + "\n//\n")
        self.assertEqual(read_genbank(text).name, "pUC19")


class TestLeavingAWindowWithWhatYouCameFor(unittest.TestCase):
    """A digest makes several pieces and the window cannot guess
    which one is wanted.  It used to answer by handing over the
    uncut molecule."""

    def test_there_is_a_way_to_ask_which_piece(self):
        self.assertIn('id="piece-dialog"', HTML)
        self.assertIn("function pickPiece(", JS)

    def test_the_question_is_asked_before_saving_one(self):
        body = JS[JS.index("async function savePiece("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("pickPiece(", body)
        self.assertIn("do you want to save", body)

    def test_saving_one_piece_opens_no_tab_for_it(self):
        """Asking for a file is not asking for a tab.  Going through
        the route that opens one would leave a tab behind every
        time somebody only wanted the file."""
        body = JS[JS.index("async function savePiece("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("list.route(index)", body)
        self.assertNotIn("openInTab", body)

    def test_one_piece_is_not_worth_a_question(self):
        """A PCR with a single product, or a construct: asking
        which of one is a click that decides nothing."""
        for name in ("async function savePiece(",
                     "async function finishWithResult("):
            body = JS[JS.index(name):]
            body = body[:body.index("\n}\n")]
            self.assertIn("list.items.length === 1 ? 0", body)

    def test_done_opens_the_piece_and_shuts_the_window(self):
        self.assertIn('id="ws-done"', HTML)
        body = JS[JS.index("async function finishWithResult("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("do you want to open", body)
        self.assertIn("openInTab(", body)
        self.assertIn("closeWorkspace()", body)

    def test_every_window_has_a_close_box(self):
        """One bar, so one cross, and all three windows wear it."""
        self.assertIn('id="ws-close"', HTML)
        self.assertIn("$('ws-close')", JS)
        self.assertIn("closeWorkspace", JS[JS.index("$('ws-close')"):][:200])

    def test_save_and_done_are_drawn_to_one_size(self):
        """They stand next to each other and do different things.
        A size difference would read as one of them mattering more,
        which is not the distinction."""
        shared = CSS[CSS.index(".ws-menubar .menu-title,\n.ws-finish {"):]
        shared = shared[:shared.index("}")]
        for measure in ("font-size", "padding", "height", "border-radius"):
            self.assertIn(measure, shared,
                          f"{measure} is not settled for both at once")

    def test_they_are_not_the_same_colour(self):
        """One keeps a copy, the other finishes and leaves."""
        save = CSS[CSS.index(".ws-menubar .menu-title {"):]
        save = save[:save.index("}")]
        # The second ".ws-finish {" is its own rule; the first shares
        # one with the menu title, where the measurements live.
        done = CSS[CSS.index(".ws-finish {",
                             CSS.index(".ws-finish {") + 1):]
        done = done[:done.index("}")]
        self.assertIn("var(--keep)", save)
        self.assertIn("var(--accent)", done)
        self.assertNotIn("var(--accent)", save)
        self.assertNotIn("var(--keep)", done)

    def test_the_colour_save_wears_is_defined_once(self):
        self.assertIn("--keep:", CSS)
        self.assertIn("--keep-soft:", CSS)


class TestAMoleculeThisProgramMadeIsNotOnDisk(unittest.TestCase):
    """A fragment opened from the digest window exists nowhere but
    in its tab.  Closing it used to lose it without a word, because
    nothing had been edited since it was read -- and nothing had
    been read."""

    def setUp(self):
        self.record = build_demo.build()

    def test_a_derived_molecule_starts_unsaved(self):
        key = SESSION.set(self.record, "made here", derived=True)
        try:
            at = next(m for m in SESSION.listing() if m["key"] == key)
            self.assertTrue(at["edited"])
        finally:
            SESSION.close(key)

    def test_one_read_from_a_file_does_not(self):
        key = SESSION.set(self.record, "opened.gb")
        try:
            at = next(m for m in SESSION.listing() if m["key"] == key)
            self.assertFalse(at["edited"])
        finally:
            SESSION.close(key)

    def test_the_routes_that_make_one_say_so(self):
        source = (ROOT / "app" / "server.py").read_text(encoding="utf-8")
        for route in ("/api/digest/save", "/api/pcr/save",
                      "/api/cloningsave"):
            at = source.index(f'"{route}"')
            block = source[at:at + 2600]
            self.assertIn("derived=True", block,
                          f"{route} makes a molecule that is on no disk")
        self.assertIn("derived: bool = False", source)

    def test_closing_a_tab_still_asks_before_losing_it(self):
        body = JS[JS.index("function closeTab("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("settleEdits(", body)
        asks = JS[JS.index("async function settleEdits("):]
        asks = asks[:asks.index("\n}\n")]
        self.assertIn("askToSave(", asks)
        self.assertIn("'cancel'", asks)
        self.assertIn("'discard'", asks)


if __name__ == "__main__":
    unittest.main()
