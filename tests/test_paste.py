"""Reading what someone pasted, and opening it.

The commonest way to get a sequence into the program was the one way
that did not work: a block of bases with no '>' header was rejected as
not-FASTA, which it is.  These tests cover the parser that accepts it
and the two-step open built on top -- preview, then commit -- because
opening a paste answers three questions, not one, and answering them
silently is how the wrong sequence ends up on screen under the right
name.
"""

from __future__ import annotations

import json
import os
import sys
import tempfile
import unittest
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Before app.server is imported, and before any route runs: opening a
# fixture must not land in the recent list of whoever ran the tests.
os.environ.setdefault(
    "PLASMIDSTUDIO_DATA_DIR",
    str(Path(tempfile.gettempdir()) / "plasmidstudio-tests"))
sys.path.insert(0, str(ROOT))

from app import api  # noqa: E402
from plasmid.io_fasta import (  # noqa: E402
    FastaError,
    looks_like_bare_sequence,
    read_pasted,
)

import demo.build_demo as build_demo  # noqa: E402


class TestBareSequences(unittest.TestCase):
    """No header is the normal case, not the exception."""

    def test_plain_bases_are_a_sequence(self):
        records = read_pasted("ACGTACGTACGTAAGCTT")
        self.assertEqual(len(records), 1)
        self.assertEqual(len(records[0].seq), 18)

    def test_case_and_spacing_do_not_matter(self):
        self.assertEqual(len(read_pasted("acgt acgt\n  acgt")[0].seq), 12)

    def test_a_genbank_origin_block_pastes(self):
        """Line numbers and all -- this is what people actually copy."""
        block = ("        1 gatcctccat atacaacggt atctccacct\n"
                 "       61 ttgagcaaaa acctgccgaa\n")
        self.assertEqual(len(read_pasted(block)[0].seq), 50)

    def test_ambiguity_codes_are_sequence(self):
        self.assertEqual(len(read_pasted("ACGTNNRYKMSWBDHV")[0].seq), 16)

    def test_a_bare_sequence_is_linear_until_told_otherwise(self):
        """Bare bases say nothing about topology, so nothing is assumed."""
        self.assertFalse(read_pasted("ACGTACGTAC")[0].seq.circular)

    def test_protein_is_refused_by_name(self):
        with self.assertRaises(FastaError) as caught:
            read_pasted("MEEPQSDPSVEPPLSQETFSDLWKLL")
        self.assertIn("protein", str(caught.exception))

    def test_a_stray_character_is_named_not_dropped(self):
        """Silently removing one base renumbers every base after it."""
        with self.assertRaises(FastaError) as caught:
            read_pasted("ACGT!ACGT")
        self.assertIn("'!'", str(caught.exception))

    def test_nothing_pasted_says_so(self):
        for text in ("", "   ", "\n\n"):
            with self.subTest(text=repr(text)):
                with self.assertRaises(FastaError):
                    read_pasted(text)

    def test_only_numbers_is_not_a_sequence(self):
        with self.assertRaises(FastaError):
            read_pasted("1 2 3\n4 5 6")

    def test_looks_like_bare_sequence_agrees_with_the_reader(self):
        for text in ("ACGT", "acgt acgt", "  1 acgtn  "):
            self.assertTrue(looks_like_bare_sequence(text), text)
        for text in ("", ">x\nACGT", "MEEPQS", "ACGT!"):
            self.assertFalse(looks_like_bare_sequence(text), text)


class TestFastaStillWorks(unittest.TestCase):
    def test_a_single_record(self):
        records = read_pasted(">one a plasmid\nACGTACGTAC\n")
        self.assertEqual(records[0].seq.name, "one")

    def test_multi_fasta_returns_every_record(self):
        """read_fasta refuses these, correctly. Pasting needs them all."""
        records = read_pasted(">a x\nACGTAC\n>b y\nGGGGCC\n>c z\nTTTTAA\n")
        self.assertEqual([r.seq.name for r in records], ["a", "b", "c"])

    def test_a_header_may_state_the_topology(self):
        records = read_pasted(">p [topology=circular]\nACGTACGTAC\n")
        self.assertTrue(records[0].seq.circular)


class TestThePreview(unittest.TestCase):
    def test_it_lists_what_is_in_the_sequence(self):
        preview = api.paste_preview(build_demo.build().seq.bases)
        record = preview["records"][0]
        self.assertEqual(record["length"], 5500)
        self.assertTrue(record["components"])

    def test_reading_frames_are_components_too(self):
        """A pasted FASTA has no features; the library finds short motifs.

        Without the reading frames the list of "what is in this
        sequence" is a handful of six-base signals, which is not what
        the question means.
        """
        preview = api.paste_preview(build_demo.build().seq.bases)
        record = preview["records"][0]
        self.assertGreater(record["orf_count"], 0)
        kinds = {c["kind"] for c in record["components"]}
        self.assertIn("orf", kinds)

    def test_a_reading_frame_is_not_called_a_gene(self):
        preview = api.paste_preview(build_demo.build().seq.bases)
        for c in preview["records"][0]["components"]:
            if c["kind"] == "orf":
                self.assertIn("reading frame", c["label"])

    def test_the_biggest_component_is_first(self):
        """Position order puts a 6 bp signal above a 2 kb frame."""
        preview = api.paste_preview(build_demo.build().seq.bases)
        lengths = [c["length"] for c in preview["records"][0]["components"]]
        self.assertEqual(lengths, sorted(lengths, reverse=True))

    def test_every_component_carries_a_readable_detail(self):
        preview = api.paste_preview(build_demo.build().seq.bases)
        for c in preview["records"][0]["components"]:
            self.assertTrue(c["detail"])
            self.assertIn("bp", c["detail"])

    def test_topology_known_is_only_true_when_the_paste_said_so(self):
        bare = api.paste_preview("ACGTACGTACGTACGTACGT")
        self.assertFalse(bare["records"][0]["topology_known"])
        stated = api.paste_preview(">p [topology=circular]\nACGTACGTACGTACGT")
        self.assertTrue(stated["records"][0]["topology_known"])

    def test_several_records_are_all_previewed(self):
        preview = api.paste_preview(">a x\nACGTACGTAC\n>b y\nGGGGCCCCTT\n")
        self.assertEqual(preview["count"], 2)
        self.assertEqual([r["index"] for r in preview["records"]], [0, 1])

    def test_the_preview_opens_nothing(self):
        """Looking is not committing; the session must be untouched."""
        from app.server import SESSION

        SESSION.clear()
        api.paste_preview("ACGTACGTACGTACGT")
        with self.assertRaises(LookupError):
            SESSION.require()


class TestOpening(unittest.TestCase):
    BASES = "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGG" * 4

    def test_the_chosen_topology_is_applied(self):
        self.assertTrue(api.open_pasted(self.BASES, 0, circular=True).seq.circular)
        self.assertFalse(api.open_pasted(self.BASES, 0, circular=False).seq.circular)

    def test_the_length_survives_the_topology_change(self):
        for circular in (True, False):
            record = api.open_pasted(self.BASES, 0, circular=circular)
            self.assertEqual(len(record.seq), len(self.BASES))

    def test_the_chosen_record_is_the_one_opened(self):
        text = ">a x\nACGTACGTAC\n>b y\nGGGGCCCCTTTT\n"
        self.assertEqual(api.open_pasted(text, 0).seq.name, "a")
        self.assertEqual(api.open_pasted(text, 1).seq.name, "b")

    def test_an_index_out_of_range_says_how_many_there_are(self):
        with self.assertRaises(FastaError) as caught:
            api.open_pasted(">a x\nACGTAC\n", 4)
        self.assertIn("holds 1", str(caught.exception))


class TestTheRoutes(unittest.TestCase):
    """Through the HTTP layer, as the browser reaches them."""

    @classmethod
    def setUpClass(cls):
        import threading
        from http.server import ThreadingHTTPServer

        from app.server import Handler

        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.port = cls.server.server_address[1]
        cls.thread = threading.Thread(target=cls.server.serve_forever,
                                      daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()

    def url(self, path: str) -> str:
        return f"http://127.0.0.1:{self.port}{path}"

    def post(self, path: str, payload: dict):
        request = urllib.request.Request(
            self.url(path), json.dumps(payload).encode(),
            {"Content-Type": "application/json"})
        with urllib.request.urlopen(request) as response:
            return json.loads(response.read())

    def get(self, path: str):
        with urllib.request.urlopen(self.url(path)) as response:
            return json.loads(response.read())

    def test_preview_then_open(self):
        bases = "ATGAAACGCATTAGCACCACCATTACCACCACCATCACCATTACCACAGG" * 4
        preview = self.post("/api/paste/preview", {"text": bases})
        self.assertEqual(preview["count"], 1)
        record = self.post("/api/paste/open",
                           {"text": bases, "index": 0, "circular": True})
        self.assertTrue(record["circular"])
        self.assertEqual(record["length"], len(bases))
        # It really is open, not merely returned.
        self.assertEqual(self.get("/api/record")["length"], len(bases))

    def test_a_bad_paste_is_a_400_with_the_reason(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/paste/preview", {"text": "MEEPQSDPSVEPPLSQ"})
        self.assertEqual(caught.exception.code, 400)
        self.assertIn("protein", json.loads(caught.exception.read())["error"])

    def test_the_assembly_routes_answer(self):
        self.post("/api/paste/open",
                  {"text": build_demo.build().seq.bases, "circular": True})
        gg = self.get("/api/goldengate?enzyme=BsaI")
        self.assertIn("products", gg)
        # Nothing came back, and it says why rather than showing a blank.
        if not gg["products"]:
            self.assertTrue(gg["note"])
        gib = self.get("/api/gibson?enzymes=EcoRI&enzymes=BamHI")
        self.assertIn("products", gib)

    def test_an_unknown_golden_gate_enzyme_is_reported_not_raised(self):
        self.post("/api/paste/open", {"text": "ACGTACGTACGTACGT" * 8,
                                      "circular": True})
        answer = self.get("/api/goldengate?enzyme=NoSuchI")
        self.assertEqual(answer["products"], [])
        self.assertTrue(answer["error"])


if __name__ == "__main__":
    unittest.main()
