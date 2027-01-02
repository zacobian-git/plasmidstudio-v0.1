"""Tests for the JSON API and the local server's routing.

The API layer is pure -- it takes a Record and returns dictionaries -- so
most of this runs without a socket.  The handful of tests that do need HTTP
start the real server on an ephemeral port and stop it again.
"""

from __future__ import annotations

import base64
import json
import os
import sys
import tempfile
import threading
import unittest
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Before app.server is imported, and before any route runs: opening a
# fixture must not land in the recent list of whoever ran the tests.
os.environ.setdefault(
    "PLASMIDSTUDIO_DATA_DIR",
    str(Path(tempfile.gettempdir()) / "plasmidstudio-tests"))
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo  # noqa: E402
from app import api  # noqa: E402
from app.server import SESSION, Handler  # noqa: E402
from plasmid import enzymes  # noqa: E402
from plasmid.io_genbank import read_genbank, write_genbank  # noqa: E402


class TestApi(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.record = build_demo.build()

    def test_record_json_reports_topology_and_features(self):
        data = api.record_json(self.record)
        self.assertTrue(data["circular"])
        self.assertEqual(data["length"], len(self.record.seq))
        self.assertEqual(len(data["features"]), len(self.record.features))
        self.assertTrue(0.0 <= data["gc_fraction"] <= 1.0)

    def test_feature_indices_match_the_record_order(self):
        """The map's data-feature attribute indexes into this list."""
        data = api.record_json(self.record)
        for i, feature in enumerate(data["features"]):
            self.assertEqual(feature["index"], i)

    def test_map_svg_tags_every_feature_with_its_index(self):
        svg = api.map_svg(self.record)
        for i in range(len(self.record.features)):
            self.assertIn(f'data-feature="{i}"', svg)

    def test_digest_matches_the_engine(self):
        from plasmid.digest import digest as engine_digest

        names = ["EcoRI", "BamHI", "HindIII"]
        data = api.digest_json(self.record, names)
        expected = [f.length for f in engine_digest(self.record.seq, names)]
        self.assertEqual([f["length"] for f in data["fragments"]], expected)
        # Gel lanes run largest first.
        self.assertEqual(data["bands"], sorted(expected, reverse=True))

    def test_digest_reports_uncut_rather_than_zero_bands(self):
        data = api.digest_json(self.record, ["AscI", "PacI"])
        if not data["fragments"]:
            self.assertTrue(data["uncut"])

    def test_unknown_enzyme_name_is_ignored_not_fatal(self):
        data = api.digest_json(self.record, ["EcoRI", "NotAnEnzyme"])
        self.assertEqual(data["enzymes"], ["EcoRI"])

    def test_catalogue_exposes_verification_state(self):
        """The UI must be able to report provenance; hiding it ships bad maps."""
        data = api.enzyme_catalogue()
        self.assertEqual(data["total"], len(data["enzymes"]))
        self.assertTrue(all("verified" in e for e in data["enzymes"]))
        # A verified flag is only meaningful with the reference named.
        self.assertIn("REBASE", data["validated_against"])
        self.assertEqual(
            data["unverified_count"],
            sum(not e["verified"] for e in data["enzymes"]),
        )

    def test_catalogue_says_which_sets_each_enzyme_is_in(self):
        """The "Show" dropdown narrows the list in the browser, from one
        catalogue fetched once. Anything it filters on has to travel
        with the enzyme, or every change of set is a round trip."""
        data = api.enzyme_catalogue()
        for enzyme in data["enzymes"]:
            with self.subTest(name=enzyme["name"]):
                for field in ("suppliers", "nonredundant", "golden_gate",
                              "nicking", "type_iis"):
                    self.assertIn(field, enzyme)
                self.assertIsInstance(enzyme["suppliers"], list)

    def test_the_catalogue_agrees_with_the_engine_about_the_sets(self):
        data = api.enzyme_catalogue()
        said = {e["name"]: e for e in data["enzymes"]}
        for enzyme in enzymes.golden_gate_set():
            with self.subTest(name=enzyme.name):
                self.assertTrue(said[enzyme.name]["golden_gate"])
                # Golden Gate is a subset of Type IIS, and the browser
                # relies on that rather than re-deriving it.
                self.assertTrue(said[enzyme.name]["type_iis"])
        kept = {e.name for e in enzymes.nonredundant()}
        for name, enzyme in said.items():
            with self.subTest(name=name):
                self.assertEqual(enzyme["nonredundant"], name in kept)

    def test_sequence_window_is_clamped_to_the_molecule(self):
        data = api.sequence_json(self.record, -50, 10 ** 9)
        self.assertEqual(data["start"], 0)
        self.assertEqual(data["end"], len(self.record.seq))
        self.assertEqual(len(data["frames"]), 3)

    def test_linear_view_clips_origin_spanning_features(self):
        """A wrapping feature cannot be one span on a linear molecule."""
        view = api.linear_view(self.record)
        self.assertFalse(view.seq.circular)
        self.assertEqual(view.seq.bases, self.record.seq.bases)
        for feature in view.features:
            self.assertLessEqual(feature.start, feature.end)
        wrapping = [f for f in self.record.features if f.start > f.end]
        for original in wrapping:
            clipped = [f for f in view.features if f.start == original.start]
            self.assertTrue(clipped, "a wrapping feature went missing")
            self.assertEqual(clipped[0].end, len(view.seq))

    def test_linear_map_renders_for_a_circular_record(self):
        svg = api.map_svg(self.record, linear=True)
        self.assertIn("<svg", svg)


class TestFeatureSequence(unittest.TestCase):
    """The per-feature sequence behind a double-click on the map.

    These are the cases where a naive slice of the record returns something
    that still looks like DNA but is the wrong DNA, which is the worst kind
    of bug a sequence viewer can have.
    """

    def _record(self, *features):
        from plasmid.features import Feature, Record
        from plasmid.seq import DnaSeq
        seq = DnaSeq("ATGGGCAAATTTCCCGGGTAA" * 20, circular=True, name="p")
        return Record(seq, list(features))

    def test_plus_strand_feature_is_the_span_itself(self):
        from plasmid.features import Feature
        rec = self._record(Feature(10, 40, strand=1, label="f"))
        data = api.feature_sequence_json(rec, 0)
        self.assertEqual(data["bases"], rec.seq.subseq(10, 40))
        self.assertEqual(data["length"], 30)
        self.assertEqual(data["label"], "f")

    def test_minus_strand_feature_is_reverse_complemented(self):
        from plasmid.features import Feature
        from plasmid.seq import reverse_complement
        rec = self._record(Feature(10, 40, strand=-1, label="rev"))
        data = api.feature_sequence_json(rec, 0)
        top = rec.seq.subseq(10, 40)
        self.assertEqual(data["top_strand"], top)
        self.assertEqual(data["bases"], reverse_complement(top))
        self.assertNotEqual(data["bases"], top)

    def test_origin_spanning_feature_is_joined_not_truncated(self):
        from plasmid.features import Feature
        rec = self._record(Feature(410, 30, strand=1, label="wraps"))
        data = api.feature_sequence_json(rec, 0)
        self.assertTrue(data["wraps_origin"])
        n = len(rec.seq)
        self.assertEqual(data["length"], (30 - 410) % n)
        self.assertEqual(data["bases"],
                         rec.seq.bases[410:] + rec.seq.bases[:30])

    def test_cds_carries_its_translation_and_reading_frame_state(self):
        from plasmid.features import Feature
        rec = self._record(Feature(0, 21, strand=1, type="CDS", label="cds"))
        data = api.feature_sequence_json(rec, 0)
        self.assertTrue(data["codon_complete"])
        self.assertEqual(data["translation"], "MGKFPG*")

        rec = self._record(Feature(0, 20, strand=1, type="CDS", label="short"))
        self.assertFalse(api.feature_sequence_json(rec, 0)["codon_complete"])

    def test_gc_is_measured_on_the_feature_not_the_plasmid(self):
        from plasmid.features import Feature
        from plasmid.seq import DnaSeq
        rec = self._record(Feature(0, 21, strand=1, label="f"))
        data = api.feature_sequence_json(rec, 0)
        self.assertAlmostEqual(data["gc_fraction"],
                               round(DnaSeq(data["bases"]).gc_fraction, 4))

    def test_an_index_outside_the_record_is_a_lookup_error(self):
        from plasmid.features import Feature
        rec = self._record(Feature(0, 10, label="only"))
        for bad in (-1, 1, 99):
            with self.assertRaises(IndexError):
                api.feature_sequence_json(rec, bad)


class TestAbout(unittest.TestCase):
    def test_about_reports_provenance_without_touching_the_network(self):
        import app.rebase_check as rc
        called = []
        real = rc._fetch
        rc._fetch = lambda *a, **k: called.append(1)
        try:
            data = api.about_json()
        finally:
            rc._fetch = real
        self.assertEqual(called, [], "About went to the network")
        self.assertEqual(data["name"], "PlasmidStudio")
        # Counted, not written down: the curated set grows whenever a
        # name a bench types turns out to be missing, and a literal
        # here would fail for that rather than for anything About did.
        from plasmid import enzymes as _ez
        self.assertEqual(data["enzymes"]["total"], len(_ez.ENZYMES))
        self.assertIn("REBASE", data["enzymes"]["validated_against"])
        self.assertIn("REBASE", data["citation"])
        self.assertIsNone(data["open"])

    def test_about_describes_the_open_record_when_there_is_one(self):
        record = build_demo.build()
        data = api.about_json(record, "demo")
        self.assertEqual(data["open"]["name"], record.name)
        self.assertEqual(data["open"]["length"], len(record.seq))
        self.assertTrue(data["open"]["circular"])


class TestServerRoutes(unittest.TestCase):
    """End-to-end over real HTTP on the loopback interface."""

    @classmethod
    def setUpClass(cls) -> None:
        cls.httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        cls.port = cls.httpd.server_address[1]
        cls.thread = threading.Thread(target=cls.httpd.serve_forever, daemon=True)
        cls.thread.start()
        SESSION.set(build_demo.build(), "test")

    @classmethod
    def tearDownClass(cls) -> None:
        cls.httpd.shutdown()
        cls.httpd.server_close()
        cls.thread.join(timeout=5)

    def url(self, path: str) -> str:
        return f"http://127.0.0.1:{self.port}{path}"

    def get(self, path: str):
        with urllib.request.urlopen(self.url(path), timeout=10) as response:
            return response.status, response.read()

    def post(self, path: str, payload):
        request = urllib.request.Request(
            self.url(path),
            data=json.dumps(payload).encode(),
            headers={"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=10) as response:
            return response.status, response.read()

    def test_index_and_static_assets_are_served(self):
        for path in ("/", "/static/app.js", "/static/style.css"):
            status, body = self.get(path)
            self.assertEqual(status, 200, path)
            self.assertTrue(body, f"{path} served empty")

    def test_api_record_and_map(self):
        status, body = self.get("/api/record")
        self.assertEqual(status, 200)
        self.assertEqual(json.loads(body)["length"], 5500)

        status, svg = self.get("/api/map")
        self.assertEqual(status, 200)
        self.assertIn(b"<svg", svg)

    def test_static_traversal_is_refused(self):
        """A crafted path must not reach files outside the static folder."""
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get("/static/../server.py")
        self.assertIn(caught.exception.code, (403, 404))

    def test_feature_route_returns_that_feature_s_sequence(self):
        status, body = self.get("/api/feature?index=0")
        self.assertEqual(status, 200)
        data = json.loads(body)
        record = SESSION.require()
        self.assertEqual(data["label"], record.features[0].display_label)
        self.assertEqual(data["bases"], record.features[0].extract(record.seq))

    def test_feature_route_rejects_an_index_that_is_not_there(self):
        for query in ("?index=9999", "?index=-1", ""):
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.get("/api/feature" + query)
            self.assertEqual(caught.exception.code, 404, query)

    def test_the_record_survives_a_browser_reload(self):
        """A reload is a fresh page against the same server.

        The record lives in the session, so re-fetching /api/record is all
        a reloaded page has to do -- and it must come back identical, not
        merely non-empty.
        """
        before = json.loads(self.get("/api/record")[1])
        for _ in range(3):                       # as many reloads as you like
            after = json.loads(self.get("/api/record")[1])
            self.assertEqual(after, before)
        self.assertEqual(before["length"], 5500)
        self.assertTrue(before["features"])

    def test_close_clears_the_session_and_record_then_404s(self):
        try:
            status, body = self.post("/api/close", {})
            self.assertEqual(status, 200)
            self.assertTrue(json.loads(body)["closed"])
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.get("/api/record")
            self.assertEqual(caught.exception.code, 404)
            # About still answers; it simply reports nothing open.
            self.assertIsNone(json.loads(self.get("/api/about")[1])["open"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_about_route_answers(self):
        status, body = self.get("/api/about")
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertEqual(data["name"], "PlasmidStudio")
        self.assertEqual(data["open"]["length"], 5500)

    def test_unknown_route_is_a_404(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get("/api/does-not-exist")
        self.assertEqual(caught.exception.code, 404)

    def test_open_rejects_a_file_that_is_not_genbank(self):
        payload = json.dumps({"text": "this is not a GenBank file"}).encode()
        request = urllib.request.Request(
            self.url("/api/open"), data=payload,
            headers={"Content-Type": "application/json"},
        )
        with self.assertRaises(urllib.error.HTTPError) as caught:
            urllib.request.urlopen(request, timeout=10)
        self.assertEqual(caught.exception.code, 400)
        self.assertIn("error", json.loads(caught.exception.read()))

    def test_open_reads_a_dna_file_from_its_bytes(self):
        """The format comes from the content; .dna never arrives as text."""
        from tests.test_dna import SIMPLE, build

        blob = build(bases="ACGT" * 150, circular=True, features=SIMPLE)
        try:
            status, body = self.post("/api/open", {
                "data": base64.b64encode(blob).decode("ascii"),
                "name": "pTEST.dna",
            })
            self.assertEqual(status, 200)
            data = json.loads(body)
            self.assertEqual(data["name"], "pTEST")
            self.assertEqual(data["length"], 600)
            self.assertTrue(data["circular"])
            self.assertEqual(len(data["features"]), 1)
            self.assertEqual(data["metadata"]["topology_source"], "the file")
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_open_takes_every_sequence_in_a_multi_fasta(self):
        """A digest writes its fragments as one FASTA holding several
        records.  Refusing it would mean this program could not open
        what this program had just written."""
        text = (">piece-one 1\nACGTACGTAC\n"
                ">piece-two 2\nTTTTGGGGCC\n"
                ">piece-three 3\nAAAACCCCGG\n")
        try:
            before = len(json.loads(self.get("/api/molecules")[1])["molecules"])
            status, body = self.post("/api/open", {
                "text": text, "name": "pieces.fasta"})
            self.assertEqual(status, 200)
            self.assertEqual(json.loads(body)["name"], "piece-one")
            after = json.loads(self.get("/api/molecules")[1])["molecules"]
            self.assertEqual(len(after) - before, 3)
            self.assertEqual([m["name"] for m in after[-3:]],
                             ["piece-one", "piece-two", "piece-three"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_open_still_puts_the_first_of_them_in_front(self):
        """Several tabs, one of them looked at: opening a file and
        being shown none of it would read as nothing having happened."""
        try:
            status, body = self.post("/api/open", {
                "text": ">first\nACGTACGTAC\n>second\nTTTTGGGGCC\n",
                "name": "two.fasta"})
            self.assertEqual(status, 200)
            key = json.loads(body)["key"]
            shown = json.loads(self.get(f"/api/record?key={key}")[1])
            self.assertEqual(shown["name"], "first")
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_open_reports_what_a_dna_file_lost(self):
        """Nothing is dropped quietly -- including over HTTP."""
        from tests.test_dna import build

        body = ('<Feature name="all" type="misc_feature">'
                '<Segment range="3-2"/></Feature>')
        blob = build(bases="A" * 10, circular=True, features=body)
        try:
            status, raw = self.post("/api/open", {
                "data": base64.b64encode(blob).decode("ascii"),
                "name": "whole.dna",
            })
            self.assertEqual(status, 200)
            self.assertIn("every base",
                          json.loads(raw)["metadata"]["import_notes"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_open_refuses_a_corrupt_dna_file_with_a_plain_message(self):
        from tests.test_dna import build

        blob = build()[:-5]
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/open", {
                "data": base64.b64encode(blob).decode("ascii"),
                "name": "bad.dna",
            })
        self.assertEqual(caught.exception.code, 400)
        self.assertIn("truncated", json.loads(caught.exception.read())["error"])

    def test_open_refuses_an_upload_that_is_not_base64(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/open", {"data": "not base64!!", "name": "x.dna"})
        self.assertEqual(caught.exception.code, 400)

    def test_the_text_field_still_works(self):
        """A plain curl should not have to base64-encode a GenBank file."""
        try:
            status, _ = self.post("/api/open", {
                "text": ">plain\n" + "ACGT" * 20 + "\n", "name": "plain.fa",
            })
            self.assertEqual(status, 200)
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_export_then_reopen_preserves_the_record(self):
        """The round trip users will actually perform, over HTTP."""
        status, exported = self.get("/api/export/genbank")
        self.assertEqual(status, 200)

        payload = json.dumps(
            {"text": exported.decode("utf-8"), "name": "round-trip.gb"}
        ).encode()
        request = urllib.request.Request(
            self.url("/api/open"), data=payload,
            headers={"Content-Type": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=10) as response:
            data = json.load(response)

        original = api.record_json(build_demo.build())
        self.assertEqual(data["length"], original["length"])
        self.assertEqual(data["circular"], original["circular"])
        self.assertEqual(len(data["features"]), len(original["features"]))

    def test_a_fasta_file_is_opened_without_being_named_one(self):
        """The format is sniffed from the content, not from the extension."""
        text = ">insert-7 from the synthesis vendor\n" + "ACGTACGTAA" * 12 + "\n"
        payload = json.dumps({"text": text, "name": "whatever.txt"}).encode()
        request = urllib.request.Request(
            self.url("/api/open"), data=payload,
            headers={"Content-Type": "application/json"},
        )
        try:
            with urllib.request.urlopen(request, timeout=10) as response:
                data = json.load(response)
            self.assertEqual(data["name"], "insert-7")
            self.assertEqual(data["length"], 120)
            self.assertFalse(data["circular"])
            self.assertIn("assumed", data["metadata"]["topology_source"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_a_multi_fasta_opens_one_tab_for_each_sequence(self):
        """It used to be refused -- "open one at a time" -- which was
        tenable while nothing here wrote one.  The tool windows now
        write their fragments and products out this way."""
        try:
            status, body = self.post("/api/open", {
                "text": ">a\nACGTACGT\n>b\nACGTACGT\n",
                "name": "pool.fasta"})
            self.assertEqual(status, 200)
            self.assertEqual(json.loads(body)["name"], "a")
            names = [m["name"] for m in
                     json.loads(self.get("/api/molecules")[1])["molecules"]]
            self.assertEqual(names[-2:], ["a", "b"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_mutagenesis_route_designs_and_previews(self):
        status, body = self.get(
            "/api/mutagenesis?start=899&end=900&bases=G")
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertEqual(data["mutation"]["kind"], "substitution")
        self.assertEqual(data["mutation"]["display_start"], 900)
        self.assertEqual(data["product"]["length"], 5500,
                         "a substitution changes no length")
        self.assertTrue(data["designs"])
        first = data["designs"][0]
        self.assertEqual(first["forward"]["tail"], "G",
                         "the change rides on the forward primer's 5' end")
        self.assertLess(first["tm_difference"], 3.0)
        self.assertTrue(any("recircularise" in w for w in first["warnings"]))

    def test_mutagenesis_route_handles_a_deletion_and_its_product(self):
        status, body = self.get("/api/mutagenesis?start=899&end=959&bases=")
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertEqual(data["mutation"]["kind"], "deletion")
        self.assertEqual(data["mutation"]["net_change"], -60)
        self.assertEqual(data["product"]["length"], 5440)
        # It runs through a CDS, so the preview must say what it did.
        self.assertTrue(data["product"]["warnings"])

    def test_mutagenesis_route_refuses_a_change_to_the_same_base(self):
        record = json.loads(self.get("/api/sequence?start=899&end=900")[1])
        current = record["bases"]
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.get(f"/api/mutagenesis?start=899&end=900&bases={current}")
        self.assertEqual(caught.exception.code, 400)
        self.assertIn("already what is there",
                      json.loads(caught.exception.read())["error"])

    def test_the_mutagenesis_route_leaves_the_record_alone(self):
        """Designing primers is not editing; the open molecule must not move."""
        before = json.loads(self.get("/api/record")[1])
        self.get("/api/mutagenesis?start=899&end=959&bases=")
        after = json.loads(self.get("/api/record")[1])
        self.assertEqual(before, after)

    def test_the_trace_route_draws_a_window_of_the_chromatogram(self):
        """A difference is a claim; this is the route that shows the evidence."""
        from tests.test_chromatogram import synthetic_trace
        from plasmid.io_ab1 import write_ab1_bytes

        record = json.loads(self.get("/api/record")[1])
        bases = json.loads(self.get("/api/sequence?start=200&end=600")[1])["bases"]
        trace = synthetic_trace(bases, [5] * 25 + [55] * 350 + [5] * 25, "colony-1")
        blob = write_ab1_bytes(trace)
        try:
            status, body = self.post("/api/validate", {"reads": [
                {"name": "colony-1.ab1",
                 "data": base64.b64encode(blob).decode("ascii")},
            ]})
            self.assertEqual(status, 200)
            result = json.loads(body)["results"][0]
            self.assertTrue(result["aligned"])
            self.assertTrue(result["has_trace"],
                            "the browser must know a trace can be drawn")
            self.assertEqual(result["index"], 0)

            status, raw = self.get("/api/trace.svg?read=0&at=120&bases=21&mark=120")
            self.assertEqual(status, 200)
            svg = raw.decode("utf-8") if isinstance(raw, bytes) else raw
            self.assertTrue(svg.startswith("<svg "))
            self.assertIn("channel-A", svg)
            self.assertIn("stroke-dasharray", svg)   # the marked base
        finally:
            SESSION.set(build_demo.build(), "test")
            self.assertEqual(record["length"], 5500)

    def test_the_trace_route_refuses_a_read_that_is_not_loaded(self):
        try:
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.get("/api/trace.svg?read=99&at=10")
            self.assertEqual(caught.exception.code, 404)
            self.assertIn("run the clone check again",
                          json.loads(caught.exception.read())["error"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_opening_another_molecule_drops_its_traces(self):
        """A trace checked against one construct is not evidence about another."""
        from tests.test_chromatogram import synthetic_trace
        from plasmid.io_ab1 import write_ab1_bytes

        bases = json.loads(self.get("/api/sequence?start=200&end=600")[1])["bases"]
        blob = write_ab1_bytes(synthetic_trace(bases, [50] * 400, "c1"))
        try:
            self.post("/api/validate", {"reads": [
                {"name": "c1.ab1", "data": base64.b64encode(blob).decode("ascii")},
            ]})
            self.assertEqual(self.get("/api/trace.svg?read=0&at=100")[0], 200)
            self.post("/api/open", {
                "text": ">fresh\n" + "ACGTACGTAA" * 20 + "\n", "name": "fresh.fa",
            })
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.get("/api/trace.svg?read=0&at=100")
            self.assertEqual(caught.exception.code, 404)
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_edit_route_applies_and_reports_the_damage(self):
        try:
            before = json.loads(self.get("/api/record")[1])
            # Base 900 is inside the VH domain CDS of the demo construct,
            # so a five-base insertion there shifts its reading frame.
            status, body = self.post("/api/edit", {
                "op": "insert", "at": 900, "bases": "ACGTA",
            })
            self.assertEqual(status, 200)
            data = json.loads(body)
            self.assertEqual(data["record"]["length"], before["length"] + 5)
            self.assertTrue(data["can_undo"])
            self.assertTrue(any("reading frame" in w for w in data["warnings"]),
                            data["warnings"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_undo_restores_the_previous_record(self):
        try:
            before = json.loads(self.get("/api/record")[1])["length"]
            self.post("/api/edit", {"op": "delete", "start": 0, "end": 100})
            shortened = json.loads(self.get("/api/record")[1])["length"]
            self.assertEqual(shortened, before - 100)

            status, body = self.post("/api/undo", {})
            self.assertEqual(status, 200)
            data = json.loads(body)
            self.assertEqual(data["record"]["length"], before)
            self.assertFalse(data["can_undo"], "the stack is empty again")
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_undo_with_nothing_to_undo_is_a_404_not_a_crash(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/undo", {})
        self.assertEqual(caught.exception.code, 404)
        self.assertIn("nothing to undo",
                      json.loads(caught.exception.read())["error"])

    def test_opening_a_file_drops_the_undo_history(self):
        """Undoing from this molecule back into the last one would surprise."""
        try:
            self.post("/api/edit", {"op": "delete", "start": 0, "end": 10})
            self.post("/api/open", {
                "text": ">fresh\n" + "ACGTACGTAA" * 10 + "\n", "name": "fresh.fa",
            })
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.post("/api/undo", {})
            self.assertEqual(caught.exception.code, 404)
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_an_unknown_edit_is_refused_without_reaching_anything(self):
        for payload in ({"op": "__import__"}, {"op": "rotated"}, {"op": ""}):
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.post("/api/edit", payload)
            self.assertEqual(caught.exception.code, 400)
            self.assertIn("no such edit",
                          json.loads(caught.exception.read())["error"])

    def test_a_parameter_that_is_not_a_number_is_a_400_not_a_500(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/edit", {"op": "insert", "at": "nope", "bases": "A"})
        self.assertEqual(caught.exception.code, 400)
        self.assertIn("whole number",
                      json.loads(caught.exception.read())["error"])

    def test_deleting_a_whole_circle_is_refused_as_an_empty_span(self):
        """0..n on a circle is the engine's empty span, not the whole thing.

        It is the same rule DnaSeq.subseq follows, and the refusal matters
        either way: neither reading is a deletion anyone can act on.
        """
        try:
            with self.assertRaises(urllib.error.HTTPError) as caught:
                self.post("/api/edit",
                          {"op": "delete", "start": 0, "end": 5500})
            self.assertEqual(caught.exception.code, 400)
            self.assertIn("nothing would be deleted",
                          json.loads(caught.exception.read())["error"])
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_orf_routes_find_and_keep(self):
        """The two halves of the panel, over real HTTP."""
        status, body = self.get("/api/orfs?min_aa=50")
        self.assertEqual(status, 200)
        data = json.loads(body)
        self.assertEqual(data["min_aa"], 50)
        self.assertEqual(data["start_codons"], ["ATG"])
        self.assertTrue(data["orfs"], "the demo construct has coding sequence")
        first = data["orfs"][0]
        self.assertGreaterEqual(first["aa_length"], 50)
        self.assertIn(first["strand"], (1, -1))

        before = len(json.loads(self.get("/api/record")[1])["features"])
        try:
            status, body = self.post("/api/orfs/keep",
                                     {"indexes": [0], "min_aa": 50})
            self.assertEqual(status, 200)
            kept = json.loads(body)
            self.assertEqual(kept["added"], 1)
            self.assertEqual(len(kept["record"]["features"]), before + 1)
        finally:
            SESSION.set(build_demo.build(), "test")

    def test_keeping_an_orf_that_is_not_in_the_list_is_refused(self):
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/orfs/keep", {"indexes": [9999], "min_aa": 50})
        self.assertEqual(caught.exception.code, 400)
        self.assertIn("no such ORF", json.loads(caught.exception.read())["error"])

    def test_keeping_rejects_anything_but_integers(self):
        """The index selects a freshly computed ORF, so it must be an index."""
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/orfs/keep", {"indexes": ["0; drop"], "min_aa": 50})
        self.assertEqual(caught.exception.code, 400)

    def test_fasta_export_round_trips_the_sequence(self):
        status, exported = self.get("/api/export/fasta")
        self.assertEqual(status, 200)
        self.assertTrue(exported.startswith(b">"))

        payload = json.dumps(
            {"text": exported.decode("utf-8"), "name": "round-trip.fasta"}
        ).encode()
        request = urllib.request.Request(
            self.url("/api/open"), data=payload,
            headers={"Content-Type": "application/json"},
        )
        try:
            with urllib.request.urlopen(request, timeout=10) as response:
                data = json.load(response)
            original = api.record_json(build_demo.build())
            self.assertEqual(data["length"], original["length"])
            # FASTA carries no features, but it must not silently linearise
            # a plasmid on the way out and back.
            self.assertEqual(data["circular"], original["circular"])
            self.assertEqual(data["features"], [])
        finally:
            SESSION.set(build_demo.build(), "test")


if __name__ == "__main__":
    unittest.main()


class TestNewFeatureApi(unittest.TestCase):
    """The JSON views over annotation, primers, cloning and clone checking."""

    def setUp(self) -> None:
        self.record = build_demo.build()

    def test_annotate_returns_the_updated_record(self):
        data = api.annotate_json(self.record)
        self.assertIn("record", data)
        self.assertIn("library_note", data)
        self.assertEqual(len(data["features"]), data["added"])

    def test_annotate_twice_does_not_accumulate_duplicates(self):
        first = api.annotate_json(self.record, replace=True)
        second = api.annotate_json(self.record, replace=True)
        self.assertEqual(first["added"], second["added"])

    def test_design_reports_conditions_with_every_tm(self):
        """A Tm without its conditions is close to meaningless."""
        data = api.design_json(self.record, 1000, 1600)
        self.assertIn("Mg2+", data["conditions"])
        self.assertTrue(data["pairs"])
        for pair in data["pairs"]:
            self.assertIsNotNone(pair["forward"]["tm"])
            self.assertIn("warnings", pair["forward"])

    def test_design_marks_the_tail_separately(self):
        data = api.design_json(self.record, 1000, 1600,
                               forward_tail="GCGAATTCGC")
        forward = data["pairs"][0]["forward"]
        self.assertEqual(forward["tail"], "GCGAATTCGC")
        self.assertTrue(forward["full"].startswith("GCGAATTCGC"))
        self.assertNotIn("GCGAATTCGC", forward["seq"])

    def test_pcr_reports_products(self):
        pair = api.design_json(self.record, 1000, 1600)["pairs"][0]
        data = api.pcr_json(self.record,
                            pair["forward"]["full"], pair["reverse"]["full"])
        self.assertEqual(data["count"], 1)
        self.assertEqual(data["products"][0]["length"], 600)

    def test_fragments_expose_overhang_chemistry(self):
        data = api.fragments_json(self.record, ["EcoRI", "BamHI"])
        self.assertEqual(len(data["fragments"]), 2)
        overhangs = {f["left"]["overhang"] for f in data["fragments"]}
        self.assertEqual(overhangs, {"AATT", "GATC"})

    def test_ligate_reproduces_the_plasmid_length(self):
        data = api.ligate_json(self.record, ["EcoRI", "BamHI"])
        self.assertTrue(data["products"])
        self.assertEqual(data["products"][0]["length"], len(self.record.seq))

    def test_validate_accepts_a_trace_and_reports_coverage(self):
        from plasmid.io_ab1 import Trace, write_ab1_bytes

        trace = Trace(bases=self.record.seq.bases[800:1600],
                      qualities=[50] * 800, sample_name="well-A1")
        data = api.validate_json(self.record,
                                 [("A1.ab1", write_ab1_bytes(trace))])
        self.assertTrue(data["passed"])
        self.assertEqual(data["results"][0]["identity"], 1.0)
        self.assertGreater(data["coverage"], 0.0)
        self.assertLess(data["coverage"], 1.0)

    def test_validate_reports_an_unreadable_file_without_failing(self):
        from plasmid.io_ab1 import Trace, write_ab1_bytes

        good = Trace(bases=self.record.seq.bases[800:1600],
                     qualities=[50] * 800, sample_name="good")
        data = api.validate_json(self.record, [
            ("good.ab1", write_ab1_bytes(good)),
            ("bad.ab1", b"NOTABIF" + b"\x00" * 300),
        ])
        self.assertEqual(len(data["results"]), 1)
        self.assertEqual(len(data["unreadable"]), 1)
        self.assertIn("ABIF", data["unreadable"][0]["error"])

    def test_validate_fails_a_read_that_is_not_this_construct(self):
        """The viewer reads ``passed``; a wrong reference must not tick it.

        The JSON also has to stay serialisable when a difference carries no
        Phred score, which is what ``quality: null`` means here.
        """
        import json

        from plasmid.io_ab1 import Trace, write_ab1_bytes

        bases = list(self.record.seq.bases[800:1600])
        for position in range(300, len(bases), 4):
            bases[position] = next(b for b in "ACGT" if b != bases[position])
        trace = Trace(bases="".join(bases), qualities=[50] * len(bases),
                      sample_name="wrong")

        data = api.validate_json(self.record,
                                 [("wrong.ab1", write_ab1_bytes(trace))])
        result = data["results"][0]
        self.assertFalse(data["passed"])
        self.assertFalse(result["passed"])
        self.assertTrue(result["aligned"])
        self.assertLess(result["identity"], 0.90)
        self.assertIn("right reference", result["note"])
        json.dumps(data)

    def test_validate_separates_confident_from_low_quality_differences(self):
        from plasmid.io_ab1 import Trace, write_ab1_bytes

        bases = list(self.record.seq.bases[800:1600])
        bases[400] = next(b for b in "ACGT" if b != bases[400])
        qualities = [50] * 800

        confident = Trace(bases="".join(bases), qualities=qualities,
                          sample_name="real")
        data = api.validate_json(self.record,
                                 [("real.ab1", write_ab1_bytes(confident))])
        self.assertFalse(data["results"][0]["passed"])
        self.assertTrue(data["results"][0]["differences"][0]["confident"])

        qualities[400] = 8
        artefact = Trace(bases="".join(bases), qualities=qualities,
                         sample_name="artefact")
        data = api.validate_json(self.record,
                                 [("artefact.ab1", write_ab1_bytes(artefact))])
        self.assertTrue(data["results"][0]["passed"])
        self.assertFalse(data["results"][0]["differences"][0]["confident"])


class TestTheFilesOwnBookkeeping(unittest.TestCase):
    """GenBank's ``source`` names no part of the molecule.

    Every GenBank file carries one, spanning base 1 to the end and
    holding the organism and the molecule type; a ``.dna`` file carries
    none.  Drawn, it put a full-circle arc with a leader line on every
    map read from GenBank.  It has to survive a round trip all the same,
    so it is kept on the Record and left out of what is shown.
    """

    def setUp(self):
        bases = "ACGT" * 300
        lines = [
            "LOCUS       VB261231                1200 bp ds-DNA     "
            "circular SYN 31-DEC-2026",
            "FEATURES             Location/Qualifiers",
            "     source          1..1200",
            '                     /organism="synthetic DNA construct"',
            '                     /mol_type="other DNA"',
            "     promoter        100..250",
            '                     /label="T7 promoter"',
            "     CDS             300..600",
            '                     /label="{TNF}"',
            "ORIGIN",
        ]
        for i in range(0, 1200, 60):
            body = " ".join(bases[i + j:i + j + 10] for j in range(0, 60, 10))
            lines.append(f"{i + 1:>9} {body}")
        lines.append("//")
        self.text = "\n".join(lines) + "\n"
        self.record = read_genbank(self.text)

    def test_reading_keeps_it(self):
        self.assertEqual([f.type for f in self.record.features],
                         ["source", "promoter", "CDS"])

    def test_it_is_not_one_of_the_shown_features(self):
        self.assertEqual([f.type for f in self.record.shown_features()],
                         ["promoter", "CDS"])

    def test_the_map_does_not_draw_it(self):
        from plasmid.render import render_map
        svg = render_map(self.record)
        self.assertNotIn(">source<", svg)
        self.assertIn("T7 promoter", svg)
        self.assertIn("TNF", svg)

    def test_the_feature_list_leaves_it_out(self):
        rows = api.record_json(self.record)["features"]
        self.assertEqual([r["label"] for r in rows], ["T7 promoter", "{TNF}"])

    def test_the_rows_are_numbered_the_way_they_are_shown(self):
        """A row's index is its place in the list, so the page can read
        the row it drew straight out of the array it was sent."""
        rows = api.record_json(self.record)["features"]
        self.assertEqual([r["index"] for r in rows], list(range(len(rows))))

    def test_every_route_that_takes_an_index_means_the_same_one(self):
        """The map's data-feature, the rows, the sequence route and the
        edit routes all count the shown features.  Disagree by one and
        clicking a feature selects its neighbour."""
        from plasmid.render import LinearMap
        import re

        rows = api.record_json(self.record)["features"]
        linear = read_genbank(self.text.replace("circular SYN", "linear   SYN"))
        drawn = re.findall(
            r'class="feature-label" data-feature="(\d+)"[^>]*>([^<]+)<',
            LinearMap(linear).render())
        self.assertTrue(drawn, "the map drew no feature labels")
        for index, label in drawn:
            self.assertEqual(rows[int(index)]["label"], label)

        for i, row in enumerate(rows):
            self.assertEqual(
                api.feature_sequence_json(self.record, i)["label"],
                row["label"])

        gone = api.apply_edit(self.record, "delete_feature", {"index": 0})
        self.assertEqual(gone.removed, [rows[0]["label"]])
        self.assertTrue(any(f.type == "source" for f in gone.record.features),
                        "the bookkeeping must not be what gets deleted")

    def test_the_count_does_not_include_it(self):
        self.assertEqual(api.about_json(self.record)["open"]["features"], 2)

    def test_writing_the_file_back_writes_it_back(self):
        out = write_genbank(self.record)
        self.assertIn("     source          1..1200", out)
        self.assertIn("synthetic DNA construct", out)
        self.assertEqual([f.type for f in read_genbank(out).features],
                         ["source", "promoter", "CDS"])

    def test_a_file_without_one_is_unchanged(self):
        plain = self.text.replace(
            "     source          1..1200\n"
            '                     /organism="synthetic DNA construct"\n'
            '                     /mol_type="other DNA"\n', "")
        record = read_genbank(plain)
        self.assertEqual(record.shown_features(), record.features)
