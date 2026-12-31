"""The desktop window's own rules, without drawing one.

Who the server answers, what counts as saved, and how a second launch
finds the first.  The window itself is pywebview's and needs a screen.
"""

from __future__ import annotations

import base64
import http.client
import json
import os
import pathlib
import sys
import tempfile
import threading
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
os.environ.setdefault("PLASMIDSTUDIO_DATA_DIR", tempfile.mkdtemp())

from app import desktop, server  # noqa: E402
from plasmid import read_fasta  # noqa: E402


class Served(unittest.TestCase):
    def setUp(self):
        self.httpd = server.Server(("127.0.0.1", 0), server.Handler)
        self.port = self.httpd.server_address[1]
        threading.Thread(target=self.httpd.serve_forever, daemon=True).start()
        server.SESSION.clear()

    def tearDown(self):
        server.Handler.token = None
        server.Handler.on_open = None
        server.SESSION.clear()
        self.httpd.shutdown()
        self.httpd.server_close()

    def ask(self, path, headers=None, body=None):
        conn = http.client.HTTPConnection("127.0.0.1", self.port, timeout=10)
        try:
            conn.request("GET" if body is None else "POST", path,
                         None if body is None else json.dumps(body),
                         headers or {})
            reply = conn.getresponse()
            return reply.status, reply.headers, reply.read()
        finally:
            conn.close()


class TestWhoIsAnswered(Served):
    def test_the_page_itself_is(self):
        origin = {"Origin": f"http://127.0.0.1:{self.port}",
                  "Sec-Fetch-Site": "same-origin"}
        self.assertEqual(self.ask("/api/about", origin)[0], 200)

    def test_a_name_pointed_at_loopback_is_not(self):
        """DNS rebinding: the page's own name, resolving to 127.0.0.1."""
        status, _, _ = self.ask("/api/about",
                                {"Host": f"evil.example:{self.port}"})
        self.assertEqual(status, 403)

    def test_another_page_is_not(self):
        for headers in ({"Origin": "https://evil.example"},
                        {"Origin": "null"},
                        {"Sec-Fetch-Site": "cross-site"},
                        {"Sec-Fetch-Site": "same-site"}):
            with self.subTest(headers=headers):
                self.assertEqual(self.ask("/api/demo", headers)[0], 403)
                self.assertEqual(self.ask("/api/close", headers, {})[0], 403)

    def test_the_window_needs_its_token(self):
        server.Handler.token = "secret"
        for path in ("/", "/api/about", "/static/app.js", "/?token=wrong"):
            with self.subTest(path=path):
                self.assertEqual(self.ask(path)[0], 403)
        status, headers, _ = self.ask("/?token=secret")
        self.assertEqual(status, 303)
        self.assertIn("HttpOnly", headers["Set-Cookie"])
        cookie = {"Cookie": headers["Set-Cookie"].split(";")[0]}
        self.assertEqual(self.ask("/api/about", cookie)[0], 200)

    def test_a_script_is_served_as_one_whatever_the_registry_says(self):
        _, headers, _ = self.ask("/static/app.js")
        self.assertTrue(headers["Content-Type"].startswith("text/javascript"))


class TestWhatCountsAsSaved(Served):
    def setUp(self):
        super().setUp()
        record = read_fasta(">one\nATGGCGTACGTTAGC\n")
        server.SESSION.set(record, "one.fasta")
        server.SESSION.apply(record)

    def test_a_draft_leaves_it_unsaved(self):
        """The Save dialog can still be cancelled after the text is made."""
        self.ask("/api/export/genbank?draft=1")
        self.assertTrue(server.SESSION.edited)

    def test_saying_it_was_written_marks_it_saved(self):
        draft = json.loads(self.ask("/api/export/genbank?draft=1")[2])
        self.assertIn("LOCUS", draft["text"])
        self.ask("/api/saved", body={"revision": draft["revision"]})
        self.assertFalse(server.SESSION.edited)

    def test_an_edit_made_meanwhile_is_still_unsaved(self):
        draft = json.loads(self.ask("/api/export/genbank?draft=1")[2])
        server.SESSION.touch()
        self.ask("/api/saved", body={"revision": draft["revision"]})
        self.assertTrue(server.SESSION.edited)

    def test_a_browser_download_still_counts(self):
        self.ask("/api/export/genbank")
        self.assertFalse(server.SESSION.edited)


class TestASecondLaunch(Served):
    def test_it_hands_its_files_to_the_first(self):
        with tempfile.TemporaryDirectory() as where:
            first = desktop.Instance(pathlib.Path(where))
            second = desktop.Instance(pathlib.Path(where))
            self.assertTrue(first.acquire())
            try:
                self.assertFalse(second.acquire())
                self.assertFalse(second.hand_over([], patience=0.3))
                handed = []
                server.Handler.token = "secret"
                server.Handler.on_open = handed.extend
                first.announce(self.port, "secret")
                self.assertTrue(second.hand_over(["a b.dna"]))
                self.assertEqual(handed, ["a b.dna"])
            finally:
                first.release()
            self.assertTrue(second.acquire(), "the lock outlived its owner")
            second.release()

    def test_a_browser_session_does_not_take_files(self):
        self.assertEqual(
            self.ask("/api/desktop/open", body={"paths": ["x"]})[0], 404)


class TestFiles(unittest.TestCase):
    def test_each_is_handed_over_once_and_a_missing_one_says_so(self):
        with tempfile.TemporaryDirectory() as where:
            path = os.path.join(where, "a.fasta")
            pathlib.Path(path).write_bytes(b">a\nACGT\n")
            bridge = desktop.Bridge([path, os.path.join(where, "gone.gb")])
            good, bad = bridge.take_files()
            self.assertEqual(base64.b64decode(good["data"]), b">a\nACGT\n")
            self.assertIn("gone.gb", bad["error"])
            self.assertEqual(bridge.take_files(), [])

    def test_a_name_windows_would_refuse_is_made_safe(self):
        self.assertEqual(desktop.safe_name('p:UC/19 "x"', "gb"),
                         "p_UC_19 _x_.gb")
        self.assertEqual(desktop.safe_name(" .. ", "gb"), "sequence.gb")

    def test_a_save_replaces_the_file_and_leaves_nothing_beside_it(self):
        with tempfile.TemporaryDirectory() as where:
            path = os.path.join(where, "a.gb")
            desktop.write_whole(path, "old")
            desktop.write_whole(path, "new\n")
            self.assertEqual(pathlib.Path(path).read_bytes(), b"new\n")
            self.assertEqual(os.listdir(where), ["a.gb"])


if __name__ == "__main__":
    unittest.main()
