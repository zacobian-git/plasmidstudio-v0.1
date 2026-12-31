"""The recent-constructs list: what it keeps and what it refuses to lose.

A recent list is the kind of feature that is never tested until it has
quietly eaten someone's history, so the tests here are mostly about the
losing: duplicates that should not pile up, entries that should not be
dropped, and a failure to write that must not stop a plasmid opening.
"""

from __future__ import annotations

import os
import pathlib
import re
import sqlite3
import sys
import tempfile
import time
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))
os.environ.setdefault(
    "PLASMIDSTUDIO_DATA_DIR",
    str(Path(tempfile.gettempdir()) / "plasmidstudio-tests"))

import build_demo  # noqa: E402
from app import recents  # noqa: E402
from plasmid.io_genbank import Record  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402


def other(bases: str = "ACGT", name: str = "other") -> Record:
    return Record(DnaSeq(bases * 20, circular=False, name=name))


class TestWhatItKeeps(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.record = build_demo.build()

    def rows(self, limit=recents.SHOWN):
        return recents.recent(limit, data_dir=self.dir)

    def test_it_starts_empty_and_says_so(self):
        """Not an error, and not a file full of nothing: a first run
        has no history and the screen has to draw that."""
        self.assertEqual(self.rows(), [])

    def test_what_was_opened_comes_back(self):
        recents.remember(self.record, "pKSAS.gb", "file", data_dir=self.dir)
        [entry] = self.rows()
        self.assertEqual(entry["name"], "pKSAS.gb")
        self.assertEqual(entry["length"], len(self.record.seq))
        self.assertTrue(entry["circular"])
        self.assertEqual(entry["features"], len(self.record.features))
        self.assertEqual(entry["source"], "file")

    def test_opening_the_same_thing_twice_is_one_entry(self):
        """Or a morning spent on one plasmid fills the list with it
        and pushes out everything else that was open."""
        recents.remember(self.record, "pKSAS.gb", data_dir=self.dir)
        time.sleep(0.01)
        recents.remember(self.record, "pKSAS.gb", data_dir=self.dir)
        self.assertEqual(len(self.rows()), 1)

    def test_opening_it_again_moves_it_to_the_top(self):
        recents.remember(self.record, "first.gb", data_dir=self.dir)
        time.sleep(0.01)
        recents.remember(other(), "second.fa", data_dir=self.dir)
        time.sleep(0.01)
        recents.remember(self.record, "first.gb", data_dir=self.dir)
        self.assertEqual([r["name"] for r in self.rows()],
                         ["first.gb", "second.fa"])

    def test_the_same_name_over_a_different_sequence_is_not_the_same(self):
        """Two plasmids both called construct.gb are two molecules,
        and only one of them is the one you meant."""
        recents.remember(other("AAAA"), "construct.gb", data_dir=self.dir)
        recents.remember(other("GGGG"), "construct.gb", data_dir=self.dir)
        self.assertEqual(len(self.rows()), 2)

    def test_the_same_sequence_under_two_names_is_two_entries(self):
        recents.remember(self.record, "before-edit.gb", data_dir=self.dir)
        recents.remember(self.record, "after-edit.gb", data_dir=self.dir)
        self.assertEqual(len(self.rows()), 2)

    def test_a_pasted_sequence_sits_in_the_list_beside_a_file(self):
        """It never had a path. Keeping only paths would leave the
        commonest way into this program out of its own history."""
        recents.remember(other(), "pasted sequence", "paste",
                         data_dir=self.dir)
        [entry] = self.rows()
        self.assertEqual(entry["source"], "paste")
        self.assertEqual(entry["path"], "")

    def test_a_path_is_kept_when_the_opening_knew_one(self):
        recents.remember(self.record, "pKSAS.gb", "file",
                         path="/data/pKSAS.gb", data_dir=self.dir)
        self.assertEqual(self.rows()[0]["path"], "/data/pKSAS.gb")

    def test_a_later_open_without_a_path_does_not_erase_the_path(self):
        """Dragging in a file you once opened by path should not cost
        you the only record of where it lives."""
        recents.remember(self.record, "pKSAS.gb", "file",
                         path="/data/pKSAS.gb", data_dir=self.dir)
        recents.remember(self.record, "pKSAS.gb", "file", data_dir=self.dir)
        self.assertEqual(self.rows()[0]["path"], "/data/pKSAS.gb")

    def test_the_list_is_newest_first(self):
        for n in range(4):
            recents.remember(other("AC" * (n + 1)), f"n{n}.fa",
                             data_dir=self.dir)
            time.sleep(0.005)
        self.assertEqual([r["name"] for r in self.rows()],
                         ["n3.fa", "n2.fa", "n1.fa", "n0.fa"])

    def test_it_shows_ten_and_no_more(self):
        for n in range(14):
            recents.remember(other("AC" * (n + 1)), f"n{n}.fa",
                             data_dir=self.dir)
            time.sleep(0.005)
        self.assertEqual(len(self.rows()), 10)

    def test_the_file_does_not_grow_for_ever(self):
        """Thirty kept, ten shown: clearing one entry reveals the one
        behind it rather than a gap."""
        for n in range(recents.KEPT + 12):
            recents.remember(other("AC" * (n + 1)), f"n{n}.fa",
                             data_dir=self.dir)
        with recents.connect(self.dir) as conn:
            held = conn.execute("SELECT count(*) FROM opened").fetchone()[0]
        self.assertEqual(held, recents.KEPT)

    def test_the_list_carries_no_sequences(self):
        """Ten GenBank files to draw ten lines of text would make
        opening the start screen the slowest thing here."""
        recents.remember(self.record, "pKSAS.gb", data_dir=self.dir)
        self.assertNotIn("genbank", self.rows()[0])


class TestOpeningOneAgain(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.record = build_demo.build()

    def test_an_entry_reopens_to_the_same_molecule(self):
        """The point of the list. A row that only names a file is a
        row nobody clicks twice."""
        recents.remember(self.record, "pKSAS.gb", data_dir=self.dir)
        entry = recents.recent(data_dir=self.dir)[0]
        back, name = recents.reopen(entry["id"], data_dir=self.dir)
        self.assertEqual(name, "pKSAS.gb")
        self.assertEqual(back.seq.bases, self.record.seq.bases)
        self.assertEqual(back.seq.circular, self.record.seq.circular)
        self.assertEqual(len(back.features), len(self.record.features))

    def test_it_reopens_from_the_copy_not_from_the_path(self):
        """A recent list that breaks when a folder is tidied is worse
        than no recent list."""
        recents.remember(self.record, "pKSAS.gb", "file",
                         path="/gone/pKSAS.gb", data_dir=self.dir)
        entry = recents.recent(data_dir=self.dir)[0]
        back, _ = recents.reopen(entry["id"], data_dir=self.dir)
        self.assertEqual(len(back.seq), len(self.record.seq))

    def test_a_feature_survives_the_round_trip(self):
        recents.remember(self.record, "pKSAS.gb", data_dir=self.dir)
        entry = recents.recent(data_dir=self.dir)[0]
        back, _ = recents.reopen(entry["id"], data_dir=self.dir)
        first = sorted(f.display_label for f in self.record.features)
        again = sorted(f.display_label for f in back.features)
        self.assertEqual(first, again)

    def test_an_entry_that_is_gone_says_so(self):
        with self.assertRaises(LookupError):
            recents.reopen(9999, data_dir=self.dir)


class TestForgetting(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        for n in range(3):
            recents.remember(other("AC" * (n + 1)), f"n{n}.fa",
                             data_dir=self.dir)

    def test_one_can_be_dropped(self):
        entry = recents.recent(data_dir=self.dir)[0]
        self.assertEqual(recents.forget(entry["id"], data_dir=self.dir), 1)
        self.assertEqual(len(recents.recent(data_dir=self.dir)), 2)

    def test_dropping_one_that_is_gone_is_not_an_error(self):
        self.assertEqual(recents.forget(9999, data_dir=self.dir), 0)

    def test_the_whole_list_can_be_cleared(self):
        """Including the stored copies: a clear that leaves the
        sequences in the file has not cleared anything."""
        self.assertEqual(recents.clear(data_dir=self.dir), 3)
        self.assertEqual(recents.recent(data_dir=self.dir), [])
        with recents.connect(self.dir) as conn:
            left = conn.execute(
                "SELECT count(*) FROM opened").fetchone()[0]
        self.assertEqual(left, 0)


class TestWhenItCannotWrite(unittest.TestCase):
    """A recent list is a convenience. It does not get to break opening
    a plasmid, which is what this program is for."""

    def test_remembering_swallows_a_broken_database(self):
        broken = tempfile.mkdtemp()
        recents.database_path(broken).write_bytes(b"not a database at all")
        recents.remember(build_demo.build(), "pKSAS.gb", data_dir=broken)

    def test_reading_a_broken_database_is_an_empty_list(self):
        broken = tempfile.mkdtemp()
        recents.database_path(broken).write_bytes(b"not a database at all")
        self.assertEqual(recents.recent(data_dir=broken), [])

    def test_a_record_that_will_not_serialise_is_not_fatal(self):
        class Awkward:
            seq = None
            features = ()

        recents.remember(Awkward(), "bad", data_dir=tempfile.mkdtemp())


class TestWhereItLives(unittest.TestCase):
    def test_the_file_sits_in_the_programs_own_folder(self):
        self.assertEqual(recents.database_path(self.id() and "/tmp/x").name,
                         recents.DB_NAME)

    def test_the_folder_can_be_moved_out_of_the_way(self):
        """So a test run does not write its fixtures into the list of
        what this machine's owner has opened."""
        moved = tempfile.mkdtemp()
        old = os.environ.get(recents.DATA_DIR_ENV)
        os.environ[recents.DATA_DIR_ENV] = moved
        try:
            self.assertEqual(recents.database_path().parent, Path(moved))
        finally:
            if old is None:
                del os.environ[recents.DATA_DIR_ENV]
            else:
                os.environ[recents.DATA_DIR_ENV] = old

    def test_the_default_is_beside_the_checkout(self):
        """While developing. A development copy that scatters files
        into the home directory is its own nuisance."""
        from app import paths

        old = os.environ.pop(recents.DATA_DIR_ENV, None)
        try:
            self.assertEqual(recents.database_path().parent,
                             paths.writable_dir("user_data"))
            self.assertEqual(recents.database_path().parent,
                             paths.ROOT / "user_data")
        finally:
            if old is not None:
                os.environ[recents.DATA_DIR_ENV] = old

    def test_but_not_beside_the_program_once_it_is_installed(self):
        """A one-file build unpacks into a temporary directory, hands
        the code a __file__ inside it and deletes the lot on exit.
        Writing there does not fail -- it succeeds, and then the file
        is gone, so the list would be empty at every launch and
        nothing would look broken."""
        import sys

        from app import paths

        old_env = os.environ.pop(recents.DATA_DIR_ENV, None)
        frozen = getattr(sys, "frozen", None)
        sys.frozen = True
        try:
            where = paths.writable_dir("user_data")
            self.assertNotIn(paths.ROOT, where.parents)
            self.assertEqual(where, paths.user_data_root() / "user_data")
        finally:
            if frozen is None:
                del sys.frozen
            else:
                sys.frozen = frozen
            if old_env is not None:
                os.environ[recents.DATA_DIR_ENV] = old_env

    def test_the_override_wins_either_way(self):
        """Tests set it, so a fixture never lands in the list of what
        this machine's owner has opened."""
        import sys

        from app import paths

        old_env = os.environ.get(recents.DATA_DIR_ENV)
        frozen = getattr(sys, "frozen", None)
        os.environ[recents.DATA_DIR_ENV] = "/tmp/somewhere-else"
        sys.frozen = True
        try:
            self.assertEqual(paths.writable_dir("user_data"),
                             pathlib.Path("/tmp/somewhere-else"))
        finally:
            if frozen is None:
                del sys.frozen
            else:
                sys.frozen = frozen
            if old_env is None:
                del os.environ[recents.DATA_DIR_ENV]
            else:
                os.environ[recents.DATA_DIR_ENV] = old_env

    def test_the_history_is_not_committed(self):
        """One machine's own history, and copies of what was opened on
        it. Never someone else's business."""
        ignored = (ROOT / ".gitignore").read_text(encoding="utf-8")
        self.assertIn("user_data/", ignored)

    def test_it_is_one_sqlite_file_and_nothing_else(self):
        """No daemon, no install: the point of choosing SQLite."""
        here = tempfile.mkdtemp()
        recents.remember(other(), "n.fa", data_dir=here)
        self.assertTrue(recents.database_path(here).exists())
        self.assertIsInstance(recents.connect(here), sqlite3.Connection)


class TestTheRoutes(unittest.TestCase):
    """Over real HTTP, into a database of this test's own."""

    @classmethod
    def setUpClass(cls):
        import json
        import threading
        import urllib.request
        from http.server import ThreadingHTTPServer

        from app.server import Handler

        cls.json, cls.urllib = json, urllib
        cls.dir = tempfile.mkdtemp()
        os.environ[recents.DATA_DIR_ENV] = cls.dir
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

    def get(self, path):
        with self.urllib.request.urlopen(
                f"http://127.0.0.1:{self.port}{path}", timeout=10) as reply:
            return self.json.loads(reply.read())

    def post(self, path, payload):
        request = self.urllib.request.Request(
            f"http://127.0.0.1:{self.port}{path}",
            data=self.json.dumps(payload).encode(),
            headers={"Content-Type": "application/json"},
        )
        with self.urllib.request.urlopen(request, timeout=10) as reply:
            return self.json.loads(reply.read())

    def setUp(self):
        recents.clear(data_dir=self.dir)

    def test_opening_a_file_puts_it_in_the_list(self):
        import base64

        from plasmid.io_genbank import write_genbank

        blob = write_genbank(build_demo.build()).encode()
        self.post("/api/open", {"name": "pKSAS.gb",
                                "data": base64.b64encode(blob).decode()})
        [entry] = self.get("/api/recent")["recent"]
        self.assertEqual(entry["name"], "pKSAS.gb")
        self.assertEqual(entry["source"], "file")

    def test_a_paste_goes_in_too(self):
        self.post("/api/paste/open",
                  {"text": "ACGT" * 30, "name": "pasted", "circular": False})
        [entry] = self.get("/api/recent")["recent"]
        self.assertEqual(entry["source"], "paste")

    def test_the_demo_goes_in(self):
        self.get("/api/demo")
        [entry] = self.get("/api/recent")["recent"]
        self.assertEqual(entry["source"], "demo")

    def test_an_entry_opens_and_becomes_the_current_molecule(self):
        self.get("/api/demo")
        entry = self.get("/api/recent")["recent"][0]
        opened = self.post("/api/recent/open", {"id": entry["id"]})
        self.assertEqual(opened["length"], 5500)
        self.assertIn("key", opened)

    def test_opening_from_the_list_keeps_it_one_entry(self):
        """It is the same construct. Re-stamped, not re-added."""
        self.get("/api/demo")
        entry = self.get("/api/recent")["recent"][0]
        self.post("/api/recent/open", {"id": entry["id"]})
        self.assertEqual(len(self.get("/api/recent")["recent"]), 1)

    def test_an_entry_can_be_forgotten_over_http(self):
        self.get("/api/demo")
        entry = self.get("/api/recent")["recent"][0]
        left = self.post("/api/recent/forget", {"id": entry["id"]})
        self.assertEqual(left["forgotten"], 1)
        self.assertEqual(left["recent"], [])

    def test_the_whole_list_can_be_cleared_over_http(self):
        self.get("/api/demo")
        self.post("/api/paste/open", {"text": "ACGT" * 30, "circular": False})
        left = self.post("/api/recent/forget", {"all": True})
        self.assertEqual(left["recent"], [])

    def test_forgetting_answers_with_the_list_that_is_left(self):
        """So the screen redraws from the answer rather than asking
        again and drawing whatever arrives first."""
        self.get("/api/demo")
        self.post("/api/paste/open", {"text": "ACGT" * 30, "circular": False})
        left = self.post("/api/recent/forget",
                         {"id": self.get("/api/recent")["recent"][0]["id"]})
        self.assertEqual(len(left["recent"]), 1)

    def test_the_list_is_capped_at_ten(self):
        for n in range(13):
            self.post("/api/paste/open",
                      {"text": "AC" * (n + 20), "name": f"n{n}",
                       "circular": False})
        self.assertEqual(len(self.get("/api/recent")["recent"]), 10)


class TestTheStartScreen(unittest.TestCase):
    """The list is only useful where the question "what now" is asked."""

    HTML = (ROOT / "app" / "static" / "index.html").read_text(encoding="utf-8")
    JS = (ROOT / "app" / "static" / "app.js").read_text(encoding="utf-8")
    CSS = (ROOT / "app" / "static" / "style.css").read_text(encoding="utf-8")

    def test_it_sits_on_the_screen_that_asks_what_to_open(self):
        start = self.HTML.split('id="start-screen"')[1].split("</div>")[0:40]
        self.assertIn('id="recent-block"', "".join(start))
        for part in ("recent-list", "recent-clear"):
            self.assertIn(part, self.HTML)

    def test_it_is_hidden_until_there_is_something_to_show(self):
        """A "Recent" heading over nothing is a promise unkept."""
        block = re.search(r'<section id="recent-block"[^>]*>',
                          self.HTML).group(0)
        self.assertIn("hidden", block)
        self.assertIn("block.hidden = !entries.length", self.JS)

    def test_it_is_refetched_each_time_the_screen_appears(self):
        """It is about what has been opened, and that changes while
        the program is running."""
        body = self.JS.split("function showStart()")[1].split("\n}")[0]
        self.assertIn("loadRecent()", body)

    def test_a_row_says_more_than_a_name(self):
        for part in ("bp ", "circular", "feature", "sinceWhen"):
            with self.subTest(part=part):
                self.assertIn(part, self.JS.split("function drawRecent")[1])

    def test_the_list_failing_does_not_shout(self):
        """Opening a file still works without it, so a message about
        it would be noise over the thing that matters."""
        body = self.JS.split("async function loadRecent")[1].split("\n}")[0]
        self.assertIn("block.hidden = true", body)
        self.assertNotIn("toast", body)

    def test_the_rows_are_styled(self):
        for rule in (".recent-block", ".recent-row", ".recent-name",
                     ".recent-drop"):
            with self.subTest(rule=rule):
                self.assertIn(rule, self.CSS)

    def test_it_says_where_the_list_is_kept(self):
        """Copies of what was opened are on the disk now, which the
        person opening them should be told once, where they are."""
        self.assertIn("Kept on this machine", self.HTML)


if __name__ == "__main__":
    unittest.main()
