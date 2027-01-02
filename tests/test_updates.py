"""Finding out that a newer PlasmidStudio exists.

The program is downloaded from a web page and installed by hand, so
nothing otherwise tells anybody that a fix has been released.  The copy
on disk keeps working, keeps being wrong in whatever way it was wrong,
and its user has no way of knowing short of remembering to go and look.

Two things this must not become.  It must not install anything: a
program that can replace its own executable is a program that can be
made to replace it with something else.  And it must not turn a check
for news into a channel -- nothing about this machine or the sequence
open in it goes out, and nothing that comes back is allowed to be
markup, an address, or a reason to run something.

Nothing here touches the network.  Every test that needs a reply hands
one in.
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

from app import update_check as uc  # noqa: E402
from app.server import Handler  # noqa: E402
from plasmid import __version__  # noqa: E402

STATIC = ROOT / "app" / "static"
HTML = (STATIC / "index.html").read_text(encoding="utf-8")
JS = (STATIC / "app.js").read_text(encoding="utf-8")
ENTRY = (ROOT / "plasmidstudio.py").read_text(encoding="utf-8")


def a_release(tag="v9.9.9", body="", assets=None, **extra):
    """A GitHub release as the API describes one."""
    return {
        "tag_name": tag,
        "name": f"PlasmidStudio {tag.lstrip('v')}",
        "body": body,
        "html_url": uc.TRUSTED_PREFIX + f"releases/tag/{tag}",
        "published_at": "2027-03-04T10:00:00Z",
        "draft": False,
        "prerelease": False,
        "assets": assets if assets is not None else [{
            "name": f"PlasmidStudio-{tag.lstrip('v')}-windows-setup.exe",
            "browser_download_url": uc.TRUSTED_PREFIX
                + f"releases/download/{tag}/PlasmidStudio-setup.exe",
            "size": 14_000_000,
        }],
        **extra,
    }


def answering(*replies):
    """A fetch that hands back each reply in turn, and records the calls."""
    calls = []

    def fetch(timeout, etag):
        calls.append({"timeout": timeout, "etag": etag})
        reply = replies[min(len(calls) - 1, len(replies) - 1)]
        if isinstance(reply, Exception):
            raise reply
        return reply

    fetch.calls = calls
    return fetch


class TestReadingAVersion(unittest.TestCase):

    def test_a_tag_is_read_as_numbers(self):
        self.assertEqual(uc.parse_version("v1.2.3"), (1, 2, 3))
        self.assertEqual(uc.parse_version("1.2.3"), (1, 2, 3))

    def test_ten_comes_after_nine(self):
        """Compared as strings, "1.10.0" sorts before "1.9.0" and every
        release after the ninth would be invisible."""
        self.assertTrue(uc.is_newer("v1.10.0", "1.9.0"))
        self.assertFalse(uc.is_newer("v1.9.0", "1.10.0"))

    def test_the_same_version_is_not_newer(self):
        self.assertFalse(uc.is_newer(f"v{__version__}", __version__))

    def test_an_older_tag_is_not_offered_as_a_downgrade(self):
        """The usual reason to see one is a release that was re-tagged."""
        self.assertFalse(uc.is_newer("v0.9.0", "1.0.0"))

    def test_a_pre_release_tag_is_not_offered(self):
        """Somebody on a stable copy should not be sent to a beta by a
        line across the top of their window."""
        self.assertIsNone(uc.parse_version("v1.1.0-rc1"))
        self.assertFalse(uc.is_newer("v1.1.0-rc1", "1.0.0"))

    def test_nonsense_is_not_newer_than_anything(self):
        for junk in ("", "latest", "v", "1.2", "../../etc/passwd"):
            self.assertFalse(uc.is_newer(junk, "1.0.0"), junk)


class TestTheReleaseNotes(unittest.TestCase):
    """What changed, as it was written on the release.  Nothing here
    decides that one line is a feature and another a fix: that is what
    the headings are for, and re-sorting somebody's own notes would
    only ever get it wrong."""

    def test_headings_and_lines_come_through_in_order(self):
        notes = uc.release_notes(
            "## What's new\n- saves its results\n- opens fragments\n"
            "\n## Fixes\n- the view stopped jumping\n")
        self.assertEqual([s["heading"] for s in notes["sections"]],
                         ["What's new", "Fixes"])
        self.assertEqual(notes["sections"][0]["items"],
                         ["saves its results", "opens fragments"])
        self.assertEqual(notes["sections"][1]["items"],
                         ["the view stopped jumping"])

    def test_a_line_with_no_heading_over_it_still_arrives(self):
        notes = uc.release_notes("Just a sentence about the release.")
        self.assertEqual(notes["sections"][0]["items"],
                         ["Just a sentence about the release."])

    def test_markdown_is_reduced_to_its_words(self):
        notes = uc.release_notes(
            "- **bold** and *italic* and `code`\n"
            "- a [link](https://example.invalid/x) in a line\n")
        self.assertEqual(notes["sections"][0]["items"],
                         ["bold and italic and code", "a link in a line"])

    def test_markup_never_survives_to_the_page(self):
        """This is a local page being handed text from a network reply.
        Arbitrary markup is not a trade worth making for bold type."""
        notes = uc.release_notes(
            "- <img src=x onerror=alert(1)> and <b>more</b>\n")
        line = notes["sections"][0]["items"][0]
        self.assertNotIn("<", line)
        self.assertNotIn(">", line)

    def test_a_fenced_block_is_left_out(self):
        """Release notes carry checksums and commands in fences, and
        neither is news."""
        notes = uc.release_notes(
            "- a real change\n```\nSHA256  deadbeef  setup.exe\n```\n")
        items = [i for s in notes["sections"] for i in s["items"]]
        self.assertEqual(items, ["a real change"])

    def test_a_long_description_is_cut_and_says_so(self):
        notes = uc.release_notes(
            "\n".join(f"- line {i}" for i in range(40)), limit=5)
        items = [i for s in notes["sections"] for i in s["items"]]
        self.assertEqual(len(items), 5)
        self.assertEqual(notes["more"], 35)

    def test_a_heading_with_nothing_under_it_is_dropped(self):
        notes = uc.release_notes("## Empty\n\n## Real\n- something\n")
        self.assertEqual([s["heading"] for s in notes["sections"]], ["Real"])

    def test_no_description_gives_no_sections(self):
        for body in ("", None, "   \n\n  "):
            self.assertEqual(uc.release_notes(body),
                             {"sections": [], "more": 0})


class TestTheCheck(unittest.TestCase):
    """With a reply handed in.  None of this opens a socket."""

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.path = Path(self.dir.name) / "update_state.json"
        self.addCleanup(self.dir.cleanup)

    def check(self, fetch, **kw):
        return uc.check(path=self.path, fetch=fetch, force=True, **kw)

    def state(self):
        return json.loads(self.path.read_text(encoding="utf-8"))

    def test_a_newer_release_is_recorded_and_reported(self):
        result = self.check(answering((a_release("v9.9.9", "- better"), "E1")))
        self.assertTrue(result["newer"])
        self.assertEqual(result["latest"], "v9.9.9")
        self.assertEqual(result["current"], __version__)
        self.assertTrue(result["download"].startswith(uc.TRUSTED_PREFIX))
        self.assertEqual(result["notes"]["sections"][0]["items"], ["better"])

    def test_the_release_that_is_running_is_not_reported_as_newer(self):
        result = self.check(answering((a_release(f"v{__version__}"), "E1")))
        self.assertFalse(result["newer"])
        self.assertEqual(result["latest"], f"v{__version__}")

    def test_a_draft_is_not_an_announcement(self):
        result = self.check(answering(
            (a_release("v9.9.9", draft=True), "E1")))
        self.assertFalse(result["newer"])
        self.assertTrue(result["error"])

    def test_a_pre_release_is_not_offered(self):
        result = self.check(answering(
            (a_release("v9.9.9", prerelease=True), "E1")))
        self.assertFalse(result["newer"])

    def test_not_modified_leaves_what_was_recorded_alone(self):
        self.check(answering((a_release("v9.9.9"), "E1")))
        result = self.check(answering(None))
        self.assertTrue(result["newer"])
        self.assertEqual(result["latest"], "v9.9.9")

    def test_the_etag_goes_back_so_nothing_is_re_sent(self):
        fetch = answering((a_release("v9.9.9"), "E1"), None)
        self.check(fetch)
        self.check(fetch)
        self.assertIsNone(fetch.calls[0]["etag"])
        self.assertEqual(fetch.calls[1]["etag"], "E1")

    def test_being_offline_does_not_look_like_being_up_to_date(self):
        """A failed check that quietly reported "you are current" would
        be worse than no check: it answers the question wrongly."""
        self.check(answering((a_release("v9.9.9"), "E1")))
        result = self.check(answering(OSError("no route to host")))
        self.assertTrue(result["newer"], "a failed check hid a real release")
        self.assertIn("could not reach", result["error"])

    def test_a_repository_with_no_release_is_a_state_not_a_fault(self):
        result = self.check(answering("none"))
        self.assertIsNone(result["latest"])
        self.assertFalse(result["newer"])
        self.assertIsNone(result["error"])

    def test_the_installer_is_found_by_name_not_by_position(self):
        """A release carries a source archive and a checksum file too,
        and handing somebody SHA256SUMS.txt as "the download" would be
        a memorable kind of wrong."""
        result = self.check(answering((a_release("v9.9.9", assets=[
            {"name": "SHA256SUMS.txt",
             "browser_download_url": uc.TRUSTED_PREFIX + "releases/a/s.txt"},
            {"name": "PlasmidStudio-9.9.9-source.zip",
             "browser_download_url": uc.TRUSTED_PREFIX + "releases/a/s.zip"},
            {"name": "PlasmidStudio-9.9.9-windows-setup.exe",
             "browser_download_url": uc.TRUSTED_PREFIX + "releases/a/s.exe"},
        ]), "E1")))
        self.assertTrue(result["download"].endswith("s.exe"))

    def test_a_download_somewhere_else_is_not_offered(self):
        """The reply names the address.  Taking it on trust is how a
        check for news becomes a way to hand somebody a file."""
        result = self.check(answering((a_release("v9.9.9", assets=[
            {"name": "setup.exe",
             "browser_download_url": "https://evil.invalid/setup.exe"},
        ]), "E1")))
        self.assertIsNone(result["download"])

    def test_a_release_page_somewhere_else_is_not_kept_either(self):
        result = self.check(answering((a_release(
            "v9.9.9", assets=[], html_url="https://evil.invalid/x"), "E1")))
        self.assertEqual(result["url"], "")

    def test_it_asks_once_a_day_and_not_once_a_launch(self):
        fetch = answering((a_release("v9.9.9"), "E1"))
        uc.check(path=self.path, fetch=fetch, force=True)
        uc.check(path=self.path, fetch=fetch)          # straight after
        self.assertEqual(len(fetch.calls), 1)

    def test_but_asking_is_always_allowed(self):
        """The interval is there so the program is not asking at every
        launch, not to stop anybody asking."""
        fetch = answering((a_release("v9.9.9"), "E1"))
        uc.check(path=self.path, fetch=fetch, force=True)
        uc.check(path=self.path, fetch=fetch, force=True)
        self.assertEqual(len(fetch.calls), 2)

    def test_offline_never_reaches_the_fetch_at_all(self):
        fetch = answering((a_release("v9.9.9"), "E1"))
        result = uc.check(path=self.path, fetch=fetch,
                          force=True, online=False)
        self.assertEqual(fetch.calls, [])
        self.assertFalse(result["newer"])

    def test_it_never_raises_whatever_comes_back(self):
        for reply in (OSError("down"), ValueError("rubbish"),
                      urllib.error.URLError("no dns")):
            with self.subTest(reply=reply):
                self.assertIsInstance(self.check(answering(reply)), dict)

    def test_a_read_only_directory_does_not_stop_the_program(self):
        result = uc.check(path=Path("/nowhere/at/all/update_state.json"),
                          fetch=answering((a_release("v9.9.9"), "E1")),
                          force=True)
        self.assertIsInstance(result, dict)

    def test_last_result_reads_a_file_and_nothing_else(self):
        self.check(answering((a_release("v9.9.9"), "E1")))
        again = uc.last_result(self.path)
        self.assertTrue(again["newer"])
        self.assertEqual(again["latest"], "v9.9.9")


class TestNothingAboutThisMachineGoesOut(unittest.TestCase):

    def test_the_request_carries_the_program_and_nothing_else(self):
        """GitHub refuses a request with no User-Agent, so there has to
        be one.  It is the name and the version."""
        self.assertEqual(uc.USER_AGENT, f"PlasmidStudio/{__version__}")
        for leak in (os.environ.get("USERNAME", "\0zz"), "@", "mailto"):
            self.assertNotIn(leak.lower(), uc.USER_AGENT.lower())

    def test_the_address_it_asks_is_fixed_and_public(self):
        self.assertTrue(uc.SOURCE_URL.startswith("https://api.github.com/"))
        self.assertIn("releases/latest", uc.SOURCE_URL)

    def test_it_cannot_reach_an_open_sequence_to_send_it(self):
        """Checked against what the module imports rather than against
        its prose, which is free to use the words.  It can only send
        what it can reach, and what it can reach is a version number
        and a directory to write a note in."""
        import ast

        source = (ROOT / "app" / "update_check.py").read_text(encoding="utf-8")
        imported = set()
        for node in ast.walk(ast.parse(source)):
            if isinstance(node, ast.Import):
                imported |= {a.name for a in node.names}
            elif isinstance(node, ast.ImportFrom):
                imported.add(node.module or "")
        self.assertEqual(
            imported - {"__future__", "datetime", "json", "pathlib", "re",
                        "threading",
                        "urllib.error", "urllib.request", "typing",
                        "webbrowser"},
            {"app", "plasmid"},
            "this module can reach further than a version number")
        # And it never asks the server which molecule is open.
        for name in ast.walk(ast.parse(source)):
            if isinstance(name, ast.Name):
                self.assertNotEqual(name.id, "SESSION")

    def test_what_it_sends_is_written_down_where_a_user_will_look(self):
        """A program that phones out and does not say so in its own
        help is one nobody can check."""
        topic = re.search(
            r'<section class="help-topic" id="help-updates".*?</section>',
            HTML, re.S)
        self.assertIsNotNone(topic, "the guide says nothing about this")
        text = topic[0]
        self.assertIn("--no-update-check", text)
        self.assertIn("nothing about this machine", text.lower())


class TestOpeningTheReleasePage(unittest.TestCase):
    """A download button is an outward-facing action."""

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.path = Path(self.dir.name) / "update_state.json"
        self.addCleanup(self.dir.cleanup)
        self.opened = []
        import webbrowser

        real = webbrowser.open
        webbrowser.open = lambda url, *a, **k: self.opened.append(url)
        self.addCleanup(lambda: setattr(webbrowser, "open", real))

    def write(self, **state):
        self.path.write_text(json.dumps(state), encoding="utf-8")

    def test_it_opens_what_the_check_recorded(self):
        self.write(download=uc.TRUSTED_PREFIX + "releases/download/v2/a.exe")
        uc.open_release(self.path)
        self.assertEqual(self.opened,
                         [uc.TRUSTED_PREFIX + "releases/download/v2/a.exe"])

    def test_it_falls_back_to_the_release_page(self):
        self.write(url=uc.TRUSTED_PREFIX + "releases/tag/v2")
        uc.open_release(self.path)
        self.assertEqual(self.opened, [uc.TRUSTED_PREFIX + "releases/tag/v2"])

    def test_it_refuses_an_address_that_is_not_this_project_s(self):
        """Loopback is shared by everyone logged in to the machine.  A
        route that opens whatever it finds is a launcher for all of
        them."""
        self.write(download="https://evil.invalid/x.exe")
        with self.assertRaises(ValueError):
            uc.open_release(self.path)
        self.assertEqual(self.opened, [])

    def test_it_refuses_a_file_url(self):
        self.write(download="file:///C:/Windows/System32/cmd.exe")
        with self.assertRaises(ValueError):
            uc.open_release(self.path)
        self.assertEqual(self.opened, [])

    def test_it_refuses_when_nothing_has_been_found_yet(self):
        self.write()
        with self.assertRaises(ValueError):
            uc.open_release(self.path)


class TestDismissing(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.path = Path(self.dir.name) / "update_state.json"
        self.addCleanup(self.dir.cleanup)
        uc.check(path=self.path, force=True,
                 fetch=answering((a_release("v9.9.9"), "E1")))

    def test_it_is_remembered(self):
        uc.dismiss("v9.9.9", self.path)
        self.assertEqual(uc.last_result(self.path)["dismissed"], "v9.9.9")

    def test_it_is_per_version_not_once_and_for_all(self):
        """Somebody not ready for this release still wants to hear
        about the one after it."""
        uc.dismiss("v9.9.9", self.path)
        uc.check(path=self.path, force=True,
                 fetch=answering((a_release("v9.9.10"), "E2")))
        after = uc.last_result(self.path)
        self.assertEqual(after["latest"], "v9.9.10")
        self.assertNotEqual(after["dismissed"], after["latest"])

    def test_it_does_not_throw_the_release_away(self):
        """Help still asks on demand and About still says what is out
        there; only the line across the top goes."""
        uc.dismiss("v9.9.9", self.path)
        after = uc.last_result(self.path)
        self.assertTrue(after["newer"])
        self.assertEqual(after["latest"], "v9.9.9")


class TestTheRoutes(unittest.TestCase):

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

    def get(self, path):
        with urllib.request.urlopen(
                f"http://127.0.0.1:{self.port}{path}", timeout=10) as reply:
            return reply.status, json.loads(reply.read().decode("utf-8"))

    def post(self, path, payload):
        request = urllib.request.Request(
            f"http://127.0.0.1:{self.port}{path}",
            data=json.dumps(payload).encode(),
            headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(request, timeout=10) as reply:
            return reply.status, json.loads(reply.read().decode("utf-8"))

    def test_the_page_can_ask_what_the_check_found(self):
        status, data = self.get("/api/update")
        self.assertEqual(status, 200)
        self.assertEqual(data["current"], __version__)
        for key in ("latest", "newer", "notes", "dismissed"):
            self.assertIn(key, data)

    def test_asking_never_goes_to_the_network(self):
        """The page asks for this on every start.  A start that waited
        on GitHub would be a start that needs GitHub."""
        asked = []
        real = uc._fetch
        uc._fetch = lambda *a, **k: asked.append(a) or None
        self.addCleanup(lambda: setattr(uc, "_fetch", real))
        self.get("/api/update")
        self.assertEqual(asked, [])

    def test_opening_a_page_that_is_not_there_is_refused(self):
        real = uc.open_release
        uc.open_release = lambda *a, **k: (_ for _ in ()).throw(
            ValueError("there is no release to open"))
        self.addCleanup(lambda: setattr(uc, "open_release", real))
        with self.assertRaises(urllib.error.HTTPError) as caught:
            self.post("/api/update/open", {})
        self.assertEqual(caught.exception.code, 400)

    def test_the_page_cannot_name_the_address_to_open(self):
        """The body is read and thrown away; the address comes from the
        server's own state."""
        route = re.search(r'if route == "/api/update/open":.*?\n\n',
                          (ROOT / "app" / "server.py").read_text(
                              encoding="utf-8"), re.S)[0]
        self.assertIn("open_release()", route)
        self.assertNotIn("payload", route)


class TestThePageSaysSo(unittest.TestCase):

    def test_there_is_a_line_across_the_top_rather_than_a_dialog(self):
        """This is news, not a question.  A dialog in the way of the
        thing you opened the program to do is how people learn to
        dismiss updates without reading them."""
        self.assertIn('id="update-bar"', HTML)
        bar = re.search(r'<div id="update-bar".*?</div>', HTML, re.S)[0]
        for button in ("update-what", "update-get", "update-later"):
            self.assertIn(button, bar)

    def test_it_starts_hidden(self):
        self.assertRegex(HTML, r'<div id="update-bar"[^>]*\shidden')

    def test_the_check_says_it_is_checking_the_source(self):
        """Where the question goes is in the guide, under a heading
        about what leaves the machine.  As the word for "working on
        it" it is noise: nobody waiting on a version number needs the
        host named at them."""
        body = JS[JS.index("async function askAboutRelease("):]
        body = body[:body.index("\n}\n")]
        self.assertIn("Checking source", body)
        self.assertNotIn("GitHub", body)

    def test_what_changed_can_be_read_before_downloading(self):
        self.assertIn('id="update-dialog"', HTML)
        self.assertIn('id="up-notes"', HTML)

    def test_the_notes_are_built_as_elements_not_as_markup(self):
        """Every line of this came down a wire."""
        body = JS[JS.index("function showRelease("):]
        body = body[:body.index("\n/**")]
        self.assertIn("createElement", body)
        self.assertNotIn("innerHTML =", body.replace("box.innerHTML = '';", ""))

    def test_help_can_ask_on_demand(self):
        self.assertIn('id="mi-help-update"', HTML)
        self.assertIn("askAboutRelease", JS)

    def test_about_says_whether_this_copy_is_the_newest(self):
        self.assertIn("'Updates'", JS)

    def test_the_page_never_waits_on_it_to_draw_itself(self):
        at = JS.index("loadRelease();")
        self.assertNotIn("await loadRelease", JS[max(0, at - 20):at + 20])

    def test_put_away_means_this_version_only(self):
        body = JS[JS.index("function renderRelease("):]
        body = body[:body.index("\n/**")]
        self.assertIn("release.dismissed !== release.latest", body)


class TestTheNotesThisReleaseWillCarry(unittest.TestCase):
    """The release body is not a changelog kept for tidiness: the
    program downloads it and draws it in the What's new dialog.  A
    release whose notes do not survive that trip ships a blank
    dialog to everyone who is offered it."""

    NOTES = ROOT / "packaging" / "release-notes.md"
    WORKFLOW = ROOT / ".github" / "workflows" / "release.yml"

    def body(self):
        """What the release page will hold: the notes file without
        its editing comment, plus the standing part the workflow
        appends."""
        text = self.NOTES.read_text(encoding="utf-8")
        if text.lstrip().startswith("<!--"):
            text = text[text.index("-->") + 3:]
        run = self.WORKFLOW.read_text(encoding="utf-8")
        standing = run[run.index("<<'STANDING'") + len("<<'STANDING'"):]
        standing = standing[:standing.index("STANDING\n")]
        standing = "\n".join(line[10:] for line in standing.splitlines())
        return text.strip() + "\n" + standing

    def test_there_are_notes_for_this_release(self):
        self.assertTrue(self.NOTES.exists())
        self.assertIn("##", self.NOTES.read_text(encoding="utf-8"))

    def test_the_dialog_can_draw_every_line_of_them(self):
        notes = uc.release_notes(self.body())
        self.assertEqual(notes["more"], 0,
                         "the dialog shows at most "
                         f"{uc.NOTE_LIMIT} lines; the rest are a "
                         "count on the release page")
        self.assertTrue(notes["sections"])

    def test_every_line_sits_under_a_heading(self):
        """Lines are filed under the heading above them, so a loose
        paragraph at the end arrives as more of whatever came last."""
        for section in uc.release_notes(self.body())["sections"]:
            self.assertTrue(section["heading"], section["items"][:1])

    def test_the_standing_part_is_its_own_section(self):
        headings = [s["heading"]
                    for s in uc.release_notes(self.body())["sections"]]
        self.assertIn("About these builds", headings)

    def test_the_workflow_reads_the_file_rather_than_holding_the_text(self):
        run = self.WORKFLOW.read_text(encoding="utf-8")
        self.assertIn("packaging/release-notes.md", run)
        self.assertIn("--notes-file notes.md", run)
        # It cannot read a file it has not checked out.
        release = run[run.index("  release:"):]
        self.assertIn("actions/checkout", release[:release.index("Checksums")])


class TestTheCommandLine(unittest.TestCase):

    def test_it_can_be_turned_off(self):
        from plasmidstudio import build_parser

        args = build_parser().parse_args(["--no-update-check"])
        self.assertTrue(args.no_update_check)

    def test_the_interval_can_be_set_and_ignored(self):
        from plasmidstudio import build_parser

        args = build_parser().parse_args(
            ["--update-interval", "7", "--update-check-now"])
        self.assertEqual(args.update_interval, 7.0)
        self.assertTrue(args.update_check_now)

    def test_the_default_is_once_a_day(self):
        from plasmidstudio import build_parser

        self.assertEqual(build_parser().parse_args([]).update_interval, 1.0)
        self.assertFalse(build_parser().parse_args([]).no_update_check)

    def test_the_flag_actually_stops_it(self):
        self.assertIn("if not args.no_update_check:", ENTRY)

    def test_the_entry_point_says_what_leaves_the_machine(self):
        opened = ENTRY.index('"""')
        head = ENTRY[opened:ENTRY.index('"""', opened + 3)]
        self.assertIn("--no-update-check", head)
        self.assertIn("installs nothing", head)

    def test_it_does_not_hold_the_window_back(self):
        self.assertIn("def start_background(",
                      (ROOT / "app" / "update_check.py").read_text(
                          encoding="utf-8"))
        self.assertIn("daemon=True",
                      (ROOT / "app" / "update_check.py").read_text(
                          encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
