"""Tests for the startup enzyme-table check.

Not one of these touches the network: the fetch is injected.  A test that
reaches rebase.neb.com would be slow, would fail on a train, and would be
testing NEB's uptime rather than this code.

The cases that matter are the ones where getting it wrong is quiet.  A
download that fails must leave the good reference in place; a download
that succeeds but is an error page must be refused; and a real
disagreement between REBASE and the curated table must be recorded rather
than smoothed over.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
import urllib.error
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from app import rebase_check  # noqa: E402
from plasmid.enzymes import ENZYMES  # noqa: E402

HEADER = """
REBASE version 999                                              bionet.999

Rich Roberts                                                    Nov 30 2026

"""


def reference_text(overrides: dict[str, str] | None = None) -> str:
    """A synthetic bionet file covering the whole built-in table.

    Built from the table itself, so by construction it agrees -- which is
    what makes a single deliberate override a clean test of disagreement.
    """
    overrides = overrides or {}
    lines = [HEADER]
    for name, enz in sorted(ENZYMES.items()):
        if name in overrides:
            lines.append(f"{name}    {overrides[name]}")
            continue
        site = enz.site.upper()
        if 0 <= enz.cut_top <= len(site) and 0 <= enz.cut_bottom <= len(site):
            spec = site[:enz.cut_top] + "^" + site[enz.cut_top:]
            if enz.cut_bottom != len(site) - enz.cut_top:
                spec = f"{site}({enz.cut_top - len(site)}/{enz.cut_bottom - len(site)})"
        else:
            spec = f"{site}({enz.cut_top - len(site)}/{enz.cut_bottom - len(site)})"
        lines.append(f"{name}    {spec}")
    # Pad to clear the "is this really a REBASE file" floor.
    for i in range(rebase_check.MIN_ENTRIES + 50):
        lines.append(f"Zz{i}I    GGATCC")
    return "\n".join(lines) + "\n"


class TestParsing(unittest.TestCase):
    def test_version_and_date_come_off_the_header(self):
        text = reference_text()
        self.assertEqual(rebase_check.version_of(text), "999")
        self.assertEqual(rebase_check.dated(text), "Nov 30 2026")

    def test_an_unmarked_file_reports_an_unknown_version(self):
        self.assertEqual(rebase_check.version_of("EcoRI  G^AATTC"), "unknown")

    def test_a_short_reference_is_refused_not_believed(self):
        """Three enzymes agreeing is not evidence that the table is right."""
        with self.assertRaises(ValueError):
            rebase_check.validate_text(HEADER + "EcoRI    G^AATTC\n")


class TestCheck(unittest.TestCase):
    def setUp(self) -> None:
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)

    def state(self) -> dict:
        return json.loads((self.dir / "check_state.json").read_text(encoding="utf-8"))

    def log(self) -> str:
        path = self.dir / "validation.log"
        return path.read_text(encoding="utf-8") if path.exists() else ""

    # -- offline ------------------------------------------------------

    def test_with_no_cache_and_no_network_it_reports_rather_than_raises(self):
        result = rebase_check.check(online=False, data_dir=self.dir)
        self.assertFalse(result["validated"])
        self.assertFalse(result["checked_online"])

    def test_a_cached_file_is_validated_every_run_without_the_network(self):
        (self.dir / "link_bionet").write_text(reference_text(), encoding="utf-8")
        result = rebase_check.check(online=False, data_dir=self.dir)
        self.assertTrue(result["validated"])
        self.assertFalse(result["checked_online"])
        self.assertTrue(result["ok"], result.get("disagree"))
        self.assertEqual(result["agree"], len(ENZYMES))
        self.assertIn("REBASE 999", self.log())

    def test_a_disagreement_is_recorded_not_smoothed_over(self):
        text = reference_text({"EcoRI": "G^AATTT"})
        (self.dir / "link_bionet").write_text(text, encoding="utf-8")
        result = rebase_check.check(online=False, data_dir=self.dir)
        self.assertFalse(result["ok"])
        self.assertTrue(any("EcoRI" in line for line in result["disagree"]))
        self.assertIn("DISAGREE", self.log())
        self.assertIn("DISAGREE", rebase_check.summary(result))

    # -- updating -----------------------------------------------------

    def test_a_new_release_is_downloaded_and_validated(self):
        text = reference_text()
        calls = []

        def fetch(timeout, etag, last_modified):
            calls.append((etag, last_modified))
            return text, {"etag": '"abc"', "last_modified": "Mon, 30 Nov 2026 20:12:43 GMT"}

        result = rebase_check.check(data_dir=self.dir, fetch=fetch)
        self.assertEqual(calls, [(None, None)])      # nothing cached to quote
        self.assertTrue(result["downloaded"])
        self.assertTrue(result["ok"])
        self.assertEqual((self.dir / "link_bionet").read_text(encoding="utf-8"), text)
        self.assertEqual(self.state()["etag"], '"abc"')

    def test_the_next_check_quotes_the_etag_and_accepts_not_modified(self):
        (self.dir / "link_bionet").write_text(reference_text(), encoding="utf-8")
        (self.dir / "check_state.json").write_text(json.dumps({"etag": '"abc"'}))
        seen = []

        def fetch(timeout, etag, last_modified):
            seen.append(etag)
            return None                              # 304

        result = rebase_check.check(data_dir=self.dir, fetch=fetch)
        self.assertEqual(seen, ['"abc"'])
        self.assertTrue(result["up_to_date"])
        self.assertFalse(result["downloaded"])
        self.assertTrue(result["validated"])         # still validated locally

    def test_an_error_page_served_with_status_200_is_refused(self):
        """The failure that would otherwise destroy the reference."""
        good = reference_text()
        (self.dir / "link_bionet").write_text(good, encoding="utf-8")

        def fetch(timeout, etag, last_modified):
            return "<html><body>Service unavailable</body></html>", {}

        result = rebase_check.check(data_dir=self.dir, fetch=fetch)
        self.assertIn("rejected", result["error"])
        self.assertEqual((self.dir / "link_bionet").read_text(encoding="utf-8"), good)
        self.assertTrue(result["ok"])                # the cached verdict stands

    def test_a_network_failure_leaves_the_cache_and_does_not_raise(self):
        good = reference_text()
        (self.dir / "link_bionet").write_text(good, encoding="utf-8")

        def fetch(timeout, etag, last_modified):
            raise urllib.error.URLError("no route to host")

        result = rebase_check.check(data_dir=self.dir, fetch=fetch)
        self.assertIn("could not reach REBASE", result["error"])
        self.assertTrue(result["validated"])
        self.assertTrue(result["ok"])
        self.assertEqual((self.dir / "link_bionet").read_text(encoding="utf-8"), good)

    def test_the_interval_is_respected_and_force_overrides_it(self):
        (self.dir / "link_bionet").write_text(reference_text(), encoding="utf-8")
        (self.dir / "check_state.json").write_text(
            json.dumps({"last_checked": rebase_check._now()}))
        calls = []

        def fetch(timeout, etag, last_modified):
            calls.append(1)
            return None

        rebase_check.check(data_dir=self.dir, fetch=fetch, max_age_days=7)
        self.assertEqual(calls, [], "checked online before the interval elapsed")

        rebase_check.check(data_dir=self.dir, fetch=fetch, max_age_days=7, force=True)
        self.assertEqual(len(calls), 1, "--rebase-check-now did not force a check")

    def test_offline_never_calls_out_even_when_due(self):
        def fetch(*_args):
            raise AssertionError("went to the network with online=False")

        rebase_check.check(online=False, data_dir=self.dir, fetch=fetch, force=True)

    # -- plumbing -----------------------------------------------------

    def test_background_run_reports_one_line_and_does_not_raise(self):
        (self.dir / "link_bionet").write_text(reference_text(), encoding="utf-8")
        lines: list[str] = []
        thread = rebase_check.start_background(
            report=lines.append, online=False, data_dir=self.dir)
        thread.join(timeout=20)
        self.assertFalse(thread.is_alive())
        self.assertEqual(len(lines), 1)
        self.assertIn("REBASE 999", lines[0])
        self.assertIn(str(len(ENZYMES)), lines[0])


class TestLauncherWiring(unittest.TestCase):
    """The flags parse, and the defaults are the ones documented."""

    def parse(self, *argv):
        import plasmidstudio
        return plasmidstudio.build_parser().parse_args(list(argv))

    def test_the_check_is_on_by_default_once_a_day_and_online(self):
        args = self.parse()
        self.assertFalse(args.no_rebase_check)
        self.assertFalse(args.rebase_offline)
        self.assertFalse(args.rebase_check_now)
        self.assertEqual(args.rebase_interval, 1.0)

    def test_each_opt_out_is_reachable_from_the_command_line(self):
        self.assertTrue(self.parse("--no-rebase-check").no_rebase_check)
        self.assertTrue(self.parse("--rebase-offline").rebase_offline)
        self.assertTrue(self.parse("--rebase-check-now").rebase_check_now)
        self.assertEqual(self.parse("--rebase-interval", "7").rebase_interval, 7.0)

    def test_a_bad_port_is_refused_before_anything_binds(self):
        import contextlib
        import io
        import plasmidstudio
        for bad in ("-1", "0", "99999"):
            with contextlib.redirect_stderr(io.StringIO()) as noise:
                with self.assertRaises(SystemExit):
                    plasmidstudio.build_parser().parse_args(["--port", bad])
            self.assertIn("between 1 and 65535", noise.getvalue())

    def test_main_starts_the_check_unless_told_not_to(self):
        """The opt-out must stop the check being started, not merely hide it."""
        import app.rebase_check as rc
        import app.server as server
        import plasmidstudio

        started: list[dict] = []
        served: list[dict] = []
        real_check, real_serve = rc.start_background, server.serve
        rc.start_background = lambda **kw: started.append(kw)
        server.serve = lambda **kw: served.append(kw)
        try:
            plasmidstudio.main(["--rebase-offline", "--no-browser"])
            self.assertEqual(len(started), 1)
            self.assertIs(started[0]["online"], False)
            self.assertEqual(len(served), 1, "the server was not started")

            started.clear()
            plasmidstudio.main(["--no-rebase-check", "--no-browser"])
            self.assertEqual(started, [], "--no-rebase-check still ran the check")

            started.clear()
            plasmidstudio.main(["--rebase-check-now", "--rebase-interval", "9",
                                "--no-browser"])
            self.assertIs(started[0]["force"], True)
            self.assertEqual(started[0]["max_age_days"], 9.0)
            self.assertIs(started[0]["online"], True)
        finally:
            rc.start_background, server.serve = real_check, real_serve


if __name__ == "__main__":
    unittest.main()
