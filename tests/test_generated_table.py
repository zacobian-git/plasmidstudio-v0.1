"""The checked-in table against the files it was generated from.

Both are in the repository now, so the claim "this file is generated,
edit the tool not the file" is checkable rather than a comment asking
to be trusted. It catches a hand-edit of the generated table, a change
to the tool that nobody regenerated after, and a source file that was
swapped for a different REBASE version.

Skipped, not failed, when either side is missing: the program is meant
to work from the checked-in table alone, and the downloads are a
convenience for rebuilding, not a dependency.
"""

import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "rebase"
TABLE = ROOT / "plasmid" / "enzymes_rebase.py"
TOOL = ROOT / "tools" / "build_enzyme_table.py"

SOURCES = {
    "bionet": DATA / "bionet.612",
    "references": DATA / "withrefm.612",
    "buffers": DATA / "msbuffmoretabs.txt",
    "star": DATA / "staract.612",
}


class TestTheTableMatchesItsSources(unittest.TestCase):

    def setUp(self):
        missing = [name for name, path in SOURCES.items()
                   if not path.exists()]
        if missing:
            self.skipTest(f"no REBASE downloads: {', '.join(missing)}")
        if not TABLE.exists():
            self.skipTest("no generated table")

    def test_regenerating_changes_nothing(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = pathlib.Path(tmp) / "regenerated.py"
            done = subprocess.run(
                [sys.executable, str(TOOL), str(SOURCES["bionet"]),
                 "--with-references", str(SOURCES["references"]),
                 "--with-buffers", str(SOURCES["buffers"]),
                 "--with-star", str(SOURCES["star"]),
                 "-o", str(out)],
                capture_output=True, text=True, cwd=ROOT, timeout=120)
            self.assertEqual(done.returncode, 0, done.stderr)
            self.assertEqual(
                out.read_text(encoding="utf-8"), TABLE.read_text(encoding="utf-8"),
                "plasmid/enzymes_rebase.py is not what the files in "
                "data/rebase produce. Either it was edited by hand, or "
                "the tool changed and it was not regenerated.")

    def test_the_documented_command_is_the_one_that_was_used(self):
        """The header tells the next person how to rebuild.

        If it names paths or flags that are not the real ones, the
        instruction is worse than none -- it looks authoritative and
        quietly produces a different table.
        """
        header = TABLE.read_text(encoding="utf-8")[:2000]
        for path in SOURCES.values():
            self.assertIn(path.name, header)
        for flag in ("--with-references", "--with-buffers", "--with-star"):
            self.assertIn(flag, header)
