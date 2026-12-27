"""The optional REBASE-generated table, and the code that loads it.

The generated file is not in version control, so most of these tests are
written to pass either way: they check the *contract* -- the engine works
without it, works with it, and never lets it override a hand-checked
entry -- rather than assuming it is there.  Tests that need real data
skip when it is absent, and say so.
"""

from __future__ import annotations

import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid import enzymes  # noqa: E402
from plasmid.digest import digest, find_sites  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402

# A small bionet file, written here rather than downloaded, so the
# generator is tested without shipping REBASE data.  The shapes matter:
# a plain prototype, an isoschizomer naming its prototype, and a Type IIS
# enzyme written as two lines, one per strand.
SAMPLE = """\x20
REBASE version 999                                              bionet.999
\x20
Rich Roberts                                                    Jan 1 2099
\x20
EcoRI                             G^AATTC
SmaI                              CCC^GGG
XmaI (SmaI)                       C^CCGGG
Eco31I                            GGTCTCN^
Eco31I                            ^NNNNNGAGACC
BsaI (Eco31I)                     GGTCTCN^
BsaI (Eco31I)                     ^NNNNNGAGACC
"""


class TestTheEngineWorksWithoutIt(unittest.TestCase):
    """The generated table is an addition, never a dependency."""

    def test_the_builtin_table_is_always_there(self):
        self.assertGreaterEqual(len(enzymes.ENZYMES), 71)
        self.assertIn("EcoRI", enzymes.ENZYMES)

    def test_all_enzymes_returns_at_least_the_builtin_set(self):
        every = enzymes.all_enzymes()
        for name in enzymes.ENZYMES:
            self.assertIn(name, every)

    def test_a_broken_generated_file_costs_the_extras_not_the_program(self):
        """Caught by `except Exception`, not a path check, on purpose."""
        self.assertIsInstance(enzymes.expanded_available(), bool)
        self.assertIsInstance(enzymes.expanded_source(), str)

    def test_common_set_is_unaffected_either_way(self):
        common = enzymes.common_set()
        self.assertTrue(common)
        for e in common:
            self.assertIs(e, enzymes.ENZYMES[e.name])


class TestTheGenerator(unittest.TestCase):
    """Run the script on a file written here, not on a download."""

    def build(self, *extra: str) -> tuple[str, dict]:
        with tempfile.TemporaryDirectory() as tmp:
            src = pathlib.Path(tmp) / "bionet.999"
            src.write_text(SAMPLE)
            out = pathlib.Path(tmp) / "generated.py"
            proc = subprocess.run(
                [sys.executable, "-I", str(ROOT / "tools" / "build_enzyme_table.py"),
                 str(src), "-o", str(out), *extra],
                capture_output=True, text=True, cwd=ROOT)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            text = out.read_text()
        # Execute it with a stub Enzyme so the test does not depend on the
        # package's import machinery for a file written to a temp dir.
        from plasmid.enzymes import Enzyme
        ns: dict = {"Enzyme": Enzyme}
        exec(text.replace("from .enzymes import Enzyme", ""), ns)
        return proc.stdout, ns["REBASE_ENZYMES"]

    def test_it_records_which_release_it_came_from(self):
        stdout, table = self.build()
        self.assertIn("REBASE 999", stdout)
        self.assertIn("Jan 1 2099", stdout)

    def test_a_plain_prototype_is_read(self):
        _, table = self.build()
        e = table["EcoRI"]
        self.assertEqual((e.site, e.cut_top, e.cut_bottom), ("GAATTC", 1, 5))

    def test_a_type_iis_enzymes_two_lines_are_combined(self):
        """Keyed by name, the second line used to overwrite the first."""
        _, table = self.build()
        e = table["Eco31I"]
        self.assertEqual(e.site, "GGTCTC")
        self.assertEqual(e.cut_top, 7)
        self.assertEqual(e.cut_bottom, 11)

    def test_isoschizomers_with_different_cuts_stay_different(self):
        """XmaI and SmaI share a site and do not share a cut."""
        _, table = self.build()
        self.assertEqual(table["SmaI"].cut_top, 3)
        self.assertEqual(table["SmaI"].cut_bottom, 3)
        self.assertEqual(table["XmaI"].cut_top, 1)
        self.assertEqual(table["XmaI"].cut_bottom, 5)

    def test_the_names_labs_type_survive(self):
        """The whole reason the built-in names are kept: BsaI, not Eco31I."""
        _, table = self.build()
        self.assertIn("BsaI", table)
        self.assertIn("Eco31I", table)

    def test_prototypes_only_drops_them_as_documented(self):
        _, table = self.build("--prototypes-only")
        self.assertIn("Eco31I", table)
        self.assertNotIn("BsaI", table)

    def test_keep_adds_a_name_by_hand(self):
        _, table = self.build("--prototypes-only", "--keep", "BsaI")
        self.assertIn("BsaI", table)

    def test_siblings_are_recorded_both_ways(self):
        _, table = self.build()
        self.assertIn("XmaI", table["SmaI"].isoschizomers)
        self.assertIn("SmaI", table["XmaI"].isoschizomers)

    def test_an_enzyme_is_not_its_own_isoschizomer(self):
        _, table = self.build()
        for name, e in table.items():
            self.assertNotIn(name, e.isoschizomers)

    def test_every_generated_entry_is_marked_verified(self):
        """Read from REBASE rather than typed: a stronger claim, stated."""
        _, table = self.build()
        for e in table.values():
            self.assertTrue(e.verified)

    def test_a_file_that_is_not_bionet_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            src = pathlib.Path(tmp) / "wrong.txt"
            src.write_text("this is not a REBASE file\nnor is this\n")
            proc = subprocess.run(
                [sys.executable, "-I", str(ROOT / "tools" / "build_enzyme_table.py"),
                 str(src), "-o", str(pathlib.Path(tmp) / "out.py")],
                capture_output=True, text=True, cwd=ROOT)
            self.assertEqual(proc.returncode, 2)
            self.assertIn("no enzyme lines found", proc.stderr)


@unittest.skipUnless(enzymes.expanded_available(),
                     "no generated table; run tools/build_enzyme_table.py")
class TestTheRealGeneratedTable(unittest.TestCase):
    """Only runs where someone has supplied their own REBASE file."""

    def test_it_agrees_with_every_hand_checked_entry(self):
        """Two independent paths to the same three numbers."""
        from plasmid.enzymes_rebase import REBASE_ENZYMES

        for name, built_in in enzymes.ENZYMES.items():
            generated = REBASE_ENZYMES.get(name)
            if generated is None:
                continue
            with self.subTest(enzyme=name):
                self.assertEqual(
                    (generated.site, generated.cut_top, generated.cut_bottom),
                    (built_in.site, built_in.cut_top, built_in.cut_bottom))

    def test_a_hand_curated_entry_is_never_replaced(self):
        every = enzymes.all_enzymes()
        for name, e in enzymes.ENZYMES.items():
            self.assertIs(every[name], e)

    def test_the_golden_gate_names_are_present(self):
        every = enzymes.all_enzymes()
        for name in ("BsaI", "BsmBI", "BbsI", "SapI", "Esp3I"):
            self.assertIn(name, every)

    def test_a_digest_with_the_whole_table_is_coherent(self):
        mol = DnaSeq("ACGT" * 1500, circular=True, name="p")
        every = list(enzymes.all_enzymes().values())
        fragments = digest(mol, every)
        self.assertEqual(sum(f.length for f in fragments), len(mol))
        for site in find_sites(mol, every):
            self.assertTrue(0 <= site.start < len(mol))


if __name__ == "__main__":
    unittest.main()
