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
            text = out.read_text(encoding="utf-8")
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

    def test_a_hand_curated_entry_is_never_contradicted(self):
        """The merge is field by field, not record by record.

        "The built-in wins" taken wholesale also threw away the fields
        the built-in has nothing to say about. With commercial
        availability loaded, that marked EcoRI, BamHI and NotI as not
        for sale -- false, and worse than silence, since they are among
        the most widely sold enzymes there are. So: everything the
        curated entry states is kept exactly, and only the blanks are
        filled.
        """
        every = enzymes.all_enzymes()
        for name, curated in enzymes.ENZYMES.items():
            with self.subTest(enzyme=name):
                merged = every[name]
                self.assertEqual(merged.site, curated.site)
                self.assertEqual(merged.cut_top, curated.cut_top)
                self.assertEqual(merged.cut_bottom, curated.cut_bottom)
                # blocked_by is pooled, not preferred: understating
                # what blocks an enzyme is the dangerous direction, and
                # neither source is complete.
                self.assertLessEqual(set(curated.blocked_by),
                                     set(merged.blocked_by))
                self.assertEqual(merged.supplier_note, curated.supplier_note)
                if curated.isoschizomers:
                    self.assertEqual(merged.isoschizomers,
                                     curated.isoschizomers)

    def test_every_field_is_accounted_for_in_the_merge(self):
        """A field added later must not fall out of the merge.

        It has twice: the curated entry, which has nothing to say about
        availability or about reaction conditions, silently erased the
        generated entry's answer, because the merge named its fields by
        hand and nobody updated the list. The rule is derived from the
        dataclass now, and this test is what says so -- if a new field
        is neither an identity field nor an annotation, there is no
        third case for it to fall into.
        """
        import dataclasses

        every = {f.name for f in dataclasses.fields(enzymes.Enzyme)}
        annotations = every - enzymes.IDENTITY_FIELDS
        self.assertTrue(enzymes.IDENTITY_FIELDS <= every)
        self.assertTrue(enzymes.UNION_FIELDS <= annotations)
        self.assertEqual(annotations | enzymes.IDENTITY_FIELDS, every)

    def test_an_annotation_only_the_generated_table_has_survives(self):
        """The whole point of the field-wise merge, stated as a test."""
        every = enzymes.all_enzymes()
        if not any(e.buffers for e in enzymes._REBASE.values()):
            self.skipTest("table built without --with-buffers")
        kept = [n for n in enzymes.ENZYMES if every[n].buffers]
        self.assertTrue(kept, "every curated entry lost its buffer data")

    def test_the_blanks_in_a_curated_entry_get_filled(self):
        """The built-in table carries no supplier or organism at all."""
        every = enzymes.all_enzymes()
        if not any(e.suppliers for e in enzymes._REBASE.values()):
            self.skipTest("table built without --with-references")
        filled = [n for n in enzymes.ENZYMES if every[n].available]
        self.assertTrue(filled, "no curated enzyme picked up a supplier")
        # The curated set is the practical one: you can buy all of it.
        self.assertEqual(len(filled), len(enzymes.ENZYMES))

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


WITHREFM = """\
REBASE version 612                                            withrefm.612

<1>AatII
<2>AspJI,Ppu1253I,ZraI
<3>GACGT^C
<4>2(6)
<5>Acetobacter aceti IFO 3281
<6>IFO 3281
<7>BINRVZ
<8>Someone, A., (1991) J. Made Up, vol. 1, pp. 1-2.
Another, B., Unpublished observations.

<1>AbaUMB2I
<2>
<3>YCCGSS
<4>
<5>Acinetobacter baumannii UMB2
<6>N. Person
<7>
<8>Third, C., Unpublished observations.
"""

WITHREF = """\
REBASE version 612                                             withref.612

<1>AatII
<2>
<3>Acetobacter aceti IFO 3281
<4>IFO 3281
<5>GACGT^C
<6>2(6)
<7>BINRVZ
<8>Someone, A., (1991) J. Made Up, vol. 1, pp. 1-2.
"""


from tools import build_enzyme_table  # noqa: E402


STARACT = """
Enzymes exhibiting star activity

<1>enzyme name
<2>prototype
<3>recognition sequence
<4>commercial suppliers
<5>references related to star activity
<>

<1>EcoRI
<2>EcoRI
<3>G^AATTC
<4>BN
<5>Polisky, B., Greene, P., Garfin, D.E., Unpublished observations.
<>

<1>AgeI
<2>AgeI
<3>A^CCGGT
<4>JNRSVZ
<5>Wei, H., Therrien, C., Unpublished observations.
<>
"""


class TestTheStarActivityFile(unittest.TestCase):

    def test_the_format_description_is_not_read_as_an_enzyme(self):
        """The file documents its fields using the same <1> marker.

        A reader that just collects every <1> line picks up the string
        "enzyme name" and files it next to EcoRI.
        """
        names = build_enzyme_table.read_star_file(STARACT)
        self.assertEqual(names, {"EcoRI", "AgeI"})
        self.assertNotIn("enzyme name", names)

    def test_a_file_that_is_not_staract_yields_nothing(self):
        self.assertEqual(
            build_enzyme_table.read_star_file("no records here"), set())

    def test_only_names_are_kept(self):
        """Deliberately: absence from the list carries no information,
        so there is nothing to weigh up per enzyme -- it either was
        observed or it was not looked at."""
        names = build_enzyme_table.read_star_file(STARACT)
        self.assertTrue(all(isinstance(n, str) for n in names))


class TestTheReferenceFormats(unittest.TestCase):
    """Two layouts, and nothing inside a record says which you have.

    withrefm puts the full isoschizomer list in <2> and moves the
    recognition sequence up to <3>; withref keeps the prototype in <2>
    and the sequence in <5>. Parsing one with the other's numbering
    puts an organism name where a DNA sequence belongs and fails
    quietly -- the table builds, and every site in it is wrong.
    """

    def test_the_layouts_are_told_apart(self):
        self.assertEqual(build_enzyme_table.detect_layout(WITHREFM),
                         "withrefm")
        self.assertEqual(build_enzyme_table.detect_layout(WITHREF),
                         "withref")

    def test_both_layouts_give_the_same_answer(self):
        """The same enzyme, read from either file, agrees."""
        m = build_enzyme_table.read_reference_file(WITHREFM)["AatII"]
        r = build_enzyme_table.read_reference_file(WITHREF)["AatII"]
        for key in ("organism", "suppliers", "methylation"):
            with self.subTest(field=key):
                self.assertEqual(m[key], r[key])

    def test_the_organism_is_not_mistaken_for_a_sequence(self):
        found = build_enzyme_table.read_reference_file(WITHREFM)["AatII"]
        self.assertEqual(found["organism"], "Acetobacter aceti IFO 3281")
        self.assertEqual(found["site"], "GACGT^C")

    def test_a_wrapped_line_does_not_leak_into_the_next_record(self):
        """References wrap onto unmarked continuation lines.

        A parser that treats every unmarked line as part of the field
        it last saw is right; one that treats it as a new record would
        invent enzymes named after authors.
        """
        found = build_enzyme_table.read_reference_file(WITHREFM)
        self.assertEqual(set(found), {"AatII", "AbaUMB2I"})
        self.assertEqual(found["AbaUMB2I"]["site"], "YCCGSS")
        self.assertEqual(found["AbaUMB2I"]["suppliers"], "")

    def test_supplier_codes_are_spelled_out(self):
        self.assertEqual(
            build_enzyme_table.supplier_names("NB"),
            ("Thermo Fisher Scientific", "New England Biolabs"))

    def test_no_supplier_means_no_supplier(self):
        self.assertEqual(build_enzyme_table.supplier_names(""), ())
        self.assertEqual(build_enzyme_table.supplier_names("   "), ())

    def test_an_unknown_code_stays_visible(self):
        """REBASE adds companies. Dropping a letter this table has not
        caught up with would turn an enzyme you can buy into one you
        apparently cannot."""
        self.assertEqual(build_enzyme_table.supplier_names("\u00a7"),
                         ("supplier \u00a7",))

    def test_a_duplicate_code_is_listed_once(self):
        self.assertEqual(build_enzyme_table.supplier_names("NNN"),
                         ("New England Biolabs",))

    def test_a_file_that_is_not_a_reference_file_yields_nothing(self):
        self.assertEqual(
            build_enzyme_table.read_reference_file(SAMPLE), {})


class TestTheSetsTheListCanShow(unittest.TestCase):
    """The groups behind the enzyme panel's "Show" dropdown.

    Each is a question somebody asks at the bench -- what can I buy,
    what cuts outside its site, what will Golden Gate take -- and the
    answer has to come from the table rather than from a hand-kept
    list that drifts away from it.
    """

    def test_golden_gate_names_are_all_in_the_table(self):
        have = set(enzymes.all_enzymes())
        for name in enzymes.GOLDEN_GATE:
            with self.subTest(name=name):
                self.assertIn(name, have)

    def test_every_golden_gate_enzyme_cuts_outside_its_site(self):
        """Which is the whole reason Golden Gate can use them: the
        overhang is sequence you chose, not sequence the enzyme
        recognises."""
        for enzyme in enzymes.golden_gate_set():
            with self.subTest(name=enzyme.name):
                self.assertTrue(enzyme.cuts_outside_site)

    def test_the_golden_gate_set_is_the_named_enzymes(self):
        self.assertEqual(
            sorted(e.name for e in enzymes.golden_gate_set()),
            sorted(enzymes.GOLDEN_GATE))

    def test_nonredundant_keeps_one_enzyme_per_cut(self):
        seen = {}
        for enzyme in enzymes.nonredundant():
            key = (enzyme.site, enzyme.cut_top, enzyme.cut_bottom)
            self.assertNotIn(key, seen, f"{enzyme.name} repeats {seen.get(key)}")
            seen[key] = enzyme.name

    def test_nonredundant_is_a_subset_of_the_commercial_enzymes(self):
        kept = {e.name for e in enzymes.nonredundant()}
        sold = {e.name for e in enzymes.all_enzymes().values() if e.suppliers}
        self.assertTrue(kept <= sold)
        self.assertLess(len(kept), len(sold))

    def test_nonredundant_covers_every_commercial_cut(self):
        """Collapsing isoschizomers must not lose a cut. Every way of
        cutting that you can buy is still offered, by one enzyme."""
        kept = {(e.site, e.cut_top, e.cut_bottom)
                for e in enzymes.nonredundant()}
        for enzyme in enzymes.all_enzymes().values():
            if not enzyme.suppliers:
                continue
            with self.subTest(name=enzyme.name):
                self.assertIn(
                    (enzyme.site, enzyme.cut_top, enzyme.cut_bottom), kept)

    def test_isoschizomers_collapse_to_one(self):
        kept = {e.name for e in enzymes.nonredundant()}
        pair = {"BsmBI", "Esp3I"} & set(enzymes.all_enzymes())
        if len(pair) == 2:
            self.assertEqual(len(pair & kept), 1)

    def test_nonredundant_does_not_move_about_between_runs(self):
        once = [e.name for e in enzymes.nonredundant()]
        again = [e.name for e in enzymes.nonredundant()]
        self.assertEqual(once, again)

    def test_a_nicking_enzyme_is_named_as_one(self):
        """REBASE spells them Nb.BsrDI and Nt.BbvCI: one strand, and
        which strand, in the name itself."""
        for name, nicking in (("Nb.BsrDI", True), ("Nt.BbvCI", True),
                              ("BsrDI", False), ("EcoRI", False),
                              ("NotI", False)):
            with self.subTest(name=name):
                enzyme = enzymes.Enzyme(name, "GANTC", 1, 4)
                self.assertEqual(enzyme.is_nicking, nicking)


if __name__ == "__main__":
    unittest.main()
