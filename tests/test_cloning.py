"""Tests for cloning simulation.

The recurring theme: an assembly that is the wrong length, or that keeps a
recognition site it should have lost, looks perfectly plausible on a map.
These tests check sizes and junctions rather than just "something came out".
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo  # noqa: E402
from plasmid import cloning  # noqa: E402
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402

# Golden Gate overhangs as they are really chosen: non-palindromic, and no
# member the reverse complement of another.
OVERHANGS = ["AATG", "GCTT", "TACA"]


def rotations(seq: str) -> set[str]:
    return {seq[i:] + seq[:i] for i in range(len(seq))}


def is_same_circle(a: str, b: str) -> bool:
    return a in rotations(b) or reverse_complement(a) in rotations(b)


class TestEnds(unittest.TestCase):
    def test_identical_sticky_ends_are_compatible(self):
        left = cloning.End("AATT", cloning.FIVE_PRIME, "EcoRI")
        right = cloning.End("AATT", cloning.FIVE_PRIME, "EcoRI")
        self.assertTrue(left.compatible_with(right))

    def test_different_overhangs_do_not_ligate(self):
        a = cloning.End("AATT", cloning.FIVE_PRIME, "EcoRI")
        b = cloning.End("GATC", cloning.FIVE_PRIME, "BamHI")
        self.assertFalse(a.compatible_with(b))

    def test_a_five_prime_end_does_not_join_a_three_prime_end(self):
        """Same bases, opposite polarity: these cannot anneal."""
        a = cloning.End("GTAC", cloning.FIVE_PRIME)
        b = cloning.End("GTAC", cloning.THREE_PRIME)
        self.assertFalse(a.compatible_with(b))

    def test_blunt_joins_blunt_only(self):
        blunt = cloning.End()
        sticky = cloning.End("AATT", cloning.FIVE_PRIME)
        self.assertTrue(blunt.compatible_with(cloning.End()))
        self.assertFalse(blunt.compatible_with(sticky))

    def test_bamhi_and_bglii_ends_are_compatible(self):
        """Different enzymes, same GATC overhang -- a real cloning trick."""
        bam = cloning.End("GATC", cloning.FIVE_PRIME, "BamHI")
        bgl = cloning.End("GATC", cloning.FIVE_PRIME, "BglII")
        self.assertTrue(bam.compatible_with(bgl))


class TestRestrictionFragments(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.record = build_demo.build()

    def test_fragments_reconstruct_the_molecule(self):
        """The invariant: cutting loses nothing."""
        fragments = cloning.restriction_fragments(
            self.record.seq, ["EcoRI", "BamHI", "HindIII"]
        )
        joined = "".join(f.seq for f in fragments)
        self.assertEqual(len(joined), len(self.record.seq))
        self.assertIn(joined, rotations(self.record.seq.bases))

    def test_ends_carry_the_expected_overhangs(self):
        fragments = cloning.restriction_fragments(self.record.seq, ["EcoRI"])
        for fragment in fragments:
            for end in (fragment.left, fragment.right):
                self.assertEqual(end.overhang, "AATT")
                self.assertEqual(end.kind, cloning.FIVE_PRIME)

    def test_a_three_prime_cutter_is_reported_as_such(self):
        mol = DnaSeq("TTTT" + "GGTACC" + "TTTT" + "GGTACC" + "TTTT", circular=True)
        fragments = cloning.restriction_fragments(mol, ["KpnI"])
        self.assertTrue(fragments)
        for fragment in fragments:
            self.assertEqual(fragment.left.kind, cloning.THREE_PRIME)
            self.assertEqual(fragment.left.overhang, "GTAC")

    def test_flipping_a_fragment_swaps_and_complements_its_ends(self):
        fragment = cloning.Fragment(
            "ACGTACGT",
            left=cloning.End("AATG", cloning.FIVE_PRIME),
            right=cloning.End("GCTT", cloning.FIVE_PRIME),
            name="f",
        )
        flipped = fragment.flipped()
        self.assertEqual(flipped.seq, reverse_complement(fragment.seq))
        self.assertEqual(flipped.left.overhang, reverse_complement("GCTT"))
        self.assertEqual(flipped.right.overhang, reverse_complement("AATG"))
        self.assertEqual(flipped.flipped().seq, fragment.seq)

    def test_no_sites_gives_no_fragments(self):
        mol = DnaSeq("AAAATTTT" * 20, circular=True)
        self.assertEqual(cloning.restriction_fragments(mol, ["NotI"]), [])


class TestLigation(unittest.TestCase):
    def test_digest_then_religate_returns_the_original_plasmid(self):
        record = build_demo.build()
        fragments = cloning.restriction_fragments(record.seq, ["EcoRI", "BamHI"])
        products = cloning.ligate(fragments, circular=True)
        self.assertTrue(products)
        self.assertTrue(
            any(is_same_circle(p.seq, record.seq.bases) for p in products),
            "re-ligation did not reproduce the starting plasmid",
        )

    def test_product_length_equals_the_sum_of_its_parts(self):
        record = build_demo.build()
        fragments = cloning.restriction_fragments(record.seq, ["EcoRI", "BamHI"])
        total = sum(len(f) for f in fragments)
        for product in cloning.ligate(fragments, circular=True):
            self.assertEqual(len(product.seq), total)

    def test_incompatible_fragments_give_no_product(self):
        a = cloning.Fragment("AAAAAAAA",
                             cloning.End("AATG", cloning.FIVE_PRIME),
                             cloning.End("GCTT", cloning.FIVE_PRIME), "a")
        b = cloning.Fragment("TTTTTTTT",
                             cloning.End("TACA", cloning.FIVE_PRIME),
                             cloning.End("CCGA", cloning.FIVE_PRIME), "b")
        self.assertEqual(cloning.ligate([a, b], circular=True), [])

    def test_directional_cloning_gives_one_orientation(self):
        """Two different overhangs force the insert in one way round."""
        insert = cloning.Fragment(
            "ATGGCGGCGGCGTAA",
            cloning.End("AATG", cloning.FIVE_PRIME, "BsaI"),
            cloning.End("GCTT", cloning.FIVE_PRIME, "BsaI"),
            "insert",
        )
        vector = cloning.Fragment(
            "CCCCGGGGCCCCGGGGTTTT",
            cloning.End("GCTT", cloning.FIVE_PRIME, "BsaI"),
            cloning.End("AATG", cloning.FIVE_PRIME, "BsaI"),
            "vector",
        )
        products = cloning.ligate([insert, vector], circular=True)
        self.assertEqual(len(products), 1)
        self.assertEqual(len(products[0].seq), len(insert) + len(vector))

    def test_empty_input_is_handled(self):
        self.assertEqual(cloning.ligate([]), [])


class TestGoldenGate(unittest.TestCase):
    @staticmethod
    def part(left: str, core: str, right: str) -> str:
        # BsaI cuts GGTCTC(1/5), so this layout leaves `left` and `right`
        # as the fragment's overhangs and discards both recognition sites.
        return "GGTCTCA" + left + core + right + "T" + "GAGACC"

    def setUp(self) -> None:
        self.cores = ["ACGTACGTACGTACGTAC", "TTGCATTGCATTGCATTG",
                      "CCATGGCCATGGCCATGG"]
        self.parts = [
            DnaSeq(self.part(OVERHANGS[i], self.cores[i],
                             OVERHANGS[(i + 1) % 3]), name=f"p{i + 1}")
            for i in range(3)
        ]

    def test_assembles_one_circle_of_the_expected_size(self):
        products = cloning.golden_gate(self.parts, "BsaI")
        self.assertEqual(len(products), 1, "distinct overhangs: one product")
        expected = sum(len(OVERHANGS[i]) + len(self.cores[i]) for i in range(3))
        self.assertEqual(len(products[0].seq), expected)
        self.assertTrue(products[0].circular)

    def test_the_product_keeps_no_recognition_site(self):
        """If BsaI can still cut it, the assembly never would have survived."""
        products = cloning.golden_gate(self.parts, "BsaI")
        circle = DnaSeq(products[0].seq, circular=True)
        self.assertEqual(circle.search("GGTCTC", both_strands=True), [])

    def test_site_bearing_arms_are_discarded(self):
        """A short arm still carrying GGTCTC is substrate, not product.

        find_sites() alone does not catch this: a Type IIS cut position
        falls outside a short isolated arm, so the site looks absent.
        """
        surviving = []
        for part in self.parts:
            for fragment in cloning.restriction_fragments(part, ["BsaI"]):
                piece = DnaSeq(fragment.seq)
                if not piece.search("GGTCTC", both_strands=True):
                    surviving.append(fragment)
        self.assertEqual(len(surviving), 3, "only the three inserts should remain")

    def test_a_missing_part_gives_no_circle(self):
        products = cloning.golden_gate(self.parts[:2], "BsaI")
        self.assertEqual(products, [])


class TestGibson(unittest.TestCase):
    def setUp(self) -> None:
        self.o_ab = "GGACTTCAAGCTGATCAACT"
        self.o_bc = "CCTAAGGTTCAGATCCATGA"
        self.o_ca = "TTGCAAGGCTTACCAGAATC"
        self.a = "ACGTTGCAACGTTGCAACGT" * 3
        self.b = "TTACCGGTTACCGGTTACCG" * 3
        self.c = "GGATCCGGATCCGGATCCGG" * 3
        self.fragments = [
            cloning.Fragment(self.o_ca + self.a + self.o_ab, name="A"),
            cloning.Fragment(self.o_ab + self.b + self.o_bc, name="B"),
            cloning.Fragment(self.o_bc + self.c + self.o_ca, name="C"),
        ]

    def test_overlap_is_counted_once_not_twice(self):
        """The error that silently inflates every assembly."""
        products = cloning.gibson(self.fragments, min_overlap=15)
        self.assertEqual(len(products), 1)
        expected = (len(self.o_ca) + len(self.a)
                    + len(self.o_ab) + len(self.b)
                    + len(self.o_bc) + len(self.c))
        self.assertEqual(len(products[0].seq), expected)

    def test_each_junction_appears_exactly_once(self):
        products = cloning.gibson(self.fragments, min_overlap=15)
        circle = products[0].seq
        doubled = circle + circle
        for overlap in (self.o_ab, self.o_bc, self.o_ca):
            count = sum(doubled[i:i + len(overlap)] == overlap
                        for i in range(len(circle)))
            self.assertEqual(count, 1, "a junction sequence was duplicated")

    def test_too_short_an_overlap_does_not_assemble(self):
        products = cloning.gibson(self.fragments, min_overlap=40)
        self.assertEqual(products, [])

    def test_accepts_plain_strings(self):
        products = cloning.gibson(
            [f.seq for f in self.fragments], min_overlap=15
        )
        self.assertEqual(len(products), 1)

    def test_linear_assembly_does_not_require_closing(self):
        products = cloning.gibson(self.fragments, min_overlap=15, circular=False)
        self.assertTrue(products)
        self.assertFalse(products[0].circular)

    def test_assembly_converts_to_a_record(self):
        products = cloning.gibson(self.fragments, min_overlap=15)
        record = products[0].to_record("pNew")
        self.assertTrue(record.seq.circular)
        self.assertEqual(len(record.seq), len(products[0].seq))
        self.assertEqual(record.name, "pNew")


if __name__ == "__main__":
    unittest.main()
