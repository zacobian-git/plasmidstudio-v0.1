"""Tests for melting temperature, primer design and in-silico PCR."""

from __future__ import annotations

import math
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo  # noqa: E402
from plasmid import primers  # noqa: E402
from plasmid.primers import Conditions, tm  # noqa: E402
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402


class TestMeltingTemperature(unittest.TestCase):
    def test_known_primers_fall_in_the_expected_range(self):
        """Nearest-neighbour values under standard Taq PCR conditions."""
        cases = [
            ("GTAAAACGACGGCCAGT", 54, 62),      # M13 forward
            ("CAGGAAACAGCTATGAC", 49, 58),      # M13 reverse
            ("TAATACGACTCACTATAGGG", 50, 59),   # T7 promoter primer
        ]
        for seq, low, high in cases:
            value = tm(seq)
            self.assertTrue(low <= value <= high,
                            f"{seq}: Tm {value:.1f} outside {low}-{high}")

    def test_tm_rises_with_length(self):
        previous = -999.0
        for length in (12, 16, 20, 24, 28):
            value = tm(("ACGTACGTACGTACGT" * 3)[:length])
            self.assertGreater(value, previous)
            previous = value

    def test_gc_rich_melts_higher_than_at_rich(self):
        self.assertGreater(tm("GCGCGCGCGCGCGCGCGCGC"),
                           tm("ATATATATATATATATATAT"))

    def test_salt_and_primer_concentration_raise_tm(self):
        seq = "GTAAAACGACGGCCAGT"
        self.assertGreater(tm(seq, Conditions(sodium_molar=0.2)),
                           tm(seq, Conditions(sodium_molar=0.01)))
        self.assertGreater(tm(seq, Conditions(primer_molar=5e-6)),
                           tm(seq, Conditions(primer_molar=5e-8)))

    def test_magnesium_raises_tm_substantially(self):
        """Omitting Mg2+ puts Tm several degrees low -- it is not a detail."""
        seq = "GTAAAACGACGGCCAGT"
        without = tm(seq, Conditions(magnesium_molar=0, dntp_molar=0))
        with_mg = tm(seq, Conditions(magnesium_molar=0.0015, dntp_molar=0.0002))
        self.assertGreater(with_mg - without, 3.0)

    def test_dntps_chelate_magnesium_and_lower_tm(self):
        seq = "GTAAAACGACGGCCAGT"
        self.assertGreater(tm(seq, Conditions(dntp_molar=0.0002)),
                           tm(seq, Conditions(dntp_molar=0.0014)))

    def test_ambiguous_or_short_sequence_gives_nan_not_a_guess(self):
        for seq in ("ACGTNACGT", "A", "", "ACGTXACGT"):
            self.assertTrue(math.isnan(tm(seq)), f"{seq!r} should be nan")

    def test_self_complementary_oligo_uses_the_right_divisor(self):
        """A palindrome's two strands are the same species, so x = 1."""
        palindrome = "ACGCGCGCGCGCGCGT"
        self.assertTrue(primers.is_self_complementary(palindrome))
        self.assertFalse(math.isnan(tm(palindrome)))


class TestSecondaryStructure(unittest.TestCase):
    def test_self_dimer_detected(self):
        self.assertGreaterEqual(primers.self_dimer_score("GCGCGCGCGCGC"), 6)
        self.assertLess(primers.self_dimer_score("AAAAAAAAAAAA"), 4)

    def test_hairpin_detected(self):
        # Stem of 6, loop of 4.
        self.assertGreaterEqual(primers.hairpin_score("GGGCCCTTTTGGGCCC"), 5)

    def test_gc_clamp_counts_the_last_five_bases(self):
        self.assertEqual(primers.three_prime_gc_clamp("AAAAAAAAAAGGCCC"), 5)
        self.assertEqual(primers.three_prime_gc_clamp("GGGGGGGGGAAAAA"), 0)


class TestPrimerProperties(unittest.TestCase):
    def test_tail_is_excluded_from_tm(self):
        """Including the tail overstates annealing temperature badly."""
        primer = primers.Primer("TAGCTGAGCGGTGCAAGC", tail="GCGAATTCGC")
        self.assertAlmostEqual(primer.tm(), tm(primer.seq), places=9)
        self.assertNotAlmostEqual(primer.tm(), tm(primer.full), places=1)

    def test_full_is_the_oligo_as_ordered(self):
        primer = primers.Primer("ACGTACGTACGTACGTAC", tail="GGGG")
        self.assertEqual(primer.full, "GGGG" + "ACGTACGTACGTACGTAC")
        self.assertEqual(primer.length, 22)

    def test_warnings_flag_a_bad_primer(self):
        bad = primers.Primer("ATATATATATATATATAT")   # low Tm, low GC, no clamp
        messages = " ".join(bad.warnings())
        self.assertIn("GC", messages)

    def test_warnings_are_empty_for_a_reasonable_primer(self):
        good = primers.Primer("TAGCTGAGCGGTGCAAGC")
        self.assertEqual(good.warnings(), [])


class TestBinding(unittest.TestCase):
    def setUp(self) -> None:
        self.record = build_demo.build()
        self.mol = self.record.seq

    def test_exact_primer_is_found_on_the_forward_strand(self):
        target = self.mol.bases[1000:1020]
        sites = [b for b in primers.find_binding_sites(self.mol, target)
                 if b.strand == 1]
        self.assertTrue(sites)
        self.assertEqual(sites[0].start, 1000)
        self.assertEqual(sites[0].mismatches, 0)
        self.assertEqual(sites[0].tail, 0)

    def test_exact_primer_is_found_on_the_reverse_strand(self):
        target = reverse_complement(self.mol.bases[1000:1020])
        sites = [b for b in primers.find_binding_sites(self.mol, target)
                 if b.strand == -1]
        self.assertTrue(sites)
        self.assertEqual(sites[0].start, 1000)
        self.assertEqual(sites[0].end, 1020)

    def test_a_five_prime_tail_is_reported_as_tail_not_mismatch(self):
        """The behaviour that makes cloning primers findable at all."""
        tailed = "GGGGGGGGGG" + self.mol.bases[1000:1020]
        sites = [b for b in primers.find_binding_sites(self.mol, tailed)
                 if b.strand == 1]
        self.assertTrue(sites, "a tailed primer must still be found")
        site = sites[0]
        self.assertEqual(site.annealed + site.tail, len(tailed))
        self.assertGreaterEqual(site.annealed, 20)

    def test_a_mismatched_three_prime_end_does_not_bind(self):
        """A polymerase will not extend off a mismatched terminus."""
        broken = self.mol.bases[1000:1019] + "X".replace("X", "A"
            if self.mol.bases[1019] != "A" else "C")
        sites = primers.find_binding_sites(self.mol, broken, anchor=12)
        self.assertFalse([b for b in sites if b.strand == 1 and b.start == 1000])

    def test_short_primer_is_rejected(self):
        self.assertEqual(primers.find_binding_sites(self.mol, "ACGT", anchor=12), [])


class TestPcr(unittest.TestCase):
    def setUp(self) -> None:
        self.record = build_demo.build()
        self.mol = self.record.seq

    def test_designed_pair_amplifies_exactly_the_requested_region(self):
        pair = primers.design_primers(self.mol, 1000, 1600, limit=1)[0]
        products = primers.pcr(self.mol, pair.forward.full, pair.reverse.full)
        self.assertTrue(products)
        self.assertEqual(len(products[0]), 600)
        self.assertEqual(products[0].seq, self.mol.bases[1000:1600])

    def test_tails_appear_in_the_product(self):
        forward_tail, reverse_tail = "GCGAATTCGC", "GCGGATCCGC"
        pair = primers.design_primers(
            self.mol, 1000, 1600, limit=1,
            forward_tail=forward_tail, reverse_tail=reverse_tail,
        )[0]
        products = primers.pcr(self.mol, pair.forward.full, pair.reverse.full)
        self.assertTrue(products)
        product = products[0]
        self.assertEqual(len(product), 600 + len(forward_tail) + len(reverse_tail))
        self.assertTrue(product.seq.startswith(forward_tail))
        self.assertTrue(product.seq.endswith(reverse_complement(reverse_tail)))
        # The sites the tails were added for must really be there.
        self.assertIn("GAATTC", product.seq)
        self.assertIn("GGATCC", product.seq)

    def test_product_across_the_origin(self):
        start, end = len(self.mol) - 200, 300
        pair = primers.design_primers(self.mol, start, end, limit=1)[0]
        products = primers.pcr(self.mol, pair.forward.full, pair.reverse.full)
        self.assertTrue(products)
        self.assertEqual(len(products[0]), (end - start) % len(self.mol))
        self.assertEqual(products[0].seq, self.mol.subseq(start, end))

    def test_non_binding_primer_gives_nothing(self):
        pair = primers.design_primers(self.mol, 1000, 1600, limit=1)[0]
        self.assertEqual(
            primers.pcr(self.mol, "TTTTTTTTTTTTTTTTTTTTAAAA", pair.reverse.full),
            [],
        )

    def test_linear_template_works(self):
        linear = DnaSeq(self.mol.bases, circular=False, name="linear")
        pair = primers.design_primers(linear, 1000, 1600, limit=1)[0]
        products = primers.pcr(linear, pair.forward.full, pair.reverse.full)
        self.assertEqual(len(products[0]), 600)

    def test_product_converts_to_a_record(self):
        pair = primers.design_primers(self.mol, 1000, 1600, limit=1)[0]
        product = primers.pcr(self.mol, pair.forward.full, pair.reverse.full)[0]
        record = product.to_record("amp")
        self.assertFalse(record.seq.circular)
        self.assertEqual(len(record.seq), 600)


class TestDesign(unittest.TestCase):
    def setUp(self) -> None:
        self.mol = build_demo.build().seq

    def test_pairs_are_returned_best_first(self):
        pairs = primers.design_primers(self.mol, 1000, 1600, limit=5)
        self.assertTrue(pairs)
        penalties = [p.penalty for p in pairs]
        self.assertEqual(penalties, sorted(penalties))

    def test_tm_difference_constraint_is_honoured(self):
        pairs = primers.design_primers(self.mol, 1000, 1600,
                                       max_tm_difference=1.0, limit=10)
        for pair in pairs:
            self.assertLessEqual(pair.tm_difference, 1.0)

    def test_product_length_matches_the_requested_region(self):
        for start, end in ((1000, 1600), (200, 450)):
            pairs = primers.design_primers(self.mol, start, end, limit=1)
            self.assertEqual(pairs[0].product_length, end - start)

    def test_region_outside_a_linear_molecule_is_refused(self):
        linear = DnaSeq("ACGT" * 100, circular=False)
        with self.assertRaises(ValueError):
            primers.design_primers(linear, 100, 10_000)

    def test_primers_render_as_features(self):
        pairs = primers.design_primers(self.mol, 1000, 1600, limit=2)
        features = primers.primers_as_features(pairs, self.mol)
        self.assertEqual(len(features), 2 * len(pairs))
        for feature in features:
            self.assertEqual(feature.type, "primer_bind")
            self.assertEqual(feature.qualifiers["inference"], ["plasmid.primers"])


if __name__ == "__main__":
    unittest.main()
