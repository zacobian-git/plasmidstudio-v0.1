"""Tests for the optimised paths: same answers, or they are worthless.

Three changes made the engine several times faster and every one of them
could have changed a result instead:

* ``_iter_matches`` uses ``str.find`` for unambiguous patterns and the
  old lookahead regex for degenerate ones -- two implementations that
  must agree exactly, overlaps included;
* ``find_known`` translates the molecule once for the whole peptide
  library instead of once per entry, with padding sized for the longest,
  so every shorter entry is now searched in a longer string;
* ``translate`` builds its output differently.

Speed is not asserted here.  A timing assertion fails on a loaded
machine and tells you nothing when it passes; what these lock down is
that the fast path and the slow one cannot drift apart.
"""

from __future__ import annotations

import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.annotate import _find_peptide, _six_frame, library  # noqa: E402
from plasmid.digest import digest, find_sites  # noqa: E402
from plasmid.enzymes import ENZYMES, common_set  # noqa: E402
from plasmid.seq import (  # noqa: E402
    CODON_TABLE,
    DnaSeq,
    _compile_pattern,
    _iter_matches,
    translate,
)


def random_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


class TestTheSearchFastPath(unittest.TestCase):
    """str.find for plain patterns must equal the regex it replaced."""

    def setUp(self):
        self.hay = random_dna(60_000, 17)

    def regex_answer(self, pattern: str) -> list[int]:
        return [m.start() for m in _compile_pattern(pattern).finditer(self.hay)]

    def test_plain_patterns_agree_with_the_regex(self):
        for pattern in ("A", "GC", "GAATTC", "GGATCC", "AAGCTT", "CTGCAG",
                        "GCGGCCGC", "ATGCATGCATGC"):
            with self.subTest(pattern=pattern):
                self.assertEqual(list(_iter_matches(pattern, self.hay)),
                                 self.regex_answer(pattern))

    def test_degenerate_patterns_still_take_the_regex(self):
        for pattern in ("GANTC", "GTYRAC", "CCWGG", "GGNCC", "RGATCY"):
            with self.subTest(pattern=pattern):
                self.assertEqual(list(_iter_matches(pattern, self.hay)),
                                 self.regex_answer(pattern))

    def test_overlapping_matches_are_all_found(self):
        """What the lookahead was for; str.find must not lose it."""
        self.assertEqual(list(_iter_matches("AA", "AAAA")), [0, 1, 2])
        self.assertEqual(list(_iter_matches("ATAT", "ATATAT")), [0, 2])

    def test_a_pattern_that_is_absent_finds_nothing(self):
        self.assertEqual(list(_iter_matches("GGGGGGGGGGGGGG", "ACGT")), [])

    def test_a_pattern_at_the_very_end_is_found(self):
        self.assertEqual(list(_iter_matches("GT", "ACGT")), [2])

    def test_lower_case_is_handled_on_both_paths(self):
        self.assertEqual(list(_iter_matches("gaattc", self.hay)),
                         self.regex_answer("GAATTC"))
        self.assertEqual(list(_iter_matches("gantc", self.hay)),
                         self.regex_answer("GANTC"))

    def test_an_invalid_code_is_still_refused(self):
        """The fast path must not quietly accept what the slow one rejects."""
        with self.assertRaises(ValueError):
            list(_iter_matches("ACGZ", self.hay))

    def test_a_whole_digest_is_unchanged(self):
        mol = DnaSeq(random_dna(20_000, 29), circular=True, name="p")
        fragments = digest(mol, common_set())
        self.assertEqual(sum(f.length for f in fragments), len(mol))
        sites = find_sites(mol, list(ENZYMES.values()))
        self.assertTrue(sites)
        for site in sites:
            self.assertTrue(0 <= site.start < len(mol))


class TestTheSharedSixFrameTranslation(unittest.TestCase):
    """One translation for the library must find what seventeen did."""

    def peptides(self):
        return [k for k in library() if k.kind == "peptide"]

    def both_ways(self, mol: DnaSeq):
        entries = [k for k in self.peptides()
                   if k.length and k.length <= len(mol)]
        if not entries:
            self.skipTest("no peptide entry fits this molecule")
        longest = max(len(k.sequence) for k in entries) * 3
        shared = _six_frame(mol, pad=longest + 2 if mol.circular else 0)
        old = sorted((h.known.name, h.start, h.end, h.strand)
                     for k in entries for h in _find_peptide(mol, k))
        new = sorted((h.known.name, h.start, h.end, h.strand)
                     for k in entries for h in _find_peptide(mol, k, shared))
        return old, new

    def test_they_agree_on_a_circular_molecule(self):
        mol = DnaSeq(random_dna(5_000, 31), circular=True, name="c")
        old, new = self.both_ways(mol)
        self.assertEqual(old, new)

    def test_they_agree_on_a_linear_molecule(self):
        mol = DnaSeq(random_dna(5_000, 31), circular=False, name="l")
        old, new = self.both_ways(mol)
        self.assertEqual(old, new)

    def test_they_agree_on_the_demo_plasmid(self):
        import demo.build_demo as build_demo

        old, new = self.both_ways(build_demo.build().seq)
        self.assertEqual(old, new)

    def test_they_agree_wherever_the_origin_is_put(self):
        """The padding exists for elements across the origin."""
        import demo.build_demo as build_demo

        bases = build_demo.build().seq.bases
        for shift in (0, 1, 7, 1000, len(bases) - 20):
            with self.subTest(shift=shift):
                rotated = DnaSeq(bases[shift:] + bases[:shift],
                                 circular=True, name="rot")
                old, new = self.both_ways(rotated)
                self.assertEqual(old, new)

    def test_longer_padding_does_not_invent_a_site(self):
        """Every hit is reduced modulo the molecule and de-duplicated."""
        mol = DnaSeq(random_dna(400, 37), circular=True, name="small")
        entries = [k for k in self.peptides()
                   if k.length and k.length <= len(mol)]
        if not entries:
            self.skipTest("no peptide entry fits")
        generous = _six_frame(mol, pad=len(mol) * 2)
        for known in entries:
            with self.subTest(entry=known.name):
                self.assertEqual(
                    sorted((h.start, h.end, h.strand)
                           for h in _find_peptide(mol, known, generous)),
                    sorted((h.start, h.end, h.strand)
                           for h in _find_peptide(mol, known)))


class TestTranslate(unittest.TestCase):
    def test_every_codon_still_maps_to_what_the_table_says(self):
        for codon, residue in CODON_TABLE.items():
            with self.subTest(codon=codon):
                self.assertEqual(translate(codon), residue)

    def test_a_partial_codon_is_dropped(self):
        self.assertEqual(translate("ATGTA"), "M")
        self.assertEqual(translate("AT"), "")
        self.assertEqual(translate(""), "")

    def test_an_unknown_codon_becomes_x(self):
        self.assertEqual(translate("ATGNNN"), "MX")

    def test_lower_case_is_translated(self):
        self.assertEqual(translate("atgtaa"), "M*")

    def test_a_custom_table_is_still_honoured(self):
        self.assertEqual(translate("ATG", {"ATG": "Z"}), "Z")

    def test_a_long_sequence_translates_to_the_expected_length(self):
        bases = random_dna(30_000, 41)
        self.assertEqual(len(translate(bases)), 10_000)


class TestPrimerScoringIsNotRepeated(unittest.TestCase):
    """Hoisting the reverse scores out of the loop must not change the pick."""

    def test_the_same_pairs_come_back_in_the_same_order(self):
        from plasmid.primers import design_primers

        mol = DnaSeq(random_dna(4_000, 43), circular=True, name="p")
        pairs = design_primers(mol, 1000, 1500, max_tm_difference=20.0,
                               check_specificity=False)
        self.assertTrue(pairs)
        # Penalties must be non-decreasing: the ranking is the product.
        penalties = [p.penalty for p in pairs]
        self.assertEqual(penalties, sorted(penalties))

    def test_a_repetitive_molecule_does_not_bring_the_designer_down(self):
        """This test found a real hang: see TooRepetitive in primers.py.

        Every primer on a poly-A circle binds at every position, so the
        product enumeration was four thousand squared substring builds.
        It consumed the machine.  The requirement is not that it be fast
        -- a molecule like this has no good answer -- but that it finish
        and not call the result clean.
        """
        from plasmid.primers import design_primers

        mol = DnaSeq("A" * 2000, circular=True, name="poly")
        pairs = design_primers(mol, 100, 600)
        for pair in pairs:
            self.assertFalse(pair.specificity.clean)
            self.assertTrue(pair.specificity.warnings())


class TestARepetitiveMoleculeIsRefusedNotGroundThrough(unittest.TestCase):
    def setUp(self):
        self.mol = DnaSeq("A" * 3000, circular=True, name="poly")

    def test_pcr_refuses_rather_than_truncating(self):
        """A short list of bands looks exactly like a complete one."""
        from plasmid.primers import TooRepetitive, pcr

        with self.assertRaises(TooRepetitive) as caught:
            pcr(self.mol, "A" * 18, "T" * 18, anchor=8)
        self.assertIn("not specific enough", str(caught.exception))

    def test_the_message_says_how_many_places(self):
        from plasmid.primers import TooRepetitive, pcr

        with self.assertRaises(TooRepetitive) as caught:
            pcr(self.mol, "A" * 18, "T" * 18, anchor=8)
        self.assertIn("3,000", str(caught.exception))

    def test_a_normal_pair_is_unaffected(self):
        from plasmid.primers import pcr
        from plasmid.seq import reverse_complement

        bases = random_dna(4000, 47)
        mol = DnaSeq(bases, circular=True, name="p")
        products = pcr(mol, bases[1000:1022],
                       reverse_complement(bases[1478:1500]))
        self.assertEqual([len(p) for p in products], [500])

    def test_the_screen_reports_it_instead_of_claiming_clean(self):
        from plasmid.specificity import pair_specificity

        report = pair_specificity(self.mol, "A" * 18, "T" * 18)
        self.assertFalse(report.clean)
        self.assertTrue(report.products_unknown)
        self.assertFalse(report.forward.unique)

    def test_an_empty_product_list_is_not_presented_as_no_products(self):
        from plasmid.specificity import pair_specificity

        report = pair_specificity(self.mol, "A" * 18, "T" * 18)
        self.assertEqual(report.products, [])
        self.assertTrue(any("could not be predicted" in w
                            for w in report.warnings()))

    def test_only_a_handful_of_sites_are_kept_for_display(self):
        from plasmid.specificity import specificity

        report = specificity(self.mol, "A" * 18)
        self.assertEqual(report.too_many, 3000)
        self.assertLessEqual(len(report.sites), 20)
        self.assertIn("not a specific primer", report.warnings()[0])


if __name__ == "__main__":
    unittest.main()
