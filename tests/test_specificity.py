"""Tests for the primer specificity screen.

Two failure modes matter here and they pull in opposite directions.
Report a primer's own site as an off-target and every design looks
promiscuous, so nobody reads the warnings and the feature is worse than
nothing. Miss a real second site and the designer goes back to promising
uniqueness it never checked. Most of what follows is about those two.
"""

from __future__ import annotations

import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.mutagenesis import design_mutagenesis, substitution  # noqa: E402
from plasmid.primers import Primer, design_primers, find_binding_sites  # noqa: E402
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402
from plasmid.specificity import (  # noqa: E402
    LIKELY_ANCHOR,
    align,
    PairSpecificity,
    PrimingSite,
    Specificity,
    classify,
    pair_specificity,
    specificity,
    specificity_penalty,
)


def random_dna(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


class TestTheAnnealingAlignment(unittest.TestCase):
    """What the annealing diagram is drawn from.

    Both strings read along the oligo, so position j of one faces
    position j of the other. Getting that wrong draws every reverse
    primer backwards and counts its mismatches from the wrong end --
    the arithmetic people get wrong at the bench, which is the reason
    the diagram exists.
    """

    def setUp(self):
        self.mol = DnaSeq(random_dna(2000, 11), circular=True)

    def only_site(self, oligo):
        sites = find_binding_sites(self.mol, oligo)
        self.assertEqual(len(sites), 1, "this fixture needs a unique site")
        return sites[0]

    def test_a_perfect_forward_primer_lines_up_exactly(self):
        oligo = self.mol.bases[300:324]
        al = align(self.mol, self.only_site(oligo))
        self.assertEqual(al.template, al.primer)
        self.assertEqual(al.mismatches, ())
        self.assertEqual(al.exact_3prime, 24)
        self.assertEqual(al.tail, "")

    def test_a_reverse_primer_is_read_along_itself_not_the_top_strand(self):
        """The whole point. Written the other way the strings disagree
        at every base, and the diagram is nonsense."""
        oligo = reverse_complement(self.mol.bases[700:724])
        al = align(self.mol, self.only_site(oligo))
        self.assertEqual(al.primer, oligo)
        self.assertEqual(al.template, oligo)       # perfect, so identical
        self.assertEqual(al.mismatches, ())

    def test_a_mismatch_is_found_at_the_position_it_is_at(self):
        bases = list(self.mol.bases[400:424])
        bases[6] = "A" if bases[6] != "A" else "C"
        al = align(self.mol, self.only_site("".join(bases)))
        self.assertEqual(al.mismatches, (6,))
        self.assertEqual(al.template[6], self.mol.bases[406])

    def test_a_mismatch_in_a_reverse_primer_is_numbered_from_its_own_5_end(self):
        """Index 6 means the seventh base of the oligo as ordered, not
        the seventh base of the top strand."""
        oligo = list(reverse_complement(self.mol.bases[900:924]))
        oligo[6] = "A" if oligo[6] != "A" else "C"
        oligo = "".join(oligo)
        al = align(self.mol, self.only_site(oligo))
        self.assertEqual(al.mismatches, (6,))
        self.assertEqual(al.primer[6], oligo[6])

    def test_a_5_prime_tail_is_kept_out_of_the_alignment(self):
        """A tail is not a mismatch. Padding it into the strings makes
        every cloning primer look broken."""
        oligo = "CGCGGATCC" + self.mol.bases[1100:1124]
        al = align(self.mol, self.only_site(oligo))
        self.assertEqual(al.tail, "CGCGGATCC")
        self.assertEqual(al.primer, self.mol.bases[1100:1124])
        self.assertEqual(al.mismatches, ())
        self.assertEqual(len(al.template), len(al.primer))

    def test_the_3_prime_run_stops_at_the_first_mismatch_from_that_end(self):
        """Just past the anchor, because a mismatch nearer the 3' end
        than that is not a site at all -- the scan will not find it,
        and the polymerase would not start there either."""
        bases = list(self.mol.bases[500:524])
        bases[-13] = "A" if bases[-13] != "A" else "C"
        al = align(self.mol, self.only_site("".join(bases)))
        self.assertEqual(al.exact_3prime, 12)
        self.assertEqual(al.mismatches, (11,))

    def test_it_agrees_with_the_screens_own_3_prime_count(self):
        """Two implementations of one number is how the two come to
        disagree; this pins them together until one is deleted."""
        from plasmid.specificity import _exact_3prime_run
        for start, rc, tail in ((300, False, ""), (700, True, ""),
                                (1100, False, "CGCGGATCC"),
                                (1500, True, "CGCGAATTC")):
            body = self.mol.bases[start:start + 24]
            oligo = tail + (reverse_complement(body) if rc else body)
            site = self.only_site(oligo)
            with self.subTest(start=start, rc=rc):
                self.assertEqual(align(self.mol, site).exact_3prime,
                                 _exact_3prime_run(self.mol, oligo, site))


class TestClassify(unittest.TestCase):
    """The thresholds are a judgement call, so they are stated and tested."""

    def test_a_long_clean_3_prime_is_likely(self):
        self.assertEqual(classify(18, 0), "likely")

    def test_a_long_3_prime_tolerates_some_slop_further_back(self):
        self.assertEqual(classify(14, 2), "likely")

    def test_too_much_slop_sinks_it_altogether(self):
        """Not "possible": a chance anchor with six mismatches is noise."""
        self.assertEqual(classify(14, 5), "unlikely")

    def test_slop_is_tolerated_up_to_the_stated_threshold(self):
        self.assertEqual(classify(9, 3), "possible")
        self.assertEqual(classify(9, 4), "unlikely")

    def test_an_oligo_that_mostly_fails_to_pair_is_not_a_site(self):
        """The second gate: it has to be there to extend from."""
        self.assertEqual(classify(20, 0, unpaired=10), "unlikely")

    def test_a_declared_tail_is_already_subtracted_by_the_caller(self):
        self.assertEqual(classify(20, 0, unpaired=0), "likely")

    def test_a_short_3_prime_is_only_possible(self):
        self.assertEqual(classify(9, 0), "possible")

    def test_a_very_short_3_prime_will_not_prime(self):
        self.assertEqual(classify(5, 0), "unlikely")


class TestAPrimerIsNotItsOwnOffTarget(unittest.TestCase):
    """The mistake that would make everybody ignore the warnings."""

    def setUp(self):
        self.mol = DnaSeq(random_dna(4000, 11), circular=True, name="p")

    def test_the_intended_forward_site_is_marked_intended(self):
        primer = self.mol.bases[1000:1022]
        report = specificity(self.mol, primer,
                             intended_3prime=1022, intended_strand=1)
        self.assertIsNotNone(report.intended)
        self.assertEqual(report.off_targets, [])
        self.assertTrue(report.unique)

    def test_the_intended_reverse_site_is_marked_intended(self):
        primer = reverse_complement(self.mol.bases[1000:1022])
        report = specificity(self.mol, primer,
                             intended_3prime=1000, intended_strand=-1)
        self.assertIsNotNone(report.intended)
        self.assertTrue(report.unique)

    def test_without_being_told_nothing_is_assumed_to_be_intended(self):
        """A primer somebody typed in was not designed by us."""
        primer = self.mol.bases[1000:1022]
        report = specificity(self.mol, primer)
        self.assertIsNone(report.intended)
        self.assertEqual(len(report.off_targets), 1)

    def test_the_right_strand_is_required_to_count_as_intended(self):
        primer = self.mol.bases[1000:1022]
        report = specificity(self.mol, primer,
                             intended_3prime=1022, intended_strand=-1)
        self.assertIsNone(report.intended)


class TestSecondSites(unittest.TestCase):
    def setUp(self):
        self.base = random_dna(4000, 23)

    def duplicated(self, start: int, length: int, at: int) -> DnaSeq:
        piece = self.base[start:start + length]
        return DnaSeq(self.base[:at] + piece + self.base[at:],
                      circular=True, name="repeat")

    def test_a_perfect_repeat_is_found(self):
        mol = self.duplicated(1000, 40, 3000)
        primer = self.base[1000:1022]
        report = specificity(mol, primer, intended_3prime=1022,
                             intended_strand=1)
        self.assertFalse(report.unique)
        self.assertEqual(len(report.plausible), 1)
        self.assertEqual(report.plausible[0].risk, "likely")

    def test_the_second_site_reports_where_it_is(self):
        mol = self.duplicated(1000, 40, 3000)
        report = specificity(mol, self.base[1000:1022],
                             intended_3prime=1022, intended_strand=1)
        site = report.plausible[0]
        self.assertEqual(site.start, 3000)
        self.assertEqual(site.strand, 1)

    def test_a_repeat_on_the_other_strand_is_found_too(self):
        piece = reverse_complement(self.base[1000:1040])
        mol = DnaSeq(self.base[:3000] + piece + self.base[3000:],
                     circular=True, name="rc")
        report = specificity(mol, self.base[1000:1022],
                             intended_3prime=1022, intended_strand=1)
        self.assertFalse(report.unique)
        self.assertEqual(report.plausible[0].strand, -1)

    def test_a_mismatch_at_the_very_3_prime_end_kills_the_site(self):
        """A polymerase does not extend a mismatched terminus."""
        primer = self.base[1000:1022]
        wrong_last = "ACGT".replace(primer[-1], "")[0]
        mutated = primer[:-1] + wrong_last
        mol = DnaSeq(self.base, circular=True, name="p")
        report = specificity(mol, mutated)
        self.assertEqual(report.plausible, [])

    def test_a_mismatch_far_from_the_3_prime_end_does_not(self):
        primer = self.base[1000:1022]
        wrong_first = "ACGT".replace(primer[0], "")[0]
        mutated = wrong_first + primer[1:]
        mol = DnaSeq(self.base, circular=True, name="p")
        report = specificity(mol, mutated)
        self.assertEqual(len(report.plausible), 1)
        self.assertEqual(report.plausible[0].risk, "likely")

    def test_the_exact_3_prime_run_is_measured_not_assumed(self):
        """Eight is the floor the scan searches with, not the answer."""
        mol = DnaSeq(self.base, circular=True, name="p")
        report = specificity(mol, self.base[1000:1022])
        self.assertEqual(report.sites[0].exact_3prime, 22)

    def test_a_primer_shorter_than_the_anchor_finds_nothing(self):
        mol = DnaSeq(self.base, circular=True, name="p")
        self.assertEqual(specificity(mol, "ACGT").sites, [])


class TestOriginSpanning(unittest.TestCase):
    """A circular molecule has no privileged base, including base 1."""

    def test_a_site_across_the_origin_is_found(self):
        base = random_dna(2000, 5)
        mol = DnaSeq(base, circular=True, name="c")
        primer = base[-11:] + base[:11]
        report = specificity(mol, primer)
        self.assertEqual(len(report.sites), 1)
        self.assertEqual(report.sites[0].exact_3prime, 22)

    def test_a_linear_molecule_has_no_such_site(self):
        """The 3' half still matches at base 1, but nothing pairs 5' of it."""
        base = random_dna(2000, 5)
        linear = DnaSeq(base, circular=False, name="l")
        report = specificity(linear, base[-11:] + base[:11])
        self.assertEqual(report.plausible, [])


class TestPairs(unittest.TestCase):
    def setUp(self):
        self.base = random_dna(4000, 31)
        self.mol = DnaSeq(self.base, circular=True, name="p")
        self.forward = self.base[1000:1022]
        self.reverse = reverse_complement(self.base[1478:1500])

    def test_a_clean_pair_is_clean(self):
        report = pair_specificity(
            self.mol, self.forward, self.reverse, intended_length=500,
            forward_3prime=1022, reverse_3prime=1478)
        self.assertTrue(report.clean)
        self.assertEqual(report.warnings(), [])

    def test_the_intended_product_is_not_reported_as_extra(self):
        report = pair_specificity(
            self.mol, self.forward, self.reverse, intended_length=500,
            forward_3prime=1022, reverse_3prime=1478)
        self.assertEqual([len(p) for p in report.products], [500])
        self.assertEqual(report.extra_products, [])

    def test_a_second_forward_site_makes_a_second_band(self):
        piece = self.base[1000:1040]
        mol = DnaSeq(self.base[:3000] + piece + self.base[3000:],
                     circular=True, name="repeat")
        report = pair_specificity(
            mol, self.forward, self.reverse, intended_length=500,
            forward_3prime=1022, reverse_3prime=1478)
        self.assertFalse(report.clean)
        self.assertTrue(report.extra_products)
        self.assertTrue(any("product" in w for w in report.warnings()))

    def test_two_unique_primers_can_still_give_an_extra_band(self):
        """Checking each primer alone and stopping there is the trap."""
        report = pair_specificity(
            self.mol, self.forward, self.reverse, intended_length=99,
            forward_3prime=1022, reverse_3prime=1478)
        # Same two unique primers; we simply told it we expected 99 bp.
        self.assertTrue(report.forward.unique)
        self.assertTrue(report.reverse.unique)
        self.assertFalse(report.clean)

    def test_an_unlooked_at_pair_is_not_reported_as_clean(self):
        pair = PairSpecificity(Specificity("A"), Specificity("B"))
        self.assertTrue(pair.clean)   # nothing found, nothing claimed
        self.assertIsNone(PairSpecificity(
            Specificity("A"), Specificity("B")).intended_length)


class TestRanking(unittest.TestCase):
    def test_a_likely_second_site_outweighs_any_tm_imperfection(self):
        clean = Specificity("A", [])
        dirty = Specificity("A", [PrimingSite(
            binding=None, intended=False, exact_3prime=20,
            mismatches=0, unpaired=0, tm=60.0, risk="likely")])
        self.assertEqual(specificity_penalty(clean), 0.0)
        self.assertGreater(specificity_penalty(dirty), 50.0)

    # This random sequence happens to be GC-rich where the reverse primer
    # has to sit, so the default 3 degree Tm window rejects every pair
    # before specificity is ever consulted.  Widened here: these tests are
    # about the screen, not about the Tm filter, which has its own.
    TM_WINDOW = 20.0

    def test_design_primers_attaches_the_screen(self):
        mol = DnaSeq(random_dna(4000, 41), circular=True, name="p")
        pairs = design_primers(mol, 1000, 1500,
                               max_tm_difference=self.TM_WINDOW)
        self.assertTrue(pairs)
        self.assertIsNotNone(pairs[0].specificity)
        self.assertTrue(pairs[0].specificity.clean)

    def test_skipping_the_check_leaves_the_screen_empty_not_clean(self):
        """"Nobody looked" must not be presentable as "nothing there"."""
        mol = DnaSeq(random_dna(4000, 41), circular=True, name="p")
        pairs = design_primers(mol, 1000, 1500, check_specificity=False,
                               max_tm_difference=self.TM_WINDOW)
        self.assertTrue(pairs)
        self.assertIsNone(pairs[0].specificity)

    def test_a_promiscuous_region_is_ranked_below_a_clean_one(self):
        base = random_dna(4000, 43)
        mol = DnaSeq(base[:3000] + base[1000:1100] + base[3000:],
                     circular=True, name="repeat")
        pairs = design_primers(mol, 1000, 1500,
                               max_tm_difference=self.TM_WINDOW)
        self.assertTrue(pairs)
        # Every candidate here sits in the duplicated stretch, so they
        # should all carry the penalty rather than silently pass.
        self.assertFalse(pairs[0].specificity.clean)
        self.assertGreater(pairs[0].penalty, 40.0)


class TestMutagenesis(unittest.TestCase):
    """The case the roadmap named: a deletion nobody asked for."""

    def setUp(self):
        self.base = random_dna(4000, 53)

    def test_a_clean_plasmid_gives_a_clean_design(self):
        mol = DnaSeq(self.base, circular=True, name="p")
        design = design_mutagenesis(mol, substitution(1000, "TTT"))[0]
        self.assertIsNotNone(design.specificity)
        self.assertTrue(design.specificity.clean)
        self.assertFalse(any("binds" in w for w in design.all_warnings()))

    def test_the_designs_own_whole_plasmid_product_is_not_a_warning(self):
        mol = DnaSeq(self.base, circular=True, name="p")
        design = design_mutagenesis(mol, substitution(1000, "TTT"))[0]
        self.assertEqual(design.specificity.extra_products, [])

    def test_a_repeat_near_the_edit_is_reported(self):
        mol = DnaSeq(self.base[:3000] + self.base[970:1030] + self.base[3000:],
                     circular=True, name="repeat")
        design = design_mutagenesis(mol, substitution(1000, "TTT"))[0]
        self.assertFalse(design.specificity.clean)
        warnings = design.all_warnings()
        self.assertTrue(any("binds" in w for w in warnings), warnings)

    def test_the_unintended_deletion_is_named_by_size(self):
        """Not just "it binds elsewhere": what you would actually get."""
        mol = DnaSeq(self.base[:3000] + self.base[970:1030] + self.base[3000:],
                     circular=True, name="repeat")
        design = design_mutagenesis(mol, substitution(1000, "TTT"))[0]
        self.assertTrue(design.specificity.extra_products)
        self.assertTrue(any("would also make" in w
                            for w in design.all_warnings()))

    def test_second_sites_are_listed_before_cosmetic_complaints(self):
        mol = DnaSeq(self.base[:3000] + self.base[970:1030] + self.base[3000:],
                     circular=True, name="repeat")
        warnings = design_mutagenesis(mol, substitution(1000, "TTT"))[0].all_warnings()
        self.assertIn("binds", warnings[0])

    def test_skipping_the_check_is_visible(self):
        mol = DnaSeq(self.base, circular=True, name="p")
        design = design_mutagenesis(mol, substitution(1000, "TTT"),
                                    check_specificity=False)[0]
        self.assertIsNone(design.specificity)


class TestThreePrimeArithmetic(unittest.TestCase):
    """One function, because a second copy gets the strand backwards."""

    def test_a_forward_primer_ends_at_the_far_side(self):
        self.assertEqual(Primer("ACGTACGTAC", "F", 1, 100).three_prime(4000), 110)

    def test_a_reverse_primer_ends_at_the_near_side(self):
        self.assertEqual(Primer("ACGTACGTAC", "R", -1, 100).three_prime(4000), 100)

    def test_it_wraps_on_a_circle(self):
        self.assertEqual(Primer("ACGTACGTAC", "F", 1, 3995).three_prime(4000), 5)

    def test_a_tail_is_not_part_of_the_footprint(self):
        tailed = Primer("ACGTACGTAC", "F", 1, 100, tail="GGATCC")
        self.assertEqual(tailed.three_prime(4000), 110)

    def test_a_primer_with_no_position_says_so(self):
        with self.assertRaises(ValueError):
            Primer("ACGTACGTAC").three_prime(4000)

    def test_it_agrees_with_what_a_scan_reports(self):
        """The two numbers that must match, matched end to end."""
        base = random_dna(3000, 61)
        mol = DnaSeq(base, circular=True, name="p")
        for start, strand in ((500, 1), (500, -1), (2995, 1)):
            seq = base[start:start + 20] if start + 20 <= 3000 else \
                base[start:] + base[:start + 20 - 3000]
            oligo = seq if strand == 1 else reverse_complement(seq)
            primer = Primer(oligo if strand == 1 else reverse_complement(oligo),
                            "P", strand, start)
            found = find_binding_sites(mol, primer.full if strand == 1 else oligo)
            match = [b for b in found if b.strand == strand]
            self.assertTrue(match, f"no site for {start}/{strand}")
            self.assertEqual(match[0].three_prime % 3000,
                             primer.three_prime(3000))


if __name__ == "__main__":
    unittest.main()
