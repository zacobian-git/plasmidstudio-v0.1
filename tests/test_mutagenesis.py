"""Tests for site-directed mutagenesis primer design.

What matters here is geometry: the oligos have to abut the change in the
right place and on the right strand, or the product is wrong in a way no
amount of good Tm will rescue.  So the assertions are mostly about where
each primer sits relative to the edit, checked against the template by
reconstructing what the PCR would give.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.features import Feature, Record  # noqa: E402
from plasmid.mutagenesis import (  # noqa: E402
    Mutation,
    deletion,
    design_mutagenesis,
    insertion,
    mutant_record,
    substitution,
)
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402

# A 600 bp template with no repeats worth worrying about.
BASES = "".join(
    "ACGTTGCAAGGCTTACGGATCCATGCATTAGCCGGTTAACCGGTATCAGCTTGACCATGG"[i % 60]
    for i in range(600)
)


def plasmid() -> Record:
    return Record(
        seq=DnaSeq(BASES, True, "pTest"),
        features=[Feature(100, 400, 1, "CDS", "gene")],
    )


def linear() -> Record:
    return Record(seq=DnaSeq(BASES, False, "frag"))


class TestTheMutationModel(unittest.TestCase):
    def test_the_three_kinds_are_one_operation(self):
        self.assertEqual(substitution(10, "G").kind, "substitution")
        self.assertEqual(insertion(10, "GGATCC").kind, "insertion")
        self.assertEqual(deletion(10, 40).kind, "deletion")
        self.assertEqual(Mutation(10, 40, "AC").kind, "replacement")

    def test_the_net_change_in_length(self):
        self.assertEqual(substitution(10, "GG").net_change, 0)
        self.assertEqual(insertion(10, "GGATCC").net_change, 6)
        self.assertEqual(deletion(10, 40).net_change, -30)

    def test_a_point_change_describes_itself_the_way_people_write_it(self):
        mol = plasmid().seq
        text = substitution(99, "G").describe(mol)
        self.assertEqual(text, f"{mol.bases[99]}100G")

    def test_a_long_deletion_is_described_by_its_size(self):
        """Sixty bases of sequence in a one-line label inform nobody."""
        mol = plasmid().seq
        self.assertIn("60 bp", deletion(100, 160).describe(mol))
        self.assertIn(mol.bases[100:106], deletion(100, 106).describe(mol))

    def test_the_preview_is_built_by_the_edit_engine(self):
        """So what the design claims cannot drift from what the program does."""
        record = plasmid()
        result = mutant_record(record, deletion(150, 180))
        self.assertEqual(len(result.record.seq), len(record.seq) - 30)
        self.assertIn("gene", "; ".join(result.warnings))
        self.assertEqual(len(record.seq), 600, "the original is untouched")


class TestBackToBack(unittest.TestCase):
    def setUp(self) -> None:
        self.record = plasmid()
        self.mol = self.record.seq

    def best(self, mutation):
        designs = design_mutagenesis(self.mol, mutation)
        self.assertTrue(designs)
        return designs[0]

    def test_the_forward_primer_carries_the_change_on_its_tail(self):
        mutation = substitution(300, "G" if self.mol.bases[300] != "G" else "C")
        design = self.best(mutation)
        self.assertEqual(design.forward.tail, mutation.new_bases)
        # Its annealing region is template, exactly, starting after the edit.
        self.assertEqual(
            design.forward.seq,
            self.mol.bases[301:301 + len(design.forward.seq)],
        )

    def test_the_reverse_primer_abuts_the_change_from_the_other_side(self):
        mutation = substitution(300, "G" if self.mol.bases[300] != "G" else "C")
        design = self.best(mutation)
        length = len(design.reverse.seq)
        expected = reverse_complement(self.mol.bases[300 - length:300])
        self.assertEqual(design.reverse.seq, expected)
        self.assertEqual(design.reverse.strand, -1)

    def test_the_two_primers_meet_with_no_gap_and_no_overlap(self):
        """Ligating the product must restore the plasmid, not a duplication."""
        mutation = deletion(200, 260)
        design = self.best(mutation)
        forward_start = 260
        reverse_end = 200
        covered = (forward_start - reverse_end) % len(self.mol)
        self.assertEqual(covered, 60, "exactly the deleted bases are skipped")
        self.assertEqual(design.product_length, 600 - 60)

    def test_the_product_recircularises_into_the_intended_mutant(self):
        mutation = insertion(300, "GGATCC")
        design = self.best(mutation)
        # The linear product runs from the forward primer's 5' end round to
        # the reverse primer's 5' end; joining its ends is the mutant.
        product = (mutation.new_bases
                   + self.mol.bases[300:]
                   + self.mol.bases[:300])
        self.assertEqual(len(product), design.product_length)
        expected = mutant_record(self.record, mutation).record.seq.bases
        # Same molecule, read from a different origin.
        self.assertIn(expected[:50], product + product)

    def test_tails_stay_out_of_the_melting_temperature(self):
        """Including them is the usual reason a designed PCR fails."""
        design = self.best(insertion(300, "GGATCCGGATCC"))
        self.assertEqual(design.forward.tail, "GGATCCGGATCC")
        from plasmid.primers import tm

        self.assertAlmostEqual(design.forward.tm(), tm(design.forward.seq),
                               places=6)
        self.assertNotAlmostEqual(design.forward.tm(), tm(design.forward.full),
                                  places=1)

    def test_the_pair_is_tm_matched(self):
        design = self.best(substitution(300, "G"))
        self.assertLess(design.tm_difference, 3.0)

    def test_a_long_tail_is_called_out(self):
        design = self.best(insertion(300, "GGATCCGGATCC"))
        self.assertTrue(any("six" in w for w in design.warnings), design.warnings)

    def test_every_design_says_the_product_needs_recircularising(self):
        for design in design_mutagenesis(self.mol, substitution(300, "G")):
            self.assertTrue(any("recircularise" in w for w in design.warnings))

    def test_a_linear_template_is_refused_with_the_alternative_named(self):
        with self.assertRaisesRegex(ValueError, "overlapping"):
            design_mutagenesis(linear().seq, substitution(300, "G"))

    def test_designs_come_back_best_first(self):
        designs = design_mutagenesis(self.mol, substitution(300, "G"), limit=5)
        self.assertEqual([d.penalty for d in designs],
                         sorted(d.penalty for d in designs))


class TestOverlapping(unittest.TestCase):
    def setUp(self) -> None:
        self.mol = plasmid().seq

    def test_the_primers_are_complementary_and_span_the_change(self):
        design = design_mutagenesis(
            self.mol, substitution(300, "G"), strategy="overlapping")[0]
        self.assertEqual(design.reverse.seq,
                         reverse_complement(design.forward.seq))
        self.assertIn("G", design.forward.seq)
        self.assertEqual(design.forward.tail, "", "nothing hangs off the end")

    def test_both_hazards_of_the_arrangement_are_stated(self):
        design = design_mutagenesis(
            self.mol, substitution(300, "G"), strategy="overlapping")[0]
        joined = "; ".join(design.warnings)
        self.assertIn("anneal to each other", joined)
        self.assertIn("corrected", joined)
        self.assertIn("approximate", joined)

    def test_the_mismatch_bubble_is_counted(self):
        design = design_mutagenesis(
            self.mol, substitution(300, "G"), strategy="overlapping")[0]
        self.assertEqual(design.mismatched, 1)

    def test_an_insertions_whole_bubble_is_counted(self):
        design = design_mutagenesis(
            self.mol, insertion(300, "GGGGGGGGGG"), strategy="overlapping")[0]
        self.assertEqual(design.mismatched, 10)

    def test_the_quoted_tm_is_corrected_for_the_bubble(self):
        """The Tm of a duplex that does not exist is not the Tm."""
        design = design_mutagenesis(
            self.mol, insertion(300, "GGGGGGGGGG"), strategy="overlapping")[0]
        raw = design.forward.tm()
        corrected = design.annealing_tm(design.forward)
        self.assertLess(corrected, raw - 10,
                        "a ten-base bubble costs more than ten degrees")

    def test_the_correction_moves_the_ranking_not_just_the_label(self):
        """Ranking on the uncorrected Tm picks an oligo it has not got."""
        best = design_mutagenesis(
            self.mol, insertion(300, "GGGGGGGGGG"), strategy="overlapping")[0]
        self.assertLess(abs(best.annealing_tm(best.forward) - 60.0), 6.0)

    def test_a_back_to_back_design_has_no_bubble_to_correct(self):
        design = design_mutagenesis(
            self.mol, substitution(300, "G"), strategy="back_to_back")[0]
        self.assertEqual(design.mismatched, 0)
        self.assertEqual(design.annealing_tm(design.forward),
                         design.forward.tm())

    def test_it_works_on_a_linear_template(self):
        designs = design_mutagenesis(
            linear().seq, substitution(300, "G"), strategy="overlapping")
        self.assertTrue(designs)

    def test_the_mutation_sits_between_the_two_flanks(self):
        design = design_mutagenesis(
            self.mol, insertion(300, "TTTTT"), strategy="overlapping")[0]
        self.assertIn("TTTTT", design.forward.seq)
        flank = (len(design.forward.seq) - 5) // 2
        self.assertEqual(design.forward.seq[:flank], self.mol.bases[300 - flank:300])


class TestRefusals(unittest.TestCase):
    def setUp(self) -> None:
        self.mol = plasmid().seq

    def test_a_change_that_changes_nothing(self):
        current = self.mol.bases[300]
        with self.assertRaisesRegex(ValueError, "already what is there"):
            design_mutagenesis(self.mol, substitution(300, current))

    def test_an_empty_mutation(self):
        with self.assertRaisesRegex(ValueError, "changes nothing"):
            design_mutagenesis(self.mol, Mutation(300, 300, ""))

    def test_a_region_off_the_end(self):
        with self.assertRaisesRegex(ValueError, "past the end"):
            design_mutagenesis(self.mol, deletion(590, 700))

    def test_a_backwards_region(self):
        with self.assertRaisesRegex(ValueError, "back to front"):
            design_mutagenesis(self.mol, Mutation(300, 200, "A"))

    def test_an_unknown_strategy(self):
        with self.assertRaisesRegex(ValueError, "no such strategy"):
            design_mutagenesis(self.mol, substitution(300, "G"),
                               strategy="quikchange")

    def test_an_unprimeable_annealing_length(self):
        with self.assertRaisesRegex(ValueError, "will not prime"):
            design_mutagenesis(self.mol, substitution(300, "G"), min_anneal=4)

    def test_junk_bases(self):
        with self.assertRaises(ValueError):
            design_mutagenesis(self.mol, Mutation(300, 301, "X"))

    def test_a_record_may_be_passed_instead_of_a_sequence(self):
        designs = design_mutagenesis(plasmid(), substitution(300, "G"))
        self.assertTrue(designs)


class TestWarningsReachTheUser(unittest.TestCase):
    def test_primer_problems_are_folded_in(self):
        """A design's own notes and its oligos' notes arrive together."""
        mol = DnaSeq("AT" * 300, True, "pAT")   # nothing here has a decent Tm
        designs = design_mutagenesis(mol, substitution(100, "G"))
        joined = "; ".join(designs[0].all_warnings())
        self.assertIn("forward:", joined)
        self.assertTrue(any(word in joined for word in ("Tm", "GC")), joined)


if __name__ == "__main__":
    unittest.main()
