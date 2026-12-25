"""Tests for sequence editing.

Editing bases is trivial; keeping the annotations truthful is not, and an
annotation that is quietly wrong is worse than a refusal, because the map
still looks right.  So most of what follows is about where features end up
-- at the boundaries, across the origin, on the minus strand -- and about
what the user is told when a feature is damaged.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.edit import (  # noqa: E402
    delete,
    insert,
    replace,
    reverse_complement_record,
    set_origin,
)
from plasmid.features import Feature, Record  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402


def circular_record() -> Record:
    """16 bp: AAAA CCCC GGGG TTTT, a CDS at 4..12 and a feature over the origin."""
    return Record(
        seq=DnaSeq("AAAACCCCGGGGTTTT", True, "pTest"),
        features=[
            Feature(4, 12, 1, "CDS", "gene"),
            Feature(14, 2, 1, "misc_feature", "wrapper"),
        ],
    )


def linear_record() -> Record:
    return Record(
        seq=DnaSeq("AAAACCCCGGGGTTTT", False, "frag"),
        features=[Feature(4, 12, 1, "CDS", "gene")],
    )


def labelled(record: Record) -> dict[str, tuple[int, int, int]]:
    return {
        f.display_label: (f.start, f.end, f.strand) for f in record.features
    }


class TestTheOriginalIsNeverTouched(unittest.TestCase):
    """Every operation returns a new record, so undo is just keeping the old."""

    def test_insert_leaves_the_input_alone(self):
        record = circular_record()
        before_bases = record.seq.bases
        before_features = labelled(record)

        result = insert(record, 8, "NNN")

        self.assertEqual(record.seq.bases, before_bases)
        self.assertEqual(labelled(record), before_features)
        self.assertNotEqual(result.record.seq.bases, before_bases)

    def test_qualifiers_are_copied_not_shared(self):
        record = circular_record()
        record.features[0].qualifiers["note"] = ["original"]
        result = insert(record, 0, "N")
        result.record.features[0].qualifiers["note"].append("added later")
        self.assertEqual(record.features[0].qualifiers["note"], ["original"])


class TestInsertionBoundaries(unittest.TestCase):
    """At the start the feature slides; at the end it does not; inside it grows."""

    def test_inside_a_feature_it_grows(self):
        result = insert(circular_record(), 8, "NNN")
        self.assertEqual(result.record.seq.bases, "AAAACCCCNNNGGGGTTTT")
        self.assertEqual(labelled(result.record)["gene"], (4, 15, 1))
        self.assertIn("grew from 8 to 11 bp", "; ".join(result.warnings))

    def test_at_the_start_the_feature_slides_along(self):
        result = insert(circular_record(), 4, "NNN")
        self.assertEqual(labelled(result.record)["gene"], (7, 15, 1))
        self.assertEqual(result.warnings, [], "sliding is not worth a warning")

    def test_at_the_end_the_feature_does_not_grow(self):
        result = insert(circular_record(), 12, "NNN")
        self.assertEqual(labelled(result.record)["gene"], (4, 12, 1))
        self.assertEqual(result.warnings, [])

    def test_before_a_feature_it_shifts_by_the_whole_insert(self):
        result = insert(circular_record(), 0, "NN")
        self.assertEqual(labelled(result.record)["gene"], (6, 14, 1))

    def test_after_a_feature_nothing_moves(self):
        result = insert(linear_record(), 16, "NN")
        self.assertEqual(labelled(result.record)["gene"], (4, 12, 1))

    def test_inside_the_arm_of_a_feature_crossing_the_origin(self):
        result = insert(circular_record(), 15, "NNN")
        self.assertEqual(labelled(result.record)["wrapper"], (14, 2, 1))
        self.assertIn("wrapper: grew from 4 to 7 bp", result.warnings)

    def test_an_insertion_before_a_wrapping_feature_shifts_both_edges(self):
        """Inserting in its other arm moves the far edge as well."""
        result = insert(circular_record(), 1, "NN")
        self.assertEqual(labelled(result.record)["wrapper"], (16, 4, 1))
        self.assertIn("grew from 4 to 6 bp", "; ".join(result.warnings))

    def test_the_inserted_bases_are_validated(self):
        with self.assertRaises(ValueError):
            insert(circular_record(), 4, "ACGTX")
        with self.assertRaisesRegex(ValueError, "nothing to insert"):
            insert(circular_record(), 4, "   ")

    def test_whitespace_and_case_are_tolerated(self):
        result = insert(linear_record(), 0, "ac gt\n")
        self.assertTrue(result.record.seq.bases.startswith("ACGT"))

    def test_a_position_off_a_linear_molecule_is_refused(self):
        with self.assertRaises(IndexError):
            insert(linear_record(), 99, "A")


class TestDeletion(unittest.TestCase):
    def test_a_feature_inside_the_deletion_is_removed_and_reported(self):
        result = delete(circular_record(), 4, 12)
        self.assertNotIn("gene", labelled(result.record))
        self.assertEqual(result.removed, ["gene"])
        self.assertIn("gene: deleted entirely", result.warnings)

    def test_a_feature_partly_inside_is_truncated_and_reported(self):
        result = delete(circular_record(), 6, 10)
        self.assertEqual(labelled(result.record)["gene"], (4, 8, 1))
        self.assertEqual(result.truncated, ["gene"])
        self.assertIn("shortened from 8 to 4 bp", "; ".join(result.warnings))

    def test_a_feature_after_the_deletion_slides_back(self):
        result = delete(circular_record(), 0, 2)
        self.assertEqual(labelled(result.record)["gene"], (2, 10, 1))

    def test_a_feature_before_the_deletion_does_not_move(self):
        result = delete(linear_record(), 12, 16)
        self.assertEqual(labelled(result.record)["gene"], (4, 12, 1))

    def test_deleting_across_the_origin_renumbers_and_says_so(self):
        result = delete(circular_record(), 14, 2)
        self.assertEqual(result.record.seq.bases, "AACCCCGGGGTT")
        self.assertEqual(result.origin_shift, 14)
        self.assertIn("renumbered", "; ".join(result.warnings))
        # The CDS keeps its own bases, at their new numbers.
        start, end, _ = labelled(result.record)["gene"]
        self.assertEqual(result.record.seq.bases[start:end], "CCCCGGGG")

    def test_deleting_one_arm_of_a_wrapping_feature_keeps_the_other(self):
        result = delete(circular_record(), 14, 16)
        self.assertEqual(labelled(result.record)["wrapper"], (0, 2, 1))
        self.assertIn("shortened from 4 to 2 bp", "; ".join(result.warnings))

    def test_an_empty_or_impossible_span_is_refused(self):
        with self.assertRaisesRegex(ValueError, "nothing would be deleted"):
            delete(circular_record(), 4, 4)
        with self.assertRaisesRegex(ValueError, "whole molecule"):
            delete(linear_record(), 0, 16)
        with self.assertRaises(ValueError):
            delete(linear_record(), 10, 4)


class TestReadingFrameAndTranslation(unittest.TestCase):
    """A CDS can survive an edit and still be nonsense; say so."""

    def setUp(self) -> None:
        self.record = circular_record()
        self.record.features[0].qualifiers["translation"] = ["MKV"]

    def test_an_insertion_of_one_base_shifts_the_frame(self):
        warnings = "; ".join(insert(self.record, 8, "A").warnings)
        self.assertIn("reading frame is shifted", warnings)

    def test_an_insertion_of_three_bases_does_not(self):
        warnings = "; ".join(insert(self.record, 8, "AAA").warnings)
        self.assertNotIn("reading frame", warnings)

    def test_a_deletion_of_two_bases_shifts_the_frame(self):
        warnings = "; ".join(delete(self.record, 8, 10).warnings)
        self.assertIn("reading frame is shifted", warnings)

    def test_a_stale_translation_is_dropped_not_displayed(self):
        """Feature.translation prefers the stored protein, so it must go."""
        result = insert(self.record, 8, "AAA")
        gene = result.record.features[0]
        self.assertNotIn("translation", gene.qualifiers)
        self.assertIn("stored translation dropped", "; ".join(result.warnings))

    def test_an_untouched_feature_keeps_its_translation(self):
        result = insert(self.record, 14, "AAA")
        gene = next(f for f in result.record.features if f.display_label == "gene")
        self.assertEqual(gene.qualifiers["translation"], ["MKV"])


class TestReplace(unittest.TestCase):
    def test_a_replacement_of_equal_length_keeps_the_molecule_size(self):
        record = linear_record()
        result = replace(record, 4, 8, "TTTT")
        self.assertEqual(result.record.seq.bases, "AAAATTTTGGGGTTTT")
        self.assertEqual(len(result.record.seq), len(record.seq))

    def test_replacing_a_whole_feature_removes_it(self):
        """The new bases are new DNA, not a shorter version of the old gene."""
        result = replace(circular_record(), 4, 12, "TTT")
        self.assertNotIn("gene", labelled(result.record))
        self.assertEqual(result.removed, ["gene"])

    def test_replacing_inside_a_feature_keeps_it_and_warns(self):
        record = linear_record()
        record.features[0].qualifiers["translation"] = ["MK"]
        result = replace(record, 6, 8, "AA")
        gene = result.record.features[0]
        self.assertEqual((gene.start, gene.end), (4, 12))
        self.assertNotIn("translation", gene.qualifiers,
                         "same length, different protein")

    def test_an_empty_replacement_is_a_deletion(self):
        result = replace(linear_record(), 4, 8, "")
        self.assertEqual(result.record.seq.bases, "AAAAGGGGTTTT")


class TestSetOrigin(unittest.TestCase):
    def test_the_molecule_is_renumbered_not_changed(self):
        record = circular_record()
        result = set_origin(record, 8)
        self.assertEqual(result.record.seq.bases, "GGGGTTTTAAAACCCC")
        self.assertEqual(len(result.record.seq), len(record.seq))
        self.assertEqual(result.origin_shift, 8)

    def test_features_follow_the_numbering(self):
        result = set_origin(circular_record(), 8)
        self.assertEqual(labelled(result.record)["gene"], (12, 4, 1))
        bases = result.record.seq.bases
        self.assertEqual(bases[12:] + bases[:4], "CCCCGGGG",
                         "the CDS still covers its own bases")

    def test_a_feature_can_stop_wrapping(self):
        result = set_origin(circular_record(), 14)
        self.assertEqual(labelled(result.record)["wrapper"], (0, 4, 1))

    def test_renumbering_to_the_current_origin_changes_nothing(self):
        result = set_origin(circular_record(), 0)
        self.assertEqual(result.record.seq.bases, "AAAACCCCGGGGTTTT")
        self.assertEqual(result.warnings, [])

    def test_a_linear_molecule_cannot_be_renumbered(self):
        with self.assertRaisesRegex(ValueError, "circular"):
            set_origin(linear_record(), 4)


class TestReverseComplement(unittest.TestCase):
    def test_the_sequence_and_the_features_both_flip(self):
        record = Record(
            seq=DnaSeq("AAAACCCCGGGGTTTA", False, "frag"),
            features=[Feature(0, 4, 1, "CDS", "left")],
        )
        result = reverse_complement_record(record)
        self.assertEqual(result.record.seq.bases, "TAAACCCCGGGGTTTT")
        self.assertEqual(labelled(result.record)["left"], (12, 16, -1))

    def test_a_minus_strand_feature_becomes_plus(self):
        record = Record(
            seq=DnaSeq("AAAACCCCGGGGTTTT", False, "frag"),
            features=[Feature(4, 8, -1, "CDS", "rev")],
        )
        result = reverse_complement_record(record)
        self.assertEqual(labelled(result.record)["rev"], (8, 12, 1))

    def test_a_strandless_feature_keeps_strand_zero(self):
        record = Record(
            seq=DnaSeq("AAAACCCC", False, "frag"),
            features=[Feature(0, 4, 0, "misc_feature", "site")],
        )
        result = reverse_complement_record(record)
        self.assertEqual(labelled(result.record)["site"], (4, 8, 0))

    def test_the_extracted_feature_sequence_is_unchanged(self):
        """The point of flipping: the gene reads the same, from the other side."""
        record = Record(
            seq=DnaSeq("AAAACCCGGGTTTTAC", True, "p"),
            features=[Feature(4, 10, 1, "CDS", "gene")],
        )
        before = record.features[0].extract(record.seq)
        result = reverse_complement_record(record)
        after = result.record.features[0].extract(result.record.seq)
        self.assertEqual(before, after)


class TestEditsCompose(unittest.TestCase):
    def test_an_edit_can_be_undone_by_keeping_the_old_record(self):
        original = circular_record()
        edited = insert(original, 8, "NNNN").record
        restored = original          # what an undo stack holds
        self.assertEqual(restored.seq.bases, "AAAACCCCGGGGTTTT")
        self.assertEqual(len(edited.seq), 20)

    def test_a_sequence_of_edits_keeps_the_feature_over_its_own_bases(self):
        record = circular_record()
        gene_bases = record.features[0].extract(record.seq)

        step = insert(record, 0, "GGG")       # before everything
        step = insert(step.record, 2, "AA")   # still before the gene
        step = delete(step.record, 20, 21)    # after the gene
        gene = next(f for f in step.record.features if f.display_label == "gene")
        self.assertEqual(gene.extract(step.record.seq), gene_bases)


if __name__ == "__main__":
    unittest.main()
