"""Tests for open reading frame finding.

The fixtures are built by hand rather than randomly: an ORF finder is easy
to write so that it is roughly right, and only exact coordinates catch the
off-by-one and the strand flip.

``GCT`` is the filler codon throughout because its reverse complement,
``AGC``, contains no stop and no ATG -- so a planted ORF does not create a
phantom one on the other strand.  ``TAA`` is the spacer for the same
reason in reverse: it stops every frame on the top strand, while its
complement ``TTA`` offers nothing to start from.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.io_genbank import read_genbank, write_genbank  # noqa: E402
from plasmid.features import Record  # noqa: E402
from plasmid.orfs import (  # noqa: E402
    STOP_CODONS,
    find_orfs,
    longest_orf,
    orfs_as_features,
)
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402

SPACER = "TAA" * 10          # 30 bp, stops every top-strand frame
ORF_DNA = "ATG" + "GCT" * 58 + "TAA"   # 60 codons: 59 residues plus a stop


class TestFindingOnALinearMolecule(unittest.TestCase):
    def setUp(self) -> None:
        self.mol = DnaSeq(SPACER + ORF_DNA + SPACER, False, "insert")

    def test_the_planted_orf_is_found_with_exact_coordinates(self):
        orfs = find_orfs(self.mol, min_aa=50)
        self.assertEqual(len(orfs), 1)
        orf = orfs[0]
        self.assertEqual((orf.start, orf.end), (30, 210))
        self.assertEqual(orf.strand, 1)
        self.assertEqual(orf.length, 180, "the span includes the stop codon")
        self.assertEqual(orf.aa_length, 59, "the protein does not")
        self.assertEqual(orf.start_codon, "ATG")
        self.assertEqual(orf.stop_codon, "TAA")
        self.assertTrue(orf.has_stop)
        self.assertFalse(orf.wraps_origin)

    def test_the_translation_is_the_protein_without_the_stop(self):
        orf = find_orfs(self.mol, min_aa=50)[0]
        protein = orf.protein(self.mol)
        self.assertEqual(protein, "M" + "A" * 58)
        self.assertNotIn("*", protein)
        self.assertEqual(len(protein), orf.aa_length)

    def test_an_orf_on_the_minus_strand_is_located_on_the_top_strand(self):
        """The span describes the map, the translation describes the gene."""
        mol = DnaSeq(reverse_complement(SPACER + ORF_DNA + SPACER), False, "rc")
        orfs = find_orfs(mol, min_aa=50)
        self.assertEqual(len(orfs), 1)
        orf = orfs[0]
        self.assertEqual(orf.strand, -1)
        self.assertEqual((orf.start, orf.end), (30, 210))
        self.assertEqual(orf.protein(mol), "M" + "A" * 58)

    def test_a_frame_running_off_the_end_is_reported_as_unfinished(self):
        """Sequencing into a gene from one side is an ordinary result."""
        mol = DnaSeq(SPACER + "ATG" + "GCT" * 70, False, "partial")
        orfs = [o for o in find_orfs(mol, min_aa=50) if o.strand == 1]
        self.assertEqual(len(orfs), 1)
        self.assertFalse(orfs[0].has_stop)
        self.assertEqual(orfs[0].stop_codon, "")
        self.assertEqual(orfs[0].start, 30)
        self.assertEqual(orfs[0].aa_length, 71)

    def test_a_molecule_too_short_to_hold_a_codon_pair(self):
        self.assertEqual(find_orfs(DnaSeq("ATGA", False, "tiny")), [])


class TestOneOrfPerStop(unittest.TestCase):
    """Nested starts are counted, not listed."""

    def setUp(self) -> None:
        # Two in-frame ATGs, 30 bases apart, sharing one stop.
        self.mol = DnaSeq(
            SPACER + "ATG" + "GCT" * 9 + "ATG" + "GCT" * 48 + "TAA" + SPACER,
            False, "nested",
        )

    def test_only_the_longest_form_is_reported(self):
        orfs = find_orfs(self.mol, min_aa=50)
        self.assertEqual(len(orfs), 1, "the internal ATG must not open a second ORF")
        self.assertEqual(orfs[0].start, 30)

    def test_the_internal_start_is_still_counted(self):
        orf = find_orfs(self.mol, min_aa=50)[0]
        self.assertEqual(orf.in_frame_starts, 2)


class TestThresholdsAndStartCodons(unittest.TestCase):
    def test_min_aa_filters_by_residues_not_bases(self):
        mol = DnaSeq(SPACER + "ATG" + "GCT" * 28 + "TAA" + SPACER, False, "small")
        self.assertEqual(len(find_orfs(mol, min_aa=29)), 1)
        self.assertEqual(find_orfs(mol, min_aa=30), [])

    def test_alternative_start_codons_are_off_by_default(self):
        mol = DnaSeq(SPACER + "GTG" + "GCT" * 58 + "TAA" + SPACER, False, "gtg")
        self.assertEqual(find_orfs(mol, min_aa=50), [])

        orfs = find_orfs(mol, min_aa=50, start_codons=("ATG", "GTG"))
        self.assertEqual(len(orfs), 1)
        self.assertEqual(orfs[0].start_codon, "GTG")

    def test_one_strand_only_when_asked(self):
        mol = DnaSeq(reverse_complement(SPACER + ORF_DNA + SPACER), False, "rc")
        self.assertEqual(find_orfs(mol, min_aa=50, both_strands=False), [])

    def test_bad_arguments_are_refused(self):
        mol = DnaSeq(ORF_DNA, False, "x")
        with self.assertRaises(ValueError):
            find_orfs(mol, min_aa=0)
        with self.assertRaisesRegex(ValueError, "not codons"):
            find_orfs(mol, start_codons=("ATGA",))

    def test_the_stop_codon_set_is_the_standard_one(self):
        self.assertEqual(STOP_CODONS, frozenset({"TAA", "TAG", "TGA"}))


class TestCircularMolecules(unittest.TestCase):
    def test_an_orf_crossing_the_origin_is_found_once(self):
        """The case a linear scan misses, and a doubled scan double-counts."""
        # 90 bases of the ORF sit at the end of the molecule, 90 at the start.
        bases = ORF_DNA[90:] + SPACER + ORF_DNA[:90]
        mol = DnaSeq(bases, True, "pWrap")

        orfs = [o for o in find_orfs(mol, min_aa=50) if o.strand == 1]
        self.assertEqual(len(orfs), 1, "an origin-spanning ORF must be reported once")
        orf = orfs[0]
        self.assertTrue(orf.wraps_origin)
        self.assertGreater(orf.start, orf.end, "a wrapping span runs start > end")
        self.assertEqual(orf.start, len(mol) - 90)
        self.assertEqual(orf.end, 90)
        self.assertEqual(orf.length, 180)
        self.assertEqual(orf.protein(mol), "M" + "A" * 58)

    def test_the_same_orf_is_not_reported_twice_on_a_circle(self):
        mol = DnaSeq(SPACER + ORF_DNA + SPACER, True, "pPlain")
        starts = [(o.start, o.strand) for o in find_orfs(mol, min_aa=50)]
        self.assertEqual(len(starts), len(set(starts)))
        self.assertIn((30, 1), starts)

    def test_nor_when_the_length_is_not_a_whole_number_of_codons(self):
        """The case the tidy fixture above cannot catch.

        The circular scan runs over two copies so a frame can continue
        past the origin.  When the length is not a multiple of three the
        second copy's codon grid is offset from the first, so an ORF
        beginning at the very start of the molecule comes round again in
        a different frame -- the same ORF, listed twice, which would draw
        two arcs on the map and add two features if both were kept.
        """
        # 182 bases: not a multiple of 3, and the ORF starts at base 0.
        bases = ORF_DNA + SPACER + "AT"
        self.assertEqual(len(bases) % 3, 2, "fixture must not be codon-aligned")
        mol = DnaSeq(bases, True, "pOffset")

        orfs = [o for o in find_orfs(mol, min_aa=50) if o.strand == 1]
        spans = [(o.start, o.end) for o in orfs]
        self.assertEqual(len(spans), len(set(spans)), f"duplicates in {spans}")
        self.assertIn((0, 180), spans)

    def test_a_frame_with_no_stop_anywhere_is_left_out(self):
        """A circle has no end to run off, so there is nothing to report.

        Such an ORF would cover the whole molecule, and a span whose start
        equals its end reads as empty everywhere else in the engine.
        """
        mol = DnaSeq("ATG" + "GCT" * 99, True, "pEndless")
        self.assertEqual(find_orfs(mol, min_aa=10), [])


class TestOrdering(unittest.TestCase):
    def test_longest_first(self):
        mol = DnaSeq(
            SPACER + "ATG" + "GCT" * 58 + "TAA"
            + SPACER + "ATG" + "GCT" * 98 + "TAA" + SPACER,
            False, "two",
        )
        orfs = find_orfs(mol, min_aa=50)
        self.assertEqual([o.aa_length for o in orfs], [99, 59])
        self.assertEqual(longest_orf(mol, min_aa=50).aa_length, 99)

    def test_longest_orf_is_none_when_there_is_nothing(self):
        self.assertIsNone(longest_orf(DnaSeq(SPACER, False, "empty"), min_aa=50))


class TestAsFeatures(unittest.TestCase):
    def setUp(self) -> None:
        self.mol = DnaSeq(SPACER + ORF_DNA + SPACER, False, "insert")
        self.orfs = find_orfs(self.mol, min_aa=50)

    def test_a_kept_orf_is_labelled_as_a_prediction(self):
        feature = orfs_as_features(self.orfs, self.mol)[0]
        self.assertEqual(feature.type, "CDS")
        self.assertEqual((feature.start, feature.end), (30, 210))
        self.assertEqual(feature.strand, 1)
        self.assertIn("predicted", feature.qualifiers["note"][0])
        self.assertEqual(feature.qualifiers["inference"], ["plasmid.orfs"])
        self.assertEqual(feature.qualifiers["translation"], ["M" + "A" * 58])

    def test_an_unfinished_orf_says_so_in_its_note(self):
        mol = DnaSeq(SPACER + "ATG" + "GCT" * 70, False, "partial")
        orfs = [o for o in find_orfs(mol, min_aa=50) if o.strand == 1]
        note = orfs_as_features(orfs, mol)[0].qualifiers["note"][0]
        self.assertIn("no stop codon", note)

    def test_the_translation_is_omitted_without_a_molecule(self):
        feature = orfs_as_features(self.orfs)[0]
        self.assertNotIn("translation", feature.qualifiers)

    def test_a_kept_orf_survives_a_genbank_round_trip(self):
        """Keeping an ORF must produce a file other programs can read."""
        record = Record(seq=self.mol, features=orfs_as_features(self.orfs, self.mol))
        again = read_genbank(write_genbank(record))
        self.assertEqual(len(again.features), 1)
        kept = again.features[0]
        self.assertEqual((kept.start, kept.end), (30, 210))
        self.assertEqual(kept.type, "CDS")
        self.assertIn("predicted", kept.qualifiers["note"][0])


if __name__ == "__main__":
    unittest.main()
