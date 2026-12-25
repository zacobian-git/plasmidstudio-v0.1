"""Tests for FASTA import and export."""

from __future__ import annotations

import random
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.io_fasta import (  # noqa: E402
    FastaError,
    looks_like_fasta,
    parse_fasta,
    read_fasta,
    read_fasta_file,
    read_fasta_records,
    write_fasta,
    write_fasta_file,
)
from plasmid.features import Feature, Record  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402


class TestParsing(unittest.TestCase):
    def test_a_plain_record(self):
        record = read_fasta(">insert-1 PCR product\nACGTACGT\nTTTT\n")
        self.assertEqual(record.name, "insert-1")
        self.assertEqual(record.description, "PCR product")
        self.assertEqual(record.seq.bases, "ACGTACGTTTTT")
        self.assertFalse(record.seq.circular)

    def test_lower_case_and_ragged_lines_are_accepted(self):
        record = read_fasta(">x\nacg t\n\n  ACGT\ngg\n")
        self.assertEqual(record.seq.bases, "ACGTACGTGG")

    def test_crlf_line_endings(self):
        record = read_fasta(">x desc\r\nACGT\r\nACGT\r\n")
        self.assertEqual(record.seq.bases, "ACGTACGT")
        self.assertEqual(record.description, "desc")

    def test_old_style_semicolon_comments_are_skipped(self):
        record = read_fasta("; written by an old program\n>x\nACGT\n")
        self.assertEqual(record.seq.bases, "ACGT")

    def test_iupac_ambiguity_is_kept(self):
        self.assertEqual(read_fasta(">x\nACGTRYSWN\n").seq.bases, "ACGTRYSWN")

    def test_sequence_before_a_header_is_an_error(self):
        with self.assertRaises(FastaError):
            read_fasta("ACGTACGT\n>x\nACGT\n")

    def test_a_header_with_no_sequence_is_an_error(self):
        with self.assertRaisesRegex(FastaError, "no sequence"):
            read_fasta(">empty-well\n")

    def test_empty_input_is_an_error(self):
        with self.assertRaises(FastaError):
            read_fasta("\n\n")

    def test_parse_fasta_is_available_unvalidated(self):
        """The low-level split is public so callers can see junk themselves."""
        entries = parse_fasta(">a\nAC-GT\n>b\nACGT\n")
        self.assertEqual(entries, [("a", "AC-GT"), ("b", "ACGT")])


class TestWhatIsRefused(unittest.TestCase):
    def test_an_alignment_is_refused_rather_than_ungapped(self):
        """Stripping gaps would renumber everything after the first one."""
        with self.assertRaisesRegex(FastaError, "alignment"):
            read_fasta(">seq1\nACGT--ACGT\n")

    def test_a_protein_fasta_says_so(self):
        with self.assertRaisesRegex(FastaError, "protein"):
            read_fasta(">p53\nMEEPQSDPSVEPPLSQETFSDLWKLLPEN\n")

    def test_other_junk_characters_are_named(self):
        with self.assertRaisesRegex(FastaError, "not nucleotide characters"):
            read_fasta(">x\nACGT123\n")


class TestTopology(unittest.TestCase):
    """FASTA does not record topology, and a wrong guess changes a digest."""

    def test_the_default_is_linear_and_says_it_is_an_assumption(self):
        record = read_fasta(">x\nACGT\n")
        self.assertFalse(record.seq.circular)
        self.assertIn("assumed", record.metadata["topology_source"])

    def test_a_key_value_marker_is_honoured(self):
        record = read_fasta(">pUC19 [topology=circular]\nACGT\n")
        self.assertTrue(record.seq.circular)
        self.assertEqual(record.metadata["topology_source"], "the FASTA header")
        self.assertEqual(record.name, "pUC19")
        self.assertEqual(record.description, "", "the marker is not a description")

    def test_a_bare_word_marker_is_honoured(self):
        record = read_fasta(">pBR322 circular\nACGT\n")
        self.assertTrue(record.seq.circular)
        self.assertEqual(record.name, "pBR322")

    def test_an_explicit_linear_marker_is_honoured(self):
        record = read_fasta(">frag [topology=linear]\nACGT\n")
        self.assertFalse(record.seq.circular)
        self.assertEqual(record.metadata["topology_source"], "the FASTA header")

    def test_topology_survives_a_round_trip(self):
        """Otherwise a plasmid comes back as a linear fragment."""
        original = Record(seq=DnaSeq("ACGTACGTAA", True, "pX"))
        again = read_fasta(write_fasta(original))
        self.assertTrue(again.seq.circular)
        self.assertEqual(again.name, "pX")


class TestMultiFasta(unittest.TestCase):
    TEXT = ">a first\nACGT\n>b second\nGGGG\n>c\nTTTT\n"

    def test_every_record_is_returned(self):
        records = read_fasta_records(self.TEXT)
        self.assertEqual([r.name for r in records], ["a", "b", "c"])
        self.assertEqual(records[1].seq.bases, "GGGG")

    def test_read_fasta_refuses_to_pick_one_silently(self):
        """Opening the first of several under its own name is how the wrong
        sequence ends up on screen looking right."""
        with self.assertRaisesRegex(FastaError, "3 sequences") as caught:
            read_fasta(self.TEXT)
        self.assertIn("a", str(caught.exception))

    def test_writing_several_records(self):
        records = read_fasta_records(self.TEXT)
        text = write_fasta(records)
        self.assertEqual(text.count(">"), 3)
        self.assertEqual([r.name for r in read_fasta_records(text)],
                         ["a", "b", "c"])


class TestWriting(unittest.TestCase):
    def test_lines_are_wrapped_at_seventy_by_default(self):
        rng = random.Random(3)
        bases = "".join(rng.choice("ACGT") for _ in range(160))
        lines = write_fasta(Record(seq=DnaSeq(bases, False, "x"))).splitlines()
        self.assertEqual([len(line) for line in lines[1:]], [70, 70, 20])

    def test_the_line_length_is_settable(self):
        lines = write_fasta(Record(seq=DnaSeq("A" * 25, False, "x")), 10).splitlines()
        self.assertEqual([len(line) for line in lines[1:]], [10, 10, 5])
        with self.assertRaises(ValueError):
            write_fasta(Record(seq=DnaSeq("ACGT", False, "x")), 0)

    def test_a_bare_sequence_can_be_written(self):
        text = write_fasta(DnaSeq("ACGTACGT", False, "oligo-7"))
        self.assertTrue(text.startswith(">oligo-7"))
        self.assertIn("ACGTACGT", text)

    def test_the_text_ends_with_a_newline(self):
        self.assertTrue(write_fasta(DnaSeq("ACGT", False, "x")).endswith("\n"))

    def test_features_are_not_pretended_to_survive(self):
        """FASTA cannot hold annotations; the sequence still round-trips."""
        record = Record(seq=DnaSeq("ACGTACGTAC", True, "pY"),
                        features=[Feature(0, 4, 1, "CDS", "gfp")])
        again = read_fasta(write_fasta(record))
        self.assertEqual(again.seq.bases, record.seq.bases)
        self.assertEqual(again.features, [])


class TestFiles(unittest.TestCase):
    def test_round_trip_through_a_file(self):
        record = Record(seq=DnaSeq("ACGTACGTAA", True, "pZ"), description="a plasmid")
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "pZ.fasta"
            write_fasta_file(record, path)
            again = read_fasta_file(path)
        self.assertEqual(again.seq.bases, record.seq.bases)
        self.assertTrue(again.seq.circular)
        self.assertEqual(again.description, "a plasmid")


class TestSniffing(unittest.TestCase):
    def test_fasta_is_recognised(self):
        self.assertTrue(looks_like_fasta(">x\nACGT\n"))
        self.assertTrue(looks_like_fasta("\n\n>x\nACGT\n"))
        self.assertTrue(looks_like_fasta("; comment\n>x\nACGT\n"))

    def test_genbank_is_not(self):
        self.assertFalse(looks_like_fasta("LOCUS       pUC19  2686 bp\n//\n"))
        self.assertFalse(looks_like_fasta(""))
        self.assertFalse(looks_like_fasta("ACGTACGT\n"))


if __name__ == "__main__":
    unittest.main()
