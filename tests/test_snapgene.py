"""Tests for SnapGene .dna import.

The fixtures are built here rather than committed as binary blobs: a
checked-in .dna would be somebody else's file, the repository stays
readable, and a test that builds the bytes states the format it is
asserting about instead of hiding it.

These fixtures are not a substitute for real files.  The reader was
developed against a set of genuine SnapGene files, and
``tools/check_snapgene.py`` re-runs that check against any folder of
them -- including the translation cross-check, which is what actually
proves the coordinate conversion.
"""

from __future__ import annotations

import struct
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid.io_genbank import ORIGINAL_LOCATION, write_genbank  # noqa: E402
from plasmid.io_snapgene import (  # noqa: E402
    COOKIE,
    SnapGeneError,
    looks_like_snapgene,
    read_packets,
    read_snapgene,
    read_snapgene_file,
    strip_html,
)
from plasmid.seq import translate  # noqa: E402


# -- fixture building ---------------------------------------------------


def packet(kind: int, payload: bytes) -> bytes:
    return bytes([kind]) + struct.pack(">I", len(payload)) + payload


def header(kind: int = 1) -> bytes:
    return packet(9, COOKIE + struct.pack(">HHH", kind, 15, 20))


def dna_packet(bases: str, circular: bool = False, flags: int = 0x02) -> bytes:
    if circular:
        flags |= 0x01
    return packet(0, bytes([flags]) + bases.encode("ascii"))


def features_packet(body: str) -> bytes:
    xml = f'<?xml version="1.0"?><Features nextValidID="9">{body}</Features>'
    return packet(10, xml.encode("utf-8"))


def build(
    bases: str = "ACGT" * 50,
    circular: bool = False,
    features: str = "",
    extra: bytes = b"",
    kind: int = 1,
) -> bytes:
    out = header(kind) + dna_packet(bases, circular)
    if features:
        out += features_packet(features)
    return out + extra


SIMPLE = (
    '<Feature recentID="0" name="gene A" type="CDS" directionality="1">'
    '<Segment range="11-40" color="#ccffcc" type="standard"/>'
    '<Q name="note"><V text="&lt;html&gt;&lt;body&gt;a &lt;i&gt;test&lt;/i&gt; '
    'gene&lt;/body&gt;&lt;/html&gt;"/></Q>'
    "</Feature>"
)


class TestSniffing(unittest.TestCase):
    def test_a_real_header_is_recognised(self):
        self.assertTrue(looks_like_snapgene(build()))

    def test_text_formats_are_not(self):
        self.assertFalse(looks_like_snapgene(b">seq\nACGT\n"))
        self.assertFalse(looks_like_snapgene(b"LOCUS       pUC19  2686 bp"))

    def test_sniffing_answers_for_any_bytes(self):
        """The open route calls this before it knows what it has."""
        for data in (b"", b"\x09", b"\x09\x00\x00\x00\x0eSnap", bytes(200)):
            self.assertFalse(looks_like_snapgene(data))

    def test_the_cookie_must_be_in_the_first_packet(self):
        """A file that merely contains the word SnapGene is not one."""
        self.assertFalse(looks_like_snapgene(b"x" * 20 + COOKIE))


class TestPackets(unittest.TestCase):
    def test_packets_are_split_by_their_length_fields(self):
        packets = read_packets(build(features=SIMPLE))
        self.assertEqual([p.type for p in packets], [9, 0, 10])

    def test_a_truncated_packet_is_refused(self):
        data = build()[:-5]
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(data)
        self.assertIn("truncated", str(caught.exception))

    def test_a_trailing_fragment_is_refused(self):
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(build() + b"\x0a\x00")
        self.assertIn("mid-packet", str(caught.exception))

    def test_packets_know_their_own_name(self):
        packets = read_packets(build(features=SIMPLE))
        self.assertEqual([p.name for p in packets],
                         ["file header", "DNA", "features"])


class TestWhatIsRefused(unittest.TestCase):
    def test_a_file_that_is_not_snapgene(self):
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(b"LOCUS       pUC19  2686 bp    DNA     circular")
        self.assertIn("not a SnapGene file", str(caught.exception))

    def test_an_empty_file(self):
        with self.assertRaises(SnapGeneError):
            read_snapgene(b"")

    def test_a_protein_file_says_so(self):
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(build(kind=2))
        self.assertIn("protein", str(caught.exception))

    def test_a_file_with_no_sequence(self):
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(header())
        self.assertIn("no DNA sequence", str(caught.exception))

    def test_a_compressed_sequence_names_the_way_out(self):
        """We cannot decompress it, so the message has to be actionable."""
        data = header() + packet(1, b"\xfd7zXZ")
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(data)
        message = str(caught.exception)
        self.assertIn("compressed", message)
        self.assertIn("GenBank", message)

    def test_text_passed_instead_of_bytes(self):
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene("not bytes")
        self.assertIn("binary", str(caught.exception))

    def test_a_non_nucleotide_sequence(self):
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(build(bases="ACGTZZZZ"))
        self.assertIn("not readable DNA", str(caught.exception))

    def test_entity_declarations_are_not_expanded(self):
        """ElementTree expands entities; a file we did not write may abuse that."""
        bomb = (
            '<!DOCTYPE Features [<!ENTITY a "xxxxxxxxxx">'
            '<!ENTITY b "&a;&a;&a;&a;&a;&a;&a;&a;&a;&a;">]>'
            '<Features><Feature name="&b;" type="CDS">'
            '<Segment range="1-10"/></Feature></Features>'
        )
        data = header() + dna_packet("ACGT" * 50) + packet(10, bomb.encode())
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(data)
        self.assertIn("entities", str(caught.exception))


class TestSequence(unittest.TestCase):
    def test_topology_comes_from_the_flags_byte(self):
        self.assertTrue(read_snapgene(build(circular=True)).seq.circular)
        self.assertFalse(read_snapgene(build(circular=False)).seq.circular)

    def test_topology_is_recorded_as_known(self):
        """Unlike FASTA, a .dna file states its topology; say so."""
        record = read_snapgene(build(circular=True))
        self.assertEqual(record.metadata["topology_source"], "the file")

    def test_the_sequence_is_read_and_upper_cased(self):
        record = read_snapgene(build(bases="acgtacgt"))
        self.assertEqual(record.seq.bases, "ACGTACGT")

    def test_methylation_flags_are_kept(self):
        data = header() + dna_packet("ACGT" * 50, circular=True, flags=0x02 | 0x04 | 0x08)
        record = read_snapgene(data)
        self.assertEqual(record.metadata["methylated"], "Dam, Dcm")

    def test_single_stranded_is_noted(self):
        data = header() + dna_packet("ACGT" * 50, flags=0x00)
        self.assertEqual(read_snapgene(data).metadata["strandedness"],
                         "single-stranded")

    def test_double_stranded_is_not_noted(self):
        """The usual case should not clutter the panel."""
        self.assertNotIn("strandedness", read_snapgene(build()).metadata)

    def test_the_name_comes_from_the_caller(self):
        """SnapGene keeps the construct name in the file name, not the file."""
        self.assertEqual(read_snapgene(build(), name="pUC19").seq.name, "pUC19")


class TestFeatures(unittest.TestCase):
    def setUp(self):
        self.record = read_snapgene(build(features=SIMPLE))

    def test_one_based_inclusive_becomes_zero_based_half_open(self):
        feature = self.record.features[0]
        self.assertEqual((feature.start, feature.end), (10, 40))
        self.assertEqual(feature.length(self.record.seq), 30)

    def test_the_name_type_strand_and_colour_survive(self):
        feature = self.record.features[0]
        self.assertEqual(feature.label, "gene A")
        self.assertEqual(feature.type, "CDS")
        self.assertEqual(feature.strand, 1)
        self.assertEqual(feature.color, "#ccffcc")

    def test_html_in_a_qualifier_becomes_plain_text(self):
        self.assertEqual(self.record.features[0].qualifiers["note"],
                         ["a test gene"])

    def test_the_original_html_is_kept_for_tracing(self):
        self.assertIn("_html_note", self.record.features[0].qualifiers)

    def test_directionality_two_is_the_minus_strand(self):
        body = ('<Feature name="r" type="CDS" directionality="2">'
                '<Segment range="5-9"/></Feature>')
        feature = read_snapgene(build(features=body)).features[0]
        self.assertEqual(feature.strand, -1)

    def test_no_directionality_is_strandless(self):
        body = '<Feature name="x" type="misc_feature"><Segment range="5-9"/></Feature>'
        self.assertEqual(read_snapgene(build(features=body)).features[0].strand, 0)

    def test_bidirectional_is_strandless_and_says_why(self):
        body = ('<Feature name="x" type="misc_feature" directionality="3">'
                '<Segment range="5-9"/></Feature>')
        feature = read_snapgene(build(features=body)).features[0]
        self.assertEqual(feature.strand, 0)
        self.assertEqual(feature.qualifiers["_direction"], ["both strands"])

    def test_a_qualifier_can_hold_an_integer(self):
        body = ('<Feature name="x" type="CDS"><Segment range="5-9"/>'
                '<Q name="codon_start"><V int="1"/></Q></Feature>')
        feature = read_snapgene(build(features=body)).features[0]
        self.assertEqual(feature.qualifiers["codon_start"], ["1"])

    def test_a_feature_with_no_range_is_reported_not_dropped(self):
        body = '<Feature name="ghost" type="CDS"></Feature>'
        record = read_snapgene(build(features=body))
        self.assertEqual(record.features, [])
        self.assertIn("ghost", record.metadata["import_notes"])

    def test_a_feature_past_the_end_is_reported_not_dropped(self):
        body = '<Feature name="over" type="CDS"><Segment range="190-400"/></Feature>'
        record = read_snapgene(build(bases="ACGT" * 50, features=body))
        self.assertEqual(record.features, [])
        self.assertIn("past the end", record.metadata["import_notes"])

    def test_an_unreadable_range_is_refused(self):
        body = '<Feature name="x" type="CDS"><Segment range="five-nine"/></Feature>'
        with self.assertRaises(SnapGeneError) as caught:
            read_snapgene(build(features=body))
        self.assertIn("five-nine", str(caught.exception))


class TestOriginSpanningFeatures(unittest.TestCase):
    """The case the GenBank reader was once wrong about; get it right here."""

    def test_a_wrapping_range_becomes_a_wrapping_feature(self):
        body = '<Feature name="ori" type="rep_origin"><Segment range="190-10"/></Feature>'
        record = read_snapgene(build(bases="ACGT" * 50, circular=True, features=body))
        feature = record.features[0]
        self.assertEqual((feature.start, feature.end), (189, 10))
        self.assertTrue(feature.wraps(record.seq))
        self.assertEqual(feature.length(record.seq), 21)

    def test_a_wrapping_range_on_a_linear_molecule_is_refused_loudly(self):
        body = '<Feature name="ori" type="rep_origin"><Segment range="190-10"/></Feature>'
        record = read_snapgene(build(bases="ACGT" * 50, circular=False, features=body))
        self.assertEqual(record.features, [])
        self.assertIn("linear", record.metadata["import_notes"])

    def test_a_whole_circle_feature_is_reported_not_silently_empty(self):
        """3-2 on a 10 bp circle is all ten bases, and start == end is none.

        The engine has no representation for it, so the only two options are
        a feature that measures zero everywhere and a named omission.
        """
        body = '<Feature name="all" type="misc_feature"><Segment range="3-2"/></Feature>'
        record = read_snapgene(build(bases="A" * 10, circular=True, features=body))
        self.assertEqual(record.features, [])
        self.assertIn("all", record.metadata["import_notes"])
        self.assertIn("every base", record.metadata["import_notes"])

    def test_a_whole_circle_written_the_plain_way_is_reported_too(self):
        """1-10 on a 10 bp circle is the same feature, spelled differently."""
        body = '<Feature name="whole" type="misc_feature"><Segment range="1-10"/></Feature>'
        record = read_snapgene(build(bases="A" * 10, circular=True, features=body))
        self.assertEqual(record.features, [])
        self.assertIn("every base", record.metadata["import_notes"])

    def test_a_full_length_feature_on_a_linear_molecule_is_fine(self):
        """Only the circular case is ambiguous; do not refuse the linear one."""
        body = '<Feature name="whole" type="misc_feature"><Segment range="1-10"/></Feature>'
        record = read_snapgene(build(bases="A" * 10, circular=False, features=body))
        self.assertEqual(record.features[0].length(record.seq), 10)


class TestSplitFeatures(unittest.TestCase):
    def setUp(self):
        body = (
            '<Feature name="split" type="CDS" directionality="1">'
            '<Segment range="11-20" type="standard"/>'
            '<Segment range="21-30" type="gap"/>'
            '<Segment range="31-40" type="standard"/>'
            "</Feature>"
        )
        self.record = read_snapgene(build(features=body))
        self.feature = self.record.features[0]

    def test_the_outermost_bounds_are_used(self):
        self.assertEqual((self.feature.start, self.feature.end), (10, 40))

    def test_the_exact_location_is_preserved(self):
        self.assertEqual(self.feature.qualifiers[ORIGINAL_LOCATION],
                         ["join(11..20,31..40)"])

    def test_the_gap_segment_is_not_a_piece_of_the_feature(self):
        self.assertNotIn("21..30", self.feature.qualifiers[ORIGINAL_LOCATION][0])

    def test_the_colour_comes_from_a_real_segment_not_the_gap(self):
        body = (
            '<Feature name="s" type="CDS">'
            '<Segment range="11-20" color="noColor" type="gap"/>'
            '<Segment range="21-30" color="#ff0000" type="standard"/>'
            "</Feature>"
        )
        self.assertEqual(read_snapgene(build(features=body)).features[0].color,
                         "#ff0000")

    def test_a_segmented_translation_loses_its_separators(self):
        """A comma is not an amino acid, and /translation must stay valid."""
        body = (
            '<Feature name="s" type="CDS">'
            '<Segment range="1-12" type="standard"/>'
            '<Segment range="13-24" type="standard"/>'
            '<Q name="translation"><V text="MKV,QWE"/></Q>'
            "</Feature>"
        )
        feature = read_snapgene(build(features=body)).features[0]
        self.assertEqual(feature.qualifiers["translation"], ["MKVQWE"])
        self.assertEqual(feature.qualifiers["_segmented_translation"], ["MKV,QWE"])
        self.assertNotIn(",", write_genbank(
            read_snapgene(build(features=body))).split("/translation=")[1][:20])


class TestPrimers(unittest.TestCase):
    def primers(self, body: str) -> bytes:
        xml = f'<?xml version="1.0"?><Primers nextValidID="2">{body}</Primers>'
        return packet(5, xml.encode("utf-8"))

    def test_a_primer_becomes_a_primer_bind_feature(self):
        body = (
            '<Primer name="M13-F" sequence="GTAAAACGACGGCCAGT">'
            '<BindingSite location="21-37" boundStrand="0" meltingTemperature="55"/>'
            "</Primer>"
        )
        record = read_snapgene(build(extra=self.primers(body)))
        feature = record.features[0]
        self.assertEqual(feature.type, "primer_bind")
        self.assertEqual(feature.label, "M13-F")
        self.assertEqual((feature.start, feature.end), (20, 37))
        self.assertEqual(feature.strand, 1)
        self.assertIn("GTAAAACGACGGCCAGT", feature.qualifiers["note"][0])
        self.assertEqual(feature.qualifiers["_tm"], ["55"])

    def test_the_bottom_strand_is_the_minus_strand(self):
        body = ('<Primer name="R" sequence="ACGT">'
                '<BindingSite location="21-37" boundStrand="1"/></Primer>')
        record = read_snapgene(build(extra=self.primers(body)))
        self.assertEqual(record.features[0].strand, -1)

    def test_the_simplified_duplicate_site_is_not_imported_twice(self):
        """SnapGene writes every site twice; drawing both doubles the map."""
        body = (
            '<Primer name="M13-F" sequence="ACGT">'
            '<BindingSite location="21-37" boundStrand="0"/>'
            '<BindingSite simplified="1" location="21-37" boundStrand="0"/>'
            "</Primer>"
        )
        record = read_snapgene(build(extra=self.primers(body)))
        self.assertEqual(len(record.features), 1)

    def test_a_primer_that_binds_nowhere_is_reported_not_invented(self):
        body = '<Primer name="orphan" sequence="ACGT"></Primer>'
        record = read_snapgene(build(extra=self.primers(body)))
        self.assertEqual(record.features, [])
        self.assertIn("orphan", record.metadata["import_notes"])

    def test_two_sites_for_one_primer_are_both_drawn(self):
        body = (
            '<Primer name="M13-F" sequence="ACGT">'
            '<BindingSite location="21-37" boundStrand="0"/>'
            '<BindingSite location="101-117" boundStrand="1"/>'
            "</Primer>"
        )
        record = read_snapgene(build(extra=self.primers(body)))
        self.assertEqual(len(record.features), 2)


class TestNotes(unittest.TestCase):
    def notes(self, body: str) -> bytes:
        return packet(6, f"<Notes>{body}</Notes>".encode("utf-8"))

    def test_the_description_is_read_and_unwrapped(self):
        data = build(extra=self.notes(
            "<Description>&lt;html>&lt;body>A test plasmid&lt;/body>&lt;/html>"
            "</Description>"))
        self.assertEqual(read_snapgene(data).description, "A test plasmid")

    def test_provenance_fields_are_kept(self):
        data = build(extra=self.notes(
            "<UUID>abc-123</UUID><CreatedBy>A Scientist</CreatedBy>"
            "<Type>Synthetic</Type>"
            '<Created UTC="12:1:19">2019.8.3</Created>'))
        metadata = read_snapgene(data).metadata
        self.assertEqual(metadata["snapgene_uuid"], "abc-123")
        self.assertEqual(metadata["created_by"], "A Scientist")
        self.assertEqual(metadata["snapgene_type"], "Synthetic")
        self.assertEqual(metadata["created"], "2019.8.3")

    def test_an_accession_becomes_the_record_accession(self):
        data = build(extra=self.notes("<AccessionNumber>NC_001416</AccessionNumber>"))
        record = read_snapgene(data)
        self.assertEqual(record.accession, "NC_001416")
        self.assertNotIn("accession", record.metadata)


class TestNothingIsDroppedQuietly(unittest.TestCase):
    def test_unread_packets_are_counted_and_named(self):
        data = build(extra=packet(7, b"history") + packet(18, b"trace")
                     + packet(18, b"trace2"))
        unread = read_snapgene(data).metadata["snapgene_unread"]
        self.assertIn("history tree", unread)
        self.assertIn("sequence trace x2", unread)

    def test_a_file_with_nothing_extra_says_nothing(self):
        self.assertNotIn("snapgene_unread", read_snapgene(build()).metadata)

    def test_an_unknown_packet_type_is_still_counted(self):
        data = build(extra=packet(99, b"?"))
        self.assertIn("type 99", read_snapgene(data).metadata["snapgene_unread"])

    def test_a_second_sequence_packet_is_reported(self):
        data = build() + dna_packet("TTTT")
        record = read_snapgene(data)
        self.assertEqual(len(record.seq), 200)
        self.assertIn("2 sequence packets", record.metadata["import_notes"])


class TestStripHtml(unittest.TestCase):
    def test_tags_go_and_text_stays(self):
        self.assertEqual(strip_html("<html><body><i>bla</i> gene</body></html>"),
                         "bla gene")

    def test_fragment_comments_go(self):
        self.assertEqual(
            strip_html("<body><!--StartFragment-->text<!--EndFragment-->&#10;&#10;"
                       "</body>"),
            "text")

    def test_a_line_break_becomes_a_space(self):
        self.assertEqual(strip_html("one<br>two"), "one two")

    def test_plain_text_is_left_alone(self):
        self.assertEqual(strip_html("05/09/2017,Alex Primers 1,37"),
                         "05/09/2017,Alex Primers 1,37")


class TestFiles(unittest.TestCase):
    def test_reading_from_disk_names_the_molecule_after_the_file(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "pFA-KanMX4.dna"
            path.write_bytes(build(circular=True, features=SIMPLE))
            record = read_snapgene_file(path)
            self.assertEqual(record.seq.name, "pFA-KanMX4")
            self.assertEqual(record.name, "pFA-KanMX4")


class TestItSurvivesTheRestOfTheEngine(unittest.TestCase):
    """An import nothing else can use is not an import."""

    def test_a_round_trip_through_genbank_keeps_the_wrapping_feature(self):
        from plasmid.io_genbank import read_genbank

        body = ('<Feature name="ori" type="rep_origin" directionality="1">'
                '<Segment range="190-10"/></Feature>')
        record = read_snapgene(build(bases="ACGT" * 50, circular=True,
                                     features=body), name="p1")
        again = read_genbank(write_genbank(record))
        self.assertTrue(again.seq.circular)
        self.assertEqual((again.features[0].start, again.features[0].end), (189, 10))

    def test_an_imported_cds_translates(self):
        body = ('<Feature name="cds" type="CDS" directionality="1">'
                '<Segment range="1-6"/></Feature>')
        record = read_snapgene(build(bases="ATGAAA" + "CGT" * 10, features=body))
        self.assertEqual(translate(record.features[0].extract(record.seq)), "MK")


if __name__ == "__main__":
    unittest.main()
