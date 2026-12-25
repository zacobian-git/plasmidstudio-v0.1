"""Tests for automatic feature annotation."""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from plasmid import annotate  # noqa: E402
from plasmid.features import Record  # noqa: E402
from plasmid.seq import DnaSeq, reverse_complement, translate  # noqa: E402

T7 = "TAATACGACTCACTATAG"
HIS6 = "CATCACCATCACCATCAC"          # HHHHHH
FLAG = "GATTACAAGGATGACGACGATAAG"    # DYKDDDDK
LOXP = "ATAACTTCGTATAATGTATGCTATACGAAGTTAT"
FILLER = "ACGT" * 30


def check_hit(mol: DnaSeq, hit: annotate.Hit) -> bool:
    """A hit is correct when its coordinates really contain the element."""
    found = mol.subseq(hit.start, hit.end)
    if hit.known.kind == "peptide":
        coding = found if hit.strand == 1 else reverse_complement(found)
        return translate(coding) == hit.known.sequence
    return (found == hit.known.sequence
            or reverse_complement(found) == hit.known.sequence)


class TestNucleotideMatching(unittest.TestCase):
    def test_finds_a_promoter_on_the_forward_strand(self):
        mol = DnaSeq(FILLER + T7 + FILLER)
        names = {h.known.name: h for h in annotate.find_known(mol)}
        self.assertIn("T7 promoter", names)
        hit = names["T7 promoter"]
        self.assertEqual(hit.start, len(FILLER))
        self.assertEqual(hit.strand, 1)
        self.assertTrue(check_hit(mol, hit))

    def test_finds_a_promoter_on_the_reverse_strand(self):
        mol = DnaSeq(FILLER + reverse_complement(T7) + FILLER)
        hits = [h for h in annotate.find_known(mol) if h.known.name == "T7 promoter"]
        self.assertEqual(len(hits), 1)
        self.assertEqual(hits[0].strand, -1)
        self.assertTrue(check_hit(mol, hits[0]))

    def test_finds_an_element_across_the_origin(self):
        mol = DnaSeq(T7[8:] + FILLER + T7[:8], circular=True)
        hits = [h for h in annotate.find_known(mol) if h.known.name == "T7 promoter"]
        self.assertEqual(len(hits), 1)
        self.assertGreater(hits[0].start, hits[0].end, "should wrap the origin")
        self.assertTrue(check_hit(mol, hits[0]))

    def test_iupac_codes_in_a_library_entry_match(self):
        """The Kozak entry is GCCRCCATGG: R must match A and G."""
        for base in "AG":
            mol = DnaSeq(FILLER + f"GCC{base}CCATGG" + FILLER)
            names = {h.known.name for h in annotate.find_known(mol)}
            self.assertIn("Kozak sequence", names, f"R should match {base}")


class TestPeptideMatching(unittest.TestCase):
    """Tags are defined by protein, not by one DNA spelling."""

    def test_finds_a_his_tag_in_any_codon_spelling(self):
        for spelling in ("CATCACCATCACCATCAC", "CACCACCACCACCACCAC",
                         "CATCATCATCATCATCAT"):
            mol = DnaSeq(FILLER + spelling + FILLER)
            hits = [h for h in annotate.find_known(mol) if h.known.name == "6xHis"]
            self.assertTrue(hits, f"missed His6 spelled {spelling}")
            self.assertTrue(check_hit(mol, hits[0]))

    def test_finds_a_tag_on_the_reverse_strand(self):
        mol = DnaSeq(FILLER + reverse_complement(FLAG) + FILLER)
        hits = [h for h in annotate.find_known(mol) if h.known.name == "FLAG"]
        self.assertTrue(hits)
        self.assertEqual(hits[0].strand, -1)
        self.assertTrue(check_hit(mol, hits[0]))

    def test_finds_a_tag_across_the_origin(self):
        """Padding must cover the whole element, not just one codon."""
        mol = DnaSeq(HIS6[9:] + FILLER + HIS6[:9], circular=True)
        hits = [h for h in annotate.find_known(mol) if h.known.name == "6xHis"]
        self.assertTrue(hits, "an origin-spanning tag was missed")
        self.assertGreater(hits[0].start, hits[0].end)
        self.assertTrue(check_hit(mol, hits[0]))

    def test_finds_a_reverse_strand_tag_across_the_origin(self):
        rc = reverse_complement(HIS6)
        mol = DnaSeq(rc[9:] + FILLER + rc[:9], circular=True)
        hits = [h for h in annotate.find_known(mol) if h.known.name == "6xHis"]
        self.assertTrue(hits)
        self.assertEqual(hits[0].strand, -1)
        self.assertTrue(check_hit(mol, hits[0]))

    def test_every_hit_coordinate_is_self_consistent(self):
        """The broad invariant: a hit's span must contain what it claims."""
        construct = FILLER + T7 + FILLER + HIS6 + FLAG + FILLER + LOXP + FILLER
        for circular in (False, True):
            mol = DnaSeq(construct, circular=circular)
            for hit in annotate.find_known(mol):
                self.assertTrue(
                    check_hit(mol, hit),
                    f"{hit.known.name} at {hit.start}-{hit.end} "
                    f"strand {hit.strand} does not contain its element",
                )


class TestAnnotateRecord(unittest.TestCase):
    def _record(self, circular: bool = False) -> Record:
        construct = FILLER + T7 + FILLER + HIS6 + FLAG + FILLER + LOXP + FILLER
        return Record(DnaSeq(construct, circular=circular, name="test"))

    def test_adds_features_and_marks_their_provenance(self):
        record = self._record()
        added = annotate.annotate(record)
        self.assertTrue(added)
        for feature in added:
            self.assertEqual(feature.qualifiers["inference"], ["plasmid.annotate"])
            self.assertTrue(feature.label)

    def test_existing_annotation_is_not_duplicated(self):
        from plasmid.features import Feature

        record = self._record()
        record.add(Feature(len(FILLER), len(FILLER) + len(T7),
                           type="promoter", label="my T7"))
        added = annotate.annotate(record)
        self.assertNotIn("T7 promoter", [f.label for f in added],
                         "re-annotated a span that was already curated")

    def test_replace_removes_only_what_it_added(self):
        from plasmid.features import Feature

        record = self._record()
        curated = record.add(Feature(0, 20, type="misc_feature", label="hand-made"))
        annotate.annotate(record)
        annotate.annotate(record, replace=True)
        self.assertIn(curated, record.features, "a curated feature was removed")
        inferred = [f for f in record.features
                    if f.qualifiers.get("inference") == ["plasmid.annotate"]]
        labels = [f.label for f in inferred]
        self.assertEqual(len(labels), len(set(labels)), "replace left duplicates")

    def test_noisy_short_motifs_are_capped(self):
        """A 6-base motif hits by chance constantly; 400 of them help nobody."""
        import random
        rng = random.Random(3)
        bases = "".join(rng.choice("ACGT") for _ in range(20000))
        record = Record(DnaSeq(bases, name="random"))
        added = annotate.annotate(record, max_hits_per_entry=5)
        counts: dict[str, int] = {}
        for feature in added:
            counts[feature.label] = counts.get(feature.label, 0) + 1
        for label, count in counts.items():
            self.assertLessEqual(count, 5, f"{label} appeared {count} times")

    def test_annotation_survives_a_genbank_round_trip(self):
        from plasmid.io_genbank import read_genbank, write_genbank

        record = self._record(circular=True)
        added = annotate.annotate(record)
        back = read_genbank(write_genbank(record))
        self.assertEqual(len(back.features), len(record.features))
        self.assertTrue(added)


class TestLibraryFromGenBank(unittest.TestCase):
    def test_builds_entries_from_an_annotated_file(self):
        import tempfile

        from plasmid.features import Feature
        from plasmid.io_genbank import write_genbank_file

        source = Record(DnaSeq("ACGT" * 200, circular=True, name="ref"))
        source.add(Feature(10, 90, type="CDS", label="MyMarker"))

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "ref.gb"
            write_genbank_file(source, path)
            entries = annotate.load_library_from_genbank([path])

        names = {e.name for e in entries}
        self.assertIn("MyMarker", names)
        entry = next(e for e in entries if e.name == "MyMarker")
        self.assertEqual(len(entry.sequence), 80)

    def test_a_library_entry_is_then_found_in_a_new_construct(self):
        """The point of the mechanism: annotate from sequences you trust."""
        marker = "".join("ACGTTGCA"[i % 8] for i in range(90))
        entry = annotate.KnownFeature("MyMarker", marker, "CDS")
        record = Record(DnaSeq(FILLER + marker + FILLER, name="new"))
        added = annotate.annotate(record, extra=[entry])
        self.assertIn("MyMarker", [f.label for f in added])

    def test_missing_file_is_skipped_quietly(self):
        entries = annotate.load_library_from_genbank([Path("no-such-file.gb")])
        self.assertEqual(entries, [])


if __name__ == "__main__":
    unittest.main()
