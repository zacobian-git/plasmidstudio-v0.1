"""Tests for .ab1 reading, alignment and clone validation."""

from __future__ import annotations

import random
import struct
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo  # noqa: E402
from plasmid import align as aln  # noqa: E402
from plasmid.io_ab1 import (  # noqa: E402
    Ab1Error,
    Trace,
    mott_trim,
    read_ab1,
    read_ab1_bytes,
    trimmed_bases,
    write_ab1,
    write_ab1_bytes,
)
from plasmid.seq import DnaSeq, reverse_complement  # noqa: E402


def make_trace(name: str, seq: str, seed: int = 1,
               low_quality_at: tuple[int, ...] = ()) -> Trace:
    """A trace with a realistic quality profile: bad ends, good middle."""
    rng = random.Random(seed)
    n = len(seq)
    head, tail = min(25, n // 4), min(60, n // 4)
    qualities = (
        [rng.randint(5, 15) for _ in range(head)]
        + [rng.randint(45, 58) for _ in range(max(n - head - tail, 0))]
        + [rng.randint(4, 16) for _ in range(tail)]
    )[:n]
    while len(qualities) < n:
        qualities.append(50)
    for position in low_quality_at:
        if 0 <= position < n:
            qualities[position] = 8
    return Trace(bases=seq, qualities=qualities, sample_name=name)


class TestAbifParsing(unittest.TestCase):
    def setUp(self) -> None:
        rng = random.Random(11)
        self.bases = "".join(rng.choice("ACGT") for _ in range(700))
        self.qualities = [rng.randint(5, 60) for _ in range(700)]
        self.channels = {b: [rng.randint(0, 2000) for _ in range(1400)]
                         for b in "GATC"}
        self.trace = Trace(
            bases=self.bases, qualities=self.qualities,
            sample_name="clone-A7", channels=self.channels,
        )

    def test_round_trip_preserves_everything(self):
        back = read_ab1_bytes(write_ab1_bytes(self.trace))
        self.assertEqual(back.bases, self.bases)
        self.assertEqual(back.qualities, self.qualities)
        self.assertEqual(back.sample_name, "clone-A7")
        for base in "GATC":
            self.assertEqual(back.channels[base], self.channels[base])

    def test_round_trip_through_a_file(self):
        import tempfile

        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "read.ab1"
            write_ab1(self.trace, path)
            back = read_ab1(path)
        self.assertEqual(back.bases, self.bases)
        self.assertEqual(str(back.path), str(path))

    def test_written_file_has_the_abif_magic(self):
        blob = write_ab1_bytes(self.trace)
        self.assertEqual(blob[:4], b"ABIF")

    def test_quality_bytes_above_127_stay_positive(self):
        """The spec's signed byte would make a high Phred score negative."""
        trace = Trace(bases="ACGT", qualities=[200, 130, 10, 0])
        back = read_ab1_bytes(write_ab1_bytes(trace))
        self.assertEqual(back.qualities, [200, 130, 10, 0])

    def test_rejects_a_file_that_is_not_abif(self):
        with self.assertRaises(Ab1Error):
            read_ab1_bytes(b"NOTABIF" + b"\x00" * 300)

    def test_rejects_a_truncated_file(self):
        with self.assertRaises(Ab1Error):
            read_ab1_bytes(b"ABIF")

    def test_rejects_an_empty_directory(self):
        with self.assertRaises(Ab1Error):
            read_ab1_bytes(b"ABIF" + b"\x00" * 300)

    def test_rejects_a_directory_pointing_past_the_end(self):
        """Garbage in must not become plausible bases out."""
        blob = bytearray(write_ab1_bytes(self.trace))
        blob[6 + 20:6 + 24] = struct.pack(">i", 10_000_000)
        with self.assertRaises(Ab1Error):
            read_ab1_bytes(bytes(blob))

    def test_a_trace_with_no_bases_is_refused(self):
        with self.assertRaises(Ab1Error):
            read_ab1_bytes(write_ab1_bytes(Trace(bases="")))

    def test_mean_quality(self):
        trace = Trace(bases="ACGT", qualities=[10, 20, 30, 40])
        self.assertEqual(trace.mean_quality, 25.0)
        self.assertEqual(Trace(bases="ACGT").mean_quality, 0.0)


class TestQualityTrimming(unittest.TestCase):
    def test_mott_removes_bad_head_and_tail(self):
        qualities = [5] * 30 + [50] * 500 + [6] * 150
        start, end = mott_trim(qualities, cutoff=20)
        self.assertTrue(25 <= start <= 35, start)
        self.assertTrue(520 <= end <= 545, end)

    def test_a_single_bad_base_does_not_end_the_read(self):
        """A fixed window would cut here; Mott's algorithm should not."""
        qualities = [50] * 200 + [2] + [50] * 200
        start, end = mott_trim(qualities, cutoff=20)
        self.assertEqual(start, 0)
        self.assertEqual(end, 401)

    def test_an_entirely_bad_read_yields_nothing(self):
        self.assertEqual(mott_trim([3] * 200, cutoff=20), (0, 0))

    def test_no_quality_data_returns_the_whole_read(self):
        trace = Trace(bases="ACGT" * 50)
        sequence, start, end = trimmed_bases(trace)
        self.assertEqual(sequence, trace.bases)
        self.assertEqual((start, end), (0, len(trace.bases)))

    def test_trimmed_bases_matches_its_own_coordinates(self):
        trace = make_trace("t", "".join(
            random.Random(3).choice("ACGT") for _ in range(600)))
        sequence, start, end = trimmed_bases(trace)
        self.assertEqual(sequence, trace.bases[start:end])


class TestAlignment(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.record = build_demo.build()
        cls.mol = cls.record.seq

    def test_perfect_read_places_exactly(self):
        result = aln.align(self.mol, self.mol.bases[1200:1900])
        self.assertIsNotNone(result)
        self.assertEqual(result.ref_start, 1200)
        self.assertEqual(result.ref_end, 1900)
        self.assertEqual(result.identity, 1.0)
        self.assertEqual(result.differences, [])

    def test_reverse_strand_read_is_found(self):
        query = reverse_complement(self.mol.bases[2000:2600])
        result = aln.align(self.mol, query)
        self.assertEqual(result.strand, -1)
        self.assertEqual(result.ref_start, 2000)
        self.assertEqual(result.identity, 1.0)

    def test_point_mutations_are_located_precisely(self):
        read = list(self.mol.bases[1200:1900])
        expected = {}
        for offset in (100, 300, 500):
            original = read[offset]
            replacement = next(b for b in "ACGT" if b != original)
            read[offset] = replacement
            expected[1200 + offset] = (original, replacement)

        result = aln.align(self.mol, "".join(read))
        found = {d.ref_position: (d.ref_base, d.read_base)
                 for d in result.differences if d.kind == "mismatch"}
        self.assertEqual(found, expected)

    def test_single_base_deletion(self):
        read = self.mol.bases[1200:1500] + self.mol.bases[1501:1900]
        result = aln.align(self.mol, read)
        kinds = [d.kind for d in result.differences]
        self.assertEqual(kinds, ["deletion"])
        self.assertGreater(result.identity, 0.99)

    def test_single_base_insertion(self):
        """Regression: a band centred on column 0 broke this completely.

        With the band mis-centred, a seed that underestimated the start by
        one base pushed the true alignment outside the band, and a single
        inserted base produced 162 spurious differences at 78% identity.
        """
        read = self.mol.bases[1200:1500] + "G" + self.mol.bases[1500:1899]
        result = aln.align(self.mol, read)
        kinds = [d.kind for d in result.differences]
        self.assertEqual(kinds, ["insertion"])
        self.assertGreater(result.identity, 0.99)

    def test_alignment_survives_an_inaccurate_seed(self):
        """The band must tolerate seed error in both directions."""
        for delta in (-20, -5, -1, 0, 1, 5, 20):
            result = aln.banded_align(
                self.mol.bases, self.mol.bases[1200:1900], 1200 + delta, band=30
            )
            self.assertIsNotNone(result, f"failed at offset {delta:+}")
            self.assertEqual(result.ref_start, 1200, f"offset {delta:+}")
            self.assertEqual(result.identity, 1.0, f"offset {delta:+}")

    def test_read_across_the_origin(self):
        read = self.mol.subseq(len(self.mol) - 300, 400)
        result = aln.align(self.mol, read)
        self.assertIsNotNone(result)
        self.assertGreater(result.identity, 0.99)

    def test_unrelated_sequence_does_not_align(self):
        rng = random.Random(7)
        junk = "".join(rng.choice("ACGT") for _ in range(600))
        result = aln.align(self.mol, junk)
        self.assertTrue(result is None or result.identity < 0.9)

    def test_empty_input_is_safe(self):
        self.assertIsNone(aln.align(self.mol, ""))
        self.assertIsNone(aln.align("", "ACGT"))


class TestCloneValidation(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.record = build_demo.build()
        cls.mol = cls.record.seq

    def _mutated(self, offset: int) -> str:
        bases = list(self.mol.bases[800:1600])
        bases[offset] = next(b for b in "ACGT" if b != bases[offset])
        return "".join(bases)

    def test_a_correct_clone_passes(self):
        trace = make_trace("clone-1", self.mol.bases[800:1600])
        report = aln.validate_clone(self.record, [trace])
        self.assertTrue(report.passed)
        self.assertTrue(report.results[0].passed)

    def test_a_real_mutation_fails_and_is_located(self):
        trace = make_trace("clone-2", self._mutated(400))
        report = aln.validate_clone(self.record, [trace])
        self.assertFalse(report.passed)
        confident = report.results[0].confident_differences
        self.assertEqual(len(confident), 1)
        self.assertEqual(confident[0].ref_position, 1200)
        self.assertGreaterEqual(confident[0].quality, 30)

    def test_a_low_quality_mismatch_does_not_fail_the_clone(self):
        """Same base changed, but the read is untrustworthy there.

        This is the distinction the whole feature exists for: calling a
        sequencing artefact a mutation sends people to re-pick colonies for
        no reason.
        """
        trace = make_trace("clone-3", self._mutated(400), low_quality_at=(400,))
        report = aln.validate_clone(self.record, [trace])
        result = report.results[0]
        self.assertTrue(result.passed)
        self.assertTrue(result.differences, "the difference should still be seen")
        self.assertEqual(result.confident_differences, [])

    def test_a_reverse_strand_read_passes(self):
        query = reverse_complement(self.mol.bases[2000:2800])
        report = aln.validate_clone(self.record, [make_trace("clone-4", query)])
        self.assertTrue(report.results[0].passed)

    def test_an_unrelated_read_is_reported_not_crashed_on(self):
        rng = random.Random(4)
        junk = "".join(rng.choice("ACGT") for _ in range(800))
        report = aln.validate_clone(self.record, [make_trace("clone-5", junk)])
        result = report.results[0]
        self.assertIsNone(result.alignment)
        self.assertFalse(result.passed)
        self.assertIn("no matching region", result.note)

    def test_plain_name_sequence_pairs_are_accepted(self):
        report = aln.validate_clone(
            self.record, [("read-A", self.mol.bases[800:1600])]
        )
        self.assertTrue(report.results[0].passed)

    def test_a_mutation_in_a_plain_read_fails_the_clone(self):
        """A read with no quality data must not be waved through.

        Plain bases carry no Phred scores, so every difference in one looks
        exactly like a difference the chemistry could explain.  Dismissing
        them on that basis passed clones that plainly disagreed with the
        construct -- the one outcome this feature exists to prevent.
        """
        report = aln.validate_clone(self.record, [("read-B", self._mutated(400))])
        result = report.results[0]
        self.assertFalse(result.passed)
        self.assertFalse(report.passed)
        self.assertEqual(len(result.confident_differences), 1)
        difference = result.confident_differences[0]
        self.assertEqual(difference.ref_position, 1200)
        self.assertIsNone(difference.quality, "no trace means no score")
        self.assertIn("Q?", difference.describe())

    def test_a_read_off_the_wrong_reference_never_passes(self):
        """Below the identity threshold the verdict is not 'no differences'.

        Such a read disagrees in hundreds of places, and in a trace many of
        them land in low-quality stretches.  Judging it only by its
        confident differences therefore let a read that is not this
        construct at all come back as a verified clone.
        """
        bases = list(self.mol.bases[800:1600])
        for position in range(300, len(bases), 4):  # clean head, junk tail
            bases[position] = next(b for b in "ACGT" if b != bases[position])
        trace = make_trace("clone-wrong", "".join(bases))

        report = aln.validate_clone(self.record, [trace])
        result = report.results[0]
        self.assertIsNotNone(result.alignment)
        self.assertLess(result.alignment.identity, 0.90)
        self.assertFalse(result.identity_ok)
        self.assertFalse(result.passed)
        self.assertFalse(report.passed)
        self.assertIn("is this the right reference?", result.note)

    def test_a_poorly_matching_read_still_reports_its_quality(self):
        """The evidence must not be thrown away with the verdict.

        Differences in a low-identity read used to be returned without
        their Phred scores, so the report could say a clone was wrong
        without showing how well the read was read.
        """
        bases = list(self.mol.bases[800:1600])
        for position in range(300, len(bases), 4):
            bases[position] = next(b for b in "ACGT" if b != bases[position])
        report = aln.validate_clone(self.record, [make_trace("c", "".join(bases))])
        qualities = [d.quality for d in report.results[0].differences]
        self.assertTrue(qualities)
        self.assertTrue(all(q is not None for q in qualities))
        self.assertTrue(any(q >= 30 for q in qualities))

    def test_a_deletion_reports_its_quality_too(self):
        """Every difference states its confidence, deletions included."""
        difference = aln.Difference(
            "deletion", 41, "G", "-", 7, quality=44
        )
        self.assertIn("Q44", difference.describe())
        self.assertTrue(difference.is_confident)

    def test_coverage_is_reported_so_gaps_are_visible(self):
        """A clone is not verified where nobody looked."""
        trace = make_trace("partial", self.mol.bases[800:1600])
        report = aln.validate_clone(self.record, [trace])
        fraction = report.coverage_fraction()
        self.assertGreater(fraction, 0.1)
        self.assertLess(fraction, 1.0)
        self.assertIn("not checked", report.summary())

    def test_an_unreadable_read_is_handled(self):
        trace = Trace(bases="ACGT" * 100, qualities=[3] * 400, sample_name="bad")
        report = aln.validate_clone(self.record, [trace])
        self.assertFalse(report.results[0].passed)

    def test_differences_render_as_features(self):
        trace = make_trace("clone-2", self._mutated(400))
        report = aln.validate_clone(self.record, [trace])
        features = aln.differences_as_features(report)
        self.assertEqual(len(features), 1)
        self.assertEqual(features[0].type, "variation")
        self.assertEqual(features[0].start, 1200)

    def test_a_whole_plate_of_reads_is_quick(self):
        """96 colonies is the real batch size."""
        import time

        traces = [make_trace(f"well-{i}", self.mol.bases[800:1600], seed=i)
                  for i in range(96)]
        started = time.perf_counter()
        report = aln.validate_clone(self.record, traces)
        elapsed = time.perf_counter() - started
        self.assertEqual(len(report.results), 96)
        self.assertLess(elapsed, 30.0, f"96 reads took {elapsed:.1f}s")


class TestAReadWithNoChromatogramBehindIt(unittest.TestCase):
    """validate_clone takes ``(name, sequence)`` pairs as well as
    parsed files, because not every sequencing provider sends .ab1
    and a plain read is still worth checking.

    The JSON layer asked every read for its channels to decide
    whether a chromatogram could be shown, which a plain pair does
    not have. One pasted read crashed the whole report instead of
    being listed as a read with no peaks to show.
    """

    @classmethod
    def setUpClass(cls):
        from app import api
        cls.api = api
        cls.record = build_demo.build()
        cls.bases = str(cls.record.seq)

    def test_a_pasted_read_is_reported(self):
        out = self.api.validate_json(
            self.record, traces=[("pasted", self.bases[1000:1700])],
            failures=[])
        self.assertEqual(len(out["results"]), 1)
        self.assertTrue(out["results"][0]["passed"])

    def test_it_says_there_is_no_chromatogram(self):
        out = self.api.validate_json(
            self.record, traces=[("pasted", self.bases[1000:1700])],
            failures=[])
        self.assertFalse(out["results"][0]["has_trace"])

    def test_a_change_in_a_pasted_read_is_still_found(self):
        read = self.bases[2000:2600]
        swapped = "A" if read[300] != "A" else "C"
        read = read[:300] + swapped + read[301:]
        out = self.api.validate_json(
            self.record, traces=[("mutant", read)], failures=[])
        self.assertFalse(out["passed"])
        differences = out["results"][0]["differences"]
        self.assertEqual(len(differences), 1)
        self.assertEqual(differences[0]["display_position"], 2301)
        self.assertTrue(differences[0]["confident"])

    def test_coverage_counts_only_what_was_read(self):
        """A clone is not verified where nobody looked."""
        out = self.api.validate_json(
            self.record, traces=[("pasted", self.bases[1000:1700])],
            failures=[])
        self.assertAlmostEqual(out["coverage"], 700 / len(self.bases), places=3)


if __name__ == "__main__":
    unittest.main()
