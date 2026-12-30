"""Tests for the PCR prediction the API serves.

The engine's own `pcr` is covered in test_primers; this is about what
reaches the page. Two things here are easy to get wrong and expensive
when they are wrong:

The amplicon is not a slice of the template. A 5' tail is in the
product and not on the molecule, so every feature that rides along
sits that many bases further in than its position on the plasmid. Off
by the tail length is the kind of error that looks right until
somebody designs a cut site against the drawing.

And a second product is the whole reason to run this at all. The
count, and the data to draw each one, has to be complete or the
reader takes a short list for a clean PCR.
"""

from __future__ import annotations

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo  # noqa: E402
from app import api  # noqa: E402
from plasmid import primers  # noqa: E402
from plasmid.seq import reverse_complement  # noqa: E402

TAIL_F = "CGCGGATCC"
TAIL_R = "CGCGAATTC"


class PcrCase(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()
        cls.bases = cls.record.seq.bases

    def pair(self, start, end, tail_f="", tail_r=""):
        """A pair that amplifies exactly ``start``..``end``."""
        return (tail_f + self.bases[start:start + 22],
                tail_r + reverse_complement(self.bases[end - 22:end]))


class TestTheProductItself(PcrCase):

    def test_a_clean_pair_makes_one_product_of_the_span(self):
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        self.assertEqual(data["count"], 1)
        self.assertEqual(data["products"][0]["length"], 1294)

    def test_the_sequence_comes_back_not_just_its_length(self):
        """The page draws the amplicon and offers to open it; a length
        alone means a second round trip for something already known."""
        product = api.pcr_json(self.record, *self.pair(1000, 2294))["products"][0]
        self.assertEqual(len(product["seq"]), product["length"])
        self.assertEqual(product["seq"], self.bases[1000:2294])

    def test_tails_are_in_the_product_and_counted_in_its_length(self):
        data = api.pcr_json(self.record,
                            *self.pair(1000, 2294, TAIL_F, TAIL_R))
        product = data["products"][0]
        self.assertEqual(product["length"], 1294 + len(TAIL_F) + len(TAIL_R))
        self.assertEqual(product["span"], 1294)
        self.assertTrue(product["seq"].startswith(TAIL_F))
        self.assertTrue(product["seq"].endswith(reverse_complement(TAIL_R)))


class TestWhatTheAmpliconCarries(PcrCase):
    """The same mistake the cloning product made: features that are
    there but anonymous, because the name lives in the qualifiers and
    not in the raw label field."""

    def test_the_features_inside_it_come_along_named(self):
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        labels = [f["label"] for f in data["products"][0]["features"]]
        self.assertTrue(labels)
        self.assertTrue(all(labels), f"an unnamed feature: {labels}")

    def test_a_feature_the_primers_cut_through_is_reported_broken(self):
        """Half a CDS in an amplicon is the thing you want to be told,
        and dropping it silently is how it gets missed."""
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        self.assertTrue(data["products"][0]["broken"])
        self.assertTrue(all(data["products"][0]["broken"]))

    def test_a_tail_shifts_every_carried_feature_by_its_length(self):
        """The tail is in the amplicon and not on the plasmid. Getting
        this wrong puts every drawn feature nine bases out."""
        plain = api.pcr_json(self.record, *self.pair(1000, 2294))
        tailed = api.pcr_json(self.record,
                              *self.pair(1000, 2294, TAIL_F, TAIL_R))
        a = plain["products"][0]["features"]
        b = tailed["products"][0]["features"]
        self.assertEqual(len(a), len(b))
        for one, other in zip(a, b):
            self.assertEqual(other["start"], one["start"] + len(TAIL_F))
            self.assertEqual(other["end"], one["end"] + len(TAIL_F))

    def test_a_carried_feature_is_where_the_product_sequence_says(self):
        """Coordinates checked against the bases, not against the
        arithmetic that produced them."""
        data = api.pcr_json(self.record,
                            *self.pair(1000, 2294, TAIL_F, TAIL_R))
        product = data["products"][0]
        feature = product["features"][0]
        on_product = product["seq"][feature["start"]:feature["end"]]
        at = feature["start"] - len(TAIL_F) + 1000
        self.assertEqual(on_product, self.bases[at:at + len(on_product)])


class TestTheAnnealingData(PcrCase):

    def test_each_side_reports_the_two_strings_the_diagram_draws(self):
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        for side in ("forward", "reverse"):
            binding = data["products"][0][side]
            with self.subTest(side=side):
                self.assertEqual(len(binding["template"]),
                                 len(binding["primer"]))
                self.assertEqual(binding["mismatch_at"], [])
                self.assertEqual(binding["exact_3prime"], 22)

    def test_the_tail_is_held_apart_from_the_annealed_part(self):
        data = api.pcr_json(self.record,
                            *self.pair(1000, 2294, TAIL_F, TAIL_R))
        binding = data["products"][0]["forward"]
        self.assertEqual(binding["tail_seq"], TAIL_F)
        self.assertEqual(binding["tail"], len(TAIL_F))
        self.assertNotIn(TAIL_F, binding["primer"])

    def test_a_mismatch_is_reported_with_its_position(self):
        forward, reverse = self.pair(1000, 2294)
        bad = list(forward)
        bad[4] = "A" if bad[4] != "A" else "C"
        data = api.pcr_json(self.record, "".join(bad), reverse)
        binding = data["products"][0]["forward"]
        self.assertEqual(binding["mismatch_at"], [4])
        self.assertEqual(binding["mismatches"], 1)

    def test_the_melting_temperature_is_of_the_annealed_part_only(self):
        """A tail does not pair in the first cycles. Including it
        overstates the annealing temperature, which is the usual reason
        a cloning PCR designed on paper fails on the block."""
        plain = api.pcr_json(self.record, *self.pair(1000, 2294))
        tailed = api.pcr_json(self.record,
                              *self.pair(1000, 2294, TAIL_F, TAIL_R))
        self.assertEqual(plain["products"][0]["forward_tm"],
                         tailed["products"][0]["forward_tm"])


class TestTheOligosAsOrdered(PcrCase):

    def test_each_oligo_is_described_whole(self):
        forward, reverse = self.pair(1000, 2294, TAIL_F, TAIL_R)
        data = api.pcr_json(self.record, forward, reverse)
        self.assertEqual(data["forward_oligo"]["seq"], forward)
        self.assertEqual(data["forward_oligo"]["length"], len(forward))

    def test_no_melting_temperature_is_quoted_without_a_template(self):
        """Which part of an oligo anneals is not known until it has
        been laid against something. A number here would be the one
        that is wrong for every tailed primer."""
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        self.assertNotIn("tm", data["forward_oligo"])

    def test_the_conditions_the_numbers_were_computed_under_are_said(self):
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        self.assertTrue(data["conditions"])


class TestWhenItGoesWrong(PcrCase):

    def test_a_pair_that_amplifies_nothing_says_so_rather_than_guessing(self):
        data = api.pcr_json(self.record, "ACGT" * 6, "TGCA" * 6)
        self.assertEqual(data["count"], 0)
        self.assertEqual(data["products"], [])

    def test_a_primer_that_binds_everywhere_refuses(self):
        """It has to come out of the API layer, not only the engine:
        TooRepetitive is a ValueError, so the server answers 400 with
        the message rather than serving a truncated band list -- which
        would look exactly like a clean PCR."""
        from plasmid.features import Record
        from plasmid.seq import DnaSeq

        poly = Record(DnaSeq("A" * 3000, circular=True, name="poly"))
        with self.assertRaises(primers.TooRepetitive) as caught:
            api.pcr_json(poly, "A" * 20, "T" * 20)
        self.assertIn("not specific enough", str(caught.exception))


if __name__ == "__main__":
    unittest.main()


class TestTheBandsItWouldRun(PcrCase):
    """A PCR is read off a gel, and the question a gel answers is not
    how long the product is but whether there is one band or two."""

    def test_one_product_is_one_band(self):
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        self.assertEqual(len(data["gel"]), 1)
        self.assertEqual(data["gel"][0]["size"], 1294)
        self.assertEqual(data["gel"][0]["products"], 1)

    def test_products_too_close_to_tell_apart_run_as_one_band(self):
        """Claiming two distinguishable bands at 1,000 and 1,010 bp
        promises a gel nobody will see. Same 2% rule as the digest."""
        bands = api._pcr_gel_json([1000, 1010])["gel"]
        self.assertEqual(len(bands), 1)
        self.assertEqual(bands[0]["products"], 2)
        self.assertEqual(bands[0]["size"], 1005)

    def test_products_far_enough_apart_are_two_bands(self):
        bands = api._pcr_gel_json([1294, 430])["gel"]
        self.assertEqual([b["size"] for b in bands], [1294, 430])

    def test_a_band_says_which_products_run_in_it(self):
        """A band at the mean of two sizes matches neither product's
        length, so clicking it could not find them without this.

        Within a band they are largest first, like the bands
        themselves, which makes the one a click lands on the biggest
        of the co-migrating set rather than whichever happened to be
        found first."""
        bands = api._pcr_gel_json([430, 1000, 1010])["gel"]
        self.assertEqual([b["index"] for b in bands], [[2, 1], [0]])

    def test_the_largest_band_is_first(self):
        bands = api._pcr_gel_json([200, 3000, 800])["gel"]
        self.assertEqual([b["size"] for b in bands], [3000, 800, 200])

    def test_a_marker_is_chosen_and_the_reason_given(self):
        data = api.pcr_json(self.record, *self.pair(1000, 2294))
        self.assertTrue(data["ladder"]["name"])
        self.assertTrue(data["ladder"]["why"])
        self.assertTrue(data["ladder"]["choices"])

    def test_the_reason_counts_products_not_fragments(self):
        """The same gel runs two different reactions, and "2 of 3
        fragments" is the wrong noun for one that makes products."""
        why = api._pcr_gel_json([60, 40000])["ladder"]["why"]
        self.assertIn("products", why)
        self.assertNotIn("fragment", why)

    def test_a_pair_with_no_product_has_no_gel(self):
        data = api.pcr_json(self.record, "ACGT" * 6, "TGCA" * 6)
        self.assertEqual(data["gel"], [])
