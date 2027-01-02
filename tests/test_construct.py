"""Building the product of a cloning, annotations and all.

A sequence is not a construct. A product map with no features on it
tells you only how long the thing is, and the point of cloning
something into a vector is what the vector already carries.
"""

import unittest

import demo.build_demo as build_demo
from plasmid import cloning, construct
from plasmid.features import Feature
from plasmid.io_genbank import Record
from plasmid.seq import DnaSeq

# EcoRI at 2, BamHI at ~171, so two clean pieces.
SMALL = ("TTGAATTCGG" + "ACGT" * 40 + "GGATCCTT" + "TACG" * 40)


def small(name="pSmall", features=()):
    rec = Record(DnaSeq(SMALL, circular=True, name=name))
    rec.features.extend(features)
    return rec


class TestCarryingFeaturesAcrossACut(unittest.TestCase):
    """Three fates, and only one of them is reportable.

    Inside the piece: it moves with it. Through the cut: gone, and
    worth saying. In another piece: simply not this fragment's
    business, and saying so would be noise on every digest.
    """

    def setUp(self):
        self.rec = small()
        pieces = cloning.restriction_fragments(
            self.rec.seq, ["EcoRI", "BamHI"])
        self.piece = max(pieces, key=len)

    def carry(self, *features):
        return construct.carry(
            self.rec.seq, list(features), self.piece.origin,
            0, False, len(self.piece))

    def test_a_feature_inside_the_piece_moves_with_it(self):
        kept, broken = self.carry(Feature(200, 260, 1, "promoter", "p"))
        self.assertEqual([f.label for f in kept], ["p"])
        self.assertEqual(broken, [])
        self.assertEqual(kept[0].end - kept[0].start, 60)

    def test_a_feature_the_cut_went_through_is_reported(self):
        _, broken = self.carry(Feature(150, 200, 1, "CDS", "straddles"))
        self.assertEqual([f.label for f in broken], ["straddles"])

    def test_a_feature_wrapping_into_the_piece_is_reported_too(self):
        """The cut at the near end went through it just the same."""
        _, broken = self.carry(Feature(330, 20, 1, "CDS", "wraps"))
        self.assertEqual([f.label for f in broken], ["wraps"])

    def test_a_feature_in_the_other_piece_is_neither(self):
        """It is not lost -- it is on DNA that was not taken. A
        warning for every annotation on every discarded fragment
        would bury the ones that matter."""
        kept, broken = self.carry(Feature(20, 100, 1, "CDS", "elsewhere"))
        self.assertEqual(kept, [])
        self.assertEqual(broken, [])

    def test_a_flipped_piece_reverses_its_features(self):
        kept, _ = construct.carry(
            self.rec.seq, [Feature(200, 260, 1, "CDS", "f")],
            self.piece.origin, 0, True, len(self.piece))
        self.assertEqual(kept[0].strand, -1)
        # It must still sit inside the piece, measured from the far end.
        self.assertGreaterEqual(kept[0].start, 0)
        self.assertLessEqual(kept[0].end, len(self.piece))

    def test_a_strandless_feature_stays_strandless_when_flipped(self):
        kept, _ = construct.carry(
            self.rec.seq, [Feature(200, 260, 0, "misc_feature", "f")],
            self.piece.origin, 0, True, len(self.piece))
        self.assertEqual(kept[0].strand, 0)


class TestFragmentOrigins(unittest.TestCase):

    def test_a_cut_fragment_knows_where_it_came_from(self):
        """Without it a fragment is just bases, and nothing on the
        DNA it was cut from can follow it into a ligation."""
        rec = small()
        for f in cloning.restriction_fragments(rec.seq, ["EcoRI", "BamHI"]):
            with self.subTest(fragment=f.name):
                self.assertIsNotNone(f.origin)
                start, end = f.origin
                n = len(rec.seq)
                self.assertEqual(rec.seq.subseq(start, end), f.seq)

    def test_flipping_keeps_the_origin(self):
        f = cloning.restriction_fragments(small().seq, ["EcoRI"])[0]
        self.assertEqual(f.flipped().origin, f.origin)


class TestBuildingTheProduct(unittest.TestCase):

    def setUp(self):
        self.vector = build_demo.build()
        self.insert = small("pGFP", [Feature(200, 260, 1, "CDS", "gfp")])
        vf = cloning.restriction_fragments(self.vector.seq, ["EcoRI", "BamHI"])
        pf = cloning.restriction_fragments(self.insert.seq, ["EcoRI", "BamHI"])
        self.backbone = max(vf, key=len)
        self.piece = max(pf, key=len)
        self.assembly = cloning.ligate(
            [self.backbone, self.piece], circular=True)[0]

    def build(self, **kw):
        return construct.build(
            self.assembly,
            {self.backbone.name: (self.vector, self.backbone),
             self.piece.name: (self.insert, self.piece)},
            insert_from=self.piece.name, **kw)

    def test_both_pieces_are_located_in_the_product(self):
        self.assertEqual(len(self.build().placements), 2)

    def test_the_product_is_as_long_as_its_parts(self):
        built = self.build()
        self.assertEqual(len(built.record.seq),
                         len(self.backbone) + len(self.piece))

    def test_the_vectors_own_features_come_across(self):
        built = self.build()
        carried = {f.label for f in built.record.features}
        self.assertIn("AmpR", carried)
        self.assertIn("ori (pUC)", carried)

    def test_the_insert_is_labelled_as_what_the_user_said_it_is(self):
        built = self.build(insert_type="promoter", insert_label="pTet")
        match = [f for f in built.record.features if f.label == "pTet"]
        self.assertEqual(len(match), 1)
        self.assertEqual(match[0].type, "promoter")
        self.assertEqual(match[0].end - match[0].start, len(self.piece))

    def test_every_carried_feature_fits_inside_the_product(self):
        built = self.build(insert_type="CDS")
        n = len(built.record.seq)
        for f in built.record.features:
            with self.subTest(feature=f.label):
                self.assertGreaterEqual(f.start, 0)
                self.assertLessEqual(f.end, n)

    def test_features_come_out_in_order(self):
        built = self.build(insert_type="CDS")
        starts = [f.start for f in built.record.features]
        self.assertEqual(starts, sorted(starts))

    def test_a_product_with_no_placement_carries_no_features(self):
        """If the pieces cannot be found in the product sequence the
        offsets are unknown, and a feature placed from a wrong offset
        is worse than one missing: nothing about it looks wrong."""
        import dataclasses
        wrong = dataclasses.replace(self.assembly, seq="ACGT" * 50)
        built = construct.build(
            wrong,
            {self.backbone.name: (self.vector, self.backbone),
             self.piece.name: (self.insert, self.piece)},
            insert_from=self.piece.name, insert_type="CDS")
        self.assertEqual(built.placements, [])
        self.assertEqual(built.record.features, [])

    def test_the_offered_types_are_genbank_keys(self):
        """So the product saves and reopens as an ordinary annotated
        plasmid, not one carrying a label this program alone knows."""
        keys = {k for k, _ in construct.INSERT_TYPES}
        for expected in ("CDS", "promoter", "terminator", "misc_feature"):
            self.assertIn(expected, keys)


class TestTheInsertIsNotDrawnTwice(unittest.TestCase):
    """One feature goes over the whole inserted piece, to say that
    this is what came in.  Over a piece that brought its own
    annotation across it says the same thing a second time, in the
    same place -- and under the name of the molecule the piece was
    cut from, which for a piece this program made is a line of its
    own history: "...-XbaI-XhoI-515bp-amplicon-533bp" printed across
    the gene it contains.
    """

    CORE = "ATG" + "GCT" * 160 + "TAA"

    def setUp(self):
        self.vector = build_demo.build()

    def insert(self, name, annotated):
        bases = "CCCC" + "GAATTC" + self.CORE + "GGATCC" + "CCCC"
        record = Record(DnaSeq(bases, circular=False, name=name))
        if annotated:
            record.add(Feature(start=10, end=10 + len(self.CORE), strand=1,
                               type="CDS", label="TNF-A2.1"))
        return record

    def built(self, record, label=""):
        from app import api

        return api.cloning_product_record(
            self.vector, ["EcoRI", "BamHI"], None,
            record, ["EcoRI", "BamHI"], None, insert_label=label)

    def added(self, product):
        """Whatever the construct gained over the vector's own."""
        had = {(f.type, f.display_label)
               for f in self.vector.shown_features()}
        return [f for f in product.shown_features()
                if (f.type, f.display_label) not in had]

    def test_an_annotated_piece_is_marked_once(self):
        product = self.built(self.insert("a-b-c-amplicon-533bp", True))
        new = self.added(product)
        self.assertEqual([f.display_label for f in new], ["TNF-A2.1"])

    def test_the_long_name_is_nowhere_on_the_map(self):
        name = "pET-28a(+)-TNF-A2.1-XbaI-XhoI-515bp-amplicon-533bp"
        product = self.built(self.insert(name, True))
        self.assertNotIn(name, [f.display_label
                                for f in product.shown_features()])

    def test_a_bare_piece_still_gets_its_one_feature(self):
        """Nothing came across with it, so without this the insert
        is a stretch of the map with nothing said about it."""
        product = self.built(self.insert("synthesised fragment", False))
        new = self.added(product)
        self.assertEqual([f.display_label for f in new],
                         ["synthesised fragment"])
        self.assertEqual(new[0].type, "misc_feature")

    def test_a_label_somebody_typed_is_always_honoured(self):
        """They asked for it by name; this is not the program
        guessing."""
        product = self.built(self.insert("a-b-c", True), label="my insert")
        labels = [f.display_label for f in self.added(product)]
        self.assertIn("my insert", labels)
        self.assertIn("TNF-A2.1", labels)

    def test_a_small_annotation_does_not_count_as_covering_it(self):
        """A primer site at one end says nothing about the rest of
        the piece, so the piece still wants marking."""
        record = self.insert("carrier", False)
        record.add(Feature(start=12, end=40, strand=1,
                           type="primer_bind", label="fwd"))
        labels = [f.display_label for f in self.added(self.built(record))]
        self.assertIn("carrier", labels)

    def test_what_counts_as_covered_is_written_down(self):
        self.assertGreater(construct.COVERED, 0.5)
        self.assertLess(construct.COVERED, 1.0)
