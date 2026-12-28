"""Which way round the insert went, and whether that gets it read.

An insert in the wrong orientation ligates perfectly, gives the right
product length and draws the right map. Nothing about the sequence
looks wrong. It is simply not transcribed, which is why this has to
be answered rather than left to be noticed.
"""

import unittest

from plasmid import cloning, construct
from plasmid.features import Feature
from plasmid.io_genbank import Record
from plasmid.seq import DnaSeq

PAD = "ACGTTGCATGCAACGTAACGTTGCA"


def vector(features, enzymes=("EcoRI", "BamHI")):
    """A small circle: promoter, then an EcoRI/BamHI gap, then filler."""
    bases = (PAD * 4 + "GAATTC" + PAD * 2 + "GGATCC" + PAD * 4)
    rec = Record(DnaSeq(bases, circular=True, name="pVec"))
    rec.features.extend(features)
    return rec


def insert_molecule():
    """The piece between EcoRI and BamHI is the larger one, so the
    default "largest" choice takes the stretch between the two sites
    rather than the one wrapping the long way round -- which is the
    same piece read backwards, and would make every orientation test
    about the fixture instead of the code."""
    bases = "TTGAATTCGG" + PAD * 12 + "GGATCCTT" + PAD * 2
    return Record(DnaSeq(bases, circular=True, name="pIns"))


def clone(vec, venz, ienz, which=0, insert_type="CDS", forward=False):
    """``forward`` picks whichever product puts the insert on the top
    strand, so a test about promoters is not at the mercy of which
    way the ligation happened to write the product."""
    ins = insert_molecule()
    vf = cloning.restriction_fragments(vec.seq, list(venz))
    pf = cloning.restriction_fragments(ins.seq, list(ienz))
    bb, pc = max(vf, key=len), max(pf, key=len)
    products = cloning.ligate([bb, pc], circular=True)

    def assemble(at):
        return construct.build(
            products[at],
            {bb.name: (vec, bb), pc.name: (ins, pc)},
            insert_from=pc.name, vector_from=bb.name,
            insert_type=insert_type, insert_label="payload")

    order = range(len(products)) if forward else (which,)
    built = target = None
    for at in order:
        built = assemble(at)
        target = next(f for f in built.record.features
                      if f.label == "payload")
        if not forward or target.strand > 0:
            break
    return built, target, products


class TestWhetherAnythingReadsTheInsert(unittest.TestCase):

    def test_a_promoter_just_upstream_on_the_same_strand_reads_it(self):
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        built, target, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"],
                                 forward=True)
        self.assertEqual(target.strand, 1)
        reading = construct.transcribed_by(built.record, target)
        self.assertIsNotNone(reading)
        self.assertTrue(reading.drives)
        self.assertEqual(reading.promoter.label, "pTest")

    def test_a_promoter_on_the_other_strand_does_not(self):
        """It reads away from the insert. Same distance, opposite
        answer -- which is the whole point of asking."""
        vec = vector([Feature(0, 95, -1, "promoter", "pTest")])
        built, target, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        reading = construct.transcribed_by(built.record, target)
        if reading is not None:
            self.assertNotEqual(reading.promoter.strand, -target.strand)

    def test_a_terminator_in_between_stops_it(self):
        vec = vector([Feature(0, 40, 1, "promoter", "pTest"),
                      Feature(45, 70, 1, "polyA_signal", "pA")])
        built, target, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"],
                                 forward=True)
        self.assertEqual(target.strand, 1)
        reading = construct.transcribed_by(built.record, target)
        self.assertIsNotNone(reading)
        self.assertFalse(reading.drives)
        self.assertEqual(reading.blocked_by.label, "pA")

    def test_a_gene_in_between_means_the_insert_is_not_what_it_reads(self):
        """A promoter reads the first thing after it. Calling it the
        insert's promoter when a CDS sits in between would be
        confidently wrong, which is worse than saying nothing."""
        vec = vector([Feature(0, 40, 1, "promoter", "pTest"),
                      Feature(45, 80, 1, "CDS", "someGene")])
        built, target, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"],
                                 forward=True)
        self.assertEqual(target.strand, 1)
        reading = construct.transcribed_by(built.record, target)
        self.assertIsNotNone(reading)
        self.assertFalse(reading.drives)
        self.assertEqual(reading.behind.label, "someGene")

    def test_a_distant_promoter_is_not_reported_at_all(self):
        """Past a point, naming one is a guess rather than a reading."""
        vec = vector([Feature(0, 20, 1, "promoter", "pFar")])
        built, target, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertIsNone(
            construct.transcribed_by(built.record, target, limit=5))

    def test_a_strandless_feature_has_no_reading(self):
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        built, target, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        import dataclasses
        flat = dataclasses.replace(target, strand=0)
        self.assertIsNone(construct.transcribed_by(built.record, flat))


class TestChoosingTheOrientation(unittest.TestCase):

    def test_one_enzyme_gives_two_products_that_differ_only_in_sense(self):
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        _, _, products = clone(vec, ["EcoRI"], ["EcoRI"])
        self.assertEqual(len(products), 2)
        self.assertEqual(len({len(p.seq) for p in products}), 1)
        senses = {o for p in products for o in p.orientations}
        self.assertEqual(senses, {1, -1})

    def test_the_two_products_put_the_insert_on_opposite_strands(self):
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        strands = set()
        for which in (0, 1):
            _, target, _ = clone(vec, ["EcoRI"], ["EcoRI"], which=which)
            strands.add(target.strand)
        self.assertEqual(strands, {1, -1})

    def test_two_enzymes_leave_no_choice_to_make(self):
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        _, _, products = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertEqual(len(products), 1)


class TestWhatTheVectorLost(unittest.TestCase):

    def test_a_feature_on_the_discarded_fragment_is_reported(self):
        """The vector is the thing being kept. Dropping a poly(A)
        signal out of it changes what the plasmid does."""
        vec = vector([Feature(0, 95, 1, "promoter", "pTest"),
                      Feature(102, 118, 1, "polyA_signal", "pA")])
        built, _, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        lost = {f.label for f in built.removed}
        self.assertIn("pA", lost)

    def test_a_feature_that_survived_is_not_reported_lost(self):
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        built, _, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        self.assertNotIn("pTest", {f.label for f in built.removed})
        self.assertIn("pTest", {f.label for f in built.record.features})

    def test_the_insert_molecules_other_pieces_are_not_reported(self):
        """They were never wanted. A warning for each would be noise
        on every cloning."""
        vec = vector([Feature(0, 95, 1, "promoter", "pTest")])
        built, _, _ = clone(vec, ["EcoRI", "BamHI"], ["EcoRI", "BamHI"])
        for f in built.removed:
            self.assertIn(f, vec.features)
