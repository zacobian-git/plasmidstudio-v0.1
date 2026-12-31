"""What a pasted sequence gets named, and what teaches it more.

A file brings its own features; a paste brings none, so everything on
its map comes from the library.  Two things are being checked here: that
the long elements shipped with the program are traceable to the records
they were cut from, and that a copy differing by a few bases is still
found -- which is the whole reason the long half of the library exists.
"""

from __future__ import annotations

import os
import pathlib
import random
import sys
import tempfile
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
os.environ.setdefault("PLASMIDSTUDIO_DATA_DIR", tempfile.mkdtemp())

from plasmid import features_library  # noqa: E402
from plasmid.annotate import (  # noqa: E402
    APPROX_MIN_LENGTH, KnownFeature, annotate, library,
)
from plasmid.features import Feature, Record  # noqa: E402
from plasmid.io_genbank import write_genbank  # noqa: E402
from plasmid.seq import DnaSeq  # noqa: E402

FILLER = ("".join(random.Random(7).choice("ACGT") for _ in range(400)))


def mutate(bases: str, every: int, seed: int = 1) -> str:
    """The same element after a few silent differences."""
    rng = random.Random(seed)
    out = list(bases)
    for i in range(0, len(out), every):
        out[i] = rng.choice([b for b in "ACGT" if b != out[i]])
    return "".join(out)


class TestWhatIsShipped(unittest.TestCase):

    def test_every_element_says_where_it_came_from(self):
        """A base nobody can trace is a base nobody can check."""
        for entry in features_library.LIBRARY:
            with self.subTest(entry.name):
                accession, start, end, strand = \
                    features_library.SOURCES[entry.name]
                self.assertIn(accession, features_library.RECORDS)
                self.assertEqual(end - start, len(entry.sequence))
                self.assertIn(strand, (1, -1))
                self.assertIn(accession, entry.note)

    def test_the_sequences_are_dna_and_long_enough_to_mean_something(self):
        for entry in features_library.LIBRARY:
            with self.subTest(entry.name):
                self.assertFalse(set(entry.sequence) - set("ACGT"))
                self.assertGreaterEqual(len(entry.sequence), 28)

    def test_no_name_is_used_twice(self):
        names = [k.name for k in library()]
        self.assertEqual(len(names), len(set(names)),
                         "two entries would fight over one label")

    def test_the_markers_a_plasmid_map_is_labelled_with_are_there(self):
        """The list that was missing: without these a pasted vector
        annotates to a handful of six-base motifs."""
        names = {k.name for k in library()}
        for wanted in ("ori", "f1 ori", "AmpR", "AmpR promoter", "CmR",
                       "NeoR/KanR", "CMV promoter", "CMV enhancer",
                       "SV40 promoter", "SV40 poly(A) signal",
                       "bGH poly(A) signal", "lacI", "EGFP", "ccdB"):
            with self.subTest(wanted):
                self.assertIn(wanted, names)


class TestApproximateMatching(unittest.TestCase):

    def entry(self, name="AmpR"):
        return next(k for k in library() if k.name == name)

    def test_a_copy_with_scattered_differences_is_still_found(self):
        """Two AmpRs are the same gene through different subcloning.
        Exact matching finds one vector's and no other's."""
        amp = self.entry()
        record = Record(DnaSeq(FILLER + mutate(amp.sequence, 25) + FILLER,
                               name="construct"))
        labels = [f.label for f in annotate(record)]
        self.assertIn("AmpR", labels)

    def test_how_close_it_was_is_on_the_feature(self):
        """"AmpR" and "AmpR, 96% identical" are different claims."""
        amp = self.entry()
        record = Record(DnaSeq(FILLER + mutate(amp.sequence, 25) + FILLER))
        found = next(f for f in annotate(record) if f.label == "AmpR")
        notes = " ".join(found.qualifiers.get("note", []))
        self.assertRegex(notes, r"9\d\.\d% identical to the reference")

    def test_an_exact_copy_claims_nothing_about_identity(self):
        amp = self.entry()
        record = Record(DnaSeq(FILLER + amp.sequence + FILLER))
        found = next(f for f in annotate(record) if f.label == "AmpR")
        self.assertNotIn("identical",
                         " ".join(found.qualifiers.get("note", [])))

    def test_something_else_entirely_is_not_called_AmpR(self):
        rng = random.Random(11)
        noise = "".join(rng.choice("ACGT") for _ in range(3000))
        labels = [f.label for f in annotate(Record(DnaSeq(noise)))]
        self.assertNotIn("AmpR", labels)
        self.assertNotIn("ori", labels)

    def test_a_short_motif_still_has_to_match_exactly(self):
        """One base is the difference between a site and not a site."""
        operator = next(k for k in library() if k.name == "lac operator")
        self.assertLess(len(operator.sequence), APPROX_MIN_LENGTH)
        bad = operator.sequence[:5] + "A" + operator.sequence[6:]
        labels = [f.label for f in annotate(Record(DnaSeq(FILLER + bad)))]
        self.assertNotIn("lac operator", labels)

    def test_it_is_found_across_the_origin_of_a_circular_molecule(self):
        amp = self.entry()
        half = len(amp.sequence) // 2
        bases = amp.sequence[half:] + FILLER + amp.sequence[:half]
        record = Record(DnaSeq(bases, circular=True))
        self.assertIn("AmpR", [f.label for f in annotate(record)])

    def test_it_is_found_on_the_other_strand(self):
        from plasmid.seq import reverse_complement

        amp = self.entry()
        record = Record(DnaSeq(FILLER + reverse_complement(amp.sequence)))
        found = next(f for f in annotate(record) if f.label == "AmpR")
        self.assertEqual(found.strand, -1)

    def test_a_small_element_inside_a_large_one_is_still_named(self):
        """The SV40 origin sits inside the SV40 promoter. Suppressing
        the inner one as a duplicate loses the annotation people
        wanted."""
        promoter = self.entry("SV40 promoter")
        record = Record(DnaSeq(FILLER + promoter.sequence + FILLER))
        labels = {f.label for f in annotate(record)}
        self.assertIn("SV40 promoter", labels)
        self.assertIn("SV40 ori", labels)

    def test_a_curated_feature_over_the_same_span_still_wins(self):
        amp = self.entry()
        record = Record(DnaSeq(FILLER + amp.sequence + FILLER))
        record.add(Feature(len(FILLER), len(FILLER) + len(amp.sequence),
                           type="CDS", label="bla (mine)"))
        self.assertNotIn("AmpR", [f.label for f in annotate(record)])

    def test_annotating_a_real_sized_plasmid_is_not_slow(self):
        import time

        rng = random.Random(5)
        amp = self.entry()
        bases = ("".join(rng.choice("ACGT") for _ in range(6000))
                 + amp.sequence)
        record = Record(DnaSeq(bases, circular=True))
        started = time.monotonic()
        annotate(record)
        self.assertLess(time.monotonic() - started, 5.0)

    def test_what_it_adds_survives_a_genbank_round_trip(self):
        from plasmid.io_genbank import read_genbank

        amp = self.entry()
        record = Record(DnaSeq(FILLER + mutate(amp.sequence, 30) + FILLER,
                               circular=True, name="rt"))
        annotate(record)
        back = read_genbank(write_genbank(record))
        self.assertEqual(len(back.features), len(record.features))


class TestTheReferenceLibrary(unittest.TestCase):
    """Vectors the lab already has, taught to the program."""

    def setUp(self):
        self.where = tempfile.mkdtemp()
        self.old = os.environ.get("PLASMIDSTUDIO_DATA_DIR")
        os.environ["PLASMIDSTUDIO_DATA_DIR"] = self.where
        from app import library as store

        self.store = store
        store._cache = None
        store.clear()

    def tearDown(self):
        self.store.clear()
        self.store._cache = None
        if self.old is None:
            os.environ.pop("PLASMIDSTUDIO_DATA_DIR", None)
        else:
            os.environ["PLASMIDSTUDIO_DATA_DIR"] = self.old

    def vector(self, name, element, label="house promoter"):
        record = Record(DnaSeq(FILLER + element + FILLER, circular=True,
                               name=name))
        record.add(Feature(len(FILLER), len(FILLER) + len(element),
                           type="promoter", label=label))
        return (f"{name}.gb", write_genbank(record).encode("utf-8"))

    def test_it_learns_an_element_the_built_in_list_cannot_know(self):
        house = mutate(FILLER[:300], 7, seed=3)
        self.assertNotIn("house promoter",
                         [k.name for k in library()])
        result = self.store.add([self.vector("ref", house)])
        self.assertEqual(result["added"], 1)

        pasted = Record(DnaSeq("GGCATTACG" + house + "TTACGGCA"))
        labels = [f.label for f in annotate(pasted, extra=self.store.load())]
        self.assertIn("house promoter", labels)

    def test_the_commonest_spelling_of_a_name_wins(self):
        """Thirty files that agree and one that does not are thirty
        votes against one, not a race to be read first."""
        good = mutate(FILLER[:200], 11, seed=4)
        odd = mutate(good, 3, seed=9)
        self.store.add([self.vector("odd", odd),
                        self.vector("a", good), self.vector("b", good)])
        entry = next(k for k in self.store.load()
                     if k.name == "house promoter")
        self.assertEqual(entry.sequence, good)

    def test_a_file_it_cannot_read_is_named_rather_than_skipped(self):
        result = self.store.add([("broken.gb", b"not a sequence file"),
                                 self.vector("fine", FILLER[:120])])
        self.assertEqual([p["file"] for p in result["problems"]],
                         ["broken.gb"])
        self.assertEqual(result["added"], 1)

    def test_adding_again_corrects_rather_than_duplicates(self):
        first = mutate(FILLER[:200], 13, seed=5)
        second = mutate(FILLER[:200], 17, seed=6)
        self.store.add([self.vector("v1", first)])
        self.store.add([self.vector("v2", second)])
        entries = [k for k in self.store.load() if k.name == "house promoter"]
        self.assertEqual(len(entries), 1)
        self.assertEqual(entries[0].sequence, second)

    def test_a_sentence_in_a_label_field_is_not_an_element_name(self):
        self.store.add([self.vector("v", FILLER[:150], label="x" * 200)])
        self.assertEqual(self.store.load(), [])

    def test_forgetting_leaves_nothing_behind(self):
        self.store.add([self.vector("v", FILLER[:150])])
        self.assertTrue(self.store.load())
        self.assertEqual(self.store.clear(), 1)
        self.assertEqual(self.store.load(), [])
        self.assertEqual(self.store.summary()["entries"], 0)

    def test_the_dna_reader_is_used_for_a_dna_file(self):
        """A lab's references are .dna files far more often than .gb."""
        import inspect

        from plasmid import annotate as module

        source = inspect.getsource(module.load_library_from_files)
        self.assertIn("looks_like_dna", source)
        self.assertIn("read_dna", source)


if __name__ == "__main__":
    unittest.main()


class TestWhatChanceAlreadyExplains(unittest.TestCase):
    """A label that would be there whatever the sequence says nothing."""

    def plasmid(self, length):
        rng = random.Random(21)
        return Record(DnaSeq("".join(rng.choice("ACGT")
                                     for _ in range(length)), circular=True))

    def test_a_six_base_signal_is_not_marked_all_over_a_plasmid(self):
        """AATAAA turns up about three times in any 6 kb molecule.
        Three polyA signals on a bacterial backbone are furniture."""
        labels = [f.label for f in annotate(self.plasmid(6000))]
        self.assertNotIn("polyA signal", labels)
        self.assertNotIn("RBS", labels)

    def test_the_same_motif_is_worth_saying_on_a_short_insert(self):
        """The threshold is read off the molecule, not fixed."""
        from plasmid.annotate import _expected_by_chance

        signal = next(k for k in library() if k.name == "polyA signal")
        self.assertLess(_expected_by_chance(signal, 300), 1.0)
        self.assertGreater(_expected_by_chance(signal, 6000), 1.0)

    def test_a_real_site_is_still_marked_on_a_whole_plasmid(self):
        operator = next(k for k in library() if k.name == "lac operator")
        record = self.plasmid(6000)
        record.seq = DnaSeq(record.seq.bases[:3000] + operator.sequence
                            + record.seq.bases[3000:], circular=True)
        self.assertIn("lac operator", [f.label for f in annotate(record)])

    def test_degenerate_codes_count_as_the_bases_they_stand_for(self):
        from plasmid.annotate import _expected_by_chance

        plain = KnownFeature("plain", "ACGTACGTAC")
        loose = KnownFeature("loose", "ACGTACGTAN")
        self.assertAlmostEqual(_expected_by_chance(loose, 10000),
                               _expected_by_chance(plain, 10000) * 4)
