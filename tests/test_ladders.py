"""Choosing a size marker for a digest."""

import unittest

from plasmid import ladders


class TestTheLadders(unittest.TestCase):

    def test_bands_run_largest_first(self):
        """The order they appear on a gel, top to bottom."""
        for ladder in ladders.LADDERS:
            with self.subTest(ladder=ladder.name):
                self.assertEqual(list(ladder.bands),
                                 sorted(ladder.bands, reverse=True))

    def test_no_ladder_repeats_a_band(self):
        for ladder in ladders.LADDERS:
            with self.subTest(ladder=ladder.name):
                self.assertEqual(len(set(ladder.bands)),
                                 len(ladder.bands))

    def test_every_ladder_says_what_it_is_for(self):
        for ladder in ladders.LADDERS:
            with self.subTest(ladder=ladder.name):
                self.assertTrue(ladder.note)


class TestChoosing(unittest.TestCase):

    def test_small_fragments_get_fine_rungs(self):
        """A 1 kb ladder beside a 180 and a 240 bp fragment puts both
        below its lowest useful rung -- the two bands that need
        telling apart are the two it cannot help with."""
        chosen = ladders.best_for([180, 240, 310])
        self.assertEqual(chosen.name, "50 bp DNA Ladder")

    def test_large_fragments_get_a_ladder_that_reaches(self):
        chosen = ladders.best_for([18000, 6000])
        self.assertEqual(chosen.name, "Lambda DNA-HindIII Digest")

    def test_coverage_beats_resolution(self):
        """A fragment off the end of a ladder cannot be sized at all,
        however many rungs that ladder has elsewhere."""
        chosen = ladders.best_for([12000, 150])
        self.assertTrue(chosen.covers(12000))
        self.assertTrue(chosen.covers(150))

    def test_an_ordinary_plasmid_digest_gets_an_ordinary_ladder(self):
        chosen = ladders.best_for([3844, 1425, 231])
        self.assertTrue(all(chosen.covers(s) for s in [3844, 1425, 231]))

    def test_no_fragments_still_returns_something(self):
        self.assertIs(ladders.best_for([]), ladders.LADDERS[0])


class TestSayingWhy(unittest.TestCase):

    def test_it_admits_when_fragments_fall_off_the_end(self):
        """Rather than naming a ladder and letting the reader assume
        it does the job."""
        tiny = ladders.BY_NAME["1 kb DNA Ladder"]
        said = ladders.why(tiny, [40, 3000])
        self.assertIn("will not size them", said)
        self.assertIn("below", said)

    def test_it_names_the_range_when_everything_fits(self):
        chosen = ladders.best_for([3000, 1000])
        self.assertIn("Every fragment", ladders.why(chosen, [3000, 1000]))

    def test_both_ends_are_reported_when_both_are_missed(self):
        narrow = ladders.BY_NAME["100 bp DNA Ladder"]
        said = ladders.why(narrow, [20, 50000])
        self.assertIn("above and below", said)

    def test_nothing_is_said_about_no_fragments(self):
        self.assertEqual(ladders.why(ladders.LADDERS[0], []), "")
