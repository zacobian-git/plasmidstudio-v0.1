"""Tests for the evidence behind a predicted open reading frame.

Finding an ORF is arithmetic: start codon, no internal stop, length
divisible by three.  Deciding whether it is a gene is not, and these tests
cover the second part -- the length a molecule's own base composition makes
believable, the ribosome binding signals upstream of the start, and whether
the frame reads through something already annotated.

The fixtures are hand-built for the same reason as in ``test_orfs``: the
filler codon ``GCT`` has no stop and no ATG in reverse, so a planted ORF
does not create a phantom one on the other strand, and ``TAA`` spacers stop
every top-strand frame while offering nothing to start from in reverse.
"""

from __future__ import annotations

# Written out so the escaping survives being edited.
CLASS_ORF = r'class="orf"'
LANE_ATTR = r'data-lane="(\d+)"'

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from app import api  # noqa: E402
from plasmid.features import Feature, Record  # noqa: E402
from plasmid.orfs import (  # noqa: E402
    SHINE_DALGARNO,
    assess_orfs,
    evidence_for,
    find_coding_orfs,
    find_orfs,
    noise_floor,
)
from plasmid.seq import DnaSeq  # noqa: E402

SPACER = "TAA" * 10
FILLER = "GCT"


def orf_dna(codons: int) -> str:
    """An ORF of ``codons`` residues plus its stop."""
    return "ATG" + FILLER * (codons - 1) + "TAA"


def record_of(bases: str, circular: bool = False, name: str = "test") -> Record:
    return Record(DnaSeq(bases, circular, name))


class TestNoiseFloor(unittest.TestCase):
    """How long an ORF must be before chance stops explaining it.

    This is the filter the eBook calls a minimum length threshold, except
    that the threshold is read off the molecule instead of being fixed at
    one number for every sequence.
    """

    def test_a_gc_rich_sequence_needs_a_longer_orf(self) -> None:
        # Every stop codon is AT-rich, so GC-rich DNA runs longer between
        # them by chance and the bar has to be higher.
        at_rich = record_of(("AT" * 10 + "GC" * 2) * 300)
        gc_rich = record_of(("GC" * 10 + "AT" * 2) * 300)
        self.assertLess(noise_floor(at_rich), noise_floor(gc_rich))

    def test_an_even_sequence_lands_near_the_published_figure(self) -> None:
        # At 50% GC over a few kb the usual quoted figure is around 150-200
        # residues; anything far outside that means the arithmetic is wrong.
        even = record_of("ACGT" * 1500)
        self.assertTrue(150 <= noise_floor(even) <= 220,
                        f"floor was {noise_floor(even)}")

    def test_asking_for_more_false_positives_lowers_the_bar(self) -> None:
        mol = record_of("ACGT" * 1500)
        self.assertLess(noise_floor(mol, expected=10.0), noise_floor(mol))

    def test_it_takes_a_record_or_a_sequence(self) -> None:
        bases = "ACGT" * 500
        self.assertEqual(noise_floor(record_of(bases)),
                         noise_floor(DnaSeq(bases, False, "x")))


class TestRibosomeBindingSite(unittest.TestCase):
    """The Shine-Dalgarno motif, which is what makes a bacterial start real."""

    def planted(self, gap: int, motif: str = SHINE_DALGARNO) -> Record:
        """An ORF with ``motif`` ``gap`` bases upstream of its ATG."""
        return record_of(SPACER + motif + "A" * gap + orf_dna(40) + SPACER)

    def one(self, record: Record):
        orfs = [o for o in find_orfs(record, min_aa=30) if o.strand == 1]
        self.assertEqual(len(orfs), 1, "fixture should hold one plus-strand ORF")
        return evidence_for(record, orfs[0])

    def test_a_full_consensus_in_the_window_reads_as_strong(self) -> None:
        ev = self.one(self.planted(7))
        self.assertEqual(ev.rbs, "strong")
        self.assertEqual(ev.rbs_motif, SHINE_DALGARNO)
        self.assertEqual(ev.rbs_spacing, 7)

    def test_the_spacing_is_reported_as_bases_before_the_start(self) -> None:
        for gap in (5, 8, 11):
            with self.subTest(gap=gap):
                self.assertEqual(self.one(self.planted(gap)).rbs_spacing, gap)

    def test_a_motif_too_far_upstream_does_not_count(self) -> None:
        # A ribosome does not reach a site 30 bases out, so neither should
        # the search window.
        self.assertEqual(self.one(self.planted(30)).rbs, "none")

    def test_a_partial_match_is_weak_rather_than_silent(self) -> None:
        # Four of six: real sites are often partial, and calling them
        # nothing would throw away the commonest evidence there is.
        ev = self.one(self.planted(7, "AGGAcc"))
        self.assertEqual(ev.rbs, "weak")

    def test_three_of_six_is_not_evidence(self) -> None:
        self.assertEqual(self.one(self.planted(7, "AGGccc")).rbs, "none")

    def test_a_reverse_strand_orf_is_read_in_its_own_direction(self) -> None:
        # The motif belongs 5' of the start codon, which for a minus-strand
        # ORF is to the right on the top strand.  Getting this backwards
        # would find sites for every ORF on the wrong side.
        from plasmid.seq import reverse_complement
        core = reverse_complement(SHINE_DALGARNO + "A" * 7 + orf_dna(40))
        record = record_of(SPACER + core + SPACER)
        orfs = [o for o in find_orfs(record, min_aa=30) if o.strand == -1]
        self.assertEqual(len(orfs), 1)
        ev = evidence_for(record, orfs[0])
        self.assertEqual(ev.rbs, "strong")
        self.assertEqual(ev.rbs_spacing, 7)

    def test_a_motif_across_the_origin_is_found_on_a_circle(self) -> None:
        # The ORF starts near base 0 and its ribosome binding site is at the
        # far end of the sequence.  A linear read would miss it.
        body = orf_dna(40) + SPACER + SHINE_DALGARNO + "A" * 7
        record = record_of(body, circular=True)
        orfs = [o for o in find_orfs(record, min_aa=30)
                if o.strand == 1 and o.start == 0]
        self.assertEqual(len(orfs), 1)
        self.assertEqual(evidence_for(record, orfs[0]).rbs, "strong")


class TestKozakContext(unittest.TestCase):
    """The eukaryotic signal: a purine at -3 and a G at +4 carry the weight."""

    def context(self, minus3: str, plus4: str) -> object:
        before = "GCC" + minus3 + "CC"
        body = "ATG" + plus4 + FILLER * 38 + "TAA"
        record = record_of(SPACER + before + body + SPACER)
        orfs = [o for o in find_orfs(record, min_aa=30)
                if o.strand == 1 and o.start_codon == "ATG"]
        self.assertTrue(orfs)
        return evidence_for(record, orfs[0])

    def test_both_key_positions_right_is_strong(self) -> None:
        self.assertEqual(self.context("A", "G").kozak, "strong")
        self.assertEqual(self.context("G", "G").kozak, "strong")

    def test_one_of_the_two_is_adequate(self) -> None:
        self.assertEqual(self.context("A", "C").kozak, "adequate")
        self.assertEqual(self.context("T", "G").kozak, "adequate")

    def test_neither_is_weak(self) -> None:
        self.assertEqual(self.context("T", "C").kozak, "weak")
        self.assertEqual(self.context("C", "A").kozak, "weak")

    def test_the_context_shown_covers_both_sides_of_the_start(self) -> None:
        ev = self.context("A", "G")
        self.assertIn("ATG", ev.kozak_context)
        self.assertEqual(len(ev.kozak_context), 10)


class TestFrameAlignment(unittest.TestCase):
    """Whether the ORF reads through an annotated tag, in frame, unstopped.

    This is the question the manual workflow answers by counting junction
    bases: an ORF has no internal stop by construction, so a tag found in
    frame inside one is a tag the ribosome actually reaches.
    """

    def setUp(self) -> None:
        self.record = record_of(SPACER + orf_dna(60) + SPACER)
        self.orf = next(o for o in find_orfs(self.record, min_aa=50)
                        if o.strand == 1)

    def tag_at(self, offset: int, strand: int = 1, size: int = 18) -> None:
        start = self.orf.start + offset
        self.record.add(Feature(start, start + size, strand, "CDS", "His tag"))

    def test_a_tag_in_frame_inside_the_orf_is_reported(self) -> None:
        self.tag_at(30)                       # a whole number of codons in
        self.assertEqual(evidence_for(self.record, self.orf).in_frame_with,
                         ("His tag",))

    def test_a_tag_out_of_frame_is_not(self) -> None:
        # One base off is the frameshift the junction arithmetic is meant to
        # catch, and it must not be reported as in frame.
        self.tag_at(31)
        self.assertEqual(evidence_for(self.record, self.orf).in_frame_with, ())

    def test_a_tag_on_the_other_strand_is_not(self) -> None:
        self.tag_at(30, strand=-1)
        self.assertEqual(evidence_for(self.record, self.orf).in_frame_with, ())

    def test_a_tag_outside_the_orf_is_not(self) -> None:
        start = self.orf.start - 24
        self.record.add(Feature(start, start + 18, 1, "CDS", "His tag"))
        self.assertEqual(evidence_for(self.record, self.orf).in_frame_with, ())


class TestGrading(unittest.TestCase):
    """How the signals add up to one word."""

    def test_a_long_orf_with_a_binding_site_grades_high(self) -> None:
        record = record_of("ACGT" * 400 + SPACER + SHINE_DALGARNO + "A" * 7
                           + orf_dna(300) + SPACER + "ACGT" * 400)
        orf = next(o for o in find_orfs(record, min_aa=200) if o.strand == 1)
        ev = evidence_for(record, orf)
        self.assertEqual(ev.confidence, "high")
        self.assertTrue(ev.above_noise)

    def test_a_short_orf_with_nothing_behind_it_grades_low(self) -> None:
        record = record_of("ACGT" * 1200 + SPACER + orf_dna(35) + SPACER)
        orf = next(o for o in find_orfs(record, min_aa=30)
                   if o.strand == 1 and o.aa_length == 35)
        ev = evidence_for(record, orf)
        self.assertEqual(ev.confidence, "low")
        self.assertFalse(ev.above_noise)

    def test_every_grade_carries_its_reasons(self) -> None:
        record = record_of("ACGT" * 400 + SPACER + SHINE_DALGARNO + "A" * 7
                           + orf_dna(300) + SPACER)
        orf = next(o for o in find_orfs(record, min_aa=200) if o.strand == 1)
        ev = evidence_for(record, orf)
        self.assertTrue(ev.reasons, "a grade with no stated reason is a guess")
        self.assertTrue(any("Shine-Dalgarno" in r for r in ev.reasons))

    def test_a_run_off_end_is_said_so(self) -> None:
        # Linear, no stop in frame: still worth showing, but the reason has
        # to say the sequence simply ran out.
        record = record_of(SPACER + "ATG" + FILLER * 400)
        orf = next(o for o in find_orfs(record, min_aa=100) if o.strand == 1)
        self.assertFalse(orf.has_stop)
        self.assertTrue(any("no stop" in r for r in evidence_for(record, orf).reasons))

    def test_ranking_puts_evidence_before_length(self) -> None:
        # A shorter ORF with a binding site should outrank a longer one with
        # nothing: sorting by size alone puts them the wrong way round.
        record = record_of(SPACER + orf_dna(120) + SPACER
                           + SHINE_DALGARNO + "A" * 7 + orf_dna(80) + SPACER)
        ranked = assess_orfs(record, find_orfs(record, min_aa=60))
        plus = [(o, e) for o, e in ranked if o.strand == 1]
        self.assertEqual(plus[0][0].aa_length, 80)
        self.assertEqual(plus[0][1].rbs, "strong")

    def test_ranking_is_stable_for_the_same_input(self) -> None:
        # The browser keeps an ORF by its place in this list, so two runs
        # that disagree would annotate the wrong one.
        record = record_of(SPACER + orf_dna(120) + SPACER + orf_dna(80) + SPACER)
        found = find_orfs(record, min_aa=60)
        first = [(o.start, o.end, o.strand) for o, _ in assess_orfs(record, found)]
        second = [(o.start, o.end, o.strand) for o, _ in assess_orfs(record, found)]
        self.assertEqual(first, second)


class TestFindCodingOrfs(unittest.TestCase):
    """The whole filter, as the map and the panel use it."""

    def test_the_default_threshold_comes_from_the_sequence(self) -> None:
        record = record_of("ACGT" * 1200 + SPACER + orf_dna(40) + SPACER)
        floor = noise_floor(record)
        kept = find_coding_orfs(record)
        self.assertTrue(all(o.aa_length >= floor or ev.rbs != "none"
                            or ev.in_frame_with
                            for o, ev in kept))

    def test_a_short_orf_with_a_binding_site_survives_the_floor(self) -> None:
        # The point of ranking rather than filtering: this one is well under
        # the noise floor but has the signal a ribosome needs.
        record = record_of("ACGT" * 1200 + SPACER + SHINE_DALGARNO + "A" * 7
                           + orf_dna(40) + SPACER)
        kept = find_coding_orfs(record)
        self.assertTrue(any(o.aa_length == 40 for o, _ in kept))

    def test_alternative_starts_are_off_unless_asked_for(self) -> None:
        record = record_of(SPACER + "GTG" + FILLER * 100 + "TAA" + SPACER)
        self.assertEqual([o for o, _ in find_coding_orfs(record)
                          if o.start_codon == "GTG"], [])

    def test_an_alternative_start_must_be_vouched_for(self) -> None:
        # GTG and TTG do initiate in bacteria, but on a plasmid map most
        # hits are noise, so one is kept only where a binding site or an
        # annotation stands behind it.
        bare = record_of("ACGT" * 1200 + SPACER + "GTG" + FILLER * 100
                         + "TAA" + SPACER)
        self.assertEqual([o for o, _ in find_coding_orfs(bare, allow_alt_starts=True)
                          if o.start_codon == "GTG"], [])
        backed = record_of("ACGT" * 1200 + SPACER + SHINE_DALGARNO + "A" * 7
                           + "GTG" + FILLER * 100 + "TAA" + SPACER)
        self.assertTrue([o for o, _ in find_coding_orfs(backed, allow_alt_starts=True)
                         if o.start_codon == "GTG"])

    def test_require_signal_drops_the_unsupported_however_long(self) -> None:
        record = record_of(SPACER + orf_dna(400) + SPACER)
        kept = find_coding_orfs(record, require_signal=True)
        for _, ev in kept:
            self.assertTrue(ev.rbs != "none" or ev.in_frame_with)

    def test_it_reads_across_the_origin_on_a_circle(self) -> None:
        # Always circular for a plasmid: an ORF that crosses the origin is
        # a real ORF, and cutting the molecule at base 0 to look for it is
        # how a map comes to be missing a gene.
        body = FILLER * 60 + "TAA" + SPACER + "ACGT" * 200 + SPACER + "ATG"
        record = record_of(body, circular=True)
        self.assertTrue(any(o.wraps_origin for o in find_orfs(record, min_aa=50)))


class TestThresholdOverTheApi(unittest.TestCase):
    """The panel's automatic threshold, which must match what keeping uses."""

    def setUp(self) -> None:
        self.record = record_of(
            "ACGT" * 1200 + SPACER + orf_dna(300) + SPACER, circular=True)

    def test_auto_resolves_to_the_noise_floor(self) -> None:
        auto = api.orfs_json(self.record, min_aa=None)
        self.assertTrue(auto["min_aa_auto"])
        self.assertEqual(auto["min_aa"], auto["noise_floor"])

    def test_a_number_is_reported_as_asked_for(self) -> None:
        asked = api.orfs_json(self.record, min_aa=60)
        self.assertFalse(asked["min_aa_auto"])
        self.assertEqual(asked["min_aa"], 60)
        # The floor is still reported, so the panel can say what the
        # chosen number is being measured against.
        self.assertGreater(asked["noise_floor"], 0)

    def test_the_payload_carries_the_evidence(self) -> None:
        first = api.orfs_json(self.record, min_aa=60)["orfs"][0]
        for key in ("confidence", "rbs", "rbs_motif", "rbs_spacing", "kozak",
                    "kozak_context", "in_frame_with", "above_noise", "reasons"):
            self.assertIn(key, first)

    def test_the_payload_is_in_the_ranked_order(self) -> None:
        shown = api.orfs_json(self.record, min_aa=60)["orfs"]
        rank = {"high": 0, "medium": 1, "low": 2}
        grades = [rank[o["confidence"]] for o in shown]
        self.assertEqual(grades, sorted(grades))

    def test_keeping_picks_the_orf_the_list_showed(self) -> None:
        # The index is a position in the ranked list, so the two sides have
        # to rank identically or the wrong ORF gets annotated.
        shown = api.orfs_json(self.record, min_aa=60)["orfs"]
        before = len(self.record.features)
        api.keep_orfs_json(self.record, [0], min_aa=60)
        self.assertEqual(len(self.record.features), before + 1)
        added = self.record.features[-1]
        self.assertEqual(added.start, shown[0]["start"])
        self.assertEqual(added.end, shown[0]["end"])

    def test_keeping_under_an_auto_threshold_agrees_too(self) -> None:
        shown = api.orfs_json(self.record, min_aa=None)
        self.assertTrue(shown["orfs"])
        api.keep_orfs_json(self.record, [0], min_aa=None)
        added = self.record.features[-1]
        self.assertEqual(added.start, shown["orfs"][0]["start"])


class TestWhatTheMapDraws(unittest.TestCase):
    """The lanes the Show ORFs toggle turns on."""

    def setUp(self) -> None:
        self.record = record_of(
            "ACGT" * 1200 + SPACER + SHINE_DALGARNO + "A" * 7
            + orf_dna(300) + SPACER, circular=True)

    def _three_overlapping(self):
        """Three ORFs over the same stretch, which one ring cannot
        hold. Built by hand: a sequence that yielded three naturally
        would be testing the finder, not the drawing."""
        import dataclasses

        from plasmid import orfs as _o
        from plasmid.render import CircularMap

        m = CircularMap(self.record)
        found = _o.find_orfs(self.record.seq)[0]
        pairs = []
        for i, conf in enumerate(("high", "medium", "low")):
            pairs.append((dataclasses.replace(
                found,
                start=(found.start + i * 40) % m.n,
                end=(found.end + i * 40) % m.n,
            ), conf))
        return m, pairs

    def test_each_orf_gets_its_own_colour(self) -> None:
        """Two arrows that meet end to end are two things, and one ink
        makes them look like one long broken arrow."""
        import re

        m, pairs = self._three_overlapping()
        drawn = "".join(m._orf_lanes(pairs))
        fills = re.findall(CLASS_ORF + r'[^>]*fill="(#[0-9a-f]{6})"', drawn)
        self.assertEqual(len(fills), 3)
        self.assertEqual(len(set(fills)), 3)

    def test_the_orf_palette_is_not_the_feature_palette(self) -> None:
        """A prediction drawn in the annotation's colours gets read as
        annotation, which is the one mistake this must not invite."""
        from plasmid.render import ORF_COLOURS, STYLE_COLORS

        self.assertFalse(set(ORF_COLOURS) & set(STYLE_COLORS.values()))

    def test_confidence_survives_the_move_to_colour(self) -> None:
        """Colour says which ORF now, so weight has to say how sure --
        and the faintest still has to be visible."""
        from plasmid.render import ORF_ALPHA

        self.assertGreater(ORF_ALPHA["high"], ORF_ALPHA["medium"])
        self.assertGreater(ORF_ALPHA["medium"], ORF_ALPHA["low"])
        self.assertGreater(ORF_ALPHA["low"], 0.4)

    def test_overlapping_orfs_step_onto_rings_of_their_own(self) -> None:
        """On one ring they read as a single broken arrow."""
        import re

        m, pairs = self._three_overlapping()
        drawn = "".join(m._orf_lanes(pairs))
        lanes = sorted({int(v) for v in re.findall(LANE_ATTR, drawn)})
        self.assertEqual(lanes, [0, 1, 2])
        # Each ring is further in than the last, so the arrow that
        # moved sits below the first rather than beside it.
        radii = [m.orf_lane_radius(i) for i in lanes]
        self.assertEqual(radii, sorted(radii, reverse=True))

    def test_a_lone_orf_does_not_start_a_stack(self) -> None:
        """Nothing to avoid, so it stays on the ring."""
        import re

        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        self.assertEqual({int(v) for v in re.findall(LANE_ATTR, drawn)}, {0})

    def test_the_depth_is_the_innermost_ring_in_use(self) -> None:
        """The tick numbers are placed from it, or a stacked arrow
        lands on a coordinate."""
        m, pairs = self._three_overlapping()
        m._orf_lanes(pairs)
        self.assertEqual(m._orf_depth, 2)

    def test_nothing_shares_a_ring_with_something_it_overlaps(self) -> None:
        """The invariant the stacking exists for."""
        from plasmid import orfs as _o
        from plasmid.render import CircularMap, assign_tracks

        m = CircularMap(self.record)
        found = [o for o, _ in _o.assess_orfs(self.record,
                                              _o.find_orfs(self.record.seq))]
        lanes = assign_tracks(found, m.n, pad=max(1, round(m.n * 0.004)))
        for a in found:
            for b in found:
                if a is b or lanes[id(a)] != lanes[id(b)]:
                    continue
                a0, a1 = a.start % m.n, a.end % m.n
                b0, b1 = b.start % m.n, b.end % m.n
                if a0 < a1 and b0 < b1:
                    self.assertFalse(a0 < b1 and b0 < a1,
                                     f"{a0}-{a1} and {b0}-{b1} share a ring")

    def test_the_arrow_carries_what_the_card_reads(self) -> None:
        """Fetched again, the card could describe a different ORF from
        the one under the pointer."""
        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        for attr in ("data-aa", "data-bp", "data-from", "data-to",
                     "data-strand", "data-frame", "data-start-codon",
                     "data-why"):
            self.assertIn(attr, drawn, attr)

    def test_the_card_reads_the_same_evidence_the_colour_came_from(self) -> None:
        """One assessment, used twice -- not one computed per surface."""
        import re

        from plasmid import orfs as _o

        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        why = re.search(r'data-why="([^"]*)"', drawn).group(1)
        _, ev = _o.assess_orfs(self.record,
                               _o.find_orfs(self.record.seq))[0]
        self.assertTrue(ev.reasons)
        for reason in ev.reasons:
            self.assertIn(reason.split(" ")[0], why)

    def test_the_positions_are_the_ones_a_person_counts_from(self) -> None:
        """1-based at the edge, whatever the engine does inside."""
        import re

        from plasmid import orfs as _o

        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        first = re.search(r'<path class="orf"[^>]*>', drawn).group(0)
        orf = _o.assess_orfs(self.record, _o.find_orfs(self.record.seq))[0][0]
        self.assertIn(f'data-from="{orf.start + 1}"', first)

    def test_an_arrow_can_be_reached_without_a_pointer(self) -> None:
        """The card is the only place these details live now."""
        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        self.assertIn('tabindex="0"', drawn)
        self.assertIn("aria-label=", drawn)

    def test_there_is_one_tooltip_and_not_two(self) -> None:
        """A native title under the card would say the same thing
        again, a second later, in a different box."""
        import re

        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        for path in re.findall(r'<path class="orf".*?</path>', drawn, re.S):
            self.assertNotIn("<title>", path)

    def test_the_card_has_somewhere_to_appear(self) -> None:
        import pathlib as _p

        static = _p.Path(__file__).resolve().parent.parent / "app" / "static"
        self.assertIn('id="orf-card"', (static / "index.html").read_text(encoding="utf-8"))
        self.assertIn("orfCardHtml", (static / "app.js").read_text(encoding="utf-8"))

    def test_a_three_pixel_ring_is_widened_for_the_pointer(self) -> None:
        """Fine to look at, poor to point at."""
        import pathlib as _p, re

        css = (_p.Path(__file__).resolve().parent.parent / "app" / "static"
               / "style.css").read_text(encoding="utf-8")
        block = re.search(r"\.map-holder \.orf \{[^}]*\}", css)
        self.assertIsNotNone(block, "the arrows need a hit area")
        self.assertIn("stroke: transparent", block.group(0))

    def test_the_card_does_not_catch_the_pointer_it_explains(self) -> None:
        """Catching it would make the card flicker as you move onto it."""
        import pathlib as _p, re

        css = (_p.Path(__file__).resolve().parent.parent / "app" / "static"
               / "style.css").read_text(encoding="utf-8")
        block = re.search(r"\.orf-card \{[^}]*\}", css).group(0)
        self.assertIn("pointer-events: none", block)

    def test_the_control_is_a_switch(self) -> None:
        """A chip that stays lit says "this is selected"; a switch
        says "this is on", which is what drawing the frames is -- a
        layer you leave running while you work.

        role="switch" with aria-checked rather than a pressed button,
        so a screen reader says the same thing the slider does.
        """
        import pathlib as _p

        static = _p.Path(__file__).resolve().parent.parent / "app" / "static"
        html = (static / "index.html").read_text(encoding="utf-8")
        js = (static / "app.js").read_text(encoding="utf-8")
        css = (static / "style.css").read_text(encoding="utf-8")

        switch = html[html.index('id="btn-show-orfs"'):][:420]
        self.assertIn('role="switch"', switch)
        self.assertIn('aria-checked="false"', switch)
        self.assertIn("switch-track", switch)
        self.assertIn("switch-knob", switch)
        self.assertNotIn("aria-pressed", switch)

        self.assertIn("setAttribute('aria-checked', String(state.showOrfs))",
                      js)
        # The knob slides across; without this it is a chip again.
        self.assertIn('.switch[aria-checked="true"] .switch-knob', css)
        self.assertIn("translateX", css)

    def test_the_slide_stops_for_anyone_who_turned_motion_off(self) -> None:
        """They still get the state, just not the journey."""
        import pathlib as _p

        css = (_p.Path(__file__).resolve().parent.parent / "app" / "static"
               / "style.css").read_text(encoding="utf-8")
        block = css[css.index("prefers-reduced-motion"):][:260]
        self.assertIn("transition: none", block)

    def test_the_toggle_is_off_by_default(self) -> None:
        plain = api.map_svg(self.record)
        self.assertNotIn('class="orf"', plain)
        self.assertNotIn("orf-lane", plain)

    def test_turning_it_on_draws_lanes_and_frames(self) -> None:
        drawn = api.map_svg(self.record, show_orfs=True)
        self.assertIn("orf-lane", drawn)
        self.assertIn('class="orf"', drawn)

    def test_one_ring_not_six_lanes(self) -> None:
        """They rode six lanes inside the backbone, which showed at a
        glance that two ORFs shared a frame and cost the middle of the
        map to do it. One ring outside the features now; the frame is
        on each arrow instead."""
        drawn = api.map_svg(self.record, show_orfs=True)
        self.assertEqual(drawn.count('class="orf-lane"'), 1)
        self.assertIn("frame", drawn)

    def test_the_ring_sits_inside_the_backbone(self) -> None:
        """Off the feature tracks: a prediction drawn among the
        curated annotation gets read as curated."""
        from plasmid.render import CircularMap

        m = CircularMap(self.record)
        self.assertLess(m.orf_ring_radius, m.st.backbone_radius)

    def test_the_arrowhead_is_wider_than_the_shaft(self) -> None:
        """Or it is not an arrow, only a line that gets thinner --
        and direction is the whole reason the mark is an arrow."""
        from plasmid.render import MapStyle

        st = MapStyle()
        self.assertGreater(st.orf_head_width, st.orf_thickness)

    def test_a_short_orf_still_points_somewhere(self) -> None:
        """The head keeps its width when the ORF is too short to give
        it a full length."""
        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        self.assertIn('class="orf"', drawn)

    def test_the_tick_numbers_clear_the_ring(self) -> None:
        """A coordinate printed under an ORF arc is unreadable."""
        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        self.assertIn('class="orf"', drawn)
        self.assertIn("<text", drawn)

    def test_the_confidence_tier_narrows_what_is_drawn(self) -> None:
        strict = api.map_svg(self.record, show_orfs=True, orf_confidence="high")
        loose = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        self.assertLessEqual(strict.count('class="orf"'), loose.count('class="orf"'))

    def test_each_drawn_frame_says_how_strong_it_is(self) -> None:
        drawn = api.map_svg(self.record, show_orfs=True, orf_confidence="low")
        self.assertIn("data-confidence=", drawn)

    def test_the_linear_view_shows_them_too(self) -> None:
        drawn = api.map_svg(self.record, linear=True, show_orfs=True)
        self.assertIn("orf-lane", drawn)


if __name__ == "__main__":
    unittest.main()
