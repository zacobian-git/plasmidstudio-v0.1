"""Primers as blue arrows, and the bases that light up when pointed at."""

import re
import unittest

from app import api
from plasmid import DnaSeq, Feature, Record, find_sites
from plasmid.render import CircularMap, LinearMap

BLUE = "#1f6fd6"
BASES = "ACGTTGCAAGGCTTACCGATCGATTAGCCATGCAAGTCTGAACCTGATCG" * 40


def record(strand=1, circular=True):
    rec = Record(DnaSeq(BASES, circular=circular, name="p"))
    rec.features.append(Feature(100, 900, 1, "CDS", "gene"))
    rec.features.append(Feature(300, 320, strand, "primer_bind", "F1"))
    return rec


def primer(svg):
    tag = re.search(r'<path class="feature primer"[^>]*>', svg)[0]
    path = re.search(r' d="M ([^"]*) Z"', tag)[1]
    return tag, [tuple(map(float, p.split())) for p in path.split(" L ")]


def band(svg, key):
    group = re.search(rf'data-hl-of="{key}"[^>]*>(.*?)</g>', svg)[1]
    first = float(re.search(r'data-first="([^"]*)"', svg)[1])
    scale = float(re.search(r'data-scale="([^"]*)"', svg)[1])
    base = lambda px: round((float(px) - 48) / scale + first)
    spans = [(base(x), base(float(x) + float(w))) for x, w in
             re.findall(r'<rect x="([^"]*)"[^>]*? width="([^"]*)"', group)]
    return spans, group, base


class TestPrimerArrows(unittest.TestCase):

    def test_blue_on_both_maps(self):
        for svg in (CircularMap(record()).render(sites=[]),
                    LinearMap(record(circular=False)).render()):
            self.assertIn(f'fill="{BLUE}"', primer(svg)[0])

    def test_the_head_points_the_way_the_primer_extends(self):
        for strand in (1, -1):
            _, points = primer(
                LinearMap(record(strand, circular=False)).render())
            tip = [p for p in points if [q[0] for q in points].count(p[0]) == 1]
            self.assertEqual(len(tip), 1)
            others = [p[0] for p in points if p != tip[0]]
            self.assertTrue(all((tip[0][0] - o) * strand > 0 for o in others))

    def test_a_short_primer_can_still_be_seen(self):
        _, points = primer(LinearMap(record(circular=False)).render())
        xs = [p[0] for p in points]
        self.assertAlmostEqual(max(xs) - min(xs), 18, places=1)

    def test_it_sits_outside_the_features_and_inside_the_labels(self):
        view = CircularMap(record())
        _, points = primer(view.render(sites=[]))
        radii = [(px * px + py * py) ** 0.5 for px, py in points]
        self.assertGreater(min(radii), view.feature_outer_radius)
        self.assertLess(max(radii), view.outer_radius)

    def test_a_map_without_primers_is_no_bigger(self):
        rec = record()
        rec.features.pop()
        view = CircularMap(rec)
        self.assertEqual(view.outer_radius, view.feature_outer_radius)


class TestKeepingAPair(unittest.TestCase):

    def test_the_pair_shown_is_the_pair_kept(self):
        import random
        rec = Record(DnaSeq("".join(random.Random(4).choices("ACGT", k=2000)),
                            circular=True, name="r"))
        shown = api.design_json(rec, 300, 900, limit=2)["pairs"][1]
        self.assertEqual(
            api.keep_primers_json(rec, 300, 900, 2, 1)["added"], ["F1", "R1"])
        for feature, side in zip(rec.features, ("forward", "reverse")):
            self.assertEqual(feature.extract(rec.seq), shown[side]["seq"])
        self.assertEqual(
            api.keep_primers_json(rec, 300, 900, 2, 1)["added"], [])
        with self.assertRaises(ValueError):
            api.keep_primers_json(rec, 300, 900, 2, 9)


class TestPointingAtThings(unittest.TestCase):

    def test_the_bands_wait_for_the_letters(self):
        """Nothing to mark until the bases are spelled out -- but the
        shapes still carry their keys, so red still works."""
        svg = LinearMap(record(circular=False)).render()
        self.assertNotIn("data-hl-of", svg)
        self.assertIn('data-hl="f1"', svg)

    def test_a_primer_lights_its_own_bases(self):
        svg = LinearMap(record(circular=False)).render(window=(290, 50))
        self.assertEqual(band(svg, "f1")[0], [(300, 320)])
        self.assertEqual(svg.count('data-hl="f1"'), 2)      # arrow and name

    def test_an_enzyme_lights_its_site_and_its_cut(self):
        rec = Record(DnaSeq("A" * 100 + "GAATTC" + "A" * 100, name="e"))
        svg = LinearMap(rec).render(
            sites=find_sites(rec.seq, ["EcoRI"]), window=(80, 50))
        spans, group, base = band(svg, "s0")
        self.assertEqual(spans, [(100, 106)])
        top, bottom = re.search(r'd="M (\S+) \S+ V \S+ H (\S+)', group).groups()
        self.assertEqual((base(top), base(bottom)), (101, 105))   # G^AATT_C

    def test_a_blocked_site_shows_no_cut(self):
        rec = Record(DnaSeq("A" * 100 + "GAATTC" + "A" * 100, name="e"))
        svg = LinearMap(rec).render(
            sites=find_sites(rec.seq, ["EcoRI"]), window=(80, 50),
            methylation=["blocked"])
        self.assertNotIn("cut-line", svg)

    def test_a_site_across_the_origin_lights_at_both_ends(self):
        seq = "TTC" + "A" * 60 + "GAA"
        rec = Record(DnaSeq(seq, circular=True, name="o"))
        sites = find_sites(rec.seq, ["EcoRI"])
        svg = LinearMap(api.linear_view(rec)).render(sites=sites)
        self.assertEqual(band(svg, "s0")[0], [(63, 66), (0, 3)])


class TestOneKeyPerThing(unittest.TestCase):
    """A shape, its name and the leader between them share a key, which is
    what lets the page turn all three red at once."""

    def cut_record(self, circular=True):
        rec = record(circular=circular)
        rec.features.append(Feature(1500, 1530, 1, "CDS", "tiny"))
        rec.seq = DnaSeq(BASES[:800] + "GAATTC" + BASES[806:],
                         circular=circular, name="p")
        return rec

    def test_the_circular_shape_name_and_leader_agree(self):
        rec = self.cut_record()
        svg = CircularMap(rec).render(sites=find_sites(rec.seq, ["EcoRI"]))
        # "tiny" is too short to be named on its own arc, so it is named
        # outside: shape, name, leader.
        self.assertEqual(svg.count('data-hl="f2"'), 3)
        self.assertEqual(svg.count('data-hl="s0"'), 2)   # name and leader

    def test_a_name_set_on_its_own_arc_still_carries_the_key(self):
        """It has no leader, so two mentions rather than three."""
        svg = CircularMap(record()).render(sites=[])
        self.assertEqual(svg.count('data-hl="f0"'), 2)

    def test_the_linear_map_agrees_with_the_circular_one(self):
        rec = self.cut_record(circular=False)
        svg = LinearMap(rec).render(sites=find_sites(rec.seq, ["EcoRI"]))
        self.assertEqual(svg.count('data-hl="f0"'), 2)   # bar and name
        self.assertEqual(svg.count('data-hl="s0"'), 2)   # name and leader

    def test_every_shape_a_pointer_can_land_on_is_named(self):
        from plasmid.orfs import find_orfs

        rec = self.cut_record()
        # Any prediction will do here; what is being checked is that each
        # one is named, not how believable it is.
        orfs = [(orf, "low") for orf in find_orfs(rec, min_aa=20)[:3]]
        for svg in (CircularMap(rec).render(
                        sites=find_sites(rec.seq, ["EcoRI"]), orfs=orfs),
                    LinearMap(self.cut_record(circular=False)).render(
                        sites=find_sites(rec.seq, ["EcoRI"]), orfs=orfs)):
            for tag in ("feature", "site-label", "feature-label", "orf",
                        "leader"):
                found = re.findall(
                    rf'<\w+ class="{tag}(?: \w+)?"[^>]*>', svg)
                self.assertTrue(found, tag)
                for element in found:
                    self.assertIn("data-hl=", element, tag)


if __name__ == "__main__":
    unittest.main()
