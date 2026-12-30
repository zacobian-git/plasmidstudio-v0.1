"""Where the names go round the map.

A ring of labels at a different x each reads as computed rather
than drawn, and a leader running clear across the figure is worse
than the raggedness it would cure.
"""

import re
import sys
import unittest
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "demo"))

import build_demo                                        # noqa: E402
from plasmid.render import CircularMap, MapStyle         # noqa: E402

NS = {"svg": "http://www.w3.org/2000/svg"}


def labels_of(svg: str):
    """Every outer label as (text, x, anchor)."""
    root = ElementTree.fromstring(svg)
    out = []
    for node in root.iter("{http://www.w3.org/2000/svg}text"):
        cls = node.get("class") or ""
        if "label" not in cls:
            continue
        text = "".join(node.itertext()).strip()
        try:
            x = float(node.get("x"))
        except (TypeError, ValueError):
            continue
        out.append((text, x, node.get("text-anchor")))
    return out


class TestTheNamesLineUp(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.record = build_demo.build()
        cls.svg = CircularMap(cls.record).render()
        cls.labels = labels_of(cls.svg)

    def test_the_map_still_renders(self):
        self.assertTrue(self.labels, "no outer labels at all")

    def test_each_side_shares_one_edge(self):
        """The column's inner edge is what the eye follows down the
        page. Labels starting at a different x each is the thing
        that makes a figure look computed."""
        right = sorted(x for _, x, _ in self.labels if x > 0)
        left = sorted(x for _, x, _ in self.labels if x < 0)
        for side in (right, left):
            if len(side) < 3:
                continue
            # Allow the poles their own place; the rest share an edge.
            common = max(set(side), key=side.count)
            share = [x for x in side if abs(x - common) < 0.5]
            self.assertGreaterEqual(
                len(share), len(side) - 2,
                f"{len(side) - len(share)} of {len(side)} are off the edge")

    def test_a_label_near_the_pole_keeps_its_own_place(self):
        """Its tip sits near the middle, where the outline is
        narrowest. Dragged out to the column it would trail a long
        horizontal line past the whole drawing to reach text that is
        nowhere near the thing it names."""
        style = MapStyle()
        xs = [abs(x) for _, x, _ in self.labels]
        self.assertTrue(
            any(x < max(xs) - style.leader_length for x in xs),
            "every label was forced into a column, poles included")

    def test_two_labels_over_the_same_pole_do_not_collide(self):
        """They stay anchored to their own side so they lean apart.
        Centred on their own tips instead, both sat over the middle
        and one printed on top of the other."""
        style = MapStyle()
        wide = max(abs(x) for _, x, _ in self.labels)
        poles = [(t, x, a) for t, x, a in self.labels
                 if abs(x) < wide - style.leader_length]
        self.assertGreaterEqual(len(poles), 2, "no polar labels to check")
        for _, _, anchor in poles:
            self.assertIn(anchor, ("start", "end"))

    def test_the_two_at_the_bottom_lean_apart(self):
        """The one on the left reads leftwards and the one on the
        right reads rightwards, so their text runs away from the
        middle rather than into it."""
        style = MapStyle()
        wide = max(abs(x) for _, x, _ in self.labels)
        poles = [(t, x, a) for t, x, a in self.labels
                 if abs(x) < wide - style.leader_length]
        for text, x, anchor in poles:
            with self.subTest(text=text):
                self.assertEqual(anchor, "end" if x < 0 else "start")

    def test_no_label_is_drawn_twice(self):
        texts = [t for t, _, _ in self.labels]
        self.assertEqual(len(texts), len(set(texts)))


class TestTheColumnHoldsForOtherMolecules(unittest.TestCase):
    """A rule that only squares up one plasmid is a coincidence."""

    def test_a_molecule_with_few_features(self):
        from plasmid import DnaSeq, Feature, Record
        seq = DnaSeq("ATGC" * 500, circular=True, name="small")
        feats = [Feature(100, 300, 1, "alpha"), Feature(900, 1100, 1, "beta")]
        svg = CircularMap(Record(seq, feats)).render()
        self.assertIn("alpha", svg)
        self.assertIn("beta", svg)

    def test_a_molecule_with_none(self):
        from plasmid import DnaSeq, Record
        svg = CircularMap(Record(DnaSeq("ATGC" * 250, circular=True,
                                        name="bare"), [])).render()
        self.assertIn("<svg", svg)


if __name__ == "__main__":
    unittest.main()
