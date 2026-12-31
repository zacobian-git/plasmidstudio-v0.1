"""Engine tests.

These are written as invariants wherever possible rather than as frozen
expected strings, because an invariant catches a class of bugs while a
hand-typed expectation only catches the one case -- and can enshrine my own
arithmetic mistake as the expected answer.
"""

import random
import unittest

from plasmid import enzymes as E
from plasmid.digest import (
    digest,
    find_sites,
    gel_bands,
    non_cutters,
    unique_cutters,
)
from plasmid.seq import DnaSeq, reverse_complement, translate


def random_dna(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(n))


def clean_dna(n: int, seed: int, avoid: tuple[str, ...] = ()) -> str:
    """Random filler guaranteed to contain no site for the named enzymes.

    A 6-cutter occurs by chance about every 4 kb, so filler built with
    ``random_dna`` silently acquires extra sites and makes a digest test
    assert the wrong fragment count.  This walks the sequence and mutates any
    site it finds, on either strand, until none remain.
    """
    rng = random.Random(seed ^ 0x5EED)
    sites = [E.get(name).site for name in avoid]
    seq = list(random_dna(n, seed))
    for _ in range(200):
        mol = DnaSeq("".join(seq))
        hits = [h for site in sites for h in mol.search(site, both_strands=True)]
        if not hits:
            return "".join(seq)
        for start, _strand in hits:
            # Change one base in the middle of the site; degenerate positions
            # would survive a single edit, so pick again if it still matches.
            i = start + 2
            if i < len(seq):
                seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    raise RuntimeError("could not build site-free filler")


class TestSeq(unittest.TestCase):
    def test_revcomp_involution(self):
        for seed in range(20):
            s = random_dna(200, seed)
            self.assertEqual(reverse_complement(reverse_complement(s)), s)

    def test_circular_subseq_wraps(self):
        m = DnaSeq("ABCDEFGH".replace("B", "C").replace("E", "G").replace("F", "T").replace("H", "T"), circular=True)
        # concrete: ACCDGGTT is not valid DNA, so use a plain case instead
        m = DnaSeq("ACGTACGT", circular=True)
        self.assertEqual(m.subseq(6, 2), "GTAC")
        self.assertEqual(m.subseq(0, 4), "ACGT")

    def test_linear_rejects_wrap(self):
        m = DnaSeq("ACGTACGT")
        with self.assertRaises(ValueError):
            m.subseq(6, 2)

    def test_rotation_preserves_sites(self):
        """Renumbering a circle must not change what cuts it."""
        panel = ("EcoRI", "BamHI")
        base = (clean_dna(1200, 7, panel) + "GAATTC" + clean_dna(400, 8, panel)
                + "GGATCC" + clean_dna(300, 9, panel))
        circ = DnaSeq(base, circular=True)
        want = sorted(f.length for f in digest(circ, ["EcoRI", "BamHI"]))
        for offset in (1, 137, 600, len(base) - 3):
            rot = circ.rotated(offset)
            got = sorted(f.length for f in digest(rot, ["EcoRI", "BamHI"]))
            self.assertEqual(want, got, f"rotation by {offset} changed the digest")

    def test_translate_stop(self):
        self.assertEqual(translate("ATGGCCTAA"), "MA*")
        self.assertEqual(translate("ATGGC"), "M")  # partial codon dropped

    def test_sequence_n_does_not_create_a_site(self):
        self.assertEqual(DnaSeq("AAAGAATNCAAA").search("GAATTC"), [])


class TestCutGeometry(unittest.TestCase):
    def test_palindromic_site_reported_once(self):
        m = DnaSeq("AAAA" + "GAATTC" + "AAAA")
        self.assertEqual(len(find_sites(m, ["EcoRI"])), 1)

    def test_end_types(self):
        cases = {
            "EcoRI": ("GAATTC", "5' overhang", 4),
            "KpnI": ("GGTACC", "3' overhang", 4),
            "EcoRV": ("GATATC", "blunt", 0),
            "NotI": ("GCGGCCGC", "5' overhang", 4),
            "PacI": ("TTAATTAA", "3' overhang", 2),
        }
        for name, (site, end_type, overhang) in cases.items():
            enz = E.get(name)
            self.assertEqual(enz.end_type, end_type, name)
            self.assertEqual(abs(enz.overhang), overhang, name)
            m = DnaSeq("AAAAAA" + site + "AAAAAA")
            sites = find_sites(m, [name])
            self.assertEqual(len(sites), 1, name)
            self.assertEqual(len(sites[0].overhang_seq(m)), overhang, name)

    def test_reverse_strand_overhang_is_revcomp(self):
        """A site read on the other strand must give the complementary overhang.

        This is the Type IIS trap: if the reverse-strand cut geometry is
        wrong, the overhang comes out as something that is neither the
        forward overhang nor its complement, and Golden Gate assemblies fail
        silently.
        """
        for enzyme in ("BsaI", "BbsI", "BsmBI", "SapI"):
            enz = E.get(enzyme)
            fwd_seq = "AAAAA" + enz.site + random_dna(20, 42)
            fwd = DnaSeq(fwd_seq)
            rev = DnaSeq(reverse_complement(fwd_seq))

            f_sites = find_sites(fwd, [enzyme])
            r_sites = find_sites(rev, [enzyme])
            self.assertEqual(len(f_sites), 1, enzyme)
            self.assertEqual(len(r_sites), 1, enzyme)
            self.assertEqual(f_sites[0].strand, 1, enzyme)
            self.assertEqual(r_sites[0].strand, -1, enzyme)

            f_oh = f_sites[0].overhang_seq(fwd)
            r_oh = r_sites[0].overhang_seq(rev)
            self.assertTrue(f_oh, f"{enzyme}: no overhang found")
            self.assertEqual(
                reverse_complement(f_oh), r_oh,
                f"{enzyme}: reverse-strand overhang {r_oh!r} is not the "
                f"complement of forward {f_oh!r}",
            )

    def test_type_iis_cuts_outside_site(self):
        for enzyme in ("BsaI", "BbsI", "BsmBI", "SapI"):
            self.assertTrue(E.get(enzyme).cuts_outside_site, enzyme)
        for enzyme in ("EcoRI", "KpnI", "SmaI"):
            self.assertFalse(E.get(enzyme).cuts_outside_site, enzyme)

    def test_linear_end_site_cannot_cut(self):
        """A Type IIS site at the very end binds but has nowhere to cut."""
        m = DnaSeq("AAAA" + E.get("BsaI").site)  # cut would fall past the end
        self.assertEqual(find_sites(m, ["BsaI"]), [])

    def test_origin_spanning_site_found_once(self):
        """EcoRI straddling the origin of a circle is one site, not zero or two."""
        inner = clean_dna(500, 3, ("EcoRI",))
        # Place GAATTC so three bases sit at the end and three at the start.
        seq = "TTC" + inner + "GAA"
        circ = DnaSeq(seq, circular=True)
        sites = find_sites(circ, ["EcoRI"])
        self.assertEqual(len(sites), 1)
        self.assertEqual(sites[0].start, len(seq) - 3)


class TestDigest(unittest.TestCase):
    def test_circular_single_cut_linearises(self):
        panel = ("EcoRI",)
        seq = clean_dna(900, 11, panel) + "GAATTC" + clean_dna(900, 12, panel)
        circ = DnaSeq(seq, circular=True)
        frags = digest(circ, ["EcoRI"])
        self.assertEqual(len(frags), 1)
        self.assertEqual(frags[0].length, len(seq))

    def test_circular_fragment_lengths_sum_to_molecule(self):
        panel = ("EcoRI", "BamHI", "HindIII")
        seq = (clean_dna(400, 1, panel) + "GAATTC" + clean_dna(400, 2, panel)
               + "GGATCC" + clean_dna(400, 3, panel) + "AAGCTT"
               + clean_dna(400, 4, panel))
        circ = DnaSeq(seq, circular=True)
        frags = digest(circ, ["EcoRI", "BamHI", "HindIII"])
        self.assertEqual(len(frags), 3)
        self.assertEqual(sum(f.length for f in frags), len(seq))

    def test_linear_fragment_lengths_sum_to_molecule(self):
        seq = clean_dna(300, 5, ("EcoRI",)) + "GAATTC" + clean_dna(300, 6, ("EcoRI",))
        lin = DnaSeq(seq)
        frags = digest(lin, ["EcoRI"])
        self.assertEqual(len(frags), 2)
        self.assertEqual(sum(f.length for f in frags), len(seq))

    def test_uncut_circle_yields_no_fragments(self):
        circ = DnaSeq(random_dna(1000, 13), circular=True)
        self.assertEqual(digest(circ, ["NotI"]), [])

    def test_shared_cut_position_is_not_a_phantom_fragment(self):
        """SmaI and XmaI share a site; a double digest must not emit 0 bp."""
        panel = ("SmaI",)
        seq = clean_dna(500, 21, panel) + "CCCGGG" + clean_dna(500, 22, panel)
        lin = DnaSeq(seq)
        frags = digest(lin, ["SmaI", "XmaI"])
        self.assertTrue(all(f.length > 0 for f in frags))
        self.assertEqual(sum(f.length for f in frags), len(seq))

    def test_digest_invariant_under_revcomp(self):
        """Flipping the molecule must not change the band pattern."""
        panel = ("EcoRI", "HindIII")
        seq = (clean_dna(300, 31, panel) + "GAATTC" + clean_dna(250, 32, panel)
               + "AAGCTT" + clean_dna(700, 33, panel))
        a = sorted(f.length for f in digest(DnaSeq(seq, circular=True),
                                           ["EcoRI", "HindIII"]))
        b = sorted(f.length for f in digest(
            DnaSeq(reverse_complement(seq), circular=True), ["EcoRI", "HindIII"]))
        self.assertEqual(a, b)

    def test_unique_and_non_cutters_are_disjoint(self):
        circ = DnaSeq(random_dna(3000, 17), circular=True)
        uniq = {s.name for s in unique_cutters(circ)}
        none_ = set(non_cutters(circ))
        self.assertEqual(uniq & none_, set())

    def test_gel_bands_merge_unresolvable(self):
        from plasmid.digest import Fragment
        frags = [Fragment(0, 0, n, None, None) for n in (1000, 1005, 500)]
        bands = gel_bands(frags)
        self.assertEqual(len(bands), 2)
        self.assertEqual(bands[0][1], 2)  # the two ~1 kb fragments co-migrate


class TestEnzymeTable(unittest.TestCase):
    def test_no_duplicate_names(self):
        self.assertEqual(len(E.ENZYMES), len({e.name for e in E.ENZYMES.values()}))

    def test_isoschizomers_exist_or_are_noted(self):
        """An isoschizomer named in the table should share the same site."""
        for enz in E.ENZYMES.values():
            for other in enz.isoschizomers:
                if other in E.ENZYMES:
                    self.assertEqual(
                        E.ENZYMES[other].site, enz.site,
                        f"{enz.name} and {other} are listed as isoschizomers "
                        f"but have different sites",
                    )

    def test_cut_positions_are_sane(self):
        for enz in E.ENZYMES.values():
            self.assertGreaterEqual(enz.cut_top, 0, enz.name)
            self.assertGreaterEqual(enz.cut_bottom, 0, enz.name)
            self.assertLessEqual(abs(enz.overhang), 5, enz.name)

    def test_palindromic_enzymes_have_symmetric_cuts(self):
        """For a palindromic site, cut_top + cut_bottom must equal the site length.

        This is forced by the two-fold symmetry of the enzyme: it makes the
        same cut on each strand. A table entry violating it is a typo.
        """
        for enz in E.ENZYMES.values():
            if enz.is_palindromic and not enz.cuts_outside_site:
                self.assertEqual(
                    enz.cut_top + enz.cut_bottom, enz.site_length,
                    f"{enz.name} ({enz.site}) has asymmetric cuts "
                    f"{enz.cut_top}/{enz.cut_bottom} on a palindromic site",
                )


if __name__ == "__main__":
    unittest.main(verbosity=2)


class TestGenBankAndLinearMap(unittest.TestCase):
    def test_genbank_round_trip(self):
        from plasmid import read_genbank, write_genbank
        from plasmid.features import Feature, Record
        seq = DnaSeq("ATGCGTTAACCGT", circular=True, name="pTEST")
        rec = Record(
            seq,
            [Feature(0, 6, strand=1, type="CDS", qualifiers={"gene": ["foo"]})],
            description="test plasmid",
            accession="TEST01",
        )
        parsed = read_genbank(write_genbank(rec))
        self.assertEqual(parsed.seq.bases, rec.seq.bases)
        self.assertTrue(parsed.seq.circular)
        self.assertEqual(parsed.features[0].start, 0)
        self.assertEqual(parsed.features[0].end, 6)
        self.assertEqual(parsed.features[0].qualifiers["gene"], ["foo"])

    def test_linear_map_is_valid_svg(self):
        import xml.etree.ElementTree as ET
        from plasmid.features import Feature, Record
        from plasmid.render import render_map
        rec = Record(
            DnaSeq("ACGTACGT", circular=False, name="linear"),
            [Feature(1, 5, label="insert")],
        )
        ET.fromstring(render_map(rec))


class TestRender(unittest.TestCase):
    def _demo(self):
        import pathlib, sys
        sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "demo"))
        from build_demo import build
        return build()

    def test_tracks_separate_overlapping_features(self):
        from plasmid.features import Feature
        from plasmid.render import assign_tracks
        n = 1000
        feats = [
            Feature(0, 500, label="big"),
            Feature(100, 200, label="nested"),
            Feature(600, 700, label="elsewhere"),
        ]
        tracks = assign_tracks(feats, n, pad=0)
        self.assertNotEqual(tracks[id(feats[0])], tracks[id(feats[1])])
        self.assertEqual(tracks[id(feats[0])], tracks[id(feats[2])])

    def test_tracks_handle_origin_spanning_overlap(self):
        from plasmid.features import Feature
        from plasmid.render import assign_tracks
        n = 1000
        wrapping = Feature(950, 50, label="wraps")
        inside = Feature(980, 20, label="also wraps")
        tracks = assign_tracks([wrapping, inside], n, pad=0)
        self.assertNotEqual(tracks[id(wrapping)], tracks[id(inside)])

    def test_features_that_do_not_overlap_all_sit_on_the_backbone(self):
        """Close is not overlapping: a tight cassette stays on the line."""
        from plasmid.features import Feature, Record
        from plasmid.render import CircularMap
        from plasmid.seq import DnaSeq
        seq = DnaSeq("ATGC" * 1325, circular=True, name="p")
        spans = [(5000, 5019), (5019, 5044), (5059, 5065), (5080, 5098),
                 (5107, 5125), (5280, 0), (0, 30)]
        rec = Record(seq, [Feature(a, b, label=str(a)) for a, b in spans])
        cmap = CircularMap(rec)
        self.assertEqual(set(cmap.tracks.values()), {0})
        # One shared base is an overlap, and still gets its own ring.
        rec.features.append(Feature(5018, 5020, label="straddles"))
        self.assertEqual(CircularMap(rec).tracks[id(rec.features[-1])], 1)

    def test_a_whole_molecule_feature_overlaps_everything(self):
        from plasmid.features import Feature
        from plasmid.render import assign_tracks
        for whole in (Feature(0, 1000, label="all"), Feature(300, 300, label="all")):
            inside = Feature(100, 200, label="in")
            tracks = assign_tracks([whole, inside], 1000)
            self.assertEqual((tracks[id(whole)], tracks[id(inside)]), (0, 1))

    def test_svg_is_well_formed_and_contains_everything(self):
        import xml.etree.ElementTree as ET
        from plasmid.render import CircularMap
        rec = self._demo()
        svg = CircularMap(rec).render()
        ET.fromstring(svg)                      # raises if malformed
        for feat in rec.features:
            self.assertIn(feat.display_label, svg, feat.display_label)

    def test_labels_do_not_overlap(self):
        """No two label boxes may intersect, on any ring."""
        from plasmid.render import CircularMap, _Label
        rec = self._demo()
        cmap = CircularMap(rec)
        labels = [_Label(p, f"EcoRV ({p})", 200) for p in range(0, len(rec.seq), 97)]
        placed = cmap._place_labels(labels)
        for i, a in enumerate(placed):
            for b in placed[i + 1:]:
                overlaps = (a.x0 < b.x1 and b.x0 < a.x1
                            and a.y0 < b.y1 and b.y0 < a.y1)
                self.assertFalse(
                    overlaps,
                    f"{a.text!r} and {b.text!r} overlap after layout",
                )

    def test_label_order_follows_the_circle(self):
        """Leaders cannot cross if labels keep the angular order of their anchors.

        This is the half of the no-crossing property that does not depend
        on where the labels happen to land; the intersections themselves
        are tested on the finished drawing below.
        """
        from plasmid.render import CircularMap, _Label
        rec = self._demo()
        cmap = CircularMap(rec)
        labels = [_Label(p, f"site ({p})", 200) for p in range(0, len(rec.seq), 53)]
        placed = cmap._place_labels(labels)
        # The sequence is opened at the widest empty arc, so the anchors are
        # in cyclic order: ascending, with exactly one wrap.
        anchors = [cmap.theta(la.pos) for la in placed]
        descents = sum(1 for a, b in zip(anchors, anchors[1:]) if b < a)
        self.assertLessEqual(descents, 1, "anchors are not in cyclic order")
        angles = [la.angle for la in placed]
        self.assertEqual(angles, sorted(angles), "layout reordered the labels")

    def test_a_name_too_long_for_its_arc_moves_outside(self):
        """A feature whose name will not fit on its arc is labelled on the ring."""
        import re as _re
        from plasmid.features import Feature, Record
        from plasmid.render import CircularMap
        from plasmid.seq import DnaSeq
        seq = DnaSeq("AT" * 1500, circular=True, name="p")
        long_name = "an extremely long feature name that cannot possibly fit"
        rec = Record(seq, [Feature(0, 150, label=long_name)])
        svg = CircularMap(rec).render(sites=[])
        self.assertIn(long_name, svg)
        self.assertNotIn("<textPath", svg)
        # Short name, same arc: now it fits and is set along the feature.
        rec = Record(seq, [Feature(0, 450, label="ori")])
        self.assertIn("<textPath", CircularMap(rec).render(sites=[]))

    def test_canvas_contains_all_label_text(self):
        """Nothing may be clipped: the viewBox must cover every label."""
        import re as _re
        from plasmid.render import CircularMap
        rec = self._demo()
        svg = CircularMap(rec).render()
        vb = [float(v) for v in _re.search(r'viewBox="([^"]+)"', svg).group(1).split()]
        minx, miny, w, h = vb
        for m in _re.finditer(r'<text x="(-?[\d.]+)" y="(-?[\d.]+)"', svg):
            x, y = float(m.group(1)), float(m.group(2))
            self.assertGreaterEqual(x, minx - 1)
            self.assertLessEqual(x, minx + w + 1)
            self.assertGreaterEqual(y, miny - 1)
            self.assertLessEqual(y, miny + h + 1)

    def test_canvas_contains_whole_label_boxes(self):
        """Not just the anchor point: the last glyph must be inside too.

        The anchor-point check above passes happily while a long enzyme name
        runs off the right-hand edge, which is exactly the failure this
        guards against.
        """
        import re as _re
        from plasmid.render import CircularMap, _text_width
        rec = self._demo()
        cmap = CircularMap(rec)
        svg = cmap.render()
        st = cmap.st
        minx, miny, w, h = [
            float(v) for v in _re.search(r'viewBox="([^"]+)"', svg).group(1).split()
        ]
        pattern = _re.compile(
            r'<text[^>]* x="(-?[\d.]+)" y="(-?[\d.]+)"[^>]*'
            r'text-anchor="(start|middle|end)"[^>]*>([^<]*)</text>'
        )
        found = 0
        for m in pattern.finditer(svg):
            x, y, anchor, text = (float(m.group(1)), float(m.group(2)),
                                  m.group(3), m.group(4))
            if not text.strip():
                continue
            found += 1
            width = _text_width(text, st.label_font_size, st.glyph_width_ratio)
            x0 = {"start": x, "middle": x - width / 2, "end": x - width}[anchor]
            self.assertGreaterEqual(x0, minx, f"{text!r} runs off the left edge")
            self.assertLessEqual(x0 + width, minx + w,
                                 f"{text!r} runs off the right edge")
            self.assertGreaterEqual(y - st.label_font_size, miny, text)
            self.assertLessEqual(y + st.label_font_size, miny + h, text)
        self.assertGreater(found, 10, "no labels were checked")

    def test_every_cut_site_leader_starts_on_the_backbone(self):
        """On the line itself, whether or not a feature covers it there."""
        import math
        import re as _re
        from plasmid.features import Feature, Record
        from plasmid.digest import find_sites
        from plasmid.render import CircularMap
        from plasmid.seq import DnaSeq
        bases = "GAATTC" + "AT" * 500 + "GGATCC" + "AT" * 500
        rec = Record(DnaSeq(bases, circular=True, name="p"),
                     [Feature(900, 1200, label="big"), Feature(950, 1100, label="in")])
        cmap = CircularMap(rec)
        svg = cmap.render(sites=find_sites(rec.seq, ["EcoRI", "BamHI"]))
        leaders = _re.search(r'<g class="leaders".*?</g>', svg, _re.S)
        starts = _re.findall(r'd="M (-?[\d.]+) (-?[\d.]+)', leaders.group(0))
        self.assertEqual(len(starts), 2)
        for x, y in starts:
            self.assertAlmostEqual(math.hypot(float(x), float(y)),
                                   cmap.st.backbone_radius, delta=0.1)
        # Underneath the features, so one that is covered is not drawn over.
        self.assertLess(leaders.start(), svg.index('class="feature"'))

    def test_no_leader_touches_a_name_or_another_leader(self):
        """Read back off the finished SVG, crowded and turned every way."""
        import re as _re
        from plasmid.render import CircularMap, _cross
        from plasmid.digest import unique_cutters
        from plasmid.enzymes import all_enzymes
        rec = self._demo()
        sites = unique_cutters(rec.seq, all_enzymes().values())
        self.assertGreater(len(sites), 25)
        for degrees in range(0, 360, 45):
            cmap = CircularMap(rec, rotation=degrees)
            svg = cmap.render(sites=sites)
            group = _re.search(r'<g class="leaders".*?</g>', svg, _re.S).group(0)
            runs = []
            for d in _re.findall(r' d="([^"]+)"', group):
                pts = [(float(a), float(b)) for a, b in
                       _re.findall(r"[ML] (-?[\d.]+) (-?[\d.]+)", d)]
                runs.append(list(zip(pts, pts[1:])))
            boxes = []
            for m in _re.finditer(
                    r'<text class="(?:site|feature)-label"[^>]*? x="(-?[\d.]+)" '
                    r'y="(-?[\d.]+)"[^>]*text-anchor="(\w+)"[^>]*>([^<]*)<', svg):
                x, y = float(m.group(1)), float(m.group(2))
                w = len(m.group(4)) * 12 * 0.58
                x0 = x if m.group(3) == "start" else x - w
                boxes.append((x0, y - 6, x0 + w, y + 6))
            self.assertEqual(len(runs), len(boxes))
            for i, run in enumerate(runs):
                for other in runs[i + 1:]:
                    self.assertFalse(any(_cross(a, b) for a in run for b in other),
                                     f"leaders cross at {degrees} degrees")
                for j, (x0, y0, x1, y1) in enumerate(boxes):
                    if i == j:
                        continue
                    diagonals = (((x0, y0), (x1, y1)), ((x0, y1), (x1, y0)))
                    self.assertFalse(
                        any(_cross(a, d) for a in run for d in diagonals),
                        f"a leader runs through a name at {degrees} degrees")

    def test_a_white_feature_is_still_visible(self):
        """Some files colour promoters white, which on this page is nothing."""
        from plasmid.features import Feature
        from plasmid.render import PALE, feature_colors
        for white in ("#ffffff", "#FFF", "#fefefe"):
            feature = Feature(0, 10, label="T7 promoter", color=white)
            self.assertEqual(feature_colors(feature)[0], PALE)
            self.assertEqual(feature.color, white)
        self.assertEqual(feature_colors(Feature(0, 10, color="#ccffcc"))[0], "#ccffcc")

    def test_the_caption_is_not_part_of_what_turns(self):
        import xml.etree.ElementTree as ET
        from plasmid.render import CircularMap
        rec = self._demo()
        root = ET.fromstring(CircularMap(rec, rotation=70).render())
        ns = "{http://www.w3.org/2000/svg}"
        turning = [g for g in root.iter(ns + "g") if g.get("class") == "map-turns"]
        self.assertEqual(len(turning), 1)
        self.assertNotIn(rec.name, "".join(turning[0].itertext()))
        self.assertIn(rec.name, [t.text for t in root.findall(ns + "text")])
        # The turn is about the origin, so that has to be the middle.
        x, y, w, h = map(float, root.get("viewBox").split())
        self.assertAlmostEqual(x + w / 2, 0, delta=0.11)
        self.assertAlmostEqual(y + h / 2, 0, delta=0.11)

    def test_linear_cut_site_names_clear_each_other_and_touch_the_axis(self):
        import re as _re
        from plasmid.digest import find_sites
        from plasmid.render import LinearMap
        from app.api import linear_view
        rec = linear_view(self._demo())
        sites = find_sites(rec.seq)
        svg = LinearMap(rec).render(sites=sites)
        axis = _re.search(r'y1="([\d.]+)"[^>]*stroke-width="3"', svg).group(1)
        xs = [float(v) for v in _re.findall(r'translate\(([\d.]+) ', svg)]
        self.assertEqual(len(xs), len(sites))
        self.assertTrue(all(b - a > 14 for a, b in zip(xs, xs[1:])))
        # The leaders, which are the only unfilled paths on this map.
        starts = _re.findall(r'fill="none"[^>]*d="M [\d.]+ ([\d.]+) ', svg)
        self.assertEqual(len(starts), len(sites))
        self.assertEqual(set(starts), {axis})


class TestGenBankIO(unittest.TestCase):
    """GenBank import/export, with attention to the plasmid-specific cases."""

    @staticmethod
    def _plasmid(bases_len=600):
        from plasmid.seq import DnaSeq
        from plasmid.features import Feature, Record
        import random
        rng = random.Random(7)
        bases = "".join(rng.choice("ACGT") for _ in range(bases_len))
        seq = DnaSeq(bases, circular=True, name="pTEST")
        return Record(seq, [], description="Synthetic test plasmid")

    def test_round_trip_preserves_sequence_and_topology(self):
        from plasmid.io_genbank import read_genbank, write_genbank
        rec = self._plasmid()
        back = read_genbank(write_genbank(rec))
        self.assertEqual(back.seq.bases, rec.seq.bases)
        self.assertTrue(back.seq.circular)
        self.assertEqual(back.name, "pTEST")

    def test_origin_spanning_feature_survives_round_trip(self):
        """join(500..600,1..80) is how GenBank writes a feature over the origin.

        The previous parser rejected this form and dropped the feature
        without a word, which on a plasmid loses exactly the annotations
        most worth keeping.
        """
        from plasmid.features import Feature
        from plasmid.io_genbank import read_genbank, write_genbank
        rec = self._plasmid()
        rec.add(Feature(500, 80, strand=1, type="rep_origin",
                        qualifiers={"label": ["ori"]}))

        text = write_genbank(rec)
        self.assertIn("join(501..600,1..80)", text)

        back = read_genbank(text)
        self.assertEqual(len(back.features), 1)
        f = back.features[0]
        self.assertEqual((f.start, f.end), (500, 80))
        self.assertTrue(f.wraps(back.seq))
        self.assertEqual(f.length(back.seq), 180)

    def test_two_exon_join_is_not_mistaken_for_an_origin_wrap(self):
        """A real multi-segment join keeps outer bounds and records itself."""
        from plasmid.io_genbank import read_genbank, ORIGINAL_LOCATION
        rec = self._plasmid()
        body = (
            "LOCUS       pTEST              600 bp    DNA     circular SYN\n"
            "FEATURES             Location/Qualifiers\n"
            "     CDS             join(100..200,300..400)\n"
            '                     /product="spliced thing"\n'
            "ORIGIN\n"
            + "".join(
                f"{i + 1:>9} " + rec.seq.bases[i:i + 60].lower() + "\n"
                for i in range(0, 600, 60)
            )
            + "//\n"
        )
        back = read_genbank(body)
        f = back.features[0]
        self.assertEqual((f.start, f.end), (99, 400))
        self.assertFalse(f.wraps(back.seq))
        self.assertEqual(f.qualifiers[ORIGINAL_LOCATION],
                         ["join(100..200,300..400)"])

    def test_complement_and_partial_bounds(self):
        from plasmid.io_genbank import _parse_location
        self.assertEqual(_parse_location("complement(10..20)").strand, -1)
        self.assertEqual(_parse_location("complement(10..20)").segments, ((9, 20),))
        self.assertEqual(_parse_location("<1..500").segments, ((0, 500),))
        self.assertEqual(_parse_location("100..>500").segments, ((99, 500),))
        self.assertEqual(_parse_location("417").segments, ((416, 417),))

    def test_translation_is_not_corrupted_by_line_wrapping(self):
        """A /translation wraps mid-sequence: rejoining must not insert spaces."""
        from plasmid.io_genbank import read_genbank, write_genbank
        from plasmid.features import Feature
        rec = self._plasmid()
        protein = "MKVLIEAGRTQ" * 12          # long enough to wrap
        rec.add(Feature(0, 396, strand=1, type="CDS",
                        qualifiers={"translation": [protein]}))
        back = read_genbank(write_genbank(rec))
        self.assertEqual(back.features[0].qualifiers["translation"][0], protein)

    def test_note_wrapping_restores_word_spaces(self):
        from plasmid.io_genbank import read_genbank, write_genbank
        from plasmid.features import Feature
        rec = self._plasmid()
        note = " ".join(["resistance marker conferring ampicillin tolerance"] * 4)
        rec.add(Feature(10, 300, type="misc_feature",
                        qualifiers={"note": [note]}))
        back = read_genbank(write_genbank(rec))
        self.assertEqual(back.features[0].qualifiers["note"][0], note)

    def test_unparsable_location_is_kept_not_dropped(self):
        from plasmid.io_genbank import read_genbank, ORIGINAL_LOCATION
        rec = self._plasmid()
        body = (
            "LOCUS       pTEST              600 bp    DNA     circular SYN\n"
            "FEATURES             Location/Qualifiers\n"
            "     misc_feature    some-nonsense-location\n"
            "ORIGIN\n"
            + "".join(
                f"{i + 1:>9} " + rec.seq.bases[i:i + 60].lower() + "\n"
                for i in range(0, 600, 60)
            )
            + "//\n"
        )
        back = read_genbank(body)
        self.assertEqual(len(back.features), 1)
        self.assertIn(ORIGINAL_LOCATION, back.features[0].qualifiers)

    def test_digest_is_unchanged_by_a_genbank_round_trip(self):
        """The invariant that matters: I/O must not move a single cut."""
        from plasmid.digest import digest
        from plasmid.enzymes import common_set
        from plasmid.io_genbank import read_genbank, write_genbank
        rec = self._plasmid(3000)
        enzymes = common_set()
        before = digest(rec.seq, enzymes)
        after = digest(read_genbank(write_genbank(rec)).seq, enzymes)
        self.assertEqual([f.length for f in before], [f.length for f in after])
        self.assertTrue(before, "the test construct should be cut at all")


class TestRebaseValidator(unittest.TestCase):
    """Regression tests for tools/validate_enzymes.py.

    All three bugs below made a correct enzyme table look wrong, which is
    the failure mode that wastes the most time: it sends you editing cut
    positions that were already right.
    """

    @staticmethod
    def _tool():
        import importlib.util, pathlib, sys
        root = pathlib.Path(__file__).resolve().parent.parent
        spec = importlib.util.spec_from_file_location(
            "validate_enzymes", root / "tools" / "validate_enzymes.py"
        )
        module = importlib.util.module_from_spec(spec)
        sys.modules["validate_enzymes"] = module
        spec.loader.exec_module(module)
        return module

    def test_type_iis_strand_pair_is_combined(self):
        """REBASE writes a Type IIS enzyme as two lines, one per strand.

        Keyed by name the second overwrote the first, leaving only the
        complementary-strand form, so BsaI/Esp3I/SapI appeared to disagree.
        """
        tool = self._tool()
        self.assertEqual(
            tool.parse_entry(["CGTCTCN^", "^NNNNNGAGACG"]), ("CGTCTC", 7, 11)
        )
        self.assertEqual(
            tool.parse_entry(["GCTCTTCN^", "^NNNNGAAGAGC"]), ("GCTCTTC", 8, 11)
        )
        self.assertEqual(
            tool.parse_entry(["GGTCTCN^", "^NNNNNGAGACC"]), ("GGTCTC", 7, 11)
        )

    def test_prototype_in_parentheses_does_not_hide_the_site(self):
        """'Acc65I (KpnI)   G^GTACC' -- the site is the last field."""
        import tempfile, pathlib
        tool = self._tool()
        text = (
            "REBASE version 612                        bionet.612\n"
            " \n"
            "Acc65I (KpnI)                     G^GTACC\n"
            "EcoRV                             GAT^ATC\n"
            "Esp3I                             CGTCTCN^\n"
            "Esp3I                             ^NNNNNGAGACG\n"
        )
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "link_bionet"
            path.write_text(text, encoding="utf-8")
            reference = tool.read_bionet(path)

        self.assertIn("Acc65I", reference)
        self.assertEqual(tool.parse_entry(reference["Acc65I"]), ("GGTACC", 1, 5))
        # EcoRV has no 'I' in its name: the old name pattern excluded it.
        self.assertIn("EcoRV", reference)
        self.assertEqual(tool.parse_entry(reference["EcoRV"]), ("GATATC", 3, 3))
        self.assertEqual(len(reference["Esp3I"]), 2)

    def test_header_lines_are_not_read_as_enzymes(self):
        import tempfile, pathlib
        tool = self._tool()
        text = (
            "REBASE version 612                        bionet.612\n"
            "Rich Roberts                                    Nov 30 2026\n"
            "EcoRI                             G^AATTC\n"
        )
        with tempfile.TemporaryDirectory() as d:
            path = pathlib.Path(d) / "link_bionet"
            path.write_text(text, encoding="utf-8")
            reference = tool.read_bionet(path)
        self.assertEqual(list(reference), ["EcoRI"])

    def test_explicit_offset_notation_still_parses(self):
        tool = self._tool()
        self.assertEqual(tool.parse_entry(["GGTCTC(1/5)"]), ("GGTCTC", 7, 11))
        self.assertEqual(tool.parse_entry(["G^AATTC"]), ("GAATTC", 1, 5))


class TestEnzymeTableProvenance(unittest.TestCase):
    def test_every_verified_entry_names_its_reference(self):
        from plasmid.enzymes import ENZYMES, VALIDATED_AGAINST
        if any(e.verified for e in ENZYMES.values()):
            self.assertIn("REBASE", VALIDATED_AGAINST)

    def test_table_is_internally_consistent(self):
        from plasmid.enzymes import ENZYMES
        for enzyme in ENZYMES.values():
            self.assertGreater(len(enzyme.site), 0, enzyme.name)
            self.assertGreaterEqual(enzyme.cut_top, 0, enzyme.name)
            self.assertGreaterEqual(enzyme.cut_bottom, 0, enzyme.name)


class TestRotation(unittest.TestCase):
    """Turning the map is a view change and nothing more.

    The animation in the viewer reads its geometry off the rendered SVG,
    so the attributes it needs are part of the renderer's contract and
    are pinned here.
    """

    def _demo(self):
        import pathlib, sys
        sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "demo"))
        from build_demo import build
        return build()

    def test_rotation_moves_the_geometry(self):
        from plasmid.render import CircularMap
        rec = self._demo()
        plain = CircularMap(rec)
        turned = CircularMap(rec, rotation=90)
        # Position 0 sits at twelve o'clock; a quarter turn puts it at three.
        x, y = plain.point(0, 100)
        self.assertAlmostEqual(x, 0, places=6)
        self.assertAlmostEqual(y, -100, places=6)
        x, y = turned.point(0, 100)
        self.assertAlmostEqual(x, 100, places=6)
        self.assertAlmostEqual(y, 0, places=6)

    def test_a_full_turn_comes_back_to_the_start(self):
        from plasmid.render import CircularMap
        rec = self._demo()
        for pos in (0, 137, 2000):
            a = CircularMap(rec).point(pos, 90)
            b = CircularMap(rec, rotation=360).point(pos, 90)
            self.assertAlmostEqual(a[0], b[0], places=6)
            self.assertAlmostEqual(a[1], b[1], places=6)

    def test_rotation_leaves_the_numbers_alone(self):
        """A turned map is the same molecule: same names, same ticks."""
        import re
        from plasmid.render import CircularMap
        rec = self._demo()
        texts = lambda svg: sorted(re.findall(r">([^<>]+)</text>", svg))
        self.assertEqual(
            texts(CircularMap(rec).render()),
            texts(CircularMap(rec, rotation=137).render()),
        )

    def test_the_origin_marker_turns_with_the_map(self):
        """It used to be drawn at a hard-coded twelve o'clock."""
        import re
        from plasmid.render import CircularMap
        rec = self._demo()
        wedge = lambda svg: re.search(
            r'<path d="(M [^"]+)" fill="[^"]*"><title>position 1</title>', svg).group(1)
        self.assertNotEqual(wedge(CircularMap(rec).render()),
                            wedge(CircularMap(rec, rotation=90).render()))

    def test_labels_are_laid_out_afresh_for_the_new_angle(self):
        """Not spun with the picture: still horizontal, still not touching."""
        from plasmid.render import CircularMap, _Label
        rec = self._demo()
        for degrees in (0, 37, 90, 211, 300):
            cmap = CircularMap(rec, rotation=degrees)
            labels = [_Label(pos, f"BamHI ({pos})", 200)
                      for pos in range(0, len(rec.seq), 97)]
            placed = cmap._place_labels(labels)
            for i, a in enumerate(placed):
                for b in placed[i + 1:]:
                    dx = min(a.x1, b.x1) - max(a.x0, b.x0)
                    dy = min(a.y1, b.y1) - max(a.y0, b.y0)
                    self.assertFalse(
                        dx > 0 and dy > 0,
                        f"{a.text} and {b.text} overlap at {degrees} degrees",
                    )

    def test_the_svg_carries_what_the_unroll_animation_needs(self):
        import re
        from plasmid.render import CircularMap, MapStyle
        rec = self._demo()
        st = MapStyle()
        svg = CircularMap(rec, rotation=45).render()
        read = lambda key: re.search(rf'data-{key}="([^"]+)"', svg).group(1)
        self.assertAlmostEqual(float(read("backbone")), st.backbone_radius)
        self.assertAlmostEqual(float(read("thickness")), st.feature_thickness)
        self.assertAlmostEqual(float(read("track-step")),
                               st.feature_thickness + st.track_gap)
        self.assertAlmostEqual(float(read("rotation")), 45.0)
        self.assertEqual(int(read("length")), len(rec.seq))

    def test_every_feature_says_which_track_it_is_on(self):
        import re
        from plasmid.render import CircularMap
        rec = self._demo()
        cmap = CircularMap(rec)
        svg = cmap.render()
        # A primer rides rings of its own outside the features, so its
        # track is where those rings fall in feature-track units.
        found = {
            int(m.group(1)): float(m.group(2))
            for m in re.finditer(
                r'class="feature(?: primer)?" data-feature="(\d+)" '
                r'data-track="([\d.]+)"', svg)
        }
        self.assertEqual(len(found), len(rec.features))
        step = cmap.st.feature_thickness + cmap.st.track_gap
        for index, feature in enumerate(rec.features):
            self.assertAlmostEqual(
                found[index],
                (cmap.track_radius(feature) - cmap.st.backbone_radius) / step,
                places=2)
            if feature.style != "primer":
                self.assertEqual(found[index], cmap.tracks[id(feature)])

    def test_the_chain_cannot_be_pushed_onto_its_own_tail(self):
        """Evenly spaced labels leave no wide gap to open the circle at.

        The relaxation lays the ring out as a straight line, so without a
        force closing that line the whole chain creeps forward and its
        last labels land on top of its first -- two labels a few hundred
        bases apart drawn in the same place.  Whatever else happens, the
        labels must stay inside one turn.
        """
        import math
        from plasmid.render import CircularMap, _Label
        rec = self._demo()
        for degrees in (0, 30, 90, 150, 240, 330):
            cmap = CircularMap(rec, rotation=degrees)
            labels = [_Label(pos, f"BamHI ({pos})", 200)
                      for pos in range(0, len(rec.seq), 97)]
            placed = cmap._place_labels(labels)
            span = placed[-1].angle - placed[0].angle
            self.assertLess(span, 2 * math.pi,
                            f"labels spill past a full turn at {degrees} degrees")

    def test_a_linear_map_ignores_rotation(self):
        """There is no angle to turn, so the axis must not come out tilted."""
        from app import api
        rec = self._demo()
        self.assertEqual(api.map_svg(rec, [], linear=True),
                         api.map_svg(rec, [], linear=True, rotation=90))
