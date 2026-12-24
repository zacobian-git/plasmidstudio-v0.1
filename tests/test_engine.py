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

    def test_svg_is_well_formed_and_contains_everything(self):
        import xml.etree.ElementTree as ET
        from plasmid.render import CircularMap
        rec = self._demo()
        svg = CircularMap(rec).render()
        ET.fromstring(svg)                      # raises if malformed
        for feat in rec.features:
            self.assertIn(feat.display_label, svg, feat.display_label)

    def test_labels_do_not_overlap(self):
        """Every label in a column must clear its neighbour."""
        from plasmid.render import CircularMap, MapStyle
        rec = self._demo()
        cmap = CircularMap(rec)
        from plasmid.render import _Label
        labels = [_Label(p, f"L{p}", 200) for p in range(0, len(rec.seq), 97)]
        placed = cmap._place_labels(labels)
        for side in (1, -1):
            ys = sorted(la.y for la in placed if la.side == side)
            gaps = [b - a for a, b in zip(ys, ys[1:])]
            if gaps:
                self.assertGreaterEqual(
                    min(gaps), cmap.st.min_label_gap - 1e-6,
                    "labels overlap after relaxation",
                )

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
