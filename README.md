# PlasmidStudio

An open desktop alternative to SnapGene, for molecular biology labs.

Status: **engine v0.1, working.** Sequence model, restriction analysis and
circular map rendering are implemented and tested. No GUI yet.

---

## Why these choices

**Desktop, not web.** Compute runs on the user's machine, so there is no
hosting bill per user, it works without internet, and unpublished sequence
never leaves the institute. That last point is not a footnote — it is the
main objection labs raise to browser tools.

**Zero dependencies.** The engine runs on the Python standard library
alone. This is a packaging decision, not purism: every dependency has to be
bundled into a signed Windows installer, and each one is download weight and
another thing that breaks on a lab PC that has not been updated in two
years. Biopython would have supplied the GenBank parser, but at ~40 MB to
use a few percent of it, and the sequence engine is the product's core
anyway.

**SVG for maps.** Resolution independent, so a map drops into a thesis at
any size; it is text, so it diffs and can be asserted on in tests; and every
desktop shell can display it with nothing extra installed.

---

## Layout

```
plasmid/
  seq.py        DnaSeq: topology, IUPAC, circular coordinates, translation
  features.py   Feature and Record: annotations, GenBank feature keys
  enzymes.py    Curated restriction enzyme table
  digest.py     Site finding, cut geometry, digests, gel bands
  render.py     Circular map -> SVG
tools/
  validate_enzymes.py   Check the enzyme table against a REBASE download
demo/
  build_demo.py         Synthetic construct + rendered map
tests/
  test_engine.py        29 tests
```

## Try it

```bash
python3 demo/build_demo.py      # prints an analysis, writes demo/demo_map.svg
python3 -m unittest discover -s tests
```

---

## The two things that are easy to get wrong

**Circular coordinates.** A plasmid has no privileged origin, so features
and restriction sites can span the junction. Internally everything is
0-based half-open; `start > end` means "over the origin". Conversion to
GenBank's 1-based inclusive numbering happens only at the I/O boundary.
There is a test asserting that rotating a plasmid does not change its
digest, which is the invariant that catches most coordinate bugs.

**Reverse-strand cut geometry.** For a site found on the bottom strand at
top-strand position `p` with site length `L`:

```
top_cut    = p + L - cut_bottom
bottom_cut = p + L - cut_top
```

For a palindromic enzyme this collapses to the forward result. For Type IIS
enzymes it correctly puts the cut *upstream* of the site. Getting this wrong
is the classic Golden Gate bug: overhangs come out reverse-complemented and
nothing ligates. Tested for BsaI, BbsI, BsmBI and SapI.

---

## Before this plans real cloning

The enzyme table is a hand-curated working set of ~70 enzymes. Hand-curated
means fallible, and a wrong cut position does not announce itself — it gives
you a map that looks right and a ligation that fails.

Every entry is marked `verified=False`. To clear that:

1. Download `link_bionet` from REBASE
   (http://rebase.neb.com/rebase/rebase.files.html — free for academic use).
2. `python3 tools/validate_enzymes.py path/to/link_bionet`
3. Fix any mismatch, then set `verified=True`.

The parser handles all REBASE notation — `G^AATTC`, `CATG^`, `^GATC`,
`GGTCTC(1/5)`, and degenerate sites — and is tested. The table itself has
not yet been checked against REBASE.

The UI should show the unverified state rather than hide it. If you ship
REBASE data, cite it.

---

## Roadmap

Done:
- Sequence model with circular topology and IUPAC ambiguity
- Feature/Record model on GenBank feature keys
- Restriction site finding, including origin-spanning and Type IIS
- Single and multiple digests, fragment lists, gel band prediction
- Unique cutters, non-cutters
- Circular map rendering with track assignment and label relaxation

Next, roughly in order of value:
1. **GenBank import/export** — without this nothing real gets in. The
   format is the universal interchange; SnapGene's `.dna` is proprietary but
   it reads and writes GenBank.
2. **Linear maps** — for PCR products and inserts.
3. **Sequence editor view** — bases with features and translation, the
   screen people live in.
4. **Cloning simulation** — the cut geometry already produces overhangs, so
   restriction/ligation and Gibson assembly are mostly bookkeeping on top.
5. **Primer design and in-silico PCR** — Tm, specificity, product size.
6. **Sanger `.ab1` import and clone validation** — batch-align traces to the
   expected construct and flag mismatches. This is the feature SnapGene
   handles poorly and that labs need weekly.
7. **Desktop shell** — local server plus PyWebView or Tauri, packaged with
   PyInstaller. Reuses existing Flask skills rather than learning Qt.

Packaging is the real tax, not the science. Budget weeks for the Windows
installer, code signing and update channel.
