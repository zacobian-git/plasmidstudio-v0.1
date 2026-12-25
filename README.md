# PlasmidStudio

An open desktop alternative to SnapGene, for molecular biology labs.

Status: **engine v0.2 plus a working local viewer.** Sequence model,
restriction analysis, GenBank I/O, auto-annotation, cloning simulation,
primer design, Sanger clone validation and map rendering are implemented
and tested, with a browser UI served from localhost. 178 tests.

The enzyme table has been checked against REBASE: all 71 entries agree.

---

## Why these choices

**Local, not hosted.** Compute runs on the user's machine, so there is no
hosting bill per user, it works without internet, and unpublished sequence
never leaves the institute. That last point is not a footnote — it is the
main objection labs raise to browser tools.

The UI is HTML served by a server bound to `127.0.0.1`, which keeps all
three of those properties while making the map interactive for free: the
renderer already emits SVG, and a browser gives click, hover and zoom on it
without another line of drawing code. Re-implementing the same map in a
native toolkit would mean rewriting `render.py` as custom painting. The
same shell becomes a desktop app by wrapping it in PyWebView or Tauri, so
this is a step toward the packaged build rather than away from it.

**Zero dependencies.** The engine *and the server* run on the Python
standard library alone — `http.server` is enough for one user on one
machine, so there is nothing to `pip install`. This is a packaging decision, not purism: every dependency has to be
bundled into a signed Windows installer, and each one is download weight and
another thing that breaks on a lab PC that has not been updated in two
years. Biopython would have supplied the GenBank parser, but at ~40 MB to
use a few percent of it, and the sequence engine is the product's core
anyway.

**SVG for maps.** Resolution independent, so a map drops into a thesis at
any size; it is text, so it diffs and can be asserted on in tests; and every
desktop shell can display it with nothing extra installed.

**Labels are laid out, not just placed.** Every outside label hangs on a
ring at the angle of the thing it names and is then slid along that ring
until its text box clears its neighbours'. Sliding preserves the angular
order of the anchors, which is what makes the leaders -- chords between two
concentric circles, taken in order -- unable to cross. A crowded arc that
sliding cannot settle grows a second ring rather than letting two names
collide, and a feature whose name is too long for its own arc is sent to
the ring instead of having the name spill over its neighbours. The viewBox
is computed from the finished text boxes, so nothing is ever clipped.

---

## Layout

```
plasmid/
  seq.py        DnaSeq: topology, IUPAC, circular coordinates, translation
  features.py   Feature and Record: annotations, GenBank feature keys
  enzymes.py    Curated restriction enzyme table
  digest.py     Site finding, cut geometry, digests, gel bands
  render.py     Circular map -> SVG
  io_genbank.py GenBank read/write, including origin-spanning joins
  io_ab1.py     Sanger .ab1 (ABIF) reader, writer and quality trimming
  annotate.py   Auto-annotation: nucleotide and peptide-level matching
  cloning.py    Restriction/ligation, Golden Gate, Gibson
  primers.py    Nearest-neighbour Tm, primer design, in-silico PCR
  align.py      Seed-and-band alignment, clone validation
app/
  server.py     Local HTTP server, loopback only, stdlib only
  api.py        JSON views over the engine
  static/       index.html, app.js, style.css
tools/
  validate_enzymes.py   Check the enzyme table against a REBASE download
demo/
  build_demo.py         Synthetic construct + rendered map
tests/
  test_engine.py        Sequence, digests, rendering, GenBank I/O, REBASE tool
  test_annotate.py      Auto-annotation
  test_cloning.py       Restriction/ligation, Golden Gate, Gibson
  test_primers.py       Tm, primer design, in-silico PCR
  test_sanger.py        .ab1 parsing, alignment, clone validation
  test_app.py           API and server routes
```

## Try it

```bash
python3 plasmidstudio.py        # opens the viewer at http://127.0.0.1:8765
python3 demo/build_demo.py      # prints an analysis, writes demo/demo_map.svg
python3 -m unittest discover -s tests
```

In the viewer: **Load demo plasmid** to see it working, or **Open
GenBank…** for a real file. Tick enzymes on the left to change the map and
the digest; click a feature on the map or in the list to select it,
double-click it for its own sequence, and switch to the sequence view to
see the same span highlighted.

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

## The enzyme table has been validated

The table is a hand-curated working set of 71 enzymes, and every entry has
been checked against **REBASE 612** by `tools/validate_enzymes.py`:
71 agree, 0 disagree. `plasmid.enzymes.VALIDATED_AGAINST` records which
release, because a `verified` flag with no reference behind it says little.

To re-check against a newer release:

1. Download `link_bionet` from REBASE
   (http://rebase.neb.com/rebase/link_bionet — free for academic use).
2. `python3 tools/validate_enzymes.py path/to/link_bionet`
3. Fix any mismatch and update `VALIDATED_AGAINST`.

Validating it the first time exposed three bugs **in the checker, not the
table**, each of which made correct entries look wrong:

* REBASE writes a Type IIS enzyme as two lines, one per strand
  (`Esp3I CGTCTCN^` and `Esp3I ^NNNNNGAGACG`). Keyed by name, the second
  overwrote the first, so BsaI, Esp3I and SapI were compared against the
  complementary-strand form.
* A name may carry its prototype in parentheses (`Acc65I (KpnI)  G^GTACC`),
  and the site was read from the second field, which is `(KpnI)`. That alone
  turned 19 enzymes into "not found".
* The pattern used to spot a data line required an `I` in the name, which
  silently excluded every enzyme whose trailing Roman numeral has none —
  `EcoRV`.

All three now have regression tests. If you ship REBASE data, cite it.

Cite REBASE: Roberts RJ, Vincze T, Posfai J, Macelis D. REBASE — a database
for DNA restriction and modification. http://rebase.neb.com

---

## Honest limits

**The auto-annotation library is short elements only.** Promoters, tags,
recombinase sites, priming sites, protease sites, linkers. It deliberately
does *not* contain the CMV promoter, AmpR, EGFP or pUC ori, because those
run 600–1000 bp and an approximate copy is worse than nothing: it would
annotate confidently and be wrong. For those, build a library from files you
already trust:

```python
library = annotate.load_library_from_genbank(Path("vectors").glob("*.gb"))
annotate.annotate(record, extra=library)
```

A lab's own validated constructs are a better reference than any list
shipped in source code.

**Tm assumes conditions.** Defaults are 500 nM primer, 50 mM Na+, 1.5 mM
Mg2+, 0.2 mM dNTPs. Magnesium is worth +6 °C on a typical primer, so a Tm
quoted without its conditions means little; `Conditions.__str__` prints
them and the UI shows them under every result.

**A clone is not verified where nobody looked.** `validate_clone` reports
what fraction of the construct the reads actually cover, and the UI says so,
because a column of ticks from reads covering 26% of a plasmid is not a
verified clone.

**Multi-segment GenBank locations are approximated.** A spliced CDS is
imported with its outer bounds and the original location string kept in
`/_original_location`, since the engine's feature model holds one span.

---

## Roadmap

Done:
- Sequence model with circular topology and IUPAC ambiguity
- Feature/Record model on GenBank feature keys
- Restriction site finding, including origin-spanning and Type IIS
- Digests, fragment lists, gel band prediction, unique and non-cutters
- Enzyme table validated against REBASE 612 (71/71)
- Circular and linear map rendering: concentric tracks, non-crossing
  leaders, overlap-free labels, feature names set along their own arcs
- GenBank import/export, including `join(...)` features over the origin
- Auto-annotation, at nucleotide *and* peptide level, so a His6 tag is found
  whichever of its many codon spellings was used
- Cloning simulation: restriction/ligation, Golden Gate, Gibson
- Nearest-neighbour Tm with Mg2+, primer design, in-silico PCR with 5' tails
- Sanger `.ab1` reading, quality trimming, alignment, clone validation
- Local viewer: interactive map, enzyme picker, digest table, virtual gel,
  feature list, sequence view, auto-annotate, primer design, clone check
- Double-click any feature -- on either map or in the list -- for its own
  sequence, reverse-complemented and joined across the origin as needed,
  with its translation, and copy buttons for both

Next, roughly in order of value:
1. **Sequence editor** — editing, not just viewing: insert, delete, revcomp,
   with features moving correctly. Needs an undo model.
2. **Chromatogram display** — the .ab1 channel traces are already parsed;
   drawing them lets a user eyeball a disputed base instead of trusting Q.
3. **Primer specificity across the whole plasmid** — report where else a
   primer binds, not just the intended site.
4. **Feature library distribution** — a curated, citable set of the long
   elements, assembled from public vectors rather than written by hand.
5. **Desktop packaging** — wrap the existing server in PyWebView, package
   with PyInstaller, sign, and add an update channel. No UI rewrite: the
   shell is already the app.

Packaging is the real tax, not the science. Budget weeks for the Windows
installer, code signing and update channel.
