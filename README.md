# PlasmidStudio

An open desktop program for molecular biology labs.

Status: **1.0, a free desktop program for Windows.** Sequence model,
restriction analysis, GenBank, FASTA and `.dna` I/O,
auto-annotation, ORF finding, cloning simulation, primer design with a
whole-molecule specificity screen, site-directed mutagenesis, sequence
editing, Sanger clone validation with chromatograms and map rendering
are implemented and tested, in a window of its own or in a browser.

**What a pasted sequence gets named.** A file brings its own features; a
paste brings none, so its map is whatever auto-annotation recognises.
The built-in library used to be 31 short motifs and no long elements at
all, on the reasoning that an approximate 800-base "AmpR" is worse than
none -- which left a pasted vector annotated to a handful of six-base
hexamers. Across 176 commercial vectors it named 10% of what their own
files name.

Two changes. `plasmid/features_library.py` adds the elements a map is
actually labelled with -- the pUC and f1 origins, AmpR, CmR, KanR, HygR,
the CMV, SV40 and lac promoters, the polyadenylation signals, lacI,
ccdB, EGFP, GST -- each one cut from a public GenBank record at
coordinates it records, so every base can be traced and re-checked with
`python tools/build_feature_library.py --verify`. Nothing is typed in
from memory and nothing is copied out of another program's library.

And long elements are now matched approximately, because they have to
be: the AmpR in one vector differs from the next by a few silent bases
and a trimmed end, so exact matching found it in 9 of 50 vectors and
approximate matching in all 50. A hit under 100% carries the identity on
the feature, since "AmpR" and "AmpR, 96% identical to the reference" are
different claims. Short motifs are still matched exactly, IUPAC codes
and all. Together: 10% to 69%, and the slowest molecule in the
collection takes 0.04 s.

The rest is a lab's own parts, which no shipped list can know.
**File → Reference vectors…** reads `.dna` or GenBank files
and learns every named feature in them; where files disagree about a
name the commonest sequence wins. Twenty reference vectors take the same
measurement from 69% to 82%. The files are read on the machine and only
the elements are kept, in the per-user data directory.

Primer design, mutagenesis, Gibson and Golden Gate assembly, sequence
editing and clone checking are in the engine but held back from the 1.0
interface, where they are marked "soon". `HELD_BACK` in
`app/static/app.js` is the list.

Licence: **GPLv3** for the program ([LICENSE](LICENSE)). The REBASE and
New England Biolabs data in it belong to their owners and are not covered
by that; see [NOTICE.txt](NOTICE.txt).

The enzyme table has been checked against REBASE: all 86 entries agree.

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

**Labels are laid out, not just placed.** Every outside label gets a row
of its own on the side of the map its anchor is on, in the order the
anchors come round the circle, moved off them by the least total amount.
The rows follow a convex outline with the leaders inside it and the names
outside, so no name touches another and no leader crosses a name or
another leader; a map crowded enough to need it grows the outline. Leaders
are drawn from the backbone itself, underneath the features. A feature
whose name is too long for its own arc is labelled outside instead of
having the name spill over its neighbours. The canvas is computed from the
finished text boxes, so nothing is ever clipped.

**The map knows what host methylation blocks.** Nearly every plasmid
prep comes out of a `dam+ dcm+` strain, and a methylated base inside a
recognition site stops the enzyme binding. So the map asks, for each
site, whether a methylated base actually falls inside it in *this*
sequence, rather than carrying a flag saying the enzyme is sensitive.
The difference matters in both directions. `GGATCC` always contains a
`GATC`, so overlap alone would put a warning on every BamHI site there
is; BamHI cuts methylated DNA and the table says so. `TCTAGA` only
overlaps a `GATC` when a `GA` runs into its front or a `TC` off its
back, so most XbaI sites are fine and some are dead. Blocked sites are
drawn struck through with a dashed leader rather than dropped — an
absence explains nothing to someone who can see the site in the
sequence — and they are excluded from the unique-cutter count, the
digest and the gel. That cuts both ways too: an enzyme whose second
site is methylated *is* a unique cutter here, and the map now says so.
Across the 93 circular vectors in `vectors/`, 15 of them had a
unique-cutter list that was wrong before this. DpnI is handled the
other way round, because it needs Dam methylation: on a PCR product
every one of its sites is dead, which is worth knowing before you rely
on it to destroy a template. Where the DNA came from is a property of
the tube and not of the sequence, so it is chosen in the left panel and
defaults to the standard strains.

**A feature's dialog edits the feature.** Name, type, orientation,
colour, span and note are changed there and applied to the map. It goes
through the same `/api/edit` path as a change to the bases, so it joins
the undo history and reports what it cost: retyping or moving a CDS
drops a stored `/translation`, because that protein no longer describes
the bases under it, and silently keeping it would be a wrong answer in
the one view people trust. The sequence itself is never touched.

**Closing offers save, discard or cancel.** A molecule counts as edited
until it is written to GenBank -- which is the only export that holds
the whole record; FASTA keeps the bases and drops every annotation, so
it does not count as saving. Three answers rather than two, because a
yes/no makes "I did not mean to click that" and "throw the work away"
the same button.

**One tab per molecule.** Each keeps its own undo history on the server
and its own view, angle and selection in the page; the ticked enzymes are
shared, so the same digest can be compared across plasmids. Every request
names the molecule it is about (`mol=<key>`) rather than relying on which
one is active, so an edit cannot land on another plasmid because a tab
changed, here or in a second browser window, while it was on its way.

**Reading frames are ranked by evidence, not by length.** Finding an
open reading frame is arithmetic: six frames, ATG to the first in-frame
stop, no internal stop, and on a plasmid the scan wraps the origin
because a gene does not stop at base 1. Deciding whether one is a gene
is not, and a flat "at least 50 aa" is deep inside the noise. How long
a stretch has to be before chance stops explaining it depends on the
base composition, because every stop codon is AT-rich: over 6 kb at 30%
GC the one-in-a-molecule length is about 100 residues, at 50% about
175, and at 70% over 450. So the threshold is read off the molecule,
and the panel says which number it used. Above that, each frame is
weighed against the signals a ribosome would actually need — a
Shine-Dalgarno motif in the 4-14 bp window upstream, a purine at -3 and
a G at +4 for Kozak, and whether the frame reads through something
already annotated with no stop on the way, which is the
in-frame-with-the-tag question asked directly instead of counted out by
hand. Ranking rather than filtering is the point: a 40-residue frame
with a real binding site is a better bet than a 300-residue one in the
middle of nowhere, and sorting by size puts them the wrong way round.
GTG and TTG starts are off by default and, when switched on, are kept
only where a binding site or an annotation vouches for them. Across the
93 circular vectors here this cuts the calls from 1869 to 1169 without
losing one real hit, and the top tier alone makes 460 calls for 330
annotated coding sequences — 1.4 calls per hit, where the flat rule
needs 5.6. **Show ORFs** on the map draws them in six lanes inside the
backbone, one per frame, shaded by how strong the case is; the picker
beside it chooses how much to show.

**The sequence view fills the window it is given.** How many bases go on
a line is measured from the panel rather than fixed at sixty, so a wide
window shows 110 and a maximised one with the side panels closed shows
180 — the same plasmid in half the scrolling. The count is measured from
the font actually in use, because the monospace stack resolves
differently on every platform and a guessed character width wraps the
line on whichever machine sets it widest. It stays a whole number of
groups of ten: the annotation rows are positioned in character columns
that assume a space after every tenth base, and a part-group at the end
of a line would put every flag after it over the wrong base. Changing the
window or closing a panel re-lays it out from the bases already fetched,
keeping the selection and the reader's place on the line they were
reading.

**The sequence view carries the annotation too.** Cut sites stand above
each line on the bond they cut, features run below it as arrows, and both
answer to the same clicks as on the map.

**Turning the map is a property of the view, not of the molecule.**
`CircularMap(record, rotation=degrees)` adds an offset inside `theta()`,
which every other piece of geometry is derived from, so the backbone, the
features, the ticks and the labels all turn together -- and the
labels are then laid out afresh for the new angles rather than spun with
the picture, so they stay horizontal and still clear each other. No
coordinate, origin or number changes, which is the point: bringing a
feature to the top to photograph it must not quietly renumber somebody's
plasmid. Renumbering is a different operation and is not what dragging
the map does. Drag the map or roll the
mouse wheel over it; the name in the middle stays upright.

Both maps zoom, from the buttons above them, with Ctrl + wheel, or with
`+`, `-` and `0`; dragging a zoomed map moves it. The circle is magnified.
The linear map is drawn again for a shorter stretch, so its names keep
their size, and close in it spells out both strands base by base. There,
pointing at a feature, primer, ORF or enzyme lights up the bases it covers,
and for an enzyme the line it cuts along.

**One key per thing on the map.** Pointing at anything names it in red: the
shape, its name, and the leader tying the two together, on either map and at
any zoom. The renderer gives a shape, its label, its leader and its band of
bases one key and the page lights them together, rather than working out in
the browser what covers what -- which is how a highlight comes to disagree
with the map under it. A shape keeps its own colour and gains a red
boundary; nothing changes a stroke the pointer has to hit, because a target
that shrinks when you reach it flickers between hovered and not. The reading
frames are left out of the red: they answer a hover with their card already.

Primers are straight blue arrows pointing 5' to 3'. Primer design can put
a pair on the map, where it becomes two `primer_bind` features. A primer too
short to see is drawn longer than it is, about its true middle.

**The unroll is a skeleton, not a second renderer.** Moving between the
circular and linear views draws, for about half a second in the browser,
a backbone and one coloured band per feature and nothing else -- no
labels, no cut sites, no numbers. It exists to show that the two views
are the same molecule; the authoritative picture at either end is still
the one Python rendered. It reads the radii, the band thickness and each
feature's track off the rendered SVG rather than recomputing them, so it
cannot disagree with the map it starts and ends on. The geometry keeps
arc length constant while the radius of curvature grows, which is what
unrolling means physically: writing `t` for the bend, `R = R0/t`, and a
point that sat at angle `theta` and radius `r = R0 + h` moves to

```
alpha = t * (pi - theta)
x     = (R + h) * sin(alpha)
y     = (R0 - R) + (R + h) * cos(alpha)
```

At `t = 1` that is exactly the circle the renderer drew; as `t` tends to
zero it tends to a straight line with every feature still the same
distance off the backbone. Decoration must never be able to strand the
reader, so the animation is wrapped in both a try and a deadline: if a
frame throws, or `requestAnimationFrame` stops because the tab went to
the background, the real map is drawn anyway.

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
  io_fasta.py   FASTA and multi-FASTA read/write; topology is never guessed
  io_dna.py     .dna import (read only, by design)
  io_ab1.py     Sanger .ab1 (ABIF) reader, writer and quality trimming
  render_trace.py  Sanger chromatogram -> SVG
  specificity.py  where else a primer binds, and what it makes there
  annotate.py   Auto-annotation: nucleotide and peptide-level matching
  orfs.py       Open reading frames, both strands, across the origin
  edit.py       Insert/delete/replace/renumber/flip, features kept honest
  cloning.py    Restriction/ligation, Golden Gate, Gibson
  primers.py    Nearest-neighbour Tm, primer design, in-silico PCR
  mutagenesis.py  Site-directed mutagenesis primers, with a product preview
  align.py      Seed-and-band alignment, clone validation
app/
  server.py     Local HTTP server, loopback only, stdlib only
  api.py        JSON views over the engine
  recents.py    The last ten constructs opened, in a small SQLite file
  static/       index.html, app.js, style.css
tools/
  validate_enzymes.py   Check the enzyme table against a REBASE download
  check_dna.py     Read a folder of real .dna files and cross-check them
demo/
  build_demo.py         Synthetic construct + rendered map
tests/
  test_engine.py        Sequence, digests, rendering, GenBank I/O, REBASE tool
  test_annotate.py      Auto-annotation
  test_cloning.py       Restriction/ligation, Golden Gate, Gibson
  test_fasta.py         FASTA import and export
  test_dna.py           .dna import
  test_chromatogram.py  Chromatogram drawing and its peak arithmetic
  test_specificity.py   Second binding sites and spurious products
  test_fast_paths.py    The optimised paths against the ones they replaced
  test_tuning.py        The small fixes, so they stay fixed
  test_enzyme_table.py  The generator, and loading an optional table
  test_paste.py         Reading pasted text, and the two-step open
  test_enzyme_detail.py One enzyme in full, and the map handles
  test_orfs.py          Open reading frames
  test_edit.py          Editing, and what it does to the annotations
  test_primers.py       Tm, primer design, in-silico PCR
  test_mutagenesis.py   Site-directed mutagenesis designs
  test_sanger.py        .ab1 parsing, alignment, clone validation
  test_app.py           API and server routes
```

## Try it

```bash
python3 plasmidstudio.py        # opens the viewer at http://127.0.0.1:8765
python3 demo/build_demo.py      # prints an analysis, writes demo/demo_map.svg
python3 -m unittest discover -s tests
```

A busy port is not an error: without `--port` the server takes the next
free one, so a second copy opens rather than refusing.  With `--port` it
uses that port or nothing, because something is pointed at it.

## Building something to download

```bash
pip install -r packaging/requirements.txt
python tools/build_release.py
```

On Windows this needs [Inno Setup 6](https://jrsoftware.org/isinfo.php)
(`winget install JRSoftware.InnoSetup`). It leaves in `release/` an
installer, the source as a zip and SHA-256 checksums; on macOS, a zipped
`.app` in place of the installer. There is no cross-building, so for both
at once:

```bash
git tag v1.0.0 && git push origin v1.0.0
```

has GitHub build each on its own platform and attach them to a *draft*
release. The tag has to agree with `plasmid/__version__`.

Write `packaging/release-notes.md` before tagging. It becomes the top of
the release body, and the program reads that body back off GitHub for
its **What's new** dialog, so it is copy people read rather than a
changelog kept for tidiness: headings and one-line bullets, nothing
else. The suite checks that what it will say fits in the dialog.

The script starts what it built and checks that it serves the page and
has the whole enzyme table before packaging it, because a build that
cannot find its own interface looks fine until someone opens it. The
macOS build has not been opened on a real Mac yet.

The builds are unsigned: Windows warns through SmartScreen, and macOS
refuses the first launch until it is allowed in System Settings.

`app/desktop.py` is the window: pywebview around the same page and
server. It is the only dependency, and only the packaged build needs it;
from a checkout without it, `python plasmidstudio.py` opens the browser
as it always has. In the window, a second launch or a double-clicked file
joins the copy already running, saving asks where, and closing with
unsaved edits asks first.

The server answers only its own page: requests that name another host or
come from another site are refused, and the window's session also carries
a token made fresh at each start.

Nothing is written beside the program. Recent constructs, view settings
and `desktop.log` go in the per-user data directory the platform provides
(`%APPDATA%\PlasmidStudio` on Windows) and stay there after an uninstall.

In the viewer: **File → Load demo plasmid** to see it working, or
**File → Open sequence file…** for a real file: GenBank, FASTA or a
a `.dna` file. The format is read from the content, not the extension. Tick enzymes on the left to
change the map and the digest; click a feature on the map or in the list
to select it, double-click it for its own sequence, and switch to the
sequence view to see the same span highlighted. **Drag the circular map
to turn it**, so the feature you care about sits where you want it for a
figure; **View → Upright again** puts it back. Switching between the
circular and linear views unrolls the molecule rather than cutting
between two pictures.

In the **Sequence** view, click to place a cursor, drag to select, and
type, paste or delete to edit. Selecting a feature on the map or in the
list selects its bases, and the edit and mutagenesis forms read that same
selection, so the four places that used to have their own idea of "what
is selected" now have one. Every edit goes through the same engine the
form does, so the feature warnings come either way.

The right-hand panel also holds **Edit sequence** (insert, delete or
replace bases, with every affected feature listed afterwards),
**Mutagenesis primers** (a change, the oligos to make it, and the plasmid
they will produce), **Clone check** (where every reported difference
opens the trace under that base, so a disputed call can be judged by eye
instead of by its Phred score) and **Open reading frames** (found on both strands and
across the origin; kept only when you ask, and marked as predictions).

| menu | holds |
|---|---|
| **File** | open, demo, export GenBank or FASTA, check clones, close |
| **Edit** | copy the sequence, its reverse complement, or the selected feature; auto-annotate; undo; renumber from a position; flip the molecule |
| **View** | circular / linear / sequence, zoom in and out, turn the map, and whether each side panel is shown |
| **Action** | everything that works on the molecule you have open: digests, cloning, primers, PCR, mutagenesis, ORFs, editing, clone check |
| **Tools** | empty, and kept for tools that work on sequence in general rather than on this molecule |
| **Help** | the built-in guide, the keyboard shortcuts, the version |
| **About** | version, provenance of the enzyme table, what is open |

The guide is markup in `index.html` rather than a page fetched from
anywhere: it has to match the version you are running, and a help page
that can fail to load is one you cannot trust. Its topic list follows your
reading. A test asserts that every keyboard shortcut it teaches is one the
program answers to, because a guide that is wrong about the keys is worse
than no guide.

`Ctrl O` open · `Ctrl S` export · `Ctrl Z` undo · `Ctrl 1/2/3` switch view · `Esc` close
a menu.

**A reload does not lose your work.** The open record lives in the
server's session, not in the page, so refreshing the browser — or closing
the tab and opening the URL again — puts the same plasmid back. The view
you were in, the enzymes you had ticked and the panels you had hidden are
restored from `localStorage`, along with however far you had turned the
map; the sequence itself is not written to browser storage. Stopping the server does clear it: **File → Close
sequence** is the deliberate way to let go of a record.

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

The table is a hand-curated working set of 86 enzymes, and every entry has
been checked against **REBASE 612** by `tools/validate_enzymes.py`:
86 agree, 0 disagree. `plasmid.enzymes.VALIDATED_AGAINST` records which
release, because a `verified` flag with no reference behind it says little.

### The enzyme table

71 is enough to demonstrate the engine and not enough for a bench. The
enzyme in your freezer is probably not on the list, and a map missing a
site is worse than no map at all.

Download a REBASE file yourself and generate the rest:

```bash
python3 tools/build_enzyme_table.py path/to/bionet.612
```

That writes `plasmid/enzymes_rebase.py`, which the engine picks up
automatically. Nothing else changes: the file is in `.gitignore`, the
import is conditional, and every test passes with or without it.

**Why a script and not a committed table.** REBASE is free for academic
use and generous about it, but shipping a table derived from it is
redistribution, and that is a decision for whoever publishes a repository
rather than for a build step. So the repository carries the code and your
machine carries the data.

**What it selects, and why not all 4,639.** REBASE 612 lists 4,639 names
for 887 distinct specificities. Most are isoschizomers — different
enzymes, often from different organisms, cutting the same sequence at the
same place. Listing all of them would show the same cut forty times under
forty names, which hides the choices that actually differ. So the
generator takes the ~636 prototypes, *plus every name already in the
built-in table*.

That second clause is the whole point. On a prototype-only table **BsaI,
BsmBI, BbsI, SbfI, XmaI, DraI, MspI and Sau3AI all vanish** — REBASE
calls them isoschizomers of Eco31I, Esp3I, BbvII, Sse8387I, SmaI, AhaIII,
HpaII and MboI. Nobody orders Eco31I. A Golden Gate protocol that says
BsaI and a menu that says Eco31I never meet. The curated 86 are the
record of which names a bench actually uses, so they survive whatever
REBASE calls their prototype. Add your own with `--keep`.

**The two claims are kept apart.** A curated entry was typed by a person
and then checked against REBASE; a generated one was read out of REBASE
by a parser. The second has no transcription step to get wrong, but also
no human review and no methylation data. The UI says which is which
rather than reporting "652 verified", and a curated entry always wins a
name collision — the generated one could only subtract.

The two agree: all 86 built-in entries match the generated table on site,
`cut_top` and `cut_bottom`, which is two independent paths to the same
numbers.

On the demo plasmid this takes the single cutters from **13 to 91** — the
difference between "nothing cuts once in my insert region" and a list of
options. The common set stays the default for map redraws, because
scanning all 652 costs 80 ms against 0.7 ms; **Unique in all** in the
enzyme panel runs the full scan when you want it.

### It re-checks itself on every start

Nobody remembers to run a validator, so the viewer runs it for you, in a
background thread, before you notice it has started. Two steps with very
different costs, kept separate on purpose:

**Validate** — always, offline, against the cached copy in `rebase_data/`.
It is local work over 4,639 reference entries and takes about 20 ms.

**Update** — over the network, and at most once a day. REBASE serves
`ETag` and `Last-Modified`, so the usual answer is `304 Not Modified`
with an empty body; a new release is downloaded, validated, and only then
allowed to replace the cached copy.

| flag | effect |
|---|---|
| *(default)* | validate every start, look for a new release once a day |
| `--rebase-interval DAYS` | how often to look (default 1) |
| `--rebase-check-now` | look now, ignoring the interval |
| `--rebase-offline` | validate against the cache, never go online |
| `--no-rebase-check` | neither |

Nothing is shown in the UI. The result goes to the console as one line,
to `rebase_data/validation.log`, and to `rebase_data/check_state.json`.
A disagreement goes to stderr and names the enzyme:

```
REBASE 613: 1 enzyme(s) DISAGREE with the table -- see rebase_data/validation.log
```

Three things it deliberately does **not** do. It does not edit
`plasmid/enzymes.py`: if a new release disagrees with the curated table,
that is a judgement for a person. It does not overwrite a good cached
file with a bad download — a new copy is parsed and validated *before* it
replaces the old one, so an outage that serves an HTML error page with
status 200 cannot destroy the reference. And it does not fail: being
offline is a normal condition for a tool whose premise is that it works
without a network.

**What this means for privacy.** One request leaves the machine, at most
once a day, to `rebase.neb.com`, for a file anyone can download. Nothing
about the sequence you have open is sent, and no identifying header is
added. If that trade is not one you want, `--rebase-offline` keeps the
validation and drops the network entirely.

To re-check by hand against a particular release:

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

## Getting a sequence in

Three ways, and the start screen offers the first two — with, underneath
them, the last ten constructs you opened:

**Open a file.** GenBank, FASTA, or `.dna`. The format is decided
by what the file holds, not by its extension.

**Paste.** A FASTA record, several of them, or just the bases — no `>`
header needed, which is what people paste most of the time. Line numbers
and whitespace are stripped, so a block copied straight out of a GenBank
`ORIGIN` section works. A stray character is named rather than removed:
silently dropping one base renumbers every base after it and nothing
downstream can tell.

A paste is read in two steps, because opening one answers three questions
and answering them silently is how the wrong sequence ends up on screen
under the right name:

1. **Which record** — a multi-FASTA offers the list instead of refusing.
2. **What is in it** — auto-annotation and the reading frames, largest
   first. A pasted FASTA carries no features, and the built-in library is
   short elements only, so without the frames the answer to "what is in
   this sequence" would be a handful of six-base motifs. A frame is
   labelled a reading frame, not a gene: the program found a run of
   codons, it did not identify a protein.
3. **Circular or linear** — pre-selected only if a FASTA header actually
   said `[topology=circular]`. Bare bases say nothing about topology, and
   guessing on their behalf is how a linear fragment gets drawn as a
   plasmid.

**Load the demo plasmid**, to see what the program does before giving it
anything of your own.

---

### Recent constructs

The start screen used to offer two things to do and no memory of having
been used before, which asks you to go and find, in a folder, the thing
you had open an hour ago. It now lists the last ten constructs opened,
newest first, with size, topology, feature count and when you had it
open. Clicking one opens it. The `×` on a row forgets that one;
**Clear** forgets the lot.

**It stores a copy, not a path.** This is the part worth explaining,
because "store the path" is the obvious design and it does not work. A
browser hands a page the bytes of a file and its name, and withholds the
path on purpose — no amount of asking the page changes that, so for a
file picked or dragged in there is no path to keep. A list of names that
cannot reopen anything is a list you read once and never click again.
What is kept is the record itself, written back out as GenBank, which
also means a pasted sequence — which never had a file at all — sits in
the list beside the ones that did. A `path` is stored when the opening
knew one, which today means a caller that sent one, and it is shown as
the row's tooltip when it is there.

Reopening reads the copy rather than the file, so tidying a folder does
not break the list. The trade is that an entry is the construct as it
was when you opened it; edit the file elsewhere and the entry is the old
one until you open the file again, at which point it replaces it.

**SQLite, from the standard library**, so this still installs nothing.
The alternative — a JSON file rewritten on every open — is how a list
loses all ten entries to one interrupted write. It is one file,
`user_data/recents.sqlite3`, it is in `.gitignore`, thirty entries are
kept so that clearing one reveals the one behind it, and ten are shown.
Set `PLASMIDSTUDIO_DATA_DIR` to put it elsewhere; the test suite sets it
to a temporary folder, because a test run must not write its fixtures
into the list of what this machine's owner has opened.

**It never gets to break opening a plasmid.** `remember` catches
everything — a broken database, a read-only disk, a record that will not
serialise — and returns. It is the one place in this program where a
bare `except` is the right answer: the caller has a plasmid open and on
screen, and no failure to write a convenience list is worth taking that
away.

**Nothing leaves the machine.** That was true before this file existed,
and copies on your own disk, in a folder you can clear from the screen
that shows them, do not change it.

## Measuring

A map answers *where* by drawing. It cannot answer *how many bases* by
drawing, and counting them off the ruler by eye is how people arrive at
a primer in the wrong place. So whatever is selected, a bar along the
foot of the canvas says how big it is — under the circular map, the
linear map and the sequence alike, because the question is the same in
all three and an answer that moves between views is one you hunt for.

Click a feature for its length. Click an enzyme's name on the map for
the base it cuts at. Shift-click a second one and the bar measures
between them:

```
EcoRI (2,247) → BamHI (2,016)   5,269 bp   · 231 bp the other way round
```

That is the fragment you would get between those two cuts. With two
features it is the stretch the pair brackets; with a feature and a site,
likewise.

Three things the bar is careful about.

**It names both ends.** Two numbers cannot say "EcoRI to BamHI", and
that, not a pair of numbers, was the question. The names are kept with
the span rather than guessed back out of it afterwards.

**Forward means forward.** Measuring runs in the direction the numbering
goes, so EcoRI at 2,247 to BamHI at 2,016 is 5,269 bases, not 231. On a
circle there are two answers and only one of them is on screen, so the
bar states the other too. A clause costs nothing; a cloning designed
around the wrong one costs a week.

**A cut site is a bond, not a base.** It sits *between* base 2,246 and
base 2,247, which is why the map draws 2,247 beside the tick. Read as a
base number it would put every measurement one base short — and the bar
would disagree with the label the reader had just clicked.

A span that crosses the origin is drawn crossing it: as an arc on the
circle, and on the linear map as the two pieces the origin cuts it into.
The linear view used to draw nothing there, which left the map saying
"nothing selected" about a span the bar was reporting the length of —
exactly what you get measuring between two cut sites the short way
round. `Escape`, or **Clear**, lets go.

## Looking an enzyme up

Double-click a cut site on either map, or an enzyme in the list on the
left. The dialog answers the four questions that come with "what is
this and what will it do to my DNA":

**How it cuts** — the recognition site drawn on both strands with the
cut marked, `G^AATTC` over `CTTAA^G`. The picture is there because
`cut_top=1, cut_bottom=5` is a fact about a data structure and
`G^AATTC / CTTAA^G` is a fact about the molecule; only one of them tells
you what the ends will look like. A Type IIS enzyme is drawn as
`GGTCTC(N)1` with a note saying how far past the site it cuts.

**What ends it leaves** — blunt, 5' or 3', and the overhang bases
themselves. A test checks the drawn stagger against what `digest()`
actually does for every enzyme in the curated table, so the picture and
the engine cannot drift apart.

**Where it cuts here** — every site in the open sequence, each with
twelve bases either side and the recognition site picked out, copyable
one at a time or all at once. The context wraps the origin on a circular
molecule.

**Whether you can buy it** — which suppliers sell it, and the organism
it came from. Of the 6,113 enzymes REBASE lists, 590 are sold by anyone
at all; of the 652 in this table, 208. A list that does not say which is
which sends people hunting for a catalogue number that was never
issued, so the ones nobody sells are dimmed, and the **Show** dropdown
above the list can hide them.

### Which enzymes the list offers

The filter box narrows by name and the chips tick enzymes. **Show** does
neither: it decides what there is to tick, and its sets are the ones a
bench scientist actually asks for.

| Set | What it holds |
| --- | --- |
| All enzymes | the whole table |
| All Commercial | every enzyme some supplier sells |
| Nonredundant Commercial | one commercial enzyme per cut — isoschizomers collapsed |
| New England Biolabs · Thermo Fisher (Fermentas) | one supplier's catalogue |
| Unique Cutters | cuts this molecule exactly once |
| Unique & Dual Cutters | once or twice |
| 6+ Cutters | a recognition site of six bases or more |
| Unique 6+ Cutters | both of the two above |
| Type IIS Enzymes | cut outside the site they recognise |
| Golden Gate Enzymes | the Type IIS enzymes Golden Gate assembly uses |
| Nicking Endonucleases | cut one strand only |

*Nonredundant* is the one worth explaining. BsmBI and Esp3I recognise
the same site and cut it in the same place; a list showing both makes
you compare two rows to learn nothing. The set keeps one per
`(site, top cut, bottom cut)`, preferring the enzyme the most suppliers
sell, and ties go alphabetically — so the choice does not move about
between runs. 208 commercial enzymes become 201.

Four of the sets are about the molecule rather than the enzyme, so they
cannot be counted until every enzyme in the table has been run against
the open sequence. That happens once, the moment the list is opened,
and is cached until the molecule or the host strain changes — the host
matters, because a methylation-blocked site is not a cut and an enzyme
with one blocked site is not a unique cutter.

Whatever set is showing, an enzyme you have ticked stays on the list.
Hiding a ticked enzyme would leave sites on the map with no row to
untick, which is a worse failure than a slightly longer list.

**What to set the reaction up with** — the buffer each supplier
recommends, for the 174 enzymes that have one on record, and what is
still missing: incubation temperature, heat inactivation, and activity
in the *other* buffers, which is the number a double digest turns on.
Showing one buffer and saying nothing else would read as though the
question were settled.

**Whether methylation will stop it** — tested, per enzyme, for 186 of
them. This is the part that cannot be worked out from the sequence.
GGATCC always contains GATC, so overlap alone marks BamHI as
Dam-sensitive; it is not, and the table says `Dam: cut`. MboI and
Sau3AI recognise the very same GATC and differ, blocked against cut.
**A restriction cloning workspace** — Tools, Restriction cloning.
Pick a vector and an insert from the molecules you have open, pick the
enzymes for each, and choose which piece of each digest you mean. It
answers the three questions that decide whether a cloning works, two
of which are about what the reaction does *besides* the thing you
wanted:

*Will the vector close on its own?* If the backbone's two ends are
compatible with each other it re-circularises without the insert, and
those are the colonies you would pick. The product list cannot show
this — empty vector is not a product of vector-plus-insert.

*Will the insert go in both ways round?* Two matching ends accept it
in either orientation, so about half the clones carry it backwards.
Both products are real, so neither is an error; it is worth knowing
before the ligation rather than after the sequencing.

*Do the ends match at all?* If not, it says which ends each side
offers instead of showing an empty list.

When you choose the insert you say what it is — CDS, promoter,
terminator, origin and the rest, as GenBank feature keys — and the
product is built as a real annotated plasmid: the vector's own
features carried across and shifted, the insert labelled as what you
said it is, its own map beside the vector's, and the size change
spelled out rather than left to be worked out from two numbers.

**Orientation is answered, not just warned about.** An insert the
wrong way round ligates perfectly, gives the right product length and
draws the right map. Nothing about the sequence looks wrong; it is
simply not transcribed. Where both orientations ligate you pick which
one to build, and either way the view says whether anything on the
product would read the insert: the nearest promoter upstream on its
own strand, how far away, and why not when the answer is no — a
terminator in between, or a gene in between, because a promoter reads
the first thing after it and an insert behind another gene is not
expressed from it. Past a certain distance it names nothing rather
than guess.

Cutting the vector can also throw a piece of it away. A poly(A)
signal that left with the discarded fragment changes what the plasmid
does, so the view says what the vector lost. Only the vector's — the
insert molecule's other fragments were never wanted, and listing them
would be noise on every cloning.

A feature the enzyme cut through does not survive, and the view says
which ones. The user put those annotations there; dropping one
silently would make the product map quietly wrong. A feature sitting
on a fragment that was not taken is a different thing and is not
reported — that would be a warning on every digest.

**Every tool opens in its own full-screen window.** Double
digestion had one and the rest were squeezed into a 300px column
beside a map and a sequence, which is a tool you squint at. Picking
any of them from the Tools menu now opens the same shell, and Back
returns you to the molecule.

The panes are moved into the window rather than rebuilt inside it:
one copy of the markup, one set of wiring, and no chance of the two
drifting apart. The enzyme list travels with the two tools that read
it, the digest and the gel — the same list, not a second one, because
two pickers over one selection is how they end up disagreeing.

**A digest is drawn as the pieces it makes, pulled apart.** Each
piece moves a few pixels out along its own middle, so the pieces
separate at the cuts they share rather than sliding along each other,
and a cut molecule looks cut rather than nicked. A feature the enzyme
ran through is torn along the cut line and drawn in both halves, each
travelling with its own piece — it is what the enzyme did. Past a
dozen pieces the offset buys nothing, because twenty pieces each move
a fraction of a degree apart, so it stops and the gaps at the cuts
carry it. A highlighted fragment travels with its piece: a highlight
drawn beside the piece it names is the one thing a highlight must not
do.

The map of a cut molecule is a broken ring, not an intact one with
markers on it:
where an enzyme binds and what fragments you get are different
questions, and the gel beside it answers the second. The gap at each
cut is sized from the two arcs it separates, so a short fragment
between two close sites is still visible rather than swallowed. The
product of a ligation is drawn whole — those joints are the ones that
were just sealed.

**One place to digest a plasmid** — Action, Restriction digest. A
full-screen view with its own plasmid: pick one of the molecules you
have open, pick an enzyme in each of two dropdowns, and the map, the
fragment table, the gel and the buffer advice all follow.

It used to be three things. A digest table and a virtual gel sat in a
side column reading the enzyme ticks, and a separate window did
exactly two enzymes properly — cut map, ladder, buffer. The engine
never cared how many enzymes there were; it was the view in front of
it that made one of them a *double* digest and left the other two to
cover everything else, worse. One window replaced all three.

**Two dropdowns and a switch, not a list you can tick.** A digest is
one enzyme or two: that is the question this window answers, and a
multi-select answers a different one while hiding this one. The
**Double digest** switch sits between the two pickers, which is where
that question is — whether there is a second enzyme at all. Off is a
single digest and off is where it starts; switched off again, the
second enzyme is let go rather than remembered, because a digest
quietly holding an enzyme it is not showing is a gel you cannot
account for.

Whichever enzyme is chosen in one picker the other greys out, both
ways — otherwise the same enzyme can be picked twice and read as a
double digest when it is a single one.

**Each picker is a dropdown you can type into.** It began as a search
box above a `<select>`, and that is a search that does nothing: the
matches land inside a dropdown that is shut, so every keystroke
changes a list nobody can see. The matches now drop down under what
you type. The `<select>` is still there, hidden, because it is what
the digest and the tests read — the combobox only drives it — but
the control in front of it is one thing rather than two. Exact match
first, then names that start with what you typed, shortest first, so
"eco" finds EcoRI rather than Eco1836I. Arrow keys move, Enter
picks, Escape closes, and 652 names are capped at 80 with a count of
the rest, because a popup you scroll for a minute is the problem the
search was for.

**It starts with nothing chosen.** It used to open on EcoRI and
BamHI, which is a digest nobody asked for: a result you have to check
before you can trust it teaches you to ignore it. The molecule is
still drawn, because that is the thing you are about to cut, and the
panels say what to pick rather than showing a fragment table, a gel
and a buffer verdict for no enzymes.

Methylation is applied, so the bands match the gel rather than the
sequence. The strain is the one picked in the main window, not a
second picker here. MboI in a standard dam+ strain does not say "does
not cut": it says the twenty sites are there and Dam blocks every
one, which is a different fact and an actionable one.

One enzyme is a digest too. A single cut in a circle opens it
rather than dividing it, which is usually the point — checking a
plasmid's size, or opening it at one site — and "1 fragment" does not
say that, so the view says "linearised" and gives the length.

A single enzyme that cuts more than once needs saying as plainly. On a
circle the number of cuts and the number of pieces are the same, so
"17 fragments" never says that one enzyme cut seventeen times, which
is what was asked. The verdict counts the cuts, counts the pieces and
lists the sizes; the gel lane is labelled with the enzyme rather than
"digest", so a printed gel says which experiment it is a picture of.
Cuts are counted, not sites: two enzymes sharing a bond make one cut,
and a site the host has methylated is not a cut at all.

Fragments within 2% of each other are drawn as one heavier band with
the count beside it — `294 bp ×2`. Two bands drawn on top of each
other would promise a resolution no agarose gel has. And where a
crowded digest puts several bands within a few pixels, the bands stay
where they belong and their sizes are nudged apart with a hairline
back to the band each one names: the picture is the bands, the labels
only have to be readable.

**The buffer advice follows the count.** One enzyme and two ask
different questions and get different answers. One gets the buffer it
is supplied with — which is not always the best of the four on the
chart, and that is the point: EcoRI ships with NEBuffer EcoRI/SspI and
manages 50% in the best of the standard four, so reading the chart
alone gives the wrong answer. It also gets the incubation temperature
and whether it can be heat killed, because both are part of setting
the reaction up and "cannot be heat inactivated" is otherwise found
out after the gel. Two get the harder answer: whether one buffer runs
both. Three or more get none — there is no such recommendation, and
inventing one would be worse than silence. Clicking a
fragment shows that piece apart on the map and lights its band on the
gel, because a size on its own does not tell you which part of the
plasmid you are holding.

The gel runs a marker lane beside the sample, with the ladder chosen
for these fragments — a 1 kb ladder beside a 180 and a 240 bp fragment
puts both below its lowest useful rung, which is no help at all. You
can override the choice; what a gel actually resolves depends on the
gel.

**Several molecules open at once** — the app held one. A double digest
asks which plasmid before it asks which enzymes, so now it holds as
many as you open, each with its own undo history. The tools are
unchanged: they still act on whichever is active.

**Which buffer to use for two enzymes at once** — the Double digest
buffer tool, for the 266 enzymes New England Biolabs charts. This is
the question the earlier sources could not answer, because none of
them said how well an enzyme works in a buffer that is *not* its
recommended one.

It is not solved by picking the highest pair of numbers. EcoRI and
BamHI both read 100% in NEBuffer r2.1, and both may show star activity
there; the answer is r3.1, where EcoRI manages only 50% but neither
misbehaves. Incubation temperature is checked separately, because two
enzymes can agree on buffer and still not share a tube.

These numbers are NEB's, measured on NEB's enzymes in NEB's four
buffers, and they are labelled that way everywhere they appear. 208 of
the enzymes here are sold by fourteen companies, each with their own
buffers; "r3.1" is not something the other thirteen sell.

**Whether it cuts where it should not** — star activity, for the 64
enzymes where it has actually been observed. This one is reported in
one direction only. REBASE's own note is that most enzymes have never
been tested for it and that most, given extreme enough conditions, can
be persuaded to cut non-canonical sites, so the absence of a warning
here is not a clean bill of health and does not pretend to be.

A system that was never tested is left out rather than shown as safe:
REBASE writes `-` for not tested, and silence and safety are different
claims that lead to opposite decisions at the bench.

---

## Where the tools are

All of them are in the **Tools** menu, and the right-hand panel shows one
at a time:

| | |
|---|---|
| Restriction digest, Virtual gel | cut sites, fragments, bands |
| Primer design | with the whole-molecule specificity screen |
| Mutagenesis primers | back-to-back or overlapping |
| Golden Gate & Gibson | one-pot and overlap assembly |
| Open reading frames, Edit sequence, Clone check | |

Eight panels open at once was a column you scrolled past rather than a
panel you read.

**Action → PCR** is a window rather than a pane, because three
answers have to be read together. The amplicon bar draws the product
with its 5' tails apart from its body -- a tail is in the product and
not on the plasmid -- and names the features that came along, plus any
the primers cut through. The band list is every product the pair can
make, not only the one you meant. And the annealing diagram lays each
oligo against the template, base over base.

That last one is the part no number replaces. A mismatch four bases
from the 3' end kills a PCR; the same mismatch four bases from the 5'
end does nothing at all, and "2 mismatches" cannot tell you which you
have. Both rows read 5'->3' along the oligo, so the 3' end is on the
right for the reverse primer too, and it is boxed. The melting
temperature quoted is of the annealed stretch only: a tail does not
pair in the first cycles, and including it is the usual reason a
cloning PCR designed on paper fails on the block.

The pair is drawn on the molecule too, in both shapes, as the same
blue arrows a saved primer gets -- each under whatever name you give
it -- with the amplicon as a bar outside the features rather than as a
selection band on the backbone, where a gene would cover all but a few
pixels of it. Zoom the linear map to one primer and its bases are
spelt out beside the strand it binds, a forward primer above the top
strand and a reverse one below the bottom, with anything that does not
pair in red. The 5' tail is not drawn there: it pairs with nothing, so
there is no base on the molecule for it to stand over.

Beside the product list is the gel, drawn by the same code as the
digest window's so the two cannot come to disagree about what an
agarose gel looks like. The marker is chosen to suit the sizes and can
be swapped. Products within 2% of each other are one band, which is
about what agarose resolves -- and is exactly the case where the gel
will not tell you there are two, so the list says it instead. Clicking
a band shows that product everywhere else in the window.

The **Action** menu also names the methods that are not built yet --
Overlap Extension PCR, Gateway, In-Fusion, NEBuilder HiFi, TA/GC and
TOPO -- greyed out and marked `soon`. They are listed rather than left
off because the menu is the plan, and a reader who cannot see what is
coming assumes it is not coming; they are disabled rather than silently
inert because an entry that looks live and does nothing teaches people
to distrust the rest of the menu.

---

## Speed

Measured on this machine with `python3 -m unittest discover -s tests`
passing, for a synthetic circular molecule with 40 features:

| | 5.5 kb | 50 kb | 250 kb |
|---|---|---|---|
| Digest, common set | 0.5 ms | 4 ms | 21 ms |
| Digest, all 86 enzymes | 2.5 ms | 24 ms | 126 ms |
| Auto-annotation | 5 ms | 39 ms | 165 ms |
| ORF finding (>=50 aa) | 1.5 ms | 15 ms | 79 ms |
| Circular map render | 2 ms | 14 ms | — |
| Primer design, screened | 11 ms | 27 ms | — |
| One specificity scan | 0.1 ms | 0.3 ms | 1.1 ms |

Everything is linear in molecule length. Three things made the difference
and each is commented where it lives, because each is a place where a
later reader would otherwise be tempted to write the obvious thing again:

- auto-annotation translated the molecule six times *per library entry*;
  it now translates once for the whole library, padded for the longest
  element (8× on a 250 kb record);
- unambiguous search patterns go through `str.find` rather than a
  lookahead regex, which is most of the cost of a digest (2.4–4×);
- primer design scored every reverse candidate once per forward
  candidate; it scores each once (4×).

All three are covered by tests that compare them against the
implementations they replaced, in `tests/test_fast_paths.py`. Speed is
not asserted there — a timing assertion fails on a loaded machine and
says nothing when it passes — but equivalence is.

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

**Specificity is checked against one molecule, not a genome.** The screen
reports where else a primer binds on the sequence in front of it. A primer
unique on your plasmid is not unique in the organism you are putting it
into, and nothing here can tell you otherwise. It is also a screen rather
than a prediction: it does not model annealing temperature or what else is
in the tube, and the Tm it reports for a site is that of the annealed
stretch as if perfectly matched — an upper bound, chosen deliberately,
because the useful error for a screen is to flag something harmless rather
than stay quiet about something real.

**A repetitive primer gets no product list.** Above a few hundred binding
sites the enumeration is quadratic and meaningless, so `pcr` raises
`TooRepetitive` instead. The screen reports that the products are unknown,
which is not the same as reporting none.

---

## Roadmap

Done:
- Sequence model with circular topology and IUPAC ambiguity
- Feature/Record model on GenBank feature keys
- Restriction site finding, including origin-spanning and Type IIS
- Digests, fragment lists, gel band prediction, unique and non-cutters
- Enzyme table validated against REBASE 612 (71/71), re-validated on
  every start and refreshed from REBASE at most once a day
- Circular and linear map rendering: concentric tracks, non-crossing
  leaders, overlap-free labels, feature names set along their own arcs
- The map can be turned to any angle, by dragging it or from the View
  menu, and re-lays its labels for the new angle; coordinates do not move
- GenBank import/export, including `join(...)` features over the origin
- Auto-annotation, at nucleotide *and* peptide level, so a His6 tag is found
  whichever of its many codon spellings was used
- Cloning simulation: restriction/ligation, Golden Gate, Gibson
- Nearest-neighbour Tm with Mg2+, primer design, in-silico PCR with 5' tails
- Sanger `.ab1` reading, quality trimming, alignment, clone validation
- Local viewer: menu bar (File/Edit/View/About), interactive map, enzyme
  picker, digest table, virtual gel, feature list, sequence view,
  auto-annotate, primer design, clone check
- Open record survives a browser reload; view, enzyme selection, panel
  layout and map angle are remembered
- Switching between the circular and linear views unrolls the molecule
- Double-click any feature -- on either map or in the list -- for its own
  sequence, reverse-complemented and joined across the origin as needed,
  with its translation, and copy buttons for both

Done since that list was written: the sequence editor (with an undo
stack), FASTA I/O, ORF finding and mutagenesis primers.

What happens next, in order and with its exit criteria, is in
[ROADMAP.md](ROADMAP.md). The short version: not feature parity, but the
two things a hosted, closed tool structurally cannot offer -- local and
open, and scriptable -- plus the few items a lab needs before it can try
the program at all.

The remaining items from the original list, roughly in order of value:
1. **Chromatogram display** — the .ab1 channel traces are already parsed;
   drawing them lets a user eyeball a disputed base instead of trusting Q.
2. **Primer specificity across the whole plasmid** — report where else a
   primer binds, not just the intended site. The mutagenesis designer
   needs this most: a back-to-back pair that also primes elsewhere makes
   a deletion nobody asked for.
3. **Feature library distribution** — a curated, citable set of the long
   elements, assembled from public vectors rather than written by hand.
4. **Desktop packaging** — wrap the existing server in PyWebView, package
   with PyInstaller, sign, and add an update channel. No UI rewrite: the
   shell is already the app.

Packaging is the real tax, not the science. Budget weeks for the Windows
installer, code signing and update channel.
