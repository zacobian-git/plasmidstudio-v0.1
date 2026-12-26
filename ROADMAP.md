# Phase 1 — "a lab can do a week's work in it"

Written after engine v0.3 (FASTA I/O, ORF finding, sequence editing,
mutagenesis primers; 359 tests). Items 1, 3 and 4 are done, and item 2
is blocked; see their entries.

---

## The goal, stated so it can fail

One wet lab, not our own, uses PlasmidStudio for one week of ordinary
cloning work — opening their existing files, designing a construct,
ordering primers, checking colonies — and does not go back to SnapGene
during that week for anything except a feature we decided to leave out.

That is the exit criterion. It is deliberately one lab and one week,
because the question phase 1 answers is "is this usable at all by
someone who did not write it", not "is this as big as SnapGene".

Target: **three months**, of which the code is not the long pole.

## What phase 1 is not

Not feature parity. SnapGene is about fifteen years of a team's work,
and chasing its checklist means being permanently a year behind a
better-resourced product. Two things it structurally cannot offer are
worth more than ten features it already has:

1. **Local and open.** Unpublished sequence never leaves the machine,
   and the file is the user's in a format anyone can read. This is
   already true of the engine and is the main objection labs raise to
   browser tools.
2. **Scriptable.** `import plasmid` and validate 96 colonies in a loop.
   A GUI-only tool cannot do this, and it is the thing a postdoc with a
   plate of transformants actually wants at 7pm.

Everything below is either required to clear the bar above, or it serves
one of those two bets.

---

## Work items, in order

Ordered by what unblocks a real lab week, not by what is interesting.
Sizes are rough and the error bars are wide; the three marked **(not
code-bound)** will not go faster by writing code faster.

### 1. Read `.dna` files — SnapGene's own format — **done**

*Why first:* a lab has thousands of them. Until we can open them, nothing
else matters, because the evaluation ends at the file dialog.

*What shipped:* `plasmid/io_snapgene.py`. Packets, sequence and topology,
features with their segments, colours and HTML-wrapped qualifiers,
primers as `primer_bind` features, and the notes. The open route sniffs
the bytes, so a `.dna` is recognised by content like every other format.

*Not writing it,* as planned. Round-tripping a reverse-engineered format
is where we would corrupt somebody's construct, and GenBank and FASTA
export are enough to leave.

*How it was checked:* the unit tests build their fixtures in Python, so
they test the reader against our own understanding of the format, which
is not the same as being right. The real check is
`tools/check_snapgene.py`, pointed at a folder of files SnapGene itself
wrote: for every CDS carrying a `/translation` it translates the DNA the
imported coordinates select and compares. An off-by-one, a dropped
reverse strand or a mishandled split feature each change the protein, and
none of them is visible by eye in a feature table. Against the eight real
files used in development — including a 3,941 bp plasmid with an
origin-spanning promoter and a reverse-strand CDS written as two
segments — every translation agrees.

*Still open:* run it against a working lab's own folder. That is the
exit criterion in the goal above and it needs somebody else's files.

*Found on the way:* a feature annotating **every base** of a circular
molecule has no representation in the engine, because the span would have
`start == end`, which means empty. It affects the GenBank reader equally;
it is not new. The importers now name such a feature instead of storing
one that silently measures zero, and `Span`'s docstring — which claimed
the opposite of what the code does — says so. Giving the engine a whole
molecule span costs a flag on `Span` and a pass over every consumer of
`wraps`, and it is a phase-2 decision, not a patch to slip into an
importer.

### 2. Enzyme table: 71 → ~600 — **blocked**

*Why:* 71 is a demo. The enzyme a lab has in its freezer is not on our
list, and a map missing a site is worse than no map.

*What:* generate from the REBASE download `tools/validate_enzymes.py`
already parses, keeping the curated fields (end type, verified flag) and
the startup check that reports disagreements.

*Blocked on two things, neither of them code:*

- The data. `ftp.neb.com` is reachable from the build environment now,
  but NEB's server resets the TLS handshake from a datacenter address, so
  the download has to be fetched by hand and dropped in.
- The licence. REBASE is free for academic use; redistributing the table
  inside this repository is a separate question with a separate answer,
  and it needs settling before the generated table is committed, not
  after.

*Done when:* every enzyme in the NEB and Thermo catalogues with an
unambiguous recognition site is present, and the startup check reports
zero disagreements against the current release.

### 3. Click-and-type editing in the sequence view — **done**

*Why:* `plasmid/edit.py` did the hard part correctly — feature
bookkeeping, frameshift and stale-translation warnings — but the only way
to reach it was a form with numeric positions. Nobody edits DNA by typing
coordinates.

*What shipped:* one selection, shared. Click places a cursor, drag
selects, shift-click extends, and the arrow keys move. Selecting a
feature on the map or in the list selects its bases, and the edit and
mutagenesis forms read the same selection rather than keeping their own.
Typing, pasting, Backspace and Delete all go through `/api/edit`, so the
warnings arrive whichever way the edit was made.

Two things worth knowing about how it is built:

- Keystrokes run through a single chain. Without it two quick Backspaces
  both read the caret before either reply lands, and the second deletes a
  base from a record the first already changed — a base the user never
  pointed at. Each step reads the selection when it runs, not when the
  key was pressed.
- Bases are drawn in groups of ten, so a molecule costs a few hundred
  nodes rather than one per base. Only the groups a selection edge falls
  inside are split base by base. Highlighting whole groups instead would
  be wrong by up to nine bases, which on a screen full of ACGT nobody
  would catch.

*Not covered:* the selection arithmetic has no automated test. It was
checked by driving a real browser — click, drag, type, paste, delete,
feature-to-selection — and the project has no JavaScript test runner, nor
a reason to take on a dependency for one yet. A `/api/edit` regression
would be caught by the Python suite; a wrong base index would not.

### 4. Chromatogram display — **done**

*Why:* clone checking is the feature most likely to make a lab switch,
and it asked the operator to trust a Phred score. A score is a summary;
the trace is the evidence. One clean peak and a double peak under the
same call mean completely different things — a real variant versus a
mixed colony — and no number tells them apart.

*What shipped:* `plasmid/render_trace.py`, drawn on the server for the
same reason the map is. The output is text, so it diffs and it can be
tested, and peak-to-base arithmetic is exactly the sort of off-by-one
that looks plausible on screen: the wrong peak under the right letter.
Every reported difference in the clone check is now a button; clicking
it opens the four channels around that base, with the base boxed, a line
through its peak, the quality bars below, and the view scrolled to it —
landing on the left edge of a forty-base window shows forty bases, none
of them the one that was clicked.

Channel colours are ABI's: A green, C blue, G black, T red. A biologist
reads those without being told, and a nicer palette would make this the
one viewer whose traces have to be thought about. The trimmed ends are
drawn greyed rather than hidden, because the low-quality head and tail
are where a doubtful call most often sits.

*The arithmetic is the point.* A reverse-strand read is reverse
complemented before alignment, so the position a difference reports
counts from the other end of the read and starts after the trimmed head.
That conversion now lives in one function, `align.read_index_of`, used
both for the quality lookup it already fed and for the peak; each
difference carries the result. The tests go end to end — build a read,
plant a mutation, run `validate_clone`, and check that the base at the
reported index in the *file* is the one the read called, which on a
reverse read is its complement. Verified in a browser too: a reverse
read of a C→A mutant marks a T.

*Found on the way:* `io_ab1.write_ab1_bytes` did not write the PLOC tag,
so a trace round-tripped through this project's own writer came back
with channels and no peak positions — traces that cannot be drawn under
their own base calls. Fixed, which is also what makes the route testable.

### 5. Primer specificity across the whole molecule

*Why:* every primer we design is currently reported as if its intended
site were its only site. For the mutagenesis designer this is not a
missing nicety: a back-to-back pair that also primes elsewhere makes a
deletion nobody asked for.

*What:* scan each designed primer against both strands, 3'-anchored as
`primers.find_binding_sites` already does, and report second sites with
their mismatch count and the product they would give. Fold the result
into the design ranking.

*Done when:* a primer with a plausible second site cannot be presented
without that site being shown.

*Size:* ~1 session.

### 6. Feature library: the pipeline, not the hand-curation **(not code-bound)**

*Why:* 31 built-in features against SnapGene's ~2,500. This is their
real moat, and auto-annotation is how a user judges a tool in the first
minute: a plasmid that comes up blank looks broken.

*What for phase 1:* not two and a half thousand hand-curated elements —
that is a scientist's months, not a programmer's. Instead:

- a build pipeline from public vector collections (Addgene and
  equivalents) into the existing `load_library_from_genbank` format;
- provenance on every entry: which record it came from, which version,
  who curated it — so a wrong annotation can be traced and fixed rather
  than argued about;
- a first tranche of the few hundred elements that cover ordinary
  cloning (common promoters, tags, markers, origins);
- the licence position of each source written down before shipping.

*Done when:* a handful of real plasmids from the lab in the goal above
annotate to something their owner recognises.

*Risk:* this is the item most likely to slip, and the one where my time
helps least. It needs a biologist's judgement on what is correct.

### 7. Ship the engine as a library **(bet 2)**

*Why:* this is the differentiator that costs the least, because the
engine is already dependency-free and already has the API.

*What:* publish to PyPI, a documented public surface (what is stable and
what is not), and a cookbook of the five scripts a lab actually wants —
batch clone validation across a plate, a digest table for a set of
constructs, primer design for a list of regions, bulk annotation, bulk
export.

*Done when:* someone can `pip install plasmidstudio` and validate a
96-well plate in ten lines, from the cookbook, without reading the
source.

*Size:* ~1 session plus documentation.

### 8. A signed desktop build **(not code-bound)**

*Why:* "run this Python script" is not a distribution channel for a lab
PC that has not been updated in two years.

*What:* wrap the existing loopback server in PyWebView, package with
PyInstaller, sign on Windows, notarise on macOS. No UI rewrite — the
shell is already the app.

*Deferred within this item:* auto-update and crash reporting. A manual
download is acceptable for one lab and one week.

*Risk:* certificates, notarisation and the first antivirus false
positive are calendar time, not work time. Start the certificate
paperwork in week one, not week ten.

---

## Carried-over nits

Small, known, and worth clearing while passing through the files they
live in rather than as a project of their own:

- `/favicon.ico` returns 404.
- The right-hand panel now holds six sections; they need collapsing.
- The edit panel shows only the last edit's notes; a short history would
  be better.
- The selection is not drawn on the circular or linear map, only in the
  sequence view and the feature list.
- The chromatogram is drawn inside the right-hand panel, which is narrow
  enough that it always scrolls. It wants a wider home.
- The overlapping mutagenesis strategy quotes an uncorrected Tm and warns
  about it; a mismatch-corrected Tm would be better than a warning.
- ORFs are kept one at a time; "keep all shown" is missing.
- `edit.insert` passes the verb `"deleted"` into `_splice`, which would
  word one unreachable edge case wrongly.

## What is explicitly out of phase 1

Named so that nobody has to re-litigate them mid-sprint:

- **Writing `.dna`.** See item 1.
- **Multi-document tabs.** One molecule at a time is how the app is
  built, and the single-document assumption is load-bearing in the
  session model. Changing it is a phase-2 decision with a cost.
- **Collaboration, cloud sync, accounts.** These contradict bet 1.
- **Genome-scale sequences.** The renderer and the search are built for
  plasmids. A 10 Mb record will be slow. Phase 1 should detect the case
  and say so rather than hang.
- **Agarose gel simulation beyond the current band collapsing.** A real
  mobility model is a nice demo and nobody switches tools for it.
- **Protein tools beyond translation.** Codon optimisation, codon usage
  tables, restriction-free cloning design.

## How this could be wrong

- The one-lab-one-week bar may be cleared by fewer items than this, or
  may need something not on the list. Items 1 and 6 are the ones most
  likely to be judged differently once a real user is in front of the
  program; the right response is to re-cut this list, not to work
  through it out of loyalty.
- Three months assumes the non-code items (6 and 8, and the licence
  questions in 2 and 6) start now and run in parallel with the code. Run
  serially, they, not the code, set the date.
