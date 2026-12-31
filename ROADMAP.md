# Phase 1 — "a lab can do a week's work in it"

Written after engine v0.3 (FASTA I/O, ORF finding, sequence editing,
mutagenesis primers; 359 tests). Items 1 to 5 are done; see
their entries.

---

## The goal, stated so it can fail

One wet lab, not our own, uses PlasmidStudio for one week of ordinary
cloning work — opening their existing files, designing a construct,
ordering primers, checking colonies — and does not go back to their
old tool during that week for anything except a feature we decided to leave out.

That is the exit criterion. It is deliberately one lab and one week,
because the question phase 1 answers is "is this usable at all by
someone who did not write it", not "is this as big as the incumbent".

Target: **three months**, of which the code is not the long pole.

## What phase 1 is not

Not feature parity. The incumbent is about fifteen years of a team's
work, and chasing its checklist means being permanently a year behind a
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

### 1. Read `.dna` files — **done**

*Why first:* a lab has thousands of them. Until we can open them, nothing
else matters, because the evaluation ends at the file dialog.

*What shipped:* `plasmid/io_dna.py`. Packets, sequence and topology,
features with their segments, colours and HTML-wrapped qualifiers,
primers as `primer_bind` features, and the notes. The open route sniffs
the bytes, so a `.dna` is recognised by content like every other format.

*Not writing it,* as planned. Round-tripping a reverse-engineered format
is where we would corrupt somebody's construct, and GenBank and FASTA
export are enough to leave.

*How it was checked:* the unit tests build their fixtures in Python, so
they test the reader against our own understanding of the format, which
is not the same as being right. The real check is
`tools/check_dna.py`, pointed at a folder of files written elsewhere: for every CDS carrying a `/translation` it translates the DNA the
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

### 2. Enzyme table: 71 → ~650 — **done**

*Why:* 71 is a demo. The enzyme a lab has in its freezer is not on our
list, and a map missing a site is worse than no map.

*What shipped:* `tools/build_enzyme_table.py`, which generates
`plasmid/enzymes_rebase.py` from a REBASE file the user supplies. The
engine imports it if it is there and runs on the built-in 71 if it is
not.

*How the licence question was answered:* by not needing an answer. The
repository ships the code and the user's machine holds the data, so
nothing REBASE-derived is committed and the generated file is in
`.gitignore`. Redistribution is a decision for whoever publishes a
repository, not for a build step, and the item does not have to wait on
it.

*The finding that shaped the selection:* REBASE 612 holds 4,639 names
for 887 distinct specificities — mostly isoschizomers. Taking prototypes
alone gives a clean ~636, and **deletes BsaI, BsmBI, BbsI, SbfI, XmaI,
DraI, MspI and Sau3AI**, which REBASE files under Eco31I, Esp3I, BbvII,
Sse8387I, SmaI, AhaIII, HpaII and MboI. Nobody orders Eco31I. So the
built-in names are kept whatever their prototype is, which is what the
curated 71 were always for: they are the record of which names a bench
uses. 652 entries result.

XmaI and SmaI share a recognition site and not a cut, and the generated
table keeps them apart; that case is in the tests, because collapsing by
site alone would silently merge them.

*Two claims, kept apart.* "Hand-curated and then checked against REBASE"
and "read out of REBASE by a parser" are different guarantees — the
second has no transcription step to get wrong and no human review or
methylation data either. The banner says which is which rather than
reporting "652 verified", and a curated entry wins a name collision
because the generated one could only subtract. All 71 agree with their
generated counterparts on site and both cut positions.

*Verified:* `tools/validate_enzymes.py` against the real bionet.612 —
71 agree, 0 disagree, 0 missing. 19 tests, most of them driven by a
small bionet file written in the test rather than a download, so the
generator is covered without shipping REBASE data. Full suite green both
with the generated table and without it (4 skips without). In the
browser: 652 listed, the filter still finds one name, and the whole-table
scan takes the demo plasmid's single cutters from 13 to 91.

*Not done:* no supplier or availability filter. bionet carries no
supplier field; that is in `withrefm`, and nobody has asked for it yet.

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

### 5. Primer specificity across the whole molecule — **done**

*Why:* every primer we designed was reported as if its intended site
were its only site. For the mutagenesis designer that was not a missing
nicety: a back-to-back pair that also primes elsewhere makes a deletion
nobody asked for, and the product sequences cleanly, so nothing
downstream catches it.

*What shipped:* `plasmid/specificity.py`. Every designed pair is screened
against both strands of the whole molecule and the second sites travel
with the design, into the ranking and onto the screen. A likely second
site is priced above the range the Tm and dimer terms occupy, because it
is worse than any of them.

*What the screen is built around:* a polymerase extends from the 3' end
and will not extend a mismatched terminus, so what decides whether a
second site primes is the length of the perfectly matched run at the 3'
end — not overall identity, which is what a BLAST-style search reports. A
primer with ten mismatches in its 5' half and a clean 3' dozen will prime;
one with a single mismatch at its last base will not.

Two gates, not one. The 3' run says the polymerase *can* extend; enough
overall pairing says the oligo is *there* to extend from. Gating on the 3'
run alone reported chance eight-mers with six mismatches, which on a 4 kb
plasmid happens often enough to bury the real hits — and a warning list
nobody reads is worse than no warning list.

*Found on the way, and the more valuable half of the item:*

- A primer's own site was being reported as an off-target, because the
  intended position was not passed in. Every design looked promiscuous.
  The arithmetic now lives in one place, `Primer.three_prime`, for the
  same reason `align.read_index_of` does.
- `digest.Site` and a new `Site` in this module collided in
  `plasmid/__init__.py`, and the new one silently shadowed the
  restriction site. Renamed `PrimingSite`: in this field an unqualified
  "site" means a restriction site to nearly everybody.
- `pcr()` is quadratic in binding sites, and on a repetitive molecule —
  a poly-A tail, a microsatellite, a tandem repeat — that is millions of
  substring builds. A test handed it a poly-A circle and it consumed the
  machine. It now raises `TooRepetitive` rather than returning a
  shortened list, because a truncated list of bands looks exactly like a
  complete one, and the screen reports that the products are *unknown*,
  which is not the same as reporting none.

*Checked:* 42 tests of its own, plus a browser run on a plasmid with a
deliberate 90 bp repeat, where the designer names both unintended
deletions by size.

### 6. Feature library: the pipeline, not the hand-curation **(not code-bound)**

*Why:* 63 built-in features against an incumbent’s ~2,500. This is their
real moat, and auto-annotation is how a user judges a tool in the first
minute: a plasmid that comes up blank looks broken.

*Where 1.0 got to:* 31 short motifs recovered 10% of what real vectors
are annotated with. 32 long elements cut from public GenBank records,
approximate matching at 80% identity and a chance filter take that to
67%, and to 82% once a lab loads twenty of its own vectors through
File → Reference vectors…  The hand-curation below is still the gap.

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

## Carried-over nits — **cleared**

All of these are done. Kept here with what each turned out to be,
because two of them were not cosmetic.

- `/favicon.ico` returned 404. Now an inline SVG data URI: no second
  request, and no binary asset in a repository whose point is that it
  has none.
- The right-hand panel held six sections that could not be collapsed.
  Now `<details>`/`<summary>` — keyboard accessible for free, works with
  JavaScript off, one element instead of a state machine. The three
  people look at first start open.
- The edit panel showed only the last edit's notes. Now a history,
  newest first, each labelled with what the edit was and where. A
  session is a run of small edits and the note explaining the map is
  usually two edits back.
- The selection was not drawn on either map. Now drawn by the renderer,
  in the molecule's own coordinates, wrapping selections included, with
  a caret where the span is empty. The map is the view people navigate
  by and it was the one that stayed silent.
- The chromatogram lived in a 280px panel and always scrolled sideways.
  It has the main canvas now, with a width control; the panel is where
  you pick a disputed base, the canvas is where you look at it.
- The overlapping mutagenesis strategy quoted an uncorrected Tm and
  warned about it. It now applies the %mismatch term from the Stratagene
  formula on top of the nearest-neighbour Tm — **and ranks on the
  corrected value**, which is the part that mattered: a ten-base
  insertion was being handed an oligo whose quoted Tm was 83 °C and
  whose real one was 59.
- ORFs could only be kept one at a time, each with a round trip and a
  re-search. Checkboxes and a bulk keep; 16 in one click.
- `edit.insert` passed the verb `"deleted"` into `_splice`. Rather than
  correct the argument, `_splice` now derives the word from what
  actually happened: a caller cannot be trusted to describe an operation
  it is delegating.

Two more found and fixed while in there:

- `[hidden]` could be overridden by any layout rule, and
  `.trace-holder { display: flex }` duly put a toolbar for a trace
  nobody had opened on the canvas. Now global, with `!important` — the
  one place it is the correct answer, since the whole point is that
  nothing may override it.
- The viewer fetched `/api/record` on every fresh load and took a 404 as
  "nothing open". Correct, caught, and a red line in the console every
  time, which is how people learn to ignore the console. It asks
  `/api/about` first, which answers 200 either way.

## The interface audit

Every engine capability was checked against what the interface could
reach. Three were implemented, tested, and unreachable:

- **`/api/pcr`, `/api/fragments` and `/api/ligate`** had routes and no
  caller. That is the cut-pick-ligate workflow, which is most of what a
  cloning program is for.
- **`golden_gate` and `gibson`** had no route at all. Both are covered by
  passing tests in `tests/test_cloning.py`; neither had ever been called
  from outside them.
- **A pasted sequence with no `>` header** was refused as not-FASTA,
  which it is. That left the commonest way of getting a sequence into the
  program as the one way that did not work. `read_fasta` also refuses a
  multi-FASTA, correctly and with a clear message, and then offered no
  way to pick one of the records it had already parsed.

All are wired up now, behind the Tools menu and the new start screen.
The lesson worth keeping: a feature with tests is not a feature anyone
can use, and the test suite cannot tell the difference. The check that
found these was a dozen lines of grep comparing routes against callers,
and it is the sort of thing worth running before declaring a release.

## What the enzyme dialog cannot say

Reaction conditions. REBASE's `bionet` file carries names, sites and cut
positions; buffer, temperature, heat inactivation and star-activity risk
are each supplier's product data and are nowhere in it. The dialog has
the section, the JSON has the shape, and `_buffer_json` fills it in the
moment a table is loaded — but nothing is invented in the meantime, and
a test asserts that nothing is.

The previous phase's methylation finding is why. Computing Dam/Dcm
overlap from the sequence flags BamHI, whose GGATCC always contains
GATC, and BamHI is not blocked by Dam methylation. Overlap is not
blocking; the answer is empirical and cannot be derived. The same holds
for buffers, one step further: there is no sequence feature to derive
them from at all.

## What arrived with the reference files

`withrefm.612` added commercial availability and the source organism to
all 652 entries, and the generated table is now checked in, so the full
set works with nothing to download.

Two things worth writing down.

**The two reference layouts are not the same, and no record says which
you are reading.** `withrefm` puts the full isoschizomer list in `<2>`
and moves the recognition sequence up to `<3>`; `withref` keeps the
prototype in `<2>` and the sequence in `<5>`. Parsing one with the
other's numbering puts an organism name where a DNA sequence belongs,
and it fails quietly: the table builds, and every site in it is wrong.
`detect_layout` settles it from the content of field 3.

**The merge rule was forgotten twice, so it is no longer written out.**
Fields added by hand were twice left out of `all_enzymes`, and both
times the curated entry -- which has nothing to say about availability
or reaction conditions -- silently erased the generated entry's answer.
The rule now derives from the dataclass: identity fields come from the
curated entry, every other field is the curated value or, where it is
blank, the generated one. A test asserts there is no third case.

`blocked_by` is the one exception, and pooled rather than preferred:
REBASE records CpG blocking for ClaI and EcoBI for MboI that the
hand-curated entries miss, while the hand-curated BclI records Dam that
REBASE has never tested. Understating what blocks an enzyme is the
dangerous direction, and neither source is complete.

**"The curated entry wins" was too blunt a rule.** Taken record by
record it also threw away the fields the curated entry has nothing to
say about, and with availability loaded that marked EcoRI, BamHI and
NotI as not for sale -- false, and worse than silence, since they are
among the most widely sold enzymes there are. The merge is field by
field now: everything the curated entry states is kept exactly, and
only its blanks are filled.

**And then there were buffers after all.** `msbuffmoretabs` is a REBASE
file, and it carries the two things said above to be missing: the
buffer each supplier recommends, and an empirical methylation verdict
per enzyme. The claim that no REBASE file holds reaction conditions was
simply wrong -- it was made after searching the three reference files,
which do not have it, and generalised from there to the whole database.

What it settles: the methylation question, outright. `BamHI` reads
`Dam:cut`. `MboI` reads `Dam:blocked` and `Sau3AI`, which recognises the
very same GATC, reads `Dam:cut`. No property of the recognition
sequence separates those two, which is the whole argument for looking
it up. The table went from 5 hand-set entries to 114.

Its `-` means NOT TESTED, which its own header spells out, and which is
not the same claim as "not blocked". Untested systems are dropped
rather than recorded as safe.

**Star activity came from a third file.** `staract` is on REBASE's own
formats index, which is worth saying because `msbuffmoretabs` is not --
so that index is not the whole of what REBASE publishes, and a negative
answer drawn from it is worth less than it looks. 64 of the 652 have
observed star activity, EcoRI among them, which is where the phenomenon
was first described.

It is stored as a single flag and reported in one direction. The file
says not all enzymes have been tested, and that most, under extreme
enough conditions, can be persuaded to cut non-canonical sites. So a
missing warning means the enzyme was not looked at, not that it is well
behaved, and the note in the dialog says exactly that rather than
leaving a reader to assume the generous reading.

**Workspaces, and more than one molecule.** The app held a single
record. A double digest asks which plasmid before it asks which
enzymes, so the session now holds a list with one active, and the undo
history moved onto the molecule rather than the window -- a shared
stack would let an undo reach into whatever was edited most recently
somewhere else. Every tool kept working untouched, because they ask
for the active molecule exactly as they did before.

Two bugs from that work are worth keeping on the record, because
neither raised an error:

The workspace markup went in before `</body>`, which is after the
script tag. The wiring ran, found nothing, and returned early; the
menu item simply did nothing. A test now asserts the markup precedes
the script.

The new SVG gel reused the old side-panel gel's class names, and
`.gel-lane { height: 170px }` cut its lanes off halfway down -- valid
CSS beating the rect's own height attribute, with nothing in the
console. The classes are namespaced and a test asserts the two gels
share none.

**Restriction cloning is about the reactions you did not want.**
Cut-and-ligate already enumerated products, and that is the easy part.
What it cannot tell you is that a ligation will succeed and give you
the wrong thing: a backbone whose ends match each other closes without
the insert, and an insert with matching ends goes in either way round.
Every product in the list is real in both cases, so the list itself is
no warning. Those two checks, and naming the ends when nothing
ligates, are what the view adds.

**And then the percent-activity data arrived too.** Not as a REBASE
file -- that part was right -- but as NEB's own buffer performance
chart, which carries percent activity in each of their four buffers,
incubation temperature, heat inactivation, diluent and their own
methylation verdicts, for 266 enzymes.

It lives in `plasmid/neb.py` and `plasmid/neb_chart.py`, deliberately
apart from the REBASE table. A field on `Enzyme` would quietly invite
a reader to apply a NEB number to a Promega reaction. A separate table,
keyed by name and labelled with the company at every point it surfaces,
does not.

Three things in that table are easy to parse wrongly, and each one
changes the advice:

`<10` is not 10. The column exists to rule buffers out; rounding up
turns an unusable buffer into a poor one.

`*` after a percentage means star activity **in that buffer**. Strip
the marker for a clean integer and you keep the number that makes the
buffer look fine and discard the reason not to use it. This is not
hypothetical: EcoRI and BamHI both read 100% in NEBuffer r2.1 and both
are starred there, so "highest pair wins" picks the wrong buffer for
the most common double digest there is.

The Dam, Dcm and CpG columns are images. A parser reading cell text
sees three blanks and records the enzyme as untested; the verdict is in
the SVG filename. The "blocked by overlapping" variants are conditional
on sequence context and stay distinct from plain "blocked".

Temperature is checked apart from the buffer, because a shared buffer
does not make two enzymes one reaction.

**There was no percent-activity file at REBASE, and that was checked
properly.** Three ways: REBASE's formats index, the `.txt` namespace where
`msbuffmoretabs` lives (fifteen candidate names, all 404), and a web
search. Percent activity per buffer is each vendor's own product data --
Promega, Takara, NEB and Sigma each publish their own chart. So the
double-digest question stays open, and for the same reason as before.

**The downloads are in the repository now**, under `data/rebase`, with
their copyright notices intact and a README recording where each came
from. Nothing imports them: the program still works from the generated
table alone, and the test that compares the two skips rather than
fails when they are absent.

What this buys is that "generated -- edit the tool, not this file" is
now a checkable claim. A test regenerates the table and diffs it, so a
hand-edit, a tool change nobody regenerated after, or a source swapped
for another REBASE version all show up as a failure instead of as a
table that quietly disagrees with its own provenance.

A practical note for next time: REBASE serves over plain HTTP at
`http://rebase.neb.com/rebase/link_<format>`, and the extra files at
`/rebase/<name>.txt`. HTTPS resets the connection, which is what made
the database look unreachable earlier.

What it still does not give: incubation temperature, heat inactivation,
and activity in buffers other than the recommended one. A double digest
turns on that last number, so the question of which single buffer suits
two enzymes remains unanswered here, and the dialog says so instead of
letting the recommended buffer stand in for it.

## Still open

- `find_orfs` is the one thing that did not get faster in the
  optimisation pass; at 250 kb it is now the second slowest operation
  after annotation. Nobody has profiled it.
- The trace viewer draws one read at a time. Comparing a forward and a
  reverse read of the same base means opening each in turn.
- `Span` still cannot represent a feature covering every base of a
  circular molecule; the importers report such a feature rather than
  storing one that measures zero. See the docstring in `seq.py` for what
  fixing it would cost.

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
  may need something not on the list. Item 6 is the one most likely to
  be judged differently once a real user is in front of the program; the
  right response is to re-cut this list, not to work through it out of
  loyalty.

- Item 2 was called blocked on a licence decision for a week. It was
  not: shipping the generator instead of the table removed the question
  entirely. Worth remembering the next time something is filed as
  blocked on somebody else — the block was in the shape of the solution,
  not in the world.
- Three months assumes the non-code items (6 and 8, and the licence
  questions in 2 and 6) start now and run in parallel with the code. Run
  serially, they, not the code, set the date.
