<!--
  What changed in this release, in the words the people who download
  it will read.  Two places show it: the GitHub release page, and the
  What's new dialog inside the program, which reads the release body
  back off GitHub and draws each heading with its bullets under it.

  So: short headings, one line a bullet, and no markdown beyond those
  two -- links, code spans and emphasis are stripped before the dialog
  draws them, and a bullet that only makes sense with its link reads
  as a half sentence there.

  Rewrite this file for each release.  The workflow puts it at the top
  of the release it drafts; the standing notes about signing and
  licence are added under it.
-->

## Fixed

- Exporting from a tool window gave you the molecule the window was pointed at, so exporting after a digest handed back the uncut plasmid. The Save menu now says "the whole molecule" where that is what it writes, and has an entry below it for what the window made.
- The digest window can write every fragment, and the PCR window every product, into one FASTA file. Each piece is named for the enzymes that cut it.
- A FASTA holding more than one sequence was refused with "open one at a time". It now opens a tab for each sequence.
- A fragment lost the tail of its name when it was written to GenBank and opened again, because the LOCUS line holds only sixteen characters. The full name is kept.
- In restriction cloning, choosing a vector or an insert drew no map until an enzyme was chosen as well, so picking a plasmid appeared to do nothing. The map is drawn as soon as you pick one.
- The cloning window now says whether the molecule you picked is circular or linear, and a circular insert is told that it has to be cut out before it can be ligated.
- Each end of a cut piece now carries the enzyme that made it and the kind of end it is, instead of the two enzymes being named together on a line below the bases.
- In the cloning diagram, the bases of an overhang were printed underneath the line pointing at the enzyme's name. They are set to one side now.

## Changed

- Checking for a new version says "Checking source" rather than naming the host it asks.
- About has been taken off the menu bar. Help still opens it.
