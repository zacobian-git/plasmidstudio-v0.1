<!--
  What changed in this release, in the words the people who download
  it will read.  Two places show it: the GitHub release page, and the
  What's new dialog inside the program, which reads the release body
  back off GitHub and draws each heading with its bullets under it.

  So: short headings, one line a bullet, and no markdown beyond those
  two -- links, code spans and emphasis are stripped before the dialog
  draws them, and a bullet that only makes sense with its link reads
  as a half sentence there.

  The dialog shows at most fourteen lines, the standing section
  below counted in, and says "and N more" for the rest.

  Rewrite this file for each release.  The workflow puts it at the top
  of the release it drafts; the standing notes about signing and
  licence are added under it.
-->

## New

- **Done**, at the end of a tool window's bar, is the way out with the result in hand: it asks which piece you came for, opens it as a tab and closes the window behind you.
- **Save one fragment**, in the same window's Save menu, asks which piece you mean and writes that one as a GenBank file. It opens no tab.
- Every tool window now has a close box at the end of its bar, beside Done.

## Fixed

- Cloning an insert that carried its own annotation drew the gene twice: once under its own name, and once under the name of the molecule the insert was cut from, printed across it.
- The restriction cloning window kept three buttons of its own beside a Save menu that already held the same three things. They are in the menu now, said once.
- Closing a tab holding something this program worked out — a fragment, a product, a construct — asks before losing it. It used to go without a word, because nothing had been edited since it was read, and nothing had been read.
