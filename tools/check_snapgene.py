#!/usr/bin/env python3
"""Read a folder of real SnapGene .dna files and report what came through.

Why this exists
---------------
``tests/test_snapgene.py`` builds its fixtures in Python, so it tests the
reader against this project's understanding of the format.  That is worth
having, and it is not the same thing as being right: the format is
undocumented, and a misunderstanding would be baked into the fixtures as
faithfully as into the parser.

So the real check is this script, pointed at files SnapGene itself wrote::

    python3 tools/check_snapgene.py ~/lab-plasmids/

For every file it reports the molecule, its features, and anything the
import could not model.  Then it does the part that actually proves the
coordinates: for each CDS carrying a /translation, it translates the DNA
the imported coordinates select and compares that with the protein the
file states.  An off-by-one in the 1-based conversion, a dropped reverse
strand, a mishandled split feature -- each of those changes the protein,
and none of them is visible by eye in a feature table.

Exit status is non-zero if any translation disagrees or any file fails to
open, so this can gate a release.
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from plasmid.io_snapgene import (  # noqa: E402
    NOTE_SEPARATOR,
    SnapGeneError,
    read_snapgene_file,
)
from plasmid.seq import translate  # noqa: E402


def check_file(path: Path, verbose: bool) -> tuple[int, int]:
    """Report on one file.  Returns (translations checked, disagreements)."""
    try:
        record = read_snapgene_file(path)
    except SnapGeneError as exc:
        print(f"{path.name}: FAILED TO OPEN -- {exc}")
        return 0, 1
    except Exception as exc:  # noqa: BLE001 - a crash is a result too
        print(f"{path.name}: CRASHED -- {type(exc).__name__}: {exc}")
        return 0, 1

    topology = "circular" if record.seq.circular else "linear"
    print(f"{path.name}: {len(record.seq):,} bp {topology}, "
          f"{len(record.features)} features")
    if record.description and verbose:
        print(f"    {record.description[:100]}")

    notes = record.metadata.get("import_notes")
    if notes:
        for note in notes.split(NOTE_SEPARATOR):
            print(f"    not imported: {note}")
    unread = record.metadata.get("snapgene_unread")
    if unread and verbose:
        print(f"    sections not read: {unread}")

    checked = disagreed = 0
    for feature in record.features:
        stated = feature.qualifiers.get("translation")
        if not stated:
            continue
        checked += 1
        ours = translate(feature.extract(record.seq)).rstrip("*")
        theirs = stated[0].rstrip("*")
        if ours == theirs:
            if verbose:
                print(f"    {feature.display_label}: translation agrees "
                      f"({len(ours)} aa)")
            continue
        disagreed += 1
        print(f"    {feature.display_label}: TRANSLATION DISAGREES")
        print(f"        file says : {theirs[:60]}  ({len(theirs)} aa)")
        print(f"        we compute: {ours[:60]}  ({len(ours)} aa)")
    return checked, disagreed


def main(argv: list[str]) -> int:
    args = [a for a in argv[1:] if not a.startswith("-")]
    verbose = "-v" in argv or "--verbose" in argv
    if len(args) != 1:
        print(__doc__)
        print("usage: python3 tools/check_snapgene.py FOLDER_OR_FILE [-v]")
        return 2

    target = Path(args[0]).expanduser()
    if target.is_dir():
        paths = sorted(target.rglob("*.dna"))
    elif target.exists():
        paths = [target]
    else:
        print(f"no such file or folder: {target}")
        return 2
    if not paths:
        print(f"no .dna files under {target}")
        return 2

    checked = disagreed = 0
    for path in paths:
        got, bad = check_file(path, verbose)
        checked += got
        disagreed += bad

    print()
    print(f"{len(paths)} files, {checked} translations cross-checked, "
          f"{disagreed} problem(s)")
    return 1 if disagreed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
