#!/usr/bin/env python3
"""Build an expanded enzyme table from a REBASE download.

The built-in table in ``plasmid/enzymes.py`` is 71 enzymes in common
laboratory use, hand-curated and checked entry by entry.  This script
builds a larger one -- about 650 -- from a REBASE file you downloaded
yourself.

Why this is a script and not a committed table
----------------------------------------------
REBASE is free for academic use, and generous about it, but shipping a
table derived from it is redistribution and that is a decision for
whoever publishes this repository, not for a build step.  So the
repository carries the code and your machine carries the data.  Nothing
REBASE-derived is committed, and anyone who wants the full table runs
one command.

What gets selected, and why it is not simply "all of them"
----------------------------------------------------------
REBASE 612 lists 4,639 enzyme names for 887 distinct specificities.
Most of those names are isoschizomers: different enzymes, often from
different organisms, that cut the same sequence at the same place.
Putting all 4,639 in a digest menu would list the same cut forty times
under forty names, which is worse than useless -- it hides the choices
that differ.

So the default is **prototypes plus the names labs actually type**:

* REBASE names one enzyme per specificity as the prototype; the rest
  carry it in parentheses.  Taking prototypes alone gives ~636 entries,
  one per distinct cut.
* But the prototype is a historical accident, not the common name.  On a
  prototype-only table **BsaI, BsmBI, BbsI, SbfI, XmaI, DraI, MspI and
  Sau3AI all disappear** -- they are isoschizomers of Eco31I, Esp3I,
  BbvII, Sse8387I, SmaI, AhaIII, HpaII and MboI.  Nobody orders Eco31I.
  A Golden Gate protocol that says BsaI and a menu that says Eco31I do
  not meet.

  So every name already in the built-in table is kept whatever REBASE
  calls its prototype.  That is what the curated 71 are *for*: they are
  the record of which names a bench actually uses.

Add your own with ``--keep``.

Usage
-----
    python3 tools/build_enzyme_table.py path/to/bionet.612
    python3 tools/build_enzyme_table.py path/to/bionet.612 --keep AbcI,DefII

Writes ``plasmid/enzymes_rebase.py``, which ``plasmid/enzymes.py`` picks
up automatically if it is there.  It is listed in ``.gitignore``.

Cite REBASE if you use its data:
Roberts RJ, Vincze T, Posfai J, Macelis D.  REBASE -- a database for DNA
restriction and modification: enzymes, genes and genomes.
"""

from __future__ import annotations

import argparse
import datetime
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from plasmid.enzymes import ENZYMES  # noqa: E402
from tools.validate_enzymes import parse_entry, read_bionet_text  # noqa: E402

NAME = re.compile(r"^([A-Za-z][A-Za-z0-9]*)\s+(?:\(([^)]+)\)\s+)?(\S+)\s*$")


def read_version(text: str) -> str:
    """Pull the release line out of the file's header.

    Recorded in the generated module, because a table whose provenance is
    "some REBASE download" is a table nobody can check later.
    """
    for line in text.splitlines()[:20]:
        m = re.search(r"REBASE version (\S+)", line)
        if m:
            date = re.search(r"([A-Z][a-z]{2} \d{1,2} \d{4})\s*$", text[:2000], re.M)
            return f"REBASE {m.group(1)}" + (f" ({date.group(1)})" if date else "")
    return "REBASE (version not stated in file)"


def classify(text: str) -> tuple[set[str], dict[str, set[str]]]:
    """Split names into prototypes and isoschizomers-of-what.

    Returns the prototype names, and a map from prototype to every name
    that cites it -- which is exactly the ``isoschizomers`` field, free.
    """
    prototypes: set[str] = set()
    cited: set[str] = set()
    groups: dict[str, set[str]] = {}
    for line in text.splitlines():
        m = NAME.match(line.rstrip())
        if not m:
            continue
        name, proto, _site = m.groups()
        if proto:
            cited.add(name)
            # A prototype field may name a methyltransferase (M.SspLM7II)
            # rather than a restriction enzyme; keep the grouping anyway,
            # it is only informational.
            groups.setdefault(proto, set()).add(name)
        else:
            prototypes.add(name)
    return prototypes - cited, groups


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("rebase_file", type=pathlib.Path)
    ap.add_argument("-o", "--output", type=pathlib.Path,
                    default=pathlib.Path(__file__).resolve().parents[1]
                    / "plasmid" / "enzymes_rebase.py")
    ap.add_argument("--keep", default="",
                    help="extra comma-separated names to include whatever "
                         "REBASE calls their prototype")
    ap.add_argument("--prototypes-only", action="store_true",
                    help="omit the built-in names that are isoschizomers; "
                         "smaller, and missing BsaI")
    args = ap.parse_args()

    text = args.rebase_file.read_text(errors="replace")
    version = read_version(text)
    entries = read_bionet_text(text)
    if not entries:
        print(f"{args.rebase_file}: no enzyme lines found -- is this a "
              f"bionet file?", file=sys.stderr)
        return 2

    prototypes, groups = classify(text)

    wanted = set(prototypes)
    if not args.prototypes_only:
        wanted |= set(ENZYMES)
    wanted |= {n.strip() for n in args.keep.split(",") if n.strip()}

    # Reverse the grouping so each kept name can list its siblings.
    sibling_of: dict[str, str] = {}
    for proto, names in groups.items():
        for n in names:
            sibling_of[n] = proto

    rows: list[tuple[str, str, int, int, tuple[str, ...]]] = []
    skipped: list[str] = []
    for name in sorted(wanted, key=str.lower):
        specs = entries.get(name)
        if not specs:
            skipped.append(name)
            continue
        parsed = parse_entry(specs)
        if not parsed:
            skipped.append(name)
            continue
        site, top, bottom = parsed
        proto = sibling_of.get(name, name)
        family = (groups.get(proto, set()) | {proto}) - {name}
        rows.append((name, site, top, bottom,
                     tuple(sorted(family, key=str.lower))))

    out = [
        '"""Enzyme table generated from a REBASE download -- DO NOT EDIT.',
        "",
        f"Built by tools/build_enzyme_table.py from {version}",
        f"on {datetime.date.today().isoformat()}.",
        "",
        "This file is NOT in version control: it is derived from REBASE, and",
        "redistributing it is a licensing decision rather than a build step.",
        "Regenerate it with:",
        "",
        "    python3 tools/build_enzyme_table.py path/to/bionet.NNN",
        "",
        "REBASE is free for academic use and asks for citation:",
        "Roberts RJ, Vincze T, Posfai J, Macelis D.  REBASE -- a database for",
        "DNA restriction and modification.  http://rebase.neb.com",
        '"""',
        "",
        "from .enzymes import Enzyme",
        "",
        f'SOURCE = "{version}"',
        "",
        "#: Name -> Enzyme, for every prototype specificity in the source",
        "#: plus the common laboratory names that are isoschizomers.",
        "#: ``verified`` is True because every entry was read from REBASE",
        "#: itself rather than typed by hand -- which is a different and",
        "#: stronger claim than the built-in table's, where it means a human",
        "#: entry was later checked against REBASE.",
        "REBASE_ENZYMES: dict[str, Enzyme] = {",
    ]
    for name, site, top, bottom, family in rows:
        iso = ("(" + ", ".join(f'"{s}"' for s in family)
               + ("," if len(family) == 1 else "") + ")") if family else "()"
        out.append(f'    "{name}": Enzyme(')
        out.append(f'        "{name}", "{site}", {top}, {bottom},')
        out.append(f"        isoschizomers={iso},")
        out.append("        verified=True,")
        out.append("    ),")
    out.append("}")
    out.append("")

    args.output.write_text("\n".join(out))

    print(f"source:  {version}")
    print(f"names in file:        {len(entries):,}")
    print(f"prototypes:           {len(prototypes):,}")
    print(f"written:              {len(rows):,}")
    if skipped:
        print(f"skipped (no usable cut site): {len(skipped)}")
        for n in skipped[:10]:
            print(f"  {n}")
    print(f"\nwrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
