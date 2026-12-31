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
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from plasmid.enzymes import ENZYMES  # noqa: E402
from tools.validate_enzymes import parse_entry, read_bionet_text  # noqa: E402

NAME = re.compile(r"^([A-Za-z][A-Za-z0-9]*)\s+(?:\(([^)]+)\)\s+)?(\S+)\s*$")


#: REBASE's one-letter supplier codes, spelled out. Taken from the
#: header of the withrefm file itself rather than from memory, because
#: the list changes as companies come and go.
SUPPLIERS = {
    "B": "Thermo Fisher Scientific",
    "E": "Agilent Technologies",
    "I": "SibEnzyme",
    "J": "Nippon Gene",
    "K": "Takara Bio",
    "M": "Roche Custom Biotech",
    "N": "New England Biolabs",
    "O": "Toyobo Biochemicals",
    "Q": "CHIMERx",
    "R": "Promega",
    "S": "Sigma",
    "V": "Vivantis Technologies",
    "X": "EURx",
    "Z": "Enzynomics",
}

#: Which <n> field holds what, per file. The two layouts are NOT the
#: same, and nothing in a record says which one you are reading: in
#: withrefm, <2> is the full isoschizomer list and the recognition
#: sequence moves up to <3>, where withref keeps the prototype in <2>
#: and the sequence in <5>. Parsing one with the other's numbering puts
#: an organism name where a DNA sequence should be and fails quietly.
_LAYOUTS = {
    "withrefm": {"name": 1, "isoschizomers": 2, "site": 3,
                 "methylation": 4, "organism": 5, "suppliers": 7},
    "withref": {"name": 1, "prototype": 2, "organism": 3,
                "site": 5, "methylation": 6, "suppliers": 7},
}

_FIELD = re.compile(r"^<(\d)>(.*)$")


def detect_layout(text: str) -> str:
    """Tell the two reference layouts apart by reading one record.

    The file names them -- withrefm.612 says so in its header -- but a
    file that has been renamed should still parse correctly, and the
    content settles it: field 3 is a recognition sequence in withrefm
    and an organism name in withref.
    """
    for record in read_reference_records(text, {"name": 1, "site": 3}):
        third = record.get("site", "")
        if not third:
            continue
        return "withrefm" if set(third.upper()) <= set("ACGTRYMKSWBDHVN^()0123456789/,.-") \
            else "withref"
    return "withref"


def read_reference_records(text: str, layout: dict[str, int]):
    """Yield one dict per <1>..<8> block, keyed by the layout's names."""
    want = {number: key for key, number in layout.items()}
    current: dict[str, str] = {}
    key: str | None = None
    for line in text.splitlines():
        found = _FIELD.match(line)
        if found:
            number = int(found.group(1))
            if number == 1 and current:
                yield current
                current = {}
            key = want.get(number)
            if key is not None:
                current[key] = found.group(2).strip()
        elif key is not None and key in current and line.strip():
            # References and long isoschizomer lists wrap onto the next
            # line with no marker of their own.
            current[key] += " " + line.strip()
    if current:
        yield current


def read_reference_file(text: str) -> dict[str, dict[str, str]]:
    """Name -> fields, from a withref or withrefm download."""
    layout = _LAYOUTS[detect_layout(text)]
    out = {}
    for record in read_reference_records(text, layout):
        name = record.get("name", "").strip()
        if name:
            out[name] = record
    return out


def supplier_names(codes: str) -> tuple[str, ...]:
    """Spell out a supplier code string, keeping unknown codes visible.

    An unrecognised letter means REBASE added a company this table has
    not caught up with. Dropping it would silently turn an enzyme you
    can buy into one you apparently cannot, so it is kept as its code.
    """
    return tuple(SUPPLIERS.get(c, f"supplier {c}") for c in sorted(set(codes.strip())))


#: Verdicts that mean the enzyme will not cut methylated DNA cleanly.
#: "impaired" and "variable" are deliberately NOT here: they are real
#: answers, they are shown, and they are not the same as blocked.
BLOCKING = {"blocked", "some blocked"}


def read_buffer_file(text: str) -> dict[str, dict[str, object]]:
    """Read REBASE's tab-separated buffer and methylation table.

    The columns are named in its first line.  Two of them carry what no
    other REBASE file does: an empirical methylation verdict per enzyme,
    and the buffer each supplier recommends.

    The methylation column is the one to be careful with.  Its own
    header spells out that "-" means NOT TESTED, which is not the same
    claim as "not blocked" -- so an untested system is dropped rather
    than recorded as safe.  This is the column that settles the
    question sequence overlap cannot: MboI reads Dam:blocked and
    Sau3AI, which recognises the very same GATC, reads Dam:cut.
    """
    lines = text.splitlines()
    if not lines or "enzyme name" not in lines[0]:
        return {}
    out: dict[str, dict[str, object]] = {}
    for line in lines[1:]:
        if not line.strip():
            continue
        cells = [c.strip() for c in line.rstrip("\r").split("\t")]
        if len(cells) < 8 or not cells[0]:
            continue
        name = cells[0]
        methylation = []
        for pair in cells[4].split(","):
            if ":" not in pair:
                continue
            system, verdict = (part.strip() for part in pair.split(":", 1))
            if system and verdict and verdict != "-":
                methylation.append((system, verdict))
        buffers = []
        for pair in cells[7].split(","):
            if ":" not in pair:
                continue
            code, buffer = (part.strip() for part in pair.split(":", 1))
            if buffer:
                buffers.append((SUPPLIERS.get(code, f"supplier {code}"),
                                buffer))
        out[name] = {
            "methylation": tuple(methylation),
            "buffers": tuple(buffers),
            "blocked_by": tuple(system for system, verdict in methylation
                                if verdict in BLOCKING),
        }
    return out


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


def read_star_file(text: str) -> set[str]:
    """Read REBASE's staract file: enzymes seen to cut the wrong site.

    Star activity is cleavage at sequences one base off the canonical
    one, under conditions the enzyme was not meant for -- low ionic
    strength, high pH, Mn2+ for Mg2+, too much glycerol or DMSO. The
    classic is EcoRI, which under those conditions will cut NAATTC,
    GNATTC, GANTTC and the rest.

    This returns names and nothing else, because absence from the list
    carries no information. The file's own preamble says so twice: not
    all enzymes have been tested, and "it is probable that under
    sufficiently extreme buffer conditions, most, if not all,
    restriction enzymes can be persuaded to cleave at non-canonical
    sites". So this is a record of what was looked for and found, not
    of which enzymes are safe.
    """
    names: set[str] = set()
    inside = False
    for line in text.splitlines():
        if line.startswith("<1>"):
            value = line[3:].strip()
            # The format block at the top of the file documents the
            # fields using the same <1> marker, so skip until the
            # first record that is not that description.
            if value == "enzyme name":
                inside = True
                continue
            if inside and value:
                names.add(value)
    return names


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
    ap.add_argument("--with-references", type=pathlib.Path, metavar="FILE",
                    help="a REBASE withrefm or withref download, to add "
                         "commercial availability and the source organism")
    ap.add_argument("--with-star", type=pathlib.Path, metavar="FILE",
                    help="REBASE staract file: enzymes with observed "
                         "star activity")
    ap.add_argument("--with-buffers", type=pathlib.Path, metavar="FILE",
                    help="REBASE's msbuffmoretabs table, to add the "
                         "recommended buffer and methylation sensitivity")
    args = ap.parse_args()

    text = args.rebase_file.read_text(errors="replace")
    version = read_version(text)
    entries = read_bionet_text(text)
    if not entries:
        print(f"{args.rebase_file}: no enzyme lines found -- is this a "
              f"bionet file?", file=sys.stderr)
        return 2

    reference: dict[str, dict[str, str]] = {}
    if args.with_references:
        reference = read_reference_file(
            args.with_references.read_text(errors="replace"))
        if not reference:
            print(f"{args.with_references}: no <1>..<8> records found -- is "
                  f"this a withrefm or withref file?", file=sys.stderr)
            return 2

    conditions: dict[str, dict[str, object]] = {}
    if args.with_buffers:
        conditions = read_buffer_file(
            args.with_buffers.read_text(errors="replace"))
        if not conditions:
            print(f"{args.with_buffers}: no 'enzyme name' header row -- is "
                  f"this the msbuffmoretabs table?", file=sys.stderr)
            return 2

    star: set[str] = set()
    if args.with_star:
        star = read_star_file(args.with_star.read_text(errors="replace"))
        if not star:
            print(f"{args.with_star}: no <1>..<5> records found -- is this "
                  f"the staract file?", file=sys.stderr)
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

    rows: list[tuple] = []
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
        extra = reference.get(name, {})
        cond = conditions.get(name, {})
        rows.append((name, site, top, bottom,
                     tuple(sorted(family, key=str.lower)),
                     supplier_names(extra.get("suppliers", "")),
                     extra.get("organism", ""),
                     cond.get("methylation", ()),
                     cond.get("buffers", ()),
                     cond.get("blocked_by", ()),
                     name in star))

    out = [
        '"""Enzyme table generated from a REBASE download -- DO NOT EDIT.',
        "",
        f"Built by tools/build_enzyme_table.py from {version}.",
        # Deliberately no build date. The output is a function of the
        # REBASE files and this tool, and a timestamp would make it
        # differ from its own sources every day -- which broke the
        # test that regenerates it and diffs, one day after it was
        # written. Git records when the file changed.
        "",
        "This file is checked in so the program works without a download,",
        "but it is still generated: edit the tool, not this. Regenerate with",
        "",
        "    python3 tools/build_enzyme_table.py data/rebase/bionet.612 \\",
        "        --with-references data/rebase/withrefm.612 \\",
        "        --with-buffers data/rebase/msbuffmoretabs.txt \\",
        "        --with-star data/rebase/staract.612 \\",
        "        -o plasmid/enzymes_rebase.py",
        "",
        "The downloads it reads are in data/rebase, so that command works",
        "from a fresh clone and the table can be checked against them.",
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
    def tup(items: tuple[str, ...]) -> str:
        if not items:
            return "()"
        inner = ", ".join('"' + i.replace('"', '\\"') + '"' for i in items)
        return f"({inner}," + ")" if len(items) == 1 else f"({inner})"

    def pairs(items) -> str:
        if not items:
            return "()"
        inner = ", ".join(f'("{a}", "{b}")' for a, b in items)
        return f"({inner}," + ")" if len(items) == 1 else f"({inner})"

    for (name, site, top, bottom, family, suppliers, organism,
         methylation, buffers, blocked_by, star_activity) in rows:
        out.append(f'    "{name}": Enzyme(')
        out.append(f'        "{name}", "{site}", {top}, {bottom},')
        out.append(f"        isoschizomers={tup(family)},")
        out.append("        verified=True,")
        if suppliers:
            out.append(f"        suppliers={tup(suppliers)},")
        if organism:
            clean = organism.replace("\\", "").replace('"', "'")
            out.append(f'        organism="{clean}",')
        if blocked_by:
            out.append(f"        blocked_by={tup(blocked_by)},")
        if methylation:
            out.append(f"        methylation={pairs(methylation)},")
        if buffers:
            out.append(f"        buffers={pairs(buffers)},")
        if star_activity:
            out.append("        star_activity=True,")
        out.append("    ),")
    out.append("}")
    out.append("")

    args.output.write_text("\n".join(out), encoding="utf-8")

    print(f"source:  {version}")
    print(f"names in file:        {len(entries):,}")
    print(f"prototypes:           {len(prototypes):,}")
    print(f"written:              {len(rows):,}")
    if reference:
        buyable = sum(1 for r in rows if r[5])
        print(f"commercially available: {buyable:,}")
        print(f"literature only:        {len(rows) - buyable:,}")
    if conditions:
        print(f"with a recommended buffer: {sum(1 for r in rows if r[8]):,}")
        print(f"with methylation data:     {sum(1 for r in rows if r[7]):,}")
        print(f"blocked by something:      {sum(1 for r in rows if r[9]):,}")
        print(f"star activity observed:    {sum(1 for r in rows if r[10]):,}")
    if skipped:
        print(f"skipped (no usable cut site): {len(skipped)}")
        for n in skipped[:10]:
            print(f"  {n}")
    print(f"\nwrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
