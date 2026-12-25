#!/usr/bin/env python3
"""Check the built-in enzyme table against a REBASE download.

The built-in table is a hand-curated working set.  Hand-curated means
fallible, and a wrong cut position does not announce itself -- it produces a
map that looks right and a ligation that fails.  This script is how the
table earns its ``verified`` flag.

Getting the data
----------------
REBASE is free for academic use.  Download either format from
http://rebase.neb.com/rebase/rebase.files.html :

    link_bionet    compact, one enzyme per line   (recommended)
    withrefm       full records with references

Then run:

    python3 tools/validate_enzymes.py path/to/link_bionet
    python3 tools/validate_enzymes.py path/to/withrefm --format withrefm

Exit status is non-zero if any entry disagrees, so this can gate a release.

Cite REBASE if you ship its data:
Roberts RJ, Vincze T, Posfai J, Macelis D.  REBASE -- a database for DNA
restriction and modification: enzymes, genes and genomes.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from plasmid.enzymes import ENZYMES, Enzyme  # noqa: E402

# e.g. "GGTCTC(1/5)"  or  "CACCTGC(4/8)"
OUTSIDE = re.compile(r"^([ACGTURYSWKMBDHVN]+)\((-?\d+)/(-?\d+)\)$", re.I)
# e.g. "G^AATTC", "CATG^", "^GATC"
INSIDE = re.compile(r"^([ACGTURYSWKMBDHVN]*)\^([ACGTURYSWKMBDHVN]*)$", re.I)
# A field that could be a recognition site in any REBASE notation.  Used to
# tell a data line from a header without relying on the name's shape.
SITE_FIELD = re.compile(
    r"\^?[ACGTURYSWKMBDHVN]+(?:\^[ACGTURYSWKMBDHVN]*)?(?:\(-?\d+/-?\d+\))?",
    re.I,
)


def parse_site(spec: str) -> tuple[str, int, int] | None:
    """Turn a REBASE site string into (site, cut_top, cut_bottom).

    REBASE orients every recognition sequence so the cleavage site lies on
    its 3' side, and marks the top-strand cut with ``^``.  For an enzyme
    cutting within a symmetric site the bottom-strand cut is the mirror
    image, ``len(site) - cut_top``.  For an enzyme cutting outside its site
    the offsets are given explicitly as ``(n/m)`` measured from the 3' end.
    """
    spec = spec.strip().upper().replace(" ", "")
    if not spec or spec in {"?", "NONE"}:
        return None

    m = OUTSIDE.match(spec)
    if m:
        site, n, k = m.group(1), int(m.group(2)), int(m.group(3))
        return site, len(site) + n, len(site) + k

    m = INSIDE.match(spec)
    if m:
        left, right = m.group(1), m.group(2)
        site = left + right
        cut_top = len(left)
        return site, cut_top, len(site) - cut_top

    if re.fullmatch(r"[ACGTURYSWKMBDHVN]+", spec):
        return spec, -1, -1  # site known, cut position not specified
    return None


def read_bionet(path: pathlib.Path) -> dict[str, list[str]]:
    """Parse a ``link_bionet`` file from disk."""
    return read_bionet_text(path.read_text(errors="replace"))


def read_bionet_text(text: str) -> dict[str, list[str]]:
    """Parse the compact ``link_bionet`` format.

    Two details of the format matter and both were got wrong before:

    * A name may carry its prototype in parentheses --
      ``Acc65I (KpnI)   G^GTACC`` -- so the site is the *last* field, not
      the second.  Reading the second field turned 19 enzymes into
      "not found in the reference".

    * An enzyme cutting outside its recognition site is written as two
      lines, one per strand::

          Esp3I    CGTCTCN^
          Esp3I    ^NNNNNGAGACG

      Keyed by name, the second overwrote the first, leaving only the
      complementary-strand form.  That is why Esp3I and SapI appeared to
      disagree with a table that was in fact correct.  Both lines are kept
      so :func:`parse_entry` can combine them.
    """
    out: dict[str, list[str]] = {}
    for line in text.splitlines():
        line = line.rstrip()
        if not line or line.startswith(("#", "=", "-")) or line.startswith(" "):
            continue
        parts = line.split()
        # Identify a data line by its *site* field rather than by guessing
        # at the shape of the name.  The old name pattern required an "I",
        # which silently excluded every enzyme whose trailing Roman numeral
        # has none -- EcoRV being the one in our table.
        if (
            len(parts) >= 2
            and re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", parts[0])
            and SITE_FIELD.fullmatch(parts[-1])
        ):
            out.setdefault(parts[0], []).append(parts[-1])
    return out


def read_withrefm(path: pathlib.Path) -> dict[str, list[str]]:
    """Parse the ``withrefm`` record format (<1> name, <3> recognition site)."""
    out: dict[str, list[str]] = {}
    name = None
    for line in path.read_text(errors="replace").splitlines():
        if line.startswith("<1>"):
            name = line[3:].strip()
        elif line.startswith("<3>") and name:
            out.setdefault(name, []).append(line[3:].strip())
            name = None
    return out


def parse_entry(specs: list[str]) -> tuple[str, int, int] | None:
    """Resolve one enzyme's reference lines to (site, cut_top, cut_bottom).

    A single line in ``SITE(n/m)`` or ``A^CGT`` form is self-contained.  A
    Type IIS enzyme in bionet format needs its two strand lines combined:
    the line ending in ``^`` gives the recognition site and the top-strand
    cut, the line starting with ``^`` gives the bottom-strand cut as the
    number of spacer bases before the reverse-complemented site.
    """
    cleaned = [s.strip().upper().replace(" ", "") for s in specs if s.strip()]
    if not cleaned:
        return None

    # Explicit (n/m) notation is unambiguous wherever it appears.
    for spec in cleaned:
        if OUTSIDE.match(spec):
            return parse_site(spec)

    top = next((s for s in cleaned if s.endswith("^") and not s.startswith("^")), None)
    bottom = next((s for s in cleaned if s.startswith("^") and not s.endswith("^")), None)

    if top is not None and bottom is not None:
        # e.g. top="CGTCTCN^", bottom="^NNNNNGAGACG"
        top_body = top[:-1]
        cut_top = len(top_body)
        site = top_body.rstrip("N")
        spacer = len(bottom) - 1 - len(bottom[1:].lstrip("N"))
        cut_bottom = len(site) + spacer
        if not site:
            return None
        return site, cut_top, cut_bottom

    # Otherwise fall back to the first line that parses on its own.
    for spec in cleaned:
        parsed = parse_site(spec)
        if parsed is not None:
            return parsed
    return None


def compare(reference: dict[str, list[str]]) -> tuple[list[str], list[str], list[str]]:
    agree: list[str] = []
    disagree: list[str] = []
    missing: list[str] = []

    for name, enz in sorted(ENZYMES.items()):
        spec = reference.get(name)
        if spec is None:
            missing.append(name)
            continue
        parsed = parse_entry(spec)
        if parsed is None:
            missing.append(f"{name} (unparsable reference {spec!r})")
            continue
        site, cut_top, cut_bottom = parsed

        problems = []
        if site != enz.site.upper():
            problems.append(f"site {enz.site} != REBASE {site}")
        if cut_top >= 0:
            if (cut_top, cut_bottom) != (enz.cut_top, enz.cut_bottom):
                problems.append(
                    f"cuts {enz.cut_top}/{enz.cut_bottom} != "
                    f"REBASE {cut_top}/{cut_bottom}"
                )
        if problems:
            disagree.append(f"{name}: " + "; ".join(problems))
        else:
            agree.append(name)
    return agree, disagree, missing


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("rebase_file", type=pathlib.Path)
    ap.add_argument("--format", choices=("bionet", "withrefm"), default="bionet")
    args = ap.parse_args()

    if not args.rebase_file.exists():
        print(f"no such file: {args.rebase_file}", file=sys.stderr)
        return 2

    reader = read_bionet if args.format == "bionet" else read_withrefm
    reference = reader(args.rebase_file)
    if not reference:
        print("parsed no enzymes -- is this really a REBASE file in "
              f"{args.format} format?", file=sys.stderr)
        return 2
    print(f"reference holds {len(reference):,} enzymes")

    agree, disagree, missing = compare(reference)
    print(f"\nagree:    {len(agree)}")
    print(f"disagree: {len(disagree)}")
    print(f"missing:  {len(missing)}")

    if disagree:
        print("\nMISMATCHES -- fix plasmid/enzymes.py before shipping:")
        for line in disagree:
            print(f"  {line}")
    if missing:
        print("\nNot found in the reference (check the name or spelling):")
        for line in missing:
            print(f"  {line}")

    if not disagree and not missing:
        print("\nEvery entry matches. Set verified=True on the table.")
    return 1 if disagree else 0


if __name__ == "__main__":
    raise SystemExit(main())
