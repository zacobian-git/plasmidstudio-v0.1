#!/usr/bin/env python3
"""Turn NEB's buffer performance chart into plasmid/neb_chart.py.

The chart is an HTML table on neb.com. It is the only source this
program has for how well an enzyme works in a buffer that is not its
recommended one, which is the number a double digest turns on, and for
incubation temperature and heat inactivation. REBASE carries none of
the three.

Three things in the table are easy to read wrongly, and all three
change what someone would do at the bench:

"<10" is not 10. Rounding it up turns an unusable buffer into a poor
one, and the whole point of the column is to rule buffers out.

"*" after a percentage means the enzyme may show star activity IN
THAT BUFFER. An enzyme can read 75% and still be the wrong choice.
Dropping the asterisk to get a clean integer throws away the warning
and keeps the number that makes the buffer look fine.

The Dam, Dcm and CpG columns are images, not text. A parser that
reads cell text sees three empty cells and silently records an enzyme
as having no methylation data at all. The verdict is in the SVG's
filename, and the "overlapping" variants are conditional on sequence
context -- a different claim from the plain ones.

Usage:
    python3 tools/build_neb_chart.py page.html -o plasmid/neb_chart.py

page.html is the chart page saved from a browser. NEB serves it behind
a bot check, so it cannot be fetched from here; save it by hand.
"""

from __future__ import annotations

import argparse
import pathlib
import re
import sys
from html.parser import HTMLParser

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent))

from plasmid.neb import BUFFERS, NOTES, VERDICTS  # noqa: E402

#: The columns, by position, in a 16-cell data row.
NAME, ICONS, SITE, SUPPLIED = 0, 1, 2, 3
ACTIVITY = (4, 5, 6, 7)
HEAT, TEMP, DILUENT = 8, 9, 10
METHYLATION = (("Dam", 11), ("Dcm", 12), ("CpG", 13))
SUBSTRATE, NOTES_CELL = 14, 15
WIDTH = 16


class Chart(HTMLParser):
    """Rows of (text, [image sources]), so icon-only cells survive."""

    def __init__(self) -> None:
        super().__init__()
        self.rows: list[list[tuple[str, list[str]]]] = []
        self.row: list | None = None
        self.text: list[str] | None = None
        self.imgs: list[str] | None = None

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self.row = []
        elif tag in ("td", "th") and self.row is not None:
            self.text, self.imgs = [], []
        elif tag == "img" and self.imgs is not None:
            self.imgs.append(dict(attrs).get("src", ""))

    def handle_endtag(self, tag):
        if tag in ("td", "th") and self.text is not None:
            self.row.append((" ".join("".join(self.text).split()),
                             self.imgs or []))
            self.text = self.imgs = None
        elif tag == "tr" and self.row is not None:
            if self.row:
                self.rows.append(self.row)
            self.row = None

    def handle_data(self, data):
        if self.text is not None:
            self.text.append(data)


def read_name(cell: str) -> tuple[str, bool]:
    """The enzyme's name, and whether an HF version exists.

    The chart writes the name with two markers glued on. "EcoRI §"
    means an HF version is available -- a footnote about a different
    product, not part of this one's name, and left in place it makes
    every lookup miss. "EcoRI-HF®" is that other product, and stays a
    separate row, because an HF enzyme is engineered to behave
    differently in exactly the ways this chart is about.
    """
    hf_available = "\u00a7" in cell
    name = cell.replace("\u00a7", "")
    for mark in ("\u00ae", "\u2122"):
        name = name.replace(mark, "")
    return " ".join(name.split()), hf_available


def read_activity(token: str, buffer: str) -> dict[str, object] | None:
    """One cell of the percent columns.

    Every marker is kept. See the module docstring for why "<" and
    "*" are not allowed to collapse into the number.
    """
    token = token.strip()
    if not token:
        return None
    below = token.startswith("<")
    star = "*" in token
    alternative = "+" in token
    digits = re.sub(r"[^0-9]", "", token)
    if not digits:
        return None
    return {"buffer": buffer, "percent": int(digits), "below": below,
            "star": star, "alternative": alternative}


def read_verdict(images: list[str]) -> str:
    for src in images:
        found = re.search(r"re_performance_([a-z_]+)\.svg", src)
        if found and found.group(1) in VERDICTS:
            return VERDICTS[found.group(1)]
    return ""


def read_heat(token: str) -> int | None:
    """None means the chart said "No": it cannot be heat inactivated.

    That is a fact about the enzyme, not an absent value, so the
    caller has to be able to tell it from "we do not know".
    """
    digits = re.sub(r"[^0-9]", "", token)
    return int(digits) if digits else None


def read_chart(html: str) -> dict[str, dict[str, object]]:
    parser = Chart()
    parser.feed(html)
    out: dict[str, dict[str, object]] = {}
    for row in parser.rows:
        if len(row) != WIDTH:
            continue  # header and legend rows
        name, hf_available = read_name(row[NAME][0])
        if not name or name == "Enzyme":
            continue
        activity = [read_activity(row[i][0], buffer)
                    for i, buffer in zip(ACTIVITY, BUFFERS)]
        methylation = [(system, read_verdict(row[i][1]))
                       for system, i in METHYLATION]
        notes = [part.strip() for part in row[NOTES_CELL][0].split(",")
                 if part.strip() in NOTES]
        out[name] = {
            "hf_available": hf_available,
            "site": row[SITE][0],
            "supplied": row[SUPPLIED][0].replace("\u2122", ""),
            "activity": [a for a in activity if a],
            "heat_inactivation": read_heat(row[HEAT][0]),
            "incubation_c": int(re.sub(r"[^0-9]", "", row[TEMP][0]) or 37),
            "diluent": row[DILUENT][0],
            "methylation": [(s, v) for s, v in methylation if v],
            "unit_substrate": row[SUBSTRATE][0],
            "notes": notes,
        }
    return out


def render(chart: dict[str, dict[str, object]]) -> str:
    out = [
        '"""NEB buffer performance chart -- DO NOT EDIT.',
        "",
        "Generated by tools/build_neb_chart.py from the chart page at",
        "neb.com. Regenerate by saving that page and running:",
        "",
        "    python3 tools/build_neb_chart.py page.html \\",
        "        -o plasmid/neb_chart.py",
        "",
        "This is New England Biolabs' measurement of their own enzymes",
        "in their own four buffers. It does not transfer to the same",
        "enzyme bought from another company, and the other thirteen",
        "suppliers in this program have their own buffers. NEB states",
        "the values are approximate.",
        "",
        "Chart and data: New England Biolabs, https://www.neb.com",
        '"""',
        "",
        "from .neb import Activity, NebEntry",
        "",
        "CHART = {",
    ]
    for name in sorted(chart, key=str.lower):
        row = chart[name]
        out.append(f'    "{name}": NebEntry(')
        out.append(f'        "{name}", "{row["site"]}", '
                   f'"{row["supplied"]}",')
        if row["activity"]:
            out.append("        activity=(")
            for a in row["activity"]:
                flags = "".join(
                    f", {key}=True" for key in ("below", "star", "alternative")
                    if a[key])
                out.append(f'            Activity("{a["buffer"]}", '
                           f'{a["percent"]}{flags}),')
            out.append("        ),")
        if row["hf_available"]:
            out.append("        hf_available=True,")
        out.append(f'        heat_inactivation={row["heat_inactivation"]!r},')
        out.append(f'        incubation_c={row["incubation_c"]},')
        if row["diluent"]:
            out.append(f'        diluent="{row["diluent"]}",')
        if row["methylation"]:
            inner = ", ".join(f'("{s}", "{v}")' for s, v in row["methylation"])
            out.append(f"        methylation=({inner}),")
        if row["unit_substrate"]:
            out.append(f'        unit_substrate="{row["unit_substrate"]}",')
        if row["notes"]:
            inner = ", ".join(f'"{n}"' for n in row["notes"])
            comma = "," if len(row["notes"]) == 1 else ""
            out.append(f"        notes=({inner}{comma}),")
        out.append("    ),")
    out.append("}")
    out.append("")
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("page", type=pathlib.Path,
                    help="the chart page, saved from a browser")
    ap.add_argument("-o", "--output", type=pathlib.Path,
                    default=pathlib.Path("plasmid/neb_chart.py"))
    ap.add_argument("-q", "--quiet", action="store_true")
    args = ap.parse_args()

    chart = read_chart(args.page.read_text(errors="replace"))
    if not chart:
        print(f"{args.page}: no 16-column rows found -- is this the "
              f"NEBuffer performance chart page?", file=sys.stderr)
        return 2

    args.output.write_text(render(chart), encoding="utf-8")
    if not args.quiet:
        starred = sum(1 for r in chart.values()
                      for a in r["activity"] if a["star"])
        print(f"enzymes:                  {len(chart):,}")
        print(f"cut in rCutSmart at 100%: "
              f"{sum(1 for r in chart.values() for a in r['activity'] if a['buffer'] == 'rCutSmart Buffer' and a['percent'] == 100):,}")
        print(f"buffer/enzyme pairs with a star warning: {starred:,}")
        print(f"cannot be heat inactivated: "
              f"{sum(1 for r in chart.values() if r['heat_inactivation'] is None):,}")
        print(f"\nwrote {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
