"""Generate plasmid/features_library.py from public GenBank records.

    python tools/build_feature_library.py              # rebuild the module
    python tools/build_feature_library.py --verify     # check what is shipped

Why this exists
---------------
The built-in library in plasmid/annotate.py holds only short, unambiguous
motifs.  Everything a plasmid map is actually labelled with -- AmpR, the
pUC origin, the CMV promoter, EGFP -- is 200 to 1,000 bases long, and
without those a pasted sequence annotates to almost nothing.

Where the sequences come from
-----------------------------
Each element is cut from a GenBank record at named coordinates, so every
base shipped can be traced to a public record and checked against it:
NCBI places no restrictions on the use or distribution of GenBank data.
A sequence typed in from memory or copied out of another program's
library would be neither traceable nor checkable, which for an element
that goes on to label somebody's construct is the thing that matters.

Each entry below names the record it is cut from and the span, as
0-based half-open coordinates on the record's plus strand, with -1 for
an element that reads on the minus strand.  ``--verify`` fetches every
span again and compares it with what is in the generated module, so a
wrong coordinate is a failing check rather than a wrong annotation on
somebody's map.

The elements, and their boundaries, are the ones that recur across
commercial vector collections; the sequence of each is then taken from
the public record rather than from any vector file.
"""

from __future__ import annotations

import argparse
import pathlib
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUTPUT = ROOT / "plasmid" / "features_library.py"
CACHE = ROOT / "build" / "genbank"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
#: NCBI asks automated clients to identify themselves. The project, not
#: the person running it: whose machine a build runs on is not NCBI's
#: business.
AGENT = "PlasmidStudio-build/1.0 (+https://github.com/zacobian-git/plasmidstudio-v0.1)"

#: What each record is, for the provenance line in the generated module.
RECORDS = {
    "L09137.2": "Cloning vector pUC19c",
    "J01749.1": "Cloning vector pBR322",
    "J01636.1": "E. coli lactose operon",
    "J01695.2": "E. coli rRNA operon rrnB",
    "J02400.1": "Simian virus 40",
    "J02448.1": "Bacteriophage f1",
    "J02459.1": "Escherichia phage lambda",
    "J04514.1": "Woodchuck hepatitis virus WHV8",
    "K01193.1": "Plasmid pJR225 hygromycin B phosphotransferase",
    "K03455.1": "Human immunodeficiency virus type 1 (HXB2)",
    "M57764.1": "Bovine growth hormone gene",
    "U02451.1": "Cloning vector pCMVbeta",
    "U13853.1": "Cloning vector pGEX-4T-1",
    "U55762.1": "Cloning vector pEGFP-N1",
    "V00618.1": "Transposon Tn5 neomycin/kanamycin resistance",
    "V00622.1": "Transposon Tn9 chloramphenicol acetyltransferase",
    "V01146.1": "Bacteriophage T7",
    "X17403.1": "Human cytomegalovirus strain AD169",
    "X52869.1": "Streptoalloteichus hindustanus ble gene",
    "D83710.1": "Aspergillus terreus blasticidin S deaminase",
    "AP001918.1": "E. coli K-12 plasmid F",
}

#: name, GenBank feature type, record, start, end, strand.
#: Coordinates are 0-based half-open on the record's plus strand.
ELEMENTS: list[tuple[str, str, str, int, int, int]] = [
    # --- replication origins ---------------------------------------
    ("ori", "rep_origin", "L09137.2", 866, 1455, -1),
    ("f1 ori", "rep_origin", "U55762.1", 1648, 2104, -1),
    ("SV40 ori", "rep_origin", "U55762.1", 2444, 2580, 1),
    # --- resistance markers and their promoters ---------------------
    ("AmpR", "CDS", "L09137.2", 1625, 2486, -1),
    ("AmpR promoter", "promoter", "J01749.1", 4153, 4258, -1),
    ("CmR", "CDS", "V00622.1", 243, 903, 1),
    ("cat promoter", "promoter", "V00622.1", 140, 243, 1),
    ("NeoR/KanR", "CDS", "V00618.1", 150, 945, 1),
    ("HygR", "CDS", "K01193.1", 213, 1236, 1),
    ("BleoR", "CDS", "X52869.1", 2, 377, 1),
    ("BSD", "CDS", "D83710.1", 43, 442, 1),
    # --- bacterial regulation ---------------------------------------
    ("lacI", "CDS", "U13853.1", 3317, 4400, 1),
    ("lacI promoter", "promoter", "J01636.1", 0, 78, 1),
    ("lac promoter", "promoter", "J01636.1", 1209, 1240, 1),
    ("rrnB T1 terminator", "terminator", "J01695.2", 6365, 6452, -1),
    ("rrnB T2 terminator", "terminator", "J01695.2", 6543, 6571, -1),
    ("rop", "CDS", "J01749.1", 1914, 2106, 1),
    # --- mammalian expression ---------------------------------------
    ("CMV enhancer", "enhancer", "X17403.1", 173948, 174328, -1),
    ("CMV promoter", "promoter", "U02451.1", 330, 534, 1),
    ("SV40 promoter", "promoter", "U55762.1", 2264, 2594, 1),
    ("SV40 poly(A) signal", "polyA_signal", "J02400.1", 2546, 2668, -1),
    ("bGH poly(A) signal", "polyA_signal", "M57764.1", 2325, 2550, 1),
    # --- lentiviral -------------------------------------------------
    ("5' LTR (truncated)", "LTR", "K03455.1", 453, 634, 1),
    ("HIV-1 psi", "misc_feature", "K03455.1", 680, 806, 1),
    ("RRE", "misc_feature", "K03455.1", 7768, 8002, 1),
    ("cPPT/CTS", "misc_feature", "K03455.1", 4780, 4898, 1),
    ("WPRE", "misc_feature", "J04514.1", 1092, 1681, 1),
    # --- coding elements and tags -----------------------------------
    ("EGFP", "CDS", "U55762.1", 678, 1398, 1),
    ("GST", "CDS", "U13853.1", 257, 911, 1),
    ("ccdB", "CDS", "AP001918.1", 46559, 46865, 1),
    ("T7 tag (gene 10 leader)", "CDS", "V01146.1", 22966, 22999, 1),
    # --- recombination ----------------------------------------------
    # Gateway's attR, attL and attB sites are engineered from this one
    # and are matched against it rather than shipped separately.
    ("attP (lambda)", "protein_bind", "J02459.1", 27585, 27817, -1),
]

COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn",
                           "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


def reverse_complement(bases: str) -> str:
    return bases.translate(COMPLEMENT)[::-1]


def fetch(accession: str, start: int, end: int) -> str:
    """One span of one record, from NCBI, cached on disk.

    The span rather than the record: the cytomegalovirus genome is
    479 kB to cut 380 bases out of, and a build that downloads a
    megabyte to write eleven kilobytes is a build nobody reruns.
    """
    CACHE.mkdir(parents=True, exist_ok=True)
    cached = CACHE / f"{accession}_{start}_{end}.txt"
    if cached.is_file():
        return cached.read_text(encoding="utf-8").strip()

    query = urllib.parse.urlencode({
        "db": "nuccore", "id": accession, "rettype": "fasta",
        "retmode": "text", "seq_start": start + 1, "seq_stop": end,
    })
    request = urllib.request.Request(f"{EFETCH}?{query}",
                                     headers={"User-Agent": AGENT})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=60) as reply:
                text = reply.read().decode("utf-8")
            break
        except (urllib.error.URLError, TimeoutError) as exc:
            if attempt == 3:
                raise SystemExit(f"could not fetch {accession}: {exc}")
            time.sleep(2 * (attempt + 1))

    lines = [ln.strip() for ln in text.splitlines() if ln and ln[0] != ">"]
    bases = "".join(lines).upper()
    if len(bases) != end - start:
        raise SystemExit(f"{accession} {start}..{end}: asked for "
                         f"{end - start} bases and got {len(bases)}")
    cached.write_text(bases, encoding="utf-8")
    # NCBI asks for no more than three requests a second without a key.
    time.sleep(0.4)
    return bases


def collect() -> list[tuple[str, str, str, int, int, int, str]]:
    out = []
    for name, kind, accession, start, end, strand in ELEMENTS:
        bases = fetch(accession, start, end)
        if strand < 0:
            bases = reverse_complement(bases)
        if set(bases) - set("ACGT"):
            raise SystemExit(f"{name}: {accession} {start}..{end} is not "
                             f"plain ACGT")
        out.append((name, kind, accession, start, end, strand, bases))
    return out


def render(entries) -> str:
    lines = [
        '"""Feature library cut from public GenBank records -- DO NOT EDIT.',
        "",
        "Generated by tools/build_feature_library.py.  Every entry names the",
        "record it came from and the span, so it can be checked:",
        "",
        "    python tools/build_feature_library.py --verify",
        "",
        "These are the long elements a plasmid map is labelled with.  The",
        "short motifs and the peptide-matched tags are in annotate.py; this",
        "file is the half that has to come from somewhere real.",
        "",
        "NCBI places no restrictions on the use or distribution of GenBank",
        "data.  The records used:",
        "",
    ]
    used = sorted({e[2] for e in entries})
    lines += [f"  {acc:12} {RECORDS.get(acc, '')}" for acc in used]
    lines += [
        '"""',
        "",
        "from __future__ import annotations",
        "",
        "from .annotate import KnownFeature",
        "",
        "#: Where each entry was cut from: name -> (accession, start, end,",
        "#: strand), 0-based half-open on the record's plus strand.",
        "SOURCES: dict[str, tuple[str, int, int, int]] = {",
    ]
    for name, _kind, acc, start, end, strand, _bases in entries:
        lines.append(f'    "{name}": ("{acc}", {start}, {end}, {strand}),')
    lines += [
        "}",
        "",
        "#: The records the spans above are cut from.",
        "RECORDS: dict[str, str] = {",
    ]
    for acc in used:
        lines.append(f'    "{acc}": "{RECORDS.get(acc, "")}",')
    lines += [
        "}",
        "",
        "LIBRARY: list[KnownFeature] = [",
    ]
    for name, kind, acc, start, end, strand, bases in entries:
        lines.append(f'    KnownFeature(')
        lines.append(f'        "{name}", "{bases}",')
        lines.append(f'        "{kind}", note="{acc}:{start + 1}-{end}'
                     f'{"" if strand > 0 else " (minus strand)"}",')
        lines.append(f'    ),')
    lines += ["]", ""]
    return "\n".join(lines)


def verify(entries) -> int:
    """Compare what is shipped with what the records say today."""
    from plasmid import features_library

    shipped = {k.name: k.sequence for k in features_library.LIBRARY}
    bad = 0
    for name, _kind, acc, start, end, strand, bases in entries:
        here = shipped.get(name)
        if here is None:
            print(f"MISSING  {name}")
            bad += 1
        elif here != bases:
            print(f"DIFFERS  {name}  ({acc} {start}..{end})")
            bad += 1
    for name in sorted(set(shipped) - {e[0] for e in entries}):
        print(f"EXTRA    {name}: shipped but not in ELEMENTS")
        bad += 1
    print(f"{len(entries) - bad} of {len(entries)} agree with NCBI")
    return 1 if bad else 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--verify", action="store_true",
                        help="check the shipped module instead of writing it")
    args = parser.parse_args(argv)

    entries = collect()
    if args.verify:
        return verify(entries)
    OUTPUT.write_text(render(entries), encoding="utf-8", newline="\n")
    total = sum(len(e[6]) for e in entries)
    print(f"{OUTPUT.relative_to(ROOT)}: {len(entries)} elements, {total} bp")
    return 0


if __name__ == "__main__":
    sys.exit(main())
