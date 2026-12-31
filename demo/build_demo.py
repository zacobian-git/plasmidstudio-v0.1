"""Build a synthetic demo construct and render its map.

IMPORTANT: the sequence here is generated, not a real plasmid.  It is shaped
like an IgG heavy-chain expression vector -- the element sizes and layout are
realistic and the restriction sites are placed deliberately -- but the bases
are filler.  Real vectors come in through GenBank import; inventing a
sequence and labelling it 'pcDNA3.1' would be worse than useless in lab
software, because someone would eventually design primers against it.
"""

from __future__ import annotations

import pathlib
import random
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from plasmid import DnaSeq, Feature, Record, digest, find_sites, unique_cutters
from plasmid import enzymes as E
from plasmid.digest import gel_bands, non_cutters
from plasmid.render import CircularMap

PANEL = ("EcoRI", "BamHI", "HindIII", "XhoI", "NheI", "NotI", "XbaI",
         "KpnI", "SacI", "PstI", "NcoI", "NdeI", "EcoRV", "SalI", "ApaI",
         "SmaI", "BglII", "SphI", "MluI", "AgeI", "AscI", "PacI", "SpeI")


def filler(n: int, seed: int, gc: float = 0.5) -> str:
    """Random filler with no site for any enzyme in PANEL."""
    rng = random.Random(seed)
    weights = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    seq = list(rng.choices("ATGC", weights=weights, k=n))
    sites = [E.get(name).site for name in PANEL]
    for _ in range(400):
        mol = DnaSeq("".join(seq))
        hits = sorted({h for s in sites for h, _ in mol.search(s, both_strands=True)})
        if not hits:
            return "".join(seq)
        for start in hits:
            i = min(start + 2, len(seq) - 1)
            seq[i] = rng.choice([b for b in "ACGT" if b != seq[i]])
    raise RuntimeError("could not build site-free filler")


def build() -> Record:
    parts: list[tuple[str, str]] = []           # (name, sequence)
    features: list[tuple[str, str, int, int]] = []  # (label, type, start, len)

    def add(name: str, seq: str) -> int:
        start = sum(len(s) for _, s in parts)
        parts.append((name, seq))
        return start

    # --- expression cassette -------------------------------------------
    p = add("CMV", filler(589, 1, gc=0.56))
    features.append(("CMV promoter", "promoter", p, 589))

    p = add("HindIII", E.get("HindIII").site)
    p = add("sig", filler(60, 2))
    features.append(("Ig kappa signal peptide", "sig_peptide", p, 60))

    p = add("NheI", E.get("NheI").site)
    heavy_start = p + 6
    p = add("VH", filler(363, 3))
    features.append(("VH domain", "CDS", p, 363))
    p = add("CH", filler(990, 4))
    features.append(("IgG1 CH1-CH2-CH3", "CDS", p, 990))
    heavy_len = sum(len(s) for name, s in parts if name in ("VH", "CH"))
    features.append(("heavy chain", "CDS", heavy_start, heavy_len))

    p = add("BamHI", E.get("BamHI").site)
    p = add("bGH", filler(225, 5))
    features.append(("bGH poly(A) signal", "polyA_signal", p, 225))

    p = add("EcoRI", E.get("EcoRI").site)
    p = add("spacer1", filler(180, 6))

    # --- selection and replication ---------------------------------------
    p = add("SV40", filler(340, 7, gc=0.45))
    features.append(("SV40 promoter/origin", "rep_origin", p, 340))
    p = add("NotI", E.get("NotI").site)
    p = add("NeoR", filler(795, 8))
    features.append(("NeoR/KanR", "CDS", p, 795))
    p = add("spacer2", filler(150, 9))
    p = add("XhoI", E.get("XhoI").site)

    p = add("AmpR_p", filler(105, 10, gc=0.42))
    features.append(("AmpR promoter", "promoter", p, 105))
    p = add("AmpR", filler(861, 11))
    features.append(("AmpR", "CDS", p, 861))
    p = add("spacer3", filler(120, 12))

    p = add("pUCori", filler(589, 13, gc=0.54))
    features.append(("ori (pUC)", "rep_origin", p, 589))
    p = add("spacer4", filler(95, 14))

    seq = "".join(s for _, s in parts)
    mol = DnaSeq(seq, circular=True, name="pKSAS-IgG1-HC")

    feats = []
    for label, ftype, start, length in features:
        # The AmpR and NeoR cassettes read on the minus strand, as in most
        # real vectors, so the map shows arrows in both directions.
        strand = -1 if label in ("AmpR", "NeoR/KanR", "AmpR promoter") else 1
        feats.append(Feature(start=start, end=(start + length) % len(mol),
                             strand=strand, type=ftype, label=label))

    # A primer binding site that deliberately spans the origin, to prove the
    # renderer and the engine both handle wrap-around annotations.
    feats.append(Feature(start=len(mol) - 14, end=8, strand=1,
                         type="primer_bind", label="seq-F"))

    return Record(mol, feats, description="synthetic IgG1 heavy-chain expression vector")


def main() -> None:
    rec = build()
    out_dir = pathlib.Path(__file__).resolve().parent
    print(rec)

    sites = unique_cutters(rec.seq)
    print(f"\nUnique cutters ({len(sites)}):")
    for s in sites:
        print(f"  {s.name:<9} at {s.label_position(rec.seq)+1:>5}  "
              f"{s.enzyme.end_type:<12} overhang {s.overhang_seq(rec.seq) or '--'}")

    print(f"\nNon-cutters: {', '.join(non_cutters(rec.seq)) or 'none'}")

    for combo in (["EcoRI"], ["EcoRI", "BamHI"], ["HindIII", "XhoI", "NotI"]):
        frags = digest(rec.seq, combo)
        bands = gel_bands(frags)
        shown = ", ".join(f"{size:,} bp" + (f" x{k}" if k > 1 else "")
                          for size, k in bands)
        print(f"\n{' + '.join(combo):<28} -> {len(frags)} fragments: {shown}")

    svg = CircularMap(rec).render(sites=sites)
    path = out_dir / "demo_map.svg"
    path.write_text(svg, encoding="utf-8")
    print(f"\nmap written: {path}  ({len(svg):,} bytes)")


if __name__ == "__main__":
    main()
