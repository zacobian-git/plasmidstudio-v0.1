"""JSON views over the engine.

This module turns engine objects into plain dictionaries.  It holds no
HTTP concerns and no state beyond the open record, so every function here
is directly testable without starting a server.
"""

from __future__ import annotations

from typing import Any

from plasmid import (
    DnaSeq,
    Feature,
    Record,
    digest,
    find_sites,
    non_cutters,
    reverse_complement,
    translate,
    unique_cutters,
)
from plasmid.digest import gel_band_groups
from plasmid.enzymes import (
    ENZYMES,
    GOLDEN_GATE,
    VALIDATED_AGAINST,
    all_enzymes,
    common_set,
    expanded_source,
    get as get_enzyme,
    nonredundant,
    unverified,
)
from plasmid import __version__
from plasmid import ladders
from plasmid import neb
from plasmid import primers
from plasmid.features import FEATURE_STYLES
from plasmid.render import CircularMap, LinearMap, STYLE_COLORS, feature_colors


#: Types offered when retyping a feature: the INSDC keys the renderer
#: knows how to colour, each with the words a biologist would use for it.
FEATURE_TYPES: list[dict[str, str]] = [
    {"type": t, "style": FEATURE_STYLES.get(t, "misc"), "label": words}
    for t, words in (
        ("CDS", "CDS — coding sequence"),
        ("gene", "gene"),
        ("promoter", "promoter"),
        ("terminator", "terminator"),
        ("RBS", "RBS — ribosome binding site"),
        ("enhancer", "enhancer"),
        ("polyA_signal", "polyA signal"),
        ("rep_origin", "origin of replication"),
        ("oriT", "oriT — origin of transfer"),
        ("protein_bind", "protein binding site"),
        ("primer_bind", "primer binding site"),
        ("sig_peptide", "signal peptide"),
        ("LTR", "LTR — long terminal repeat"),
        ("intron", "intron"),
        ("misc_RNA", "RNA"),
        ("ncRNA", "non-coding RNA"),
        ("tRNA", "tRNA"),
        ("rRNA", "rRNA"),
        ("repeat_region", "repeat region"),
        ("mobile_element", "mobile element"),
        ("misc_feature", "other"),
    )
]


def feature_json(record: Record, index: int, feature: Feature) -> dict[str, Any]:
    wraps = feature.wraps(record.seq)
    fill, ink = feature_colors(feature)
    data: dict[str, Any] = {
        "index": index,
        "label": feature.display_label,
        "type": feature.type,
        "style": feature.style,
        "start": feature.start,
        "end": feature.end,
        "display_start": feature.start + 1,
        "display_end": feature.end,
        "strand": feature.strand,
        "length": feature.length(record.seq),
        "wraps_origin": wraps,
        # The renderer's own choice, for views that are not drawn by it.
        "color": fill,
        "ink": ink,
        "qualifiers": {k: list(v) for k, v in feature.qualifiers.items()},
    }
    if feature.type == "CDS":
        protein = feature.translation(record.seq)
        if protein:
            data["translation"] = protein
    return data


def about_json(record: Record | None = None, source_name: str = "") -> dict[str, Any]:
    """What the About box shows: provenance, not marketing.

    The enzyme-table state is read from what the startup check last
    wrote, not re-checked here.  Opening About must not make a network
    request, and a dialog that quietly took a second to appear because it
    was talking to NEB would be a poor trade for fresher numbers.
    """
    import platform

    from .rebase_check import last_result
    from .update_check import last_result as last_release

    state = last_result()
    return {
        "name": "PlasmidStudio",
        "version": __version__,
        "python": platform.python_version(),
        "platform": platform.system(),
        "dependencies": "none for the engine; pywebview for the window",
        "features": _feature_library_json(),
        "enzymes": {
            "total": len(ENZYMES),
            "unverified": len(unverified()),
            "validated_against": VALIDATED_AGAINST,
        },
        "rebase": {
            "version": state.get("version"),
            "released": state.get("released"),
            "agree": state.get("agree"),
            "disagree": state.get("disagree"),
            "missing": state.get("missing"),
            "ok": state.get("ok"),
            "last_validated": state.get("last_validated"),
            "last_checked": state.get("last_checked"),
        },
        "open": None if record is None else {
            "name": record.name,
            "source": source_name,
            "length": len(record.seq),
            "circular": record.seq.circular,
            "features": len(record.shown_features()),
        },
        # What the last release check found.  Read from its state file,
        # like the REBASE numbers above and for the same reason:
        # opening About must not wait on somebody else's server.
        "update": last_release(),
        "citation": (
            "Roberts RJ, Vincze T, Posfai J, Macelis D. REBASE -- a database "
            "for DNA restriction and modification: enzymes, genes and genomes. "
            "http://rebase.neb.com"
        ),
    }


def feature_sequence_json(record: Record, index: int) -> dict[str, Any]:
    """One feature's own sequence, ready to read or copy.

    Extraction goes through ``Feature.extract`` rather than slicing the
    record here: a feature that spans the origin is two slices, and one on
    the minus strand means nothing until it has been reverse-complemented.
    Keeping that in the engine is the whole reason the browser does no
    biology -- a second implementation in JavaScript would drift, and the
    way it would drift is silently wrong sequence that still looks like DNA.

    ``bases`` is always the feature as read in its own direction, which is
    what you would order or BLAST.  ``top_strand`` is the same span as the
    record stores it; for a minus-strand feature the two differ, and which
    one is on screen is not a detail.
    """
    feature = record.features[record.feature_at(index)]
    data = feature_json(record, index, feature)
    bases = feature.extract(record.seq)
    data["bases"] = bases
    data["top_strand"] = record.seq.subseq(feature.start, feature.end)
    data["gc_fraction"] = round(DnaSeq(bases).gc_fraction, 4)
    # What the editing half of the dialog needs: the colour as stored
    # (None means "whatever this type is drawn in"), the types on offer,
    # and the shade each one would give, so the menu shows its effect.
    data["stored_color"] = feature.color
    data["molecule_length"] = len(record.seq)
    data["types"] = [{**t, "color": STYLE_COLORS.get(t["style"], STYLE_COLORS["misc"])}
                     for t in FEATURE_TYPES]
    data["note"] = (feature.qualifiers.get("note") or [""])[0]
    if feature.type == "CDS":
        # A CDS whose length is not a multiple of three cannot translate
        # cleanly, and the reader should be told rather than left to count.
        data["codon_complete"] = len(bases) % 3 == 0
    return data


def record_json(record: Record) -> dict[str, Any]:
    seq = record.seq
    return {
        "name": record.name,
        "description": record.description,
        "accession": record.accession,
        "length": len(seq),
        "circular": seq.circular,
        "gc_fraction": round(seq.gc_fraction, 4),
        "metadata": dict(record.metadata),
        "features": [
            feature_json(record, i, f)
            for i, f in enumerate(record.shown_features())
        ],
    }


def site_json(record: Record, site, verdict=None) -> dict[str, Any]:
    out = {
        "name": site.name,
        "position": site.label_position(record.seq),
        "display_position": site.label_position(record.seq) + 1,
        "strand": site.strand,
        "top_cut": site.top_cut,
        "bottom_cut": site.bottom_cut,
        "overhang": site.overhang_seq(record.seq),
        "end_type": site.enzyme.end_type,
        "verified": site.enzyme.verified,
    }
    if verdict is not None:
        # Spelled out rather than left as a bare flag: the page has to be
        # able to say *why* a site it is showing will not be cut, and
        # "blocked" on its own does not answer that.
        out["methylation"] = {
            "status": verdict.status,
            "cuts": verdict.cuts,
            "system": verdict.system,
            "reason": verdict.reason,
            "context": verdict.context,
        }
    return out


def _resolve(names: list[str] | None):
    """Turn a list of enzyme names into Enzyme objects, ignoring unknowns."""
    if not names:
        return common_set()
    # "*" means the whole table.  Spelled as a name rather than a separate
    # parameter so that one code path resolves every request, and so the
    # expensive case is something a caller asks for explicitly: scanning
    # all 652 costs 80 ms against 0.7 ms for the common set, and the common
    # set is what every map redraw uses.
    if "*" in names:
        return sorted(all_enzymes().values(), key=lambda e: e.name.lower())
    out = []
    for name in names:
        try:
            out.append(get_enzyme(name))
        except KeyError:
            continue
    return out


def sites_json(record: Record, names: list[str] | None = None,
               dna_source: str | None = None) -> dict[str, Any]:
    """Every site for the chosen enzymes, with what methylation does to it.

    Both lists are reported.  ``sites`` is every sequence match, each
    carrying its verdict, because a site that will not cut still has to be
    shown and explained.  ``unique`` is the enzymes that cut exactly once
    *in practice*, which is the list a person picks a cloning site from.
    """
    from plasmid import methylation as meth

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    sites = find_sites(record.seq, enzymes)
    verdicts = meth.survey(record.seq, sites, src)
    uniques = meth.effective_unique_cutters(record.seq, sites, src)
    by_id = {id(s): v for s, v in zip(sites, verdicts)}
    return {
        "sites": [site_json(record, s, v) for s, v in zip(sites, verdicts)],
        "unique": [site_json(record, s, by_id[id(s)]) for s in uniques],
        # non_cutters already returns names.  Counted against the real
        # cuts, so an enzyme every one of whose sites is methylated is
        # correctly offered as somewhere there is room to clone.
        "non_cutters": non_cutters(record.seq, enzymes, src.key),
        "methylation": meth.summary(record.seq, sites, src),
    }


def methylation_sources_json() -> dict[str, Any]:
    """The provenances a person can choose between, and what each implies."""
    from plasmid import methylation as meth

    return {
        "default": meth.DEFAULT_SOURCE,
        "sources": [
            {
                "key": s.key,
                "label": s.label,
                "note": s.note,
                "systems": list(s.systems),
            }
            for s in meth.SOURCES
        ],
        "systems": [
            {
                "name": m.name,
                "site": m.site,
                "base": m.base,
                "note": m.note,
            }
            for m in meth.SYSTEMS.values()
        ],
    }


def digest_json(record: Record, names: list[str],
                dna_source: str | None = None) -> dict[str, Any]:
    """The fragments a digest really produces.

    Methylation is applied, so the bands match the gel rather than the
    sequence: a blocked site makes no cut, and the two fragments it would
    have separated come off as one.
    """
    from plasmid import methylation as meth

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    all_sites = find_sites(record.seq, enzymes)
    fragments = digest(record.seq, enzymes, src.key)
    return {
        "enzymes": [e.name for e in enzymes],
        "uncut": not fragments,
        "methylation": meth.summary(record.seq, all_sites, src),
        "fragments": [
            {
                "start": f.start,
                "end": f.end,
                "length": f.length,
                "left_enzyme": f.left_enzyme,
                "right_enzyme": f.right_enzyme,
                "wraps_origin": f.wraps_origin,
            }
            for f in fragments
        ],
        # Gel order: a lane runs largest at the top.
        "bands": sorted((f.length for f in fragments), reverse=True),
    }


def workbench_json(record: Record, names: list[str],
                   dna_source: str | None = None) -> dict[str, Any]:
    """Everything the digest workspace shows, in one call.

    One call rather than five, because the pieces have to agree. The
    gel, the fragment list, the ladder and the map highlight are four
    views of a single digest; fetching them separately lets the user
    see a gel from one pair of enzymes beside a map from another while
    the requests land.

    Any number of enzymes. The engine never cared; it was the two
    dropdowns in front of it that made this a double digest, and a
    separate table elsewhere for everything else.

    Methylation is applied, as it is for any digest here.

    The buffer advice follows the count: one enzyme gets the buffer
    it is supplied with and its incubation, two get the harder answer
    of whether one buffer runs both. Three or more get none -- there
    is no such recommendation to give, and inventing one would be
    worse than silence.
    """
    from plasmid import methylation as meth

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    # With the source applied, so the bands match the gel rather than
    # the sequence: a blocked site makes no cut, and the two fragments
    # it would have separated come off as one. A digest view that
    # ignored this would predict bands the gel does not show.
    fragments = digest(record.seq, enzymes, src.key)
    sizes = [f.length for f in fragments]
    marker = ladders.best_for(sizes)
    # Cuts, not sites: two enzymes can cut the same bond, and a site the
    # host has methylated is not a cut at all. One enzyme cutting four
    # times is the thing a single digest is usually asked about, and
    # "4 fragments" does not say it on a circle, where it is also 4.
    cutting = find_sites(record.seq, enzymes, src.key)
    n = len(record.seq)
    cuts = {s.top_cut % n if record.seq.circular else s.top_cut
            for s in cutting}

    return {
        "molecule": {
            "name": record.seq.name,
            "length": len(record.seq),
            "circular": record.seq.circular,
        },
        "enzymes": [e.name for e in enzymes],
        "uncut": not fragments,
        "fragments": [
            {
                "start": f.start,
                "end": f.end,
                "length": f.length,
                "left_enzyme": f.left_enzyme,
                "right_enzyme": f.right_enzyme,
                "wraps_origin": f.wraps_origin,
            }
            for f in fragments
        ],
        "bands": sorted(sizes, reverse=True),
        # What the gel can actually tell apart: fragments within 2% of
        # each other run as one brighter band. Reporting them as two
        # distinguishable bands promises a gel nobody will see.
        # "lengths" so a fragment row can find the band it runs in:
        # a co-migrating pair is drawn at their mean, which is not
        # either of their lengths.
        "gel": [{"size": round(sum(g) / len(g)),
                 "fragments": len(g),
                 "lengths": g}
                for g in gel_band_groups(fragments)],
        "cuts": len(cuts),
        "methylation": meth.summary(
            record.seq, find_sites(record.seq, enzymes), src),
        # One cut in a circle opens it rather than dividing it. That
        # is usually the whole point of a single digest -- checking a
        # plasmid's size, or opening it at one site -- and "1
        # fragment" does not say it.
        "linearised": record.seq.circular and len(fragments) == 1,
        # The ones cutting exactly once. They are what you navigate a
        # plasmid by, and they were the one thing the old standalone
        # digest table said that this call did not.
        "unique": [site.name for site in unique_cutters(record.seq, enzymes)],
        "ladder": {
            "name": marker.name,
            "bands": list(marker.bands),
            "note": marker.note,
            "why": ladders.why(marker, sizes),
            "choices": [
                {"name": l.name, "bands": list(l.bands), "note": l.note}
                for l in ladders.LADDERS
            ],
        },
        # One enzyme has a buffer question of its own -- which buffer,
        # at what temperature, and can it be heat killed. Two have the
        # harder one: whether a single buffer runs both. Neither
        # answer fits the other's shape, so each says which it is.
        "conditions": (
            single_digest_json(names[0]) if len(names) == 1
            else double_digest_json(names[0], names[1]) if len(names) == 2
            else None),
    }


#: How much double-stranded sequence to show either side of an
#: overhang. Enough to read as DNA, short enough to stay on one line.
STICKY_FLANK = 6


def _sticky(fragment, end, side: str) -> dict[str, Any]:
    """What to draw for one end of a cut piece.

    A sticky end is a stagger between the two strands, and which
    strand sticks out is the whole point: two 5' ends anneal, a 5'
    and a 3' do not, however identical the letters look written out
    in one line.

    The convention, which the digest confirms: a 5' overhang leaves
    the TOP strand protruding at a piece's left end and the BOTTOM
    strand at its right; a 3' overhang does the opposite. The
    protruding bases belong to this piece's own sequence at the end
    where its top strand runs on, and to the neighbouring piece at
    the other, which is why they are given rather than sliced off
    the sequence by the page.
    """
    if end.is_blunt:
        return {"strand": "", "overhang": "", "flank": "", "kind": "blunt"}
    top_out = (end.kind == "5'") == (side == "left")
    seq = fragment.seq
    n = len(end.overhang)
    if side == "left":
        flank = seq[n:n + STICKY_FLANK] if top_out else seq[:STICKY_FLANK]
    else:
        flank = seq[-(n + STICKY_FLANK):-n] if top_out else seq[-STICKY_FLANK:]
    return {
        "strand": "top" if top_out else "bottom",
        "overhang": end.overhang,
        "flank": flank,
        "kind": end.kind,
    }


def _fragment_summary(fragment, index: int) -> dict[str, Any]:
    span = fragment.origin
    return {
        "index": index,
        "name": fragment.name,
        "length": len(fragment),
        # Where it was in the molecule it came from, 1-based, so one
        # piece of a digest can be told from another by more than
        # its size.
        "from": None if span is None else span[0] + 1,
        "to": None if span is None else span[1],
        # display_label, not label: a GenBank file usually leaves the
        # label field empty and names the feature in /gene or /product.
        "features": sorted({f.display_label for f in fragment.features}),
        "left": {"overhang": fragment.left.overhang,
                 "kind": fragment.left.kind,
                 "enzyme": fragment.left.enzyme,
                 "label": str(fragment.left),
                 "sticky": _sticky(fragment, fragment.left, "left")},
        "right": {"overhang": fragment.right.overhang,
                  "kind": fragment.right.kind,
                  "enzyme": fragment.right.enzyme,
                  "label": str(fragment.right),
                  "sticky": _sticky(fragment, fragment.right, "right")},
    }


def _digest_tips(names: list[str], circular: bool, absent: list[str],
                 side: str = "vector") -> list[dict[str, Any]]:
    """What to do at the bench with the enzymes just chosen.

    The window asks for two enzymes and the chart that says whether
    two enzymes can share a tube is already here. Not asking it left
    a person to pick a pair, walk to a product, and go to the bench
    without knowing the buffer -- or with a pair that cannot be
    double digested at all.

    Advice, not findings: it goes in a box of its own so it is never
    mistaken for something measured off this molecule.
    """
    # Nothing to advise about a digest that is not happening: the
    # window is already saying which enzyme has no site, and bench
    # advice next to that reads as though it did.
    if absent or not names:
        return []

    tips: list[dict[str, Any]] = []
    usable = list(names)

    if len(usable) == 2:
        d = double_digest_json(usable[0], usable[1])
        if d.get("answerable"):
            temp = d["temperature"]
            if d["recommended"] and temp["agree"]:
                tips.append({
                    "kind": "buffer",
                    "head": f"Cut both in {d['recommended']}",
                    "text": (f"{usable[0]} and {usable[1]} both work in "
                             f"{d['recommended']} at {temp['first']}, so "
                             f"this is one reaction in one tube."),
                })
            elif d["recommended"]:
                tips.append({
                    "kind": "buffer",
                    "head": f"{d['recommended']}, but not in one tube",
                    "text": temp["note"],
                })
            else:
                tips.append({
                    "kind": "buffer",
                    "head": "No shared buffer",
                    "text": d["verdict"],
                })
            star = [o for o in d["options"]
                    if o["buffer"] == d["recommended"] and o["warning"]]
            if star:
                tips.append({
                    "kind": "star",
                    "head": "Watch the incubation",
                    "text": ("Star activity is reported in this buffer. "
                             "Keep the digest short and the enzyme below "
                             "10% of the reaction volume."),
                })
            hi = d["heat_inactivation"]
            if hi["first"] and hi["first"] == hi["second"]:
                tips.append({
                    "kind": "stop",
                    "head": "Stopping the digest",
                    "text": f"Both inactivate at {hi['first']}.",
                })
        elif d.get("missing"):
            tips.append({
                "kind": "buffer",
                "head": "No buffer data",
                "text": d["why"],
            })

    # Only the backbone re-circularises. The insert has no such
    # problem, and dephosphorylating it would stop the ligation.
    if len(usable) == 1 and circular and side == "vector":
        tips.append({
            "kind": "phosphatase",
            "head": "Dephosphorylate the vector",
            "text": ("One enzyme leaves two ends that match each other, "
                     "so most of your colonies will be empty vector that "
                     "closed on itself. Treat the cut backbone with CIP "
                     "or rSAP before the ligation, and leave the insert "
                     "alone -- it needs its phosphates to be joined."),
        })
    return tips


def compatible_partners(record: Record, wanted: list[str],
                        dna_source: str | None = None) -> list[dict[str, Any]]:
    """Enzymes that cut *this* molecule and leave the wanted ends.

    An insert without the vector's sites is where a cloning usually
    stops, and it does not have to: ligation cares about the
    overhang, not the name above it. A BamHI vector takes a BglII,
    BclI or Sau3AI insert, because all four leave GATC.

    Worked out from the overhangs the enzymes actually produce
    rather than from a table of pairs, so it covers every enzyme
    here and not only the ones somebody charted. Only enzymes with
    a site on this molecule are offered: a compatible end you
    cannot make is not a route.
    """
    from plasmid import enzymes as _ez
    from plasmid.digest import find_sites

    def ends_of(name: str) -> set[tuple[str, int]]:
        e = _ez.get(name)
        over = e.cut_bottom - e.cut_top
        if over == 0:
            return {("", 0)}
        lo, hi = sorted((e.cut_top, e.cut_bottom))
        return {(e.site[lo:hi], 1 if over > 0 else -1)}

    target: set[tuple[str, int]] = set()
    for name in wanted:
        try:
            target |= ends_of(name)
        except KeyError:
            continue
    if not target:
        return []

    out = []
    for name in _ez.all_enzymes():
        if name in wanted:
            continue
        try:
            shared = ends_of(name) & target
        except KeyError:
            continue
        if not shared:
            continue
        hits = find_sites(record.seq, [name], dna_source)
        if not hits:
            continue
        over, kind = next(iter(shared))
        out.append({"name": name, "cuts": len(hits), "overhang": over,
                    "kind": "5'" if kind > 0 else "3'"})
    # One site is what a cloning wants; two is usable, more is noise.
    out.sort(key=lambda d: (d["cuts"], d["name"]))
    return [d for d in out if d["cuts"] <= 3][:8]


def cloning_cut_json(record: Record, names: list[str],
                     dna_source: str | None = None,
                     side: str = "vector") -> dict[str, Any]:
    """One step of the cloning wizard: cut a molecule and show the ends.

    Separate from restriction_cloning_json, which answers about a
    PAIR. Here there is only one molecule on screen and one question
    about it -- what did the enzymes do to it -- and the answer has
    to arrive before the other molecule has been chosen at all.

    An enzyme that does not cut is the failure this step exists to
    catch. Left to the fragment list it shows up as "one fragment,
    the whole plasmid", which is the right answer to a question
    nobody asked.
    """
    from plasmid import cloning, methylation as meth

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    sites = find_sites(record.seq, enzymes)
    # Counted per enzyme, and after methylation: a site the host
    # strain has methylated is not a cut, and an enzyme whose only
    # site is blocked does not cut this DNA however the map looks.
    cuts: dict[str, int] = {}
    for site, verdict in zip(sites, meth.survey(record.seq, sites, src)):
        if verdict.status in ("cuts", "impaired"):
            cuts[site.name] = cuts.get(site.name, 0) + 1

    absent = [n for n in names if not cuts.get(n)]
    blocked = [n for n in absent
               if any(s.name == n for s in sites)]

    fragments = (cloning.restriction_fragments(record.seq, enzymes, src.key,
                                               features=record.features)
                 if enzymes else [])

    warnings = []
    for name in absent:
        if name in blocked:
            warnings.append({
                "kind": "blocked",
                "text": (f"{name} has a site here, but {src.label} "
                         f"methylation blocks it, so it will not cut. "
                         f"Grow the DNA in a strain without it, or "
                         f"choose another enzyme."),
            })
        else:
            # Not a dead end if something here leaves the same ends:
            # ligation cares about the overhang, not the name above it.
            partners = compatible_partners(record, [name], dna_source)
            if partners:
                offer = ", ".join(
                    f"{x['name']} ({x['cuts']})" for x in partners[:4])
                article = "an" if name[0] in "AEIOU" else "a"
                tail = (f" These cut it and leave the same "
                        f"{partners[0]['overhang']} "
                        f"{partners[0]['kind']} end, so they ligate to "
                        f"{article} {name} cut just as well: {offer}. The "
                        f"number is how many sites each has here.")
            else:
                tail = " Pick an enzyme that cuts."
            warnings.append({
                "kind": "absent",
                "text": (f"{name} does not cut {record.seq.name or 'this '
                         'molecule'}. There is no site for it, so nothing "
                         f"will happen.{tail}"),
            })
    if len(names) == 1 and not absent and record.seq.circular:
        warnings.append({
            "kind": "single",
            "text": ("One enzyme opens the circle but leaves both ends the "
                     "same, so the vector closes on itself and the insert "
                     "can go in either way round. Two different enzymes "
                     "give a directional cloning."),
        })

    return {
        "name": record.seq.name,
        "length": len(record.seq),
        "circular": record.seq.circular,
        "enzymes": list(names),
        "cuts": cuts,
        "absent": absent,
        "blocked": blocked,
        "source_label": src.label,
        "tips": _digest_tips(list(names), record.seq.circular,
                             absent, side),
        "fragments": [_fragment_summary(f, i) for i, f in enumerate(fragments)],
        # One cut on a circle gives one linear piece, not two, and
        # that is still a vector you can ligate into -- the warning
        # above says what it costs. Blocking it would turn a caveat
        # into a refusal.
        "ready": bool(fragments) and not absent,
        "warnings": warnings,
    }


#: The molar excess of insert over vector a sticky-end ligation is
#: usually set up at. Three is the common starting point; the point
#: of writing it down is that the number is a choice, not a law.
LIGATION_RATIO = 3
#: And the vector mass the ratio is worked from, in nanograms.
LIGATION_VECTOR_NG = 50


def _junction_check(built, names: list[str], backbone_len: int,
                    piece_len: int) -> tuple[bool, list[str]]:
    """Does the digest you cut with still cut the clone you made?

    Not always, and the answer decides whether the standard check
    works. BamHI and BglII both leave GATC, so a BglII insert goes
    happily into a BamHI vector -- and the junction reads GGATCT,
    which neither enzyme recognises. Told to check that clone with
    BamHI you get one band, and throw away a correct construct.

    The question is about the two junctions, not the molecule. An
    enzyme can have plenty of sites elsewhere on the product and
    still not cut the insert back out, so counting sites anywhere
    answers a different question and answers it reassuringly.

    Worked out from the product rather than looked up, so it holds
    for any pair and uses the real flanking bases: whether a site
    survives depends on what sits either side of the overhang.

    Where the original enzymes no longer work, the enzymes offered
    instead are those cutting once inside the insert and once
    outside it. That is what makes a digest diagnostic -- two bands
    whose sizes differ between the clone and the empty vector. An
    enzyme that merely happens to cut twice tells you nothing about
    whether the insert went in.
    """
    from plasmid import enzymes as _ez
    from plasmid.digest import find_sites

    record = built.to_record("product") if hasattr(built, "to_record") \
        else built
    seq = record.seq
    n = len(seq)
    # The backbone is laid down first, so the insert follows it and
    # the second junction falls on the origin.
    joins = (backbone_len % n, 0)

    def covers(site, at: int) -> bool:
        """Does this site's recognition sequence straddle the join?"""
        width = len(site.enzyme.site)
        for offset in (0, n, -n):          # the origin join wraps
            if site.start + offset < at < site.start + offset + width:
                return True
        return False

    found = find_sites(seq, list(names))
    if all(any(covers(x, j) for x in found) for j in joins):
        return True, []

    lo, hi = backbone_len, backbone_len + piece_len
    useful = []
    for name in _ez.all_enzymes():
        cuts = [c.start for c in find_sites(seq, [name])]
        if len(cuts) == 2 and len({lo <= c < hi for c in cuts}) == 2:
            useful.append(name)
    return False, sorted(useful)[:6]


def _protocol(backbone, piece, vector_names: list[str],
              insert_names: list[str], self_closing: bool,
              product_len: int, vector_len: int,
              insert_len: int, built=None) -> list[dict[str, Any]]:
    """The bench steps for the cloning just designed.

    Everything here is a standard recipe, not a finding about these
    molecules, so it is kept in a box of its own and labelled as a
    suggestion. The one number that is genuinely theirs is the mass
    of insert: at a fixed molar ratio it falls straight out of the
    two lengths, and it is the figure a person actually writes in
    their notebook.
    """
    steps: list[dict[str, Any]] = []

    def digest_step(title: str, names: list[str], length: int) -> None:
        detail = f"{length:,} bp, cut with {' + '.join(names)}."
        if len(names) == 2:
            d = double_digest_json(names[0], names[1])
            if d.get("answerable") and d["recommended"] \
                    and d["temperature"]["agree"]:
                detail += (f" One tube: {d['recommended']} at "
                           f"{d['temperature']['first']}.")
            elif d.get("answerable"):
                detail += " " + (d["temperature"]["note"] or d["verdict"])
        steps.append({"title": title, "text": detail})

    # The whole molecule goes in the tube, not the piece that comes
    # out of it: a protocol that names the backbone's length tells
    # you to digest something you do not have yet.
    digest_step("Digest the vector", vector_names, vector_len)
    digest_step("Digest the insert", insert_names, insert_len)

    if self_closing:
        steps.append({
            "title": "Dephosphorylate the vector",
            "text": ("Its two ends match each other, so without this most "
                     "colonies are empty vector that closed on itself. CIP "
                     "or rSAP on the backbone only -- the insert needs its "
                     "phosphates to be joined."),
        })

    steps.append({
        "title": "Gel-purify both",
        "text": ("The piece you are throwing away carries the same ends as "
                 "the one you are keeping, and will ligate just as "
                 "happily."),
    })

    back_len = len(backbone.seq) if hasattr(backbone, "seq") else len(backbone)
    ins_len = len(piece.seq) if hasattr(piece, "seq") else len(piece)
    ng = LIGATION_VECTOR_NG * ins_len / back_len * LIGATION_RATIO
    steps.append({
        "title": "Ligate",
        "text": (f"At {LIGATION_RATIO}:1 insert to vector, "
                 f"{LIGATION_VECTOR_NG} ng of the {back_len:,} bp backbone "
                 f"needs about {ng:.0f} ng of the {ins_len:,} bp insert. "
                 f"T4 DNA ligase, 16 \u00b0C overnight or room temperature "
                 f"for an hour."),
    })
    # Whether the digest you cut with still cuts the clone is asked
    # of the product, not assumed. Two enzymes leaving the same
    # overhang ligate happily and can leave a junction neither one
    # reads; told to check with them you get one band and bin a
    # correct construct.
    survives, instead = (True, [])
    if built is not None:
        survives, instead = _junction_check(
            built, sorted(set(vector_names) | set(insert_names)),
            back_len, ins_len)

    if survives:
        check = (f"A digest with {' + '.join(vector_names)} should give the "
                 f"backbone and the insert back as two bands.")
    elif instead:
        check = (f"{' + '.join(sorted(set(vector_names) | set(insert_names)))}"
                 f" will not cut this clone back open: the junctions they "
                 f"make are not their own sites any more. Check with "
                 f"{', '.join(instead[:3])}, which "
                 f"{'cuts' if len(instead[:3]) == 1 else 'each cut'} once "
                 f"inside the insert and once outside it.")
    else:
        check = (f"{' + '.join(sorted(set(vector_names) | set(insert_names)))}"
                 f" will not cut this clone back open: the junctions they "
                 f"make are not their own sites any more, and nothing in "
                 f"the table gives a clean two-band digest. Check by colony "
                 f"PCR across a junction, or by sequencing.")

    steps.append({
        "title": "Transform and check",
        "text": f"The clone you want is {product_len:,} bp. {check}",
    })
    return steps


def restriction_cloning_json(
    vector: Record, vector_names: list[str], vector_piece: int | None,
    insert: Record, insert_names: list[str], insert_piece: int | None,
    insert_type: str = "", insert_label: str = "",
    orientation: int = 0,
) -> dict[str, Any]:
    """Put a piece of one molecule into another, and say what will
    go wrong.

    Cut-and-ligate already enumerates products. What it does not do
    is answer the three questions that decide whether a cloning
    actually works, and all three are about what the reaction does
    BESIDES the thing you wanted:

    Will the insert go in both ways round? Two ends with the same
    overhang accept the insert in either orientation, so half the
    colonies carry it backwards. That is not an error the product
    list shows -- both products are real.

    Will the vector close on its own? If the backbone's two ends are
    compatible with each other it re-circularises without the insert,
    and those are the colonies you pick.

    Do the ends match at all? An incompatible pair gives no product
    and the reason is worth naming, rather than an empty list.
    """
    from plasmid import cloning

    vector_cuts = cloning.restriction_fragments(
        vector.seq, _resolve(vector_names),
        features=vector.features) if vector_names else []
    insert_cuts = cloning.restriction_fragments(
        insert.seq, _resolve(insert_names),
        features=insert.features) if insert_names else []

    out: dict[str, Any] = {
        "vector": {
            "name": vector.seq.name,
            "enzymes": list(vector_names),
            "fragments": [_fragment_summary(f, i)
                          for i, f in enumerate(vector_cuts)],
        },
        "insert": {
            "name": insert.seq.name,
            "enzymes": list(insert_names),
            "fragments": [_fragment_summary(f, i)
                          for i, f in enumerate(insert_cuts)],
        },
        "ready": False,
        "why": "",
        # The same record on both sides. Cutting a piece out of a
        # plasmid and putting it back is a real experiment, but
        # choosing it by accident -- because only one molecule is
        # open -- is the commoner way to arrive here.
        "same_molecule": vector is insert,
        # Nothing chosen yet is not the same as a choice that failed,
        # and a warning shown before the first click reads as one.
        "waiting": not (vector_names and insert_names),
    }

    if not vector_cuts or not insert_cuts:
        if out["waiting"]:
            missing = []
            if not vector_names:
                missing.append("the vector")
            if not insert_names:
                missing.append("the insert")
            out["why"] = (
                f"Choose the enzymes to cut {' and '.join(missing)} with."
            )
            return out
        out["why"] = (
            "Choose enzymes that cut both molecules. "
            + ("The vector is not cut by what is selected. "
               if not vector_cuts else "")
            + ("The insert is not cut by what is selected."
               if not insert_cuts else "")
        ).strip()
        return out

    backbone_at = _pick(vector_cuts, vector_piece)
    piece_at = _pick(insert_cuts, insert_piece)
    if backbone_at is None or piece_at is None:
        out["why"] = "That fragment is not in the digest."
        return out

    backbone, piece = vector_cuts[backbone_at], insert_cuts[piece_at]
    out["chosen"] = {"vector": backbone_at, "insert": piece_at}

    forward = (backbone.right.compatible_with(piece.left)
               and piece.right.compatible_with(backbone.left))
    flipped = piece.flipped()
    reverse = (backbone.right.compatible_with(flipped.left)
               and flipped.right.compatible_with(backbone.left))
    self_closing = backbone.right.compatible_with(backbone.left)

    out["ends"] = {
        "vector_left": str(backbone.left),
        "vector_right": str(backbone.right),
        "insert_left": str(piece.left),
        "insert_right": str(piece.right),
    }

    warnings = []
    if self_closing:
        warnings.append({
            "kind": "self-ligation",
            "text": (
                f"The {len(backbone):,} bp backbone's own two ends "
                f"({backbone.left} and {backbone.right}) are compatible, "
                f"so it will re-circularise without the insert. Those are "
                f"the colonies you would pick. Dephosphorylate the vector, "
                f"or cut with two enzymes leaving different ends."
            ),
        })
    if forward and reverse:
        warnings.append({
            "kind": "orientation",
            "text": (
                "Both ends accept the insert the same way round, so it "
                "will go in either orientation and about half the clones "
                "will carry it backwards. Screen them, or use two enzymes "
                "leaving different overhangs for a directional ligation."
            ),
        })

    if not forward and not reverse:
        out["why"] = (
            f"The ends do not match. The backbone offers {backbone.left} "
            f"and {backbone.right}; the insert offers {piece.left} and "
            f"{piece.right}. Nothing will ligate."
        )
        out["warnings"] = warnings
        return out

    products = cloning.ligate([backbone, piece], circular=True)

    # The construct, not just the sequence: a product map with no
    # features on it tells you only how long the thing is.
    built, at = _build_construct(vector, backbone, insert, piece, products,
                                 orientation, insert_type, insert_label)
    if built is not None:
        from plasmid import construct

        label = insert_label or insert.seq.name or "insert"
        mine = next((f for f in built.record.features
                     if f.label == label and f.type == (insert_type
                                                        or "misc_feature")),
                    None)
        reading = (construct.transcribed_by(built.record, mine)
                   if mine is not None else None)

        out["product"] = {
            "orientation": at,
            "sense": _insert_sense(products[at], piece.name),
            # Both ways round, where both ligate. Which one you get is
            # not a detail: it decides whether the insert is read.
            "choices": [
                {"index": i,
                 "sense": _insert_sense(p, piece.name),
                 "label": ("insert forward" if _insert_sense(p, piece.name) > 0
                           else "insert reversed")}
                for i, p in enumerate(products)
            ],
            "reading": None if reading is None else {
                "promoter": reading.promoter.label or reading.promoter.type,
                "gap": reading.gap,
                "drives": reading.drives,
                "blocked_by": (None if reading.blocked_by is None else
                               (reading.blocked_by.label
                                or reading.blocked_by.type)),
                "behind": (None if reading.behind is None else
                           (reading.behind.label or reading.behind.type)),
            },
            "needs_reading": (insert_type or "") in construct.READ_TYPES,
            "name": built.record.seq.name,
            "length": len(built.record.seq),
            "circular": built.record.seq.circular,
            "grew_by": len(built.record.seq) - len(vector.seq),
            "vector_length": len(vector.seq),
            # display_label everywhere below, not label: most readers
            # leave the label field empty and put the name in /gene,
            # /product or /label, which is why the map shows "AmpR" for
            # a feature whose label is "". Reading the raw field here
            # listed almost every carried-over annotation as unnamed.
            "features": [
                {"type": f.type, "label": f.display_label,
                 "start": f.start, "end": f.end, "strand": f.strand}
                for f in built.record.features
            ],
            # Annotations a cut went through. The user put them there;
            # dropping one without saying so would make the product
            # map quietly wrong.
            "broken": [{"from": where, "type": f.type,
                        "label": f.display_label}
                       for where, f in built.broken],
            # Whole features of the vector that went out with the
            # fragment that was not kept.
            "removed": [{"type": f.type, "label": f.display_label}
                        for f in built.removed],
            "placed": len(built.placements) == 2,
        }

    # The two joins, for the orientation actually chosen. Worked out
    # here rather than in the page: the piece is flipped in one of
    # the two products, and a diagram that always drew the unflipped
    # pairing would call a ligation that works a mismatch.
    # Which way the piece actually went in, which the product has
    # already been asked: +1 the same way it was cut out, -1 turned
    # round. Re-deriving it here is how the two come to disagree.
    sense = out.get("product", {}).get("sense", 1)
    went_in = piece if sense > 0 else flipped
    joins = []
    for title, a, b, frag_a, frag_b in [
        ("The backbone's right end meets the insert",
         backbone.right, went_in.left, backbone, went_in),
        ("The insert's right end meets the backbone",
         went_in.right, backbone.left, went_in, backbone),
    ]:
        joins.append({
            "title": title,
            "anneals": a.compatible_with(b),
            "left": {"label": str(a), "enzyme": a.enzyme,
                     "sticky": _sticky(frag_a, a, "right")},
            "right": {"label": str(b), "enzyme": b.enzyme,
                      "sticky": _sticky(frag_b, b, "left")},
        })

    out.update({
        "protocol": _protocol(backbone, piece, list(vector_names),
                              list(insert_names), self_closing,
                              out["product"]["length"],
                              len(vector.seq), len(insert.seq),
                              products[at] if products else None),
        "junctions": joins,
        "ready": True,
        "directional": forward != reverse,
        "self_ligation": self_closing,
        "warnings": warnings,
        "products": [
            {
                "length": len(p.seq),
                "circular": p.circular,
                "order": list(p.order),
                # +1 or -1 per fragment: which way round each went in.
                "orientations": list(p.orientations),
            }
            for p in products
        ],
        "summary": (
            f"{len(piece):,} bp insert into a {len(backbone):,} bp "
            f"backbone gives {len(backbone) + len(piece):,} bp"
            + (", one orientation only." if forward != reverse
               else ", in either orientation.")
        ),
    })
    return out


def cloning_product_record(
    vector: Record, vector_names: list[str], vector_piece: int | None,
    insert: Record, insert_names: list[str], insert_piece: int | None,
    insert_type: str = "", insert_label: str = "",
    orientation: int = 0,
) -> Record:
    """The construct itself, to be saved as a molecule of its own.

    The same build the window has been drawing all along, handed back
    as a Record rather than as JSON about one. A product you can see
    but not open is a picture of an experiment, not its result.
    """
    from plasmid import cloning

    vector_cuts = cloning.restriction_fragments(
        vector.seq, _resolve(vector_names)) if vector_names else []
    insert_cuts = cloning.restriction_fragments(
        insert.seq, _resolve(insert_names)) if insert_names else []
    if not vector_cuts or not insert_cuts:
        raise ValueError("choose enzymes that cut both molecules")

    backbone_at = _pick(vector_cuts, vector_piece)
    piece_at = _pick(insert_cuts, insert_piece)
    if backbone_at is None or piece_at is None:
        raise ValueError("that fragment is not in the digest")

    backbone, piece = vector_cuts[backbone_at], insert_cuts[piece_at]
    products = cloning.ligate([backbone, piece], circular=True)
    if not products:
        raise ValueError("those ends will not ligate")

    built, _ = _build_construct(vector, backbone, insert, piece, products,
                                orientation, insert_type, insert_label)
    if built is None:
        raise ValueError("the product could not be assembled")
    return built.record


def _build_construct(vector: Record, backbone, insert: Record, piece,
                     products, which: int, insert_type: str,
                     insert_label: str):
    """Assemble one of the possible products.

    ``which`` chooses the orientation. It matters: an insert the wrong
    way round ligates perfectly, gives the right length and the right
    map, and is not transcribed.
    """
    from plasmid import construct

    if not products:
        return None, None
    at = which if 0 <= which < len(products) else 0
    built = construct.build(
        products[at],
        {backbone.name: (vector, backbone), piece.name: (insert, piece)},
        name=f"{vector.seq.name or 'vector'}-{insert.seq.name or 'insert'}",
        insert_from=piece.name,
        vector_from=backbone.name,
        insert_type=insert_type or "misc_feature",
        insert_label=insert_label,
    )
    return built, at


def _insert_sense(assembly, piece_name: str) -> int:
    """Which way the insert went in, relative to the molecule it was
    cut from: +1 the same way, -1 reversed."""
    for name, orientation in zip(assembly.order, assembly.orientations):
        if name == piece_name:
            return orientation
    return 1


def _pick(fragments, wanted: int | None) -> int | None:
    """Which piece of a digest was meant.

    Largest by default: for a vector that is the backbone, and for an
    insert it is the usual intent. Both are overridable, because
    "largest" is a guess about what the user meant, and a weak one for
    an insert -- a piece excised from a carrier is usually the smaller
    one.
    """
    if not fragments:
        return None
    if wanted is None:
        return max(range(len(fragments)), key=lambda i: len(fragments[i]))
    return wanted if 0 <= wanted < len(fragments) else None


def cloning_product_svg(
    vector: Record, vector_names: list[str], vector_piece: int | None,
    insert: Record, insert_names: list[str], insert_piece: int | None,
    insert_type: str = "", insert_label: str = "",
    orientation: int = 0,
) -> str:
    """The product's own map.

    Built from the same inputs as the JSON rather than from a cached
    record, so the map and the numbers beside it cannot describe
    different constructs.
    """
    from plasmid import cloning

    if not (vector_names and insert_names):
        return ""
    vector_cuts = cloning.restriction_fragments(vector.seq, _resolve(vector_names))
    insert_cuts = cloning.restriction_fragments(insert.seq, _resolve(insert_names))
    at_v, at_i = _pick(vector_cuts, vector_piece), _pick(insert_cuts, insert_piece)
    if at_v is None or at_i is None:
        return ""

    backbone, piece = vector_cuts[at_v], insert_cuts[at_i]
    products = cloning.ligate([backbone, piece], circular=True)
    built, _ = _build_construct(vector, backbone, insert, piece, products,
                                orientation, insert_type, insert_label)
    if built is None:
        return ""
    # No cuts: the product is a finished circle, not a digest. Drawing
    # it broken where the enzymes used to cut would say the opposite
    # of what happened -- those joints are the ligated ones.
    return map_svg(built.record)


def insert_types_json() -> list[dict[str, str]]:
    """What a piece of DNA can be called, as GenBank feature keys, so
    the product saves and reopens as an ordinary annotated plasmid."""
    from plasmid.construct import INSERT_TYPES
    return [{"key": k, "name": n} for k, n in INSERT_TYPES]


def enzyme_catalogue() -> dict[str, Any]:
    """Every enzyme, with the verification state the README insists we show."""
    table = all_enzymes()
    nonredundant_names = {e.name for e in nonredundant()}
    golden_gate_names = set(GOLDEN_GATE)
    return {
        "enzymes": [
            {
                "name": e.name,
                "site": e.site,
                "end_type": e.end_type,
                "verified": e.verified,
                "type_iis": e.cuts_outside_site,
                "blocked_by": list(e.blocked_by),
                "isoschizomers": list(e.isoschizomers),
                # Which table it came from.  Not decoration: the built-in
                # entries carry methylation sensitivity and supplier notes
                # that a bionet download does not, so "curated" means more
                # is known about it, not merely that it is older.
                "curated": e.name in ENZYMES,
                # Of the 652 in the table, 444 exist only in the
                # literature. A list that does not say which is which
                # sends people looking for a catalogue number that was
                # never issued.
                "available": e.available,
                # Who sells it, so the panel can be narrowed to one
                # company's catalogue without the page guessing from a
                # name. Sent in full rather than as two flags: thirteen
                # suppliers are on record and the interface should not
                # be the thing that decides only two of them exist.
                "suppliers": list(e.suppliers),
                # One name per distinct behaviour. BsmBI and Esp3I are
                # the same reagent under two labels.
                "nonredundant": e.name in nonredundant_names,
                "golden_gate": e.name in golden_gate_names,
                "nicking": e.is_nicking,
            }
            for e in sorted(table.values(), key=lambda x: x.name.lower())
        ],
        "available_total": sum(1 for e in table.values() if e.available),
        "default_selection": [e.name for e in common_set()],
        "unverified_count": len(unverified()),
        "total": len(table),
        "curated_total": len(ENZYMES),
        "validated_against": VALIDATED_AGAINST,
        "expanded_source": expanded_source(),
    }


def sequence_json(record: Record, start: int = 0, end: int | None = None) -> dict[str, Any]:
    seq = record.seq
    end = len(seq) if end is None else end
    start = max(0, min(start, len(seq)))
    end = max(start, min(end, len(seq)))
    bases = seq.bases[start:end]
    return {
        "start": start,
        "end": end,
        "bases": bases,
        "frames": [translate(bases[offset:]) for offset in range(3)],
    }


def linear_view(record: Record) -> Record:
    """A linear copy of a circular record, opened at the origin.

    Showing a plasmid linearly means choosing a cut point, and the origin is
    the only non-arbitrary one.  A feature crossing that point cannot be one
    span on a linear molecule, so it is clipped to the part before the
    origin and marked, rather than dropped or drawn wrongly.
    """
    if not record.seq.circular:
        return record

    length = len(record.seq)
    linear_seq = DnaSeq(record.seq.bases, circular=False, name=record.seq.name)

    features: list[Feature] = []
    for feature in record.features:
        if feature.start > feature.end:
            qualifiers = dict(feature.qualifiers)
            qualifiers.setdefault(
                "note",
                [f"clipped for linear display; continues 1..{feature.end}"],
            )
            features.append(
                Feature(
                    start=feature.start,
                    end=length,
                    strand=feature.strand,
                    type=feature.type,
                    label=feature.display_label,
                    qualifiers=qualifiers,
                    color=feature.color,
                )
            )
        else:
            features.append(feature)

    return Record(
        linear_seq,
        features,
        description=record.description,
        accession=record.accession,
        metadata=dict(record.metadata),
    )


def map_svg(
    record: Record,
    names: list[str] | None = None,
    linear: bool = False,
    rotation: float = 0.0,
    selection: tuple[int, int] | None = None,
    cut: bool = False,
    dna_source: str | None = None,
    show_orfs: bool = False,
    orf_confidence: str = "medium",
    window: tuple[float, float] | None = None,
    width: float = 900.0,
    primers: list[tuple[int, int, int, str, str]] | None = None,
    amplicon: tuple[int, int] | None = None,
) -> str:
    """Render the map.  ``rotation`` is in degrees and applies to the circle.

    With ``cut`` the backbone is drawn broken at every cut the named
    enzymes make, so a digest reads as the pieces it produces. Note
    that it uses every site, not only the unique cutters shown on an
    ordinary map: an enzyme that cuts twice makes two pieces, and a
    map of a digest that hid one of them would be wrong.

    A linear map has no rotation to apply, so the argument is ignored
    there rather than quietly producing a tilted axis.

    ``selection`` is drawn on the map so that the map and the sequence
    view agree about what is selected.  They did not before, and the map
    is the view people navigate by.

    ``dna_source`` says where the DNA came from, which decides which
    sites host methylation blocks.  A blocked site is drawn struck
    through and makes no cut, so it counts for neither the unique-cutter
    list nor the breaks a ``cut`` map draws in the backbone.

    ``show_orfs`` adds the predicted reading frames, in six thin lanes
    inside the backbone.  ``orf_confidence`` is the weakest tier drawn:
    "high" shows only what has a ribosome binding site or an in-frame
    annotation behind it, "low" shows everything found.

    ``window`` is the stretch a zoomed linear map shows, as (first base,
    number of bases), drawn ``width`` pixels wide.  A circular map ignores
    both: the page magnifies that one itself.

    ``primers`` are ``(start, end, strand, label, bases)``: oligos to
    draw that are not annotations on the molecule -- the pair typed into the PCR window, which exists in a
    text box and nowhere else.  They are added as ``primer_bind``
    features of a copy, so both maps draw them with the same arrows,
    rings and labels as a primer that was saved to the record.  A copy,
    because a map is a view: asking to see something must not quietly
    annotate the molecule you are looking at.

    ``amplicon`` is the span those primers make, drawn clear of the
    features rather than as a selection on the backbone -- a band
    under a gene is a few pixels of edge, which is enough for "this
    is selected" and not enough for the subject of the panel.

    A primer's ``bases`` are its annealing stretch in left-to-right
    top-strand order, and the linear map spells them out once it is
    zoomed in far enough to show the sequence.  The 5' tail is not
    among them: it pairs with nothing, so there is no base on the
    molecule for it to stand over, and putting it there would claim
    the template has bases it does not.
    """
    from plasmid import methylation as meth

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    if cut and enzymes:
        from plasmid.digest import find_sites as _find
        sites = _find(record.seq, enzymes)
    else:
        # Uniqueness is judged on the cuts that really happen, so an
        # enzyme whose second site is methylated earns its place here.
        all_sites = find_sites(record.seq, enzymes)
        verdicts = meth.survey(record.seq, all_sites, src)
        shown = {s.name for s in
                 meth.effective_unique_cutters(record.seq, all_sites, src)}

        # An enzyme that looks like a unique cutter in the sequence but
        # cannot cut is the whole reason this exists, so it stays on the
        # map, struck through. Dropping it would leave the reader to
        # wonder why a site they can see in the sequence is absent, and
        # an absence explains nothing. A frequent cutter with thirty
        # methylated sites is still left off, as it always was.
        totals: dict[str, int] = {}
        for s in all_sites:
            totals[s.name] = totals.get(s.name, 0) + 1
        for s, v in zip(all_sites, verdicts):
            if not v.cuts and totals[s.name] == 1:
                shown.add(s.name)

        # Blocked siblings of an enzyme that is on the map are drawn too:
        # they are what makes it a unique cutter here, and a reader
        # deciding whether to trust that needs to see the reason.
        sites = [s for s in all_sites if s.name in shown]
    marks = [v.status for v in meth.survey(record.seq, sites, src)]
    if primers:
        record = Record(
            record.seq,
            list(record.features) + [
                Feature(start, end, strand, "primer_bind", label)
                for start, end, strand, label, _bases in primers
            ],
            record.description, record.accession, dict(record.metadata),
        )
    spelt = [(start, end, strand, bases)
             for start, end, strand, _label, bases in (primers or []) if bases]
    drawn_orfs = _orfs_for_map(record, orf_confidence) if show_orfs else None
    if linear or not record.seq.circular:
        view = linear_view(record)
        return LinearMap(view).render(
            sites=sites, selection=selection, methylation=marks,
            orfs=_orfs_for_map(view, orf_confidence) if show_orfs else None,
            window=window, width=width, amplicon=amplicon,
            primer_bases=spelt)
    cuts = ([s.top_cut % len(record.seq)
             for s, m in zip(sites, marks) if m in ("cuts", "impaired")]
            if cut and enzymes else None)
    return CircularMap(record, rotation=rotation).render(
        sites=sites, selection=selection, cuts=cuts, methylation=marks,
        orfs=drawn_orfs, amplicon=amplicon)


#: Which tiers each setting draws.  Ordered from most to least believable.
ORF_TIERS: dict[str, tuple[str, ...]] = {
    "high": ("high",),
    "medium": ("high", "medium"),
    "low": ("high", "medium", "low"),
}


def _orfs_for_map(record: Record, confidence: str) -> list[tuple]:
    """Predicted reading frames at or above ``confidence``.

    Drawing every start-to-stop run would bury the map: on a 6 kb plasmid
    there are hundreds, and nearly all of them are chance. The default
    tier keeps the ones with something behind them.
    """
    from plasmid.orfs import find_coding_orfs

    wanted = ORF_TIERS.get(confidence, ORF_TIERS["medium"])
    # The whole assessment, not just its verdict: the map puts the
    # reasons on each arrow, and re-deriving them in the browser is
    # how the card and the colour come to disagree.
    return [(orf, ev) for orf, ev in find_coding_orfs(record)
            if ev.confidence in wanted]


# ---------------------------------------------------------------------------
# Auto-annotation
# ---------------------------------------------------------------------------


def _feature_library_json() -> dict[str, Any]:
    """How many elements auto-annotation has to work with, and whence."""
    from plasmid import features_library
    from plasmid.annotate import library as feature_library

    reference = _reference_library()
    return {
        "builtin": len(feature_library()),
        "reference": len(reference),
        "records": sorted(features_library.RECORDS),
    }


def _reference_library():
    """The lab's own reference files, if any have been added.

    Read on every annotation rather than held: the library can change
    while the program is running, and a stale copy would annotate the
    next molecule from files the user has just replaced.
    """
    from app import library

    try:
        return library.load()
    except Exception:  # noqa: BLE001  -- annotation is worth more
        return []


def annotate_json(record: Record, replace: bool = True) -> dict[str, Any]:
    """Run auto-annotation and report what was added."""
    from plasmid.annotate import annotate as run_annotate

    added = run_annotate(record, replace=replace, extra=_reference_library())
    return {
        "added": len(added),
        "features": [
            {"label": f.display_label, "type": f.type,
             "start": f.start, "end": f.end, "strand": f.strand}
            for f in added
        ],
        "record": record_json(record),
        # The built-in library is short elements only; say so rather than
        # letting a user think nothing was found means nothing is there.
        "library_note": (
            "Built-in library covers short standard elements (promoters, "
            "tags, recombinase and priming sites). Long elements such as "
            "CMV, AmpR or an origin need a library built from GenBank files "
            "you trust."
        ),
    }


# ---------------------------------------------------------------------------
# Primers
# ---------------------------------------------------------------------------


def _without_specificity(design, conditions) -> list[str]:
    """``all_warnings`` minus the ones the specificity key already carries."""
    duplicates = set(design.specificity.warnings()) if design.specificity else set()
    return [w for w in design.all_warnings(conditions) if w not in duplicates]


def _specificity_json(report) -> dict[str, Any] | None:
    """What a pair does elsewhere on the molecule.

    ``None`` means nobody looked, and the display has to say so rather
    than show an empty list, which reads as "nothing there".
    """
    if report is None:
        return None

    def sites(one):
        return [
            {
                "start": site.start,
                "display_start": site.start + 1,
                "end": site.end,
                "strand": site.strand,
                "risk": site.risk,
                "exact_3prime": site.exact_3prime,
                "mismatches": site.mismatches,
                "unpaired": site.unpaired,
                "tm": None if site.tm != site.tm else round(site.tm, 1),
                "describe": site.describe(),
            }
            for site in one.plausible
        ]

    return {
        "clean": report.clean,
        "forward_sites": sites(report.forward),
        "reverse_sites": sites(report.reverse),
        "extra_products": [
            {"length": len(product),
             "start": product.start,
             "display_start": product.start + 1,
             "end": product.end}
            for product in report.extra_products[:6]
        ],
        "warnings": report.warnings(),
    }


def _primer_json(primer, conditions, tm_override: float | None = None) -> dict[str, Any]:
    """``tm_override`` is for a primer whose Tm is not its sequence's Tm.

    A mutagenic oligo anneals over a mismatch bubble, so the number that
    belongs on the screen is the corrected one the design computed, not
    the one this function would work out from the bases alone.
    """
    value = primer.tm(conditions) if tm_override is None else tm_override
    return {
        "seq": primer.seq,
        "full": primer.full,
        "tail": primer.tail,
        "length": primer.length,
        "tm": None if value != value else round(value, 1),   # NaN -> null
        "gc": round(primer.gc, 3),
        "gc_clamp": primer.gc_clamp,
        "self_dimer": primer.self_dimer,
        "hairpin": primer.hairpin,
        "warnings": primer.warnings(conditions),
        "start": primer.start,
        "strand": primer.strand,
    }


def _conditions_from(query: dict[str, list[str]]) -> primers.Conditions:
    """Reaction conditions as the page sends them.

    Tm is a function of these, not a property of the sequence, so a
    window that quotes one and will not let you change them is
    quoting a number for somebody else's PCR. Out-of-range values
    fall back to the default rather than raising: a half-typed
    number in a spin box should not blank the whole panel.
    """
    def num(name: str, default: float, scale: float,
            lo: float, hi: float) -> float:
        raw = query.get(name, [""])[0]
        try:
            value = float(raw) * scale
        except ValueError:
            return default
        return value if lo <= value <= hi else default

    return primers.Conditions(
        primer_molar=num("primer_nm", 0.5e-6, 1e-9, 1e-9, 1e-4),
        sodium_molar=num("na_mm", 0.05, 1e-3, 1e-4, 2.0),
        magnesium_molar=num("mg_mm", 0.0015, 1e-3, 0.0, 0.1),
        dntp_molar=num("dntp_mm", 0.0002, 1e-3, 0.0, 0.1),
    )


def inspect_primer_json(record: Record, oligo: str,
                        conditions: primers.Conditions | None = None,
                        ) -> dict[str, Any]:
    """One oligo, read end to end: what it is and where it lands.

    The window could design a pair and run a pair, and could say
    nothing at all about an oligo somebody already has -- which is
    most of them, because primers arrive in emails and order
    confirmations rather than being designed fresh each time.

    Binding sites are part of the answer, not a separate question.
    An oligo's Tm tells you whether it anneals; whether it anneals
    in three places on your plasmid tells you whether the PCR will
    work, and those are the same decision.
    """
    cond = conditions or primers.DEFAULT_CONDITIONS
    clean = "".join(oligo.split()).upper()
    if not clean:
        return {"ok": False, "why": "Nothing to look at yet."}
    bad = sorted(set(clean) - set("ACGTRYMKSWBDHVN"))
    if bad:
        return {"ok": False,
                "why": f"{', '.join(bad)} is not a base. Paste DNA."}
    if len(clean) < 8:
        return {"ok": False,
                "why": f"{len(clean)} bases is too short to say anything "
                       f"useful about."}

    primer = primers.Primer(seq=clean)
    out = _primer_json(primer, cond)
    out["ok"] = True
    out["conditions"] = str(cond)

    sites = primers.find_binding_sites(record.seq, clean)

    def annealing_tm(b) -> float | None:
        """The Tm of the part that pairs, when a tail hangs off.

        A tailed cloning primer's whole-oligo Tm is not the one that
        sets the first annealing step: the tail has nothing to pair
        with until the second cycle. Quoting only the whole-oligo
        number next to a sentence saying as much is two answers to
        one question.
        """
        if not b.tail:
            return None
        value = primers.tm(clean[b.tail:], cond)
        return None if value != value else round(value, 1)

    out["sites"] = [{
        "from": b.start + 1, "to": b.end,
        "strand": "forward" if b.strand == 1 else "reverse",
        "mismatches": b.mismatches, "tail": b.tail, "annealed": b.annealed,
        "three_prime": b.three_prime + 1,
        "perfect": b.mismatches == 0 and b.tail == 0,
        "annealing_tm": annealing_tm(b),
    } for b in sites]
    out["on"] = record.seq.name or "this molecule"

    perfect = [b for b in sites if b.mismatches == 0 and b.tail == 0]
    if not sites:
        out["verdict"] = (f"No site on {out['on']}. As a cloning primer "
                          f"that is expected; as a sequencing or screening "
                          f"primer it is the whole problem.")
    elif len(sites) == 1:
        only = sites[0]
        if perfect:
            out["verdict"] = "One site, exact. That is what you want."
        elif only.mismatches == 0:
            # A tail is not a fault: it is how the restriction site or
            # the overhang gets onto the product in the first place.
            out["verdict"] = (
                f"One site. The 3' {only.annealed} bases anneal exactly "
                f"and the 5' {only.tail} hang off -- an ordinary cloning "
                f"primer. Only the annealed part sets the Tm of the "
                f"first cycle.")
        else:
            out["verdict"] = (
                f"One site, with {only.mismatches} mismatch"
                f"{'es' if only.mismatches > 1 else ''} inside the "
                f"annealing region. It will prime, but the template is "
                f"not quite what the oligo was made for.")
    else:
        out["verdict"] = (f"{len(sites)} sites on {out['on']}. More than one "
                          f"is the usual reason a PCR gives a band nobody "
                          f"ordered.")
    return out


def design_json(
    record: Record,
    start: int,
    end: int,
    forward_tail: str = "",
    reverse_tail: str = "",
    limit: int = 5,
    conditions: "primers.Conditions | None" = None,
) -> dict[str, Any]:
    from plasmid import primers as primer_module

    conditions = conditions or primer_module.DEFAULT_CONDITIONS
    pairs = primer_module.design_primers(
        record.seq, start, end,
        forward_tail=forward_tail, reverse_tail=reverse_tail, limit=limit,
        conditions=conditions,
    )
    return {
        "conditions": str(conditions),
        "region": {"start": start, "end": end,
                   "display_start": start + 1, "display_end": end},
        "pairs": [
            {
                "forward": _primer_json(pair.forward, conditions),
                "reverse": _primer_json(pair.reverse, conditions),
                "product_length": pair.product_length,
                "specificity": _specificity_json(pair.specificity),
                "tm_difference": round(pair.tm_difference, 2),
                "penalty": round(pair.penalty, 2),
            }
            for pair in pairs
        ],
    }


def _binding_json(record: Record, binding) -> dict[str, Any]:
    """Where one primer sits, laid out for the annealing diagram.

    The alignment is worked out in the engine rather than the page: the
    browser cannot see the molecule, and a second implementation of
    this arithmetic is a second chance to draw a reverse primer
    backwards.
    """
    from plasmid import specificity as spec

    al = spec.align(record.seq, binding)
    return {
        "start": binding.start,
        "end": binding.end,
        "display_start": binding.start + 1,
        "strand": binding.strand,
        "three_prime": binding.three_prime,
        "annealed": binding.annealed,
        "mismatches": binding.mismatches,
        "tail": binding.tail,
        "tail_seq": al.tail,
        "template": al.template,
        "primer": al.primer,
        "mismatch_at": list(al.mismatches),
        "exact_3prime": al.exact_3prime,
    }


def _oligo_json(oligo: str, conditions) -> dict[str, Any]:
    """An oligo as ordered, before any template is involved.

    No melting temperature here. Tm is a property of the annealed
    stretch, and which part of the oligo anneals is not known until it
    has been laid against a template -- a cloning primer with a 5'
    restriction tail melts well below what its full length suggests,
    which is the usual reason a PCR designed on paper fails on the
    block. The per-product bindings carry the number that means
    something.
    """
    from plasmid import primers as primer_module

    oligo = oligo.upper()
    return {
        "seq": oligo,
        "length": len(oligo),
        "gc": round(primer_module.gc_fraction(oligo), 3) if oligo else 0.0,
        "self_dimer": primer_module.self_dimer_score(oligo),
        "hairpin": primer_module.hairpin_score(oligo),
        "gc_clamp": primer_module.three_prime_gc_clamp(oligo),
    }


def pcr_json(record: Record, forward: str, reverse: str,
             conditions: "primers.Conditions | None" = None) -> dict[str, Any]:
    """Every product the pair makes, and enough to draw each one.

    Raises ``primers.TooRepetitive`` -- a ValueError, so the server
    answers 400 with its message -- when a primer binds in too many
    places to enumerate. That is the honest answer: a truncated band
    list looks exactly like a complete one, and the reader would take
    it for good news.
    """
    from plasmid import primers as primer_module
    from plasmid.construct import carry

    conditions = conditions or primer_module.DEFAULT_CONDITIONS
    n = len(record.seq)

    products = primer_module.pcr(record.seq, forward, reverse)

    out = []
    for product in products:
        f, r = product.forward, product.reverse
        span = (product.end - product.start) % n or n \
            if record.seq.circular else product.end - product.start
        # Features ride along in product coordinates. The template's
        # first base sits past the forward primer's 5' tail, which is
        # in the amplicon but not on the molecule, so the tail is the
        # offset. Broken ones are reported rather than dropped: half a
        # CDS in an amplicon is the thing you want to be told.
        kept, broken = carry(record.seq, list(record.features),
                             (product.start, product.end),
                             f.tail, False, span)
        out.append({
            "length": len(product),
            "seq": product.seq,
            "gc": round(primer_module.gc_fraction(product.seq), 3),
            "start": product.start,
            "end": product.end,
            "display_start": product.start + 1,
            "span": span,
            "forward": _binding_json(record, f),
            "reverse": _binding_json(record, r),
            "forward_tm": round(primer_module.tm(
                f.primer.upper()[f.tail:], conditions), 1),
            "reverse_tm": round(primer_module.tm(
                r.primer.upper()[r.tail:], conditions), 1),
            # Kept for the pane that reads them; the bindings carry the
            # same numbers in the shape the diagram wants.
            "forward_mismatches": f.mismatches,
            "reverse_mismatches": r.mismatches,
            "forward_tail": f.tail,
            "reverse_tail": r.tail,
            "features": [
                {"label": feat.display_label, "type": feat.type,
                 "start": feat.start, "end": feat.end,
                 "display_start": feat.start + 1, "strand": feat.strand}
                for feat in kept
            ],
            "broken": sorted({feat.display_label for feat in broken}),
        })

    return {
        "products": out,
        "count": len(out),
        "conditions": str(conditions),
        "forward_oligo": _oligo_json(forward, conditions),
        "reverse_oligo": _oligo_json(reverse, conditions),
        **_pcr_gel_json([p["length"] for p in out]),
    }


def _pcr_gel_json(sizes: list[int]) -> dict[str, Any]:
    """The bands this reaction would run, and a marker to run beside.

    A gel is how a PCR is actually read, and the question it answers
    is not "how long is the product" but "is there one band or two".
    Products within 2% of each other are reported as one, by the same
    rule the digest uses: claiming two distinguishable bands at 1,000
    and 1,010 bp promises a gel nobody will see.

    ``index`` on each band says which products run in it, so clicking
    a band can show the one it belongs to. Without it a band at the
    mean of two sizes matches neither product's length.
    """
    order = sorted(range(len(sizes)), key=lambda i: -sizes[i])
    bands: list[dict[str, Any]] = []
    for i in order:
        size = sizes[i]
        if bands and abs(bands[-1]["lengths"][0] - size) <= max(
                1, 0.02 * bands[-1]["lengths"][0]):
            bands[-1]["lengths"].append(size)
            bands[-1]["index"].append(i)
        else:
            bands.append({"lengths": [size], "index": [i]})
    for band in bands:
        band["size"] = round(sum(band["lengths"]) / len(band["lengths"]))
        band["products"] = len(band["lengths"])

    marker = ladders.best_for(sizes)
    return {
        "gel": bands,
        "ladder": {
            "name": marker.name,
            "bands": list(marker.bands),
            "note": marker.note,
            "why": ladders.why(marker, sizes, "product"),
            "choices": [
                {"name": l.name, "bands": list(l.bands), "note": l.note}
                for l in ladders.LADDERS
            ],
        },
    }


# ---------------------------------------------------------------------------
# Cloning
# ---------------------------------------------------------------------------


def fragments_json(record: Record, names: list[str]) -> dict[str, Any]:
    from plasmid import cloning

    fragments = cloning.restriction_fragments(record.seq, _resolve(names))
    return {
        "fragments": [
            {
                "name": fragment.name,
                "length": len(fragment),
                "left": {"overhang": fragment.left.overhang,
                         "kind": fragment.left.kind,
                         "enzyme": fragment.left.enzyme},
                "right": {"overhang": fragment.right.overhang,
                          "kind": fragment.right.kind,
                          "enzyme": fragment.right.enzyme},
            }
            for fragment in fragments
        ]
    }


def ligate_json(record: Record, names: list[str]) -> dict[str, Any]:
    from plasmid import cloning

    fragments = cloning.restriction_fragments(record.seq, _resolve(names))
    products = cloning.ligate(fragments, circular=True)
    return {
        "input_fragments": len(fragments),
        "products": [
            {"length": len(p.seq), "circular": p.circular,
             "order": list(p.order), "orientations": list(p.orientations)}
            for p in products
        ],
    }


# ---------------------------------------------------------------------------
# Sanger clone validation
# ---------------------------------------------------------------------------


def parse_reads(reads: list[tuple[str, bytes]]) -> tuple[list, list[dict[str, str]]]:
    """Uploaded .ab1 bytes as traces, with the unreadable ones listed.

    Separate from :func:`validate_json` because the caller keeps the traces:
    drawing a chromatogram for a difference later must use the very trace
    that produced it, not a second upload that may not be the same file.
    """
    from plasmid.io_ab1 import Ab1Error, read_ab1_bytes

    traces = []
    failures: list[dict[str, str]] = []
    for name, blob in reads:
        try:
            trace = read_ab1_bytes(blob, name)
            if not trace.sample_name:
                trace.sample_name = name
            traces.append(trace)
        except Ab1Error as exc:
            failures.append({"name": name, "error": str(exc)})
    return traces, failures


def parse_pasted_reads(text: str) -> tuple[list[tuple[str, str]], list[dict[str, str]]]:
    """Reads typed or pasted in, as ``(name, sequence)`` pairs.

    Not every sequencing provider sends .ab1; plenty send a FASTA or
    a page of bases in an email. Those are worth checking too -- the
    alignment and the differences are the same work. What they
    cannot have is a chromatogram, so a difference found in one is
    reported without the peaks behind it, which the report already
    distinguishes.
    """
    from plasmid.io_fasta import looks_like_fasta, parse_fasta

    body = text.strip()
    if not body:
        return [], []

    entries = (parse_fasta(body) if looks_like_fasta(body)
               else [("pasted read", body)])

    reads: list[tuple[str, str]] = []
    failures: list[dict[str, str]] = []
    for name, raw in entries:
        bases = "".join(raw.split()).upper()
        bad = sorted(set(bases) - set("ACGTRYMKSWBDHVNX-"))
        if not bases:
            failures.append({"name": name, "error": "no bases"})
        elif bad:
            failures.append({
                "name": name,
                "error": f"{', '.join(bad[:4])} is not a base"})
        elif len(bases) < 30:
            # Shorter than any Sanger read worth aligning; usually a
            # primer pasted into the wrong box.
            failures.append({
                "name": name,
                "error": f"{len(bases)} bases is too short for a read"})
        else:
            reads.append((name, bases.replace("-", "")))
    return reads, failures


def validate_json(
    record: Record,
    reads: list[tuple[str, bytes]] | None = None,
    *,
    traces: list | None = None,
    failures: list[dict[str, str]] | None = None,
) -> dict[str, Any]:
    """Check .ab1 traces against the open construct.

    Give it either the uploaded bytes or traces already parsed by
    :func:`parse_reads`.
    """
    from plasmid.align import differences_as_features, validate_clone

    if traces is None:
        traces, failures = parse_reads(reads or [])
    failures = failures or []

    report = validate_clone(record, traces)
    return {
        "passed": report.passed,
        "coverage": round(report.coverage_fraction(), 4),
        "unreadable": failures,
        "results": [
            {
                "name": result.name,
                "index": index,
                # A pasted read has no chromatogram behind it.  The
                # engine takes (name, sequence) pairs as well as parsed
                # files, and asking a tuple for its channels crashed the
                # whole report rather than saying that one read has no
                # peaks to show.
                "has_trace": (index < len(traces)
                              and bool(getattr(traces[index],
                                               "channels", None))),
                "passed": result.passed,
                "note": result.note,
                "trimmed_length": result.trimmed_length,
                # Where the confident stretch sits in the file, so the
                # viewer can open in the middle of it rather than in the
                # noisy head.
                "trim_start": result.trim_start,
                "mean_quality": round(result.mean_quality, 1),
                "aligned": result.alignment is not None,
                "ref_start": result.alignment.ref_start if result.alignment else None,
                "ref_end": result.alignment.ref_end if result.alignment else None,
                "strand": result.alignment.strand if result.alignment else None,
                "identity": (round(result.alignment.identity, 4)
                             if result.alignment else None),
                "differences": [
                    {
                        "kind": d.kind,
                        "position": d.ref_position,
                        "display_position": d.ref_position + 1,
                        "ref_base": d.ref_base,
                        "read_base": d.read_base,
                        "quality": d.quality,
                        "confident": d.is_confident,
                        "describe": d.describe(),
                        # Where to look in the file: the chromatogram needs
                        # a position in the whole read, not in the trimmed
                        # one, and on a reverse read they differ.
                        "read_index": d.read_index,
                    }
                    for d in result.differences
                ],
            }
            for index, result in enumerate(report.results)
        ],
    }


# ---------------------------------------------------------------------------
# Open reading frames
# ---------------------------------------------------------------------------


#: The cap on how many ORFs one request will return.  A low threshold on a
#: long molecule can match hundreds, and a list that long is not read -- it
#: is scrolled past.  The count of what was left out is reported with it.
ORF_LIMIT = 60


def orfs_json(
    record: Record,
    min_aa: int | None = 50,
    alternative_starts: bool = False,
    both_strands: bool = True,
    limit: int = ORF_LIMIT,
) -> dict[str, Any]:
    """Open reading frames, longest first, as the panel shows them.

    The payload says what was asked for as well as what was found: an empty
    list means "none at least this long", which is a different statement
    from "no coding sequence here", and the panel has to be able to tell
    the user which one it is.

    Each ORF carries the evidence behind it -- ribosome binding site,
    Kozak context, whether it reads in frame through something already
    annotated -- and the list is ordered by that rather than by length
    alone. A short ORF with a Shine-Dalgarno motif is a better bet than a
    long one in the middle of nowhere, and sorting by size puts them the
    wrong way round.
    """
    from plasmid.orfs import (DEFAULT_START_CODONS, assess_orfs, find_orfs,
                              noise_floor)

    starts = ("ATG", "GTG", "TTG") if alternative_starts else DEFAULT_START_CODONS
    # What the molecule's own base composition says a believable length
    # would be.  A GC-rich plasmid throws up long ORFs by chance that the
    # same length in an AT-rich one would not, so the threshold has to
    # come from the sequence rather than from a number typed once.
    floor = noise_floor(record.seq)
    asked = min_aa
    if min_aa is None:
        min_aa = floor
    found = find_orfs(record, min_aa=min_aa, start_codons=starts,
                      both_strands=both_strands)
    ranked = assess_orfs(record, found)
    shown = ranked[:max(limit, 0)]
    return {
        "min_aa": min_aa,
        # Whether that threshold was asked for or worked out here, so the
        # panel can say which it is showing.
        "min_aa_auto": asked is None,
        "start_codons": list(starts),
        "both_strands": both_strands,
        "noise_floor": floor,
        "total": len(found),
        "shown": len(shown),
        "truncated": len(found) - len(shown),
        "orfs": [
            {
                "start": orf.start,
                "end": orf.end,
                "display_start": orf.start + 1,
                "display_end": orf.end,
                "strand": orf.strand,
                "length": orf.length,
                "aa_length": orf.aa_length,
                "start_codon": orf.start_codon,
                "stop_codon": orf.stop_codon,
                "has_stop": orf.has_stop,
                "frame": orf.frame,
                "in_frame_starts": orf.in_frame_starts,
                "wraps_origin": orf.wraps_origin,
                "label": orf.label(),
                "protein": orf.protein(record.seq),
                "confidence": ev.confidence,
                "rbs": ev.rbs,
                "rbs_motif": ev.rbs_motif,
                "rbs_spacing": ev.rbs_spacing,
                "kozak": ev.kozak,
                "kozak_context": ev.kozak_context,
                "in_frame_with": list(ev.in_frame_with),
                "above_noise": ev.above_noise,
                "reasons": list(ev.reasons),
            }
            for orf, ev in shown
        ],
    }


def keep_orfs_json(
    record: Record,
    wanted: list[int],
    min_aa: int | None = 50,
    alternative_starts: bool = False,
    both_strands: bool = True,
) -> dict[str, Any]:
    """Add the chosen ORFs to the record as features.

    The ORFs are found again here from the same parameters rather than
    being sent back by the browser: coordinates that have made a round trip
    through a client are coordinates that can arrive altered, and these
    become annotations in a file somebody will trust.  ``wanted`` indexes
    into that freshly computed list, so an empty list adds nothing.

    It is ranked the same way :func:`orfs_json` ranks it, and must stay
    so: the index the browser sends is a position in the list it was
    shown, and ordering the two differently here would quietly keep the
    wrong ORF.  An automatic threshold has to resolve the same way too,
    which it does because both read it from the same sequence.
    """
    from plasmid.orfs import (DEFAULT_START_CODONS, assess_orfs, find_orfs,
                              noise_floor, orfs_as_features)

    starts = ("ATG", "GTG", "TTG") if alternative_starts else DEFAULT_START_CODONS
    if min_aa is None:
        min_aa = noise_floor(record.seq)
    found = [orf for orf, _ in assess_orfs(record, find_orfs(
        record, min_aa=min_aa, start_codons=starts,
        both_strands=both_strands))]

    chosen = []
    for index in wanted:
        if not 0 <= index < len(found):
            raise ValueError(f"no such ORF: {index}")
        chosen.append(found[index])

    added = orfs_as_features(chosen, record.seq)
    for feature in added:
        record.add(feature)
    return {
        "added": len(added),
        "record": record_json(record),
    }


# ---------------------------------------------------------------------------
# Editing
# ---------------------------------------------------------------------------


#: The operations the UI may ask for, and the arguments each one needs.
EDIT_OPERATIONS: dict[str, tuple[str, ...]] = {
    "insert": ("at", "bases"),
    "delete": ("start", "end"),
    "replace": ("start", "end", "bases"),
    "set_origin": ("origin",),
    "feature": ("index",),
    "delete_feature": ("index",),
    "reverse_complement": (),
}


def apply_edit(record: Record, operation: str, params: dict[str, Any]):
    """Run one edit and return the engine's :class:`EditResult`.

    The operation is looked up in a fixed table rather than resolved by
    name against the module: what arrives here came from a browser, and a
    request must not be able to reach a function nobody meant to expose.
    """
    from plasmid import edit as editing

    if operation not in EDIT_OPERATIONS:
        raise ValueError(
            f"no such edit: {operation!r} "
            f"(try {', '.join(sorted(EDIT_OPERATIONS))})"
        )

    def number(key: str) -> int:
        try:
            return int(params[key])
        except (KeyError, TypeError, ValueError):
            raise ValueError(f"{operation} needs a whole number for {key}") from None

    if operation == "insert":
        return editing.insert(record, number("at"), str(params.get("bases", "")))
    if operation == "delete":
        return editing.delete(record, number("start"), number("end"))
    if operation == "replace":
        return editing.replace(record, number("start"), number("end"),
                               str(params.get("bases", "")))
    if operation == "set_origin":
        return editing.set_origin(record, number("origin"))
    if operation == "delete_feature":
        return editing.delete_feature(
            record, record.feature_at(number("index")))
    if operation == "feature":
        # Only the fields actually sent are changed: a dialog that shows
        # four of them must not blank the rest by omission.
        changes = {k: params[k] for k in editing.FEATURE_FIELDS
                   if params.get(k) is not None}
        return editing.update_feature(
            record, record.feature_at(number("index")), **changes)
    return editing.reverse_complement_record(record)


def describe_edit(operation: str, payload: dict[str, Any]) -> str:
    """A one-line label for an edit, for the history list.

    "insert" three times over tells nobody which insert left the note
    they are reading; "insert 4 at 300" does.  Built from the request
    rather than from prose, so it cannot describe an edit that did not
    happen.
    """
    try:
        start = int(payload.get("start", 0)) + 1
    except (TypeError, ValueError):
        start = 1
    bases = str(payload.get("bases", "") or "")
    if operation == "insert":
        return f"insert {len(bases)} at {start:,}"
    try:
        end = int(payload.get("end", 0))
    except (TypeError, ValueError):
        end = start
    span = f"{start:,}..{end:,}"
    if operation == "delete":
        return f"delete {span}"
    if operation in ("feature", "delete_feature"):
        what = "remove" if operation == "delete_feature" else "edit"
        return f"{what} feature {payload.get('label') or payload.get('index')}"
    if operation == "replace":
        return f"replace {span} with {len(bases)}"
    return f"{operation or 'edit'} {span}"


def edit_json(result, operation: str, can_undo: bool = False,
              label: str = "") -> dict[str, Any]:
    """What the viewer is told after an edit.

    The warnings are not decoration.  A feature that was removed, shortened
    or knocked out of frame is the part of an edit a user does not see on
    the map, so it is reported in the same breath as the success.
    """
    return {
        "operation": operation,
        "label": label or operation,
        "record": record_json(result.record),
        "warnings": list(result.warnings),
        "removed": list(result.removed),
        "truncated": list(result.truncated),
        "origin_shift": result.origin_shift,
        "can_undo": can_undo,
    }


# ---------------------------------------------------------------------------
# Site-directed mutagenesis
# ---------------------------------------------------------------------------


def keep_primers_json(record: Record, start: int, end: int, limit: int,
                      index: int) -> dict[str, Any]:
    """Put one designed pair on the molecule as primer_bind features.

    Designed again here from the same region rather than taken back from
    the browser, for the reason :func:`keep_orfs_json` gives.
    """
    from plasmid import primers as primer_module

    pairs = primer_module.design_primers(record.seq, start, end, limit=limit)
    if not 0 <= index < len(pairs):
        raise ValueError(f"no such primer pair: {index}")

    already = {(f.start, f.end, f.strand)
               for f in record.features if f.type == "primer_bind"}
    taken = {f.label for f in record.features}
    number = 1
    while {f"F{number}", f"R{number}"} & taken:
        number += 1
    added = []
    for feature in primer_module.primers_as_features([pairs[index]], record.seq):
        if (feature.start, feature.end, feature.strand) in already:
            continue
        feature.label = f"{feature.label[0]}{number}"
        feature.qualifiers["label"] = [feature.label]
        added.append(record.add(feature))
    return {"added": [f.label for f in added], "record": record_json(record)}


def mutagenesis_json(
    record: Record,
    start: int,
    end: int,
    new_bases: str,
    strategy: str = "back_to_back",
    limit: int = 3,
) -> dict[str, Any]:
    """Oligos for one change, with the plasmid they are meant to produce.

    The preview is included because the question behind every mutagenesis
    is "will this give me what I think it will": the length of the
    product, and what it does to the features it passes through.  It is
    computed by the edit engine, not described in prose here, so it cannot
    claim something the program would not actually do.
    """
    from plasmid import primers as primer_module
    from plasmid.mutagenesis import Mutation, design_mutagenesis, mutant_record

    conditions = primer_module.DEFAULT_CONDITIONS
    mutation = Mutation(start, end, "".join(str(new_bases).split()).upper())
    designs = design_mutagenesis(record, mutation, strategy=strategy,
                                 limit=limit)
    preview = mutant_record(record, mutation)

    return {
        "mutation": {
            "kind": mutation.kind,
            "describe": mutation.describe(record.seq),
            "start": mutation.start,
            "display_start": mutation.start + 1,
            "end": mutation.end,
            "new_bases": mutation.new_bases,
            "net_change": mutation.net_change,
        },
        "strategy": strategy,
        "conditions": str(conditions),
        "product": {
            "length": len(preview.record.seq),
            "warnings": list(preview.warnings),
            "removed_features": list(preview.removed),
        },
        "designs": [
            {
                "forward": _primer_json(
                    design.forward, conditions,
                    design.annealing_tm(design.forward, conditions)),
                "reverse": _primer_json(
                    design.reverse, conditions,
                    design.annealing_tm(design.reverse, conditions)),
                "mismatched": design.mismatched,
                "product_length": design.product_length,
                "specificity": _specificity_json(design.specificity),
                "tm_difference": round(design.tm_difference, 2),
                "penalty": round(design.penalty, 3),
                # Everything except the second-site warnings, which have
                # their own structured key above.  Printing both put the
                # same sentence on the screen twice, and a warning list
                # that repeats itself is one people learn to skim.
                "warnings": _without_specificity(design, conditions),
            }
            for design in designs
        ],
    }


# ---------------------------------------------------------------------------
# Pasted text
# ---------------------------------------------------------------------------
# Opening a pasted sequence is three questions, not one: which record (a
# paste can hold several), is it circular, and is the program reading it
# the way you meant. Answering them in one silent step is how the wrong
# sequence ends up on screen under the right name, so the preview below
# answers them out loud and the open is a separate call.


def _component_json(record: Record, index: int, feature: Feature) -> dict[str, Any]:
    """One line of the component list: what it is, where, and how big."""
    data = feature_json(record, index, feature)
    length = len(feature.span(record.seq))
    bits = []
    if feature.type:
        bits.append(feature.type)
    bits.append(f"{length:,} bp")
    if feature.strand < 0:
        bits.append("reverse strand")
    data["detail"] = " · ".join(bits)
    data["kind"] = "feature"
    return data


def _orf_components(record: Record, min_aa: int = 60,
                    limit: int = 20) -> list[dict[str, Any]]:
    """Open reading frames, as components.

    A pasted FASTA carries no annotation, and the built-in library is
    short elements only by design -- promoters, tags, RBSs -- so on a bare
    paste it finds six-base motifs and nothing that looks like a gene.
    The reading frames are what a person actually means by "what is in
    this sequence", so they go in the list too, labelled as reading frames
    rather than asserted as genes: the program found a run of codons, it
    did not identify a protein.
    """
    from plasmid.orfs import find_orfs

    try:
        orfs = find_orfs(record, min_aa=min_aa)
    except Exception:  # noqa: BLE001
        return []
    out = []
    for i, orf in enumerate(orfs[:limit]):
        length = orf.end - orf.start
        if length < 0:
            length += len(record.seq)
        out.append({
            "index": i,
            "kind": "orf",
            "label": f"reading frame, {orf.aa_length:,} aa",
            "type": "ORF",
            "style": "gene",
            "start": orf.start,
            "end": orf.end,
            "display_start": orf.start + 1,
            "display_end": orf.end,
            "strand": orf.strand,
            "length": length,
            "wraps_origin": orf.end < orf.start,
            "detail": "ORF · {:,} bp · {:,} aa{}".format(
                length, orf.aa_length,
                " · reverse strand" if orf.strand < 0 else ""),
        })
    return out


def paste_preview(text: str, annotate: bool = True) -> dict[str, Any]:
    """What is in this paste, without opening anything.

    Runs auto-annotation on each candidate so the component list is real
    rather than a promise -- a pasted FASTA carries no features, so the
    library is the only thing that can say what is in it, and saying
    nothing would make the list look empty rather than unsearched.
    """
    from plasmid.annotate import annotate as run_annotate
    from plasmid.io_fasta import read_pasted

    records = read_pasted(text)
    out = []
    for i, record in enumerate(records):
        if annotate:
            try:
                run_annotate(record, replace=True,
                             extra=_reference_library())
            except Exception:  # noqa: BLE001
                # A paste should open even when annotation cannot run on
                # it. An empty component list is a worse answer than a
                # partial one, but both beat a failed open.
                pass
        # Biggest first. Position order puts a six-base polyA signal at
        # the head of the list and a two-kilobase reading frame at the
        # bottom, which is exactly backwards for someone asking what is in
        # a sequence they just pasted.
        features = sorted(record.features,
                          key=lambda f: -len(f.span(record.seq)))
        components = [_component_json(record, j, f)
                      for j, f in enumerate(features)]
        components += _orf_components(record)
        components.sort(key=lambda c: -c["length"])
        out.append({
            "index": i,
            "name": record.seq.name,
            "description": record.description,
            "length": len(record.seq),
            "gc_fraction": record.seq.gc_fraction,
            "circular": record.seq.circular,
            # Whether the topology was stated or merely assumed. A FASTA
            # header can say [topology=circular]; bare bases cannot say
            # anything, and the program should not pretend they did.
            "topology_known": _topology_was_stated(text, record),
            "components": components,
            "feature_count": len(features),
            "orf_count": sum(1 for c in components if c["kind"] == "orf"),
        })
    return {"records": out, "count": len(out)}


def _topology_was_stated(text: str, record: Record) -> bool:
    """Whether the paste said circular or linear, rather than defaulting."""
    from plasmid.io_fasta import looks_like_fasta

    if not looks_like_fasta(text):
        return False
    return record.seq.circular  # only ever set from an explicit header


def open_pasted(text: str, index: int = 0, circular: bool | None = None):
    """Build the chosen record from a paste, with the chosen topology."""
    from plasmid.annotate import annotate as run_annotate
    from plasmid.io_fasta import FastaError, read_pasted

    records = read_pasted(text)
    if not 0 <= index < len(records):
        raise FastaError(
            f"there is no sequence {index + 1} in that paste; it holds "
            f"{len(records)}"
        )
    record = records[index]
    if circular is not None and circular != record.seq.circular:
        # DnaSeq carries its topology, so changing it means a new one.
        # Built from `bases` rather than by mutating, because the features
        # already placed on this record are in the same coordinates either
        # way -- only the arithmetic that wraps the origin changes.
        record.seq = DnaSeq(record.seq.bases, circular=circular,
                            name=record.seq.name)
    try:
        run_annotate(record, replace=True, extra=_reference_library())
    except Exception:  # noqa: BLE001
        pass
    return record


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------


def _assembly_json(assembly) -> dict[str, Any]:
    return {
        "length": len(assembly),
        "circular": assembly.circular,
        "order": list(assembly.order),
        "orientations": list(assembly.orientations),
        "describe": str(assembly),
    }


def golden_gate_json(record: Record, enzyme: str = "BsaI") -> dict[str, Any]:
    """One-pot assembly of this molecule's parts with a Type IIS enzyme."""
    from plasmid.cloning import golden_gate

    try:
        products = golden_gate([record], enzyme=enzyme)
    except (KeyError, ValueError) as exc:
        return {"enzyme": enzyme, "error": str(exc), "products": []}
    return {
        "enzyme": enzyme,
        "products": [_assembly_json(a) for a in products],
        # Saying why nothing came back, rather than showing an empty list
        # that reads as "this does not work".
        "note": "" if products else (
            f"no product: a Golden Gate reaction needs at least two parts "
            f"whose {enzyme} sites face inward and leave matching 4-base "
            f"overhangs. One molecule on its own rarely does."
        ),
    }


def gibson_json(record: Record, enzymes: list[str],
                min_overlap: int = 15) -> dict[str, Any]:
    """Overlap assembly of the fragments this digest produces."""
    from plasmid.cloning import gibson, restriction_fragments

    enzyme_objs = _resolve(enzymes)
    fragments = restriction_fragments(record.seq, enzyme_objs)
    try:
        products = gibson(fragments, min_overlap=min_overlap)
    except (ValueError, TypeError) as exc:
        return {"error": str(exc), "products": [], "fragments": len(fragments)}
    return {
        "fragments": len(fragments),
        "min_overlap": min_overlap,
        "products": [_assembly_json(a) for a in products],
        "note": "" if products else (
            f"no product: Gibson assembly joins fragments that already share "
            f"at least {min_overlap} bases of sequence at their ends. "
            f"Restriction fragments of one molecule usually do not."
        ),
    }


# ---------------------------------------------------------------------------
# One enzyme, in full
# ---------------------------------------------------------------------------


def _cut_diagram(enzyme) -> dict[str, str]:
    """The recognition site with the cut drawn on both strands.

        G^AATTC          GGTCTC(N)1          CCCGGG
        CTTAA^G          CCAGAG(N)5          GGGCCC

    Drawn rather than described because "cut_top=1, cut_bottom=5" is a
    fact about the data structure and "G^AATTC / CTTAA^G" is a fact about
    the molecule.  One of those tells you what the ends will look like.
    """
    site = enzyme.site
    # The complement, NOT the reverse complement. The bottom strand is
    # written 3'->5' under the top so the two line up base for base, and
    # laid out that way it is the plain complement. Reverse-complementing
    # draws a palindromic site as its own mirror image -- EcoRI comes out
    # "G^AATTC" twice instead of "G^AATTC / CTTAA^G" -- which hides the
    # stagger that is the whole point of the picture.
    bottom = reverse_complement(site)[::-1]
    if enzyme.cuts_outside_site:
        # The cut is past the end of the site; mark how far, rather than
        # padding the diagram with a run of N that nobody can count.
        away_top = enzyme.cut_top - len(site)
        away_bottom = enzyme.cut_bottom - len(site)
        return {
            "top": f"5'-{site}(N){away_top}-3'",
            "bottom": f"3'-{bottom}(N){away_bottom}-5'",
            "note": (f"cuts {away_top} base{'' if away_top == 1 else 's'} "
                     f"past the recognition site on the top strand and "
                     f"{away_bottom} on the bottom"),
        }
    top_cut = max(0, min(enzyme.cut_top, len(site)))
    # Both cuts are counted from the left in top-strand coordinates, and
    # the bottom strand is drawn in those same columns, so the mark goes
    # at cut_bottom as it stands.
    bottom_cut = max(0, min(enzyme.cut_bottom, len(site)))
    return {
        "top": f"5'-{site[:top_cut]}^{site[top_cut:]}-3'",
        "bottom": f"3'-{bottom[:bottom_cut]}^{bottom[bottom_cut:]}-5'",
        "note": "",
    }


def _overhang_seq(enzyme) -> str:
    """The single-stranded bases the cut leaves, as bases.

    Blunt is the empty string, and a Type IIS enzyme's overhang depends
    on the sequence it happens to cut in -- there is no fixed answer to
    give here, so it gives none.
    """
    if enzyme.cuts_outside_site or enzyme.overhang == 0:
        return ""
    low, high = sorted((enzyme.cut_top, enzyme.cut_bottom))
    return enzyme.site[low:high]


def _context(mol: DnaSeq, site, flank: int = 12) -> dict[str, Any]:
    """The sequence around one cut, with the cut marked.

    This is the "what does it actually cut here" question, answered for
    this molecule rather than in the abstract, and given in a form that
    can be copied into an order form or a notebook.
    """
    n = len(mol)
    start = site.start
    length = len(site.enzyme.site)
    left = "".join(mol.bases[(start - flank + i) % n] for i in range(flank)) \
        if mol.circular or start - flank >= 0 else mol.bases[max(0, start - flank):start]
    recognition = "".join(mol.bases[(start + i) % n] for i in range(length))
    right_from = start + length
    right = "".join(mol.bases[(right_from + i) % n] for i in range(flank)) \
        if mol.circular or right_from + flank <= n else mol.bases[right_from:right_from + flank]
    return {
        "position": site.label_position(mol) + 1,
        "strand": site.strand,
        "left": left,
        "recognition": recognition,
        "right": right,
        "with_context": f"{left} {recognition} {right}",
        "overhang": site.overhang_seq(mol),
    }


def enzyme_detail_json(record: Record, name: str,
                       position: int | None = None) -> dict[str, Any]:
    """Everything known about one enzyme, plus what it does here."""
    enzyme = get_enzyme(name)
    mol = record.seq
    sites = find_sites(mol, [enzyme])
    fragments = digest(mol, [enzyme]) if sites else []

    return {
        "name": enzyme.name,
        "site": enzyme.site,
        "site_length": enzyme.site_length,
        "cut_top": enzyme.cut_top,
        "cut_bottom": enzyme.cut_bottom,
        "end_type": enzyme.end_type,
        # Signed length: positive is a 5' overhang, negative a 3' one,
        # zero blunt. The bases themselves are more use at the bench, so
        # both go out and the page shows the bases.
        "overhang": enzyme.overhang,
        "overhang_seq": _overhang_seq(enzyme),
        "type_iis": enzyme.cuts_outside_site,
        "palindromic": enzyme.is_palindromic,
        "degenerate": enzyme.is_degenerate,
        "isoschizomers": list(enzyme.isoschizomers),
        "blocked_by": list(enzyme.blocked_by),
        "supplier_note": enzyme.supplier_note,
        "suppliers": list(enzyme.suppliers),
        "available": enzyme.available,
        "organism": enzyme.organism,
        "verified": enzyme.verified,
        "curated": enzyme.name in ENZYMES,
        "source": VALIDATED_AGAINST if enzyme.name in ENZYMES else expanded_source(),
        "diagram": _cut_diagram(enzyme),
        # Reaction conditions are each supplier's own product data and are
        # not in REBASE, so there is nothing here to show unless somebody
        # has loaded a buffer table. Saying "not recorded" is the whole
        # point: a guessed buffer is a failed digest or star activity at
        # the bench, and this program would rather be silent than wrong.
        "buffers": _buffer_json(enzyme),
        "methylation": _methylation_json(enzyme),
        "star_activity": enzyme.star_activity,
        "neb": _neb_json(name),
        "star_note": STAR_NOTE if enzyme.star_activity else "",
        "sites": [_context(mol, s) for s in sites],
        "site_count": len(sites),
        "selected_position": position,
        "fragments": [
            {"length": f.length, "start": f.start, "end": f.end}
            for f in fragments
        ],
    }


def _buffer_json(enzyme) -> dict[str, Any]:
    """Reaction conditions, as far as they are known.

    REBASE's buffer table gives the buffer each supplier recommends.
    It does not give incubation temperature, heat inactivation, or how
    well the enzyme works in the OTHER buffers -- which is the number a
    double digest turns on. So this says what it has and names what it
    does not, rather than letting a reader assume the recommended
    buffer is the only fact there is.
    """
    if not enzyme.buffers:
        return {
            "known": False,
            "why": (
                "No recommended buffer is recorded for this enzyme. "
                "Check the supplier's catalogue entry."
            ),
        }
    return {
        "known": True,
        "buffers": [{"supplier": supplier, "buffer": buffer}
                    for supplier, buffer in enzyme.buffers],
        "missing": (
            "Incubation temperature, heat inactivation and activity in "
            "the other buffers are not in REBASE's table. For a double "
            "digest, check the supplier's activity chart."
        ),
    }


#: Said once, where star activity is reported, and said the same way
#: whether or not this enzyme is on the list -- because the list is of
#: what was looked for and found, not of what is safe.
STAR_NOTE = (
    "Star activity is cleavage at sequences one base off the "
    "recognition site, under conditions the enzyme was not meant for: "
    "low ionic strength, high pH, Mn2+ in place of Mg2+, or too much "
    "glycerol or DMSO. It has been seen experimentally for this "
    "enzyme. Most enzymes have never been tested for it, so its "
    "absence elsewhere in this table means nothing either way."
)


def _neb_json(name: str) -> dict[str, Any]:
    """NEB's row for this enzyme, if they chart it.

    Carried under its own key, and labelled with the company, because
    these numbers are one supplier's and do not transfer. "r3.1" is
    not a buffer anyone else sells.
    """
    entry = neb.get(name)
    if entry is None:
        return {
            "charted": False,
            "why": (
                "New England Biolabs does not chart this enzyme. That "
                "says nothing about the other thirteen suppliers, who "
                "publish their own activity tables."
            ),
        }
    return {
        "charted": True,
        "supplier": "New England Biolabs",
        "supplied": entry.supplied,
        "activity": [
            {"buffer": a.buffer, "percent": a.percent, "label": a.label,
             "star": a.star, "usable": a.usable,
             "alternative": a.alternative}
            for a in entry.activity
        ],
        "incubation": f"{entry.incubation_c}\u00b0C",
        "heat_inactivation": entry.heat_inactivation_label,
        "diluent": entry.diluent,
        "methylation": [{"system": s, "verdict": v}
                        for s, v in entry.methylation],
        "hf_available": entry.hf_available,
        "notes": list(entry.note_text),
        "approximate": (
            "NEB states these values are approximate. They were "
            "measured on each enzyme's own unit assay substrate."
        ),
    }


def single_digest_json(name: str) -> dict[str, Any]:
    """Which buffer to cut one enzyme in, and at what temperature.

    A single digest has a buffer question too, and it has a simple
    answer: the buffer NEB supplies the enzyme with, which is the one
    its 100% is measured against.  Sometimes that buffer is the
    enzyme's own -- EcoRI ships with NEBuffer EcoRI/SspI, which is not
    one of the four on the chart -- and saying "rCutSmart, 50%"
    because that is the best of the four would be answering a
    different question.

    The four standard buffers are still listed underneath, because
    that is what you read before adding a second enzyme, and because
    a 50% with a star beside it is the reason a digest that "should
    have worked" did not.
    """
    entry = neb.get(name)
    if entry is None:
        return {
            "kind": "single",
            "answerable": False,
            "missing": [name],
            "why": (
                f"{name} is not in NEB's chart, so there is no measured "
                f"activity to report. Only NEB's own enzymes are charted "
                f"here."
            ),
        }

    options = [
        {
            "buffer": a.buffer,
            "label": a.label,
            "percent": a.percent,
            "star": a.star,
            "usable": a.usable,
            "supplied": a.buffer == entry.supplied,
            "warning": "star activity" if a.star else "",
        }
        for a in entry.activity
    ]
    supplied = next((o for o in options if o["supplied"]), None)
    return {
        "kind": "single",
        "answerable": True,
        "enzyme": name,
        "supplied": entry.supplied,
        "options": options,
        "recommended": entry.supplied,
        "verdict": f"Cut {name} in {entry.supplied}.",
        # Which is the enzyme's own buffer rather than one of the four
        # on the chart -- worth saying, because it is the line people
        # skip when they reach for CutSmart out of habit.
        "own_buffer": supplied is None,
        "temperature": {
            "incubation": f"{entry.incubation_c}\u00b0C",
            "note": "" if entry.incubation_c == 37 else (
                f"{name} is incubated at {entry.incubation_c}\u00b0C, not "
                f"the usual 37\u00b0C."
            ),
        },
        "heat_inactivation": entry.heat_inactivation_label,
        "notes": list(entry.note_text),
        "supplier": "New England Biolabs",
        "approximate": (
            "NEB states these values are approximate, so where two "
            "buffers are close the choice can turn on something this "
            "table does not know."
        ),
    }


def double_digest_json(first: str, second: str) -> dict[str, Any]:
    """Can these two be cut in one tube, and in which buffer?

    The question this whole chart exists for, and it is not answered
    by picking the highest pair of percentages. EcoRI and BamHI both
    read 100% in NEBuffer r2.1, and both carry a star warning there;
    the right answer is r3.1, where one of them only manages 50%. A
    buffer an enzyme misbehaves in is not a candidate.

    Incubation temperature is checked separately. Two enzymes can
    agree perfectly on buffer and still not share a tube, because one
    wants 37 degrees and the other 65.
    """
    one, two = neb.get(first), neb.get(second)
    missing = [n for n, e in ((first, one), (second, two)) if e is None]
    if missing:
        return {
            "kind": "double",
            "answerable": False,
            "missing": missing,
            "why": (
                f"{' and '.join(missing)} not in NEB's chart, so there "
                f"is no measured activity to compare. Only NEB's own "
                f"enzymes are charted here."
            ),
        }

    options = []
    for a, b in neb.shared_buffers(first, second):
        options.append({
            "buffer": a.buffer,
            "first": {"label": a.label, "star": a.star,
                      "percent": a.percent},
            "second": {"label": b.label, "star": b.star,
                       "percent": b.percent},
            "both_work": a.usable and b.usable,
            "warning": ("star activity" if (a.star or b.star) else ""),
        })

    workable = [o for o in options if o["both_work"]]
    same_temperature = one.incubation_c == two.incubation_c
    return {
        "kind": "double",
        "answerable": True,
        "first": first,
        "second": second,
        "options": options,
        "recommended": workable[0]["buffer"] if workable else "",
        "verdict": (
            f"Cut both in {workable[0]['buffer']}."
            if workable else
            "No single NEB buffer runs both well. Digest sequentially, "
            "cleaning up in between, or cut the one needing the lower "
            "salt first and add the second with more salt."
        ),
        "temperature": {
            "agree": same_temperature,
            "first": f"{one.incubation_c}\u00b0C",
            "second": f"{two.incubation_c}\u00b0C",
            "note": "" if same_temperature else (
                f"{first} wants {one.incubation_c}\u00b0C and {second} "
                f"wants {two.incubation_c}\u00b0C. A shared buffer does "
                f"not make these one reaction -- digest in sequence."
            ),
        },
        "heat_inactivation": {
            "first": one.heat_inactivation_label,
            "second": two.heat_inactivation_label,
        },
        "supplier": "New England Biolabs",
        "approximate": (
            "NEB states these values are approximate, so where two "
            "buffers are close the choice can turn on something this "
            "table does not know."
        ),
    }


def _methylation_json(enzyme) -> dict[str, Any]:
    """What methylation does to this enzyme, where it has been tested.

    A system that was never tested is absent rather than reported as
    safe: REBASE's own header spells out that its "-" means not tested,
    and the two readings lead to opposite decisions at the bench.

    This is the column that answers a question the sequence cannot.
    GGATCC always contains GATC, so overlap alone marks BamHI as
    Dam-sensitive -- and it is not: the table reads Dam:cut. MboI and
    Sau3AI recognise the very same GATC and differ, blocked against
    cut. There is nothing to compute here, only something to look up.
    """
    return {
        "tested": [{"system": system, "verdict": verdict}
                   for system, verdict in enzyme.methylation],
        "blocked_by": list(enzyme.blocked_by),
        "note": (
            "Only systems that were actually tested are listed. A system "
            "that is not here was not tested, which is not the same as "
            "not blocking."
        ) if enzyme.methylation else "",
    }


def cloning_scheme_svg(query: dict[str, list[str]]) -> str:
    """The cloning as one picture, from whatever has been decided.

    Takes numbers rather than molecules because the three parts are
    decided in three different steps, and a step must be able to draw
    what it knows without waiting for the ones after it.
    """
    from plasmid.scheme import Piece, cloning_scheme

    def one(name: str, fallback: str = "") -> str:
        return query.get(name, [fallback])[0]

    def num(name: str) -> int | None:
        raw = one(name)
        return int(raw) if raw.isdigit() else None

    backbone_len = num("blen")
    if backbone_len is None:
        return cloning_scheme(None, None)
    backbone = Piece(backbone_len, one("bleft"), one("bright"),
                     one("bname"), one("blstrand"), one("brstrand"),
                     one("blover"), one("brover"))

    insert_len = num("ilen")
    insert = (None if insert_len is None
              else Piece(insert_len, one("ileft"), one("iright"),
                         one("iname"), one("ilstrand"), one("irstrand"),
                         one("ilover"), one("irover")))
    return cloning_scheme(backbone, insert, num("plen"),
                          dropped=num("dropped") or 0)

# ---------------------------------------------------------------------------
# Keeping a result
# ---------------------------------------------------------------------------
#
# Every window here used to end at the screen.  A digest said which
# bands would run, a PCR said which product the pair makes, and then
# the only way to carry either into the next experiment was to copy
# coordinates out by hand and cut the sequence again somewhere else.
# That is where the mistakes are.  What these build is the thing the
# window was about -- the fragment, the amplicon -- as a molecule of
# its own, annotated, ready to be the next window's input.


def digest_fragment_record(
    record: Record, names: list[str], index: int,
    dna_source: str | None = None,
) -> Record:
    """One band off the gel, as a molecule of its own.

    ``index`` counts the fragments the way the window lists them, which
    is the order :func:`plasmid.digest.digest` returns them in, so a row
    and the molecule it opens cannot come apart.

    The fragment is linear whatever the molecule was: cutting a circle
    is what opened it.  Features a cut went through are left off rather
    than trimmed to the fragment's edge -- half a CDS annotated as a
    whole one is worse than no annotation at all.
    """
    from plasmid import methylation as meth
    from plasmid.construct import carry

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    # With methylation applied, as everywhere else here: the fragment
    # you can keep has to be one of the fragments the gel would show.
    fragments = digest(record.seq, enzymes, src.key)
    if not fragments:
        raise ValueError(
            f"{' + '.join(e.name for e in enzymes) or 'that'} does not cut "
            f"this molecule, so there is no fragment to keep")
    if not 0 <= index < len(fragments):
        raise ValueError(f"no fragment {index + 1} in this digest")

    frag = fragments[index]
    n = len(record.seq)
    # subseq(start, start) is the empty slice by design.  A circle cut
    # once is opened rather than divided, so its one fragment runs the
    # whole way round and has to be read the long way.
    bases = (record.seq.rotated(frag.start).bases
             if record.seq.circular and frag.length == n
             else record.seq.subseq(frag.start, frag.end))

    left = frag.left_enzyme or "end"
    right = frag.right_enzyme or "end"
    # A shared cut is named "BamHI/BglII"; a slash is a path separator
    # on both platforms this runs on, and the name becomes a file name.
    name = f"{record.name}-{left}-{right}-{frag.length}bp".replace("/", "+")

    kept, _ = carry(record.seq, list(record.shown_features()),
                    (frag.start, frag.end), 0, False, frag.length)
    return Record(
        DnaSeq(bases, circular=False, name=name),
        features=kept,
        description=(
            f"{frag.length:,} bp {left} to {right} fragment of "
            f"{record.name}, cut with "
            f"{' + '.join(e.name for e in enzymes)}"
        ),
    )


def pcr_product_record(
    record: Record, forward: str, reverse: str, index: int = 0,
    conditions: "primers.Conditions | None" = None,
    forward_name: str = "", reverse_name: str = "",
) -> Record:
    """The amplicon as a molecule of its own.

    ``index`` counts the products the way :func:`pcr_json` lists them,
    so the band picked on screen is the band that opens.

    The 5' tails are in it, because they end up in the amplicon -- that
    is what a tail is for.  Both primers are annotated where they sit
    on the product: a band on a gel does not say which end was which,
    and a record that will be cut with the site in a tail should.
    """
    from plasmid import primers as primer_module
    from plasmid.construct import carry

    products = primer_module.pcr(record.seq, forward, reverse)
    if not products:
        raise ValueError("this pair makes no product on this molecule")
    if not 0 <= index < len(products):
        raise ValueError(f"no product {index + 1} in this reaction")

    product = products[index]
    f, r = product.forward, product.reverse
    n = len(record.seq)
    span = ((product.end - product.start) % n or n) if record.seq.circular \
        else product.end - product.start
    # The template's first base sits past the forward primer's tail,
    # which is in the amplicon but nowhere on the molecule, so the tail
    # is the offset every carried feature moves by.
    kept, _ = carry(record.seq, list(record.shown_features()),
                    (product.start, product.end), f.tail, False, span)

    length = len(product.seq)
    built = Record(
        DnaSeq(product.seq, circular=False,
               name=f"{record.name}-amplicon-{length}bp"),
        features=kept,
        description=(
            f"{length:,} bp PCR product of {record.name}, "
            f"{product.start + 1}..{product.end}"
        ),
    )
    # The oligos themselves.  A tail is part of the primer and part of
    # the product, so the feature covers the whole oligo; it is not
    # part of the binding site, which is why the template's features
    # were offset by it and these are not.
    built.add(Feature(start=0, end=len(f.primer), strand=1,
                      type="primer_bind",
                      label=forward_name or "forward primer"))
    built.add(Feature(start=length - len(r.primer), end=length, strand=-1,
                      type="primer_bind",
                      label=reverse_name or "reverse primer"))
    return built

# ---------------------------------------------------------------------------
def digest_fragments_fasta(
    record: Record, names: list[str], dna_source: str | None = None,
) -> str:
    """Every band off the gel, in one FASTA file.

    Exporting from a tool window used to hand back the molecule the
    window was pointed at, which after a digest is the one thing the
    person did not ask for: they cut it, and got the uncut circle back.
    This writes what the digest actually made.  FASTA because a digest
    usually makes several pieces and one GenBank file holds one record;
    a single piece worth annotating is better kept with Open, which
    gives it a tab of its own.
    """
    from plasmid import methylation as meth
    from plasmid.io_fasta import write_fasta

    enzymes = _resolve(names)
    src = meth.source(dna_source)
    pieces = digest(record.seq, enzymes, src.key)
    if not pieces:
        raise ValueError(
            f"{' + '.join(e.name for e in enzymes) or 'that'} does not cut "
            f"this molecule, so there is nothing to export")
    return write_fasta([
        digest_fragment_record(record, names, i, dna_source)
        for i in range(len(pieces))
    ])


def pcr_products_fasta(
    record: Record, forward: str, reverse: str,
    forward_name: str = "", reverse_name: str = "",
) -> str:
    """Every product of the reaction, in one FASTA file.

    The same reasoning as :func:`digest_fragments_fasta`: a pair that
    primes in more than one place makes more than one band, and the
    person who wants them wants all of them.
    """
    from plasmid import primers as primer_module
    from plasmid.io_fasta import write_fasta

    products = primer_module.pcr(record.seq, forward, reverse)
    if not products:
        raise ValueError("this pair makes no product on this molecule")
    return write_fasta([
        pcr_product_record(record, forward, reverse, i,
                           forward_name=forward_name,
                           reverse_name=reverse_name)
        for i in range(len(products))
    ])


# A result as text
# ---------------------------------------------------------------------------
#
# Plain text, not HTML or a spreadsheet: it has to paste into a lab
# notebook, an email and a terminal without carrying a stylesheet with
# it, and be readable in ten years by whatever opens a .txt.  Every
# report is built from the same call the window draws itself from, so
# the numbers in the file are the numbers that were on the screen and
# the two cannot drift apart.


#: Where a report's prose wraps.  Narrow enough to paste into a
#: notebook, an email or a terminal without being re-flowed by any of
#: them, which is the one thing that would scramble the tables.
REPORT_WIDTH = 72


def _table(rows: list[list[str]], right: "set[int] | frozenset[int]" = frozenset()
           ) -> list[str]:
    """Fixed-width columns, indented two spaces.

    A column of lengths is only readable when the digits line up, which
    is the whole reason this is not comma-separated.

    Whatever prose a table carries is in its last column, and one long
    value there would otherwise set the width of every row -- twenty
    enzyme names on the Enzymes line pushed the whole report off the
    page.  That column wraps under itself and the rest keep their
    shape.  A value with nowhere to break, a sequence, is left
    over-long rather than cut: a broken sequence is a wrong one.
    """
    import textwrap

    if not rows:
        return []
    columns = len(rows[0])
    width = [max(len(row[i]) for row in rows) for i in range(columns)]
    room = max(24, REPORT_WIDTH - 2 - sum(width[:-1]) - 2 * (columns - 1))
    width[-1] = min(width[-1], room)
    out = []
    for row in rows:
        fixed = [cell.rjust(width[i]) if i in right else cell.ljust(width[i])
                 for i, cell in enumerate(row[:-1])]
        pieces = textwrap.wrap(row[-1], width=room) or [""]
        tail = (pieces[0].rjust(width[-1]) if columns - 1 in right
                else pieces[0])
        out.append(("  " + "  ".join([*fixed, tail])).rstrip())
        pad = " " * (2 + sum(len(cell) + 2 for cell in fixed))
        for piece in pieces[1:]:
            out.append((pad + piece).rstrip())
    return out


def _heading(text: str, rule: str = "-") -> list[str]:
    return ["", text, rule * len(text)]


def _wrap(prose: str, indent: str = "  ") -> list[str]:
    """Prose at a fixed width.  Tables are never sent through this:
    their alignment is the information."""
    import textwrap

    return textwrap.wrap(prose, width=REPORT_WIDTH,
                         initial_indent=indent,
                         subsequent_indent=indent) or [""]


def _report(title: str, body: list[str], note: str = "") -> str:
    """Wrap a report in what says where it came from.

    Dated, because a digest of a plasmid that has since been edited is
    a different digest, and a page in a notebook with no date on it
    cannot be placed.  Named, because a file found later should say
    which program's arithmetic it is.
    """
    import datetime

    today = datetime.date.today().strftime("%d %B %Y").lstrip("0")
    lines = [title, "=" * len(title), ""]
    lines += body
    lines += ["", "-" * REPORT_WIDTH,
              f"PlasmidStudio {__version__} \u00b7 {today}"]
    if note:
        lines += _wrap(note, indent="")
    return "\n".join(lines).rstrip() + "\n"


#: Where the numbers in these reports come from, said once per file.
#: A report quoting buffer percentages without saying whose they are
#: invites them being taken for measurements made here.
ENZYME_CREDIT = ("Recognition sites from REBASE; buffer and incubation "
                 "data from New England Biolabs.")


def digest_report(record: Record, names: list[str],
                  dna_source: str | None = None) -> str:
    """The digest as text for a notebook.

    Built from :func:`workbench_json`, so the fragment lengths, the
    bands and the buffer advice are the same ones the window showed.
    """
    d = workbench_json(record, names, dna_source)
    mol = d["molecule"]
    meth = d["methylation"] or {}
    enzymes = " + ".join(d["enzymes"]) or "none chosen"

    head = [
        ["Molecule", f"{mol['name'] or 'unnamed'}"],
        ["", f"{mol['length']:,} bp, "
             f"{'circular' if mol['circular'] else 'linear'}"],
        ["Enzymes", enzymes],
        ["DNA from", meth.get("source_label", "")],
    ]

    if d["uncut"]:
        body = _table(head)
        body += [""] + _wrap(
            f"{enzymes} does not cut this molecule, so there is nothing "
            f"to run.")
        if meth.get("site_count") and not meth.get("cutting"):
            body += _wrap(
                f"There {'is' if meth['site_count'] == 1 else 'are'} "
                f"{meth['site_count']} "
                f"site{'' if meth['site_count'] == 1 else 's'} in the "
                f"sequence, but methylation in "
                f"{meth.get('source_label', 'this host')} blocks "
                f"{'it' if meth['site_count'] == 1 else 'every one'}. "
                f"Grown in a strain without it, the digest works.")
        return _report(f"Restriction digest \u2014 {mol['name'] or 'molecule'}",
                       body, ENZYME_CREDIT)

    fragments = d["fragments"]
    body = _table(head + [
        ["Cuts", f"{d['cuts']}"],
        ["Fragments", f"{len(fragments)}"],
        ["Bands on a gel", f"{len(d['gel'])}"],
    ])
    if d["linearised"]:
        body += [""] + _wrap(
            "One cut in a circle: this opens the molecule rather than "
            "dividing it.")

    body += _heading("Fragments")
    rows = [["", "Length", "Left end", "Right end"]]
    for i, f in enumerate(fragments, 1):
        rows.append([f"{i}", f"{f['length']:,}",
                     f["left_enzyme"] or "molecule end",
                     f["right_enzyme"] or "molecule end"])
    rows.append(["", f"{sum(f['length'] for f in fragments):,}", "total", ""])
    body += _table(rows, right={1})

    body += _heading("Gel")
    body += [f"  Ladder: {d['ladder']['name']}"]
    if d["ladder"]["why"]:
        body += _wrap(d["ladder"]["why"])
    band_rows = []
    for band in d["gel"]:
        # A co-migrating pair runs as one brighter band, and saying
        # "two bands" for it promises a gel nobody will see.
        band_rows.append([
            f"{band['size']:,} bp",
            "" if band["fragments"] == 1
            else f"{band['fragments']} fragments together "
                 f"({', '.join(f'{x:,}' for x in band['lengths'])})"])
    body += _table(band_rows, right={0})

    conditions = d["conditions"]
    if conditions and conditions.get("answerable"):
        body += _heading("Reaction")
        body += _wrap(conditions["verdict"])
        if conditions["kind"] == "single":
            temp = conditions["temperature"]
            body += _wrap(f"Incubate at {temp['incubation']}.")
            if temp["note"]:
                body += _wrap(temp["note"])
            body += _wrap(
                f"Heat inactivation: {conditions['heat_inactivation']}.")
            for note in conditions["notes"]:
                body += _wrap(note)
        else:
            temp = conditions["temperature"]
            body += (_wrap(f"Both at {temp['first']}.") if temp["agree"]
                     else _wrap(temp["note"]))
            heat = conditions["heat_inactivation"]
            body += _wrap(
                f"Heat inactivation: {conditions['first']} {heat['first']}, "
                f"{conditions['second']} {heat['second']}.")
            starred = [o["buffer"] for o in conditions["options"]
                       if o["both_work"] and o["warning"]]
            if starred:
                body += _wrap(
                    f"Star activity is reported in {', '.join(starred)}.")
        body += _wrap(conditions["approximate"])
    elif conditions:
        body += _heading("Reaction")
        body += _wrap(conditions["why"])

    if meth.get("notes"):
        body += _heading("Methylation")
        for note in meth["notes"]:
            body += _wrap(note)

    return _report(f"Restriction digest \u2014 {mol['name'] or 'molecule'}",
                   body, ENZYME_CREDIT)


def pcr_report(record: Record, forward: str, reverse: str,
               conditions: "primers.Conditions | None" = None,
               forward_name: str = "", reverse_name: str = "") -> str:
    """The reaction as text for a notebook.

    Every product, not just the intended one: a second band is usually
    the thing worth writing down, and a report that quietly listed the
    first would read as a clean reaction.
    """
    d = pcr_json(record, forward, reverse, conditions)
    fname = forward_name or "Forward"
    rname = reverse_name or "Reverse"

    body = _table([
        ["Template", f"{record.name}"],
        ["", f"{len(record.seq):,} bp, "
             f"{'circular' if record.seq.circular else 'linear'}"],
        ["Products", f"{d['count']}"],
    ])
    body += [""] + _wrap(f"Melting temperatures at {d['conditions']}.")

    body += _heading("Primers")
    rows = [["", "Name", "Length", "GC", "Sequence (5'\u21923')"]]
    for label, name, oligo in (("Forward", fname, d["forward_oligo"]),
                               ("Reverse", rname, d["reverse_oligo"])):
        rows.append([label, name, f"{oligo['length']} nt",
                     f"{round(oligo['gc'] * 100)}%", oligo["seq"]])
    body += _table(rows, right={2, 3})

    if not d["products"]:
        body += [""] + _wrap("This pair makes no product on this template.")
        return _report(f"PCR \u2014 {record.name}", body)

    body += _heading("Products")
    rows = [["", "Length", "On the template", "Tm forward", "Tm reverse",
             "Mismatches"]]
    for i, p in enumerate(d["products"], 1):
        mism = p["forward_mismatches"] + p["reverse_mismatches"]
        rows.append([f"{i}", f"{p['length']:,} bp",
                     f"{p['display_start']:,}\u2026{p['end']:,}",
                     f"{p['forward_tm']} \u00b0C",
                     f"{p['reverse_tm']} \u00b0C",
                     "none" if not mism else f"{mism}"])
    body += _table(rows, right={1, 3, 4, 5})

    if d["count"] > 1:
        body += [""] + _wrap(
            f"{d['count']} products: this pair is not specific to one site "
            f"on this template, and the gel will show more than one band.")

    # The annealing temperature is a property of the intended product,
    # so it is quoted under it rather than beside the oligos, where a
    # tailed primer's full-length Tm would be the wrong number.
    for i, p in enumerate(d["products"], 1):
        head = f"Product {i} \u2014 {p['length']:,} bp"
        body += _heading(head, "\u00b7")
        lower = min(p["forward_tm"], p["reverse_tm"])
        rows = [["GC", f"{round(p['gc'] * 100)}%"],
                ["Anneal", f"{lower} \u00b0C"]]
        if p["forward_tail"] or p["reverse_tail"]:
            rows.append(["5' tails",
                         f"{p['forward_tail']} nt on {fname}, "
                         f"{p['reverse_tail']} nt on {rname}"])
        body += _table(rows)
        body += [""] + _wrap(
            f"{lower} \u00b0C is the lower of the two primers, so it sets "
            f"the annealing step; the usual start is a few degrees below "
            f"it.")
        if p["forward_tail"] or p["reverse_tail"]:
            body += _wrap(
                "A 5' tail is in the oligo and in this product but nowhere "
                "on the template, so it is not counted as a mismatch and "
                "not included in the melting temperature above.")
        if p["features"]:
            body += ["", "  Carried into the product:"]
            body += _table([["", g["label"] or g["type"], g["type"],
                             f"{g['display_start']:,}\u2026{g['end']:,}"]
                            for g in p["features"]])
        if p["broken"]:
            body += [""] + _wrap(
                f"A primer lands inside these, so the product holds only "
                f"part of {'it' if len(p['broken']) == 1 else 'them'}: "
                f"{', '.join(p['broken'])}.")

    body += _heading("Gel")
    body += [f"  Ladder: {d['ladder']['name']}"]
    if d["ladder"]["why"]:
        body += _wrap(d["ladder"]["why"])
    body += _table([[f"{band['size']:,} bp",
                     "" if band["products"] == 1
                     else f"{band['products']} products together"]
                    for band in d["gel"]], right={0})

    return _report(f"PCR \u2014 {record.name}", body)


def cloning_report(
    vector: Record, vector_names: list[str], vector_piece: int | None,
    insert: Record, insert_names: list[str], insert_piece: int | None,
    insert_type: str = "", insert_label: str = "",
    orientation: int = 0,
) -> str:
    """The cloning as text for a notebook: the design and the bench steps.

    The warnings come out with it.  They are the part that decides
    whether the reaction works, and a protocol printed without them is
    the protocol somebody follows.
    """
    d = restriction_cloning_json(
        vector, vector_names, vector_piece, insert, insert_names,
        insert_piece, insert_type=insert_type, insert_label=insert_label,
        orientation=orientation)

    head = [
        ["Vector", f"{d['vector']['name'] or 'unnamed'}, cut with "
                   f"{' + '.join(d['vector']['enzymes']) or 'nothing yet'}"],
        ["Insert", f"{d['insert']['name'] or 'unnamed'}, cut with "
                   f"{' + '.join(d['insert']['enzymes']) or 'nothing yet'}"],
    ]

    if not d["ready"]:
        body = _table(head)
        body += [""] + _wrap(d["why"] or "The design is not finished.")
        return _report("Restriction cloning", body, ENZYME_CREDIT)

    product = d["product"]
    # One table, so the labels read as one column. Which way round the
    # insert goes in is here rather than in the warnings: it is a fact
    # about the design, and it is the one that decides how many
    # colonies have to be checked.
    body = _table(head + [
        ["Product", f"{product['name']}"],
        ["", f"{product['length']:,} bp, "
             f"{'circular' if product['circular'] else 'linear'}"],
        ["Grew by", f"{product['grew_by']:+,} bp on the "
                    f"{product['vector_length']:,} bp vector"],
        ["Orientation", "directional \u2014 one way round only"
                        if d["directional"] else
                        "either way round"],
    ])

    body += _heading("The join")
    for join in d["junctions"]:
        body += _wrap(
            f"{join['title']}: {join['left']['label']} to "
            f"{join['right']['label']} \u2014 "
            f"{'anneals' if join['anneals'] else 'does not anneal'}.")

    if d["warnings"]:
        body += _heading("Before you start")
        for w in d["warnings"]:
            body += _wrap(w["text"])
            body += [""]
        body.pop()

    if d["protocol"]:
        body += _heading("Protocol")
        for i, step in enumerate(d["protocol"], 1):
            body += [f"  {i}. {step['title']}"]
            body += _wrap(step["text"], indent="     ")
        body += [""] + _wrap(
            "These are standard recipes, not findings about these "
            "molecules. Check them against your own.")

    if product.get("features"):
        body += _heading("Features on the product")
        body += _table([["", f["label"] or f["type"], f["type"],
                         f"{f['start'] + 1:,}\u2026{f['end']:,}"]
                        for f in product["features"]])
    if product.get("broken"):
        body += [""] + _wrap(
            "A cut went through these, so the product holds only part of "
            "them: " + ", ".join(f["label"] or f["type"]
                                 for f in product["broken"]) + ".")

    return _report("Restriction cloning", body, ENZYME_CREDIT)


