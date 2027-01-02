"""Dependency-free GenBank import/export.

Scope
-----
This parser supports the flat-file constructs that plasmid and linear
records actually use.  It is not a complete INSDC implementation, and it
does not try to be: the aim is a faithful round trip of the records a
cloning lab handles, with anything it cannot model preserved rather than
dropped.

Coordinates
-----------
GenBank is 1-based inclusive; the engine is 0-based half-open.  The
conversion happens here and nowhere else (see seq.py).

Origin-spanning features
------------------------
A feature crossing the origin of a circular molecule is written by GenBank
as a join whose first segment ends at the last base and whose second begins
at base 1::

    misc_feature    join(5200..5386,1..240)

That is the single most important location form for plasmid work -- a
replication origin or a resistance marker placed across position 1 is
routine -- so it is detected and collapsed into the engine's wrapping
representation (``start > end``).  Earlier versions of this module rejected
the form and discarded the feature silently.

Nothing is dropped quietly
--------------------------
A location this module cannot model exactly is still imported, using its
outermost bounds, and the original location string is preserved in the
``/_original_location`` qualifier.  A spliced eukaryotic CDS is the usual
case.  Losing an annotation without saying so is worse than importing an
approximate one that carries its own provenance.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .features import Feature, Record
from .seq import DnaSeq

#: Qualifier holding a location this module could not model exactly.
ORIGINAL_LOCATION = "_original_location"

#: Qualifiers whose continuation lines join without a separating space.
#: A protein translation wraps mid-sequence, so joining with a space would
#: corrupt it; free text such as /note wraps at word boundaries and needs
#: the space restored.
_UNSPACED_QUALIFIERS = frozenset({"translation"})

_SEGMENT_RE = re.compile(
    r"""^
    (?P<from_partial>[<>])?(?P<from>\d+)
    (?:
        (?P<kind>\.\.|\^)
        (?P<to_partial>[<>])?(?P<to>\d+)
    )?
    $""",
    re.VERBOSE,
)


class GenBankError(ValueError):
    """Raised for a GenBank record this module cannot read at all."""


@dataclass(frozen=True)
class _Location:
    """A parsed GenBank location, before mapping onto the engine's model."""

    segments: tuple[tuple[int, int], ...]  # 0-based half-open, in file order
    strand: int
    raw: str
    exact: bool  # False when the engine model cannot hold it faithfully


def _split_top_level(body: str) -> list[str]:
    """Split a comma list, ignoring commas inside nested parentheses."""
    parts: list[str] = []
    depth = 0
    current: list[str] = []
    for ch in body:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append("".join(current))
            current = []
        else:
            current.append(ch)
    if current:
        parts.append("".join(current))
    return [p for p in (p.strip() for p in parts) if p]


def _strip_wrapper(location: str, name: str) -> str | None:
    """If ``location`` is ``name(...)``, return the inside, else None."""
    prefix = name + "("
    if location.startswith(prefix) and location.endswith(")"):
        return location[len(prefix):-1]
    return None


def _parse_segment(text: str) -> tuple[int, int]:
    """Parse one segment to a 0-based half-open interval."""
    match = _SEGMENT_RE.match(text)
    if not match:
        raise GenBankError(f"unsupported GenBank location segment: {text!r}")
    start = int(match.group("from"))
    if match.group("to") is None:
        # A single base, e.g. "417".
        return start - 1, start
    end = int(match.group("to"))
    if match.group("kind") == "^":
        # A position *between* two bases: zero-length, after the first.
        return start, start
    return start - 1, end


def _parse_location(location: str) -> _Location:
    """Parse a GenBank location string.

    Handles plain ranges, single bases, ``^`` insertion points, partial
    ``<``/``>`` bounds, ``complement``, and ``join``/``order`` including
    segments that each carry their own ``complement``.
    """
    raw = location.strip()
    text = "".join(raw.split())
    if not text:
        raise GenBankError("empty GenBank location")

    strand = 1
    inner = _strip_wrapper(text, "complement")
    if inner is not None:
        strand = -1
        text = inner

    body = _strip_wrapper(text, "join")
    if body is None:
        body = _strip_wrapper(text, "order")
    if body is not None:
        segments: list[tuple[int, int]] = []
        mixed = False
        for part in _split_top_level(body):
            part_inner = _strip_wrapper(part, "complement")
            if part_inner is not None:
                # A join mixing strands cannot be held by a single Feature.
                if strand == 1:
                    mixed = True
                part = part_inner
            segments.append(_parse_segment(part))
        if not segments:
            raise GenBankError(f"empty join in location: {raw!r}")
        return _Location(tuple(segments), strand, raw, exact=not mixed)

    return _Location((_parse_segment(text),), strand, raw, exact=True)


def _is_origin_spanning(location: _Location, length: int) -> bool:
    """True for a two-segment join that wraps the origin of a circular molecule.

    The signature is a first segment ending at the final base and a second
    starting at base 1.  Checking both ends matters: an ordinary two-exon
    join must not be mistaken for a wrap.
    """
    if len(location.segments) != 2 or length <= 0:
        return False
    (first_start, first_end), (second_start, second_end) = location.segments
    return first_end == length and second_start == 0 and first_start < first_end and second_end > 0


def _to_feature(
    ftype: str,
    location: _Location,
    qualifiers: dict[str, list[str]],
    length: int,
    circular: bool,
) -> Feature:
    """Map a parsed location onto the engine's single-span Feature model."""
    exact = location.exact

    if len(location.segments) == 1:
        start, end = location.segments[0]
    elif circular and _is_origin_spanning(location, length):
        # Collapse to the engine's wrapping form: start > end.
        start = location.segments[0][0]
        end = location.segments[1][1]
    else:
        # A genuine multi-segment location.  Keep the outer bounds so the
        # annotation still appears on the map, and record the original.
        start = min(s for s, _ in location.segments)
        end = max(e for _, e in location.segments)
        exact = False

    if not exact:
        qualifiers = dict(qualifiers)
        qualifiers.setdefault(ORIGINAL_LOCATION, [location.raw])

    return Feature(
        start=start,
        end=end,
        strand=location.strand,
        type=ftype,
        qualifiers=qualifiers,
    )


def _parse_qualifiers(lines: list[str]) -> dict[str, list[str]]:
    """Collect /key="value" qualifiers, rejoining values wrapped over lines."""
    qualifiers: dict[str, list[str]] = {}
    current: str | None = None
    for line in lines:
        match = re.match(r"\s*/([^\s=]+)(?:=(.*))?$", line)
        if match:
            current = match.group(1)
            value = (match.group(2) or "").strip()
            qualifiers.setdefault(current, []).append(value)
            continue
        if current is None:
            continue
        text = line.strip()
        if not text:
            continue
        previous = qualifiers[current][-1]
        separator = "" if current in _UNSPACED_QUALIFIERS else " "
        qualifiers[current][-1] = previous + separator + text

    # Strip the surrounding quotes only once the value is whole, so that a
    # quote closing on a later line is handled.
    for key, values in qualifiers.items():
        qualifiers[key] = [_unquote(v) for v in values]
    return qualifiers


def _unquote(value: str) -> str:
    if len(value) >= 2 and value.startswith('"') and value.endswith('"'):
        value = value[1:-1]
    # GenBank escapes an internal double quote by doubling it.
    return value.replace('""', '"')


def _header_value(lines: list[str], keyword: str) -> str:
    """Read a header field, following its indented continuation lines."""
    for i, line in enumerate(lines):
        if not line.startswith(keyword):
            continue
        value = line[len(keyword):].strip()
        for continuation in lines[i + 1:]:
            if continuation[:1].strip() or not continuation.strip():
                break
            if re.match(r"^\s{1,11}\S", continuation):
                break
            value += " " + continuation.strip()
        return value
    return ""


def read_genbank(text: str) -> Record:
    """Parse a GenBank flat file into a :class:`Record`."""
    lines = text.splitlines()

    locus_line = next((line for line in lines if line.startswith("LOCUS")), "")
    locus_match = re.match(r"LOCUS\s+(\S+)", locus_line)
    name = locus_match.group(1) if locus_match else "unnamed"
    circular = bool(re.search(r"\bcircular\b", locus_line, re.I))

    accession = _header_value(lines, "ACCESSION").split()[:1]
    description = _header_value(lines, "DEFINITION").rstrip(".")

    # LOCUS gives a name only sixteen characters wide, so a longer one is
    # cut short when the file is written.  Whoever wrote it had to put the
    # whole name somewhere, and ACCESSION is where it goes.  If what we
    # find there begins with the short name, the short name is the same
    # name with its tail missing, and the long one is the one to keep.
    # "pKSAS-IgG1-HC-EcoRI-BamHI-231bp" is worth more to the person who
    # cut it than "pKSAS-IgG1-HC-Ec".
    if accession and accession[0] != name and accession[0].startswith(name):
        name = accession[0]

    metadata: dict[str, str] = {}
    for keyword in ("VERSION", "KEYWORDS", "SOURCE"):
        value = _header_value(lines, keyword)
        if value:
            metadata[keyword.lower()] = value
    organism = _header_value(lines, "  ORGANISM")
    if organism:
        metadata["organism"] = organism

    origin_i = next((i for i, line in enumerate(lines) if line.startswith("ORIGIN")), -1)
    bases = ""
    if origin_i >= 0:
        for line in lines[origin_i + 1:]:
            if line.startswith("//"):
                break
            bases += re.sub(r"[^A-Za-z]", "", line)
    if not bases:
        raise GenBankError("GenBank record has no ORIGIN sequence")

    seq = DnaSeq(bases, circular=circular, name=name)
    features = _read_features(lines, origin_i, len(seq), circular)

    return Record(
        seq,
        features,
        description=description,
        accession=accession[0] if accession else "",
        metadata=metadata,
    )


def _read_features(
    lines: list[str], origin_i: int, length: int, circular: bool
) -> list[Feature]:
    """Parse the FEATURES block.  A feature key starts in column 6."""
    try:
        start_i = next(i for i, line in enumerate(lines) if line.startswith("FEATURES"))
    except StopIteration:
        return []

    end_i = origin_i if origin_i >= 0 else len(lines)
    features: list[Feature] = []

    i = start_i + 1
    while i < end_i:
        match = re.match(r"^ {5}(\S+)\s+(.+?)\s*$", lines[i])
        if not match:
            i += 1
            continue
        ftype, location_text = match.groups()

        # Gather continuation lines: the location may wrap, and the
        # qualifiers follow until the next feature key in column 6.
        body: list[str] = []
        i += 1
        while i < end_i and not re.match(r"^ {5}\S", lines[i]):
            body.append(lines[i])
            i += 1

        # A location too long for one line continues on the next, before
        # the first qualifier.
        while body and not body[0].lstrip().startswith("/"):
            location_text += body.pop(0).strip()

        qualifiers = _parse_qualifiers(body)
        try:
            location = _parse_location(location_text)
        except GenBankError:
            # Keep the annotation visible rather than losing it; it carries
            # its own unparsed location for the user to inspect.
            qualifiers = dict(qualifiers)
            qualifiers.setdefault(ORIGINAL_LOCATION, [location_text.strip()])
            features.append(
                Feature(0, 0, strand=1, type=ftype, qualifiers=qualifiers)
            )
            continue

        features.append(_to_feature(ftype, location, qualifiers, length, circular))

    return features


def read_genbank_file(path: str | Path) -> Record:
    return read_genbank(Path(path).read_text(encoding="utf-8"))


# -- writing -------------------------------------------------------------


def _format_location(feature: Feature, length: int, circular: bool) -> str:
    """Render a feature span as a GenBank location string."""
    if circular and feature.start > feature.end:
        # Wrapping: emit the join form GenBank uses for this.
        inner = f"join({feature.start + 1}..{length},1..{feature.end})"
    else:
        start = feature.start + 1
        end = feature.end
        inner = f"{start}..{end}" if end > feature.start else f"{start}"
    return f"complement({inner})" if feature.strand == -1 else inner


def _format_qualifier(key: str, value: str) -> list[str]:
    """Render one qualifier, wrapped to the 80-column GenBank layout."""
    indent = " " * 21
    if value == "":
        return [f"{indent}/{key}"]

    escaped = value.replace('"', '""')
    text = f'/{key}="{escaped}"'
    width = 80 - len(indent)
    if len(text) <= width:
        return [indent + text]

    if key in _UNSPACED_QUALIFIERS:
        # Break anywhere; a translation has no word boundaries.
        chunks = [text[i:i + width] for i in range(0, len(text), width)]
        return [indent + chunk for chunk in chunks]

    out: list[str] = []
    line = ""
    for word in text.split(" "):
        if line and len(line) + 1 + len(word) > width:
            out.append(indent + line)
            line = word
        else:
            line = f"{line} {word}".strip()
    if line:
        out.append(indent + line)
    return out


def write_genbank(record: Record) -> str:
    """Render a :class:`Record` as a GenBank flat file."""
    seq = record.seq
    length = len(seq)
    topology = "circular" if seq.circular else "linear"

    lines = [
        f"LOCUS       {record.name[:16]:<16} {length:>7} bp    DNA     "
        f"{topology:<8} SYN",
        f"DEFINITION  {record.description or record.name}.",
        f"ACCESSION   {record.accession or record.name}",
    ]
    for key in ("version", "keywords", "source", "organism"):
        value = record.metadata.get(key)
        if not value:
            continue
        label = "  ORGANISM" if key == "organism" else key.upper()
        lines.append(f"{label:<12}{value}")

    lines.append("FEATURES             Location/Qualifiers")
    for feature in record.features:
        qualifiers = dict(feature.qualifiers)
        original = qualifiers.pop(ORIGINAL_LOCATION, None)
        # A location we could not model exactly is written back as it came
        # in, so a round trip does not degrade the file.
        location = original[0] if original else _format_location(feature, length, seq.circular)
        lines.append(f"     {feature.type:<16}{location}")
        if feature.label and "label" not in qualifiers:
            qualifiers["label"] = [feature.label]
        for key, values in qualifiers.items():
            for value in values:
                lines.extend(_format_qualifier(key, value))

    lines.append("ORIGIN")
    bases = seq.bases.lower()
    for i in range(0, len(bases), 60):
        chunk = bases[i:i + 60]
        grouped = " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"{i + 1:>9} {grouped}")
    lines.append("//")
    return "\n".join(lines) + "\n"


def write_genbank_file(record: Record, path: str | Path) -> None:
    Path(path).write_text(write_genbank(record), encoding="utf-8")
