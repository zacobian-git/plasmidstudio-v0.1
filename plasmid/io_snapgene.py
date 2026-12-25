"""Dependency-free SnapGene (.dna) import.

Why this module exists
----------------------
A lab that has used SnapGene has thousands of ``.dna`` files, and until
those open, nothing else this program does can be evaluated: the trial
ends at the file dialog.  Export-to-GenBank is not an answer, because it
is a per-file manual step inside the program the user is trying to leave.

Read only, on purpose
---------------------
This module does not write ``.dna``.  The format is undocumented and what
is here was recovered by reading files; round-tripping a construct through
a reverse-engineered writer is exactly where somebody's plasmid would get
silently corrupted, and the cost of not having it is low -- GenBank and
FASTA export already let a user take their work elsewhere.

The format, as far as this module needs it
------------------------------------------
A ``.dna`` file is a flat sequence of packets.  Each is one type byte, a
four-byte big-endian length, then that many bytes of payload::

    09 00000014  "SnapGene" <type:u16> <exportVersion:u16> <importVersion:u16>
    00 000004e2  <flags:u8> ACGT...
    0a 0000062c  <?xml version="1.0"?><Features ...>
    ...

The first packet must be type 9 and must start with the eight bytes
``SnapGene``; that is the only thing resembling a magic number.  The
payloads this module reads are the DNA (0), the features (10), the
primers (5) and the notes (6).  Everything else -- enzyme sets, the
history tree, alignments, trace data -- is counted and reported in
``record.metadata`` rather than passed over in silence, so a user can see
that a file held more than was imported.

Coordinates
-----------
SnapGene segment ranges are 1-based inclusive, as in GenBank, and the
conversion to the engine's 0-based half-open form happens here.  A range
whose start is greater than its end means the feature crosses the origin,
which is the engine's own convention too (``start > end``), so the common
case maps across directly.

Qualifier text is HTML
----------------------
SnapGene stores note and gene qualifiers as HTML fragments::

    <html><body><i>Ashbya gossypii TEF</i> terminator</body></html>

The markup is presentation, not data, so it is stripped to plain text.
The original string is kept in the qualifier prefixed with ``_html_`` when
stripping changed anything, so a lost italic or a stray fragment comment
can still be traced back.
"""

from __future__ import annotations

import html
import re
import struct
from dataclasses import dataclass
from pathlib import Path
from xml.etree import ElementTree

from .features import Feature, Record
from .io_genbank import ORIGINAL_LOCATION
from .seq import DnaSeq

#: The eight bytes every .dna file starts its first packet with.
COOKIE = b"SnapGene"

#: Packet types, named for the metadata report.  The names are descriptive
#: rather than authoritative: the format is not published, and several
#: payloads here were identified only by what they contain.
PACKET_NAMES: dict[int, str] = {
    0: "DNA",
    1: "compressed DNA",
    2: "unknown binary",
    3: "enzyme set",
    5: "primers",
    6: "notes",
    7: "history tree",
    8: "sequence properties",
    9: "file header",
    10: "features",
    11: "history node",
    13: "enzyme visibility",
    14: "custom enzyme sets",
    16: "alignable sequence",
    17: "alignable sequences",
    18: "sequence trace",
    19: "uracil positions",
    20: "custom DNA colours",
    21: "protein sequence",
    28: "enzyme visibilities",
    35: "unknown compressed",
}

#: Packet 9 declares what the file holds.  Only DNA is in scope.
_FILE_KIND = {1: "DNA", 2: "protein", 3: "unknown"}

#: Flags byte at the head of the DNA packet.
_FLAG_CIRCULAR = 0x01
_FLAG_DOUBLE_STRANDED = 0x02
_FLAG_DAM_METHYLATED = 0x04
_FLAG_DCM_METHYLATED = 0x08
_FLAG_ECOKI_METHYLATED = 0x10

#: SnapGene's directionality attribute.
_DIRECTION = {"0": 0, "1": 1, "2": -1, "3": 0}

#: A file larger than this is refused before any parsing.  Real constructs
#: are tens of kilobytes; the cap is here so a malformed length field in a
#: corrupt file cannot be turned into an allocation that takes the process
#: down.
MAX_FILE_BYTES = 256 * 1024 * 1024

#: What joins the entries of ``metadata["import_notes"]``.
NOTE_SEPARATOR = "; "

_TAG_RE = re.compile(r"<[^>]*>")
_DOCTYPE_RE = re.compile(rb"<!\s*(DOCTYPE|ENTITY)", re.IGNORECASE)


class SnapGeneError(ValueError):
    """Raised for a .dna file this module cannot read."""


@dataclass(frozen=True)
class Packet:
    """One type-length-value record from the file."""

    type: int
    payload: bytes

    @property
    def name(self) -> str:
        return PACKET_NAMES.get(self.type, f"type {self.type}")


# -- the packet layer ---------------------------------------------------


def looks_like_snapgene(data: bytes) -> bool:
    """True if this is a .dna file, judged by content rather than name.

    Deliberately cheap and total: it answers for any bytes, so the open
    route can sniff an upload before deciding which reader to call.
    """
    return len(data) >= 13 and data[0] == 9 and data[5:13] == COOKIE


def read_packets(data: bytes) -> list[Packet]:
    """Split the file into packets, refusing a truncated or corrupt one."""
    packets: list[Packet] = []
    at = 0
    total = len(data)
    while at < total:
        if at + 5 > total:
            raise SnapGeneError(
                f"the file ends mid-packet, {total - at} bytes after the last "
                f"complete one -- it is truncated"
            )
        kind = data[at]
        (length,) = struct.unpack(">I", data[at + 1:at + 5])
        start = at + 5
        end = start + length
        if end > total:
            name = PACKET_NAMES.get(kind, f"type {kind}")
            raise SnapGeneError(
                f"the {name} packet claims {length} bytes but only "
                f"{total - start} remain -- the file is truncated or corrupt"
            )
        packets.append(Packet(kind, data[start:end]))
        at = end
    return packets


def _check_header(packets: list[Packet]) -> dict[str, str]:
    if not packets:
        raise SnapGeneError("the file is empty")
    first = packets[0]
    if first.type != 9 or not first.payload.startswith(COOKIE):
        raise SnapGeneError("this is not a SnapGene file: no SnapGene header")
    if len(first.payload) < 14:
        raise SnapGeneError("the SnapGene header is too short to read")
    kind, exported, imported = struct.unpack(">HHH", first.payload[8:14])
    if kind != 1:
        what = _FILE_KIND.get(kind, f"kind {kind}")
        raise SnapGeneError(
            f"this is a SnapGene {what} file, and this reader handles DNA files"
        )
    return {
        "snapgene_export_version": str(exported),
        "snapgene_import_version": str(imported),
    }


# -- XML payloads -------------------------------------------------------


def _parse_xml(payload: bytes, what: str) -> ElementTree.Element | None:
    """Parse one XML packet, or return None if it is empty.

    Entity declarations are refused before parsing.  Python's ElementTree
    expands them, so a file with a nested entity definition can cost far
    more memory than its size suggests; no real .dna file has one, and the
    program opens whatever a user is sent.
    """
    text = payload.strip()
    if not text:
        return None
    if _DOCTYPE_RE.search(text[:4096]):
        raise SnapGeneError(
            f"the {what} section declares XML entities, which this reader "
            f"refuses to expand"
        )
    try:
        return ElementTree.fromstring(text)
    except ElementTree.ParseError as exc:
        raise SnapGeneError(f"the {what} section is not valid XML: {exc}") from exc


def strip_html(value: str) -> str:
    """SnapGene's HTML qualifier text as the plain text it stands for."""
    without_comments = re.sub(r"<!--.*?-->", "", value, flags=re.DOTALL)
    spaced = re.sub(r"<\s*br\s*/?\s*>", " ", without_comments, flags=re.IGNORECASE)
    text = html.unescape(_TAG_RE.sub("", spaced))
    return " ".join(text.split())


def _qualifier_values(element: ElementTree.Element) -> list[str]:
    """The values of one <Q> element, as strings."""
    values: list[str] = []
    for v in element.findall("V"):
        for attribute in ("text", "int", "predef"):
            raw = v.get(attribute)
            if raw is not None:
                values.append(raw)
                break
    return values


# -- features -----------------------------------------------------------


def _segment_range(raw: str, where: str) -> tuple[int, int]:
    """One 1-based inclusive ``a-b`` range as a 1-based pair."""
    parts = raw.split("-")
    if len(parts) != 2:
        raise SnapGeneError(f"{where}: cannot read the range {raw!r}")
    try:
        first, last = int(parts[0]), int(parts[1])
    except ValueError:
        raise SnapGeneError(f"{where}: cannot read the range {raw!r}") from None
    if first < 1 or last < 1:
        raise SnapGeneError(f"{where}: the range {raw!r} starts before base 1")
    return first, last


def _join_location(segments: list[tuple[int, int]]) -> str:
    """The GenBank spelling of a multi-segment feature, for provenance."""
    inner = ",".join(f"{a}..{b}" for a, b in segments)
    return f"join({inner})"


def _to_feature(
    element: ElementTree.Element,
    length: int,
    circular: bool,
    notes: list[str],
) -> Feature | None:
    name = element.get("name", "")
    where = f"feature {name!r}" if name else "an unnamed feature"

    # A gap segment is the space between the pieces of a split feature, not
    # part of it.  Taking the gaps as sequence would widen every intron-
    # bearing CDS by the length of its introns.
    segments: list[tuple[int, int]] = []
    colour: str | None = None
    for segment in element.findall("Segment"):
        if segment.get("type") == "gap":
            continue
        raw = segment.get("range")
        if not raw:
            continue
        segments.append(_segment_range(raw, where))
        if colour is None:
            value = segment.get("color")
            if value and value != "noColor":
                colour = value
    if not segments:
        notes.append(f"{where} has no usable range and was not imported")
        return None

    qualifiers: dict[str, list[str]] = {}
    for q in element.findall("Q"):
        key = q.get("name")
        if not key:
            continue
        for value in _qualifier_values(q):
            plain = strip_html(value)
            if key == "translation" and "," in plain:
                # A split feature's translation is stored with a comma at
                # each segment boundary.  A comma is not an amino acid, and
                # writing one into a /translation would produce a GenBank
                # file no other program will read, so the separators go and
                # the original is kept beside it.
                qualifiers.setdefault("_segmented_translation", []).append(plain)
                plain = plain.replace(",", "")
            qualifiers.setdefault(key, []).append(plain)
            if plain != value.strip():
                qualifiers.setdefault(f"_html_{key}", []).append(value)

    first, last = segments[0][0], segments[-1][1]
    if len(segments) > 1:
        # Several pieces: the engine models one span, so take the outermost
        # bounds and keep the exact location, exactly as the GenBank reader
        # does for a spliced CDS.
        first = min(a for a, _ in segments)
        last = max(b for _, b in segments)
        qualifiers[ORIGINAL_LOCATION] = [_join_location(segments)]

    start, end = first - 1, last
    wraps = first > last
    if wraps:
        if not circular:
            notes.append(
                f"{where} is written as crossing the origin ({first}-{last}) "
                f"but the molecule is linear -- not imported"
            )
            return None
        end = last
        if start == end:
            # 1-based 3-2 on a 10 bp circle is every base, starting at 3.
            # The engine reads start == end as the empty span (see Span in
            # seq.py), so there is nothing to store that would not measure
            # zero, draw as nothing and export as a bogus location.  Say so
            # instead: a named omission can be chased, a silent zero-length
            # feature cannot.
            notes.append(
                f"{where} covers every base of the molecule ({first}-{last}), "
                f"which this engine cannot represent -- not imported"
            )
            return None
    elif last - (first - 1) == length and circular and length:
        notes.append(
            f"{where} covers every base of the molecule ({first}-{last}), "
            f"which this engine cannot represent -- not imported"
        )
        return None
    elif last > length:
        notes.append(
            f"{where} ends at base {last}, past the end of a {length} bp "
            f"molecule -- not imported"
        )
        return None

    strand = _DIRECTION.get(element.get("directionality", "0"), 0)
    if element.get("directionality") == "3":
        qualifiers.setdefault("_direction", ["both strands"])

    return Feature(
        start=start,
        end=end,
        strand=strand,
        type=element.get("type") or "misc_feature",
        label=name,
        qualifiers=qualifiers,
        color=colour,
    )


def _read_features(
    payload: bytes, length: int, circular: bool, notes: list[str]
) -> list[Feature]:
    root = _parse_xml(payload, "features")
    if root is None:
        return []
    features: list[Feature] = []
    for element in root.findall("Feature"):
        feature = _to_feature(element, length, circular, notes)
        if feature is not None:
            features.append(feature)
    return features


# -- primers ------------------------------------------------------------


def _read_primers(
    payload: bytes, length: int, circular: bool, notes: list[str]
) -> list[Feature]:
    """Primers, as the primer_bind features SnapGene draws them as.

    A primer with no binding site is a primer the user has stored but which
    does not anneal to this molecule; there is nowhere to draw it, so it is
    reported rather than placed at an invented position.
    """
    root = _parse_xml(payload, "primers")
    if root is None:
        return []
    features: list[Feature] = []
    for primer in root.findall("Primer"):
        name = primer.get("name", "")
        sequence = primer.get("sequence", "")
        description = strip_html(primer.get("description", ""))
        # SnapGene writes each binding site twice: once in full and once
        # with simplified="1", which is the same site collapsed for display.
        # Importing both would draw every primer on the map twice.
        sites = [
            site for site in primer.findall("BindingSite")
            if site.get("simplified") != "1"
        ]
        if not sites:
            notes.append(
                f"primer {name or '(unnamed)'} binds nowhere on this molecule "
                f"and was not placed on the map"
            )
            continue
        for site in sites:
            raw = site.get("location")
            if not raw:
                continue
            first, last = _segment_range(raw, f"primer {name!r}")
            if first > last and not circular:
                continue
            if last > length and first <= last:
                continue
            qualifiers: dict[str, list[str]] = {}
            if sequence:
                qualifiers["note"] = [f"primer {name}: {sequence}"]
            if description:
                qualifiers.setdefault("note", []).append(description)
            melting = site.get("meltingTemperature")
            if melting:
                qualifiers["_tm"] = [melting]
            features.append(Feature(
                start=first - 1,
                end=last,
                # boundStrand 1 is the bottom strand; absent means the top.
                strand=-1 if site.get("boundStrand") == "1" else 1,
                type="primer_bind",
                label=name,
                qualifiers=qualifiers,
            ))
    return features


# -- notes --------------------------------------------------------------

#: Notes elements worth keeping, and the metadata key each becomes.
_NOTE_FIELDS = {
    "UUID": "snapgene_uuid",
    "Type": "snapgene_type",
    "CreatedBy": "created_by",
    "SequenceClass": "snapgene_sequence_class",
    "TransformedInto": "transformed_into",
    "Comments": "comments",
    "CustomMapLabel": "custom_map_label",
    "AccessionNumber": "accession",
    "Organism": "organism",
}


def _read_notes(payload: bytes) -> tuple[str, dict[str, str]]:
    root = _parse_xml(payload, "notes")
    if root is None:
        return "", {}
    metadata: dict[str, str] = {}
    description = ""
    for element in root:
        text = strip_html(element.text or "")
        if element.tag == "Description":
            description = text
        elif element.tag in ("Created", "LastModified"):
            if text:
                key = "created" if element.tag == "Created" else "last_modified"
                metadata[key] = text
        elif element.tag in _NOTE_FIELDS and text:
            metadata[_NOTE_FIELDS[element.tag]] = text
    return description, metadata


# -- the reader ---------------------------------------------------------


def read_snapgene(data: bytes, name: str = "") -> Record:
    """Read a SnapGene .dna file's bytes into a Record.

    ``name`` is used for the molecule when the file carries no better one;
    SnapGene keeps the construct's name in the file name, not in the file.
    """
    if not isinstance(data, (bytes, bytearray)):
        raise SnapGeneError("a .dna file is binary; pass its bytes, not text")
    if len(data) > MAX_FILE_BYTES:
        raise SnapGeneError(
            f"the file is {len(data) // (1024 * 1024)} MB, past this reader's "
            f"{MAX_FILE_BYTES // (1024 * 1024)} MB limit"
        )
    data = bytes(data)
    if not looks_like_snapgene(data):
        # Check the cookie first.  Reading a GenBank file as packets would
        # otherwise report a 1.3 GB length field from four bytes of "OCUS",
        # which tells the user nothing about what is actually wrong.
        raise SnapGeneError("this is not a SnapGene file: no SnapGene header")

    packets = read_packets(data)
    metadata = _check_header(packets)
    notes: list[str] = []

    by_type: dict[int, list[Packet]] = {}
    for packet in packets:
        by_type.setdefault(packet.type, []).append(packet)

    if 0 not in by_type:
        if 1 in by_type:
            raise SnapGeneError(
                "this file stores its sequence compressed, which this reader "
                "cannot decompress; re-save it from SnapGene, or export GenBank"
            )
        raise SnapGeneError("the file holds no DNA sequence")
    if len(by_type[0]) > 1:
        notes.append(
            f"the file holds {len(by_type[0])} sequence packets -- the first was used"
        )

    dna = by_type[0][0].payload
    if not dna:
        raise SnapGeneError("the sequence packet is empty")
    flags = dna[0]
    bases = dna[1:].decode("ascii", errors="replace")
    circular = bool(flags & _FLAG_CIRCULAR)
    try:
        seq = DnaSeq(bases, circular=circular, name=name)
    except ValueError as exc:
        raise SnapGeneError(f"the sequence is not readable DNA: {exc}") from exc

    metadata["topology_source"] = "the file"
    if not flags & _FLAG_DOUBLE_STRANDED:
        metadata["strandedness"] = "single-stranded"
    methylation = [
        label for bit, label in (
            (_FLAG_DAM_METHYLATED, "Dam"),
            (_FLAG_DCM_METHYLATED, "Dcm"),
            (_FLAG_ECOKI_METHYLATED, "EcoKI"),
        ) if flags & bit
    ]
    if methylation:
        # Methylation decides whether a site is cut at all, so it is worth
        # carrying even though the digest engine does not read it yet.
        metadata["methylated"] = ", ".join(methylation)

    features: list[Feature] = []
    for packet in by_type.get(10, []):
        features.extend(_read_features(packet.payload, len(seq), circular, notes))
    for packet in by_type.get(5, []):
        features.extend(_read_primers(packet.payload, len(seq), circular, notes))

    description = ""
    for packet in by_type.get(6, []):
        description, note_metadata = _read_notes(packet.payload)
        metadata.update(note_metadata)

    handled = {0, 5, 6, 9, 10}
    unread = sorted(
        (Packet(kind, b"").name, len(group))
        for kind, group in by_type.items() if kind not in handled
    )
    if unread:
        metadata["snapgene_unread"] = ", ".join(
            label if count == 1 else f"{label} x{count}" for label, count in unread
        )
    if notes:
        # One note per entry, joined by a separator the notes never contain,
        # so a reader can split them apart again.
        metadata["import_notes"] = NOTE_SEPARATOR.join(notes)

    accession = metadata.pop("accession", "")
    return Record(
        seq=seq,
        features=features,
        description=description,
        accession=accession,
        metadata=metadata,
    )


def read_snapgene_file(path: str | Path) -> Record:
    """Read a .dna file, naming the molecule after the file."""
    path = Path(path)
    return read_snapgene(path.read_bytes(), name=path.stem)
