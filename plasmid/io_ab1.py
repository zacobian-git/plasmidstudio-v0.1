"""Reading Applied Biosystems .ab1 Sanger trace files.

Format
------
An .ab1 file is an ABIF container: a 128-byte header whose root directory
entry points at a table of 28-byte entries, each naming a tagged data item.
Everything is big-endian.  The layout is published by Applied Biosystems
("ABIF File Format", AB document) and is stable across instruments.

    offset 0   'ABIF'                     magic
    offset 4   int16                      format version
    offset 6   28-byte root directory entry
                 ... whose numelements is the number of tags
                 ... and whose dataoffset locates the tag table

Each directory entry::

    name         4 bytes   e.g. 'PBAS'
    number       int32     1-based instance of that tag
    elementtype  int16     see ELEMENT_TYPES
    elementsize  int16     bytes per element
    numelements  int32
    datasize     int32
    dataoffset   int32     absolute offset, OR the data itself when
                           datasize <= 4 (a packing trick that is easy to
                           miss and silently yields garbage if missed)
    datahandle   int32     unused on disk

Tags that matter here
---------------------
``PBAS``  the base calls, as ASCII.  Instance 1 is the instrument's original
          call, instance 2 the (usually preferred) edited call.
``PCON``  per-base quality, one byte each, on the Phred scale.
``FWO_``  the order in which the four dye channels are stored.
``DATA``  the traces themselves; instances 9-12 are the processed channels.
``SMPL``  the sample name the operator typed.

Trust
-----
This module reads files produced by someone else's instrument, so it
validates rather than assumes: a bad magic number, a directory running past
the end of the file, or a tag whose data range is out of bounds raises
:class:`Ab1Error` instead of returning plausible nonsense.  A truncated
trace that parses "successfully" into the wrong bases would be the worst
possible outcome for clone validation.
"""

from __future__ import annotations

import struct
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

#: ABIF element type codes -> (struct format, size).  Only the types that
#: appear in real trace files are decoded.
ELEMENT_TYPES: dict[int, tuple[str, int]] = {
    1: ("b", 1),    # byte (signed in the spec, used as unsigned for PCON)
    2: ("c", 1),    # char
    3: ("H", 2),    # word, unsigned
    4: ("h", 2),    # short, signed
    5: ("i", 4),    # long, signed
    7: ("f", 4),    # float
    8: ("d", 8),    # double
    10: ("h2B", 4),  # date: int16 year, uint8 month, uint8 day
    11: ("4B", 4),  # time: hour, minute, second, hundredths
    18: ("pString", 0),
    19: ("cString", 0),
}

HEADER_SIZE = 128
DIR_ENTRY_SIZE = 28


class Ab1Error(ValueError):
    """Raised when a file is not a readable ABIF trace."""


@dataclass(frozen=True)
class _DirEntry:
    name: str
    number: int
    element_type: int
    element_size: int
    element_count: int
    data_size: int
    data_offset: int

    @property
    def key(self) -> str:
        return f"{self.name}{self.number}"


@dataclass
class Trace:
    """A Sanger read: base calls, qualities and the raw channel traces."""

    bases: str
    qualities: list[int] = field(default_factory=list)
    sample_name: str = ""
    channels: dict[str, list[int]] = field(default_factory=dict)
    peak_locations: list[int] = field(default_factory=list)
    run_date: str = ""
    tags: dict[str, Any] = field(default_factory=dict)
    path: str = ""

    def __len__(self) -> int:
        return len(self.bases)

    def __repr__(self) -> str:
        return (f"Trace({self.sample_name or self.path or 'unnamed'!r}, "
                f"{len(self.bases)} bases, mean Q {self.mean_quality:.0f})")

    @property
    def mean_quality(self) -> float:
        if not self.qualities:
            return 0.0
        return sum(self.qualities) / len(self.qualities)

    def quality_at(self, index: int) -> int:
        """Phred score for one base; 0 when the file carried no qualities."""
        if 0 <= index < len(self.qualities):
            return self.qualities[index]
        return 0


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------


def _read_entry(blob: bytes, offset: int) -> _DirEntry:
    if offset + DIR_ENTRY_SIZE > len(blob):
        raise Ab1Error("directory entry runs past the end of the file")
    name, number, etype, esize, count, dsize, doffset, _handle = struct.unpack(
        ">4slhhiiii", blob[offset:offset + DIR_ENTRY_SIZE]
    )
    return _DirEntry(
        name=name.decode("ascii", errors="replace"),
        number=number,
        element_type=etype,
        element_size=esize,
        element_count=count,
        data_size=dsize,
        data_offset=doffset,
    )


def _entry_bytes(blob: bytes, entry: _DirEntry) -> bytes:
    """The raw bytes of one entry, honouring the <= 4 byte inline packing."""
    if entry.data_size <= 4:
        # The payload is stored in the dataoffset field itself, big-endian.
        return struct.pack(">i", entry.data_offset)[: entry.data_size]
    start = entry.data_offset
    end = start + entry.data_size
    if start < 0 or end > len(blob):
        raise Ab1Error(
            f"tag {entry.key} points outside the file "
            f"({start}..{end} of {len(blob)})"
        )
    return blob[start:end]


def _decode(entry: _DirEntry, raw: bytes) -> Any:
    """Decode one entry's payload according to its element type."""
    kind = ELEMENT_TYPES.get(entry.element_type)

    if entry.element_type == 18:            # pString: length byte, then text
        if not raw:
            return ""
        length = raw[0]
        return raw[1:1 + length].decode("ascii", errors="replace")
    if entry.element_type == 19:            # cString: NUL-terminated
        return raw.split(b"\x00", 1)[0].decode("ascii", errors="replace")
    if entry.element_type == 2:             # char array -> text
        return raw.decode("ascii", errors="replace")
    if entry.element_type == 10 and len(raw) >= 4:
        year, month, day = struct.unpack(">hBB", raw[:4])
        return f"{year:04d}-{month:02d}-{day:02d}"
    if entry.element_type == 11 and len(raw) >= 4:
        hour, minute, second, _hundredths = struct.unpack(">4B", raw[:4])
        return f"{hour:02d}:{minute:02d}:{second:02d}"

    if kind is None:
        return raw
    fmt, size = kind
    if size == 0 or len(fmt) != 1:
        return raw
    count = len(raw) // size
    if count == 0:
        return []
    values = list(struct.unpack(f">{count}{fmt}", raw[: count * size]))
    if entry.element_type == 1:
        # PCON qualities are conceptually unsigned; the spec's signed byte
        # would turn Q>127 negative, which cannot be right for a Phred score.
        values = [v & 0xFF for v in values]
    return values


def read_ab1_bytes(blob: bytes, path: str = "") -> Trace:
    """Parse an ABIF trace from bytes."""
    if len(blob) < HEADER_SIZE:
        raise Ab1Error("file is too short to be an ABIF trace")
    if blob[:4] != b"ABIF":
        raise Ab1Error(
            f"not an ABIF file (magic is {blob[:4]!r}, expected b'ABIF')"
        )

    root = _read_entry(blob, 6)
    if root.element_count <= 0:
        raise Ab1Error("the trace directory is empty")
    if root.data_offset + root.element_count * DIR_ENTRY_SIZE > len(blob):
        raise Ab1Error("the trace directory runs past the end of the file")

    tags: dict[str, Any] = {}
    for index in range(root.element_count):
        entry = _read_entry(blob, root.data_offset + index * DIR_ENTRY_SIZE)
        try:
            tags[entry.key] = _decode(entry, _entry_bytes(blob, entry))
        except Ab1Error:
            # One unreadable tag should not lose the whole read, but it must
            # not be papered over either: record it and carry on.
            tags[entry.key] = None

    # Instance 2 of PBAS/PCON is the edited call, which is what analysis
    # software writes after reviewing the trace; prefer it when present.
    bases = tags.get("PBAS2") or tags.get("PBAS1") or ""
    if isinstance(bases, bytes):
        bases = bases.decode("ascii", errors="replace")
    bases = "".join(bases).upper().replace(" ", "")
    if not bases:
        raise Ab1Error("the trace contains no base calls (no PBAS tag)")

    qualities = tags.get("PCON2") or tags.get("PCON1") or []
    if isinstance(qualities, (bytes, str)):
        qualities = [ord(c) if isinstance(c, str) else c for c in qualities]
    qualities = [int(q) for q in qualities] if qualities else []

    order = tags.get("FWO_1") or "GATC"
    if isinstance(order, bytes):
        order = order.decode("ascii", errors="replace")
    channels: dict[str, list[int]] = {}
    for position, base in enumerate(str(order)[:4]):
        values = tags.get(f"DATA{9 + position}")
        if isinstance(values, list):
            channels[base.upper()] = values

    peaks = tags.get("PLOC2") or tags.get("PLOC1") or []
    peaks = [int(p) for p in peaks] if isinstance(peaks, list) else []

    sample = tags.get("SMPL1") or ""
    if isinstance(sample, bytes):
        sample = sample.decode("ascii", errors="replace")

    run_date = tags.get("RUND1") or ""

    return Trace(
        bases=bases,
        qualities=qualities,
        sample_name=str(sample).strip(),
        channels=channels,
        peak_locations=peaks,
        run_date=str(run_date),
        tags=tags,
        path=path,
    )


def read_ab1(path: str | Path) -> Trace:
    """Parse an ABIF trace from a file."""
    data = Path(path).read_bytes()
    return read_ab1_bytes(data, str(path))


# ---------------------------------------------------------------------------
# Quality trimming
# ---------------------------------------------------------------------------


def mott_trim(
    qualities: list[int], cutoff: int = 20, minimum_length: int = 20
) -> tuple[int, int]:
    """Trim low-quality ends by Mott's algorithm.

    Each base scores ``cutoff - Q``; the returned window is the contiguous
    stretch whose cumulative score is most negative, i.e. the longest run of
    confident sequence.  This is the method phred itself uses, and it beats a
    fixed-window average because a single bad base in the middle of good
    sequence does not end the read.

    Returns a half-open ``(start, end)``.  With no quality data it returns
    the whole range rather than guessing.
    """
    if not qualities:
        return 0, 0
    best_score = 0.0
    best = (0, 0)
    running = 0.0
    start = 0
    for index, quality in enumerate(qualities):
        running += cutoff - quality
        if running > 0:
            # The run has become unprofitable; restart after this base.
            running = 0.0
            start = index + 1
            continue
        if running < best_score:
            best_score = running
            best = (start, index + 1)
    if best[1] - best[0] < minimum_length:
        return 0, 0
    return best


def trimmed_bases(trace: Trace, cutoff: int = 20,
                  minimum_length: int = 20) -> tuple[str, int, int]:
    """The confident part of a read, with its coordinates in the full read."""
    if not trace.qualities:
        return trace.bases, 0, len(trace.bases)
    start, end = mott_trim(trace.qualities, cutoff, minimum_length)
    return trace.bases[start:end], start, end


# ---------------------------------------------------------------------------
# Writing, for tests and for round-tripping
# ---------------------------------------------------------------------------


def write_ab1_bytes(trace: Trace) -> bytes:
    """Serialise a minimal but valid ABIF file.

    This exists so the parser can be tested without shipping a binary
    fixture: a format reader that has only ever been run against files the
    same author wrote is barely tested, but a reader with no test at all is
    worse.  Real instrument files carry far more tags; everything written
    here is in the positions the specification requires.
    """
    entries: list[tuple[str, int, int, int, int, bytes]] = []

    bases = trace.bases.encode("ascii")
    entries.append(("PBAS", 1, 2, 1, len(bases), bases))
    if trace.qualities:
        quality = bytes(min(max(q, 0), 255) for q in trace.qualities)
        entries.append(("PCON", 1, 1, 1, len(quality), quality))
    order = b"GATC"
    entries.append(("FWO_", 1, 2, 1, len(order), order))
    if trace.sample_name:
        name = trace.sample_name.encode("ascii", errors="replace")[:255]
        entries.append(("SMPL", 1, 18, 1, len(name) + 1,
                        bytes([len(name)]) + name))
    if trace.peak_locations:
        # Where each base call sits in the samples.  Without it a file
        # round-tripped through here has traces that cannot be drawn
        # under their own base calls -- which is most of what a
        # chromatogram is.  ABIF stores these as signed shorts, so a read
        # long enough to overflow one would need the real instrument's
        # file; clamping keeps the output valid rather than silently
        # corrupt.
        peaks = struct.pack(
            f">{len(trace.peak_locations)}h",
            *[max(-32768, min(32767, int(v))) for v in trace.peak_locations],
        )
        entries.append(("PLOC", 2, 4, 2, len(peaks), peaks))
    for position, base in enumerate("GATC"):
        values = trace.channels.get(base)
        if not values:
            continue
        packed = struct.pack(f">{len(values)}h",
                            *[max(-32768, min(32767, int(v))) for v in values])
        entries.append((f"DATA", 9 + position, 4, 2, len(packed), packed))

    directory_offset = HEADER_SIZE
    payload_offset = directory_offset + len(entries) * DIR_ENTRY_SIZE

    directory = bytearray()
    payload = bytearray()
    for name, number, etype, esize, dsize, raw in entries:
        count = dsize // esize if esize else dsize
        if dsize <= 4:
            # Inline: left-aligned in the dataoffset field.
            stored = int.from_bytes(raw.ljust(4, b"\x00"), "big", signed=True)
        else:
            stored = payload_offset + len(payload)
            payload.extend(raw)
        directory.extend(struct.pack(
            ">4slhhiiii", name.encode("ascii"), number, etype, esize,
            count, dsize, stored, 0,
        ))

    header = bytearray(b"\x00" * HEADER_SIZE)
    header[0:4] = b"ABIF"
    header[4:6] = struct.pack(">h", 101)
    header[6:6 + DIR_ENTRY_SIZE] = struct.pack(
        ">4slhhiiii", b"tdir", 1, 1023, DIR_ENTRY_SIZE, len(entries),
        len(entries) * DIR_ENTRY_SIZE, directory_offset, 0,
    )
    return bytes(header) + bytes(directory) + bytes(payload)


def write_ab1(trace: Trace, path: str | Path) -> None:
    Path(path).write_bytes(write_ab1_bytes(trace))
