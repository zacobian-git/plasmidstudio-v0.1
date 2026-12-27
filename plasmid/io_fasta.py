"""Dependency-free FASTA import/export.

Why FASTA at all, when GenBank is the richer format
---------------------------------------------------
Because it is what arrives.  Synthesis vendors return FASTA, sequencing
providers return FASTA, and half of what a lab is sent to "just check" is a
bare sequence with one header line.  Refusing it means the first thing a
user does with this program is convert their file somewhere else.

Topology is not in the file, so it is not invented
-------------------------------------------------
FASTA records no topology.  A plasmid read as linear gives a different
digest from the same plasmid read as circular -- different fragment count,
different sizes -- so guessing is not harmless.  The default is therefore
linear, which is what the file literally says, and the assumption is
recorded in ``record.metadata["topology_source"]`` so the UI can say where
it came from.

Two header conventions are honoured because they are already in the wild:
a bare word, as in ``>pUC19 circular``, and the key-value form NCBI and
several assemblers use, ``>pUC19 [topology=circular]``.  :func:`write_fasta`
emits the key-value form for a circular record, so a round trip through
this module keeps the topology rather than quietly linearising a plasmid.

Gaps are refused, not stripped
------------------------------
A '-' in a FASTA sequence means the file is an alignment, not a molecule.
Dropping the gaps would silently renumber every base after the first one,
and every feature coordinate a user then wrote down would be wrong.  Such a
file is rejected with a message that says what it is.
"""

from __future__ import annotations

import re
from pathlib import Path

from .features import Record
from .seq import IUPAC, DnaSeq

#: Extensions a lab will plausibly hand us for a nucleotide FASTA.
FASTA_SUFFIXES = frozenset({".fa", ".fas", ".fasta", ".fna", ".ffn", ".seq", ".txt"})

_TOPOLOGY_KEY_VALUE = re.compile(r"\[\s*topology\s*=\s*(circular|linear)\s*\]", re.I)
_TOPOLOGY_WORD = re.compile(r"(?:^|[\s,;|])(circular|linear)(?:$|[\s,;|])", re.I)

#: Letters that are protein-only -- none of them is an IUPAC nucleotide code.
_PROTEIN_ONLY = frozenset("EFILPQZJO")


class FastaError(ValueError):
    """Raised for a FASTA file this module will not read."""


def looks_like_fasta(text: str) -> bool:
    """True if this text is FASTA rather than GenBank.

    Used to pick a parser for a file whose name tells us nothing, which is
    the common case for something pasted or dragged in.  A GenBank file
    starts with LOCUS; a FASTA file starts with '>' (or ';', in the old
    comment form) once leading blank lines are skipped.
    """
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped:
            continue
        return stripped[0] in ">;"
    return False


def _topology_from_header(header: str) -> bool | None:
    """Circular? True, False, or None when the header does not say."""
    match = _TOPOLOGY_KEY_VALUE.search(header)
    if match is None:
        match = _TOPOLOGY_WORD.search(header)
    if match is None:
        return None
    return match.group(1).lower() == "circular"


def _clean_header(header: str) -> str:
    """The header with any topology marker removed.

    The marker is metadata about the molecule, not part of its name; left
    in, it would end up in the title bar and in every exported file.
    """
    without = _TOPOLOGY_KEY_VALUE.sub("", header)
    if without == header:
        without = _TOPOLOGY_WORD.sub(" ", header)
    return " ".join(without.split())


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """Split FASTA text into ``(header, sequence)`` pairs, unvalidated.

    The header is returned without its '>'.  Sequence lines are joined with
    whitespace removed; nothing else is altered, so the caller still sees
    gaps and junk and can decide what they mean.
    """
    entries: list[tuple[str, list[str]]] = []
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith(";"):  # ';' is a comment in old FASTA
            continue
        if line.startswith(">"):
            entries.append((line[1:].strip(), []))
        elif entries:
            entries[-1][1].append(line)
        else:
            raise FastaError("sequence data before any '>' header line")
    return [(header, "".join("".join(chunks).split())) for header, chunks in entries]


def _record_from_entry(header: str, sequence: str, index: int) -> Record:
    if not sequence:
        name = header.split()[0] if header else f"record {index + 1}"
        raise FastaError(f"{name} has a header but no sequence")

    if "-" in sequence or "." in sequence:
        raise FastaError(
            "this looks like an alignment, not a molecule: the sequence "
            "contains gap characters.  Removing them would renumber every "
            "base after the first gap, so it is not done silently."
        )

    letters = set(sequence.upper())
    if letters & _PROTEIN_ONLY:
        raise FastaError(
            "that looks like a protein sequence; this program reads DNA"
        )
    unknown = sorted(letters - set(IUPAC))
    if unknown:
        raise FastaError(f"not nucleotide characters: {unknown}")

    circular = _topology_from_header(header)
    cleaned = _clean_header(header) or header.strip()
    parts = cleaned.split(maxsplit=1)
    name = parts[0] if parts else f"record {index + 1}"
    description = parts[1] if len(parts) > 1 else ""

    seq = DnaSeq(sequence, bool(circular), name)
    return Record(
        seq=seq,
        features=[],
        description=description,
        metadata={
            "topology_source": (
                "the FASTA header" if circular is not None
                else "assumed: FASTA does not record topology"
            ),
        },
    )


def read_fasta_records(text: str) -> list[Record]:
    """Every record in a FASTA or multi-FASTA file."""
    entries = parse_fasta(text)
    if not entries:
        raise FastaError("no FASTA records found")
    return [_record_from_entry(h, s, i) for i, (h, s) in enumerate(entries)]


def read_fasta(text: str) -> Record:
    """The single record in a FASTA file.

    A multi-FASTA raises rather than returning the first of several: this
    is a single-document program, and picking one silently is how the wrong
    sequence ends up on screen under the right name.  Callers that mean to
    handle a set should use :func:`read_fasta_records`.
    """
    records = read_fasta_records(text)
    if len(records) > 1:
        raise FastaError(
            f"this file holds {len(records)} sequences "
            f"({', '.join(r.name for r in records[:3])}"
            f"{', ...' if len(records) > 3 else ''}); open one at a time"
        )
    return records[0]


def read_fasta_file(path: str | Path) -> Record:
    return read_fasta(Path(path).read_text(encoding="utf-8", errors="replace"))


# ---------------------------------------------------------------------------
# Pasted text
# ---------------------------------------------------------------------------
# What a person pastes is usually not a file.  It is a block of bases with
# no header at all, or a GenBank ORIGIN block complete with line numbers, or
# a sequence that picked up spaces and line breaks on its way through three
# other programs.  ``read_fasta`` rejects every one of those, correctly --
# they are not FASTA -- and that left the commonest way of getting a
# sequence into the program as the one way that did not work.

#: Characters to drop before deciding whether a paste is a sequence: the
#: line numbers of an ORIGIN block, and every kind of whitespace.  Nothing
#: else, because a stray letter is a reason to stop and say so.
_NOISE = re.compile(r"[\s\d]+")


def looks_like_bare_sequence(text: str) -> bool:
    """Whether this is nucleotides and nothing else.

    Deliberately strict about letters and forgiving about layout: digits
    and whitespace go, and what is left must be IUPAC.  A sequence with one
    typo in it is not silently repaired -- it is refused with the character
    named, because quietly dropping a letter shifts every coordinate after
    it and nothing downstream can tell.
    """
    body = _NOISE.sub("", text)
    if not body:
        return False
    upper = body.upper()
    if set(upper) & _PROTEIN_ONLY:
        return False
    return set(upper) <= set(IUPAC)


def read_pasted(text: str, name: str = "pasted sequence") -> list[Record]:
    """Read whatever someone pasted: FASTA, multi-FASTA, or bare bases.

    Always returns a list, even of one, because the caller has to handle
    the multi-record case anyway and an API that sometimes returns a list
    is an API every caller gets wrong once.
    """
    if not text or not text.strip():
        raise FastaError("nothing was pasted")
    if looks_like_fasta(text):
        return read_fasta_records(text)
    body = _NOISE.sub("", text)
    if not body:
        raise FastaError("that is only whitespace and numbers")
    upper = body.upper()
    if set(upper) & _PROTEIN_ONLY:
        bad = "".join(sorted(set(upper) & _PROTEIN_ONLY))
        raise FastaError(
            f"this looks like protein, not DNA (it contains {bad}); "
            f"this program works on nucleotide sequences"
        )
    unknown = sorted(set(upper) - set(IUPAC))
    if unknown:
        shown = ", ".join(repr(c) for c in unknown[:6])
        raise FastaError(
            f"not a sequence: found {shown} where only A, C, G, T and the "
            f"IUPAC ambiguity codes belong. If this is a FASTA file, it "
            f"needs a '>' header line."
        )
    return [Record(DnaSeq(body, circular=False, name=name),
                   description="pasted")]


def _header_for(record: Record) -> str:
    parts = [record.name or "sequence"]
    if record.description:
        parts.append(record.description)
    if record.seq.circular:
        # FASTA has nowhere else to put this, and losing it turns somebody's
        # plasmid into a linear fragment on the next read.
        parts.append("[topology=circular]")
    return ">" + " ".join(parts)


def write_fasta(
    records: Record | DnaSeq | list[Record], line_length: int = 70
) -> str:
    """Render one record, one bare sequence, or several records as FASTA.

    ``line_length`` is 70 by default, as NCBI writes it.
    """
    if line_length < 1:
        raise ValueError("line_length must be at least 1")

    if isinstance(records, DnaSeq):
        records = [Record(seq=records)]
    elif isinstance(records, Record):
        records = [records]

    out: list[str] = []
    for record in records:
        out.append(_header_for(record))
        bases = record.seq.bases
        if not bases:
            out.append("")
            continue
        for i in range(0, len(bases), line_length):
            out.append(bases[i:i + line_length])
    return "\n".join(out) + "\n"


def write_fasta_file(
    records: Record | DnaSeq | list[Record],
    path: str | Path,
    line_length: int = 70,
) -> None:
    Path(path).write_text(write_fasta(records, line_length), encoding="utf-8")
