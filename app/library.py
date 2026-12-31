"""The reference library: vectors you already have, used to annotate new ones.

The built-in library is cut from public records and covers what most
plasmids are made of.  It cannot cover what a particular lab's
constructs are made of -- an in-house promoter, a tag somebody designed,
the backbone everything there is built on.

So the viewer can be pointed at files the lab already trusts, GenBank or
``.dna``, and every named feature in them becomes something to look for.
The files are read once, their elements stored here, and the files
themselves are not kept or needed again.

What is stored is on this machine, in this program's own folder, and
goes nowhere -- the same promise the rest of the program makes.
"""

from __future__ import annotations

import json
import os
import pathlib
import threading

from app import paths
from plasmid.annotate import KnownFeature, load_library_from_files

FILE_NAME = "reference_library.json"
#: A label longer than this is a sentence somebody typed into a note
#: field, not the name of an element.
MAX_LABEL = 80
#: Elements shorter than this match everywhere and name nothing.
MIN_LENGTH = 15

_lock = threading.Lock()
_cache: tuple[float, list[KnownFeature]] | None = None


def path() -> pathlib.Path:
    return paths.writable_dir("user_data") / FILE_NAME


def load() -> list[KnownFeature]:
    """The stored library, read from disk at most once per change."""
    global _cache
    where = path()
    try:
        stamp = where.stat().st_mtime
    except OSError:
        _cache = None
        return []
    with _lock:
        if _cache is not None and _cache[0] == stamp:
            return _cache[1]
        try:
            stored = json.loads(where.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return []
        entries = [
            KnownFeature(name=e["name"], sequence=e["sequence"],
                         type=e.get("type", "misc_feature"), kind="dna",
                         note=e.get("note", ""))
            for e in stored.get("entries", [])
            if e.get("name") and e.get("sequence")
        ]
        _cache = (stamp, entries)
        return entries


def summary() -> dict:
    """What the screen says about it, without loading the sequences."""
    where = path()
    try:
        stored = json.loads(where.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"entries": 0, "files": 0, "names": [], "updated": None}
    names = sorted({e["name"] for e in stored.get("entries", [])})
    return {
        "entries": len(stored.get("entries", [])),
        "files": stored.get("files", 0),
        "names": names[:400],
        "updated": stored.get("updated"),
    }


def add(files: list[tuple[str, bytes]]) -> dict:
    """Learn from these files, keeping what is already known.

    ``files`` is (name, bytes): the browser hands a page a file's
    content and not its path, and the window hands over the same thing,
    so the library is built from bytes rather than from a folder the
    server goes and reads.
    """
    directory = paths.writable_dir("user_data")
    directory.mkdir(parents=True, exist_ok=True)
    scratch = directory / "reference_incoming"
    scratch.mkdir(exist_ok=True)
    written = []
    try:
        for index, (name, blob) in enumerate(files):
            # The name is only used for the extension and the error
            # message; it never decides where anything is written.
            suffix = pathlib.Path(name).suffix.lower()[:10]
            target = scratch / f"{index}{suffix}"
            target.write_bytes(blob)
            written.append((target, name))
        entries, problems = load_library_from_files(
            [t for t, _ in written], min_length=MIN_LENGTH)
    finally:
        for target, _ in written:
            target.unlink(missing_ok=True)
        try:
            scratch.rmdir()
        except OSError:
            pass

    # The scratch names are what load_library_from_files saw, so put the
    # real ones back before anybody reads them.
    real = {t.name: n for t, n in written}
    problems = [(real.get(n, n), why) for n, why in problems]

    entries = [e for e in entries if len(e.name) <= MAX_LABEL]
    kept = {e.name: e for e in load()}
    # The newest answer wins for a label that was already known: adding
    # a file is a correction as often as it is an addition.
    for entry in entries:
        kept[entry.name] = entry
    _write(kept.values(), len(files) - len(problems))
    return {**summary(), "added": len(entries), "problems":
            [{"file": n, "why": why} for n, why in problems]}


def clear() -> int:
    """Forget the lot. Returns how many entries went."""
    global _cache
    gone = summary()["entries"]
    path().unlink(missing_ok=True)
    _cache = None
    return gone


def _write(entries, files: int) -> None:
    global _cache
    import time

    target = path()
    draft = target.with_suffix(".part")
    body = {
        "files": files,
        "updated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "entries": [
            {"name": e.name, "sequence": e.sequence, "type": e.type,
             "note": e.note}
            for e in sorted(entries, key=lambda e: e.name)
        ],
    }
    draft.write_text(json.dumps(body), encoding="utf-8")
    os.replace(draft, target)
    _cache = None
