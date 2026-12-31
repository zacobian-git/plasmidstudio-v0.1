"""The last few constructs opened, so the start screen is not a blank wall.

SQLite, because it is in the standard library -- this program still
installs nothing -- and because the alternative, a JSON file rewritten
on every open, is how a list loses all ten entries to one interrupted
write.  The database is a single file and it is the only thing in this
program that outlives the process.

**What is stored, and why it is not only a path.**  A browser hands a
page the bytes of a file and its name, and withholds the path on
purpose; no amount of asking changes that.  A recent list of names that
cannot reopen anything is a list you read once and never click, so what
is kept is a copy of the record itself, written back out as GenBank.
That is also what makes a pasted sequence -- which never had a path --
sit in the list beside a file.  A ``path`` is stored when the opening
knew one, which today means a caller that sent one, and it is shown
when it is there.

The copies are on this machine, in this program's own folder, and the
list can be cleared from the screen that shows it.  Nothing is sent
anywhere: that was true before this file existed and it is still true.
"""

from __future__ import annotations

import hashlib
import os
import pathlib
import sqlite3
import time
from typing import Any

from app import paths
from plasmid.io_genbank import Record, read_genbank, write_genbank

ROOT = pathlib.Path(__file__).resolve().parents[1]
DB_NAME = "recents.sqlite3"
#: Where the file goes when it should not go in the usual place --
#: a test run, which would otherwise write its fixtures into the list
#: of things this machine's owner has opened.
DATA_DIR_ENV = paths.DATA_DIR_ENV

#: What the start screen shows.
SHOWN = 10
#: What the file keeps.  More than is shown, so that clearing one entry
#: reveals the one behind it rather than a gap, and still small enough
#: that the file stays a few hundred kilobytes.
KEPT = 30

SCHEMA = """
CREATE TABLE IF NOT EXISTS opened (
    id          INTEGER PRIMARY KEY,
    name        TEXT    NOT NULL,
    path        TEXT    NOT NULL DEFAULT '',
    source      TEXT    NOT NULL DEFAULT 'file',
    length      INTEGER NOT NULL,
    circular    INTEGER NOT NULL,
    features    INTEGER NOT NULL DEFAULT 0,
    fingerprint TEXT    NOT NULL,
    genbank     TEXT    NOT NULL,
    opened_at   REAL    NOT NULL
);
-- One row per molecule per name.  Opening the same file twice moves it
-- up the list; it does not make the list twice as long.
CREATE UNIQUE INDEX IF NOT EXISTS opened_once
    ON opened (name, fingerprint);
CREATE INDEX IF NOT EXISTS opened_recently ON opened (opened_at DESC);
"""


def database_path(data_dir: str | pathlib.Path | None = None) -> pathlib.Path:
    """Where the file lives.  Beside the enzyme cache, for one place to look.

    Read at the point of use rather than at import, so that setting the
    environment variable works whenever it is set.
    """
    # Not beside the program: in a packaged build that is a temporary
    # directory the installer unpacks and the exit deletes, so the
    # list would be empty at every launch.
    directory = (pathlib.Path(data_dir) if data_dir
                 else paths.writable_dir("user_data"))
    return directory / DB_NAME


def connect(data_dir: str | pathlib.Path | None = None) -> sqlite3.Connection:
    """A connection with the table in place.

    One per call, closed by the caller: the server answers requests on
    several threads, and a connection shared across them is the oldest
    way to make SQLite throw.
    """
    path = database_path(data_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(path, timeout=5.0)
    conn.row_factory = sqlite3.Row
    conn.executescript(SCHEMA)
    return conn


def _fingerprint(record: Record) -> str:
    """What makes this the same construct as the one already listed.

    The bases and the topology, not the name: the same plasmid saved
    under two names is two entries, which is right, and the same name
    over two different sequences is two entries as well, which matters
    more -- they are different molecules and only one of them is the
    one you meant.
    """
    digest = hashlib.sha256()
    digest.update(record.seq.bases.upper().encode("ascii", errors="replace"))
    digest.update(b"|circular" if record.seq.circular else b"|linear")
    return digest.hexdigest()


def remember(
    record: Record,
    name: str,
    source: str = "file",
    path: str = "",
    data_dir: str | pathlib.Path | None = None,
) -> None:
    """Put this construct at the top of the list.

    Never raises: a recent list is a convenience, and a read-only disk
    or a locked file is no reason to refuse to open a plasmid.
    """
    try:
        text = write_genbank(record)
        with connect(data_dir) as conn:
            conn.execute(
                """
                INSERT INTO opened
                    (name, path, source, length, circular, features,
                     fingerprint, genbank, opened_at)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)
                ON CONFLICT (name, fingerprint) DO UPDATE SET
                    opened_at = excluded.opened_at,
                    path      = CASE WHEN excluded.path <> ''
                                     THEN excluded.path ELSE opened.path END,
                    source    = excluded.source,
                    features  = excluded.features,
                    genbank   = excluded.genbank
                """,
                (
                    name or record.seq.name or "untitled",
                    path,
                    source,
                    len(record.seq),
                    1 if record.seq.circular else 0,
                    len(record.features),
                    _fingerprint(record),
                    text,
                    time.time(),
                ),
            )
            # Trimmed here rather than on read, so the file does not grow
            # for the lifetime of the install.
            conn.execute(
                """
                DELETE FROM opened WHERE id NOT IN (
                    SELECT id FROM opened ORDER BY opened_at DESC LIMIT ?
                )
                """,
                (KEPT,),
            )
    # Everything, deliberately. This is the one place in the program
    # where a bare catch is right: the caller has a plasmid open and on
    # screen, and no failure to write a convenience list is worth
    # taking that away. A broken database, a read-only disk, a record
    # that will not serialise -- all of them end here, quietly.
    except Exception:  # noqa: BLE001
        return


def recent(
    limit: int = SHOWN, data_dir: str | pathlib.Path | None = None
) -> list[dict[str, Any]]:
    """The most recently opened constructs, newest first.

    Without their sequences: the list is drawn from this, and shipping
    ten GenBank files to the page to draw ten lines of text would make
    opening the start screen the slowest thing the program does.
    """
    try:
        with connect(data_dir) as conn:
            rows = conn.execute(
                """
                SELECT id, name, path, source, length, circular, features,
                       opened_at
                  FROM opened ORDER BY opened_at DESC LIMIT ?
                """,
                (max(1, min(int(limit), KEPT)),),
            ).fetchall()
    except (sqlite3.Error, OSError):
        # A list that cannot be read is an empty list, not an error
        # page over the one thing the start screen is for.
        return []
    return [
        {
            "id": row["id"],
            "name": row["name"],
            "path": row["path"],
            "source": row["source"],
            "length": row["length"],
            "circular": bool(row["circular"]),
            "features": row["features"],
            "opened_at": row["opened_at"],
        }
        for row in rows
    ]


def reopen(
    entry_id: int, data_dir: str | pathlib.Path | None = None
) -> tuple[Record, str]:
    """The record and the name behind one entry.

    Read from the copy, not from the path: the file may have been
    moved, renamed or deleted since, and a recent list that breaks when
    a folder is tidied is worse than none.
    """
    with connect(data_dir) as conn:
        row = conn.execute(
            "SELECT name, genbank FROM opened WHERE id = ?", (int(entry_id),)
        ).fetchone()
    if row is None:
        raise LookupError("that entry is no longer in the recent list")
    return read_genbank(row["genbank"]), row["name"]


def forget(entry_id: int, data_dir: str | pathlib.Path | None = None) -> int:
    """Drop one entry.  Returns how many rows went, which is 0 or 1."""
    with connect(data_dir) as conn:
        return conn.execute(
            "DELETE FROM opened WHERE id = ?", (int(entry_id),)
        ).rowcount


def clear(data_dir: str | pathlib.Path | None = None) -> int:
    """Drop the lot, including the stored copies.  Returns how many went."""
    with connect(data_dir) as conn:
        return conn.execute("DELETE FROM opened").rowcount
