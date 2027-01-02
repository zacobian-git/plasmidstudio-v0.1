"""Local HTTP server for the PlasmidStudio viewer.

Why the standard library and not Flask
--------------------------------------
The engine carries no dependencies on purpose, and that reasoning applies
with more force to the shell that has to go into a signed installer.  This
app serves one user on one machine; ``http.server`` is sufficient for that
and keeps ``pip install`` out of the picture entirely.

Why it binds to 127.0.0.1
-------------------------
Unpublished sequence must not leave the machine.  The socket is bound to
the loopback interface, so nothing on the network can reach it.  Do not
change the host to 0.0.0.0 without thinking hard about that; this server
has no authentication and is not written to face a network.
"""

from __future__ import annotations

import base64
import binascii
from dataclasses import dataclass, field
import json
import math
import errno
import hmac
import mimetypes
import os
import socket
import threading
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from app import paths
from plasmid import (
    Record,
    Trace,
    looks_like_fasta,
    looks_like_dna,
    read_fasta_records,
    read_genbank,
    read_dna,
    write_fasta,
    write_genbank,
)

from . import api
from . import library
from . import recents
from . import update_check

# bundled_dir, not __file__: a one-file build unpacks itself into a
# temporary directory and __file__ points inside it, which happens to
# work -- but the demo below resolves through parents[1], which does
# not. One rule for both, so neither surprises the other.
STATIC_DIR = paths.bundled_dir("app") / "static"
MAX_UPLOAD_BYTES = 32 * 1024 * 1024


#: How many edits back the user can go.  Each step holds a whole record;
#: a plasmid is small, but a chromosome pasted in by accident is not, so
#: the stack is bounded rather than trusted to stay short.
MAX_UNDO = 25


@dataclass
class OpenMolecule:
    """One molecule the user has open, with its own undo history.

    The history belongs to the molecule, not to the window. Undoing
    after switching away and back should undo THIS molecule's last
    edit, not whatever was edited most recently somewhere else.
    """

    key: int
    record: Record
    source_name: str
    history: list[Record] = field(default_factory=list)
    #: Traces from the last clone check on this molecule, so a
    #: chromatogram can be drawn without uploading the file again.
    traces: list[Trace] = field(default_factory=list)
    #: Counts every change to this molecule, including an undo -- which
    #: is a change like any other, so going back to the saved record
    #: still reads as edited.  Erring that way is the safe direction:
    #: the question it answers is whether to warn before closing.
    revision: int = 0
    #: The revision last written to a GenBank file.
    saved: int = 0

    @property
    def label(self) -> str:
        return self.record.seq.name or self.source_name or "untitled"


class Session:
    """Every open molecule, and which one the tools act on.

    This was a single-document app. The tools still are: each one asks
    for `require()` and gets the active molecule, exactly as before.
    What changed is that there can now be more than one to choose
    from, which is what a double digest needs -- you pick the plasmid
    you mean before you pick the enzymes.

    The old interface is kept in full and delegates to the active
    molecule, so no route or tool had to be rewritten to allow this.
    """

    def __init__(self) -> None:
        self._molecules: list[OpenMolecule] = []
        self._active: int = -1
        self._next_key: int = 1
        self._lock = threading.Lock()
        self._request = threading.local()

    # -- what the active molecule is -------------------------------

    def bind(self, key: int | None) -> None:
        """Say which molecule the request on this thread is about.

        With tabs, "the active molecule" can change between a request
        being sent and being answered, and a second browser window has
        an idea of its own. An edit has to land on the plasmid it was
        made on, so a request names it, and until the next ``bind`` on
        this thread that one is current. None goes back to the active.
        """
        self._request.key = key

    @property
    def key(self) -> int | None:
        here = self._current
        return here.key if here else None

    @property
    def _current(self) -> OpenMolecule | None:
        wanted = getattr(self._request, "key", None)
        if wanted is not None:
            return next((m for m in self._molecules if m.key == wanted), None)
        if 0 <= self._active < len(self._molecules):
            return self._molecules[self._active]
        return None

    @property
    def record(self) -> Record | None:
        here = self._current
        return here.record if here else None

    @property
    def source_name(self) -> str:
        here = self._current
        return here.source_name if here else ""

    @property
    def traces(self) -> list[Trace]:
        here = self._current
        return here.traces if here else []

    def require(self) -> Record:
        record = self.record
        if record is None:
            raise LookupError("no sequence is open")
        return record

    # -- opening, closing, switching -------------------------------

    def set(self, record: Record, source_name: str,
            derived: bool = False) -> int:
        """Open a molecule alongside the others and make it active.

        ``derived`` marks one this program worked out rather than read
        from a file -- a digest fragment, a PCR product, a ligation.
        It exists nowhere but here, so it starts a revision ahead of
        what is saved and closing its tab asks first.  A molecule read
        from a file needs no such warning: closing it loses nothing.
        """
        with self._lock:
            molecule = OpenMolecule(self._next_key, record, source_name,
                                    revision=1 if derived else 0)
            self._next_key += 1
            self._molecules.append(molecule)
            self._active = len(self._molecules) - 1
            return molecule.key

    def switch(self, key: int) -> Record:
        with self._lock:
            for index, molecule in enumerate(self._molecules):
                if molecule.key == key:
                    self._active = index
                    return molecule.record
            raise LookupError("that molecule is not open")

    def close(self, key: int) -> None:
        """Close one molecule and fall back to its neighbour."""
        with self._lock:
            for index, molecule in enumerate(self._molecules):
                if molecule.key == key:
                    del self._molecules[index]
                    if index < self._active:
                        self._active -= 1
                    self._active = min(self._active, len(self._molecules) - 1)
                    return
            raise LookupError("that molecule is not open")

    def clear(self) -> None:
        """Close everything: back to the start screen.

        Not "close the active one". The File menu's Close means the
        user is done, and a start screen with three plasmids still
        loaded behind it would be a lie.
        """
        with self._lock:
            self._molecules.clear()
            self._active = -1

    @property
    def edited(self) -> bool:
        """Whether closing the program now would lose an edit."""
        return any(m.revision != m.saved for m in self._molecules)

    def listing(self) -> list[dict[str, object]]:
        """What the molecule pickers show."""
        return [
            {
                "key": m.key,
                "name": m.label,
                "source": m.source_name,
                "length": len(m.record.seq),
                "circular": m.record.seq.circular,
                "active": index == self._active,
                "edited": m.revision != m.saved,
            }
            for index, m in enumerate(self._molecules)
        ]

    def get(self, key: int) -> Record:
        """One molecule's record WITHOUT making it active.

        A double digest reads a plasmid the user picked in a dropdown;
        that is not the same as switching the whole window to it.
        """
        for molecule in self._molecules:
            if molecule.key == key:
                return molecule.record
        raise LookupError("that molecule is not open")

    # -- editing the active molecule -------------------------------

    def apply(self, record: Record) -> None:
        """Make ``record`` current, keeping the old one for undo."""
        with self._lock:
            here = self._current
            if here is None:
                raise LookupError("no sequence is open")
            here.history.append(here.record)
            del here.history[:-MAX_UNDO]
            here.record = record
            here.revision += 1

    def touch(self) -> None:
        """Note a change that was made without going through ``apply``."""
        here = self._current
        if here is not None:
            here.revision += 1

    @property
    def revision(self) -> int:
        here = self._current
        return here.revision if here else 0

    def mark_saved(self, revision: int | None = None) -> None:
        """This molecule was written to a file, as it stood at ``revision``.

        The revision is named when the writing took a while -- a Save
        dialog can stand open through another edit -- so that only what
        is really in the file counts as saved.
        """
        here = self._current
        if here is not None:
            here.saved = here.revision if revision is None else revision

    def undo(self) -> Record:
        with self._lock:
            here = self._current
            if here is None or not here.history:
                raise LookupError("there is nothing to undo")
            here.record = here.history.pop()
            here.revision += 1
            return here.record

    @property
    def can_undo(self) -> bool:
        here = self._current
        return bool(here and here.history)

    # -- traces ----------------------------------------------------

    def set_traces(self, traces: list[Trace]) -> None:
        with self._lock:
            here = self._current
            if here is not None:
                here.traces = traces

    def trace(self, index: int) -> Trace:
        with self._lock:
            traces = self.traces
            if not 0 <= index < len(traces):
                raise LookupError(
                    "that read is not loaded; run the clone check again"
                )
            return traces[index]


SESSION = Session()


def _demo_record() -> Record:
    """The synthetic construct from demo/build_demo.py, for a first look."""
    import sys

    demo_dir = paths.bundled_dir("demo")
    sys.path.insert(0, str(demo_dir))
    try:
        import build_demo  # type: ignore

        return build_demo.build()
    finally:
        sys.path.remove(str(demo_dir))


def _primers_from(query) -> list[tuple[int, int, int, str, str]]:
    """Oligos to draw that are not features of the molecule.

    Spelled ``primer=start:end:strand:bases:label``, repeated, with
    the label last because it is the only field that may itself hold
    a colon -- people name primers after positions. The PCR
    window's pair lives in a text box and nowhere else, and it still
    has to appear on the map -- which is the view people navigate by,
    and the one that answers "where does this thing land" without
    reading a number.

    A malformed one is skipped rather than refused: the map is worth
    drawing without it, and a blank panel in place of a plasmid is a
    worse answer than a plasmid missing an arrow.
    """
    out: list[tuple[int, int, int, str, str]] = []
    for raw in query.get("primer", []):
        bits = raw.split(":", 4)
        if len(bits) < 3:
            continue
        try:
            start, end, strand = int(bits[0]), int(bits[1]), int(bits[2])
        except ValueError:
            continue
        bases = bits[3].upper() if len(bits) > 3 else ""
        if bases and set(bases) - set("ACGTRYMKSWBDHVN"):
            bases = ""
        out.append((start, end, strand, bits[4] if len(bits) > 4 else "",
                    bases))
    return out


def _selection_from(query) -> tuple[int, int] | None:
    """Read a selection off the query string, or None if there is none.

    Both bounds or neither: half a selection is a bug somewhere, and
    guessing the other half would draw a span nobody asked for.
    """
    return _span_from(query, "sel_start", "sel_end")


def _span_from(query, first: str, second: str) -> tuple[int, int] | None:
    start, end = query.get(first), query.get(second)
    if not start or not end:
        return None
    try:
        return int(start[0]), int(end[0])
    except ValueError:
        return None


def _window_from(query) -> dict:
    """The stretch of a zoomed linear map, or nothing for the whole of it."""
    try:
        first, span, width = (float(query[k][0])
                              for k in ("win_first", "win_span", "win_width"))
    except (KeyError, ValueError):
        return {}
    if not all(map(math.isfinite, (first, span, width))):
        return {}
    return {"window": (first, span), "width": min(max(width, 300.0), 8000.0)}


def _keyed(query) -> Record:
    """The molecule a request names, or the one the page has open.

    A window with its own picker asks about a molecule that is not
    necessarily the active one -- the cloning wizard was the first,
    and the PCR window is the second. Falling back rather than
    refusing keeps every older caller, which sends no key, working
    against the active record exactly as before.
    """
    key = query.get("key", [""])[0]
    return SESSION.get(int(key)) if key.isdigit() else SESSION.require()


def _dna_source(query) -> str | None:
    """Which provenance the DNA has, for working out methylation.

    Spelled ``dna`` in the query string rather than ``source``, which this
    server already uses for the file a record was read from.  An unknown
    value is not an error: the engine falls back to the standard dam+ dcm+
    assumption, which is the safe direction to be wrong in.
    """
    value = query.get("dna", [""])[0]
    return value or None


def _min_aa(value) -> int | None:
    """How long an ORF has to be, or None to let the sequence decide.

    ``auto`` means the threshold comes from the molecule's own base
    composition rather than from a number typed into the form.  Anything
    unparseable falls back to the documented default instead of raising:
    a bad length is a question about a search, not a broken request.
    """
    if isinstance(value, str) and value.strip().lower() == "auto":
        return None
    try:
        return max(1, int(value))
    except (TypeError, ValueError):
        return 50


def _molecule_from(query) -> int | None:
    """Which molecule a request names, or None for the active one."""
    raw = query.get("mol", [""])[0]
    return int(raw) if raw.isdigit() else None


def _opened(record: Record, key: int | None) -> dict[str, object]:
    """A record as the page adopts it, with what its tab needs to know."""
    return {**api.record_json(record), "key": key,
            "can_undo": SESSION.can_undo}


#: Said here rather than left to ``mimetypes``, which on Windows reads
#: the registry: other software sets .js to text/plain there, and a
#: browser told not to guess then refuses to run the page's own script.
CONTENT_TYPES = {
    ".html": "text/html; charset=utf-8",
    ".js": "text/javascript; charset=utf-8",
    ".css": "text/css; charset=utf-8",
    ".svg": "image/svg+xml",
}

#: The cookie that carries the desktop window's token.
TOKEN_COOKIE = "plasmidstudio_token"


class Handler(BaseHTTPRequestHandler):
    server_version = "PlasmidStudio"

    #: Set by the desktop shell. When it is, only the window that was
    #: opened with it is answered: loopback is shared by everyone
    #: logged in to the machine, and a lab PC has several.
    token: str | None = None

    #: Set by the desktop shell: called with the paths a second launch
    #: was asked to open, so that they open in the window already there.
    on_open = None

    # -- who is asking --------------------------------------------------

    def _refusal(self, url) -> str | None:
        """Why this request should not be answered, or None.

        Binding to loopback keeps the network out. It does not keep out
        a web page open in the same machine's browser, which can send
        requests here too, or point a name of its own at 127.0.0.1 and
        read the replies.
        """
        port = self.server.server_address[1]
        ours = {f"127.0.0.1:{port}", f"localhost:{port}"}
        if (self.headers.get("Host") or "").lower() not in ours:
            return "unexpected host"
        origin = self.headers.get("Origin")
        if origin is not None and origin.lower() not in {
                f"http://{name}" for name in ours}:
            return "requests from other pages are not answered"
        if (url.path.startswith("/api/")
                and self.headers.get("Sec-Fetch-Site")
                in ("cross-site", "same-site")):
            return "requests from other pages are not answered"
        if self.token is not None and not self._has_token():
            return "open PlasmidStudio from its own window"
        return None

    def _has_token(self) -> bool:
        given = [self.headers.get("X-PlasmidStudio-Token") or ""]
        for part in (self.headers.get("Cookie") or "").split(";"):
            name, _, value = part.strip().partition("=")
            if name == TOKEN_COOKIE:
                given.append(value)
        return any(self._is_token(value) for value in given)

    def _is_token(self, value: str) -> bool:
        return self.token is not None and hmac.compare_digest(
            value.encode("utf-8", "replace"), self.token.encode("ascii"))

    def _admit(self) -> None:
        """Swap the token in the window's first address for a cookie."""
        self.send_response(HTTPStatus.SEE_OTHER)
        self.send_header("Location", "/")
        self.send_header(
            "Set-Cookie",
            f"{TOKEN_COOKIE}={self.token}; Path=/; HttpOnly; SameSite=Strict")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", "0")
        self.end_headers()

    # -- plumbing -------------------------------------------------------

    def log_message(self, fmt: str, *args) -> None:  # noqa: A003
        pass  # Keep the console clean; errors still surface in responses.

    def _send(self, status: int, body: bytes, content_type: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        # This app is local-only; make sure nothing is cached between runs.
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, payload, status: int = HTTPStatus.OK) -> None:
        body = json.dumps(payload).encode("utf-8")
        self._send(status, body, "application/json; charset=utf-8")

    def _error(self, message: str, status: int = HTTPStatus.BAD_REQUEST) -> None:
        self._json({"error": message}, status)

    def _report(self, text: str) -> None:
        """A result as text, for a notebook.

        Sent as a body rather than wrapped in JSON: both the browser and
        the desktop window have to turn it into a file, and a string
        that has been through JSON has to be unwrapped again by each of
        them first.
        """
        self._send(HTTPStatus.OK, text.encode("utf-8"),
                   "text/plain; charset=utf-8")

    def _read_body(self) -> bytes:
        length = int(self.headers.get("Content-Length") or 0)
        if length > MAX_UPLOAD_BYTES:
            raise ValueError("upload too large")
        return self.rfile.read(length)

    # -- routing --------------------------------------------------------

    def do_GET(self) -> None:  # noqa: N802
        url = urlparse(self.path)
        query = parse_qs(url.query)
        route = url.path
        if (route == "/" and self.token is not None
                and self._is_token(query.get("token", [""])[0])):
            return self._admit()
        refusal = self._refusal(url)
        if refusal:
            return self._error(refusal, HTTPStatus.FORBIDDEN)
        SESSION.bind(_molecule_from(query))

        try:
            if route in ("/", "/index.html"):
                return self._static("index.html")
            if route.startswith("/static/"):
                return self._static(route[len("/static/"):])
            if route == "/api/library":
                return self._json(library.summary())
            if route == "/api/enzymes":
                return self._json(api.enzyme_catalogue())
            if route == "/api/record":
                return self._json(_opened(SESSION.require(), SESSION.key))
            if route == "/api/sites":
                # A key, because the cloning window asks about the
                # vector and the insert, neither of which need be the
                # molecule the main window is showing.
                key = query.get("key", [""])[0]
                return self._json(
                    api.sites_json(
                        SESSION.get(int(key)) if key.isdigit()
                        else SESSION.require(),
                        query.get("enzymes"), _dna_source(query))
                )
            if route == "/api/digest":
                return self._json(
                    api.digest_json(SESSION.require(), query.get("enzymes", []),
                                    _dna_source(query))
                )
            if route == "/api/methylation":
                return self._json(api.methylation_sources_json())
            if route == "/api/update":
                # A read of what the background check recorded, never a
                # check of its own: the page asks for this on every
                # start, and a start that waited on GitHub would be a
                # start that needs GitHub.
                return self._json(update_check.last_result())

            if route == "/api/about":
                return self._json(
                    api.about_json(SESSION.record, SESSION.source_name)
                )
            if route == "/api/feature":
                return self._json(api.feature_sequence_json(
                    SESSION.require(), int(query.get("index", ["-1"])[0])
                ))
            if route == "/api/sequence":
                start = int(query.get("start", ["0"])[0])
                end_values = query.get("end")
                end = int(end_values[0]) if end_values else None
                return self._json(api.sequence_json(SESSION.require(), start, end))
            if route == "/api/map":
                # A workspace can show a molecule other than the
                # active one, so the map has to be askable by key.
                key = query.get("key", [""])[0]
                svg = api.map_svg(
                    SESSION.get(int(key)) if key.isdigit()
                    else SESSION.require(),
                    query.get("enzymes"),
                    linear=query.get("linear", ["0"])[0] == "1",
                    rotation=float(query.get("rotation", ["0"])[0]),
                    selection=_selection_from(query),
                    cut=query.get("cut", ["0"])[0] == "1",
                    dna_source=_dna_source(query),
                    show_orfs=query.get("orfs", ["0"])[0] == "1",
                    orf_confidence=query.get("orf_conf", ["medium"])[0],
                    primers=_primers_from(query),
                    amplicon=_span_from(query, "amp_start", "amp_end"),
                    **_window_from(query),
                )
                return self._send(HTTPStatus.OK, svg.encode("utf-8"), "image/svg+xml")
            if route == "/api/trace.svg":
                from plasmid.render_trace import TraceRenderError, chromatogram_svg

                trace = SESSION.trace(int(query.get("read", ["0"])[0]))
                at = int(query.get("at", ["0"])[0])
                # A window has to stay readable: past a few hundred bases
                # the peaks are a pixel wide and the letters overlap.
                bases = max(6, min(int(query.get("bases", ["40"])[0]), 300))
                mark = query.get("mark", [""])[0]
                try:
                    svg = chromatogram_svg(
                        trace, centre=at, bases=bases,
                        mark=int(mark) if mark else None,
                    )
                except TraceRenderError as exc:
                    return self._error(str(exc))
                return self._send(
                    HTTPStatus.OK, svg.encode("utf-8"), "image/svg+xml")

            if route == "/api/export/genbank":
                revision = SESSION.revision
                text = write_genbank(SESSION.require())
                # A desktop Save dialog can still be cancelled, so that
                # window asks for a draft and reports back once the file
                # is written.
                if query.get("draft"):
                    return self._json({"text": text, "revision": revision})
                # GenBank holds the whole record, so writing one is the
                # save this app has.  FASTA below is not: it keeps the
                # bases and drops every annotation, so it leaves the
                # molecule as unsaved as it was.
                SESSION.mark_saved()
                return self._send(
                    HTTPStatus.OK, text.encode("utf-8"), "chemical/seq-na-genbank"
                )
            if route == "/api/export/fasta":
                text = write_fasta(SESSION.require())
                return self._send(
                    HTTPStatus.OK, text.encode("utf-8"), "chemical/seq-na-fasta"
                )
            if route == "/api/primers/design":
                return self._json(api.design_json(
                    SESSION.require(),
                    int(query.get("start", ["0"])[0]),
                    int(query.get("end", ["0"])[0]),
                    query.get("forward_tail", [""])[0],
                    query.get("reverse_tail", [""])[0],
                    int(query.get("limit", ["5"])[0]),
                    api._conditions_from(query),
                ))
            # A key on both, because the PCR window carries its own
            # template picker: the pair you are checking need not be
            # against the molecule the main window happens to show.
            if route == "/api/primers/inspect":
                return self._json(api.inspect_primer_json(
                    _keyed(query),
                    query.get("seq", [""])[0],
                    api._conditions_from(query),
                ))
            if route == "/api/pcr":
                return self._json(api.pcr_json(
                    _keyed(query),
                    query.get("forward", [""])[0],
                    query.get("reverse", [""])[0],
                    api._conditions_from(query),
                ))
            if route == "/api/mutagenesis":
                start = int(query.get("start", ["0"])[0])
                end_values = query.get("end")
                end = int(end_values[0]) if end_values else start + 1
                return self._json(api.mutagenesis_json(
                    SESSION.require(),
                    start,
                    end,
                    query.get("bases", [""])[0],
                    strategy=query.get("strategy", ["back_to_back"])[0],
                ))
            if route == "/api/orfs":
                return self._json(api.orfs_json(
                    SESSION.require(),
                    min_aa=_min_aa(query.get("min_aa", ["50"])[0]),
                    alternative_starts=query.get("alt_starts", ["0"])[0] == "1",
                    both_strands=query.get("both_strands", ["1"])[0] == "1",
                ))
            if route == "/api/fragments":
                return self._json(
                    api.fragments_json(SESSION.require(), query.get("enzymes", []))
                )
            if route == "/api/ligate":
                return self._json(
                    api.ligate_json(SESSION.require(), query.get("enzymes", []))
                )
            if route == "/api/workbench":
                key = query.get("key", [""])[0]
                return self._json(api.workbench_json(
                    SESSION.get(int(key)) if key.isdigit()
                    else SESSION.require(),
                    query.get("enzymes", []),
                    _dna_source(query),
                ))

            if route == "/api/clonecut":
                key = query.get("key", [""])[0]
                return self._json(api.cloning_cut_json(
                    SESSION.get(int(key)) if key.isdigit()
                    else SESSION.require(),
                    query.get("enzymes", []), _dna_source(query),
                    side=query.get("side", ["vector"])[0]))

            if route == "/api/cloningscheme":
                return self._send(HTTPStatus.OK,
                                  api.cloning_scheme_svg(query)
                                  .encode("utf-8"),
                                  "image/svg+xml")

            if route == "/api/cloning":
                def piece(name):
                    raw = query.get(name, [""])[0]
                    return int(raw) if raw.lstrip("-").isdigit() else None

                def molecule(name):
                    raw = query.get(name, [""])[0]
                    return (SESSION.get(int(raw)) if raw.isdigit()
                            else SESSION.require())

                return self._json(api.restriction_cloning_json(
                    molecule("vector"), query.get("venz", []),
                    piece("vpiece"),
                    molecule("insert"), query.get("ienz", []),
                    piece("ipiece"),
                    insert_type=query.get("itype", [""])[0],
                    insert_label=query.get("ilabel", [""])[0],
                    orientation=int(query.get("orient", ["0"])[0] or 0),
                ))

            # The construct as a file, without a tab for it, like
            # the digest and PCR pieces above.
            if route in ("/api/cloningsave", "/api/cloning/piece.gb"):
                def piece3(name):
                    raw = query.get(name, [""])[0]
                    return int(raw) if raw.lstrip("-").isdigit() else None

                def molecule3(name):
                    raw = query.get(name, [""])[0]
                    return (SESSION.get(int(raw)) if raw.isdigit()
                            else SESSION.require())

                try:
                    product = api.cloning_product_record(
                        molecule3("vector"), query.get("venz", []),
                        piece3("vpiece"),
                        molecule3("insert"), query.get("ienz", []),
                        piece3("ipiece"),
                        insert_type=query.get("itype", [""])[0],
                        insert_label=query.get("ilabel", [""])[0],
                        orientation=int(query.get("orient", ["0"])[0] or 0),
                    )
                except ValueError as err:
                    return self._error(str(err))
                if route.endswith(".gb"):
                    return self._send(
                        HTTPStatus.OK,
                        write_genbank(product).encode("utf-8"),
                        "chemical/seq-na-genbank")
                # Opened as a tab of its own, and switched to: the
                # product is the thing you came here to make, and
                # leaving it behind the window that built it means
                # exporting it is a puzzle.
                new_key = SESSION.set(product, product.seq.name or "product",
                                      derived=True)
                SESSION.bind(new_key)
                return self._json(_opened(product, new_key))

            if route == "/api/cloningmap":
                def piece2(name):
                    raw = query.get(name, [""])[0]
                    return int(raw) if raw.lstrip("-").isdigit() else None

                def mol2(name):
                    raw = query.get(name, [""])[0]
                    return (SESSION.get(int(raw)) if raw.isdigit()
                            else SESSION.require())

                svg = api.cloning_product_svg(
                    mol2("vector"), query.get("venz", []), piece2("vpiece"),
                    mol2("insert"), query.get("ienz", []), piece2("ipiece"),
                    insert_type=query.get("itype", [""])[0],
                    insert_label=query.get("ilabel", [""])[0],
                    orientation=int(query.get("orient", ["0"])[0] or 0),
                )
                return self._send(HTTPStatus.OK, svg.encode("utf-8"),
                                  "image/svg+xml")

            # -- keeping what a window worked out ---------------------
            #
            # Each of these windows used to end at the screen.  The
            # fragment and the amplicon are molecules, so they open as
            # tabs of their own and are then saved by every route that
            # already saves a molecule; the reports are text, for a
            # notebook, and go out as text.

            if route == "/api/digest/save":
                try:
                    fragment = api.digest_fragment_record(
                        _keyed(query), query.get("enzymes", []),
                        int(query.get("piece", ["0"])[0] or 0),
                        _dna_source(query))
                except ValueError as err:
                    return self._error(str(err))
                # Opened and switched to, as a cloning product is: the
                # band is the thing you came here for, and leaving it
                # behind the window that found it means exporting it is
                # a puzzle.
                new_key = SESSION.set(fragment, fragment.seq.name or "fragment",
                                      derived=True)
                SESSION.bind(new_key)
                return self._json(_opened(fragment, new_key))

            if route == "/api/pcr/save":
                try:
                    product = api.pcr_product_record(
                        _keyed(query),
                        query.get("forward", [""])[0],
                        query.get("reverse", [""])[0],
                        int(query.get("product", ["0"])[0] or 0),
                        api._conditions_from(query),
                        forward_name=query.get("fname", [""])[0],
                        reverse_name=query.get("rname", [""])[0],
                    )
                except ValueError as err:
                    return self._error(str(err))
                new_key = SESSION.set(product, product.seq.name or "amplicon",
                                      derived=True)
                SESSION.bind(new_key)
                return self._json(_opened(product, new_key))

            # What the window made, rather than what it was pointed
            # at.  Sent as FASTA bytes, like /api/export/fasta, and
            # like it these leave the open molecule as unsaved as it
            # was: no annotation goes into a FASTA file.
            # One piece, as a file, without opening a tab for it.
            # Saving a fragment and keeping a fragment are different
            # wishes: going through /api/digest/save would leave a tab
            # behind every time somebody only wanted the file.
            if route == "/api/digest/piece.gb":
                try:
                    piece = api.digest_fragment_record(
                        _keyed(query), query.get("enzymes", []),
                        int(query.get("piece", ["0"])[0] or 0),
                        _dna_source(query))
                except ValueError as err:
                    return self._error(str(err))
                return self._send(HTTPStatus.OK,
                                  write_genbank(piece).encode("utf-8"),
                                  "chemical/seq-na-genbank")

            if route == "/api/pcr/piece.gb":
                try:
                    piece = api.pcr_product_record(
                        _keyed(query),
                        query.get("forward", [""])[0],
                        query.get("reverse", [""])[0],
                        int(query.get("product", ["0"])[0] or 0),
                        forward_name=query.get("fname", [""])[0],
                        reverse_name=query.get("rname", [""])[0])
                except ValueError as err:
                    return self._error(str(err))
                return self._send(HTTPStatus.OK,
                                  write_genbank(piece).encode("utf-8"),
                                  "chemical/seq-na-genbank")

            if route == "/api/digest/fragments.fasta":
                try:
                    text = api.digest_fragments_fasta(
                        _keyed(query), query.get("enzymes", []),
                        _dna_source(query))
                except ValueError as err:
                    return self._error(str(err))
                return self._send(HTTPStatus.OK, text.encode("utf-8"),
                                  "chemical/seq-na-fasta")

            if route == "/api/pcr/products.fasta":
                try:
                    text = api.pcr_products_fasta(
                        _keyed(query),
                        query.get("forward", [""])[0],
                        query.get("reverse", [""])[0],
                        forward_name=query.get("fname", [""])[0],
                        reverse_name=query.get("rname", [""])[0])
                except ValueError as err:
                    return self._error(str(err))
                return self._send(HTTPStatus.OK, text.encode("utf-8"),
                                  "chemical/seq-na-fasta")

            if route == "/api/digest/report":
                return self._report(api.digest_report(
                    _keyed(query), query.get("enzymes", []),
                    _dna_source(query)))

            if route == "/api/pcr/report":
                return self._report(api.pcr_report(
                    _keyed(query),
                    query.get("forward", [""])[0],
                    query.get("reverse", [""])[0],
                    api._conditions_from(query),
                    forward_name=query.get("fname", [""])[0],
                    reverse_name=query.get("rname", [""])[0],
                ))

            if route == "/api/cloning/report":
                def piece4(name):
                    raw = query.get(name, [""])[0]
                    return int(raw) if raw.lstrip("-").isdigit() else None

                def molecule4(name):
                    raw = query.get(name, [""])[0]
                    return (SESSION.get(int(raw)) if raw.isdigit()
                            else SESSION.require())

                return self._report(api.cloning_report(
                    molecule4("vector"), query.get("venz", []),
                    piece4("vpiece"),
                    molecule4("insert"), query.get("ienz", []),
                    piece4("ipiece"),
                    insert_type=query.get("itype", [""])[0],
                    insert_label=query.get("ilabel", [""])[0],
                    orientation=int(query.get("orient", ["0"])[0] or 0),
                ))

            if route == "/api/inserttypes":
                return self._json({"types": api.insert_types_json()})

            if route == "/api/molecules":
                return self._json({"molecules": SESSION.listing()})

            if route == "/api/doubledigest":
                names = query.get("name", [])
                if len(names) != 2 or not all(names):
                    raise ValueError("give exactly two enzymes")
                return self._json(
                    api.double_digest_json(names[0], names[1]))

            if route == "/api/enzyme":
                names = query.get("name", [])
                if not names or not names[0]:
                    raise ValueError("which enzyme?")
                where = query.get("at", [""])[0]
                return self._json(api.enzyme_detail_json(
                    SESSION.require(), names[0],
                    int(where) if where.isdigit() else None,
                ))
            if route == "/api/goldengate":
                return self._json(api.golden_gate_json(
                    SESSION.require(),
                    (query.get("enzyme", ["BsaI"])[0] or "BsaI"),
                ))
            if route == "/api/gibson":
                return self._json(api.gibson_json(
                    SESSION.require(),
                    query.get("enzymes", []),
                    max(8, min(int(query.get("min_overlap", ["15"])[0]), 200)),
                ))
            if route == "/api/demo":
                record = _demo_record()
                key = SESSION.set(record, "demo")
                SESSION.bind(key)
                recents.remember(record, "Demo plasmid", "demo")
                return self._json(_opened(record, key))
            if route == "/api/recent":
                return self._json({"recent": recents.recent(
                    int(query.get("limit", [str(recents.SHOWN)])[0]))})
        except LookupError as exc:
            return self._error(str(exc), HTTPStatus.NOT_FOUND)
        except (ValueError, IndexError, KeyError) as exc:
            return self._error(str(exc))

        self._error("no such route", HTTPStatus.NOT_FOUND)

    def do_POST(self) -> None:  # noqa: N802
        url = urlparse(self.path)
        route = url.path
        refusal = self._refusal(url)
        if refusal:
            # Read first, for the reason /api/close gives, but never
            # more than an honest request could have sent.
            try:
                self._read_body()
            except ValueError:
                self.close_connection = True
            return self._error(refusal, HTTPStatus.FORBIDDEN)
        SESSION.bind(_molecule_from(parse_qs(url.query)))
        try:
            if route == "/api/desktop/open":
                payload = json.loads(self._read_body().decode("utf-8"))
                if self.on_open is None:
                    return self._error("not found", HTTPStatus.NOT_FOUND)
                type(self).on_open([str(p) for p in payload.get("paths", [])])
                return self._json({"ok": True})
            if route == "/api/library/add":
                payload = json.loads(
                    self._read_body().decode("utf-8", errors="replace"))
                files = []
                for item in payload.get("files", [])[:500]:
                    try:
                        files.append((str(item.get("name", "file")),
                                      base64.b64decode(item.get("data", ""),
                                                       validate=True)))
                    except (ValueError, binascii.Error):
                        return self._error("one of those files was not "
                                           "readable")
                if not files:
                    return self._error("no files were sent")
                return self._json(library.add(files))
            if route == "/api/library/clear":
                self._read_body()
                return self._json({**library.summary(),
                                   "forgotten": library.clear()})
            if route == "/api/update/check":
                # A POST because it goes to the network.  This is what
                # Help -> Check for updates means: the once-a-day
                # interval is there so that the program is not asking at
                # every launch, not to stop anybody asking.
                self._read_body()
                return self._json(update_check.check(force=True))

            if route == "/api/update/dismiss":
                payload = json.loads(
                    self._read_body().decode("utf-8", errors="replace"))
                return self._json(
                    update_check.dismiss(str(payload.get("version", ""))[:40]))

            if route == "/api/update/open":
                # The address comes from what the check recorded and is
                # checked against the project's own releases, not taken
                # from this request.  A route that opens whatever URL it
                # is handed turns a local viewer into a launcher for
                # anyone who can reach it, and loopback is shared by
                # everyone logged in to the machine.
                self._read_body()
                try:
                    return self._json({"opened": update_check.open_release()})
                except ValueError as err:
                    return self._error(str(err))

            if route == "/api/saved":
                payload = json.loads(self._read_body().decode("utf-8"))
                SESSION.mark_saved(int(payload["revision"]))
                return self._json({"ok": True})
            if route == "/api/paste/preview":
                payload = json.loads(
                    self._read_body().decode("utf-8", errors="replace"))
                return self._json(api.paste_preview(payload.get("text", "")))
            if route == "/api/paste/open":
                payload = json.loads(
                    self._read_body().decode("utf-8", errors="replace"))
                circular = payload.get("circular")
                record = api.open_pasted(
                    payload.get("text", ""),
                    int(payload.get("index", 0)),
                    None if circular is None else bool(circular),
                )
                name = payload.get("name") or record.seq.name
                key = SESSION.set(record, name)
                SESSION.bind(key)
                recents.remember(record, name, "paste")
                return self._json(_opened(record, key))
            if route == "/api/open":
                raw = self._read_body().decode("utf-8", errors="replace")
                payload = json.loads(raw)
                name = payload.get("name", "uploaded")
                # The browser sends the file's raw bytes, base64-encoded,
                # because .dna is binary and decoding it as text in the page
                # would corrupt it before the server ever saw it.  The older
                # "text" field still works, which keeps a plain curl honest.
                if "data" in payload:
                    try:
                        blob = base64.b64decode(payload["data"], validate=True)
                    except (ValueError, binascii.Error):
                        return self._error("the upload was not readable")
                else:
                    blob = payload.get("text", "").encode("utf-8")
                if not blob.strip():
                    return self._error("the file is empty")
                # The format is decided by what the file contains, not by its
                # name: a GenBank record saved as .txt is ordinary, and so is
                # a FASTA with no extension at all.
                # A FASTA may hold more than one sequence, and since
                # the tool windows began writing their fragments and
                # products out that way, one often does.  Each gets a
                # tab; the first is the one put in front.  Refusing the
                # file would mean this program could not open what this
                # program had just written.
                rest: list[Record] = []
                try:
                    if looks_like_dna(blob):
                        record = read_dna(blob, name=Path(name).stem)
                    else:
                        text = blob.decode("utf-8", errors="replace")
                        if looks_like_fasta(text):
                            record, *rest = read_fasta_records(text)
                        else:
                            record = read_genbank(text)
                except ValueError as exc:
                    # GenBankError, FastaError and DnaFileError all subclass
                    # ValueError.
                    return self._error(f"could not read that file: {exc}")
                key = SESSION.set(record, name)
                for other in rest:
                    SESSION.set(other, other.seq.name or other.name or name)
                # set() makes each new molecule the active one, so after
                # the loop the last piece is in front.  The first is the
                # one the person asked for.
                SESSION.switch(key)
                SESSION.bind(key)
                # A path only if the caller knew one. A browser does not
                # tell a page where a file came from, so this is empty
                # for every open made by clicking one.
                recents.remember(record, name, "file",
                                 str(payload.get("path") or ""))
                return self._json(_opened(record, key))
            if route == "/api/recent/open":
                payload = json.loads(
                    self._read_body().decode("utf-8", errors="replace") or "{}")
                record, name = recents.reopen(int(payload.get("id", 0)))
                key = SESSION.set(record, name)
                SESSION.bind(key)
                # Re-stamped, so reopening from the list moves it to the
                # top of the list, which is where it now belongs.
                recents.remember(record, name, "recent")
                return self._json(_opened(record, key))
            if route == "/api/recent/forget":
                payload = json.loads(
                    self._read_body().decode("utf-8", errors="replace") or "{}")
                gone = (recents.clear() if payload.get("all")
                        else recents.forget(int(payload.get("id", 0))))
                return self._json({"forgotten": gone,
                                   "recent": recents.recent()})
            if route == "/api/close":
                # Read even though nothing in it matters: replying over an
                # unread body makes Windows reset the connection, and the
                # page sees a failure where there was none.
                self._read_body()
                SESSION.clear()
                return self._json({"closed": True})
            if route == "/api/switch":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                key = int(payload.get("key", 0))
                record = SESSION.switch(key)
                SESSION.bind(key)
                return self._json(_opened(record, key))
            if route == "/api/closeone":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                SESSION.close(int(payload.get("key", 0)))
                return self._json({"molecules": SESSION.listing()})
            if route == "/api/annotate":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                answer = api.annotate_json(
                    SESSION.require(), bool(payload.get("replace", True)))
                SESSION.touch()
                return self._json(answer)

            if route == "/api/edit":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                operation = str(payload.get("op", ""))
                result = api.apply_edit(SESSION.require(), operation, payload)
                SESSION.apply(result.record)
                return self._json(api.edit_json(
                    result, operation, SESSION.can_undo,
                    api.describe_edit(operation, payload),
                ))
            if route == "/api/undo":
                self._read_body()            # as for /api/close
                record = SESSION.undo()
                return self._json({
                    "record": api.record_json(record),
                    "can_undo": SESSION.can_undo,
                })

            if route == "/api/orfs/keep":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                wanted = payload.get("indexes", [])
                if not isinstance(wanted, list) or not all(
                    isinstance(i, int) for i in wanted
                ):
                    return self._error("indexes must be a list of integers")
                answer = api.keep_orfs_json(
                    SESSION.require(),
                    wanted,
                    min_aa=_min_aa(payload.get("min_aa", 50)),
                    alternative_starts=bool(payload.get("alt_starts", False)),
                    both_strands=bool(payload.get("both_strands", True)),
                )
                SESSION.touch()
                return self._json(answer)

            if route == "/api/primers/keep":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                answer = api.keep_primers_json(SESSION.require(), *(
                    int(payload[k]) for k in ("start", "end", "limit", "index")))
                if answer["added"]:
                    SESSION.touch()
                return self._json(answer)

            if route == "/api/validate":
                # Traces are binary, so they arrive base64-encoded in JSON.
                raw = self._read_body().decode("utf-8", errors="replace")
                payload = json.loads(raw)
                reads: list[tuple[str, bytes]] = []
                for item in payload.get("reads", []):
                    try:
                        blob = base64.b64decode(item.get("data", ""), validate=True)
                    except (ValueError, binascii.Error):
                        return self._error(
                            f"{item.get('name', 'a file')} is not valid base64"
                        )
                    reads.append((item.get("name", "read"), blob))
                pasted, bad_text = api.parse_pasted_reads(
                    payload.get("pasted", ""))
                if not reads and not pasted and not bad_text:
                    return self._error("no reads were sent")
                record = SESSION.require()
                traces, failures = api.parse_reads(reads)
                failures += bad_text
                # Keep them: the chromatogram for a difference must come
                # from the trace that reported it.
                SESSION.set_traces(traces)
                # Files first, so a read's index is its index among the
                # traces: the chromatogram route looks a read up by it,
                # and a pasted read has no chromatogram to look up.
                return self._json(api.validate_json(
                    record, traces=traces + pasted, failures=failures))

        except LookupError as exc:
            return self._error(str(exc), HTTPStatus.NOT_FOUND)
        except json.JSONDecodeError:
            return self._error("malformed request")
        except (ValueError, IndexError, KeyError) as exc:
            # A rejected edit or a bad parameter: the request was wrong, not
            # the server.  Each route words its own message; this is the
            # backstop, so it must not invent a reason of its own.
            return self._error(str(exc))

        self._error("no such route", HTTPStatus.NOT_FOUND)

    # -- static files ---------------------------------------------------

    def _static(self, relative: str) -> None:
        # Resolve and confirm the result stays inside STATIC_DIR, so a
        # crafted path cannot read arbitrary files from the machine.
        target = (STATIC_DIR / relative).resolve()
        try:
            target.relative_to(STATIC_DIR.resolve())
        except ValueError:
            return self._error("forbidden", HTTPStatus.FORBIDDEN)
        if not target.is_file():
            return self._error("not found", HTTPStatus.NOT_FOUND)
        ctype = (CONTENT_TYPES.get(target.suffix.lower())
                 or mimetypes.guess_type(target.name)[0]
                 or "application/octet-stream")
        self._send(HTTPStatus.OK, target.read_bytes(), ctype)


#: How many ports after the asked-for one to try before giving up.
#: A second copy of a desktop application should open, not refuse: the
#: person double-clicked the icon, and in a windowed build there is no
#: console for "port 8765 is busy" to be printed to, so refusing looks
#: exactly like nothing happening.
PORT_ATTEMPTS = 20


class Server(ThreadingHTTPServer):
    """A server that does not share its port.

    ``http.server`` sets SO_REUSEADDR. On Unix that only skips the wait
    after a restart; on Windows it lets a second program listen on a
    port already in use, and which of the two answers is undefined -- so
    two copies of this one would show each other's molecules.
    """

    allow_reuse_address = os.name != "nt"
    daemon_threads = True

    def server_bind(self) -> None:
        if os.name == "nt":
            self.socket.setsockopt(
                socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        super().server_bind()


def bind(port: int = 8765, attempts: int = PORT_ATTEMPTS):
    """A server on the first free port at or after ``port``.

    Separate from :func:`serve` so the search can be tested without
    starting anything. ``attempts=1`` means the caller asked for that
    port and nothing else will do -- ``--port`` is an instruction, not
    a hint, and silently listening somewhere else would break whatever
    the person pointed at it.
    """
    last: OSError | None = None
    for offset in range(max(1, attempts)):
        try:
            return Server(("127.0.0.1", port + offset), Handler)
        except OSError as exc:
            # Only "already in use" is worth stepping past. A refused
            # bind for any other reason -- no permission, no loopback --
            # will refuse the next port too, and trying twenty of them
            # turns one clear error into a twenty-second pause.
            if exc.errno not in (errno.EADDRINUSE, errno.EACCES):
                raise
            last = exc
    raise OSError(
        last.errno if last else errno.EADDRINUSE,
        f"ports {port} to {port + max(1, attempts) - 1} are all in use",
    )


def serve(port: int = 8765, open_browser: bool = True,
          attempts: int = PORT_ATTEMPTS) -> None:
    httpd = bind(port, attempts)
    port = httpd.server_address[1]
    url = f"http://127.0.0.1:{port}/"
    print(f"PlasmidStudio running at {url}")
    print("Sequence stays on this machine. Press Ctrl+C to stop.")
    if open_browser:
        threading.Timer(0.5, lambda: webbrowser.open(url)).start()
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")
    finally:
        httpd.server_close()


if __name__ == "__main__":
    serve()
