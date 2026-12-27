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
import json
import mimetypes
import threading
import webbrowser
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from plasmid import (
    Record,
    Trace,
    looks_like_fasta,
    looks_like_snapgene,
    read_fasta,
    read_genbank,
    read_snapgene,
    write_fasta,
    write_genbank,
)

from . import api

STATIC_DIR = Path(__file__).parent / "static"
MAX_UPLOAD_BYTES = 32 * 1024 * 1024


#: How many edits back the user can go.  Each step holds a whole record;
#: a plasmid is small, but a chromosome pasted in by accident is not, so
#: the stack is bounded rather than trusted to stay short.
MAX_UNDO = 25


class Session:
    """The open record.  One per process: this is a single-document app."""

    def __init__(self) -> None:
        self.record: Record | None = None
        self.source_name: str = ""
        self._history: list[Record] = []
        # The traces from the last clone check, so a chromatogram can be
        # drawn for a difference without the browser uploading the file a
        # second time.  They belong to the molecule that was checked, so a
        # new molecule drops them.
        self.traces: list[Trace] = []
        self._lock = threading.Lock()

    def set(self, record: Record, source_name: str) -> None:
        with self._lock:
            self.record = record
            self.source_name = source_name
            # A different molecule is a different history; undoing from
            # this one back into the last file would be a surprise.
            self._history.clear()
            self.traces = []

    def apply(self, record: Record) -> None:
        """Make ``record`` current, keeping the old one for undo."""
        with self._lock:
            if self.record is not None:
                self._history.append(self.record)
                del self._history[:-MAX_UNDO]
            self.record = record

    def undo(self) -> Record:
        with self._lock:
            if not self._history:
                raise LookupError("there is nothing to undo")
            self.record = self._history.pop()
            return self.record

    @property
    def can_undo(self) -> bool:
        return bool(self._history)

    def clear(self) -> None:
        with self._lock:
            self.record = None
            self.source_name = ""
            self._history.clear()
            self.traces = []

    def set_traces(self, traces: list[Trace]) -> None:
        with self._lock:
            self.traces = traces

    def trace(self, index: int) -> Trace:
        with self._lock:
            if not 0 <= index < len(self.traces):
                raise LookupError(
                    "that read is not loaded; run the clone check again"
                )
            return self.traces[index]

    def require(self) -> Record:
        record = self.record
        if record is None:
            raise LookupError("no sequence is open")
        return record


SESSION = Session()


def _demo_record() -> Record:
    """The synthetic construct from demo/build_demo.py, for a first look."""
    import sys

    demo_dir = Path(__file__).resolve().parent.parent / "demo"
    sys.path.insert(0, str(demo_dir))
    try:
        import build_demo  # type: ignore

        return build_demo.build()
    finally:
        sys.path.remove(str(demo_dir))


def _selection_from(query) -> tuple[int, int] | None:
    """Read a selection off the query string, or None if there is none.

    Both bounds or neither: half a selection is a bug somewhere, and
    guessing the other half would draw a span nobody asked for.
    """
    start, end = query.get("sel_start"), query.get("sel_end")
    if not start or not end:
        return None
    try:
        return int(start[0]), int(end[0])
    except ValueError:
        return None


class Handler(BaseHTTPRequestHandler):
    server_version = "PlasmidStudio"

    # -- plumbing -------------------------------------------------------

    def log_message(self, fmt: str, *args) -> None:  # noqa: A003
        pass  # Keep the console clean; errors still surface in responses.

    def _send(self, status: int, body: bytes, content_type: str) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        # This app is local-only; make sure nothing is cached between runs.
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, payload, status: int = HTTPStatus.OK) -> None:
        body = json.dumps(payload).encode("utf-8")
        self._send(status, body, "application/json; charset=utf-8")

    def _error(self, message: str, status: int = HTTPStatus.BAD_REQUEST) -> None:
        self._json({"error": message}, status)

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

        try:
            if route in ("/", "/index.html"):
                return self._static("index.html")
            if route.startswith("/static/"):
                return self._static(route[len("/static/"):])
            if route == "/api/enzymes":
                return self._json(api.enzyme_catalogue())
            if route == "/api/record":
                return self._json(api.record_json(SESSION.require()))
            if route == "/api/sites":
                return self._json(
                    api.sites_json(SESSION.require(), query.get("enzymes"))
                )
            if route == "/api/digest":
                return self._json(
                    api.digest_json(SESSION.require(), query.get("enzymes", []))
                )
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
                svg = api.map_svg(
                    SESSION.require(),
                    query.get("enzymes"),
                    linear=query.get("linear", ["0"])[0] == "1",
                    rotation=float(query.get("rotation", ["0"])[0]),
                    selection=_selection_from(query),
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
                text = write_genbank(SESSION.require())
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
                ))
            if route == "/api/pcr":
                return self._json(api.pcr_json(
                    SESSION.require(),
                    query.get("forward", [""])[0],
                    query.get("reverse", [""])[0],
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
                    min_aa=int(query.get("min_aa", ["50"])[0]),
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
                SESSION.set(record, "demo")
                return self._json(api.record_json(record))
        except LookupError as exc:
            return self._error(str(exc), HTTPStatus.NOT_FOUND)
        except (ValueError, IndexError, KeyError) as exc:
            return self._error(str(exc))

        self._error("no such route", HTTPStatus.NOT_FOUND)

    def do_POST(self) -> None:  # noqa: N802
        route = urlparse(self.path).path
        try:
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
                SESSION.set(record, payload.get("name") or record.seq.name)
                return self._json(api.record_json(record))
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
                try:
                    if looks_like_snapgene(blob):
                        record = read_snapgene(blob, name=Path(name).stem)
                    else:
                        text = blob.decode("utf-8", errors="replace")
                        reader = (read_fasta if looks_like_fasta(text)
                                  else read_genbank)
                        record = reader(text)
                except ValueError as exc:
                    # GenBankError, FastaError and SnapGeneError all subclass
                    # ValueError.
                    return self._error(f"could not read that file: {exc}")
                SESSION.set(record, name)
                return self._json(api.record_json(record))
            if route == "/api/close":
                SESSION.clear()
                return self._json({"closed": True})
            if route == "/api/annotate":
                raw = self._read_body().decode("utf-8", errors="replace") or "{}"
                payload = json.loads(raw)
                return self._json(api.annotate_json(
                    SESSION.require(), bool(payload.get("replace", True))
                ))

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
                return self._json(api.keep_orfs_json(
                    SESSION.require(),
                    wanted,
                    min_aa=int(payload.get("min_aa", 50)),
                    alternative_starts=bool(payload.get("alt_starts", False)),
                    both_strands=bool(payload.get("both_strands", True)),
                ))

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
                if not reads:
                    return self._error("no traces were sent")
                record = SESSION.require()
                traces, failures = api.parse_reads(reads)
                # Keep them: the chromatogram for a difference must come
                # from the trace that reported it.
                SESSION.set_traces(traces)
                return self._json(api.validate_json(
                    record, traces=traces, failures=failures))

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
        ctype = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        self._send(HTTPStatus.OK, target.read_bytes(), ctype)


def serve(port: int = 8765, open_browser: bool = True) -> None:
    httpd = ThreadingHTTPServer(("127.0.0.1", port), Handler)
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
