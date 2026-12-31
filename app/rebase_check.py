"""Re-earn the enzyme table's ``verified`` flag on every start.

A wrong cut position does not announce itself.  It produces a map that
looks right, a digest that looks right, and a ligation that fails at the
bench a week later.  The table therefore carries a ``verified`` flag, and
that flag is worth something only if something keeps re-earning it.

Two steps, deliberately separate, because they have very different costs:

*Validate* runs on every start, offline, against the cached REBASE file.
It is local work over a few thousand reference entries and takes a few
hundredths of a second, so there is no reason to skip it, defer it, or
make it conditional.

*Update* goes to the network, and only when the cached copy has not been
checked for ``max_age_days``.  REBASE serves ``ETag`` and
``Last-Modified``, so the usual answer is ``304 Not Modified`` with an
empty body: polling daily costs one small request and NEB is not asked to
re-send a quarter of a megabyte we already hold.

Three rules this module keeps:

* It never overwrites a good cached file with a bad download.  A new copy
  is parsed and validated *before* it replaces the old one, so an outage
  that serves an HTML error page with status 200 cannot destroy the
  reference.
* It never edits ``plasmid/enzymes.py``.  If a new release disagrees with
  the curated table, that is a judgement for a person to make, and the
  disagreement is recorded rather than resolved.
* It never raises into the caller and never blocks the server.  Being
  offline is a normal condition for a tool whose whole premise is that it
  works without a network.
"""

from __future__ import annotations

import datetime as _dt
import importlib.util
import json
import pathlib
import re
import sys
import threading
import urllib.error
import urllib.request
from typing import Any, Callable

from app import paths

#: Written to on every launch, so not beside the program: a packaged
#: build unpacks into a temporary directory that the exit deletes, and
#: the check would re-download its quarter-megabyte reference every
#: time without ever reporting that anything was wrong.
DEFAULT_DATA_DIR = paths.writable_dir("rebase_data")
SOURCE_URL = "http://rebase.neb.com/rebase/link_bionet"

#: An outage is still served with status 200.  A genuine bionet file is a
#: quarter of a megabyte holding thousands of entries; these floors are
#: what stop an apology page from replacing a known-good reference.
MIN_BYTES = 50_000
MIN_ENTRIES = 1_000

_VERSION_LINE = re.compile(r"REBASE\s+version\s+(\S+)", re.I)
_DATE_LINE = re.compile(r"^\s*\w[\w .]*?\s{2,}([A-Z][a-z]{2}\s+\d{1,2}\s+\d{4})\s*$",
                        re.M)

_tool = None


def _validator():
    """Import ``tools/validate_enzymes.py``, which is a script, not a package.

    Importing it instead of reimplementing the comparison is the whole
    point: the startup check and the command-line tool must not be able to
    reach different verdicts about the same table.
    """
    global _tool
    if _tool is None:
        # bundled_dir, not a path relative to this file: in a build
        # the two are the same only by accident, and asking this way is
        # what tells the packaging test the file has to ship.
        path = paths.bundled_dir("tools") / "validate_enzymes.py"
        spec = importlib.util.spec_from_file_location("_validate_enzymes", path)
        if spec is None or spec.loader is None:      # pragma: no cover
            raise ImportError(f"cannot load {path}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _tool = module
    return _tool


def version_of(text: str) -> str:
    """The release string from a REBASE file's header, or ``"unknown"``."""
    match = _VERSION_LINE.search(text)
    return match.group(1) if match else "unknown"


def dated(text: str) -> str:
    """The release date from a REBASE file's header, or an empty string."""
    match = _DATE_LINE.search(text[:2000])
    return match.group(1) if match else ""


def validate_text(text: str, min_entries: int = MIN_ENTRIES) -> dict[str, Any]:
    """Compare the built-in table against REBASE data held as text.

    Raises ``ValueError`` if the text is not usable as a reference, which
    is how a bad download is told apart from a real disagreement.
    """
    tool = _validator()
    reference = tool.read_bionet_text(text)
    if len(reference) < min_entries:
        raise ValueError(
            f"parsed only {len(reference)} entries; this is not a REBASE "
            f"bionet file"
        )
    agree, disagree, missing = tool.compare(reference)
    return {
        "version": version_of(text),
        "released": dated(text),
        "entries": len(reference),
        "agree": len(agree),
        "disagree": disagree,
        "missing": missing,
        "ok": not disagree and not missing,
    }


def _fetch(timeout: float, etag: str | None, last_modified: str | None):
    """Conditionally GET the reference.  ``None`` means "not modified".

    Returns ``(text, {"etag": ..., "last_modified": ...})`` otherwise.  No
    custom User-Agent is set: the request carries nothing about this
    machine or the sequence open in it beyond what urllib sends anyway.
    """
    request = urllib.request.Request(SOURCE_URL)
    if etag:
        request.add_header("If-None-Match", etag)
    if last_modified:
        request.add_header("If-Modified-Since", last_modified)
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            raw = response.read()
            headers = response.headers
    except urllib.error.HTTPError as exc:
        if exc.code == 304:
            return None
        raise

    if len(raw) < MIN_BYTES:
        raise ValueError(f"reply was {len(raw)} bytes; too small to be the file")
    text = raw.decode("utf-8", errors="replace")
    if "<html" in text[:2000].lower():
        raise ValueError("reply was a web page, not the REBASE data file")
    return text, {
        "etag": headers.get("ETag"),
        "last_modified": headers.get("Last-Modified"),
    }


def _now() -> str:
    return _dt.datetime.now(_dt.timezone.utc).replace(microsecond=0).isoformat()


def _age_days(stamp: str | None) -> float:
    if not stamp:
        return float("inf")
    try:
        then = _dt.datetime.fromisoformat(stamp)
    except ValueError:
        return float("inf")
    if then.tzinfo is None:
        then = then.replace(tzinfo=_dt.timezone.utc)
    return (_dt.datetime.now(_dt.timezone.utc) - then).total_seconds() / 86400.0


def _read_state(path: pathlib.Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _write_state(path: pathlib.Path, state: dict[str, Any]) -> None:
    try:
        path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    except OSError:
        pass            # a read-only install must still start


def _replace(path: pathlib.Path, text: str) -> None:
    """Write the new reference beside the old one, then swap it in."""
    part = path.with_name(path.name + ".part")
    part.write_text(text, encoding="utf-8")
    part.replace(path)


def _append_log(path: pathlib.Path, line: str) -> None:
    try:
        with path.open("a", encoding="utf-8") as handle:
            handle.write(f"{_now()}  {line}\n")
    except OSError:
        pass


def last_result(data_dir: pathlib.Path | None = None) -> dict[str, Any]:
    """What the last run recorded.  Reads a file; never goes near a socket.

    This is what the About box reports.  It is deliberately a read of
    state written by the background check rather than a check of its own:
    opening About should not make a network request.
    """
    directory = pathlib.Path(data_dir) if data_dir else DEFAULT_DATA_DIR
    return _read_state(directory / "check_state.json")


def summary(result: dict[str, Any]) -> str:
    """One line for the console.  Empty when there is genuinely nothing to say."""
    if result.get("error") and not result.get("validated"):
        return f"REBASE check: {result['error']}"
    if not result.get("validated"):
        return ""
    head = f"REBASE {result.get('version', '?')}"
    if result.get("ok"):
        line = f"{head}: {result.get('agree', 0)} enzymes verified"
        if result.get("downloaded"):
            line += " (updated)"
    else:
        bad = len(result.get("disagree") or []) + len(result.get("missing") or [])
        line = (f"{head}: {bad} enzyme(s) DISAGREE with the table "
                f"-- see rebase_data/validation.log")
    if result.get("error"):
        line += f"; {result['error']}"
    return line


def check(
    *,
    online: bool = True,
    force: bool = False,
    max_age_days: float = 1.0,
    timeout: float = 25.0,
    data_dir: pathlib.Path | None = None,
    fetch: Callable[..., Any] | None = None,
) -> dict[str, Any]:
    """Validate the table, and refresh the reference if it is due.

    Always returns a result dictionary; never raises.
    """
    directory = pathlib.Path(data_dir) if data_dir else DEFAULT_DATA_DIR
    data_path = directory / "link_bionet"
    state_path = directory / "check_state.json"
    log_path = directory / "validation.log"
    get = fetch or _fetch

    result: dict[str, Any] = {
        "validated": False,
        "downloaded": False,
        "checked_online": False,
        "up_to_date": False,
        "error": None,
    }
    try:
        directory.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        result["error"] = f"cannot use {directory}: {exc}"
        return result

    state = _read_state(state_path)

    # 1. Validate what is already here.  Offline, every start, no excuses.
    cached = None
    if data_path.exists():
        try:
            cached = data_path.read_text(encoding="utf-8", errors="replace")
            result.update(validate_text(cached))
            result["validated"] = True
        except (OSError, ValueError) as exc:
            result["error"] = f"cached reference unusable: {exc}"
            cached = None

    # 2. Look for a newer release, if it is time and we are allowed.
    due = force or cached is None or _age_days(state.get("last_checked")) >= max_age_days
    if online and due:
        result["checked_online"] = True
        try:
            fetched = get(
                timeout,
                state.get("etag") if cached is not None else None,
                state.get("last_modified") if cached is not None else None,
            )
        except Exception as exc:                       # noqa: BLE001
            # Offline is the normal case for this tool, not a failure.
            result["error"] = f"could not reach REBASE: {exc}"
        else:
            state["last_checked"] = _now()
            if fetched is None:
                result["up_to_date"] = True
            else:
                text, headers = fetched
                try:
                    # Validate before replacing: a download that cannot be
                    # parsed must not be allowed to destroy a good copy.
                    fresh = validate_text(text)
                    _replace(data_path, text)
                except (OSError, ValueError) as exc:
                    result["error"] = f"rejected the download: {exc}"
                else:
                    state.update({k: v for k, v in headers.items() if v})
                    result.update(fresh)
                    result["validated"] = True
                    result["downloaded"] = True

    state.update({
        "version": result.get("version"),
        "released": result.get("released"),
        "ok": result.get("ok"),
        "agree": result.get("agree"),
        "disagree": len(result.get("disagree") or []),
        "missing": len(result.get("missing") or []),
        "last_validated": _now() if result["validated"] else state.get("last_validated"),
    })
    _write_state(state_path, state)

    if result["validated"]:
        note = "downloaded" if result["downloaded"] else "cached"
        _append_log(log_path, (
            f"REBASE {result.get('version')} ({note}) entries="
            f"{result.get('entries')} agree={result.get('agree')} "
            f"disagree={len(result.get('disagree') or [])} "
            f"missing={len(result.get('missing') or [])}"
        ))
        for line in (result.get("disagree") or []):
            _append_log(log_path, f"  DISAGREE {line}")
        for line in (result.get("missing") or []):
            _append_log(log_path, f"  MISSING  {line}")
    elif result["error"]:
        _append_log(log_path, result["error"])
    return result


def start_background(report=None, **kwargs) -> threading.Thread:
    """Run :func:`check` off the serving thread.

    Startup must not wait on a socket to a third party -- the viewer has to
    come up the same whether or not this machine has a network.

    A disagreement goes to stderr, and every line is flushed: stdout is
    block-buffered when it is not a terminal, and a warning that appears
    only once the process exits is a warning nobody reads.
    """
    def run() -> None:
        result = check(**kwargs)
        line = summary(result)
        if not line:
            return
        if report is not None:
            report(line)
        else:
            stream = sys.stdout if result.get("ok") else sys.stderr
            print(line, file=stream, flush=True)

    thread = threading.Thread(target=run, name="rebase-check", daemon=True)
    thread.start()
    return thread
