"""Ask, at most once a day, whether a newer PlasmidStudio has been released.

The program is downloaded from a web page and installed by hand.  Nothing
then tells anyone that a fix exists: the copy on disk keeps working, keeps
being wrong in whatever way it was wrong, and its user has no way of
finding out short of remembering to go and look.  This is the thing that
goes and looks.

What it does NOT do, deliberately:

* It does not install anything.  It reports, and it hands over the release
  page.  A program that can silently replace its own executable is a
  program that can be made to replace it with something else, and nothing
  about a plasmid viewer justifies carrying that.
* It does not send anything about this machine or the sequence open in it.
  The request is a conditional GET of a public API endpoint for a public
  repository.  What a server on the other end can see is an IP address and
  the fact that some copy of this program asked -- which is what any
  download of the installer already showed it -- and nothing else.  The
  User-Agent is the program's name and version, with no machine, user or
  file in it, because GitHub refuses a request without one.
* It does not block the start-up, and being offline is not an error.  The
  whole premise of the program is that it works without a network.

The shape of this follows :mod:`app.rebase_check`, which has the same job
with a different question, for the same reason: a check nobody has to
remember to run is the only kind that gets run.
"""

from __future__ import annotations

import datetime as _dt
import json
import pathlib
import re
import threading
import urllib.error
import urllib.request
from typing import Any, Callable

from app import paths
from plasmid import __version__

#: The releases of this program, as GitHub publishes them.  ``latest``
#: skips drafts and pre-releases, which is the behaviour wanted: a draft
#: is not announced, and somebody on a stable copy should not be sent to
#: a beta by a banner.
SOURCE_URL = (
    "https://api.github.com/repos/zacobian-git/plasmidstudio-v0.1"
    "/releases/latest"
)

#: Where the release pages live.  A download button is an outward-facing
#: action, so the address it opens is checked against this rather than
#: taken on trust from whatever the reply contained.
TRUSTED_PREFIX = "https://github.com/zacobian-git/plasmidstudio-v0.1/"

#: Sent because GitHub answers 403 to a request without one.  The program
#: and its version, and nothing else: not the machine, not the user, not
#: what is open in it.
USER_AGENT = f"PlasmidStudio/{__version__}"

#: A reply this large is not a release description.
MAX_BYTES = 1_000_000

#: How many lines of release notes the banner carries.  Enough to say
#: what changed; the rest is one click away on the release page, which
#: is the authority anyway.
NOTE_LIMIT = 14

_VERSION = re.compile(r"^v?(\d+)\.(\d+)\.(\d+)(.*)$")
_BULLET = re.compile(r"^\s*(?:[-*+]|\d+[.)])\s+(.*)$")
_HEADING = re.compile(r"^\s*#{1,6}\s*(.+?)\s*#*\s*$")


def state_path() -> pathlib.Path:
    """Where the last answer is kept.

    Beside the recents list, not beside the program: a packaged build
    unpacks into a temporary directory that the exit deletes, so a check
    recorded there would be forgotten between launches and this would ask
    again at every start.
    """
    return paths.writable_dir("user_data") / "update_state.json"


def parse_version(text: str) -> tuple[int, int, int] | None:
    """``v1.2.3`` as numbers, or None if it is not a release version.

    String comparison is not an option: "1.10.0" sorts before "1.9.0" and
    would hide every release after the ninth.
    """
    match = _VERSION.match((text or "").strip())
    if not match:
        return None
    # A suffix means a pre-release -- v1.1.0-rc1 -- and is not offered as
    # a newer version to somebody on a stable one.
    if match.group(4).strip():
        return None
    return (int(match.group(1)), int(match.group(2)), int(match.group(3)))


def is_newer(offered: str, running: str = __version__) -> bool:
    """Whether ``offered`` is a release later than the one running.

    Strictly later.  Equal is not newer, and a tag that reads as older
    than what is installed is ignored rather than offered as a downgrade:
    the usual reason for one is a release that was re-tagged.
    """
    there, here = parse_version(offered), parse_version(running)
    return bool(there and here and there > here)


def release_notes(body: str, limit: int = NOTE_LIMIT) -> dict[str, Any]:
    """The release description as headings and lines, for a person.

    Whatever was written on the release is what is shown.  Nothing here
    decides that one line is a feature and another is a fix -- that is
    what the headings in the notes are for, and re-sorting somebody's
    own release notes would only ever get it wrong.

    Markdown is reduced rather than rendered: this goes into a dialog in
    a local page, and handing that page arbitrary markup from a network
    reply is not a trade worth making for some bold text.
    """
    sections: list[dict[str, Any]] = []
    kept = 0
    dropped = 0
    fenced = False

    for raw in (body or "").splitlines():
        line = raw.rstrip()
        if line.strip().startswith("```"):
            fenced = not fenced          # checksums, commands: not notes
            continue
        if fenced or not line.strip():
            continue
        if line.strip().startswith("<!--"):
            continue

        heading = _HEADING.match(line)
        if heading:
            sections.append({"heading": _plain(heading.group(1)), "items": []})
            continue

        bullet = _BULLET.match(line)
        text = _plain(bullet.group(1) if bullet else line.strip())
        if not text:
            continue
        if kept >= limit:
            dropped += 1
            continue
        if not sections:
            sections.append({"heading": "", "items": []})
        sections[-1]["items"].append(text)
        kept += 1

    # A heading with nothing under it says nothing, and the last one is
    # usually the one whose items were cut.
    sections = [s for s in sections if s["items"]]
    return {"sections": sections, "more": dropped}


def _plain(text: str) -> str:
    """Markdown emphasis and links reduced to their words."""
    text = re.sub(r"!\[[^\]]*\]\([^)]*\)", "", text)        # images
    text = re.sub(r"\[([^\]]*)\]\([^)]*\)", r"\1", text)    # links
    text = re.sub(r"`([^`]*)`", r"\1", text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"\1", text)
    text = re.sub(r"(?<!\w)[*_]([^*_]+)[*_](?!\w)", r"\1", text)
    text = re.sub(r"<[^>]+>", "", text)
    return " ".join(text.split())


def _installer(assets: list[dict[str, Any]]) -> dict[str, Any] | None:
    """The Windows installer among a release's files, if it is there.

    Named rather than guessed by position: a release carries a source
    archive and a checksum file too, and handing somebody SHA256SUMS.txt
    as "the download" would be a memorable kind of wrong.
    """
    for asset in assets or []:
        name = (asset.get("name") or "").lower()
        url = asset.get("browser_download_url") or ""
        if name.endswith(".exe") and url.startswith(TRUSTED_PREFIX):
            return {"name": asset.get("name"), "url": url,
                    "size": asset.get("size")}
    return None


def _fetch(timeout: float, etag: str | None) -> Any:
    """Conditionally GET the release.  ``None`` means "not modified".

    Returns ``(payload, etag)`` otherwise, or ``"none"`` when the
    repository has published no release at all -- which is a state, not a
    failure, and is worth telling apart from being offline.
    """
    request = urllib.request.Request(SOURCE_URL, headers={
        "User-Agent": USER_AGENT,
        "Accept": "application/vnd.github+json",
    })
    if etag:
        request.add_header("If-None-Match", etag)
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            raw = response.read(MAX_BYTES + 1)
            header = response.headers.get("ETag")
    except urllib.error.HTTPError as exc:
        if exc.code == 304:
            return None
        if exc.code == 404:
            return "none"
        raise

    if len(raw) > MAX_BYTES:
        raise ValueError("the reply is too large to be a release description")
    payload = json.loads(raw.decode("utf-8", errors="replace"))
    if not isinstance(payload, dict):
        raise ValueError("the reply is not a release")
    return payload, header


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


def _read(path: pathlib.Path) -> dict[str, Any]:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _write(path: pathlib.Path, state: dict[str, Any]) -> None:
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    except OSError:
        pass                    # a read-only install must still start


def last_result(path: pathlib.Path | None = None) -> dict[str, Any]:
    """What the last check recorded.  Reads a file; never opens a socket.

    This is what the page and the About box report.  Asking the network
    when a dialog opens would make the dialog wait on somebody else's
    server, which is never worth fresher numbers.
    """
    state = _read(path or state_path())
    latest = state.get("latest") or ""
    return {
        "current": __version__,
        "latest": latest or None,
        "newer": bool(latest) and is_newer(latest),
        "name": state.get("name") or "",
        "published": state.get("published") or "",
        "url": state.get("url") or "",
        "download": state.get("download") or None,
        "notes": state.get("notes") or {"sections": [], "more": 0},
        "last_checked": state.get("last_checked"),
        "dismissed": state.get("dismissed") or "",
        "error": state.get("error"),
    }


def dismiss(version: str, path: pathlib.Path | None = None) -> dict[str, Any]:
    """Remember that this version's banner has been seen.

    Per version, not once and for all: somebody who is not ready for
    1.1.0 today still wants to hear about 1.2.0.  Nothing stops them
    finding it again -- Help still asks on demand, and About still says
    what is out there.
    """
    target = path or state_path()
    state = _read(target)
    state["dismissed"] = version
    _write(target, state)
    return last_result(target)


def open_release(path: pathlib.Path | None = None) -> str:
    """Open the release page in the real browser.  The address it opens.

    The address comes from what this module last recorded and is checked
    against :data:`TRUSTED_PREFIX` before anything happens, rather than
    being passed in by the page.  A route that opens whatever URL it is
    handed turns a local viewer into something that launches addresses
    for anyone who can reach it, and loopback is shared by everyone
    logged in to the machine.
    """
    import webbrowser

    state = _read(path or state_path())
    url = state.get("download") or state.get("url") or ""
    if not url.startswith(TRUSTED_PREFIX):
        raise ValueError("there is no release to open")
    webbrowser.open(url)
    return url


def check(
    *,
    online: bool = True,
    force: bool = False,
    max_age_days: float = 1.0,
    timeout: float = 15.0,
    path: pathlib.Path | None = None,
    fetch: Callable[..., Any] | None = None,
) -> dict[str, Any]:
    """Look for a newer release if it is due.  Never raises.

    ``force`` is what Help → Check for updates means: the interval exists
    so that the program is not asking on every launch, not to stop
    somebody asking.
    """
    target = path or state_path()
    state = _read(target)
    get = fetch or _fetch

    if not online:
        return last_result(target)
    if not (force or _age_days(state.get("last_checked")) >= max_age_days):
        return last_result(target)

    try:
        fetched = get(timeout, state.get("etag"))
    except Exception as exc:                           # noqa: BLE001
        # Offline is the normal condition for this program, not a fault.
        # The recorded release is left exactly as it was: a failed check
        # must not look like "you are up to date".
        state["error"] = f"could not reach GitHub: {exc}"
        state["last_checked"] = _now()
        _write(target, state)
        return last_result(target)

    state["error"] = None
    state["last_checked"] = _now()

    if fetched == "none":
        state.update({"latest": "", "name": "", "url": "", "download": None,
                      "notes": {"sections": [], "more": 0}})
    elif fetched is not None:
        payload, etag = fetched
        if etag:
            state["etag"] = etag
        tag = payload.get("tag_name") or ""
        if payload.get("draft") or payload.get("prerelease"):
            # latest does not serve these, but a hand-built reply or a
            # changed API could; a draft is not an announcement.
            state["error"] = "the newest release is not published yet"
        else:
            asset = _installer(payload.get("assets") or [])
            url = payload.get("html_url") or ""
            state.update({
                "latest": tag,
                "name": payload.get("name") or tag,
                "published": (payload.get("published_at") or "")[:10],
                "url": url if url.startswith(TRUSTED_PREFIX) else "",
                "download": asset["url"] if asset else None,
                "asset": asset,
                "notes": release_notes(payload.get("body") or ""),
            })
    _write(target, state)
    return last_result(target)


def summary(result: dict[str, Any]) -> str:
    """One line for the console.  Empty when there is nothing to say."""
    if result.get("newer"):
        return (f"PlasmidStudio {result['latest']} is available "
                f"(running {result['current']}): {result.get('url') or ''}")
    return ""


def start_background(report=None, **kwargs) -> threading.Thread:
    """Run :func:`check` off the serving thread.

    Start-up must not wait on somebody else's server.  A daemon thread,
    so a second launch that only hands its files to the first is gone
    before this gets anywhere.
    """
    def run() -> None:
        line = summary(check(**kwargs))
        if not line:
            return
        if report is not None:
            report(line)
        else:
            print(line, flush=True)

    thread = threading.Thread(target=run, name="update-check", daemon=True)
    thread.start()
    return thread
