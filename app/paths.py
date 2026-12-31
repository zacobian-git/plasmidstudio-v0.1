"""Where the program may write, which is not where it was installed.

Both the recents list and the REBASE check state used to live beside
the source tree.  That is right while developing and wrong once the
program is a packaged executable: PyInstaller's one-file build unpacks
itself into a temporary directory, hands the code a ``__file__`` inside
it, and deletes the lot on exit.  Writing there does not fail loudly --
it succeeds, and then the file is gone.  The recents list would be
empty at every launch and the REBASE check would re-download its
quarter-megabyte reference every time, and neither would look like a
bug to anyone watching.

So: installed, write to the per-user data directory the platform
provides.  Running from a checkout, write where the checkout has
always written, because a development copy that scatters files into
the home directory is its own nuisance.
"""

from __future__ import annotations

import os
import pathlib
import sys

#: Overrides everything below.  Tests set it so that a fixture never
#: lands in the list of things this machine's owner has opened.
DATA_DIR_ENV = "PLASMIDSTUDIO_DATA_DIR"

#: The directory name under the platform's own data location.
APP_NAME = "PlasmidStudio"

#: The repository root, when there is one.
ROOT = pathlib.Path(__file__).resolve().parents[1]


def is_frozen() -> bool:
    """True inside a PyInstaller (or similar) build."""
    return getattr(sys, "frozen", False)


def user_data_root() -> pathlib.Path:
    """The per-user directory this platform keeps application data in."""
    if sys.platform == "win32":
        base = os.environ.get("APPDATA")
        if base:
            return pathlib.Path(base) / APP_NAME
    elif sys.platform == "darwin":
        return pathlib.Path.home() / "Library" / "Application Support" / APP_NAME
    else:
        base = os.environ.get("XDG_DATA_HOME")
        if base:
            return pathlib.Path(base) / APP_NAME
        return pathlib.Path.home() / ".local" / "share" / APP_NAME
    # Windows without APPDATA, which should not happen but is not worth
    # crashing over.
    return pathlib.Path.home() / f".{APP_NAME.lower()}"


def writable_dir(name: str) -> pathlib.Path:
    """Where ``name`` -- 'user_data', 'rebase_data' -- should be written.

    The environment variable wins, then the install kind.  Nothing is
    created here: the callers already create what they need, and a
    lookup that makes directories is one that cannot be used to ask a
    question.
    """
    override = os.environ.get(DATA_DIR_ENV)
    if override:
        return pathlib.Path(override)
    if is_frozen():
        return user_data_root() / name
    return ROOT / name


def bundled_dir(name: str) -> pathlib.Path:
    """Where read-only files that ship with the program live.

    In a one-file build that is the unpacked temporary directory, which
    PyInstaller names in ``sys._MEIPASS``; otherwise the checkout.
    """
    base = getattr(sys, "_MEIPASS", None)
    return (pathlib.Path(base) if base else ROOT) / name
