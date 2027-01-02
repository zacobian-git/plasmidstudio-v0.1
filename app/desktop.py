"""The desktop window: the same page and server, in a window of their own.

The interface is still the HTML the server serves.  What this adds is
what a browser tab cannot do: closing the window ends the program,
saving asks where, a file double-clicked in Explorer opens here, and a
second launch joins the window already open instead of starting another.

pywebview draws the window, and it is the one dependency in the
project.  Nothing outside this module imports it, so the engine and the
browser version still run on the standard library alone.
"""

from __future__ import annotations

import base64
import json
import os
import pathlib
import secrets
import sys
import threading
import time
import traceback
import urllib.request

from app import paths, server

TITLE = "PlasmidStudio"
#: What the installer looks for before replacing files in use.
MUTEX_NAME = "PlasmidStudioRunning"
WEBVIEW2_URL = "https://developer.microsoft.com/microsoft-edge/webview2/"

SAVE_TYPES = {
    "gb": "GenBank file (*.gb;*.gbk)",
    "fasta": "FASTA file (*.fasta;*.fa)",
    # A tool window's result, as text for a notebook.  Not a molecule:
    # nothing that writes one of these marks anything as saved.
    "txt": "Text file (*.txt)",
}


def available() -> bool:
    """Whether the window can be drawn here at all."""
    try:
        import webview  # noqa: F401
    except ImportError:
        return False
    return True


def data_dir() -> pathlib.Path:
    return paths.writable_dir("user_data")


def log(message: str) -> None:
    """A windowed build has no console, so what went wrong goes in a file."""
    try:
        data_dir().mkdir(parents=True, exist_ok=True)
        with open(data_dir() / "desktop.log", "a", encoding="utf-8") as out:
            out.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} {message}\n")
    except OSError:
        pass


def alert(message: str) -> None:
    """Say something when there is no window to say it in."""
    log(message)
    if sys.platform == "win32":
        import ctypes

        ctypes.windll.user32.MessageBoxW(None, message, TITLE, 0x30)
    elif sys.stderr is not None:
        print(message, file=sys.stderr)


class Instance:
    """The one running copy, and how a second launch finds it.

    A lock the operating system drops when the process ends, so a crash
    never leaves the program believing it is still running, and beside it
    a small file saying which port and token to talk to.
    """

    def __init__(self, directory: pathlib.Path) -> None:
        self.directory = directory
        self.address = directory / "instance.json"
        self._handle = None

    def acquire(self) -> bool:
        self.directory.mkdir(parents=True, exist_ok=True)
        handle = open(self.directory / "instance.lock", "a+b")
        try:
            if os.name == "nt":
                import msvcrt

                handle.seek(0)
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl

                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            handle.close()
            return False
        self._handle = handle
        self.address.unlink(missing_ok=True)
        return True

    def announce(self, port: int, token: str) -> None:
        # Created private to this user where the platform has such a
        # thing; on Windows the profile directory already is.
        fd = os.open(self.address, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as out:
            json.dump({"port": port, "token": token}, out)

    def release(self) -> None:
        if self._handle is not None:
            self.address.unlink(missing_ok=True)
            self._handle.close()
            self._handle = None

    def hand_over(self, files: list[str], patience: float = 10.0) -> bool:
        """Ask the running copy to open ``files`` and come forward.

        Waits a little: selecting five files and pressing Enter starts
        five copies at once, and the one that wins is still starting.
        """
        deadline = time.monotonic() + patience
        # An empty handler, so that a proxy set for the machine is not
        # asked to fetch a loopback address.
        opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
        while time.monotonic() < deadline:
            try:
                where = json.loads(self.address.read_text(encoding="utf-8"))
                request = urllib.request.Request(
                    f"http://127.0.0.1:{where['port']}/api/desktop/open",
                    data=json.dumps({"paths": files}).encode("utf-8"),
                    headers={"Content-Type": "application/json",
                             "X-PlasmidStudio-Token": where["token"]})
                with opener.open(request, timeout=5):
                    return True
            except (OSError, ValueError, KeyError):
                time.sleep(0.2)
        return False


class Bridge:
    """What the page may ask the window to do.

    Everything public here is callable from the page, so it is only what
    the page needs.  In particular the page is never given a way to name
    a path: it reads files the person opened and writes where the Save
    dialog said.
    """

    def __init__(self, files: list[str] | None = None) -> None:
        self._window = None
        self._pending = list(files or [])
        self._lock = threading.Lock()
        self._folder = ""
        self._may_close = False
        self._heard = threading.Event()

    # -- called by the page ----------------------------------------

    def take_files(self) -> list[dict[str, str]]:
        """The files waiting to be opened, each handed over once."""
        with self._lock:
            waiting, self._pending = self._pending, []
        out = []
        for path in waiting:
            name = os.path.basename(path)
            try:
                if os.path.getsize(path) > server.MAX_UPLOAD_BYTES // 2:
                    raise OSError("it is too large to be a construct")
                with open(path, "rb") as source:
                    data = base64.b64encode(source.read()).decode("ascii")
                out.append({"name": name, "path": path, "data": data})
            except OSError as exc:
                out.append({"name": name, "path": path,
                            "error": f"Could not open {name}: "
                                     f"{exc.strerror or exc}"})
        return out

    def save_file(self, name: str, text: str, kind: str) -> dict:
        """Ask where, then write. ``path`` is empty if they cancelled."""
        import webview

        kind = kind if kind in SAVE_TYPES else "gb"
        chosen = self._window.create_file_dialog(
            webview.FileDialog.SAVE,
            directory=self._folder or _documents(),
            save_filename=safe_name(name, kind),
            file_types=(SAVE_TYPES[kind], "All files (*.*)"))
        if not chosen:
            return {"path": ""}
        path = chosen if isinstance(chosen, str) else chosen[0]
        try:
            write_whole(path, text)
        except OSError as exc:
            return {"error": exc.strerror or str(exc)}
        self._folder = os.path.dirname(path)
        return {"path": path, "name": os.path.basename(path)}

    def closing(self) -> None:
        """The page has the question about unsaved edits in hand."""
        self._heard.set()

    def quit(self) -> None:
        self._may_close = True
        self._window.destroy()

    # -- called by the window and the server -----------------------

    def _open(self, files: list[str]) -> None:
        with self._lock:
            self._pending.extend(files)

        def show() -> None:
            _bring_forward(self._window)
            self._run("window.desktopDrain && window.desktopDrain()")

        threading.Thread(target=show, daemon=True).start()

    def _on_closing(self):
        """False keeps the window open."""
        if self._may_close or not server.SESSION.edited:
            return None
        # Not asked here: this runs on the thread that draws the page,
        # and waiting on the page from it would hang both.
        threading.Thread(target=self._ask, daemon=True).start()
        return False

    def _ask(self) -> None:
        self._heard.clear()
        self._run("window.desktopQuit && window.desktopQuit()")
        if self._heard.wait(5):
            return
        # The page did not answer. It must not be able to keep the
        # window open for ever, nor may the edits go without a word.
        if self._window.create_confirmation_dialog(
                TITLE, "There are unsaved changes. Close without saving?"):
            self.quit()

    def _run(self, script: str) -> None:
        try:
            # void: the calls return promises, and nothing waits on them.
            self._window.evaluate_js(f"void ({script})")
        except Exception:  # the page is gone, or still loading
            log(traceback.format_exc())


def safe_name(name: str, extension: str) -> str:
    """A molecule's name as a file name Windows will accept."""
    kept = "".join("_" if c in '<>:"/\\|?*' or ord(c) < 32 else c
                   for c in str(name)).strip(" .")[:120]
    return f"{kept or 'sequence'}.{extension}"


def write_whole(path: str, text: str) -> None:
    """Replace ``path`` in one step.

    Written beside it first: a full disk halfway through must not cost
    the copy that was already there.
    """
    target = pathlib.Path(path)
    draft = target.with_name(f".{target.name}.{os.getpid()}.part")
    try:
        draft.write_bytes(text.encode("utf-8"))
        os.replace(draft, target)
    finally:
        draft.unlink(missing_ok=True)


def _documents() -> str:
    documents = pathlib.Path.home() / "Documents"
    return str(documents if documents.is_dir() else pathlib.Path.home())


def _bring_forward(window) -> None:
    try:
        if sys.platform == "win32":
            import ctypes
            from ctypes import wintypes

            user32 = ctypes.windll.user32
            handle = wintypes.HWND(int(window.native.Handle.ToInt64()))
            if user32.IsIconic(handle):
                user32.ShowWindow(handle, 9)  # SW_RESTORE
            user32.SetForegroundWindow(handle)
        else:
            window.show()
    except Exception:  # cosmetic; never worth failing an open over
        log(traceback.format_exc())


def _has_webview2() -> bool:
    """Without it pywebview falls back to Internet Explorer's engine,
    which cannot run this page and shows a blank window instead."""
    if sys.platform != "win32":
        return True
    from webview.platforms import winforms

    return winforms.renderer == "edgechromium"


def run(files: list[str] | None = None, port: int = 8765,
        attempts: int = server.PORT_ATTEMPTS) -> int:
    """Open the window and stay until it is closed."""
    files = [os.path.abspath(f) for f in files or []]
    instance = Instance(data_dir())
    if not instance.acquire():
        if sys.platform == "win32":
            import ctypes

            # This process was just clicked, so it may take the front;
            # the running one may not unless it is let.
            ctypes.windll.user32.AllowSetForegroundWindow(-1)
        if instance.hand_over(files):
            return 0
        alert("PlasmidStudio is already running but is not answering. "
              "Close it and try again.")
        return 1

    httpd = None
    try:
        import webview

        if not _has_webview2():
            alert("PlasmidStudio needs the Microsoft Edge WebView2 Runtime, "
                  "which this computer does not have.\n\nIt is a free "
                  f"download from Microsoft:\n{WEBVIEW2_URL}")
            return 1

        if sys.platform == "win32":
            import ctypes

            # Held until the process ends; only its name matters.
            ctypes.windll.kernel32.CreateMutexW(None, False, MUTEX_NAME)

        token = secrets.token_urlsafe(32)
        bridge = Bridge(files)
        server.Handler.token = token
        server.Handler.on_open = bridge._open
        httpd = server.bind(port, attempts)
        port = httpd.server_address[1]
        threading.Thread(target=httpd.serve_forever, daemon=True).start()

        window = webview.create_window(
            TITLE, f"http://127.0.0.1:{port}/?token={token}",
            js_api=bridge, width=1400, height=900, min_size=(900, 600),
            text_select=True, zoomable=True, background_color="#f6f7f9")
        bridge._window = window
        window.events.closing += bridge._on_closing
        instance.announce(port, token)
        # Not private: the page keeps its view and ticked enzymes in
        # local storage, and private mode forgets them on exit.
        webview.start(private_mode=False,
                      storage_path=str(data_dir() / "webview"))
        return 0
    except Exception as exc:
        log(traceback.format_exc())
        alert(f"PlasmidStudio could not start: {exc}")
        return 1
    finally:
        if httpd is not None:
            httpd.shutdown()
            httpd.server_close()
        server.Handler.token = None
        server.Handler.on_open = None
        instance.release()
