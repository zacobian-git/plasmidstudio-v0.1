"""Build what people download, into release/.

    pip install -r packaging/requirements.txt
    python tools/build_release.py

On Windows that is an installer, and needs Inno Setup 6; on macOS a
zipped .app.  Both also get the source as a zip and SHA-256 checksums.
There is no cross-building: each has to be made on its own platform.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
import zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
RELEASE = ROOT / "release"

#: Packages whose code ends up in the build.
BUNDLED = ["pywebview", "pythonnet", "clr_loader", "cffi", "pycparser",
           "bottle", "proxy_tools", "typing_extensions", "pyinstaller"]

#: Not part of the program, and not ours to pass on in a source archive.
NOT_SOURCE = ("vectors/", "data/rebase/")


def version() -> str:
    text = (ROOT / "plasmid" / "__init__.py").read_text(encoding="utf-8")
    return re.search(r'__version__\s*=\s*"([^"]+)"', text).group(1)


def collect_licences(into: pathlib.Path) -> None:
    """Each bundled package's own licence, copied from what is installed."""
    shutil.rmtree(into, ignore_errors=True)
    into.mkdir(parents=True)
    python = next((p for p in (pathlib.Path(sys.base_prefix) / "LICENSE.txt",
                               pathlib.Path(sys.base_prefix) / "LICENSE",
                               pathlib.Path(os.__file__).parent / "LICENSE.txt")
                   if p.is_file()), None)
    if python is None:
        raise SystemExit("this Python came without its licence text")
    shutil.copy(python, into / "Python.txt")
    # Inside pywebview's Windows package, which does not carry its licence.
    for text in (ROOT / "packaging" / "licenses").glob("*.txt"):
        shutil.copy(text, into / text.name)
    for name in BUNDLED:
        try:
            dist = importlib.metadata.distribution(name)
        except importlib.metadata.PackageNotFoundError:
            continue    # pythonnet and friends are Windows only
        texts = [f.locate() for f in dist.files or []
                 if re.match(r"(licen[sc]e|copying|notice)", f.name, re.I)
                 and "dist-info" in str(f)]
        if texts:
            body = "\n\n".join(pathlib.Path(t).read_text(
                encoding="utf-8", errors="replace") for t in texts)
        else:
            meta = dist.metadata
            body = (f"{name} {dist.version}\n"
                    f"Author: {meta.get('Author') or meta.get('Author-email')}\n"
                    f"Home page: {meta.get('Home-page')}\n"
                    f"Licence, as the package states it: "
                    f"{meta.get('License-Expression') or meta.get('License')}\n")
            print(f"note: {name} ships no licence text; its metadata is used")
        (into / f"{name}.txt").write_text(body, encoding="utf-8")


def smoke(executable: pathlib.Path) -> None:
    """It starts, serves its page, and has the whole enzyme table.

    A build that cannot find its own interface looks fine until somebody
    opens it.
    """
    with tempfile.TemporaryDirectory() as scratch:
        env = {**os.environ, "PLASMIDSTUDIO_DATA_DIR": scratch}
        process = subprocess.Popen(
            [str(executable), "--no-browser", "--no-rebase-check",
             "--port", "8797"], env=env)
        try:
            for _ in range(60):
                time.sleep(0.5)
                try:
                    about = _get("/api/about")
                    break
                except OSError:
                    if process.poll() is not None:
                        raise SystemExit("the build exited at once")
            else:
                raise SystemExit("the build never answered")
            about = json.loads(about)
            count = len(json.loads(_get("/api/enzymes"))["enzymes"])
            if about["version"] != version():
                raise SystemExit(f"the build says it is {about['version']}")
            if count < 600:
                raise SystemExit(f"only {count} enzymes made it into the build")
            if b"<!DOCTYPE html>" not in _get("/"):
                raise SystemExit("the page did not come back")
            if not json.loads(_get("/api/demo")).get("length"):
                raise SystemExit("the demo did not open")
            # The feature library is imported inside a function, so a
            # packager that only reads top-level imports would leave it
            # out -- and a build that annotates nothing looks fine.
            elements = about.get("features", {}).get("builtin", 0)
            if elements < 60:
                raise SystemExit(f"only {elements} library elements: the "
                                 f"feature library is not in the build")
            print(f"smoke check: version {about['version']}, {count} "
                  f"enzymes, {elements} feature elements")
        finally:
            process.terminate()
            process.wait(timeout=10)


def _get(path: str) -> bytes:
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))
    with opener.open(f"http://127.0.0.1:8797{path}", timeout=5) as reply:
        return reply.read()


def source_zip(target: pathlib.Path) -> None:
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--cached", "--others",
         "--exclude-standard"],
        cwd=ROOT, check=True, capture_output=True).stdout.decode("utf-8")
    prefix = target.stem
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as out:
        for name in sorted(filter(None, listed.split("\0"))):
            if not name.startswith(NOT_SOURCE) and (ROOT / name).is_file():
                out.write(ROOT / name, f"{prefix}/{name}")


def inno_setup() -> str:
    places = [shutil.which("ISCC")]
    for variable, below in (("LOCALAPPDATA", "Programs"),
                            ("ProgramFiles(x86)", ""), ("ProgramFiles", "")):
        base = os.environ.get(variable)
        if base:
            places.append(str(pathlib.Path(base, below, "Inno Setup 6",
                                           "ISCC.exe")))
    for place in places:
        if place and os.path.isfile(place):
            return place
    raise SystemExit("Inno Setup 6 is not installed: "
                     "winget install JRSoftware.InnoSetup")


def main() -> int:
    number = version()
    shutil.rmtree(RELEASE, ignore_errors=True)
    RELEASE.mkdir()
    collect_licences(ROOT / "build" / "licenses")
    subprocess.run([sys.executable, "-m", "PyInstaller", "--noconfirm",
                    "--clean", "plasmidstudio.spec"], cwd=ROOT, check=True)

    if sys.platform == "win32":
        folder = ROOT / "dist" / "PlasmidStudio"
        for name in ("LICENSE", "NOTICE.txt"):
            shutil.copy(ROOT / name, folder / name)
        shutil.copytree(ROOT / "build" / "licenses", folder / "licenses")
        smoke(folder / "PlasmidStudio.exe")
        subprocess.run([inno_setup(), "/Qp", f"/DAppVersion={number}",
                        str(ROOT / "packaging" / "installer.iss")], check=True)
    elif sys.platform == "darwin":
        app = ROOT / "dist" / "PlasmidStudio.app"
        smoke(app / "Contents" / "MacOS" / "PlasmidStudio")
        # Beside the .app rather than inside it: adding a file to the
        # bundle after PyInstaller has signed it breaks the signature.
        folder = ROOT / "build" / f"PlasmidStudio-{number}"
        shutil.rmtree(folder, ignore_errors=True)
        folder.mkdir()
        subprocess.run(["ditto", app, folder / app.name], check=True)
        for name in ("LICENSE", "NOTICE.txt"):
            shutil.copy(ROOT / name, folder / name)
        shutil.copytree(ROOT / "build" / "licenses", folder / "licenses")
        # ditto, not zip: a plain zip flattens the links a .app needs.
        subprocess.run(["ditto", "-c", "-k", "--sequesterRsrc",
                        "--keepParent", folder,
                        RELEASE / f"PlasmidStudio-{number}-macos.zip"],
                       check=True)
    else:
        smoke(ROOT / "dist" / "PlasmidStudio" / "PlasmidStudio")

    source_zip(RELEASE / f"PlasmidStudio-{number}-source.zip")
    lines = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
             for p in sorted(RELEASE.iterdir())]
    (RELEASE / "SHA256SUMS.txt").write_text("".join(lines), encoding="utf-8",
                                            newline="\n")
    for path in sorted(RELEASE.iterdir()):
        print(f"{path.stat().st_size / 1e6:8.1f} MB  {path.name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
