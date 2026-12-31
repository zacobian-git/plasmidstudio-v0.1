# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller build. Run from the repository root:

    python tools/build_release.py

which runs this and then makes the installer. The result here is a
folder, dist/PlasmidStudio. Build it on the platform it is
for -- a Windows .exe has to be built on Windows and a macOS .app on
macOS; there is no cross-building, and a macOS build also has to be
signed and notarised or Gatekeeper will refuse to open it.

What ships and what does not
----------------------------
The enzyme table is generated source, checked in as
plasmid/enzymes_rebase.py, so the 6 MB of REBASE downloads it was
built from are build-time only and stay out.  So does vectors/, which
is the corpus the .dna reader's results are quoted against and which
nothing reads at runtime, and tests/, and all of tools/ but the one
script the running program imports.

That leaves three things the running program genuinely opens: the
browser UI, the demo construct behind "see an example", and the
cached REBASE file the start-up check validates the table against --
shipping the last one means the check has something to compare to on
a machine that has never been online.
"""

import os
import sys

block_cipher = None

# A windowed build has no console, which is what double-clicking an
# icon should feel like -- but it also means print() goes nowhere, so
# a start-up failure is silent. Set PLASMIDSTUDIO_CONSOLE=1 when
# building to get a console window to read errors in.
CONSOLE = bool(os.environ.get("PLASMIDSTUDIO_CONSOLE"))

# Read rather than restated: a version in two places is a version that
# disagrees with itself.  Parsed, not imported, so the spec does not
# depend on the package importing cleanly under PyInstaller's own
# interpreter.
def _version():
    import re
    text = open("plasmid/__init__.py", encoding="utf-8").read()
    match = re.search(r'__version__\s*=\s*["\']([^"\']+)["\']', text)
    if not match:
        raise SystemExit("plasmid/__init__.py has no __version__")
    return match.group(1)


VERSION = _version()

a = Analysis(
    ["plasmidstudio.py"],
    pathex=[],
    binaries=[],
    datas=[
        # The browser UI: index.html, app.js, style.css.
        ("app/static", "app/static"),
        # Read by _demo_record through sys.path, so it ships as data
        # rather than as a module -- it is imported by name from the
        # directory, not from the package.
        ("demo/build_demo.py", "demo"),
        # The start-up check compares the built table against this.
        # Without it the first launch on an offline machine has
        # nothing to check, which is not an error but is a wasted
        # check every time.
        ("rebase_data/link_bionet", "rebase_data"),
        # app/rebase_check.py imports this one rather than
        # reimplementing the comparison, so the start-up check and the
        # command-line tool cannot reach different verdicts.  Left out,
        # every download is rejected with a missing-file error and the
        # check silently never works in a built copy.
        ("tools/validate_enzymes.py", "tools"),
    ],
    hiddenimports=[],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        # The window is pywebview's, which does not use Tk.
        "tkinter",
        # Pulled in by the standard library's own tooling, not by us.
        "pydoc",
        "doctest",
        "pdb",
        "unittest",
    ],
    win_no_prefer_redirects=False,
    win_private_assemblies=False,
    cipher=block_cipher,
    noarchive=False,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

# The numbers Explorer shows under Properties, and what Windows calls
# the program in "Open with" and Task Manager.
version_info = None
if sys.platform == "win32":
    from PyInstaller.utils.win32.versioninfo import (
        FixedFileInfo, StringFileInfo, StringStruct, StringTable,
        VarFileInfo, VarStruct, VSVersionInfo)

    numbers = tuple(int(n) for n in (VERSION.split(".") + ["0"] * 4)[:4])
    version_info = VSVersionInfo(
        ffi=FixedFileInfo(filevers=numbers, prodvers=numbers),
        kids=[
            StringFileInfo([StringTable("040904B0", [
                StringStruct("CompanyName", "PlasmidStudio"),
                StringStruct("FileDescription", "PlasmidStudio"),
                StringStruct("FileVersion", VERSION),
                StringStruct("LegalCopyright",
                             "(C) 2026 the PlasmidStudio authors, GPLv3"),
                StringStruct("OriginalFilename", "PlasmidStudio.exe"),
                StringStruct("ProductName", "PlasmidStudio"),
                StringStruct("ProductVersion", VERSION),
            ])]),
            VarFileInfo([VarStruct("Translation", [1033, 1200])]),
        ])

# A folder rather than one file. The installer makes a single download
# of it either way, and a one-file build unpacks itself into a temporary
# directory on every launch: slow, and the behaviour antivirus software
# most often mistakes for something else.
exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="PlasmidStudio",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=CONSOLE,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon="packaging/icon.icns" if sys.platform == "darwin"
         else "packaging/icon.ico",
    version=version_info,
)

folder = COLLECT(exe, a.binaries, a.datas, strip=False, upx=False,
                 name="PlasmidStudio")

# The .app directory the Finder expects. It is unsigned: macOS refuses
# to open an unsigned download outright, so until there is a signing
# identity the person has to allow it in System Settings, under Privacy
# & Security, the first time.
if sys.platform == "darwin":
    app = BUNDLE(
        folder,
        name="PlasmidStudio.app",
        bundle_identifier="io.plasmidstudio.app",
        icon="packaging/icon.icns",
        info_plist={
            "CFBundleShortVersionString": VERSION,
            "CFBundleVersion": VERSION,
            "NSHighResolutionCapable": True,
            "LSApplicationCategoryType": "public.app-category.education",
            # The page is served over plain HTTP, from this machine only.
            "NSAppTransportSecurity": {"NSAllowsLocalNetworking": True},
        },
    )
