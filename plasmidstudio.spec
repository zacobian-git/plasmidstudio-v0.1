# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller build. Run from the repository root:

    pyinstaller plasmidstudio.spec

The result is one executable in dist/. Build it on the platform it is
for -- a Windows .exe has to be built on Windows and a macOS .app on
macOS; there is no cross-building, and a macOS build also has to be
signed and notarised or Gatekeeper will refuse to open it.

What ships and what does not
----------------------------
The enzyme table is generated source, checked in as
plasmid/enzymes_rebase.py, so the 6 MB of REBASE downloads it was
built from are build-time only and stay out.  So does vectors/, which
is the corpus the .dna reader's results are quoted against and which
nothing reads at runtime, and tests/ and tools/.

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
    ],
    hiddenimports=[],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        # Nothing here draws a GUI: the interface is a browser.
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

# One file rather than a folder: a single download is what a website
# asks for.  The cost is start-up -- the executable unpacks itself
# into a temporary directory on every launch, which is why nothing
# writable may live beside it.  app/paths.py is what keeps the
# recents list and the REBASE state out of that directory.
exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.zipfiles,
    a.datas,
    [],
    name="PlasmidStudio",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=CONSOLE,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    # icon="packaging/icon.ico",   # when there is one
)

# On macOS a bare executable opens a Terminal window when it is
# double-clicked, which is not an application.  BUNDLE wraps it in the
# .app directory the Finder expects.  It is still unsigned: macOS
# refuses to open an unsigned download outright rather than warning
# about it, so until there is a signing identity the person has to
# right-click and choose Open the first time.
if sys.platform == "darwin":
    app = BUNDLE(
        exe,
        name="PlasmidStudio.app",
        bundle_identifier="io.plasmidstudio.app",
        # icon="packaging/icon.icns",
        info_plist={
            "CFBundleShortVersionString": VERSION,
            "CFBundleVersion": VERSION,
            # The interface is a browser the program opens itself;
            # nothing here draws a window, so it should not be asked
            # to behave like something that does.
            "NSHighResolutionCapable": True,
            "LSApplicationCategoryType": "public.app-category.education",
        },
    )
