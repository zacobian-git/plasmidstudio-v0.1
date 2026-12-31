"""The packaged build, and the two places it differs from a checkout.

A build that is wrong is wrong quietly.  Nothing here starts
PyInstaller -- that takes a minute and only works on the platform it
is building for -- but the two ways the build breaks without saying
so are both checkable from the source:

  * a file the running program opens that the spec does not ship, so
    the feature behind it fails on a machine that has no checkout;
  * a file the program writes beside itself, which in a one-file build
    is a temporary directory that the exit deletes.
"""

from __future__ import annotations

import ast
import os
import pathlib
import re
import sys
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))

from app import paths

ROOT = pathlib.Path(__file__).resolve().parents[1]
SPEC = ROOT / "plasmidstudio.spec"


def spec_datas() -> list[tuple[str, str]]:
    """The (source, destination) pairs the spec ships.

    Read with ast rather than exec: the spec is a PyInstaller script
    and calls names -- Analysis, EXE -- that only exist while it is
    being built.
    """
    tree = ast.parse(SPEC.read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call)
                and getattr(node.func, "id", None) == "Analysis"):
            continue
        for keyword in node.keywords:
            if keyword.arg == "datas":
                return [(e.elts[0].value, e.elts[1].value)
                        for e in keyword.value.elts]
    return []


class TestTheSpecShipsWhatIsOpened(unittest.TestCase):
    def test_the_spec_is_there_and_parses(self):
        self.assertTrue(SPEC.is_file(), "plasmidstudio.spec is missing")
        ast.parse(SPEC.read_text(encoding="utf-8"))

    def test_the_spec_is_not_ignored_by_git(self):
        """*.spec is build output and ignored; this one is source."""
        text = (ROOT / ".gitignore").read_text(encoding="utf-8")
        self.assertIn("!plasmidstudio.spec", text)

    def test_everything_asked_of_bundled_dir_is_shipped(self):
        """paths.bundled_dir names a directory that must be in the
        build.  Add a call and forget the spec and the feature behind
        it works everywhere except in the thing people download."""
        asked = set()
        for source in (ROOT / "app").rglob("*.py"):
            for name in re.findall(r"bundled_dir\(\s*[\"'](\w+)[\"']\)",
                                   source.read_text(encoding="utf-8")):
                asked.add(name)
        self.assertTrue(asked, "no bundled_dir calls found -- has it moved?")

        shipped = {dest.split("/")[0] for _, dest in spec_datas()}
        for name in sorted(asked):
            with self.subTest(directory=name):
                self.assertIn(name, shipped,
                              f"the program opens {name}/ but the spec "
                              f"does not ship it")

    def test_every_shipped_path_exists(self):
        for source, _ in spec_datas():
            with self.subTest(path=source):
                self.assertTrue((ROOT / source).exists(),
                                f"the spec ships {source}, which is not there")

    def test_the_build_time_only_data_stays_out(self):
        """The enzyme table is generated source and is checked in, so
        the 6 MB of REBASE downloads it came from are build-time only.
        vectors/ is the corpus the .dna reader is quoted against and
        nothing reads it at runtime."""
        shipped = " ".join(source for source, _ in spec_datas())
        for unwanted in ("vectors", "data/rebase", "tests"):
            with self.subTest(path=unwanted):
                self.assertNotIn(unwanted, shipped)

    def test_only_the_one_tool_the_program_imports_ships(self):
        """tools/ is build-time, except validate_enzymes.py, which the
        start-up check imports rather than reimplementing."""
        from_tools = sorted(source for source, _ in spec_datas()
                            if source.startswith("tools"))
        self.assertEqual(from_tools, ["tools/validate_enzymes.py"])

    def test_nothing_reaches_out_of_the_bundle_by_file_path(self):
        """A read-only file is found with paths.bundled_dir, which the
        test above checks against the spec.  Walking up from __file__
        instead lands in the right place in a checkout and is not
        checked by anything, which is how tools/validate_enzymes.py
        came to be missing from the build while every test passed."""
        pattern = re.compile(r"ROOT\s*/\s*[\"']([\w.]+)[\"']")
        for source in (ROOT / "app").rglob("*.py"):
            text = source.read_text(encoding="utf-8")
            for name in pattern.findall(text):
                with self.subTest(module=source.name, opens=name):
                    self.fail(f"{source.name} opens {name} as ROOT/{name}; "
                              f"use paths.bundled_dir({name!r}) so the "
                              f"packaging test can see it")


class TestItDoesNotWriteBesideItself(unittest.TestCase):
    """A one-file build unpacks into a temporary directory and deletes
    it on exit.  Writing there succeeds and then the file is gone."""

    def setUp(self):
        self.env = os.environ.pop(paths.DATA_DIR_ENV, None)
        self.frozen = getattr(sys, "frozen", None)

    def tearDown(self):
        if self.frozen is None:
            if hasattr(sys, "frozen"):
                del sys.frozen
        else:
            sys.frozen = self.frozen
        if self.env is not None:
            os.environ[paths.DATA_DIR_ENV] = self.env

    def test_a_checkout_writes_where_it_always_has(self):
        self.assertEqual(paths.writable_dir("user_data"), ROOT / "user_data")
        self.assertEqual(paths.writable_dir("rebase_data"),
                         ROOT / "rebase_data")

    def test_an_installed_copy_writes_to_the_user_directory(self):
        sys.frozen = True
        for name in ("user_data", "rebase_data"):
            with self.subTest(directory=name):
                where = paths.writable_dir(name)
                self.assertNotIn(ROOT, where.parents)
                self.assertEqual(where.parent, paths.user_data_root())

    def test_the_user_directory_follows_the_platform(self):
        sys.frozen = True
        root = str(paths.user_data_root())
        if sys.platform == "win32":
            self.assertIn("PlasmidStudio", root)
        elif sys.platform == "darwin":
            self.assertIn("Library/Application Support", root)
        else:
            self.assertTrue(".local/share" in root
                            or os.environ.get("XDG_DATA_HOME", "x") in root)

    def test_nothing_is_created_just_by_asking(self):
        """A lookup that makes directories cannot be used to ask a
        question."""
        sys.frozen = True
        before = paths.user_data_root().exists()
        paths.writable_dir("user_data")
        self.assertEqual(paths.user_data_root().exists(), before)


class TestTheBusyPort(unittest.TestCase):
    def test_it_steps_past_a_port_in_use(self):
        from app.server import bind

        first = bind(8821)
        try:
            second = bind(8821)
            try:
                self.assertEqual(first.server_address[1], 8821)
                self.assertEqual(second.server_address[1], 8822)
            finally:
                second.server_close()
        finally:
            first.server_close()

    def test_a_named_port_is_an_instruction_not_a_hint(self):
        """--port means something is pointed at it, so listening
        somewhere else would break whatever that is."""
        from app.server import bind

        held = bind(8823)
        try:
            with self.assertRaises(OSError):
                bind(8823, attempts=1)
        finally:
            held.server_close()

    def test_the_entry_point_only_searches_when_no_port_was_named(self):
        text = (ROOT / "plasmidstudio.py").read_text(encoding="utf-8")
        self.assertIn("attempts = PORT_ATTEMPTS if args.port is None else 1",
                      text)
        self.assertIn('"--port", type=_port, default=None', text)


if __name__ == "__main__":
    unittest.main()
