"""Several molecules open at once.

The app held one. A double digest needs a plasmid picked before the
enzymes are, so it has to hold several -- and the tools must not have
to know, which is why the old single-document interface still works
unchanged against whichever one is active.
"""

import unittest

import demo.build_demo as build_demo
from app.server import Session
from plasmid import DnaSeq, Record


def molecule(name, bases="ACGT" * 50, circular=True):
    return Record(DnaSeq(bases, circular=circular, name=name))


class TestHoldingSeveral(unittest.TestCase):

    def setUp(self):
        self.session = Session()

    def test_opening_does_not_close_the_last_one(self):
        self.session.set(molecule("first"), "a.gb")
        self.session.set(molecule("second"), "b.gb")
        names = [m["name"] for m in self.session.listing()]
        self.assertEqual(names, ["first", "second"])

    def test_the_newest_is_the_one_the_tools_act_on(self):
        self.session.set(molecule("first"), "a.gb")
        self.session.set(molecule("second"), "b.gb")
        self.assertEqual(self.session.require().seq.name, "second")

    def test_switching_changes_what_require_returns(self):
        first = self.session.set(molecule("first"), "a.gb")
        self.session.set(molecule("second"), "b.gb")
        self.session.switch(first)
        self.assertEqual(self.session.require().seq.name, "first")

    def test_reading_one_does_not_switch_to_it(self):
        """A dropdown picking a plasmid to digest is not the same as
        moving the whole window to it."""
        first = self.session.set(molecule("first"), "a.gb")
        self.session.set(molecule("second"), "b.gb")
        self.assertEqual(self.session.get(first).seq.name, "first")
        self.assertEqual(self.session.require().seq.name, "second")

    def test_an_unknown_key_is_an_error_not_a_silent_default(self):
        self.session.set(molecule("first"), "a.gb")
        with self.assertRaises(LookupError):
            self.session.switch(999)
        with self.assertRaises(LookupError):
            self.session.get(999)


class TestUndoBelongsToTheMolecule(unittest.TestCase):
    """The history is the molecule's, not the window's.

    Undo after switching away and back has to undo THIS molecule's
    last edit. A single shared stack would reach into whatever was
    edited most recently somewhere else, which is the kind of thing
    that quietly destroys the wrong sequence.
    """

    def setUp(self):
        self.session = Session()
        self.first = self.session.set(molecule("first", "AAAA" * 50), "a")
        self.second = self.session.set(molecule("second", "TTTT" * 50), "b")

    def test_each_molecule_keeps_its_own_undo(self):
        self.session.apply(molecule("second edited", "GGGG" * 50))
        self.session.switch(self.first)
        self.assertFalse(self.session.can_undo)

        self.session.switch(self.second)
        self.assertTrue(self.session.can_undo)
        self.assertEqual(self.session.undo().seq.name, "second")

    def test_undoing_one_leaves_the_other_alone(self):
        self.session.apply(molecule("second edited"))
        self.session.switch(self.first)
        self.session.apply(molecule("first edited"))
        self.session.undo()
        self.assertEqual(self.session.require().seq.name, "first")
        self.assertEqual(self.session.get(self.second).seq.name,
                         "second edited")


class TestRequestsNameTheirMolecule(unittest.TestCase):
    """What keeps an edit off the wrong plasmid when tabs change."""

    def setUp(self):
        self.session = Session()
        self.first = self.session.set(molecule("first"), "a")
        self.second = self.session.set(molecule("second"), "b")

    def test_a_bound_request_ignores_which_one_is_active(self):
        self.session.bind(self.first)
        self.session.apply(molecule("first edited"))
        self.session.bind(None)
        self.assertEqual([m["name"] for m in self.session.listing()],
                         ["first edited", "second"])
        self.assertEqual([m["edited"] for m in self.session.listing()],
                         [True, False])
        self.assertEqual(self.session.require().seq.name, "second")
        self.assertFalse(self.session.can_undo)

    def test_a_closed_molecule_is_an_error_not_somebody_elses(self):
        self.session.bind(self.first)
        self.session.close(self.first)
        with self.assertRaises(LookupError):
            self.session.require()

    def test_binding_is_for_one_thread_only(self):
        import threading
        self.session.bind(self.first)
        seen = []
        worker = threading.Thread(
            target=lambda: seen.append(self.session.require().seq.name))
        worker.start()
        worker.join()
        self.assertEqual(seen, ["second"])


class TestClosing(unittest.TestCase):

    def setUp(self):
        self.session = Session()

    def test_closing_one_falls_back_to_a_neighbour(self):
        first = self.session.set(molecule("first"), "a")
        self.session.set(molecule("second"), "b")
        self.session.close(first)
        self.assertEqual([m["name"] for m in self.session.listing()],
                         ["second"])
        self.assertEqual(self.session.require().seq.name, "second")

    def test_closing_the_active_one_leaves_something_active(self):
        self.session.set(molecule("first"), "a")
        second = self.session.set(molecule("second"), "b")
        self.session.close(second)
        self.assertEqual(self.session.require().seq.name, "first")

    def test_closing_one_to_the_left_does_not_move_the_active_one(self):
        """It was shifted twice, landing one molecule too far left."""
        first = self.session.set(molecule("first"), "a")
        self.session.set(molecule("second"), "b")
        self.session.set(molecule("third"), "c")
        self.session.close(first)
        self.assertEqual(self.session.require().seq.name, "third")

    def test_closing_the_last_one_leaves_nothing_open(self):
        only = self.session.set(molecule("only"), "a")
        self.session.close(only)
        with self.assertRaises(LookupError):
            self.session.require()

    def test_clear_closes_everything(self):
        """File > Close means done. A start screen with three
        plasmids still loaded behind it would be a lie."""
        self.session.set(molecule("first"), "a")
        self.session.set(molecule("second"), "b")
        self.session.clear()
        self.assertEqual(self.session.listing(), [])
        with self.assertRaises(LookupError):
            self.session.require()


class TestTheListing(unittest.TestCase):

    def test_it_says_which_one_is_active(self):
        session = Session()
        first = session.set(molecule("first"), "a")
        session.set(molecule("second"), "b")
        session.switch(first)
        active = [m["name"] for m in session.listing() if m["active"]]
        self.assertEqual(active, ["first"])

    def test_it_carries_what_a_picker_needs_to_show(self):
        session = Session()
        session.set(build_demo.build(), "demo")
        entry = session.listing()[0]
        self.assertTrue(entry["name"])
        self.assertGreater(entry["length"], 0)
        self.assertIn("circular", entry)
        self.assertIsInstance(entry["key"], int)

    def test_two_files_of_the_same_name_stay_apart(self):
        """Keys, not names: opening the same file twice is allowed
        and the picker still has to tell them apart."""
        session = Session()
        one = session.set(molecule("pUC19"), "pUC19.gb")
        two = session.set(molecule("pUC19"), "pUC19.gb")
        self.assertNotEqual(one, two)
        self.assertEqual(len(session.listing()), 2)
