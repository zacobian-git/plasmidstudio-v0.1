"""Changing what a feature says, without touching what it sits on.

The dialog that shows a feature now also edits it: its name, type,
orientation, colour, span and note. Every one of those goes through the
same edit path as a change to the bases, so it undoes the same way and
reports what it cost -- the point being that retyping a CDS or moving it
invalidates a stored /translation, and a map that quietly kept showing
the old protein would be lying in the one place people trust it.
"""

import json
import unittest

from plasmid.edit import delete_feature, update_feature
from plasmid.features import Feature, Record
from plasmid.seq import DnaSeq


def record():
    seq = DnaSeq("ATGAAACCCGGGTTTTAA" * 4, circular=True, name="p")
    return Record(seq, [
        Feature(0, 18, 1, "CDS", "gene", {"translation": ["MKPGF*"]}),
        Feature(30, 50, -1, "promoter", "pTest", color="#ffffff"),
    ])


class TestUpdatingAFeature(unittest.TestCase):

    def test_the_record_it_was_given_is_left_alone(self):
        """An undo step is the old record; editing it in place has nothing
        to go back to."""
        original = record()
        result = update_feature(original, 0, type="promoter", label="new")
        self.assertEqual(original.features[0].type, "CDS")
        self.assertEqual(original.features[0].label, "gene")
        self.assertEqual(result.record.features[0].type, "promoter")
        self.assertIsNot(result.record.features[0], original.features[0])

    def test_the_sequence_is_never_touched(self):
        original = record()
        result = update_feature(original, 1, start=0, end=5, strand=1)
        self.assertEqual(result.record.seq.bases, original.seq.bases)
        self.assertEqual(result.record.features[1].start, 0)

    def test_only_what_was_asked_for_changes(self):
        """A dialog that shows four fields must not blank the rest."""
        result = update_feature(record(), 1, color="#123456")
        feature = result.record.features[1]
        self.assertEqual(feature.color, "#123456")
        self.assertEqual((feature.label, feature.type, feature.strand,
                          feature.start, feature.end),
                         ("pTest", "promoter", -1, 30, 50))

    def test_a_stale_translation_is_dropped_and_reported(self):
        for change in ({"start": 3, "end": 21}, {"strand": -1},
                       {"type": "promoter"}):
            with self.subTest(change=change):
                result = update_feature(record(), 0, **change)
                self.assertNotIn("translation",
                                 result.record.features[0].qualifiers)
                self.assertTrue(any("translation" in w for w in result.warnings))

    def test_renaming_alone_keeps_the_translation(self):
        """The bases and the frame are the same; the protein still holds."""
        result = update_feature(record(), 0, label="renamed")
        self.assertEqual(result.record.features[0].qualifiers["translation"],
                         ["MKPGF*"])
        self.assertEqual(result.warnings, [])

    def test_a_name_cleared_here_does_not_come_back_from_a_qualifier(self):
        """display_label falls back to /gene, so the qualifier goes too."""
        rec = record()
        rec.features[0].qualifiers["gene"] = ["ampR"]
        result = update_feature(rec, 0, label="")
        feature = result.record.features[0]
        self.assertEqual(feature.label, "")
        self.assertNotIn("label", feature.qualifiers)
        self.assertEqual(feature.display_label, "ampR")

    def test_a_note_is_written_and_cleared(self):
        result = update_feature(record(), 0, note="checked by hand")
        self.assertEqual(result.record.features[0].qualifiers["note"],
                         ["checked by hand"])
        back = update_feature(result.record, 0, note="")
        self.assertNotIn("note", back.record.features[0].qualifiers)

    def test_a_cds_that_is_not_whole_codons_says_so(self):
        result = update_feature(record(), 1, type="CDS")
        self.assertTrue(any("codons" in w for w in result.warnings))

    def test_what_it_refuses(self):
        rec = record()
        for change, complaint in (
            ({"end": 10_000}, "within"),
            ({"start": 5, "end": 5}, "at least one base"),
            ({"strand": 2}, "strand"),
            ({"type": ""}, "type"),
            ({"type": "my feature"}, "space"),
            ({"color": "red"}, "#rrggbb"),
            ({"bases": "ACGT"}, "cannot change"),
        ):
            with self.subTest(change=change):
                with self.assertRaises(ValueError) as caught:
                    update_feature(rec, 0, **change)
                self.assertIn(complaint, str(caught.exception))
        with self.assertRaises(ValueError):
            update_feature(rec, 7, label="x")

    def test_a_linear_molecule_will_not_take_a_wrapping_span(self):
        rec = Record(DnaSeq("ACGT" * 20, circular=False, name="frag"),
                     [Feature(0, 10, 1, "CDS", "gene")])
        with self.assertRaises(ValueError):
            update_feature(rec, 0, start=70, end=5)
        # The same span on a circle is a feature across the origin.
        result = update_feature(record(), 0, start=70, end=5)
        self.assertTrue(result.record.features[0].wraps(result.record.seq))


class TestRemovingAFeature(unittest.TestCase):

    def test_it_goes_and_the_bases_stay(self):
        original = record()
        result = delete_feature(original, 1)
        self.assertEqual([f.display_label for f in result.record.features],
                         ["gene"])
        self.assertEqual(result.record.seq.bases, original.seq.bases)
        self.assertEqual(len(original.features), 2)      # undo still has it
        self.assertEqual(result.removed, ["pTest"])


class TestThroughTheApi(unittest.TestCase):
    """The route the browser actually takes."""

    def setUp(self):
        from app import api
        self.api = api
        self.record = record()

    def test_the_dialog_is_told_what_it_needs_to_offer(self):
        data = self.api.feature_sequence_json(self.record, 1)
        self.assertEqual(data["stored_color"], "#ffffff")
        self.assertEqual(data["note"], "")
        types = {t["type"]: t for t in data["types"]}
        self.assertIn("CDS", types)
        self.assertIn("promoter", types)
        # Each offered type carries the colour it would be drawn in.
        self.assertTrue(all(t["color"].startswith("#") for t in data["types"]))
        self.assertNotEqual(types["CDS"]["color"], types["promoter"]["color"])
        # A feature with no colour of its own says so, rather than
        # reporting the one the renderer chose for its type.
        self.assertIsNone(
            self.api.feature_sequence_json(self.record, 0)["stored_color"])

    def test_the_edit_route_accepts_it(self):
        result = self.api.apply_edit(self.record, "feature", {
            "index": 1, "label": "lac", "type": "protein_bind",
            "strand": 1, "color": "#aabbcc", "note": "n",
            "start": 29, "end": 60,
        })
        feature = result.record.features[1]
        self.assertEqual(
            (feature.label, feature.type, feature.strand, feature.color,
             feature.start, feature.end),
            ("lac", "protein_bind", 1, "#aabbcc", 29, 60))

    def test_an_empty_colour_means_whatever_the_type_is_drawn_in(self):
        result = self.api.apply_edit(self.record, "feature",
                                     {"index": 1, "color": ""})
        self.assertIsNone(result.record.features[1].color)

    def test_a_field_left_out_is_not_changed(self):
        result = self.api.apply_edit(self.record, "feature",
                                     {"index": 0, "label": "x"})
        self.assertEqual(result.record.features[0].type, "CDS")

    def test_the_change_survives_a_genbank_round_trip(self):
        """What is on the map has to be what lands in the file."""
        from plasmid.io_genbank import read_genbank, write_genbank
        result = self.api.apply_edit(self.record, "feature", {
            "index": 1, "label": "operator", "type": "protein_bind",
            "strand": 1, "note": "moved by hand", "start": 29, "end": 60,
        })
        back = read_genbank(write_genbank(result.record))
        feature = back.features[1]
        self.assertEqual(feature.display_label, "operator")
        self.assertEqual(feature.type, "protein_bind")
        self.assertEqual(feature.strand, 1)
        self.assertEqual((feature.start, feature.end), (29, 60))
        self.assertEqual(feature.qualifiers["note"], ["moved by hand"])

    def test_the_edit_is_described_for_the_history(self):
        self.assertIn("feature", self.api.describe_edit(
            "feature", {"index": 1, "label": "lac"}))
        self.assertIn("remove", self.api.describe_edit(
            "delete_feature", {"index": 1}))


class TestClosingAnEditedMolecule(unittest.TestCase):
    """What the save / discard / cancel question is asked about."""

    def setUp(self):
        from app.server import Session
        self.session = Session()
        self.key = self.session.set(record(), "p.gb")

    def edited(self):
        return self.session.listing()[0]["edited"]

    def test_a_molecule_as_opened_is_not_edited(self):
        self.assertFalse(self.edited())

    def test_an_edit_marks_it_and_saving_clears_it(self):
        self.session.apply(record())
        self.assertTrue(self.edited())
        self.session.mark_saved()
        self.assertFalse(self.edited())

    def test_editing_again_after_saving_marks_it_again(self):
        self.session.apply(record())
        self.session.mark_saved()
        self.session.apply(record())
        self.assertTrue(self.edited())

    def test_annotating_in_place_marks_it_too(self):
        """Auto-annotation and keeping an ORF add features without an
        undo step, so counting history would call them no change."""
        self.session.touch()
        self.assertTrue(self.edited())

    def test_each_molecule_is_asked_about_separately(self):
        other = self.session.set(record(), "q.gb")
        self.session.bind(other)
        self.session.apply(record())
        self.session.bind(None)
        self.assertEqual([m["edited"] for m in self.session.listing()],
                         [False, True])


class TestThePage(unittest.TestCase):
    """The form and the question are only wired if the ids line up."""

    @classmethod
    def setUpClass(cls):
        import pathlib
        static = pathlib.Path(__file__).resolve().parent.parent / "app" / "static"
        cls.html = (static / "index.html").read_text(encoding="utf-8")
        cls.js = (static / "app.js").read_text(encoding="utf-8")
        cls.css = (static / "style.css").read_text(encoding="utf-8")

    def test_every_id_the_script_reaches_for_is_in_the_page(self):
        for name in ("fd-form", "fd-label", "fd-type", "fd-strand", "fd-start",
                     "fd-end", "fd-color", "fd-color-auto", "fd-note-text",
                     "fd-apply", "fd-revert", "fd-remove", "fd-form-error",
                     "save-dialog", "sv-title", "sv-body",
                     "sv-save", "sv-discard", "sv-cancel"):
            with self.subTest(id=name):
                self.assertIn(f'id="{name}"', self.html)
                self.assertIn(f"'{name}'", self.js)

    def test_snapgene_styled_duplicates_are_not_listed(self):
        """A .dna file stores /note twice, once wrapped in HTML. Listing
        both prints the same sentence again as markup, directly above
        the form that edits it."""
        self.assertIn("_html_", self.js)
        pattern = next(line for line in self.js.splitlines()
                       if "ApEinfo_" in line)
        self.assertIn("_html_", pattern)

    def test_the_question_offers_all_three_answers(self):
        """Two of them would make "I misclicked" and "throw it away"
        the same button."""
        for verdict in ("'save'", "'discard'", "'cancel'"):
            self.assertIn(verdict, self.js)
        # Dismissing it without choosing keeps the work.
        self.assertIn("dialog.returnValue || 'cancel'", self.js)

    def test_the_save_dialog_is_in_the_page_before_the_script(self):
        self.assertLess(self.html.index('id="save-dialog"'),
                        self.html.index("<script src="))

    def test_the_form_fields_are_styled(self):
        self.assertIn(".fd-form", self.css)
        self.assertIn(".ask-actions", self.css)


if __name__ == "__main__":
    unittest.main()
