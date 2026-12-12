"""Run python -m unittest discover -s tests from the repository root."""
import csv
import io
import math
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from analysis.assemble_inputs import assemble
from analysis.clinical_validation import prepare, write_predictions
from analysis.event_tests import primary
from analysis.stage_audit import audit, load_events
from analysis.table_io import check_id, read_csv

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"
EVENTS = EXAMPLES / "synthetic_stage_terms.csv"
INPUTS = EXAMPLES / "synthetic_inputs.csv"
FOLDS = EXAMPLES / "synthetic_splits.csv"


class Checks(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.directory = Path(folder.name)

    def table(self, rows, name="tmp.csv"):
        path = self.directory / name
        with path.open("x", newline="", encoding="utf-8-sig") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        return path

    def test_separate_synthetic_and_study_modes(self):
        with self.assertRaisesRegex(ValueError, "synthetic"):
            primary(EVENTS)
        with self.assertRaisesRegex(ValueError, "synthetic"):
            prepare(INPUTS, FOLDS)

    def test_table2_minimum_columns_and_order(self):
        fields = ("method", "control", "case", "own_R0")
        rows = [{k: r[k] for k in fields} for r in read_csv(EVENTS, []) if r["control"] == "shift"]
        result = primary(self.table(rows[::-1]), synthetic=True)
        self.assertEqual(result, primary(EVENTS, synthetic=True))
        self.assertAlmostEqual(result["A"]["mean"], .08666666666667)
        self.assertEqual(result["B"]["positive"], 7)

    def test_order_codes_and_seed_codes(self):
        check_id("C01", False, event=True)
        check_id("C41", False, event=True)
        check_id("R001", False)
        for value in ("C1", "C42", "R001"):
            with self.assertRaisesRegex(ValueError, "event case code"):
                check_id(value, False, event=True)
        with self.assertRaisesRegex(ValueError, "R code"):
            check_id("C01", False)
        with self.assertRaisesRegex(ValueError, "SYN code"):
            check_id("SYN000", True)

    def test_zero_and_negative_are_distinct(self):
        records = read_csv(EVENTS, [])
        records[0]["own_R0"] = "-0.01"
        with self.assertRaisesRegex(ValueError, "Inconsistent signs"):
            audit(self.table(records), synthetic=True)

    def test_unpaired_event_data(self):
        records = read_csv(EVENTS, [])
        records[0]["case"] = "SYN999"
        with self.assertRaisesRegex(ValueError, "same case"):
            load_events(self.table(records), synthetic=True)

    def test_inconsistent_event_counts(self):
        records = read_csv(EVENTS, [])
        records[0]["events"] = "13"
        with self.assertRaisesRegex(ValueError, "consistent event count"):
            load_events(self.table(records), synthetic=True)

    def test_bad_decomposition(self):
        records = read_csv(EVENTS, [])
        records[0]["total"] = "999"
        with self.assertRaisesRegex(ValueError, "common scale"):
            audit(self.table(records), synthetic=True)

    def test_projection_independence(self):
        buf = io.StringIO()
        records = read_csv(EVENTS, [])
        with redirect_stdout(buf):
            audit(EVENTS, synthetic=True)
            for row in records:
                row["beta_P"] = "0.25"
            audit(self.table(records, "partial.csv"), synthetic=True)
            for row in records:
                row.update(beta_R0="-0.05", beta_T="0.20")
            audit(self.table(records, "full.csv"), synthetic=True)
            records[0]["beta_T"] = "9"
            with self.assertRaisesRegex(ValueError, "Projection"):
                audit(self.table(records, "invalid.csv"), synthetic=True)
        self.assertEqual(buf.getvalue().count("Projections skipped"), 2)
        self.assertEqual(buf.getvalue().count("native mean signed projections"), 2)

    def test_join_refuses_dropped_rows_and_overwrite(self):
        dest = self.directory / "joined.csv"
        features = EXAMPLES / "synthetic_features.csv"
        metadata = EXAMPLES / "synthetic_metadata.csv"
        with self.assertRaisesRegex(ValueError, "alias sets differ"):
            assemble(features, self.table(read_csv(metadata, [])[1:]), dest, synthetic=True)
        self.assertFalse(dest.exists())
        assemble(features, metadata, dest, synthetic=True)
        self.assertEqual(read_csv(dest, []), read_csv(INPUTS, []))
        with self.assertRaises(FileExistsError):
            write_predictions(dest, [])
        self.assertEqual(read_csv(dest, []), read_csv(INPUTS, []))

    def test_nonfinite_values_and_measured_zero(self):
        records = read_csv(INPUTS, [])
        for row, missing in zip(records, ["", "NaN", "inf", "-inf"]):
            row["age"] = missing
        _, x, _, _ = prepare(self.table(records), FOLDS, synthetic=True)
        self.assertTrue(all(math.isnan(row[0]) for row in x[:4]))
        self.assertEqual(x[0][3:], [0.0, 0.0])

    def test_missing_training_feature(self):
        records = read_csv(INPUTS, [])
        for row in records[1:]:
            row["old_power"] = ""
        with self.assertRaisesRegex(ValueError, "all training values"):
            prepare(self.table(records), FOLDS, synthetic=True)

    def test_duplicate_and_missing_folds(self):
        rows = read_csv(FOLDS, [])
        with self.assertRaisesRegex(ValueError, "Duplicate scope"):
            prepare(INPUTS, self.table(rows + [rows[0]], "dup.csv"), synthetic=True)
        with self.assertRaisesRegex(ValueError, "every alias"):
            prepare(INPUTS, self.table(rows[1:]), synthetic=True)

    def test_one_class_five_fold_test(self):
        rows = read_csv(FOLDS, [])
        positives = {r["alias"] for r in read_csv(INPUTS, []) if r["mdd"] == "1"}
        for row in rows:
            if row["alias"] in positives and row["fold"] == "1":
                row["fold"] = "2"
        with self.assertRaisesRegex(ValueError, "lacks a class"):
            prepare(INPUTS, self.table(rows), synthetic=True)

    def test_missing_input_hint(self):
        with self.assertRaisesRegex(ValueError, "ANALYSIS.md"):
            primary(self.directory / "absent.csv")


if __name__ == "__main__":
    unittest.main()
