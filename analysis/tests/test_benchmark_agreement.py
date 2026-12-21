"""Check the Python audits against the stored R nested benchmark metrics.

The tests read results/tables and write nothing there. Negative cases edit copies in
a temporary folder.
"""
import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import risk_audit
import within_fold

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"
PREDICTIONS = TABLES / "nested_benchmark_predictions.csv"
REPEAT_METRICS = TABLES / "nested_benchmark_repeat_metrics.csv"
TOLERANCE = 1e-12


def read_metrics():
    with open(REPEAT_METRICS, encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class BenchmarkAgreementTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.metrics = read_metrics()
        cls.strategies = within_fold.load_predictions(PREDICTIONS)
        cls.risk_rows = list(risk_audit.audit(risk_audit.read_predictions(PREDICTIONS)))

    def test_every_stored_delta_c_is_reproduced_with_one_fold_per_repeat(self):
        deltas = within_fold.repeat_delta_c(self.strategies)
        stored = {(row["repeat_id"], row["strategy"]): float(row["delta_c"])
                  for row in self.metrics}
        self.assertEqual(len(stored), len(self.metrics), "repeat and strategy must be unique")
        self.assertEqual(deltas.keys(), stored.keys())
        for key, value in stored.items():
            with self.subTest(repeat=key[0], strategy=key[1]):
                self.assertAlmostEqual(deltas[key], value, delta=TOLERANCE)

    def test_stored_brier_metrics_are_reproduced_from_predictions(self):
        # Raises ValueError for any repeat and strategy that differs by more than 1e-12
        # or is missing on either side.
        risk_audit.verify_reference(self.risk_rows, REPEAT_METRICS)

    def test_a_changed_reference_is_rejected(self):
        for column in ("brier3", "clinical_brier3", "delta_brier3"):
            with self.subTest(column), tempfile.TemporaryDirectory() as folder:
                rows = [dict(row) for row in self.metrics]
                rows[1][column] = str(float(rows[1][column]) + 1e-6)
                path = Path(folder) / "repeat_metrics.csv"
                with open(path, "w", encoding="utf-8", newline="") as stream:
                    writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
                    writer.writeheader()
                    writer.writerows(rows)
                with self.assertRaisesRegex(ValueError, "differ"):
                    risk_audit.verify_reference(self.risk_rows, path)

    def test_a_missing_reference_row_is_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "repeat_metrics.csv"
            with open(path, "w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, list(self.metrics[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(self.metrics[:-1])
            with self.assertRaisesRegex(ValueError, "missing"):
                risk_audit.verify_reference(self.risk_rows, path)

    def test_negative_times_are_rejected_by_both_readers(self):
        with open(PREDICTIONS, encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream)
            fields = reader.fieldnames
            rows = list(reader)
        # Change one row only. Both readers check the sign of each time as they read it.
        rows[0]["os_time"] = "-1"
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "predictions.csv"
            with open(path, "w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            with self.assertRaisesRegex(ValueError, "must not be negative"):
                within_fold.load_predictions(path)
            with self.assertRaisesRegex(ValueError, "Invalid prediction value"):
                risk_audit.read_predictions(path)


if __name__ == "__main__":
    unittest.main()
