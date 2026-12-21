import tempfile
import unittest
from pathlib import Path

from analysis.risk_audit import (
    HORIZON, Prediction, audit, clinical_groups, horizon_outcomes, read_predictions,
    verify_reference,
)


class RiskAuditTest(unittest.TestCase):
    def test_hand_calculated_calibration_and_paired_brier(self):
        outcomes = [(1, 0), (2, 1), (HORIZON, 0), (HORIZON + 1, 1)]
        arms = {
            strategy: {
                str(i): Prediction(time, event, 1, risk)
                for i, (time, event) in enumerate(outcomes)
            }
            for strategy, risk in (("clinical", 0.25), ("model", 0.5))
        }
        rows = {(row["strategy"], row["weight_cap"]): row for row in audit({1: arms})
                if row["risk_group"] == "all"}
        row = rows["model", "none"]
        self.assertAlmostEqual(row["km_event_risk"], 1 / 3)
        self.assertAlmostEqual(row["calibration_gap"], 1 / 6)
        self.assertAlmostEqual(row["clinical_calibration_gap"], -1 / 12)
        self.assertAlmostEqual(row["censor_survival_at_horizon"], 3 / 8)
        self.assertAlmostEqual(row["max_raw_weight"], 8 / 3)
        self.assertEqual(row["censored_by_horizon"], 2)
        self.assertAlmostEqual(row["brier"], 1 / 4)
        self.assertAlmostEqual(row["clinical_brier"], 11 / 48)
        self.assertAlmostEqual(row["delta_brier"], 1 / 48)
        self.assertEqual(rows["clinical", "none"]["delta_brier"], 0)

        capped = rows["model", 2]
        self.assertEqual(capped["weights_truncated"], 1)
        self.assertAlmostEqual(capped["brier"], 5 / 24)
        self.assertAlmostEqual(capped["clinical_brier"], 7 / 32)
        self.assertAlmostEqual(capped["delta_brier"], -1 / 96)
        self.assertEqual(capped["calibration_gap"], row["calibration_gap"])

    def test_weight_equal_to_cap_is_not_truncated(self):
        clinical = {"a": Prediction(1, 0, 1, 0.25),
                    "b": Prediction(HORIZON + 1, 0, 1, 0.25)}
        rows = {row["weight_cap"]: row for row in audit({1: {"clinical": clinical}})
                if row["risk_group"] == "all"}
        self.assertEqual(rows[2]["max_raw_weight"], 2)
        self.assertEqual(rows[2]["weights_truncated"], 0)
        self.assertEqual(rows[2]["brier"], rows["none"]["brier"])
        self.assertEqual(rows[1.5]["weights_truncated"], 1)

    def test_censoring_at_zero_fractional_times_ties_and_horizon(self):
        outcomes = [(0, 0), (HORIZON - 0.5, 0), (HORIZON, 1),
                    (HORIZON, 0), (HORIZON + 0.5, 0)]
        observed, censor_survival, targets, weights = horizon_outcomes(
            [Prediction(time, event, 1, 0.25) for time, event in outcomes]
        )
        self.assertAlmostEqual(observed, 1 / 3)
        self.assertAlmostEqual(censor_survival, 0.4)
        self.assertEqual(targets, [0, 0, 1, 0, 0])
        self.assertEqual(weights[:2], [0, 0])
        self.assertAlmostEqual(weights[2], 5 / 3)
        self.assertEqual(weights[3], 0)
        self.assertAlmostEqual(weights[4], 2.5)

    def test_unsupported_group_with_zero_censor_survival_has_blank_estimates(self):
        clinical = {"a": Prediction(1, 1, 1, 0.2), "b": Prediction(2, 0, 1, 0.3)}
        row = next(audit({1: {"clinical": clinical}}))
        self.assertEqual(row["censor_survival_at_horizon"], 0)
        self.assertEqual(row["ipcw_supported"], 0)
        for field in ("km_event_risk", "calibration_gap", "brier", "delta_brier"):
            self.assertIsNone(row[field])

    def test_positive_censor_survival_with_followup_ending_before_horizon(self):
        clinical = {"a": Prediction(1, 1, 1, 0.2), "b": Prediction(1, 0, 1, 0.3)}
        row = next(audit({1: {"clinical": clinical}}))
        self.assertEqual(row["censor_survival_at_horizon"], 0.5)
        self.assertEqual(row["ipcw_supported"], 0)
        for field in ("km_event_risk", "calibration_gap", "brier", "delta_brier"):
            self.assertIsNone(row[field])

    def test_ipcw_support_is_possible_without_events(self):
        clinical = {"a": Prediction(1, 0, 1, 0.25),
                    "b": Prediction(HORIZON + 1, 0, 1, 0.25)}
        row = next(audit({1: {"clinical": clinical}}))
        self.assertEqual(row["ipcw_supported"], 1)
        self.assertEqual(row["events_by_horizon"], 0)
        self.assertEqual(row["km_event_risk"], 0)
        self.assertEqual(row["brier"], 0.0625)

    def test_clinical_tertile_boundaries_keep_ties_together(self):
        clinical = {
            patient: Prediction(1, 1, 1, risk)
            for patient, risk in zip("fedcba", (0.1, 0.2, 0.2, 0.5, 0.8, 0.9))
        }
        self.assertEqual(clinical_groups(clinical), {
            "all": list("abcdef"), "low": list("def"), "middle": ["c"], "high": list("ab"),
        })

    def test_clinical_tertiles_round_up_both_ranks(self):
        clinical = {
            patient: Prediction(1, 1, 1, risk)
            for patient, risk in zip("dcba", (0.1, 0.2, 0.3, 0.4))
        }
        self.assertEqual(clinical_groups(clinical), {
            "all": list("abcd"), "low": list("cd"), "middle": ["b"], "high": ["a"],
        })

    def test_verify_reference_rejects_mismatched_or_missing_metrics(self):
        clinical = {"a": Prediction(HORIZON + 1, 0, 1, 0.25)}
        rows = list(audit({1: {"clinical": clinical}}))
        header = "repeat_id,strategy,brier3,clinical_brier3,delta_brier3\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "reference.csv"
            path.write_text(header + "1,clinical,0.0625,0.0625,0\n", encoding="utf-8")
            verify_reference(rows, path)
            for data, error in (
                ("1,clinical,0.0625,0.0625,0.000000000002\n", "differ for repeat 1, strategy clinical"),
                ("", "missing repeat-strategy pairs"),
            ):
                with self.subTest(error=error):
                    path.write_text(header + data, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, error):
                        verify_reference(rows, path)

    def test_rejects_invalid_pairing(self):
        header = "patient_barcode,repeat_id,strategy,fold,os_time,os_event,risk3\n"
        clinical = "a,1,clinical,1,100,1,0.25\n"
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "predictions.csv"
            for model, error in (
                ("b,1,model,1,100,1,0.4\n", "Patient mismatch"),
                ("a,1,model,2,100,1,0.4\n", "Fold mismatch"),
                ("a,1,model,1,101,1,0.4\n", "Outcome mismatch"),
                (clinical, "Duplicate"),
            ):
                with self.subTest(error=error):
                    path.write_text(header + clinical + model, encoding="utf-8")
                    with self.assertRaisesRegex(ValueError, error):
                        read_predictions(path)


if __name__ == "__main__":
    unittest.main()
