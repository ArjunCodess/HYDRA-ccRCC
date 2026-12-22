"""Independent checks of the Round 3 selection-aware refit tables.

Recomputes every summary estimator from r3_full_refit_draws.csv with the
standard library and checks the published tables hold no patient identifiers.
Skips when the tables have not been generated.
"""

import csv
import math
import statistics
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"
DRAWS = TABLES / "r3_full_refit_draws.csv"
SUMMARY = TABLES / "r3_full_refit_summary.csv"
ARMS = TABLES / "r3_full_refit_arms.csv"
SELECTION = TABLES / "r3_full_refit_selection.csv"
PLANNED = 60
MIN_VALID = 0.95


def read(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def num(value):
    return float(value) if value not in ("", "NA", None) else math.nan


def quantile7(values, p):
    ordered = sorted(values)
    h = (len(ordered) - 1) * p
    low = math.floor(h)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (h - low) * (ordered[high] - ordered[low])


def plus632_loss(apparent, oob, gamma):
    oob_capped = min(oob, gamma)
    rate = (oob_capped - apparent) / (gamma - apparent) if oob_capped > apparent and gamma > apparent else 0.0
    weight = 0.632 / (1 - 0.368 * rate)
    return (1 - weight) * apparent + weight * oob_capped


def close(a, b, tol=1e-9):
    if math.isnan(a) and math.isnan(b):
        return True
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


@unittest.skipUnless(DRAWS.exists() and SUMMARY.exists(), "R3 refit tables not generated")
class R3FullRefitTables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.draws = read(DRAWS)
        cls.summary = read(SUMMARY)
        cls.full = [r for r in cls.draws if r["draw"] == "0"][0]
        cls.boot = [r for r in cls.draws if r["draw"] != "0"]

    def test_shape_and_status(self):
        self.assertEqual([int(r["draw"]) for r in self.draws], list(range(PLANNED + 1)))
        self.assertEqual(self.full["status"], "ok")
        self.assertEqual(self.full["oob_n"], "0")
        self.assertEqual(self.full["train_unique"], "517")
        for row in self.boot:
            self.assertIn(row["status"], {"ok", "failed", "brier_unsupported"})
            if row["status"] == "ok":
                self.assertEqual(int(row["train_unique"]) + int(row["oob_n"]), 517)
                self.assertEqual(int(row["train_rows"]), 517)

    def test_no_patient_identifiers(self):
        for path in (DRAWS, SUMMARY, ARMS, SELECTION):
            if path.exists():
                self.assertNotIn("TCGA-", path.read_text(encoding="utf-8"), path.name)

    def test_summary_recomputed(self):
        checked = 0
        for contrast in ("hydra", "ridge"):
            for metric in ("c", "brier3"):
                rows = {r["estimator"]: r for r in self.summary
                        if r["contrast"] == f"{contrast}_minus_clinical" and r["metric"] == metric}
                cols = [f"{s}_{a}_{metric}" for s in ("boot", "orig", "oob") for a in (contrast, "clinical")]
                valid = [r for r in self.boot
                         if r["status"] == "ok" and all(math.isfinite(num(r[c])) for c in cols)]
                if len(valid) / PLANNED < MIN_VALID:
                    self.assertEqual(set(rows), {"not_reported"})
                    continue

                def delta(r, s):
                    return num(r[f"{s}_{contrast}_{metric}"]) - num(r[f"{s}_clinical_{metric}"])

                app = delta(self.full, "orig")
                d_boot = [delta(r, "boot") for r in valid]
                d_orig = [delta(r, "orig") for r in valid]
                d_oob = [delta(r, "oob") for r in valid]
                gaps = [b - o for b, o in zip(d_boot, d_orig)]
                opt = statistics.fmean(gaps)
                q = (quantile7(d_boot, 0.025), quantile7(d_boot, 0.975))
                expected = {
                    "apparent": app,
                    "harrell_optimism_corrected": app - opt,
                    "bootstrap_632": 0.368 * app + 0.632 * statistics.fmean(d_oob),
                    "oob_mean": statistics.fmean(d_oob),
                }
                if metric == "c":
                    def plus(arm):
                        a = num(self.full[f"orig_{arm}_c"])
                        o = statistics.fmean(num(r[f"oob_{arm}_c"]) for r in valid)
                        return 1 - plus632_loss(1 - a, 1 - o, 0.5)
                    expected["bootstrap_632plus"] = plus(contrast) - plus("clinical")
                for name, value in expected.items():
                    self.assertTrue(close(num(rows[name]["estimate"]), value), (contrast, metric, name))
                for name in ("harrell_optimism_corrected", "bootstrap_632", "bootstrap_632plus"):
                    shift = app - num(rows[name]["estimate"])
                    self.assertTrue(close(num(rows[name]["interval_low"]), q[0] - shift))
                    self.assertTrue(close(num(rows[name]["interval_high"]), q[1] - shift))
                    self.assertEqual(rows[name]["interval_type"], "location_shifted_bootstrap_percentile")
                oob = rows["oob_mean"]
                self.assertEqual(oob["interval_type"], "oob_percentile_sensitivity_range_not_ci")
                self.assertTrue(close(num(oob["interval_low"]), quantile7(d_oob, 0.025)))
                self.assertTrue(close(num(oob["interval_high"]), quantile7(d_oob, 0.975)))
                self.assertEqual(int(oob["oob_draws_above_zero"]), sum(d > 0 for d in d_oob))
                self.assertTrue(close(num(rows["harrell_optimism_corrected"]["monte_carlo_se"]),
                                      statistics.stdev(gaps) / math.sqrt(len(gaps))))
                for r in rows.values():
                    self.assertEqual(int(r["valid_draws"]), len(valid))
                    self.assertEqual(r["role"], "primary" if (contrast, metric) == ("hydra", "c") else "secondary")
                checked += 1
        self.assertGreater(checked, 0)

    @unittest.skipUnless(SELECTION.exists(), "selection table not generated")
    def test_selection_counts(self):
        selection = read(SELECTION)
        ok = [r for r in self.boot if r["status"] == "ok"]
        self.assertEqual(sum(int(r["draws_selected"]) for r in selection), len(ok))
        self.assertEqual(sum(r["selected_in_full_cohort_fit"] == "TRUE" for r in selection), 1)
        full_gene = self.full["hydra_gene"] or "none"
        flagged = [r["hydra_gene"] for r in selection if r["selected_in_full_cohort_fit"] == "TRUE"]
        self.assertEqual(flagged, [full_gene if full_gene != "NA" else "none"])


if __name__ == "__main__":
    unittest.main()
