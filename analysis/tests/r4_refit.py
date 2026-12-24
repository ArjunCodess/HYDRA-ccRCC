"""Independent check of the WP4 aggregate tables, without R or raw inputs.

    python analysis/tests/r4_refit.py

Recomputes every estimate, interval, validity count, fallback frequency,
selection frequency and entropy from r4_refit_draws.csv, and checks the
prefix and rerun comparison tables.
"""

from __future__ import annotations

import csv
import math
import os
import statistics
import unittest
from collections import Counter
from pathlib import Path

TABLES = Path(os.environ.get("R4_REFIT_TABLES") or Path(__file__).resolve().parents[2] / "results" / "tables")
CONVERGENCE = (60, 100, 250, 500)
Row = dict[str, str]


def read(name: str) -> list[Row]:
    with open(TABLES / name, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def number(row: Row, column: str) -> float:
    value = row[column]
    return math.nan if value in ("", "NA") else float(value)


def quantile(values: list[float], p: float) -> float:
    """R's type 7 quantile."""
    ordered = sorted(values)
    position = (len(ordered) - 1) * p
    low = math.floor(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (position - low) * (ordered[high] - ordered[low])


def loss_632plus(apparent: float, oob: float, gamma: float) -> float:
    capped = min(oob, gamma)
    rate = (capped - apparent) / (gamma - apparent) if capped > apparent and gamma > apparent else 0.0
    weight = 0.632 / (1 - 0.368 * rate)
    return (1 - weight) * apparent + weight * capped


class R4RefitTables(unittest.TestCase):
    draws: list[Row]
    full: Row
    boot: list[Row]

    @classmethod
    def setUpClass(cls) -> None:
        if not (TABLES / "r4_refit_draws.csv").exists():
            raise unittest.SkipTest("r4_refit tables are not present")
        cls.draws = read("r4_refit_draws.csv")
        cls.full = next(row for row in cls.draws if row["draw"] == "0")
        cls.boot = [row for row in cls.draws if row["draw"] != "0"]

    def valid(self, k: int, arm: str, metric: str) -> list[Row]:
        needed = [f"{s}_{a}_{metric}" for s in ("boot", "orig", "oob") for a in (arm, "clinical")]
        return [
            row for row in self.boot
            if int(row["draw"]) <= k and row["status"] == "ok"
            and all(not math.isnan(number(row, column)) for column in needed)
        ]

    def test_all_draws_present_once(self) -> None:
        self.assertEqual(sorted(int(row["draw"]) for row in self.draws), list(range(501)))
        self.assertEqual(len({row["rng_stream"] for row in self.draws}), 501)

    def test_estimates_intervals_and_errors(self) -> None:
        table = read("r4_refit_convergence.csv")
        final = read("r4_refit_summary.csv")
        self.assertEqual(final, [row for row in table if row["draws"] == "500"])
        for k in CONVERGENCE:
            for arm in ("hydra", "ridge"):
                for metric in ("c", "brier3"):
                    with self.subTest(draws=k, arm=arm, metric=metric):
                        self.check_contrast(table, k, arm, metric)

    def check_contrast(self, table: list[Row], k: int, arm: str, metric: str) -> None:
        rows = {
            row["estimator"]: row for row in table
            if row["draws"] == str(k) and row["contrast"] == f"{arm}_minus_clinical" and row["metric"] == metric
        }
        valid = self.valid(k, arm, metric)
        if len(valid) / k < 0.95:
            self.assertEqual(list(rows), ["not_reported"])
            return

        def delta(row: Row, name: str) -> float:
            return number(row, f"{name}_{arm}_{metric}") - number(row, f"{name}_clinical_{metric}")

        apparent = delta(self.full, "orig")
        d_boot = [delta(row, "boot") for row in valid]
        d_oob = [delta(row, "oob") for row in valid]
        optimism = [delta(row, "boot") - delta(row, "orig") for row in valid]
        expected = {
            "apparent": apparent,
            "harrell_optimism_corrected": apparent - statistics.fmean(optimism),
            "bootstrap_632": 0.368 * apparent + 0.632 * statistics.fmean(d_oob),
            "oob_mean": statistics.fmean(d_oob),
        }
        if metric == "c":  # the Brier no-information value needs the full-fit predictions
            def plus(a: str) -> float:
                oob = statistics.fmean(number(row, f"oob_{a}_c") for row in valid)
                return 1 - loss_632plus(1 - number(self.full, f"orig_{a}_c"), 1 - oob, 0.5)

            expected["bootstrap_632plus"] = plus(arm) - plus("clinical")
        for estimator, value in expected.items():
            self.assertAlmostEqual(number(rows[estimator], "estimate"), value, places=9)
            self.assertEqual(int(rows[estimator]["valid_draws"]), len(valid))
        low, high = quantile(d_boot, 0.025), quantile(d_boot, 0.975)
        for estimator in ("harrell_optimism_corrected", "bootstrap_632", "bootstrap_632plus"):
            shift = apparent - number(rows[estimator], "estimate")
            self.assertAlmostEqual(number(rows[estimator], "interval_low"), low - shift, places=9)
            self.assertAlmostEqual(number(rows[estimator], "interval_high"), high - shift, places=9)
        self.assertAlmostEqual(number(rows["oob_mean"], "interval_low"), quantile(d_oob, 0.025), places=9)
        self.assertAlmostEqual(number(rows["oob_mean"], "interval_high"), quantile(d_oob, 0.975), places=9)
        self.assertEqual(rows["oob_mean"]["interval_type"], "oob_percentile_sensitivity_range_not_ci")
        root = math.sqrt(len(valid))
        self.assertAlmostEqual(number(rows["oob_mean"], "estimate_mc_se"), statistics.stdev(d_oob) / root, places=9)
        self.assertAlmostEqual(number(rows["harrell_optimism_corrected"], "estimate_mc_se"),
                               statistics.stdev(optimism) / root, places=9)

    def test_stability_and_selection(self) -> None:
        stability = read("r4_refit_stability.csv")
        selection = read("r4_refit_selection.csv")
        for k in CONVERGENCE:
            fitted = [row for row in self.boot if int(row["draw"]) <= k and row["status"] != "failed"]
            values = {row["diagnostic"]: row for row in stability if row["draws"] == str(k)}
            genes = ["none" if row["hydra_gene"] in ("", "NA") else row["hydra_gene"] for row in fitted]
            counts = Counter(genes)
            entropy = -sum(n / len(genes) * math.log2(n / len(genes)) for n in counts.values())
            fallback = statistics.fmean(row["hydra_fallback"] == "TRUE" for row in fitted)
            with self.subTest(draws=k):
                self.assertAlmostEqual(number(values["selection_entropy_bits"], "value"), entropy, places=9)
                self.assertAlmostEqual(number(values["fallback_frequency"], "value"), fallback, places=9)
                self.assertEqual(number(values["distinct_selected_genes"], "value"),
                                 len(counts) - ("none" in counts))
                for row in selection:
                    self.assertAlmostEqual(number(row, f"selection_frequency_{k}"),
                                           counts[row["gene_id"]] / len(fitted), places=9)
                # Each draw's shortlist size is the number of genes it includes.
                included = sum(number(row, f"inclusion_probability_{k}") for row in selection)
                total = sum(int(row["hydra_n_pass"]) for row in fitted) / len(fitted)
                self.assertAlmostEqual(included, total, places=6)  # the table lists every gene ever included
                self.assertAlmostEqual(number(values["shortlist_size_mean"], "value"), total, places=9)

    def test_validity_table(self) -> None:
        for row in read("r4_refit_validity.csv"):
            arm = row["contrast"].split("_")[0]
            k = int(row["draws"])
            self.assertEqual(int(row["valid"]), len(self.valid(k, arm, row["metric"])))
            self.assertEqual(row["meets_min_valid"] == "TRUE", int(row["valid"]) / k >= 0.95)

    def test_prefix_and_rerun(self) -> None:
        prefix = read("r4_refit_prefix_check.csv")
        self.assertEqual([int(row["draw"]) for row in prefix], list(range(61)))
        rerun = read("r4_refit_rerun_check.csv")
        self.assertEqual(len({row["draw"] for row in rerun}), 20)
        for row in prefix + rerun:
            for column in ("metrics_max_abs_diff", "lp_max_abs_diff", "risk3_max_abs_diff"):
                self.assertLessEqual(number(row, column), 1e-8)
            self.assertEqual(row["non_numeric_fields_identical"], "TRUE")
            self.assertEqual(row["bootstrap_rows_identical"], "TRUE")
        for row in read("r4_refit_prefix_tables.csv"):
            self.assertEqual(row["values_within_tolerance"], "TRUE")

    def test_fault_affected_draws(self) -> None:
        if not (TABLES / "r4_refit_fault_check.csv").exists():
            self.skipTest("no machine fault was checked")
        for row in read("r4_refit_fault_check.csv"):
            with self.subTest(draw=row["draw"]):
                for column in ("metrics_max_abs_diff", "lp_max_abs_diff", "risk3_max_abs_diff"):
                    self.assertLessEqual(number(row, column), 1e-8)
                for column in ("non_numeric_fields_identical", "bootstrap_rows_identical",
                               "gene_sets_identical"):
                    self.assertEqual(row[column], "TRUE")
                self.assertGreater(int(row["logged_runtime_faults"]) + int(row["worker_crashes"]), 0)


if __name__ == "__main__":
    unittest.main()
