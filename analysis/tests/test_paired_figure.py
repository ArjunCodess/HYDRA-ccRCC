"""Check the committed paired audit figure and the stored bootstrap bounds it draws."""
import csv
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import defaultdict
from pathlib import Path
from statistics import quantiles

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"
INPUTS = ("analysis/paired_figure.py", "results/tables/within_fold.csv", "results/tables/risk_audit.csv",
          "results/tables/nested_benchmark_summary.csv")
OUTPUTS = ("paper/paired_macros.tex", "paper/paired_audit.tex")
STRATEGIES = {"hydra", "survival_only", "de_only", "matched_control", "ridge_eligible"}


def read(name):
    with (TABLES / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


class PairedFigureTest(unittest.TestCase):
    def test_regeneration_matches_committed_tex(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            (work / "paper").mkdir()
            for name in INPUTS:
                (work / name).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(ROOT / name, work / name)
            result = subprocess.run([sys.executable, "analysis/paired_figure.py"], cwd=work,
                                    capture_output=True, text=True, timeout=120)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for output in OUTPUTS:
                with self.subTest(output=output):
                    # Text mode reads CRLF and LF checkouts alike.
                    self.assertEqual((work / output).read_text(encoding="utf-8"),
                                     (ROOT / output).read_text(encoding="utf-8"))

    def test_stored_brier_bounds_match_patient_bootstrap_draws(self):
        draws = defaultdict(dict)
        rows = read("nested_benchmark_patient_bootstrap.csv")
        for row in rows:
            draws[row["strategy"]][int(row["draw"])] = float(row["delta_brier3"])
        self.assertEqual(draws.keys(), STRATEGIES)
        self.assertEqual(len(rows), 1000 * len(STRATEGIES))
        summary = {row["strategy"]: row for row in read("nested_benchmark_summary.csv")}
        for strategy, values in draws.items():
            with self.subTest(strategy=strategy):
                self.assertEqual(values.keys(), set(range(1, 1001)))
                # The inclusive method is R's default type 7, and 40 groups cut at 2.5% and 97.5%.
                cuts = quantiles(values.values(), n=40, method="inclusive")
                for field, expected in (("patient_bootstrap_brier_ci_low", cuts[0]),
                                        ("patient_bootstrap_brier_ci_high", cuts[-1])):
                    self.assertAlmostEqual(float(summary[strategy][field]), expected, delta=1e-12)


if __name__ == "__main__":
    unittest.main()
