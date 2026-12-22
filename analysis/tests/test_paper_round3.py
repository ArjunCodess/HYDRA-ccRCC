"""Check the Round 3 paper macros, tables and figure against the saved TeX and the aggregate CSVs.

Run from the repository root:
    python -m unittest discover -s analysis/tests -p test_paper_round3.py
"""
import ast
import csv
import math
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = "analysis/paper_round3.py"
OUTPUTS = (
    "paper/r3_macros.tex",
    "paper/r3_table_estimands.tex",
    "paper/r3_table_baselines.tex",
    "paper/r3_table_orientation.tex",
    "paper/r3_results.tex",
    "paper/r3_transfer_figure.tex",
    "results/tables/gse29609_orientation_views.csv",
)


def inputs():
    """Read the generator's INPUTS tuple without running its module body."""
    tree = ast.parse((ROOT / SCRIPT).read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "INPUTS" for t in node.targets):
            return ast.literal_eval(node.value)
    raise AssertionError("INPUTS not found in paper_round3.py")


def read(name, root=ROOT):
    with (root / "results/tables" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def macros(path=ROOT / "paper/r3_macros.tex"):
    return dict(re.findall(r"\\newcommand\{\\Rthree(\w+)\}\{(.*)\}", path.read_text(encoding="utf-8")))


def number(text):
    return float(text.strip("$").replace(",", "").replace(r"\%", ""))


def stage(work):
    (work / "paper").mkdir()
    (work / "analysis").mkdir()
    (work / "results/tables").mkdir(parents=True)
    shutil.copyfile(ROOT / SCRIPT, work / SCRIPT)
    for name in inputs():
        shutil.copyfile(ROOT / "results/tables" / name, work / "results/tables" / name)


def run(work):
    return subprocess.run([sys.executable, SCRIPT], cwd=work, capture_output=True, text=True, timeout=120)


class RegenerationTest(unittest.TestCase):
    def test_outputs_are_reproduced_byte_for_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            stage(work)
            result = run(work)
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            for name in OUTPUTS:
                self.assertEqual((work / name).read_bytes(), (ROOT / name).read_bytes(), name)
                self.assertNotIn(b"\r\n", (work / name).read_bytes(), name)

    def test_wording_guard_stops_on_changed_data(self):
        # A CPTAC-3 interval that reaches zero must stop the run: the text says it lies above zero.
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            stage(work)
            path = work / "results/tables/r3_external_metrics.csv"
            with path.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            fields = list(rows[0])
            for row in rows:
                if row["cell"] == "CPTAC-3|as_deposited|H0" and row["metric"] == "delta_c":
                    row["lower"] = "-0.001"
            with path.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            result = run(work)
            self.assertNotEqual(result.returncode, 0)
            self.assertFalse((work / "paper/r3_macros.tex").exists())


class ValueTest(unittest.TestCase):
    def setUp(self):
        self.m = macros()

    def test_cptac_delta_matches_metrics(self):
        row = [r for r in read("r3_external_metrics.csv")
               if r["cell"] == "CPTAC-3|as_deposited|H0" and r["metric"] == "delta_c"]
        self.assertEqual(len(row), 1)
        for key, column in (("CptacDelta", "estimate"), ("CptacDeltaLow", "lower"), ("CptacDeltaHigh", "upper")):
            self.assertAlmostEqual(number(self.m[key]), float(row[0][column]), places=4)

    def test_orientation_views_negate_the_deposited_fits(self):
        deposited = {r["symbol"]: r for r in read("external_survival_gse29609.csv")}
        views = read("gse29609_orientation_views.csv")
        self.assertEqual({r["symbol"] for r in views}, set(deposited))
        for row in views:
            source = deposited[row["symbol"]]
            if source["external_present"] != "TRUE":
                continue
            self.assertAlmostEqual(float(row["sign_reversed_log_hr"]), -float(source["external_log_hr"]), places=12)
            self.assertAlmostEqual(float(row["p_value"]), float(source["external_p_value"]), places=12)
            self.assertAlmostEqual(float(row["fdr"]), float(source["external_fdr"]), places=12)
            # The reversed hazard-ratio interval is the reciprocal of the deposited one.
            self.assertAlmostEqual(float(row["sign_reversed_hr_ci_low"]),
                                   1 / float(source["external_hr_ci_high"]), places=9)

    def test_direction_counts_match_views(self):
        views = [r for r in read("gse29609_orientation_views.csv") if r["external_present"] == "TRUE"]
        self.assertEqual(int(self.m["GseMappedAll"]), len(views))
        self.assertEqual(int(self.m["GseDepSame"]), sum(r["deposited_same_direction"] == "TRUE" for r in views))
        self.assertEqual(int(self.m["GseCorSame"]), sum(r["sign_reversed_same_direction"] == "TRUE" for r in views))
        self.assertEqual(int(self.m["GseDepSame"]) + int(self.m["GseCorSame"]), len(views))

    def test_every_used_macro_is_defined(self):
        text = "".join((ROOT / "paper" / name).read_text(encoding="utf-8")
                       for name in ("main.tex", "supplement.tex", "r3_results.tex", "r3_transfer_figure.tex",
                                    "r3_table_estimands.tex", "r3_table_baselines.tex", "r3_table_orientation.tex"))
        used = set(re.findall(r"\\Rthree(\w+)", text))
        self.assertTrue(used)
        self.assertEqual(used - set(self.m), set())

    def test_numbers_are_finite(self):
        for key, value in self.m.items():
            if re.fullmatch(r"\$?[+-]?[0-9.,]+\$?", value):
                self.assertTrue(math.isfinite(number(value)), key)


if __name__ == "__main__":
    unittest.main()
