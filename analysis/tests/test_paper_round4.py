"""Check the Round 4 paper macros, tables and figure against the saved TeX and the aggregate CSVs.

Run from the repository root:
    python -m unittest discover -s analysis/tests -p test_paper_round4.py
"""
import ast
import csv
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = "analysis/paper_round4.py"
OUTPUTS = (
    "paper/r4_macros.tex",
    "paper/r4_table_estimands.tex",
    "paper/r4_table_specificity.tex",
    "paper/r4_transfer_figure.tex",
    "paper/r4_results.tex",
)


def inputs():
    """Read the generator's INPUTS tuple without running its module body."""
    tree = ast.parse((ROOT / SCRIPT).read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "INPUTS" for t in node.targets):
            return ast.literal_eval(node.value)
    raise AssertionError("INPUTS not found in paper_round4.py")


def read(name):
    with (ROOT / "results/tables" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def macros():
    text = (ROOT / "paper/r4_macros.tex").read_text(encoding="utf-8")
    return dict(re.findall(r"\\newcommand\{\\Rfour(\w+)\}\{(.*)\}", text))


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


def change(work, name, match, column, value):
    path = work / "results/tables" / name
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    hits = [row for row in rows if all(row[k] == v for k, v in match.items())]
    assert len(hits) == 1, (name, match, len(hits))
    hits[0][column] = value
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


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

    def assert_stops(self, name, match, column, value):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            stage(work)
            change(work, name, match, column, value)
            result = run(work)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("no longer support", result.stdout + result.stderr)
            self.assertFalse((work / "paper/r4_macros.tex").exists())

    def test_stops_if_a_hydra_interval_excludes_zero(self):
        self.assert_stops("r4_refit_summary.csv",
                          {"contrast": "hydra_minus_clinical", "metric": "c", "estimator": "harrell_optimism_corrected"},
                          "interval_low", "0.001")

    def test_stops_if_a_matched_list_is_beaten(self):
        self.assert_stops("r4_nulls_reference_summary.csv",
                          {"list": "hydra22", "pool": "reproducible_deg", "scheme": "matched", "cell": "E-MTAB-1980",
                           "metric": "nominal_support"}, "p_upper", "0.01")

    def test_stops_if_the_cptac_contrast_survives_holm(self):
        self.assert_stops("r4_inference_inventory.csv", {"id": "r3_external:CPTAC-3|as_deposited|H0:delta_c"},
                          "holm_p", "0.01")


class ValueTest(unittest.TestCase):
    def setUp(self):
        self.m = macros()

    def test_refit_values_match_the_summary(self):
        for row in read("r4_refit_summary.csv"):
            if row["metric"] == "c" and row["estimator"] == "harrell_optimism_corrected":
                key = "RefitHydraHarrell" if row["contrast"].startswith("hydra") else "RefitRidgeHarrell"
                self.assertAlmostEqual(number(self.m[key]), float(row["estimate"]), places=4)

    def test_holm_counts_match_the_inventory(self):
        rows = [r for r in read("r4_inference_inventory.csv") if r["family"] == "external14"]
        self.assertEqual(int(self.m["HolmExternalCells"]), len(rows))
        self.assertEqual(int(self.m["HolmExternalSurvive"]), sum(float(r["holm_p"]) < 0.05 for r in rows))

    def test_every_used_macro_is_defined(self):
        names = ("main.tex", "supplement.tex", "r4_results.tex", "r4_table_estimands.tex",
                 "r4_table_specificity.tex", "r4_transfer_figure.tex")
        used = set(re.findall(r"\\Rfour(\w+)", "".join((ROOT / "paper" / n).read_text(encoding="utf-8") for n in names)))
        self.assertTrue(used)
        self.assertEqual(used - set(self.m), set())

    def test_referenced_figures_exist(self):
        text = "".join((ROOT / "paper" / n).read_text(encoding="utf-8") for n in ("main.tex", "supplement.tex"))
        for name in re.findall(r"\.\./results/figures/(r4_\w+\.png)", text):
            self.assertTrue((ROOT / "results/figures" / name).is_file(), name)


if __name__ == "__main__":
    unittest.main()
