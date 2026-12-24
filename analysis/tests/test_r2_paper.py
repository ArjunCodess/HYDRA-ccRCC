"""Check the Round 2 paper macros and tables against the saved TeX and the aggregate CSVs.

Run from the repository root:
    python -m unittest discover -s analysis/tests -p test_r2_paper.py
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
SCRIPT = "analysis/r2_paper.py"
INPUTS = (
    "r2_refit_summary.csv",
    "r2_refit_draws.csv",
    "r2_transfer_metrics.csv",
    "r2_transfer_cohort_flow.csv",
    "r2_transfer_coefficients.csv",
    "r2_transfer_mapping.csv",
    "r2_decision_curve.csv",
)
OUTPUTS = ("paper/r2_macros.tex", "paper/r2_results.tex")


def read(name, root=ROOT):
    with (root / "results/tables" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def macros(path=ROOT / "paper/r2_macros.tex"):
    return dict(re.findall(r"\\newcommand\{\\Rtwo(\w+)\}\{(.*)\}", path.read_text(encoding="utf-8")))


def number(text):
    return float(text.strip("$").replace(",", "").replace(r"\%", ""))


def stage(work):
    (work / "paper").mkdir()
    (work / "analysis").mkdir()
    shutil.copyfile(ROOT / SCRIPT, work / SCRIPT)
    (work / "results/tables").mkdir(parents=True)
    for name in INPUTS:
        shutil.copyfile(ROOT / "results/tables" / name, work / "results/tables" / name)


def run(work):
    return subprocess.run([sys.executable, SCRIPT], cwd=work, capture_output=True, text=True, timeout=120)


def formatters():
    """Load the number formatters from the generator without running its module body."""
    tree = ast.parse((ROOT / SCRIPT).read_text(encoding="utf-8"))
    wanted = [node for node in tree.body if isinstance(node, ast.FunctionDef)
              and node.name in {"signed", "plain", "interval"}]
    namespace = {"math": math}
    exec(compile(ast.Module(body=wanted, type_ignores=[]), SCRIPT, "exec"), namespace)
    return namespace


class R2PaperTest(unittest.TestCase):
    def test_regeneration_matches_saved_tex_byte_for_byte(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            stage(work)
            first = run(work)
            self.assertEqual(first.returncode, 0, first.stdout + first.stderr)
            produced = {name: (work / name).read_bytes() for name in OUTPUTS}
            second = run(work)
            self.assertEqual(second.returncode, 0, second.stdout + second.stderr)
            for name in OUTPUTS:
                with self.subTest(output=name):
                    self.assertEqual((work / name).read_bytes(), produced[name], "not deterministic")
                    self.assertNotIn(b"\r\n", produced[name])
                    # Text mode reads CRLF and LF checkouts alike.
                    self.assertEqual(produced[name].decode("utf-8"),
                                     (ROOT / name).read_text(encoding="utf-8"))

    def test_quoted_values_match_aggregate_tables(self):
        values = macros()
        summary = {row["metric"]: row for row in read("r2_refit_summary.csv")}
        for macro, metric, field in (("RefitDeltaC", "delta_c", "mean"),
                                     ("RefitDeltaCLow", "delta_c", "percentile_2_5"),
                                     ("RefitDeltaCHigh", "delta_c", "percentile_97_5"),
                                     ("RefitBrierLow", "delta_brier3", "percentile_2_5"),
                                     ("RefitBrierHigh", "delta_brier3", "percentile_97_5")):
            with self.subTest(macro=macro):
                self.assertAlmostEqual(number(values[macro]), float(summary[metric][field]), delta=5e-5)
        self.assertEqual(values["RefitValid"], summary["delta_c"]["valid_draws"])
        self.assertEqual(values["RefitPlanned"], summary["delta_c"]["planned_draws"])
        self.assertEqual(values["RefitDeltaCAbove"], summary["delta_c"]["draws_above_zero"])
        self.assertEqual((values["RefitValid"], values["RefitFailed"], values["RefitDeltaCAbove"]),
                         ("249", "1", "222"))
        metrics = {(row["cohort"], row["metric"]): row for row in read("r2_transfer_metrics.csv")}
        for prefix, cohort in (("Gse", "GSE29609"), ("Em", "E-MTAB-1980")):
            row = metrics[cohort, "delta_c"]
            for suffix, field in (("", "estimate"), ("Low", "lower"), ("High", "upper")):
                with self.subTest(cohort=cohort, field=field):
                    self.assertAlmostEqual(number(values[f"Transfer{prefix}Delta{suffix}"]), float(row[field]),
                                           delta=5e-5)
            self.assertEqual(values[f"Transfer{prefix}N"], row["n"])
            self.assertEqual(values[f"Transfer{prefix}Deaths"], row["events"])
        self.assertEqual((values["TransferTcgaN"], values["RefitPatients"]), ("520", "517"))
        curve = {(float(row["threshold"]), row["strategy"]): row for row in read("r2_decision_curve.csv")
                 if row["weight_cap"] == "none"}
        excluding = [key for key, row in curve.items()
                     if key[1] not in {"clinical", "treat_all", "treat_none"}
                     and (float(row["delta_ci_low"]) > 0 or float(row["delta_ci_high"]) < 0)]
        self.assertEqual(values["DcaExcludeZero"], str(len(excluding)))
        self.assertEqual((values["DcaExcludeZero"], values["DcaContrasts"]), ("4", "30"))
        for prefix, name in (("Hydra", "hydra"), ("Ridge", "ridge_eligible")):
            with self.subTest(strategy=name):
                self.assertAlmostEqual(number(values[f"Dca{prefix}Fifteen"]),
                                       float(curve[0.15, name]["delta_net_benefit"]), delta=5e-5)

    def test_every_round2_macro_used_in_the_paper_is_defined(self):
        text = "".join((ROOT / "paper" / name).read_text(encoding="utf-8")
                       for name in ("main.tex", "supplement.tex"))
        used = set(re.findall(r"\\Rtwo(\w+)", text))
        self.assertTrue(used, "The paper quotes no Round 2 values")
        self.assertLessEqual(used, set(macros()))
        self.assertIn(r"\input{r2_macros.tex}", text)
        self.assertIn(r"\paperinput{r2_results.tex}", text)
        self.assertIn(r"\paperinput{r2_curve_figure.tex}", text)
        self.assertIn(r"\ref{fig:r2-decision-curve}", text)

    def test_tiny_nonzero_values_keep_their_sign_without_printing_a_signed_zero(self):
        fmt = formatters()
        self.assertEqual(fmt["signed"](-1.186039e-05), "$-0.000012$")
        self.assertEqual(fmt["signed"](3.0e-06), "$+0.0000030$")
        self.assertEqual(fmt["signed"](-4.9e-05), "$-0.000049$")
        self.assertEqual(fmt["signed"](0.0), "$0.0000$")
        self.assertEqual(fmt["signed"](-0.0), "$0.0000$")
        self.assertEqual(fmt["signed"](0.0022), "$+0.0022$")
        self.assertEqual(fmt["signed"](-0.0049), "$-0.0049$")
        self.assertEqual(fmt["interval"](-1.186039e-05, 0.00492946168), "[$-0.000012$, $+0.0049$]")
        for row in read("r2_decision_curve.csv"):
            for field in ("delta_net_benefit", "delta_ci_low", "delta_ci_high"):
                value = float(row[field])
                printed = fmt["signed"](value)
                self.assertNotRegex(printed, r"[+-]0\.0+\$")
                if value != 0:
                    self.assertEqual(printed[1] == "-", value < 0)

    def test_saved_tables_print_no_signed_zero(self):
        text = (ROOT / "paper/r2_results.tex").read_text(encoding="utf-8")
        self.assertNotRegex(text, r"[+\-\u2212]0\.0+(?!\d)")
        self.assertIn("[$-0.000012$, $+0.0049$]", text)

    def test_changed_result_stops_generation(self):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            stage(work)
            path = work / "results/tables/r2_transfer_metrics.csv"
            rows = read("r2_transfer_metrics.csv", work)
            for row in rows:
                if row["cohort"] == "GSE29609" and row["metric"] == "delta_c":
                    row["upper"] = "0.01"  # The stress-test interval would now span zero.
            with path.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
            result = run(work)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("GSE29609 interval lies below zero", result.stdout + result.stderr)
            self.assertFalse((work / "paper/r2_macros.tex").exists())


if __name__ == "__main__":
    unittest.main()
