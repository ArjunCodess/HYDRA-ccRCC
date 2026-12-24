"""Check the conference tables against the aggregate CSVs and the blinding switch in the sources.

Run from the repository root:
    python -m unittest discover -s analysis/tests -p test_paper_final.py
The compiled PDFs are scanned by analysis/43_review_pdf_audit.py, which needs pypdf.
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
SCRIPT = "analysis/paper_final.py"
OUTPUTS = ("paper/final_macros.tex", "paper/final_table_scorecard.tex", "paper/final_funnel_figure.tex",
           "paper/final_table_cohorts.tex", "paper/final_table_benchmark.tex", "paper/final_table_audit.tex")
CONFERENCE = ("chil2027.tex", "workshop.tex")


def constant(wanted):
    tree = ast.parse((ROOT / SCRIPT).read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", "") == wanted for t in node.targets):
            return ast.literal_eval(node.value)
    raise AssertionError(f"{wanted} not found in paper_final.py")


def stage(work):
    (work / "paper").mkdir()
    (work / "analysis").mkdir()
    (work / "results/tables").mkdir(parents=True)
    shutil.copyfile(ROOT / SCRIPT, work / SCRIPT)
    for name in constant("BLINDED"):
        shutil.copyfile(ROOT / "paper" / name, work / "paper" / name)
    for name in constant("INPUTS"):
        shutil.copyfile(ROOT / "results/tables" / name, work / "results/tables" / name)


def run(work):
    return subprocess.run([sys.executable, SCRIPT], cwd=work, capture_output=True, text=True, timeout=120)


def rows(name):
    with (ROOT / "results/tables" / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def paper(name):
    return (ROOT / "paper" / name).read_text(encoding="utf-8")


class GeneratorTest(unittest.TestCase):
    def test_outputs_are_reproduced_byte_for_byte(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            stage(work)
            result = run(work)
            self.assertEqual(result.returncode, 0, result.stderr)
            for name in OUTPUTS + tuple(f"paper/blind/{n}" for n in constant("BLINDED")):
                saved = (ROOT / name).read_bytes().replace(b"\r\n", b"\n")
                self.assertEqual((work / name).read_bytes(), saved, name)

    def test_scorecard_values_match_the_tables(self):
        text = paper("final_table_scorecard.tex")
        stability = {r["diagnostic"]: r["value"] for r in rows("r4_refit_stability.csv") if r["draws"] == "500"}
        self.assertIn(f"{int(stability['distinct_selected_genes'])} different top genes", text)
        self.assertIn(f"{float(stability['shortlist_jaccard_mean']):.3f}", text)
        reca = next(r for r in rows("r4_external_recaeu_metrics.csv")
                    if r["analysis"] == "primary_pathologic_T" and r["metric"] == "delta_c")
        self.assertIn(f"${float(reca['estimate']):+.4f}$", text)
        for label in ("One selected gene", "Locked score, CPTAC-3", "Locked score, RECA-EU",
                      "project criterion failed", "Random same-size panels"):
            self.assertIn(label, text)

    def test_stops_when_a_limiting_result_changes(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            stage(work)
            path = work / "results/tables/r4_external_recaeu_metrics.csv"
            table = rows("r4_external_recaeu_metrics.csv")
            for row in table:
                if row["analysis"] == "primary_pathologic_T" and row["metric"] == "delta_c":
                    row["lower"] = "0.001"
            with path.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(table[0]), lineterminator="\n")
                writer.writeheader()
                writer.writerows(table)
            result = run(work)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("RECA-EU interval includes zero", result.stderr)


class SourceTest(unittest.TestCase):
    def test_conference_versions_are_blind_by_default(self):
        switch = paper("conf_blind.tex")
        self.assertIn(r"\blindtrue", switch)
        self.assertIn(r"\ifdefined\cameraready\blindfalse\fi", switch)
        self.assertIn(r"\input{conf_blind.tex}", paper("conf_preamble.tex"))
        for name, shared in (("chil2027.tex", "conf_blind.tex"), ("workshop.tex", "conf_preamble.tex")):
            text = paper(name)
            self.assertIn(rf"\input{{{shared}}}", text, name)
            # What a double-blind build typesets: drop every \ifblind ... \else branch used for the camera copy.
            visible = re.sub(r"\\ifblind\\else.*?\\fi\b", "", text, flags=re.S)
            visible = re.sub(r"(\\ifblind\b.*?)\\else\b.*?\\fi\b", r"\1", visible, flags=re.S)
            self.assertIsNone(re.search(r"prakash|arjun|github|https?://|@[\w-]+\.\w+|hydra-ccrcc", visible, re.I), name)

    def test_blinded_inputs_do_not_name_the_procedure(self):
        texts = {name: paper(f"blind/{name}") for name in constant("BLINDED")}
        texts.update({name: paper(name) for name in CONFERENCE + ("supplement.tex",)})
        for name, text in texts.items():
            self.assertNotIn("HYDRA", text.replace(r"\providecommand{\sysname}{HYDRA}", ""), name)

    def test_quoted_results_come_from_macros(self):
        """No estimate with three or more decimals is typed by hand into a conference version."""
        for name in CONFERENCE:
            # 0.025 is a simulated scenario setting, not an estimate.
            text = paper(name).replace("true gain of 0.025", "")
            self.assertIsNone(re.search(r"\d\.\d{3,}", text), name)

    def test_limiting_results_are_stated(self):
        for name in ("main.tex",) + CONFERENCE:
            text = paper(name)
            for macro in (r"\RfourHolmCptac", r"\RfourHolmRefitRidge", r"\RfourRecaDelta", r"\RfourPanelCMean"):
                self.assertIn(macro, text, f"{name}: {macro}")


if __name__ == "__main__":
    unittest.main()
