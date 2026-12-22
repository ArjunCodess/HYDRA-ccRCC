"""Offline checks of the Round 3 aggregate tables in results/tables/r3_*.csv.

Standard library only. The tests pin each table's header and (LF-normalized) SHA-256, check that
no patient-level identifier was published, and recompute the relationships that follow from the
tables themselves: the orientation decision rule of docs/R3_EXTERNAL.md section 1.7, the paired
concordance differences, the baseline summaries from the per-repeat metrics, and the flow counts.
They do not rerun any R fit. When a table is regenerated on purpose, update its entry in
TABLE_SHA256 (and SCHEMAS if columns changed) in the same change; the failure message prints the
new digest.
"""
import csv
import hashlib
import math
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLES = ROOT / "results" / "tables"

SCHEMAS = {
    "r3_baselines_availability.csv": (
        "field", "needed_by", "source_column", "status", "n_patients", "n_available",
        "n_missing", "detail", "columns_matching_search",
    ),
    "r3_baselines_consistency.csv": (
        "check", "value",
    ),
    "r3_baselines_fold_audit.csv": (
        "layer", "model_id", "repeat_id", "fold", "n_train", "n_test", "train_deaths",
        "status", "reason", "lambda", "inner_c", "max_kkt", "genes_retained",
    ),
    "r3_baselines_models.csv": (
        "model_id", "label", "terms", "kind", "published_score_reproduced", "note",
    ),
    "r3_baselines_paired.csv": (
        "comparison", "comparator", "reference", "reference_c", "comparator_c", "delta_c",
        "delta_c_ci_low", "delta_c_ci_high", "repeats_delta_c_above_zero", "repeats",
        "delta_c_within_fold_sensitivity", "reference_brier3", "comparator_brier3",
        "delta_brier3", "delta_brier3_ci_low", "delta_brier3_ci_high", "bootstrap_draws",
    ),
    "r3_baselines_provenance.csv": (
        "key", "value",
    ),
    "r3_baselines_published_scores.csv": (
        "score", "components_needed", "citation", "point_table_verified", "status",
    ),
    "r3_baselines_repeat_metrics.csv": (
        "repeat_id", "arm", "c", "brier3", "calibration_slope", "c_within_fold",
    ),
    "r3_baselines_summary.csv": (
        "arm", "label", "repeats", "mean_c", "c_ci_low", "c_ci_high", "mean_brier3",
        "brier3_ci_low", "brier3_ci_high", "mean_calibration_slope", "mean_c_within_fold",
    ),
    "r3_external_cptac3_flow.csv": (
        "n_cohort_cases_pdc", "n_primary_tumor_files", "n_patients_with_expression",
        "n_selected", "n_workflow_versions", "n_genes", "n_universe_symbols_covered",
        "n_tcga_patient_overlap",
    ),
    "r3_external_dartmouth_flow.csv": (
        "n_tumor_samples", "n_genes", "n_universe_symbols_covered", "n_panel_genes_covered",
    ),
    "r3_external_flow.csv": (
        "cell", "cohort", "orientation", "variant", "analysis_label", "n_covariate_rows",
        "n_with_expression", "n_valid_rank_vector", "n_unsupported_covariates", "n_scored",
        "score_md5", "n_valid_outcome_rows", "n_paired", "n_events_paired",
    ),
    "r3_external_gse29609_channels.csv": (
        "item", "value",
    ),
    "r3_external_harmonization_diagnostics.csv": (
        "cell", "cohort", "orientation", "variant", "n_samples", "n_panel_genes",
        "n_panel_constant", "mean_abs_feature_mean", "mean_abs_sd_minus_one",
        "panel_correlation_agreement", "n_panel_present",
    ),
    "r3_external_metrics.csv": (
        "cell", "cohort", "orientation", "variant", "analysis_label",
        "orientation_rule_status", "n", "events", "metric", "estimate", "lower", "upper",
        "comparable_pairs", "draws", "valid_draws", "seed", "r2_delta_c",
    ),
    "r3_external_orientation.csv": (
        "item", "detail", "estimate", "lower", "upper", "n", "valid_draws",
    ),
    "r3_external_r2_replication_check.csv": (
        "cohort", "n_old", "n_new", "max_abs_diff_clinical", "max_abs_diff_augmented",
    ),
    "r3_external_search_log.csv": (
        "accession", "source", "title", "n_samples", "data_type", "platform",
        "has_survival_like_field", "has_grade_field", "has_stage_field", "has_age_field",
        "previously_used_in_repo", "decision", "reason", "checked_utc_date",
    ),
    "r3_external_variants.csv": (
        "variant", "definition", "uses_other_patients_in_cohort",
        "n_variants_evaluated_against_outcomes_per_array_cohort",
        "gse29609_orientations_evaluated",
    ),
    "r3_full_refit_arms.csv": (
        "arm", "metric", "apparent", "mean_boot", "mean_orig", "mean_oob", "valid_draws",
    ),
    "r3_full_refit_draws.csv": (
        "draw", "status", "reason", "rng_stream", "train_rows", "train_unique",
        "train_unique_events", "oob_n", "oob_events", "oob_events_by_horizon",
        "oob_censor_survival", "oob_max_weight", "ipcw_supported", "n_tumor_columns",
        "n_normals", "train_universe", "repro_degs", "replacement_fallback", "hydra_gene",
        "hydra_n_pass", "hydra_fallback", "ridge_genes", "ridge_lambda", "ridge_reason",
        "boot_pairs", "boot_clinical_c", "boot_hydra_c", "boot_ridge_c",
        "boot_clinical_brier3", "boot_hydra_brier3", "boot_ridge_brier3", "orig_pairs",
        "orig_clinical_c", "orig_hydra_c", "orig_ridge_c", "orig_clinical_brier3",
        "orig_hydra_brier3", "orig_ridge_brier3", "oob_pairs", "oob_clinical_c", "oob_hydra_c",
        "oob_ridge_c", "oob_clinical_brier3", "oob_hydra_brier3", "oob_ridge_brier3",
    ),
    "r3_full_refit_selection.csv": (
        "hydra_gene", "symbol", "draws_selected", "valid_draws", "selected_in_full_cohort_fit",
    ),
    "r3_full_refit_summary.csv": (
        "contrast", "metric", "estimator", "estimate", "interval_low", "interval_high",
        "interval_type", "monte_carlo_se", "optimism", "valid_draws", "oob_draws_above_zero",
        "oob_median", "planned_draws", "role", "seed", "spec_version",
    ),
}

# SHA-256 of each table after CRLF -> LF normalization (see the module docstring).
TABLE_SHA256 = {
    "r3_baselines_availability.csv":
        "3d2db65e45a12a51c50abb0d1f135049104161c5f67de2cf0c54c9dbc541e573",
    "r3_baselines_consistency.csv":
        "8bd90fba9d68c86cff3842adea6fe855ec6bc81401e855d9751244f90321e5ae",
    "r3_baselines_fold_audit.csv":
        "e9842983e25e575c8ff10a608f8a0016851395520e9d8d5d7803c378b63ffda8",
    "r3_baselines_models.csv":
        "c3adffb6fd1b63504955838840d67f50211bf3bbd0f630a39f2025ed4e2d680f",
    "r3_baselines_paired.csv":
        "5e7e8756f9029041e110ada633eb3796a28919993c428f3d85bef04328386159",
    "r3_baselines_provenance.csv":
        "825a7ce9cb92a4b25063c8a48366227879429c2a11dc2cd8c8125531abea180d",
    "r3_baselines_published_scores.csv":
        "3d5de603cad2a6795fda5bded010f45b1f762c7844e9462bdb96df75ba2b8c3e",
    "r3_baselines_repeat_metrics.csv":
        "62bce71f36da55d4d787e03be65bcb8d30921bbc7ece08f4bfd2539ac7d0affa",
    "r3_baselines_summary.csv":
        "4a4cc0495e00b9761881cce13e3eb2ae3265a7c5a871bf0673efe5114054e204",
    "r3_external_cptac3_flow.csv":
        "2e918b48c7d97a99fca820ad956f5ce2a364b9b8b05cbfa37e9b73afe762e9b0",
    "r3_external_dartmouth_flow.csv":
        "493cde0e5e08936e2ad0d90ef83eb64cd976c8dcacca5907feece4257489a1dc",
    "r3_external_flow.csv":
        "b75739f343ff0e50eee9e5ab02441c3f3bcb2f86af1a30d7b6f4023896969a49",
    "r3_external_gse29609_channels.csv":
        "28528812eb063a958eaa5a04f0c0b3aea6d435463fa0085a3c4f3a7f78d8e194",
    "r3_external_harmonization_diagnostics.csv":
        "aec123140393e8c52639f7278d733e4c0ac149b3e003e76df8702ee2f29fdb5b",
    "r3_external_metrics.csv":
        "456c401dff17d8148c90e2b20dca7fa3ba020f5ea85b850cb847cfed6be8bf63",
    "r3_external_orientation.csv":
        "9205cef1bb024c85bdeb91333c6a023f83d2dd1c306013ea493aa6c9958d8169",
    "r3_external_r2_replication_check.csv":
        "df3f6a6d7044f0ab68120dc0306d5a45f86c9bc07b90d31c9bbcfcfb6e07a1b2",
    "r3_external_search_log.csv":
        "6538cd10e2cfbe013e7d9386f63f2379aa3e6dabf5a2ed4f1e9b1d685bb72122",
    "r3_external_variants.csv":
        "b0635091dac5f9c02616b22899e7f843a7ac3a1648a9e7c874410853b8f85f51",
    "r3_full_refit_arms.csv":
        "3af614b91f7a63bac8262d894082387b9109f2742d9a4ccb98ba75479ca2a4df",
    "r3_full_refit_draws.csv":
        "cb5b043604e148411c22d129f4f47a53576b8b9e77cf7de31f7a80875e66c935",
    "r3_full_refit_selection.csv":
        "9f3899ce3164886d6006373a177d2f5cc277ac12de669d68376e012c2df39ae0",
    "r3_full_refit_summary.csv":
        "c3fbe0be2685ad14bc9b77606757aeee116b6cf8ecd8778ecbeb2f7b67af5c67",
}

# Patterns of patient or sample identifiers that must not appear in any published R3 aggregate.
IDENTIFIER_PATTERNS = (
    re.compile(r"TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}"),  # TCGA barcodes
    re.compile(r"\bC3[LN]-\d{5}"),  # CPTAC-3 case identifiers
    re.compile(r"\bDCC\d+N?\b"),  # Dartmouth sample columns
    re.compile(r"\bGSM\d{6,}_"),  # GEO sample file names
)
IDENTIFIER_COLUMNS = {"patient", "patient_id", "sample", "sample_id", "barcode", "case_id", "submitter_id"}


def read(name):
    with (TABLES / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def num(value):
    return math.nan if value in ("", "NA") else float(value)


def digest(path):
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def close(a, b, tol=1e-9):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


class R3TableFiles(unittest.TestCase):
    def test_every_table_exists_with_its_pinned_header(self):
        found = sorted(path.name for path in TABLES.glob("r3_*.csv"))
        self.assertEqual(found, sorted(SCHEMAS), "unexpected or missing r3_*.csv tables")
        for name, header in SCHEMAS.items():
            with (TABLES / name).open(newline="", encoding="utf-8") as handle:
                self.assertEqual(tuple(next(csv.reader(handle))), header, name)

    def test_tables_match_their_pinned_digests(self):
        self.assertEqual(sorted(TABLE_SHA256), sorted(SCHEMAS))
        for name, expected in TABLE_SHA256.items():
            actual = digest(TABLES / name)
            self.assertEqual(actual, expected, f"{name} changed; if intended, set its TABLE_SHA256 entry to {actual}")

    def test_no_patient_level_identifiers_are_published(self):
        for name, header in SCHEMAS.items():
            self.assertFalse(IDENTIFIER_COLUMNS & {column.lower() for column in header}, name)
            text = (TABLES / name).read_text(encoding="utf-8")
            for pattern in IDENTIFIER_PATTERNS:
                self.assertIsNone(pattern.search(text), f"{name} matches identifier pattern {pattern.pattern}")

    def test_numeric_cells_are_finite_or_na(self):
        for name in SCHEMAS:
            for row in read(name):
                for key, value in row.items():
                    if re.fullmatch(r"-?\d+(\.\d+)?([eE][-+]?\d+)?", value or ""):
                        self.assertTrue(math.isfinite(float(value)), f"{name}:{key}")


class R3ExternalTables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.metrics = read("r3_external_metrics.csv")
        cls.flow = read("r3_external_flow.csv")
        cls.orientation = {row["item"]: row for row in read("r3_external_orientation.csv")}
        cls.channels = {row["item"]: row["value"] for row in read("r3_external_gse29609_channels.csv")}

    def test_paired_difference_is_augmented_minus_clinical(self):
        by_cell = {}
        for row in self.metrics:
            by_cell.setdefault(row["cell"], {})[row["metric"]] = row
        self.assertEqual(len(by_cell), 14)
        for cell, rows in by_cell.items():
            self.assertEqual(set(rows), {"clinical_c", "augmented_c", "delta_c"}, cell)
            self.assertTrue(close(num(rows["augmented_c"]["estimate"]) - num(rows["clinical_c"]["estimate"]),
                                  num(rows["delta_c"]["estimate"]), 1e-8), cell)
            for row in rows.values():
                self.assertEqual(row["draws"], "1000", cell)
                self.assertEqual(row["valid_draws"], row["draws"], f"{cell}: dropped bootstrap draws")
                self.assertEqual(row["seed"], "2026122102", cell)
                self.assertLessEqual(num(row["lower"]), num(row["upper"]), cell)

    def test_flow_and_metrics_describe_the_same_cells(self):
        self.assertEqual({row["cell"] for row in self.flow}, {row["cell"] for row in self.metrics})
        by_cell = {row["cell"]: row for row in self.flow}
        for row in self.metrics:
            flow = by_cell[row["cell"]]
            self.assertEqual(flow["n_paired"], row["n"], row["cell"])
            self.assertEqual(flow["n_events_paired"], row["events"], row["cell"])
            self.assertLessEqual(int(flow["n_paired"]), int(flow["n_scored"]), row["cell"])
            self.assertTrue(re.fullmatch(r"[0-9a-f]{32}", flow["score_md5"]), row["cell"])

    def test_cptac3_flow_is_monotone_and_disjoint_from_tcga(self):
        row = read("r3_external_cptac3_flow.csv")[0]
        self.assertGreaterEqual(int(row["n_cohort_cases_pdc"]), int(row["n_patients_with_expression"]))
        self.assertGreaterEqual(int(row["n_primary_tumor_files"]), int(row["n_patients_with_expression"]))
        self.assertGreaterEqual(int(row["n_patients_with_expression"]), int(row["n_selected"]))
        self.assertEqual(row["n_tcga_patient_overlap"], "0")
        flow = [r for r in self.flow if r["cohort"] == "CPTAC-3"]
        self.assertTrue(flow)
        for r in flow:
            self.assertLessEqual(int(r["n_paired"]), int(row["n_selected"]))

    def test_orientation_decision_follows_the_preregistered_rule(self):
        o = self.orientation
        control = num(o["O3_control_grade_Emtab_vs_TCGA"]["estimate"])
        grade = [o[k] for k in o if k.startswith("O3_grade_GSE29609_vs_")]
        tstage = [o[k] for k in o if k.startswith("O3_t_GSE29609_vs_")]
        self.assertEqual(len(grade), 2)
        self.assertEqual(len(tstage), 2)
        if control <= 0.20:
            s_o3 = 0
        elif all(num(r["lower"]) > 0.10 for r in grade) and all(num(r["estimate"]) > 0 for r in tstage):
            s_o3 = 1
        elif all(num(r["upper"]) < -0.10 for r in grade) and all(num(r["estimate"]) < 0 for r in tstage):
            s_o3 = -1
        else:
            s_o3 = 0
        self.assertEqual(int(float(o["s_O3"]["estimate"])), s_o3)
        s_o2 = int(self.channels["s_O2_orientation"])
        if s_o2 and s_o3:
            expected = ("decided_two_lines", s_o2) if s_o2 == s_o3 else ("unresolved_conflict", None)
        elif s_o2 or s_o3:
            expected = (f"decided_single_line_{'O2' if s_o2 else 'O3'}", s_o2 or s_o3)
        else:
            expected = ("unresolved_no_evidence", None)
        decision = o["decision_sign"]
        self.assertEqual(decision["detail"], expected[0])
        if expected[1] is None:
            self.assertTrue(math.isnan(num(decision["estimate"])))
        else:
            self.assertEqual(int(float(decision["estimate"])), expected[1])
        self.assertEqual({row["orientation_rule_status"] for row in self.metrics}, {expected[0]})

    def test_orientation_bootstrap_rows_report_every_draw(self):
        for item, row in self.orientation.items():
            if item.startswith(("O3_grade_GSE29609_vs_", "O3_t_GSE29609_vs_")):
                self.assertEqual(row["valid_draws"], "1000", f"{item}: bootstrap draws were dropped")
                self.assertLessEqual(num(row["lower"]), num(row["upper"]), item)
            else:
                self.assertEqual(row["valid_draws"], "NA", item)

    def test_array_cohort_grid_is_complete(self):
        cells = {row["cell"] for row in self.metrics}
        for variant in ("H0", "H1", "H2"):
            self.assertIn(f"E-MTAB-1980|as_deposited|{variant}", cells)
            for orientation in ("as_deposited", "flipped"):
                self.assertIn(f"GSE29609|{orientation}|{variant}", cells)


class R3BaselineTables(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.repeats = read("r3_baselines_repeat_metrics.csv")
        cls.summary = {row["arm"]: row for row in read("r3_baselines_summary.csv")}
        cls.paired = read("r3_baselines_paired.csv")

    def test_summary_means_follow_from_repeat_metrics(self):
        by_arm = {}
        for row in self.repeats:
            by_arm.setdefault(row["arm"], []).append(row)
        self.assertEqual(set(by_arm), set(self.summary))
        for arm, rows in by_arm.items():
            self.assertEqual(len(rows), 10, arm)
            self.assertEqual(sorted(int(r["repeat_id"]) for r in rows), list(range(1, 11)), arm)
            self.assertEqual(self.summary[arm]["repeats"], "10", arm)
            for column, summary_column in (("c", "mean_c"), ("brier3", "mean_brier3"),
                                           ("c_within_fold", "mean_c_within_fold")):
                mean = sum(num(r[column]) for r in rows) / len(rows)
                self.assertTrue(close(mean, num(self.summary[arm][summary_column]), 1e-9), (arm, column))

    def test_paired_differences_are_comparator_minus_reference(self):
        self.assertEqual(len(self.paired), 42)
        for row in self.paired:
            ref, comp = self.summary[row["reference"]], self.summary[row["comparator"]]
            self.assertTrue(close(num(row["reference_c"]), num(ref["mean_c"]), 1e-9), row)
            self.assertTrue(close(num(row["comparator_c"]), num(comp["mean_c"]), 1e-9), row)
            self.assertTrue(close(num(row["delta_c"]), num(row["comparator_c"]) - num(row["reference_c"]), 1e-8), row)
            self.assertTrue(close(num(row["delta_brier3"]),
                                  num(row["comparator_brier3"]) - num(row["reference_brier3"]), 1e-8), row)
            self.assertEqual(row["bootstrap_draws"], "1000")
            self.assertLessEqual(num(row["delta_c_ci_low"]), num(row["delta_c_ci_high"]))

    def test_every_fold_fit_succeeded_and_clinical_refit_matches_stored_arm(self):
        audit = read("r3_baselines_fold_audit.csv")
        self.assertEqual(len(audit), 600)
        self.assertEqual({row["status"] for row in audit}, {"ok"})
        self.assertLessEqual(max(num(row["max_kkt"]) for row in audit if row["max_kkt"] != "NA"), 1e-8)
        for row in read("r3_baselines_consistency.csv"):
            self.assertEqual(num(row["value"]), 0.0, row["check"])

    def test_published_scores_are_not_claimed_as_reproduced(self):
        for row in read("r3_baselines_published_scores.csv"):
            self.assertTrue(row["status"].startswith("not computable"), row["score"])
            self.assertEqual(row["point_table_verified"].lower(), "no", row["score"])
        for row in read("r3_baselines_models.csv"):
            self.assertIn(row["published_score_reproduced"].lower(), ("false", "no", "na"), row["model_id"])


class R3RefitTables(unittest.TestCase):
    def test_refit_ran_the_planned_draws_with_no_failure(self):
        draws = read("r3_full_refit_draws.csv")
        self.assertEqual(len(draws), 61)
        self.assertEqual({row["status"] for row in draws}, {"ok"})
        self.assertEqual([int(row["draw"]) for row in draws], list(range(61)))
        for row in read("r3_full_refit_summary.csv"):
            self.assertEqual(row["planned_draws"], "60")
            self.assertEqual(row["valid_draws"], "60")


if __name__ == "__main__":
    unittest.main()
