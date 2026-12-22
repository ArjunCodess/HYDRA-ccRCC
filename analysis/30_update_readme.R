# Regenerate the concise project summary from audited tables.
source("analysis/00_config.R")
suppressPackageStartupMessages(library(readr))
tab <- function(name) read_csv(file.path(DIRS$tables, paste0(name, ".csv")), show_col_types = FALSE)
f <- tab("candidate_summary"); repro <- tab("reproducibility_summary")
nested <- tab("nested_cv_summary"); gse <- tab("external_survival_gse29609_summary"); em <- tab("external_survival_emtab1980_summary")
within <- as.data.frame(tab("within_fold")); rownames(within) <- within$strategy
risk <- as.data.frame(tab("risk_audit")); risk <- risk[risk$weight_cap == "none", ]
gap <- function(strategy, group) 100 * mean(risk$calibration_gap[risk$strategy == strategy & risk$risk_group == group])
change <- function(strategy) with(within[strategy, ], sprintf("%s corrections and %s harms, a change of %+.4f (95%% interval %+.4f to %+.4f)",
  format(corrections, big.mark = ","), format(harms, big.mark = ","), delta_c, delta_c_ci_low, delta_c_ci_high))
v <- function(x, metric) { out <- x$value[x$metric == metric]; stopifnot(length(out) == 1); out }
selection <- c(v(repro, "tcga_significant"), f$value)
stopifnot(all(c("hydra", "ridge_eligible", "survival_only") %in% rownames(within)), nrow(nested) == 1, length(selection) == 6, all(diff(selection) <= 0))
# Round 2 exploratory analyses. Every number below is read from the saved aggregate tables.
r2 <- as.data.frame(tab("r2_refit_summary")); rownames(r2) <- r2$metric
r2_draws <- as.data.frame(tab("r2_refit_draws"))
r2_metrics <- as.data.frame(tab("r2_transfer_metrics"))
r2_flow <- as.data.frame(tab("r2_transfer_cohort_flow")); rownames(r2_flow) <- r2_flow$cohort
r2_map <- as.data.frame(tab("r2_transfer_mapping"))
r2_fit <- as.data.frame(tab("r2_transfer_coefficients"))
dc <- as.data.frame(tab("r2_decision_curve"))
tm <- function(cohort, metric, col) {
  out <- r2_metrics[[col]][r2_metrics$cohort == cohort & r2_metrics$metric == metric]
  stopifnot(length(out) == 1L); out
}
pct <- function(metric, digits = 4) sprintf(paste0("%+.", digits, "f to %+.", digits, "f"),
  r2[metric, "percentile_2_5"], r2[metric, "percentile_97_5"])
r2_valid <- r2_draws[r2_draws$status == "ok", ]
r2_failed <- r2_draws[r2_draws$status != "ok", ]
r2_planned <- r2["delta_c", "planned_draws"]
stopifnot(nrow(r2_draws) == r2_planned, nrow(r2_valid) == r2["delta_c", "valid_draws"],
  r2["delta_brier3", "valid_draws"] == nrow(r2_valid), all(r2[c("delta_c", "delta_brier3"), "interval_reported"] == 1),
  all(r2$seed == 2026122101), length(unique(r2_draws$train_rows)) == 1L,
  r2["genes_retained", "mean"] == 500, nrow(r2_valid) / r2_planned >= 0.95)
r2_patients <- unique(r2_draws$train_rows)
r2_failed_text <- if (nrow(r2_failed)) sprintf("%d of %d planned draws failed and was kept without redrawing (draw %s: \"%s\")",
  nrow(r2_failed), r2_planned, paste(r2_failed$draw, collapse = ", "), paste(unique(r2_failed$reason), collapse = "; ")) else "No planned draw failed"
r2_top_lambda <- sum(r2_valid$lambda >= max(r2_valid$lambda) - 1e-9)
r2_tcga <- r2_flow["TCGA-KIRC", ]; r2_gse <- r2_flow["GSE29609", ]; r2_em <- r2_flow["E-MTAB-1980", ]
stopifnot(all(r2_metrics$status == "evaluated"), all(r2_metrics$valid_draws == r2_metrics$draws),
  r2_tcga$status == "trained", r2_gse$n_paired == tm("GSE29609", "delta_c", "n"), r2_em$n_paired == tm("E-MTAB-1980", "delta_c", "n"),
  all(r2_map$n_shared_symbols == r2_map$n_shared_symbols[1L]), r2_fit$seed == 2026122102,
  all(r2_metrics$seed == 2026122102), all(c(r2_gse$n_accession_matches, r2_em$n_accession_matches) == 0))
r2_universe <- r2_map$n_shared_symbols[1L]
r2_tcga_train <- r2_tcga$n_paired
dc0 <- dc[dc$weight_cap == "none", ]; dc_cap <- dc[dc$weight_cap != "none", ]
dc_arms <- setdiff(unique(dc0$strategy), c("clinical", "treat_all", "treat_none"))
dc_con <- dc0[dc0$strategy %in% dc_arms, ]
dc_ref <- dc0[dc0$strategy == "clinical" & dc0$threshold == min(dc0$threshold), ]
dc_matched <- merge(dc0, dc_cap, by = c("threshold", "strategy"), suffixes = c("", "_cap"))
stopifnot(all(dc$status == "ok"), all(dc$valid_draws == dc$bootstrap_draws), nrow(dc_matched) == nrow(dc0),
  max(abs(dc_matched$net_benefit - dc_matched$net_benefit_cap), na.rm = TRUE) < 1e-9,
  all(dc0$delta_net_benefit[dc0$strategy == "treat_all"] < 0), nrow(dc_ref) == 1L,
  length(unique(dc0$threshold)) == 6L, all(dc0$bootstrap_draws == 1000))
dc_label <- c(hydra = "HYDRA", ridge_eligible = "ridge", survival_only = "survival-only", de_only = "DE-only", matched_control = "matched control")
stopifnot(all(dc_arms %in% names(dc_label)))
dc_excl <- dc_con[dc_con$delta_ci_low > 0 | dc_con$delta_ci_high < 0, ]
dc_excl_text <- paste(vapply(sort(unique(dc_excl$threshold)), function(p)
  sprintf("at %.2f (%s)", p, paste(dc_label[dc_excl$strategy[dc_excl$threshold == p]], collapse = ", ")), ""), collapse = " and ")
dc_top <- dc_con[which.max(dc_con$delta_net_benefit), ]
dc_flag05 <- dc_ref$fraction_treated
lines <- c(
  "# HYDRA-ccRCC", "",
  "![HYDRA evidence overview](paper/figures/hydra_evidence_overview.svg)", "",
  "The overview is the author-supplied SVG. The paper uses a PDF conversion of this same artwork.", "",
  "HYDRA is a computational-genomics evidence-hardening study. It asks which tumor-normal transcriptomic associations in clear cell renal cell carcinoma retain prognostic support under expression replication, clinical adjustment, held-out evaluation, and tissue-composition checks. It contributes a reproducible workflow and evidence audit, not a new statistical algorithm or a validated clinical panel.", "",
  sprintf("The discovery funnel is %s genes. External survival, coefficient uncertainty, prediction, purity, and cell-source analyses assess the shortlist; they are not further exclusion gates.", paste(format(selection, big.mark = ",", trim = TRUE), collapse = " -> ")), "",
  sprintf("Survival direction agrees for %d/%d mapped genes in GSE29609 and %d/%d in E-MTAB-1980. Both cohorts were previously inspected. The selection-aware one-gene procedure changes pooled held-out concordance by %.4f in %d patients, with a conditional patient-bootstrap 95%% interval of %.4f to %.4f, and fails the project's prediction criterion. These results do not establish clinical utility. Round 2 adds three exploratory analyses, described below; they leave this prediction criterion and its failure unchanged.",
    v(gse, "same_direction_candidates"), v(gse, "platform_present_candidates"), v(em, "same_direction_candidates"), v(em, "platform_present_candidates"),
    nested$mean_delta_c, nested$n_patients, nested$patient_bootstrap_ci_low, nested$patient_bootstrap_ci_high), "",
  "## Manuscript and evidence", "",
  "- [Revised manuscript](paper/main.pdf) and [LaTeX source](paper/main.tex), with procedural details and complete tables in [the supplement](paper/supplement.tex).",
  "- [Candidate ledger](results/tables/candidate_ledger.csv) contains one row per mapped gene and cohort/model evidence; [the schema](docs/CANDIDATE_LEDGER_SCHEMA.md) explains missing assessments and diagnostic branches.",
  "- [Review response matrix](docs/ICBINB_REVIEW_RESPONSE_MATRIX.md) connects the revision to the supplied review summary.",
  "- Round 2 methods, results and limits: [reduced refit](docs/R2_REFIT.md), [score transfer](docs/R2_TRANSFER.md), [decision curves](docs/R2_DECISION_CURVE.md), and the [plan with its status](docs/IMPROVEMENT_PLAN_R2.md). Generated paper pieces are `paper/r2_macros.tex`, `paper/r2_results.tex` and `paper/r2_curve_figure.tex`.",
  "- [Validation record](docs/REVIEW_VALIDATION.md) and [command log](results/tables/revision_command_log.csv) report execution status; the [artifact inventory](results/tables/review_artifact_sources.csv) links every maintained output to its source and producer.",
  "- [Overview figure edit guide](docs/HYDRA_OVERVIEW_FIGURE_EDIT_GUIDE.md) records the author-maintained SVG and its scripted PDF export.",
  "- [Protocol](protocol.md), [input hashes](results/tables/input_manifest.csv), and [package versions](environment/package_versions.csv) specify reproduction. Original cached-input retrieval dates are unknown.", "",
  "## Exploratory prediction audits", "",
  "Standard reporting gives one net concordance change and one Brier change per strategy. The pooled concordance also ranks patients scored by different fold models. Two paired audits of the saved predictions show what those net numbers can hide: how many pair orderings each strategy corrects and harms when the same fitted model scores both patients, and how far predicted risk is from observed risk within clinical-risk groups. Same-round comparison, reclassification, and censoring-weighted Brier scores are established ideas. Their joint use on identical patients, folds, and pairs is the contribution here, not a new estimator.", "",
  "Findings from the current tables:", "",
  sprintf("- HYDRA made %s among %s same-model pairs summed over %d repeats. The interval includes zero.", change("hydra"), format(within["hydra", "comparable_pairs"], big.mark = ","), within["hydra", "repeats"]),
  sprintf("- Ridge made %s. Its gain does not depend on comparing patients across fold models, but it has not been tested externally.", change("ridge_eligible")),
  sprintf("- Survival-only selection reordered %.1f%% of the pairs, with %s.", 100 * (within["survival_only", "gain"] + within["survival_only", "loss"]), change("survival_only")),
  sprintf("- In the highest third of clinical predicted risk, mean predicted three-year risk minus the Kaplan-Meier estimate was %.2f percentage points for clinical, %.2f for HYDRA, and %.2f for ridge.", gap("clinical", "high"), gap("hydra", "high"), gap("ridge_eligible", "high")), "",
  "Both audits were specified after the benchmark results were known. They reuse one cohort, omit refitting uncertainty, and support research use only.", "",
  "The [within-fold ranking audit](docs/WITHIN_FOLD.md) compares clinical with HYDRA, DE only, survival only, matched control, and ridge on the same comparable pairs scored by the same fitted model. It separates corrected and harmed pairs and accounts for ties. The paired patient bootstrap uses 1,000 draws with seed 20260778, sharing the patient weights across repeats and strategies. The pointwise intervals are conditional on the fitted models, selected genes, and splits.", "",
  "The [three-year absolute-risk audit](docs/RISK_AUDIT.md) compares mean predicted risk with Kaplan-Meier event risk and reports paired IPCW Brier differences overall and within clinical-risk groups. It reports censoring support and sensitivity to weight caps. These descriptive comparisons use fixed predictions and add no selection gates. They address ranking and absolute risk in the observed cohort. Generalization and clinical benefit require separate evaluation.", "",
  "The pipeline runs these commands after the nested benchmark and generates the [supplementary comparison](paper/paired_audit.tex) and the [numbers quoted in the paper](paper/paired_macros.tex). Run them directly from the repository root to use the saved predictions:", "",
  "```powershell", "python analysis/within_fold.py", "python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv", "python analysis/paired_figure.py", "```", "",
  "The `--reference` option stops the risk audit before it writes a table if the uncapped overall Brier scores differ from the stored benchmark repeat metrics.", "",
  "Run `python verify.py` for [offline verification](docs/VERIFY.md) with Python 3.10 or newer. It checks the saved predictions against a pinned SHA-256, reports source hashes, runs syntax checks and the Python unit tests, and compares two isolated regenerations of each audit table, now including the Round 2 decision-curve table, with the saved copy. The tests use hand-checked synthetic data and also check the saved results. They recompute the per-repeat concordance changes and Brier metrics from the predictions, recompute the Brier interval bounds from the saved patient-bootstrap draws, and regenerate the supplementary comparison in a temporary directory to compare it with the saved copy. [CI](.github/workflows/verify.yml) runs the same command on Ubuntu 24.04 and Windows Server 2025 for every push and pull request, asserting Python 3.12.7. Hosted results for the Round 2 commit are pending, so the portability repairs below are unconfirmed on GitHub until that matrix passes. The R tests run in the pipeline and are not part of CI. This check uses the saved predictions without fitting the R models or fetching cohort data.", "",
  "**Portability.** An earlier hosted run failed when `verify.py` compared a regenerated `risk_audit.csv` with the committed table. The first differing column was not recorded, so the following repairs target suspected platform-dependent floating-point rounding and serialization and are not a confirmed root-cause fix. The risk audit now squares residuals by multiplication and writes its three Brier columns to 14 decimal places, keeping the strict 1e-12 reference check against the stored benchmark metrics. `.gitattributes` fixes LF endings for maintained text files and marks binaries. The run manifest uses contract `artifact-bytes-v1`: text paths hash with only CRLF converted to LF, and every other path hashes its exact bytes. `Rscript analysis/12_validate_outputs.R --manifest-only` checks that manifest without raw inputs. These steps support byte-level traceability across checkouts, not scientific validity.", "",
  "## Round 2 exploratory analyses", "",
  "Three analyses were designed after the Round 1 results were known. They add no selection gate. They do not change the HYDRA selection rule, the nested benchmark or the acceptance criterion, which the one-gene procedure still fails. They support research use only and make no clinical recommendation: no threshold, intervention, treatment decision or patient benefit is evaluated or implied.", "",
  sprintf("- **A. Reduced TCGA refit with out-of-bag scoring.** Raw STAR counts were converted to log2(1 + CPM). A clinical Cox model (age, sex, stage, grade) and the same model plus ridge-penalized expression (up to %d genes chosen by training-set variance, a fixed grid of 12 penalties) were refitted on each of %d patient bootstraps of the %d complete-case patients and scored on the patients each draw left out. %d of %d draws were valid. Ridge minus clinical Harrell C averaged %+.4f (median %+.4f; 2.5th to 97.5th percentile %s) and was above zero in %d draws. The three-year Brier difference averaged %+.5f (median %+.5f; percentiles %s), with ridge scoring worse in %d draws, so these refits give no sign that expression improves absolute three-year risk. The percentile ranges describe sensitivity to refitting and out-of-bag composition (each draw trains on about %.0f%% of the distinct patients). They are not confidence intervals. This is a separate reduced model, **not a refit of HYDRA** or of the benchmark's ridge arm, and it does not test the HYDRA selection rule. %s. The largest penalty on the grid was chosen in %d of %d valid draws, so the grid's upper edge was often binding. Specification version 1 was fixed before any comparative result was read, and its two independent full runs produced byte-identical tables. After those results were reviewed, version 1.1 added an explicit check, not pre-specified, that fails a draw by name when a training set has a clinical level with no death, where version 1 relied on the solver failing. The saved tables come from a full version 1.1 rerun that refitted all 250 draws from the same seed: the summary table and all 249 valid rows were byte-identical to version 1, and only the stated reason for draw 109 changed. Each percentile rests on a few draws, and the lower concordance tail is sparse, so the limit carries Monte Carlo error.",
    r2["genes_retained", "mean"], r2_planned, r2_patients, nrow(r2_valid), r2_planned,
    r2["delta_c", "mean"], r2["delta_c", "median"], pct("delta_c"), r2["delta_c", "draws_above_zero"],
    r2["delta_brier3", "mean"], r2["delta_brier3", "median"], pct("delta_brier3"), r2["delta_brier3", "draws_above_zero"],
    100 * r2["train_unique", "mean"] / r2_patients, r2_failed_text, r2_top_lambda, nrow(r2_valid)),
  sprintf("- **B. Score transfer to two external cohorts.** A separate TCGA-trained clinical-plus-rank-expression ridge score (up to %d features, percentile ranks within a shared universe of %s symbols, age, collapsed grade and T category as clinical terms) was frozen and hashed before any target outcome was joined, then applied to deposited survival fields. TCGA training used %d patients (%d deaths). This differs from the %d patients in A because B needs grade and T category and A uses the stage-31 complete-case rules for age, sex, stage and grade. In E-MTAB-1980 (%d patients, %d deaths) concordance was %.4f for the clinical model and %.4f with the score, a paired change of %+.4f (95%% bootstrap percentile interval %+.4f to %+.4f, which includes zero). The deposited observation period is in months, and its time origin and the identity of its endpoint are unverified. In GSE29609 (%d patients, %d deaths) the paired change was %+.4f (%+.4f to %+.4f), but this cohort is solely an assay-mismatch stress test: its two-channel values are relative to a pooled tumor reference and rank differently from raw counts, so the decrease does not show that the expression predictors failed biologically. Its time unit and origin are also unverified. Both cohorts are small and were inspected in earlier stages, the intervals condition on the locked TCGA fits and are unadjusted for multiplicity, and exact accession overlap across cohorts was zero, which does not prove patient independence. This is not an external validation, and absolute-risk transfer was not attempted.",
    r2_fit$panel_size_limit, format(r2_universe, big.mark = ","), r2_tcga_train, r2_tcga$n_events_paired, r2_patients,
    r2_em$n_paired, r2_em$n_events_paired, tm("E-MTAB-1980", "clinical_c", "estimate"), tm("E-MTAB-1980", "augmented_c", "estimate"),
    tm("E-MTAB-1980", "delta_c", "estimate"), tm("E-MTAB-1980", "delta_c", "lower"), tm("E-MTAB-1980", "delta_c", "upper"),
    r2_gse$n_paired, r2_gse$n_events_paired, tm("GSE29609", "delta_c", "estimate"), tm("GSE29609", "delta_c", "lower"), tm("GSE29609", "delta_c", "upper")),
  sprintf("- **C. Decision curves on the saved three-year risks.** Net benefit at day 1,095 was computed for the six benchmark strategies plus treat-all and treat-none at six thresholds fixed in advance (0.05 to 0.30), with censoring weights shared across strategies and a paired patient bootstrap (1,000 draws, seed 2026122103). No model was refit, and the thresholds are illustrative analytic scenarios, not recommended cutoffs. Of the %d strategy-by-threshold contrasts against clinical, %d have 95%% intervals that exclude zero, %s, with no multiplicity adjustment. At 0.05 the clinical rule already flags %.1f%% of patients, close to treat-all, so those contrasts say little about discrimination. The largest contrast was %+.4f (%s at %.2f). Treat-all is below clinical at every threshold in point estimate. The intervals condition on the saved predictions and omit refitting and split uncertainty, and the saved risks underestimate three-year mortality in the highest clinical-risk third (see the absolute-risk audit above). A cap of 10 on the censoring weights left every point estimate unchanged. The data are one cohort and one horizon.",
    nrow(dc_con), nrow(dc_excl), dc_excl_text, 100 * dc_flag05, dc_top$delta_net_benefit, dc_label[[dc_top$strategy]], dc_top$threshold), "",
  "**Strength of evidence.** All three analyses reuse TCGA-KIRC, two previously inspected external cohorts, or predictions saved from Round 1. They are hypothesis-generating. Ridge ranks patients better than the clinical model in most refits and in the E-MTAB-1980 point estimate, but the refit percentile range and the E-MTAB interval include zero, the GSE29609 stress test is negative, the refits show no improvement in absolute risk, and the net-benefit contrasts are small with most intervals including zero. The one-gene criterion still fails, and HYDRA's within-fold change remains unresolved. None of these analyses replaces the benchmark, tests the full selection procedure under refitting, or establishes transportability or clinical utility.", "",
  "**Future work.** A full selection-aware HYDRA refit with calibrated uncertainty, held-out institutions or plates, an untouched external cohort with independently verified patient identity and endpoint, absolute-risk transport with independent recalibration fitted inside each training set, and prospective evaluation of any intervention. These need further compute or data and are outside this work.", "",
  "### Round 2 commands and workflow flags", "",
  "Set `LC_ALL=C`. Stages 53 and 54 read the verified local TCGA counts and cohort files in place and use R 4.6.1, so run only one count-heavy R process at a time. Scratch data and per-draw checkpoints go under ignored `tmp/r2-*` directories, and the committed tables hold aggregate rows only. Seeds are 2026122101 (refit), 2026122102 (transfer) and 2026122103 (decision curve).", "",
  "```powershell", "$env:LC_ALL = 'C'", "$env:OMP_NUM_THREADS = '1'", "$env:OPENBLAS_NUM_THREADS = '1'",
  "Rscript analysis/tests/test_r2_refit.R", "Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot", "Rscript analysis/53_r2_refit.R",
  "Rscript analysis/tests/test_r2_transfer.R", "Rscript analysis/54_r2_transfer.R --smoke", "Rscript analysis/54_r2_transfer.R",
  "python analysis/r2_decision_curve.py", "python analysis/r2_curve_figure.py", "python analysis/r2_paper.py", "```", "",
  "A run of fewer than 100 draws must use `--output-dir`, so a pilot cannot overwrite the results tables. The full refit and transfer are opt-in pipeline stages:", "",
  "| Command | Runs |", "| --- | --- |",
  "| `.\\run_pipeline.ps1 -SkipInstall` | The standard pipeline. Round 2 contributes only the cached steps `r2_decision_curve.py`, `r2_curve_figure.py` and `r2_paper.py`, which reuse the saved refit and transfer tables. |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R2Refit` | Adds `tests/test_r2_refit.R` and `53_r2_refit.R`, which refit the 250 bootstrap models from raw counts. |",
  "| `.\\run_pipeline.ps1 -SkipInstall -R2Transfer` | Adds `tests/test_r2_transfer.R` and `54_r2_transfer.R`, which refit the TCGA score and re-score both cohorts. |",
  "| `.\\run_pipeline.ps1 -R2Cached` | Only the three cached steps above, with no R, cohort inputs or provenance refresh. It rejects `-ForceDownload`, `-R2Refit` and `-R2Transfer`. |", "",
  "`-StartAt` resumes from a named step in any of these routes. After any of them, refresh the provenance records in the order given under Regeneration. `python analysis/r2_paper.py` writes `paper/r2_macros.tex` and `paper/r2_results.tex` from the saved aggregate tables, and `python analysis/r2_curve_figure.py` writes `paper/r2_curve_figure.tex`. Stage 53 reuses a saved per-draw record only when its specification, inputs, sources, package versions and cohort digest match. Stage 54 refits from the cached inputs on every run.", "",
  "## Regeneration", "",
  "From the repository root, using R 4.6.1, the locked local R library, Python, Chrome/Edge for SVG export, and MiKTeX:", "",
  "```powershell", ".\\run_pipeline.ps1 -SkipInstall", ".\\build_paper.ps1", "```", "",
  "The build rewrites the PDF and appends to the command log, so the pipeline's provenance records are stale afterwards. Refresh them in this order, using the R 4.6.1 `Rscript`:", "",
  "```powershell", "python analysis/41_review_claim_audit.py", "python analysis/42_review_artifact_manifest.py", "Rscript analysis/18_write_manifest.R", "Rscript analysis/12_validate_outputs.R", "```", "",
  "The R2 flags (`-R2Refit`, `-R2Transfer`, `-R2Cached`) are described in the Round 2 section above. Stage 41 checks the manuscript's claim links, citations, and counts, and updates the command table in the validation record. Stage 42 rebuilds the artifact inventory, stage 18 hashes the final files, and stage 12 checks those hashes. The [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) explains why the inventory and manifest come last. These checks establish traceability, not scientific or clinical validity.", "",
  "The pipeline validates cached public input hashes before analysis. Primary and benchmark checkpoints are reused only when recorded source/input signatures match. The normalization audit preserved original outputs, reproduced all original primary predictions before correcting test transforms, and required fresh benchmark fits. Stage 44's historical migration does not authorize reuse across this preprocessing change. `-ForceDownload` refreshes inputs and is a new retrieval, not reproduction from the saved inputs. Leave several gigabytes of free disk space for atomic DESeq2 cache writes and Windows paging.", "",
  "Full regeneration requires local cohort inputs. The [source provenance table](results/tables/source_provenance.csv) lists public dataset locations, and the [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) identifies the inputs each stage needs. The Python audits use the saved benchmark prediction CSV and write aggregate outputs.", "",
  "After a failed stage has been repaired and successfully rerun, `-StartAt analysis/11_hardening_outputs.R` can resume from that named stage; prior outputs must already be validated. [Validation record](docs/REVIEW_VALIDATION.md) distinguishes failures, retries, and cache checks from scientific results.", "",
  "Stage 33 can reuse a complete permutation result only when source, inputs, first-repeat caches, R/package versions, and resampling count match its recorded signature. Cached resampling results are identified in the execution log.", "",
  "The submitted commit is `1f345735013853f3a3c09a088475fc177329369f`, preserved under `icbinb-bio-2026-submitted`. The revision branch is `icbinb-review-improvements`. AI assisted this development draft; author verification is required before submission. No clinical decision or patient benefit was evaluated."
)
writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), "README.md")
message("README regenerated from audited result tables.")
