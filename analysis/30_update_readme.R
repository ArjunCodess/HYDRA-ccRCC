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
lines <- c(
  "# HYDRA-ccRCC", "",
  "![HYDRA evidence overview](paper/figures/hydra_evidence_overview.svg)", "",
  "The overview is the author-supplied SVG. The paper uses a PDF conversion of this same artwork.", "",
  "HYDRA is a computational-genomics evidence-hardening study. It asks which tumor-normal transcriptomic associations in clear cell renal cell carcinoma retain prognostic support under expression replication, clinical adjustment, held-out evaluation, and tissue-composition checks. It contributes a reproducible workflow and evidence audit, not a new statistical algorithm or a validated clinical panel.", "",
  sprintf("The discovery funnel is %s genes. External survival, coefficient uncertainty, prediction, purity, and cell-source analyses assess the shortlist; they are not further exclusion gates.", paste(format(selection, big.mark = ",", trim = TRUE), collapse = " -> ")), "",
  sprintf("Survival direction agrees for %d/%d mapped genes in GSE29609 and %d/%d in E-MTAB-1980. Both cohorts were previously inspected. The selection-aware one-gene procedure changes pooled held-out concordance by %.4f in %d patients, with a conditional patient-bootstrap 95%% interval of %.4f to %.4f, and fails the project's prediction criterion. These results do not establish clinical utility.",
    v(gse, "same_direction_candidates"), v(gse, "platform_present_candidates"), v(em, "same_direction_candidates"), v(em, "platform_present_candidates"),
    nested$mean_delta_c, nested$n_patients, nested$patient_bootstrap_ci_low, nested$patient_bootstrap_ci_high), "",
  "## Manuscript and evidence", "",
  "- [Revised manuscript](paper/main.pdf) and [LaTeX source](paper/main.tex), with procedural details and complete tables in [the supplement](paper/supplement.tex).",
  "- [Candidate ledger](results/tables/candidate_ledger.csv) contains one row per mapped gene and cohort/model evidence; [the schema](docs/CANDIDATE_LEDGER_SCHEMA.md) explains missing assessments and diagnostic branches.",
  "- [Review response matrix](docs/ICBINB_REVIEW_RESPONSE_MATRIX.md) connects the revision to the supplied review summary.",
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
  "Run `python verify.py` for [offline verification](docs/VERIFY.md) with Python 3.10 or newer. It checks the saved predictions against a pinned SHA-256, reports source hashes, runs syntax checks and the Python unit tests, and compares two isolated regenerations of each audit table with the saved copy. The tests use hand-checked synthetic data and also check the saved results. They recompute the per-repeat concordance changes and Brier metrics from the predictions, recompute the Brier interval bounds from the saved patient-bootstrap draws, and regenerate the supplementary comparison in a temporary directory to compare it with the saved copy. [CI](.github/workflows/verify.yml) runs the same command on every push and pull request with Python 3.12.7. The R tests run in the pipeline and are not part of CI. This check uses the saved predictions without fitting the R models or fetching cohort data.", "",
  "## Regeneration", "",
  "From the repository root, using R 4.6.1, the locked local R library, Python, Chrome/Edge for SVG export, and MiKTeX:", "",
  "```powershell", ".\\run_pipeline.ps1 -SkipInstall", ".\\build_paper.ps1", "```", "",
  "The build rewrites the PDF and appends to the command log, so the pipeline's provenance records are stale afterwards. Refresh them in this order, using the R 4.6.1 `Rscript`:", "",
  "```powershell", "python analysis/41_review_claim_audit.py", "python analysis/42_review_artifact_manifest.py", "Rscript analysis/18_write_manifest.R", "Rscript analysis/12_validate_outputs.R", "```", "",
  "Stage 41 checks the manuscript's claim links, citations, and counts, and updates the command table in the validation record. Stage 42 rebuilds the artifact inventory, stage 18 hashes the final files, and stage 12 checks those hashes. The [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) explains why the inventory and manifest come last. These checks establish traceability, not scientific or clinical validity.", "",
  "The pipeline validates cached public input hashes before analysis. Primary and benchmark checkpoints are reused only when recorded source/input signatures match. The normalization audit preserved original outputs, reproduced all original primary predictions before correcting test transforms, and required fresh benchmark fits. Stage 44's historical migration does not authorize reuse across this preprocessing change. `-ForceDownload` refreshes inputs and is a new retrieval, not reproduction from the saved inputs. Leave several gigabytes of free disk space for atomic DESeq2 cache writes and Windows paging.", "",
  "Full regeneration requires local cohort inputs. The [source provenance table](results/tables/source_provenance.csv) lists public dataset locations, and the [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) identifies the inputs each stage needs. The Python audits use the saved benchmark prediction CSV and write aggregate outputs.", "",
  "After a failed stage has been repaired and successfully rerun, `-StartAt analysis/11_hardening_outputs.R` can resume from that named stage; prior outputs must already be validated. [Validation record](docs/REVIEW_VALIDATION.md) distinguishes failures, retries, and cache checks from scientific results.", "",
  "Stage 33 can reuse a complete permutation result only when source, inputs, first-repeat caches, R/package versions, and resampling count match its recorded signature. Cached resampling results are identified in the execution log.", "",
  "The submitted commit is `1f345735013853f3a3c09a088475fc177329369f`, preserved under `icbinb-bio-2026-submitted`. The revision branch is `icbinb-review-improvements`. AI assisted this development draft; author verification is required before submission. No clinical decision or patient benefit was evaluated."
)
writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), "README.md")
message("README regenerated from audited result tables.")
