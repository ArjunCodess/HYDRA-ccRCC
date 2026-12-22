# Round 3, package D: established-score and stage/grade baselines, scored on the
# stage-31 folds and endpoint. See docs/R3_BASELINES.md for the frozen specification.
#
# Full run:  Rscript analysis/r3_baselines.R --workers 4
# Pilot:     Rscript analysis/r3_baselines.R --bootstrap-draws 20 --skip-expression --output-dir tmp/r3-baselines/pilot
# Level scan only (no fits, no metrics): Rscript analysis/r3_baselines.R --check-levels-only
#
# Research use only. No published score is reproduced: see the availability table.

started <- proc.time()[["elapsed"]]
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/functions/r2_refit.R")
source("analysis/functions/r3_baselines_spec.R")
source("analysis/functions/r3_baselines_data.R")
source("analysis/functions/r3_baselines_fit.R")
source("analysis/functions/r3_baselines_eval.R")
suppressPackageStartupMessages(library(survival))

options_list <- list(`output-dir` = "", workers = "1", `bootstrap-draws` = "", `skip-expression` = "false",
                     `check-levels-only` = "false")
flags <- c("skip-expression", "check-levels-only")
arguments <- commandArgs(trailingOnly = TRUE)
while (length(arguments)) {
  name <- sub("^--", "", arguments[1])
  if (!startsWith(arguments[1], "--") || !name %in% names(options_list)) {
    stop("Usage: r3_baselines.R [--output-dir DIR] [--workers N] [--bootstrap-draws N] [--skip-expression] [--check-levels-only]")
  }
  if (name %in% flags) {
    options_list[[name]] <- "true"
    arguments <- arguments[-1]
  } else {
    if (length(arguments) < 2L) stop("Missing value for ", arguments[1])
    options_list[[name]] <- arguments[2]
    arguments <- arguments[-(1:2)]
  }
}
if (!grepl("^[1-9][0-9]*$", options_list$workers)) stop("--workers must be a positive integer.")
workers <- as.integer(options_list$workers)
skip_expression <- options_list$`skip-expression` == "true"
levels_only <- options_list$`check-levels-only` == "true"

spec <- r3_spec()
expr_spec <- r3_expression_spec()
if (nzchar(options_list$`bootstrap-draws`)) {
  if (!grepl("^[1-9][0-9]*$", options_list$`bootstrap-draws`)) stop("--bootstrap-draws must be a positive integer.")
  spec$bootstrap_draws <- as.integer(options_list$`bootstrap-draws`)
}
canonical <- spec$bootstrap_draws == r3_spec()$bootstrap_draws && !skip_expression && !levels_only
to_results <- !nzchar(options_list$`output-dir`)
if (to_results && !canonical) stop("Pilot, level-scan and layer-1-only runs need --output-dir.")
table_dir <- if (to_results) DIRS$tables else options_list$`output-dir`
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

say <- function(...) {
  message(...)
  flush(stderr())
}

predictions_path <- file.path(DIRS$tables, "nested_benchmark_predictions.csv")
manifest_path <- file.path(DIRS$tables, "input_manifest.csv")
input_paths <- c(FILES$tcga_clinical, if (!skip_expression && !levels_only) FILES$tcga_se)
inputs <- r2_check_inputs(input_paths, manifest_path)
models <- r3_models()
benchmark <- r3_load_benchmark(predictions_path, FILES$tcga_clinical, spec)
patients <- benchmark$patients
say(sprintf("Benchmark cohort: %d patients, %d deaths, %d repeats.", nrow(patients),
            sum(patients$os_event), length(benchmark$repeats)))
folds_match <- r3_folds_match_regeneration(benchmark, RESAMPLING$seed)
say("Stored folds equal the stage-31 regeneration: ", folds_match)

write_table <- function(data, name) {
  numeric <- vapply(data, is.double, logical(1))
  data[numeric] <- lapply(data[numeric], signif, digits = 12)
  write_csv_atomic(data, file.path(table_dir, name))
}

# ---- level scan (no model is fitted and no metric is computed) ----------------
if (levels_only) {
  scan <- do.call(rbind, lapply(seq_len(nrow(models)), function(m) {
    do.call(rbind, lapply(benchmark$repeats, function(r) do.call(rbind, lapply(1:5, function(f) {
      rows <- r3_fold_rows(benchmark, r, f)
      inner <- r3_inner_folds(patients$os_event[rows$train], r, f, spec)
      sets <- c(list(list(rows$train, "final")),
                lapply(seq_len(spec$inner_folds), function(k) list(rows$train[inner != k], paste0("inner", k))))
      do.call(rbind, lapply(sets, function(s) {
        msg <- tryCatch({ r3_check_levels(patients, s[[1]], models$terms[m], s[[2]]); "" },
                        error = conditionMessage)
        data.frame(model_id = models$model_id[m], repeat_id = r, fold = f, split = s[[2]],
                   n_train = length(s[[1]]), problem = msg, stringsAsFactors = FALSE)
      }))
    }))))
  }))
  write_table(scan, "r3_baselines_level_scan.csv")
  say(sprintf("Level scan: %d training sets, %d with a level lacking a death.", nrow(scan), sum(nzchar(scan$problem))))
  quit(save = "no", status = 0L)
}

# ---- layer 1 ------------------------------------------------------------------
say("Layer 1: covariate-only models on the stored folds.")
layer1 <- r3_run_covariate_layer(benchmark, models, spec)
if (any(layer1$audit$status != "ok")) {
  stop("Layer 1 had failed fits; first: ", layer1$audit$reason[layer1$audit$status != "ok"][1])
}
predictions_long <- list(r3_stored_arms(benchmark)[c("patient_index", "arm", "repeat_id", "fold", "lp", "risk3")],
                         layer1$predictions[c("patient_index", "arm", "repeat_id", "fold", "lp", "risk3")])
audit <- list(layer1$audit)
cohort_digest <- NA_character_
expression_seconds <- NA_real_

# ---- layer 2 ------------------------------------------------------------------
if (!skip_expression) {
  say("Layer 2: loading the expression cohort.")
  cohort <- r2_load_cohort(FILES$tcga_se, FILES$tcga_clinical, expr_spec)
  if (!identical(cohort$patients$patient_barcode, patients$patient_barcode)) {
    stop("The expression cohort differs from the stored benchmark cohort.")
  }
  cohort$patients <- cbind(cohort$patients[c("patient_barcode", "sample_barcode")], patients[-1])
  cohort_digest <- paste(r2_cohort_digest(cohort), collapse = " ")
  invisible(gc())
  say("Cohort digest: ", cohort_digest)
  layer2 <- r3_run_expression_layer(
    cohort, benchmark, models, spec, expr_spec, workers,
    progress = function(i, n, seconds, failed) say(sprintf("Fold task %d/%d %.1f s%s", i, n, seconds,
                                                           if (failed) " FAILED" else "")))
  predictions_long[[3]] <- layer2$predictions[c("patient_index", "arm", "repeat_id", "fold", "lp", "risk3")]
  audit[[2]] <- layer2$audit
  expression_seconds <- sum(layer2$seconds)
  rm(cohort)
  invisible(gc())
}

# ---- scoring ------------------------------------------------------------------
predictions_long <- do.call(rbind, predictions_long)
arm_ids <- c(paste0("stored_", c("clinical", "hydra", "ridge_eligible", "de_only", "survival_only", "matched_control")),
             models$model_id,
             if (!skip_expression) c(paste0("ref_", models$model_id), paste0("expr_", models$model_id)))
arm_labels <- c(
  stored_clinical = "Stage-31 clinical model (stored predictions)",
  stored_hydra = "Stage-31 HYDRA (stored predictions)",
  stored_ridge_eligible = "Stage-31 ridge on eligible genes plus clinical (stored predictions)",
  stored_de_only = "Stage-31 DE-only gene plus clinical (stored predictions)",
  stored_survival_only = "Stage-31 survival-only gene plus clinical (stored predictions)",
  stored_matched_control = "Stage-31 matched-control gene plus clinical (stored predictions)",
  stats::setNames(paste(models$label, "(Breslow risk, stage-31 code)"), models$model_id),
  stats::setNames(paste(models$label, "(Efron risk, no expression)"), paste0("ref_", models$model_id)),
  stats::setNames(paste(models$label, "+ ridge expression (Round 2 reduced pipeline)"), paste0("expr_", models$model_id)))
arrays <- r3_arrays(patients, predictions_long, arm_ids, benchmark$repeats, benchmark$folds)
repeat_metrics <- r3_repeat_metrics(arrays, spec$horizon)

# Consistency checks that tie the new arms to the stored ones.
cmp <- function(a, b, column) max(abs(repeat_metrics[[column]][repeat_metrics$arm == a] -
                                        repeat_metrics[[column]][repeat_metrics$arm == b]))
consistency <- data.frame(
  check = c("clinical_full refit vs stored clinical: max |delta C| over repeats",
            "clinical_full refit vs stored clinical: max |delta Brier| over repeats"),
  value = c(cmp("clinical_full", "stored_clinical", "c"), cmp("clinical_full", "stored_clinical", "brier3")),
  stringsAsFactors = FALSE)
if (!skip_expression) {
  # Layer 2 scales age by its training sd without centering, so the reference arms
  # must reproduce the layer 1 concordance exactly.
  consistency <- rbind(consistency, data.frame(
    check = "ref_<model> vs <model> (Efron versus Breslow risk, same linear predictor): max |delta C| over models and repeats",
    value = max(vapply(models$model_id, function(id) cmp(paste0("ref_", id), id, "c"), numeric(1))),
    stringsAsFactors = FALSE))
  if (consistency$value[3] > 1e-9) stop("Layer 2 reference concordance differs from layer 1.")
}
if (consistency$value[1] > 1e-6) stop("The clinical_full refit does not reproduce the stored clinical arm.")
say("Consistency: ", paste(sprintf("%.2e", consistency$value), collapse = ", "))

# ---- bootstrap ----------------------------------------------------------------
say(sprintf("Bootstrap: %d patient draws, seed %d.", spec$bootstrap_draws,
            RESAMPLING$seed + spec$bootstrap_seed_offset))
weights <- r3_bootstrap_weights(patients, spec, RESAMPLING$seed)
boot <- r3_bootstrap(arrays, weights, spec$horizon, workers)
pairs <- r3_pairs(models)
pairs <- pairs[pairs$comparator %in% arm_ids & pairs$reference %in% arm_ids, ]
paired <- r3_paired_table(repeat_metrics, boot, pairs, spec)
arm_table <- r3_arm_table(repeat_metrics, boot, as.list(arm_labels), spec)

# ---- outputs ------------------------------------------------------------------
fold_audit <- do.call(rbind, audit)
availability <- r3_availability(patients, FILES$tcga_clinical, FILES$tcga_coldata)
models_out <- cbind(models, published_score_reproduced = "no",
                    note = ifelse(models$model_id %in% c("leibovich_like", "ssign_like"),
                                  "Coefficients fitted in-fold; not the published point table", ""))
source_files <- c("analysis/r3_baselines.R", list.files("analysis/functions", "^r3_baselines_.*\\.R$", full.names = TRUE),
                  "analysis/functions/nested_benchmark.R", "analysis/functions/r2_refit.R",
                  "analysis/functions/tcga_metadata.R", "analysis/functions/io.R", "analysis/00_config.R")
packages <- c("survival", "SummarizedExperiment", "dplyr", "readr")
md5 <- function(x) unname(tools::md5sum(x))
provenance <- data.frame(
  key = c("version", "horizon_days", "bootstrap_draws", "bootstrap_seed", "inner_cv_seed", "inner_folds",
          "lambda_grid", "max_genes", "patients", "deaths", "repeats", "stored_folds_equal_regeneration",
          "layers", "cohort_digest", "R", paste0("package_", packages),
          paste0("input_md5:", names(inputs)), paste0("input_md5:", predictions_path),
          paste0("source_md5:", source_files)),
  value = c(spec$version, spec$horizon, spec$bootstrap_draws, RESAMPLING$seed + spec$bootstrap_seed_offset,
            spec$inner_seed, spec$inner_folds, paste(signif(expr_spec$lambda, 6), collapse = " "),
            expr_spec$max_genes, nrow(patients), sum(patients$os_event), length(benchmark$repeats),
            folds_match, if (skip_expression) "covariate" else "covariate+expression", cohort_digest,
            as.character(getRversion()),
            vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)),
            unname(inputs), md5(predictions_path), md5(source_files)),
  stringsAsFactors = FALSE)

write_table(availability, "r3_baselines_availability.csv")
write_table(models_out, "r3_baselines_models.csv")
write_table(r3_published_scores(), "r3_baselines_published_scores.csv")
write_table(repeat_metrics, "r3_baselines_repeat_metrics.csv")
write_table(arm_table, "r3_baselines_summary.csv")
write_table(paired, "r3_baselines_paired.csv")
write_table(fold_audit, "r3_baselines_fold_audit.csv")
write_table(consistency, "r3_baselines_consistency.csv")
write_table(provenance, "r3_baselines_provenance.csv")
say(sprintf("Done in %.0f s (expression-layer fold time %.0f s). Tables written to %s.",
            proc.time()[["elapsed"]] - started, expression_seconds, table_dir))
