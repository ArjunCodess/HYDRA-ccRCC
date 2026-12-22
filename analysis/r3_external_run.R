# Round 3-B: untouched-cohort evaluation and cross-platform harmonization of the locked Round 2 score.
#   Rscript analysis/r3_external_run.R [--smoke] [--skip cptac,dartmouth]
# Spec: docs/R3_EXTERNAL.md (sections 1.3 to 1.7). All scores are written and hashed before any
# outcome field is joined. Patient-level files go to tmp/r3-external/; only aggregates are published.
args <- commandArgs(trailingOnly = TRUE)
invisible(compiler::enableJIT(0L))
if (identical(args, "--smoke")) {
  source("analysis/tests/test_r3_external.R")
  quit(save = "no")
}
skip <- character()
if (length(args) == 2L && identical(args[1L], "--skip")) {
  skip <- strsplit(args[2L], ",", fixed = TRUE)[[1L]]
} else if (length(args)) {
  stop("Usage: Rscript analysis/r3_external_run.R [--smoke] [--skip cptac,dartmouth]")
}
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_transfer.R")
source("analysis/functions/r3_external_core.R")
source("analysis/functions/r3_external_inputs.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(SummarizedExperiment)
})
start <- proc.time()[["elapsed"]]
scratch <- "tmp/r3-external/scores"
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
dartmouth_expect <- c("GSE337928_DCC_gene_counts.csv.gz" = "510d4400572dc7fd53e49361b4ac03cefa02f7d0b85b8536e622ca9f447f7cb7",
                      "GSE337928_series_matrix.txt.gz" = "755bce7c709081cec86941b27b7df0d6673b8a151db414c7983d2cfa6d21540b")

model <- r3_check_model()
data <- r3_load_collapsed(model)
tr <- r3_tcga_training(model, data$tcga)
train_panel_ranks <- tr$ranks$values[model$panel, tr$train, drop = FALSE]
train_x <- (train_panel_ranks - model$center) / model$scale
stopifnot(sum(tr$train) == 520L)

orient <- read.csv(file.path(DIRS$tables, "r3_external_orientation.csv"), stringsAsFactors = FALSE)
decision_row <- orient[orient$item == "decision_sign", ]
orientation_status <- decision_row$detail
decided_sign <- if (grepl("^decided", orientation_status)) decision_row$estimate else NA_real_
message("Orientation rule status: ", orientation_status, "; sign: ", decided_sign)

# ---- Assemble cells (cohort, orientation, variant, analysis label) --------------------------------
cells <- list()
add_cell <- function(cohort, orientation, variant, label, terms = model$terms, covariates, collapsed, tag = NULL) {
  id <- paste(c(cohort, orientation, variant, tag), collapse = "|")
  cells[[id]] <<- list(id = id, cohort = cohort, orientation = orientation, variant = variant, label = label,
                       terms = terms, covariates = covariates, collapsed = collapsed)
}
support <- function(cov, terms) {
  ok <- is.finite(cov$age)
  if ("grade_high" %in% terms) ok <- ok & cov$grade_high %in% model$grade_support
  if ("t_high" %in% terms) ok <- ok & cov$t_high %in% model$t_support
  ok
}

gse <- data$gse29609
em <- data$emtab1980
for (variant in r3_variants) {
  for (o in c("as_deposited", "flipped")) {
    sign <- if (o == "flipped") -1 else 1
    chosen <- !is.na(decided_sign) && sign == decided_sign
    label <- if (variant == "H0" && o == "as_deposited") "R2_replication"
             else if (variant == "H1" && !is.na(decided_sign) && chosen) "primary_harmonization_decided_orientation"
             else if (variant == "H1" && is.na(decided_sign) && o == "as_deposited") "primary_harmonization_orientation_unresolved"
             else "sensitivity"
    add_cell("GSE29609", o, variant, label, covariates = gse$covariates,
             collapsed = r3_orient(gse$collapsed, sign))
  }
  add_cell("E-MTAB-1980", "as_deposited", variant,
           if (variant == "H0") "R2_replication" else if (variant == "H1") "primary_harmonization" else "sensitivity",
           covariates = em$covariates, collapsed = em$collapsed)
}

# CPTAC-3 (GDC STAR counts, same pipeline as TCGA).
cptac_flow <- NULL
if (!"cptac" %in% skip) {
  cp <- r3_cptac_expression()
  man <- cp$manifest[match(cp$file, cp$manifest$file_id), ]
  stopifnot(identical(man$sample_submitter_id, cp$sample), !anyNA(man$case_submitter_id))
  keep <- r3_cptac_select(cp$counts, cp$sample, man$case_submitter_id)
  cp_samples <- cp$sample[keep]
  cp_case <- man$case_submitter_id[keep]
  cp_counts <- cp$counts[, keep, drop = FALSE]
  colnames(cp_counts) <- cp_case
  cp_collapsed <- r3_collapse(cp_counts, r3_ensembl_symbols(model, rownames(cp_counts), exact = TRUE), model$universe)
  cp_cov <- r3_cptac_covariates()
  cp_cov <- cp_cov[match(cp_case, cp_cov$patient), ]
  cp_cov$sample <- cp_case
  cptac_flow <- data.frame(n_cohort_cases_pdc = nrow(read.csv("tmp/r3-external/cptac3/pdc_membership.csv")),
                           n_primary_tumor_files = ncol(cp$counts), n_patients_with_expression = length(unique(man$case_submitter_id)),
                           n_selected = length(keep), n_workflow_versions = length(unique(man$workflow_version)),
                           n_genes = nrow(cp$counts),
                           n_universe_symbols_covered = sum(rowSums(!is.na(cp_collapsed)) > 0),
                           n_tcga_patient_overlap = length(intersect(cp_case, data$tcga$covariates$patient)))
  rm(cp, cp_counts)
  for (variant in r3_variants) {
    add_cell("CPTAC-3", "as_deposited", variant,
             if (variant == "H0") "primary_untouched" else "secondary_harmonization_check",
             covariates = cp_cov, collapsed = cp_collapsed)
  }
}

# Dartmouth (GSE337928), documented deviations D0, D1, D2.
dart_flow <- NULL
if (!"dartmouth" %in% skip) {
  dsum <- read.csv("tmp/r3-external/dartmouth/download_summary.csv", stringsAsFactors = FALSE)
  for (name in names(dartmouth_expect)) {
    got <- dsum$value[dsum$item == paste0("sha256_", name)]
    if (!identical(got, unname(dartmouth_expect[name]))) stop("Dartmouth input checksum mismatch: ", name)
  }
  dc <- r3_dartmouth_expression()
  dcov <- r3_dartmouth_covariates()
  stopifnot(all(dcov$sample %in% colnames(dc)), !anyDuplicated(dcov$sample))
  dc <- dc[, dcov$sample, drop = FALSE]
  d_collapsed <- r3_collapse(dc, r3_ensembl_symbols(model, rownames(dc)), model$universe)
  dart_flow <- data.frame(n_tumor_samples = ncol(dc), n_genes = nrow(dc),
                          n_universe_symbols_covered = sum(rowSums(!is.na(d_collapsed)) > 0),
                          n_panel_genes_covered = sum(model$panel %in% rownames(d_collapsed)[rowSums(!is.na(d_collapsed)) > 0]))
  rm(dc)
  d1 <- dcov
  d1$t_high <- 0
  d2 <- dcov
  d2$t_high <- dcov$stage_high
  add_cell("Dartmouth", "as_deposited", "H0", "secondary_D1_T_omitted", terms = c("age", "grade_high"),
           covariates = d1, collapsed = d_collapsed, tag = "D1")
  add_cell("Dartmouth", "as_deposited", "H0", "sensitivity_D2_stage_proxy_for_T", terms = model$terms,
           covariates = d2, collapsed = d_collapsed, tag = "D2")
}

# ---- Score every cell, write and hash score files (no outcomes read so far) ------------------------
ranks_cache <- list()
scored <- list()
diagnostics <- list()
flow <- list()
for (cell in cells) {
  key <- paste(cell$cohort, cell$orientation, sep = "|")
  if (is.null(ranks_cache[[key]])) ranks_cache[[key]] <- r3_rank_cols(cell$collapsed)
  ranks <- ranks_cache[[key]]
  cov <- cell$covariates
  col_idx <- match(cov$sample, colnames(cell$collapsed))
  present <- !is.na(col_idx)
  mapped <- present
  mapped[present] <- ranks$valid[col_idx[present]]
  supported <- support(cov, cell$terms)
  use <- mapped & supported
  dat <- cov[use, , drop = FALSE]
  # Cohort-level harmonization statistics use every sample with a complete rank vector (pre-registered),
  # then the scored subset is taken.
  cols_all <- col_idx[mapped]
  x_all <- r3_features(cell$variant, model, cell$collapsed[, cols_all, drop = FALSE],
                       ranks = list(values = ranks$values[, cols_all, drop = FALSE]),
                       train_panel_ranks = train_panel_ranks)
  x <- x_all[, dat$sample, drop = FALSE]
  attr(x, "n_panel_present") <- attr(x_all, "n_panel_present")
  scores <- r3_scores(model, dat, x, cell$terms)
  scores <- scores[order(scores$sample, method = "radix"), ]
  fname <- file.path(scratch, paste0(gsub("[^A-Za-z0-9]+", "_", cell$id), "_scores.csv"))
  write_csv_atomic(scores, fname)
  scored[[cell$id]] <- scores
  diagnostics[[cell$id]] <- cbind(cell = cell$id, cohort = cell$cohort, orientation = cell$orientation,
                                  variant = cell$variant, r3_feature_diagnostics(x, train_x),
                                  n_panel_present = attr(x, "n_panel_present"))
  flow[[cell$id]] <- data.frame(cell = cell$id, cohort = cell$cohort, orientation = cell$orientation,
                                variant = cell$variant, analysis_label = cell$label,
                                n_covariate_rows = nrow(cov), n_with_expression = sum(present),
                                n_valid_rank_vector = sum(mapped), n_unsupported_covariates = sum(mapped & !supported),
                                n_scored = nrow(scores), score_md5 = unname(tools::md5sum(fname)))
}

# Round 2 replication check (scores only; still no outcomes).
r2_check <- list()
for (cohort in c("GSE29609", "E-MTAB-1980")) {
  old <- read.csv(file.path("tmp/r2-transfer", paste0(cohort, "_scores.csv")), stringsAsFactors = FALSE)
  new <- scored[[paste(cohort, "as_deposited", "H0", sep = "|")]]
  new <- new[match(old$sample, new$sample), ]
  r2_check[[cohort]] <- data.frame(cohort = cohort, n_old = nrow(old), n_new = sum(!is.na(new$sample)),
                                   max_abs_diff_clinical = max(abs(new$clinical_lp - old$clinical_lp)),
                                   max_abs_diff_augmented = max(abs(new$augmented_lp - old$augmented_lp)))
  stopifnot(r2_check[[cohort]]$n_old == r2_check[[cohort]]$n_new,
            r2_check[[cohort]]$max_abs_diff_augmented < 1e-9, r2_check[[cohort]]$max_abs_diff_clinical < 1e-9)
}
message("Round 2 scores reproduced by H0 as_deposited within 1e-9.")

# ---- Join outcomes and evaluate ---------------------------------------------------------------------
labels <- list(GSE29609 = r3_gse29609_labels(), "E-MTAB-1980" = r3_emtab_labels())
if (!"cptac" %in% skip) {
  cl <- r3_cptac_labels()
  labels[["CPTAC-3"]] <- data.frame(sample = cl$patient, os_time = cl$os_time, os_event = cl$os_event)
}
if (!"dartmouth" %in% skip) labels[["Dartmouth"]] <- r3_dartmouth_labels()
metrics <- list()
for (cell in cells) {
  s <- scored[[cell$id]]
  lab <- labels[[cell$cohort]]
  stopifnot(transfer_ids_valid(lab$sample), all(s$sample %in% lab$sample))
  dat <- transfer_join_labels(s, lab)
  i <- match(cell$id, names(flow))
  flow[[i]]$n_valid_outcome_rows <- sum(is.finite(lab$os_time[match(s$sample, lab$sample)]) &
                                          lab$os_time[match(s$sample, lab$sample)] > 0 &
                                          lab$os_event[match(s$sample, lab$sample)] %in% 0:1)
  flow[[i]]$n_paired <- nrow(dat)
  flow[[i]]$n_events_paired <- sum(dat$os_event)
  m <- transfer_metrics(dat)
  metrics[[cell$id]] <- cbind(cell = cell$id, cohort = cell$cohort, orientation = cell$orientation,
                              variant = cell$variant, analysis_label = cell$label,
                              orientation_rule_status = orientation_status, n = nrow(dat),
                              events = sum(dat$os_event), m, seed = r3_boot_seed)
}
metrics <- do.call(rbind, metrics)
rownames(metrics) <- NULL
# transfer_metrics() reports the draws it kept; none may have been dropped.
stopifnot(all(metrics$valid_draws == metrics$draws))

# Round 2 numbers next to the replicated H0 as_deposited rows.
r2 <- read.csv(file.path(DIRS$tables, "r2_transfer_metrics.csv"), stringsAsFactors = FALSE)
metrics$r2_delta_c <- NA_real_
for (cohort in c("GSE29609", "E-MTAB-1980")) {
  j <- metrics$cohort == cohort & metrics$orientation == "as_deposited" & metrics$variant == "H0" &
    metrics$metric == "delta_c"
  ref <- r2$estimate[r2$cohort == cohort & r2$metric == "delta_c"]
  metrics$r2_delta_c[j] <- ref
  stopifnot(length(ref) == 1L, abs(metrics$estimate[j] - ref) < 1e-9)
}

num <- function(d) {
  for (n in names(d)) if (is.numeric(d[[n]])) d[[n]] <- signif(d[[n]], 10)
  d
}
flow <- do.call(rbind, flow)
rownames(flow) <- NULL
if (!is.null(cptac_flow)) write_csv_atomic(cptac_flow, file.path(DIRS$tables, "r3_external_cptac3_flow.csv"))
if (!is.null(dart_flow)) write_csv_atomic(dart_flow, file.path(DIRS$tables, "r3_external_dartmouth_flow.csv"))
write_csv_atomic(num(metrics), file.path(DIRS$tables, "r3_external_metrics.csv"))
write_csv_atomic(flow, file.path(DIRS$tables, "r3_external_flow.csv"))
write_csv_atomic(num(do.call(rbind, diagnostics)), file.path(DIRS$tables, "r3_external_harmonization_diagnostics.csv"))
write_csv_atomic(num(do.call(rbind, r2_check)), file.path(DIRS$tables, "r3_external_r2_replication_check.csv"))
variants <- data.frame(
  variant = c("H0", "H1", "H2"),
  definition = c("Round 2 within-sample percentile ranks over the shared universe",
                 "Within-gene cross-sample percentile mapped to the TCGA training quantile of that panel gene",
                 "Within-gene cohort z-score (location-scale)"),
  uses_other_patients_in_cohort = c(FALSE, TRUE, TRUE),
  n_variants_evaluated_against_outcomes_per_array_cohort = 3L,
  gse29609_orientations_evaluated = c(2L, 2L, 2L))
write_csv_atomic(variants, file.path(DIRS$tables, "r3_external_variants.csv"))
message(sprintf("R3 external run finished in %.1f seconds.", proc.time()[["elapsed"]] - start))
