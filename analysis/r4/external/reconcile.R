# WP6 step 1: rebuild all 14 Round 3 transfer cells from the raw inputs and reconcile them with
# results/tables/r3_external_{metrics,flow}.csv. The cell assembly mirrors analysis/r3_external_run.R
# (a read-only dependency that writes its own tables, so it is not sourced). Patient-level files go to
# tmp/r4/external/ only.
source("analysis/r4/external/setup.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(SummarizedExperiment)
})
cache <- Sys.getenv("R4X_CACHE", file.path(R4X$scratch, "collapsed_cache.rds"))

model <- r3_check_model()
data <- r3_load_collapsed(model, cache = cache)
tr <- r3_tcga_training(model, data$tcga)
train_panel_ranks <- tr$ranks$values[model$panel, tr$train, drop = FALSE]
stopifnot(sum(tr$train) == 520L)

orient <- r4x_read(file.path(DIRS$tables, "r3_external_orientation.csv"))
orientation_status <- orient$detail[orient$item == "decision_sign"]
decided_sign <- if (grepl("^decided", orientation_status)) orient$estimate[orient$item == "decision_sign"] else NA_real_

cells <- list()
add_cell <- function(cohort, orientation, variant, label, terms = model$terms, covariates, collapsed, tag = NULL) {
  id <- paste(c(cohort, orientation, variant, tag), collapse = "|")
  cells[[id]] <<- list(id = id, cohort = cohort, orientation = orientation, variant = variant, label = label,
                       terms = terms, covariates = covariates, collapsed = collapsed)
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

cp <- r3_cptac_expression()
man <- cp$manifest[match(cp$file, cp$manifest$file_id), ]
stopifnot(identical(man$sample_submitter_id, cp$sample), !anyNA(man$case_submitter_id))
keep <- r3_cptac_select(cp$counts, cp$sample, man$case_submitter_id)
cp_case <- man$case_submitter_id[keep]
cp_counts <- cp$counts[, keep, drop = FALSE]
colnames(cp_counts) <- cp_case
cp_collapsed <- r3_collapse(cp_counts, r3_ensembl_symbols(model, rownames(cp_counts), exact = TRUE), model$universe)
cp_cov <- r3_cptac_covariates()
cp_cov <- cp_cov[match(cp_case, cp_cov$patient), ]
cp_cov$sample <- cp_case
rm(cp, cp_counts)
for (variant in r3_variants) {
  add_cell("CPTAC-3", "as_deposited", variant,
           if (variant == "H0") "primary_untouched" else "secondary_harmonization_check",
           covariates = cp_cov, collapsed = cp_collapsed)
}

dc <- r3_dartmouth_expression()
dcov <- r3_dartmouth_covariates()
stopifnot(all(dcov$sample %in% colnames(dc)), !anyDuplicated(dcov$sample))
dc <- dc[, dcov$sample, drop = FALSE]
d_collapsed <- r3_collapse(dc, r3_ensembl_symbols(model, rownames(dc)), model$universe)
rm(dc)
d1 <- dcov
d1$t_high <- 0
d2 <- dcov
d2$t_high <- dcov$stage_high
add_cell("Dartmouth", "as_deposited", "H0", "secondary_D1_T_omitted", terms = c("age", "grade_high"),
         covariates = d1, collapsed = d_collapsed, tag = "D1")
add_cell("Dartmouth", "as_deposited", "H0", "sensitivity_D2_stage_proxy_for_T", terms = model$terms,
         covariates = d2, collapsed = d_collapsed, tag = "D2")
stopifnot(length(cells) == 14L)

# Score every cell and hash the score files before any outcome is read.
support <- function(cov, terms) {
  ok <- is.finite(cov$age)
  if ("grade_high" %in% terms) ok <- ok & cov$grade_high %in% model$grade_support
  if ("t_high" %in% terms) ok <- ok & cov$t_high %in% model$t_support
  ok
}
ranks_cache <- list()
scored <- list()
md5 <- character()
for (cell in cells) {
  key <- paste(cell$cohort, cell$orientation, sep = "|")
  if (is.null(ranks_cache[[key]])) ranks_cache[[key]] <- r3_rank_cols(cell$collapsed)
  ranks <- ranks_cache[[key]]
  cov <- cell$covariates
  col_idx <- match(cov$sample, colnames(cell$collapsed))
  present <- !is.na(col_idx)
  mapped <- present
  mapped[present] <- ranks$valid[col_idx[present]]
  dat <- cov[mapped & support(cov, cell$terms), , drop = FALSE]
  cols_all <- col_idx[mapped]
  x_all <- r3_features(cell$variant, model, cell$collapsed[, cols_all, drop = FALSE],
                       ranks = list(values = ranks$values[, cols_all, drop = FALSE]),
                       train_panel_ranks = train_panel_ranks)
  x <- x_all[, dat$sample, drop = FALSE]
  scores <- r3_scores(model, dat, x, cell$terms)
  scores <- scores[order(scores$sample, method = "radix"), ]
  fname <- file.path(R4X$scores, paste0(gsub("[^A-Za-z0-9]+", "_", cell$id), "_scores.csv"))
  write_csv_atomic(scores, fname)
  scored[[cell$id]] <- scores
  md5[cell$id] <- unname(tools::md5sum(fname))
}

labels <- list(GSE29609 = r3_gse29609_labels(), "E-MTAB-1980" = r3_emtab_labels())
cl <- r3_cptac_labels()
labels[["CPTAC-3"]] <- data.frame(sample = cl$patient, os_time = cl$os_time, os_event = cl$os_event)
labels[["Dartmouth"]] <- r3_dartmouth_labels()

r3_metrics <- r4x_read(file.path(DIRS$tables, "r3_external_metrics.csv"))
r3_flow <- r4x_read(file.path(DIRS$tables, "r3_external_flow.csv"))
stopifnot(setequal(r3_metrics$cell, names(cells)), setequal(r3_flow$cell, names(cells)))
same <- function(a, b) abs(a - b) <= 5e-10 * pmax(1, abs(b))
rows <- list()
for (cell in cells) {
  dat <- transfer_join_labels(scored[[cell$id]], labels[[cell$cohort]])
  m <- transfer_metrics(dat)                       # the Round 2/3 function, same seed and draws
  fast <- r4x_paired_bootstrap(dat, draws = 1000L, seed = transfer_seed)   # independent implementation
  old <- r3_metrics[r3_metrics$cell == cell$id, ]
  old <- old[match(m$metric, old$metric), ]
  flow <- r3_flow[r3_flow$cell == cell$id, ]
  independent <- unname(fast$point[m$metric])
  q <- apply(fast$draws, 2L, stats::quantile, probs = c(0.025, 0.975))[, m$metric]
  rows[[cell$id]] <- data.frame(
    cell = cell$id, cohort = cell$cohort, orientation = cell$orientation, variant = cell$variant,
    analysis_label = cell$label, n = nrow(dat), events = sum(dat$os_event), comparable_pairs = m$comparable_pairs,
    metric = m$metric, r3_estimate = old$estimate, r4_estimate = m$estimate,
    abs_difference = abs(signif(m$estimate, 10) - old$estimate),
    estimate_reproduced = same(m$estimate, old$estimate),
    independent_estimate = independent, independent_agrees = same(independent, old$estimate),
    r3_lower = old$lower, r3_upper = old$upper, r4_lower = m$lower, r4_upper = m$upper,
    interval_reproduced = same(m$lower, old$lower) & same(m$upper, old$upper),
    independent_interval_agrees = same(unname(q[1L, ]), old$lower) & same(unname(q[2L, ]), old$upper),
    bootstrap_se = unname(apply(fast$draws, 2L, stats::sd)[m$metric]),
    interval_width = m$upper - m$lower,
    interval_excludes_zero = ifelse(m$metric == "delta_c", m$lower > 0 | m$upper < 0, NA),
    n_reproduced = nrow(dat) == old$n, events_reproduced = sum(dat$os_event) == old$events,
    score_md5 = unname(md5[cell$id]), score_md5_reproduced = unname(md5[cell$id]) == flow$score_md5,
    row.names = NULL)
}
out <- do.call(rbind, rows)
rownames(out) <- NULL
r4x_write(out, "reconciliation")
summary <- data.frame(
  cells = length(unique(out$cell)), rows = nrow(out),
  estimates_reproduced = sum(out$estimate_reproduced), intervals_reproduced = sum(out$interval_reproduced),
  independent_estimates_agree = sum(out$independent_agrees),
  independent_intervals_agree = sum(out$independent_interval_agrees),
  score_files_reproduced = sum(out$score_md5_reproduced[out$metric == "delta_c"]),
  max_abs_difference = max(out$abs_difference))
r4x_write(summary, "reconciliation_summary")
print(summary)
stopifnot(all(out$estimate_reproduced), all(out$n_reproduced), all(out$events_reproduced))

r4x_finish("reconcile", c(
  "analysis/functions/r2_transfer.R", "analysis/functions/r3_external_core.R",
  "analysis/functions/r3_external_inputs.R", "analysis/r4/external/functions.R",
  "analysis/r4/external/reconcile.R", "tmp/r2-transfer/locked_model.rds",
  "results/tables/r3_external_metrics.csv", "results/tables/r3_external_flow.csv",
  "results/tables/r3_external_orientation.csv", "results/tables/input_manifest.csv",
  "tmp/r3-external/cptac3/counts_unstranded.tsv.gz", "tmp/r3-external/cptac3/file_manifest.csv",
  "tmp/r3-external/cptac3/clinical_outcomes.csv",
  "tmp/r3-external/dartmouth/GSE337928_DCC_gene_counts.csv.gz", "tmp/r3-external/dartmouth/clinical_outcomes.csv"),
  seeds = transfer_seed, notes = if (identical(Sys.getenv("R4X_CACHE_STATE"), "cold")) "cold input cache" else "")
