# Round 4 WP1, part (a): pools, matched draws, external associations, reference distributions.
# Sourced by run.R. Order matters: draws are fixed and saved before any external outcome is read.

suppressPackageStartupMessages({
  library(dplyr)
  library(org.Hs.eg.db)
})

r4n_prepare <- function() {
  dir.create(r4n_tmp, recursive = TRUE, showWarnings = FALSE)
  observed <- r4n_observed_lists()
  tcga <- r4n_tcga_pools()
  pools <- tcga$pools
  ids <- unique(unlist(lapply(pools, function(p) p$gene_id)))
  r4n_say("Loading TCGA VST for ", length(ids), " pool genes.")
  vst <- r4n_tcga_abundance(ids)
  abundance <- rowMeans(vst)
  variability <- sqrt(rowSums((vst - abundance)^2) / (ncol(vst) - 1L))

  r4n_say("Reading external gene identifiers (mapping flags).")
  em <- r4n_emtab_expression()
  # A symbol is mapped when stage 24 would find a row for it.
  em_symbols <- unique(em$map$SYMBOL[em$map$REFSEQ %in% em$raw$refseq])
  gse_symbols <- rownames(r4n_gse29609_expression())

  pools <- lapply(pools, function(p) {
    p$abundance <- unname(abundance[p$gene_id])
    p$variability <- unname(variability[p$gene_id])
    p$abs_stat <- abs(p$statistic)
    p$tcga_sign <- sign(p$log_hr)
    p$mapped_emtab <- p$symbol %in% em_symbols
    p$mapped_gse <- p$symbol %in% gse_symbols
    r4n_add_strata(p)
  })

  draws <- list()
  relaxation <- balance <- list()
  stream <- 0L
  for (list_name in names(observed)) {
    for (pool_name in names(pools)) {
      pool <- pools[[pool_name]]
      obs_rows <- match(observed[[list_name]]$gene_id, pool$gene_id)
      stopifnot(!anyNA(obs_rows))
      size <- length(obs_rows)
      for (scheme in c("uniform", "matched", "matched_excluding_observed", "matched_nearest_statistic")) {
        stream <- stream + 1L
        seed <- r4n_stream_seed(stream)
        if (scheme == "uniform") {
          m <- r4n_draw_uniform(seq_len(nrow(pool)), size, r4n_lists_per_scheme, seed)
        } else {
          drop_observed <- scheme == "matched_excluding_observed"
          banned <- match(observed$hydra23$gene_id, pool$gene_id)
          cand <- if (scheme == "matched_nearest_statistic") {
            lapply(obs_rows, r4n_nearest, pool = pool)
          } else {
            lapply(obs_rows, r4n_candidates, pool = pool, min_cell = r4n_min_cell,
                   banned = if (drop_observed) banned else integer(0))
          }
          m <- r4n_draw_matched(lapply(cand, `[[`, "rows"), r4n_lists_per_scheme, seed)
          relaxation[[length(relaxation) + 1L]] <- data.frame(
            list = list_name, pool = pool_name, scheme = scheme,
            symbol = observed[[list_name]]$symbol, mapping_emtab_gse = pool$mapping[obs_rows],
            relaxation_level = vapply(cand, `[[`, integer(1), "level"),
            candidates = vapply(cand, function(x) length(x$rows), integer(1)))
        }
        overlap <- rowSums(matrix(as.vector(m) %in% obs_rows, nrow(m)))
        for (covariate in c("abundance", "variability", "abs_stat", "mapped_emtab", "mapped_gse")) {
          values <- as.numeric(pool[[covariate]])
          null_means <- rowMeans(matrix(values[as.vector(m)], nrow(m)))
          sd_pool <- stats::sd(values)
          balance[[length(balance) + 1L]] <- data.frame(
            list = list_name, pool = pool_name, scheme = scheme, covariate = covariate,
            observed_mean = mean(values[obs_rows]), null_mean = mean(null_means),
            null_mean_q025 = unname(stats::quantile(null_means, 0.025)),
            null_mean_q975 = unname(stats::quantile(null_means, 0.975)),
            pool_mean = mean(values), pool_sd = sd_pool,
            standardized_difference = (mean(values[obs_rows]) - mean(null_means)) / sd_pool,
            mean_observed_genes_in_null_list = mean(overlap), seed = seed)
        }
        draws[[paste(list_name, pool_name, scheme, sep = "|")]] <- list(idx = m, seed = seed)
      }
    }
  }
  saveRDS(list(observed = observed, pools = pools, draws = draws),
          file.path(r4n_tmp, "draws.rds"))
  r4n_write(do.call(rbind, balance), "r4_nulls_matching_balance.csv")
  r4n_write(do.call(rbind, relaxation), "r4_nulls_matching_relaxation.csv")
  flow <- tcga$flow
  for (pool_name in names(pools)) {
    p <- pools[[pool_name]]
    flow <- rbind(flow, data.frame(
      step = paste(pool_name, c("pool genes", "mapped in E-MTAB-1980", "mapped in GSE29609")),
      n = c(nrow(p), sum(p$mapped_emtab), sum(p$mapped_gse))))
  }
  r4n_write(flow, "r4_nulls_pool_flow.csv")
  r4n_say("Draws fixed and balance written.")
  invisible(NULL)
}

# ---- External associations, computed once (reads outcomes) ----

r4n_fit_gene <- function(x, time, event) {
  d <- data.frame(time = time, event = event, expression = as.numeric(scale(x)))
  fit <- tryCatch(suppressWarnings(coxph(Surv(time, event) ~ expression, data = d)),
                  error = function(e) NULL)
  if (is.null(fit)) return(c(NA_real_, NA_real_, NA_real_))
  s <- summary(fit)$coefficients["expression", ]
  c(unname(stats::coef(fit)), unname(s["se(coef)"]), unname(s["Pr(>|z|)"]))
}

r4n_cohort_associations <- function(cohort, expr, clinical, symbols) {
  present <- symbols %in% rownames(expr)
  out <- matrix(NA_real_, length(symbols), 3L)
  for (i in which(present)) {
    out[i, ] <- r4n_fit_gene(expr[symbols[i], clinical$sample], clinical$time, clinical$event)
  }
  data.frame(symbol = symbols, cohort = cohort, present = present,
             n = nrow(clinical), events = sum(clinical$event, na.rm = TRUE),
             log_hr = out[, 1], se = out[, 2], p_value = out[, 3])
}

r4n_associations <- function() {
  state <- readRDS(file.path(r4n_tmp, "draws.rds"))
  symbols <- sort(unique(unlist(lapply(state$pools, function(p) p$symbol))), method = "radix")

  # Same patients as analysis/24_funnel_ablations.R.
  gse <- readRDS(file.path(DIRS$processed, "gse29609_series_matrix.rds"))
  pheno <- Biobase::pData(gse)
  gse_clinical <- data.frame(sample = rownames(pheno),
    time = as.numeric(pheno[["survival time:ch1"]]),
    event = as.numeric(pheno[["death (1=yes, 0=no):ch1"]]))
  em_clinical <- readxl::read_excel(file.path(DIRS$raw, "arrayexpress", "E-MTAB-1980",
                                              "supplementary_table_1.xlsx"), sheet = 1, skip = 1)
  em_clinical <- data.frame(sample = as.character(em_clinical[["sample ID"]]),
    time = as.numeric(em_clinical[["observation period (month)"]]),
    event = as.integer(tolower(as.character(em_clinical[["outcome"]])) == "dead"),
    subtype = as.character(em_clinical[["gene expression profile"]]))
  em_clinical <- em_clinical[which(em_clinical$subtype %in% c("ccA", "ccB") &
                                     is.finite(em_clinical$time) & em_clinical$time > 0), ]

  r4n_say("Fitting ", length(symbols), " genes in two external cohorts.")
  em_expr <- r4n_emtab_collapse(r4n_emtab_expression(), symbols, em_clinical$sample)
  assoc <- rbind(
    r4n_cohort_associations("E-MTAB-1980", em_expr, em_clinical, symbols),
    r4n_cohort_associations("GSE29609", r4n_gse29609_expression(), gse_clinical, symbols))
  r4n_write(assoc, "r4_nulls_external_gene_associations.csv")
  invisible(assoc)
}

# ---- Reference distributions ----

r4n_orientations <- data.frame(
  cell = c("E-MTAB-1980", "GSE29609_deposited", "GSE29609_reversed"),
  cohort = c("E-MTAB-1980", "GSE29609", "GSE29609"),
  orientation = c(1, 1, -1))
r4n_metrics <- c(direction_concordance = "n_same", nominal_support = "n_nominal",
                 within_list_bh_support = "n_bh")

r4n_pool_assoc <- function(assoc, pool, cohort) {
  a <- assoc[assoc$cohort == cohort, ]
  a <- a[match(pool$symbol, a$symbol), ]
  stopifnot(!anyNA(a$symbol),
            identical(as.logical(a$present),
                      if (cohort == "GSE29609") pool$mapped_gse else pool$mapped_emtab))
  a
}

r4n_reference_distributions <- function() {
  state <- readRDS(file.path(r4n_tmp, "draws.rds"))
  assoc <- r4n_read("r4_nulls_external_gene_associations.csv")
  summary_rows <- hist_rows <- observed_rows <- list()
  null_stats <- list()
  for (key in names(state$draws)) {
    parts <- strsplit(key, "|", fixed = TRUE)[[1]]
    list_name <- parts[1]; pool_name <- parts[2]; scheme <- parts[3]
    pool <- state$pools[[pool_name]]
    obs_rows <- match(state$observed[[list_name]]$gene_id, pool$gene_id)
    idx <- state$draws[[key]]$idx
    for (o in seq_len(nrow(r4n_orientations))) {
      cell <- r4n_orientations$cell[o]
      a <- r4n_pool_assoc(assoc, pool, r4n_orientations$cohort[o])
      obs <- r4n_list_stats(matrix(obs_rows, 1L), a, pool$tcga_sign, r4n_orientations$orientation[o])
      null <- r4n_list_stats(idx, a, pool$tcga_sign, r4n_orientations$orientation[o])
      null_stats[[paste(key, cell, sep = "|")]] <- null
      for (metric in names(r4n_metrics)) {
        column <- r4n_metrics[[metric]]
        stopifnot(all(null$n_mapped > 0))
        ref <- r4n_reference(obs[[column]] / obs$n_mapped, null[[column]] / null$n_mapped)
        summary_rows[[length(summary_rows) + 1L]] <- cbind(
          data.frame(list = list_name, pool = pool_name, scheme = scheme, cell = cell, metric = metric,
                     role = if (!scheme %in% c("uniform", "matched")) "descriptive_sensitivity" else
                       if (list_name == "hydra22") "primary" else "secondary",
                     list_size = length(obs_rows), observed_count = obs[[column]],
                     observed_mapped = obs$n_mapped, null_mapped_mean = mean(null$n_mapped),
                     null_mapped_min = min(null$n_mapped), null_mapped_max = max(null$n_mapped),
                     null_count_mean = mean(null[[column]])),
          ref, data.frame(seed = state$draws[[key]]$seed))
        tab <- table(null[[column]], null$n_mapped)
        cells <- as.data.frame(tab, stringsAsFactors = FALSE)
        cells <- cells[cells$Freq > 0, ]
        hist_rows[[length(hist_rows) + 1L]] <- data.frame(
          list = list_name, pool = pool_name, scheme = scheme, cell = cell, metric = metric,
          count = as.integer(cells$Var1), mapped = as.integer(cells$Var2), draws = cells$Freq)
      }
    }
  }
  summary <- do.call(rbind, summary_rows)
  r4n_write(summary, "r4_nulls_reference_summary.csv")
  r4n_write(do.call(rbind, hist_rows), "r4_nulls_reference_histogram.csv")
  saveRDS(null_stats, file.path(r4n_tmp, "null_stats.rds"))
  r4n_say("Reference distributions written: ", nrow(summary), " rows.")
  invisible(summary)
}

# ---- Residual gene correlation (descriptive; first 1,000 lists per scheme) ----

r4n_correlation_diagnostic <- function(n_lists = 1000L) {
  state <- readRDS(file.path(r4n_tmp, "draws.rds"))
  ids <- unique(unlist(lapply(state$pools, function(p) p$gene_id)))
  vst <- r4n_tcga_abundance(ids)
  rows <- list()
  for (key in names(state$draws)) {
    parts <- strsplit(key, "|", fixed = TRUE)[[1]]
    pool <- state$pools[[parts[2]]]
    obs <- r4n_correlation_summary(vst[state$observed[[parts[1]]]$gene_id, ])
    idx <- state$draws[[key]]$idx[seq_len(n_lists), , drop = FALSE]
    null <- t(vapply(seq_len(n_lists), function(i) {
      r4n_correlation_summary(vst[pool$gene_id[idx[i, ]], ])
    }, numeric(2)))
    for (measure in colnames(null)) {
      rows[[length(rows) + 1L]] <- cbind(
        data.frame(list = parts[1], pool = parts[2], scheme = parts[3], measure = measure),
        r4n_reference(obs[[measure]], null[, measure]))
    }
  }
  r4n_write(do.call(rbind, rows), "r4_nulls_gene_correlation.csv")
  invisible(NULL)
}

# ---- Observed statistics against the existing result tables ----

r4n_reproduction_checks <- function() {
  assoc <- r4n_read("r4_nulls_external_gene_associations.csv")
  summary <- r4n_read("r4_nulls_reference_summary.csv")
  checks <- list()
  add <- function(check, expected, observed, tolerance = 0) {
    ok <- length(expected) == length(observed) && !anyNA(expected) && !anyNA(observed) &&
      max(abs(expected - observed)) <= tolerance
    checks[[length(checks) + 1L]] <<- data.frame(
      check = check, n_values = length(expected), max_abs_difference = max(abs(expected - observed)),
      tolerance = tolerance, passed = ok)
  }
  for (cohort in c("E-MTAB-1980", "GSE29609")) {
    file <- if (cohort == "GSE29609") "external_survival_gse29609.csv" else "external_survival_emtab1980.csv"
    old <- r4n_read(file)
    old <- old[old$external_present, ]
    new <- assoc[assoc$cohort == cohort, ]
    new <- new[match(old$symbol, new$symbol), ]
    add(paste(cohort, "log hazard ratios of the 23-gene list"), old$external_log_hr, new$log_hr, 1e-8)
    add(paste(cohort, "p values of the 23-gene list"), old$external_p_value, new$p_value, 1e-8)
  }
  funnel <- r4n_read("funnel_external_summary.csv")
  funnel <- funnel[funnel$rule == "complete_rule", ]
  pick <- function(cell, metric, list = "hydra22") {
    x <- summary[summary$list == list & summary$pool == "reproducible_deg" & summary$scheme == "uniform" &
                   summary$cell == cell & summary$metric == metric, ]
    c(x$observed_count, x$observed_mapped)
  }
  for (cell in c("E-MTAB-1980", "GSE29609_deposited")) {
    f <- funnel[funnel$cohort == sub("_deposited", "", cell), ]
    add(paste(cell, "funnel same-direction count and mapped, 22 genes"),
        c(f$same_direction, f$present), pick(cell, "direction_concordance"))
    add(paste(cell, "funnel same-direction BH count, 22 genes"),
        f$same_direction_fdr, pick(cell, "within_list_bh_support")[1])
  }
  em <- r4n_read("external_survival_emtab1980_summary.csv")
  value <- function(t, m) t$value[t$metric == m]
  add("E-MTAB-1980 same-direction nominal count, 23 genes",
      value(em, "same_direction_nominal_candidates"), pick("E-MTAB-1980", "nominal_support", "hydra23")[1])
  add("E-MTAB-1980 same-direction BH count, 23 genes",
      value(em, "same_direction_fdr_candidates"), pick("E-MTAB-1980", "within_list_bh_support", "hydra23")[1])
  views <- r4n_read("gse29609_orientation_views.csv")
  views <- views[views$external_present, ]
  add("GSE29609 reversed same-direction count and mapped, 23 genes",
      c(sum(views$sign_reversed_same_direction), nrow(views)),
      pick("GSE29609_reversed", "direction_concordance", "hydra23"))
  out <- do.call(rbind, checks)
  r4n_write(out, "r4_nulls_reproduction_checks.csv")
  if (!all(out$passed)) stop("Observed statistics do not reproduce existing results.")
  r4n_say("All ", nrow(out), " reproduction checks passed.")
  invisible(out)
}
