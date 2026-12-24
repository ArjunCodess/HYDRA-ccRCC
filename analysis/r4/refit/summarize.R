# Aggregation, Monte Carlo error, stability diagnostics, checks and figures for WP4.
# Point estimates and intervals are r3_summarize()'s, unchanged. Not part of the
# checkpoint key: nothing here touches a fit.

r4_read_records <- function(directory, ids, key, streams) {
  lapply(ids, function(d) {
    record <- r3_read_record(r3_draw_path(directory, d), c(key, list(draw = d, stream = streams[[d + 1L]])))
    if (is.null(record)) stop("Draw record ", d, " is missing or has a different key in ", directory, ".")
    record
  })
}

r4_rows <- function(records) do.call(rbind, lapply(records, `[[`, "row"))

r4_with_seed <- function(seed, expr) {
  old_kind <- RNGkind()
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = globalenv())
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  force(expr)
}

r4_rerun_ids <- function(r4) r4_with_seed(r4$seed_new, sort(sample.int(r4$draws, r4$rerun_draws)))

# ---- estimators with Monte Carlo error ------------------------------------------

r4_valid_rows <- function(boot, arm, metric) {
  needed <- c(outer(c("boot", "orig", "oob"), c(arm, "clinical"),
                    function(s, a) paste0(s, "_", a, "_", metric)))
  boot[boot$status == "ok" & Reduce(`&`, lapply(needed, function(n) is.finite(boot[[n]]))), , drop = FALSE]
}

# Monte Carlo standard errors from the finite number of draws. Estimates: the
# analytic mean SE for Harrell, .632 and OOB, a delete-one-draw jackknife for
# .632+. Interval limits: resampling the draws.
r4_mc_errors <- function(full, draws, arm, metric, gamma, spec, r4) {
  col <- function(set, a) paste0(set, "_", a, "_", metric)
  apparent <- full[[col("orig", arm)]] - full[[col("orig", "clinical")]]
  d_boot <- draws[[col("boot", arm)]] - draws[[col("boot", "clinical")]]
  d_orig <- draws[[col("orig", arm)]] - draws[[col("orig", "clinical")]]
  d_oob <- draws[[col("oob", arm)]] - draws[[col("oob", "clinical")]]
  b <- nrow(draws)
  plus <- function(a, oob) {
    app <- full[[col("orig", a)]]
    if (metric == "c") 1 - r3_632plus_loss(1 - app, 1 - oob, 0.5)
    else r3_632plus_loss(app, oob, gamma[[a]])
  }
  oob_arm <- draws[[col("oob", arm)]]
  oob_clin <- draws[[col("oob", "clinical")]]
  leave_one <- vapply(seq_len(b), function(i) {
    plus(arm, mean(oob_arm[-i])) - plus("clinical", mean(oob_clin[-i]))
  }, numeric(1))
  jackknife_se <- sqrt((b - 1) / b * sum((leave_one - mean(leave_one))^2))

  alpha <- (1 - spec$interval_level) / 2
  probs <- c(alpha, 1 - alpha)
  indices <- r4_with_seed(r4$seed_new, matrix(sample.int(b, b * r4$mc_resamples, replace = TRUE), b))
  replicates <- apply(indices, 2L, function(i) {
    boot_q <- stats::quantile(d_boot[i], probs, names = FALSE, type = 7)
    estimates <- c(harrell = apparent - mean(d_boot[i] - d_orig[i]),
                   b632 = 0.368 * apparent + 0.632 * mean(d_oob[i]),
                   plus = plus(arm, mean(oob_arm[i])) - plus("clinical", mean(oob_clin[i])))
    c(boot_q - (apparent - estimates[["harrell"]]), boot_q - (apparent - estimates[["b632"]]),
      boot_q - (apparent - estimates[["plus"]]),
      stats::quantile(d_oob[i], probs, names = FALSE, type = 7))
  })
  limits <- matrix(apply(replicates, 1L, stats::sd), ncol = 2L, byrow = TRUE)
  data.frame(
    estimator = c("apparent", "harrell_optimism_corrected", "bootstrap_632", "bootstrap_632plus", "oob_mean"),
    estimate_mc_se = c(NA, stats::sd(d_boot - d_orig) / sqrt(b), 0.632 * stats::sd(d_oob) / sqrt(b),
                       jackknife_se, stats::sd(d_oob) / sqrt(b)),
    interval_low_mc_se = c(NA, limits[, 1]),
    interval_high_mc_se = c(NA, limits[, 2]),
    stringsAsFactors = FALSE
  )
}

# Round 3 estimates and intervals on draws 1..k, with Monte Carlo errors.
r4_estimates <- function(rows, gamma, spec, r4, k) {
  rows <- rows[rows$draw <= k, , drop = FALSE]
  summary <- r3_summarize(rows, gamma, spec)
  full <- rows[rows$draw == 0L, , drop = FALSE]
  boot <- rows[rows$draw > 0L, , drop = FALSE]
  out <- do.call(rbind, lapply(split(summary, factor(paste(summary$contrast, summary$metric),
                                                     unique(paste(summary$contrast, summary$metric)))),
                               function(piece) {
    arm <- sub("_minus_clinical", "", piece$contrast[1])
    if (piece$estimator[1] == "not_reported") {
      piece$estimate_mc_se <- piece$interval_low_mc_se <- piece$interval_high_mc_se <- NA_real_
      return(piece)
    }
    valid <- r4_valid_rows(boot, arm, piece$metric[1])
    errors <- r4_mc_errors(full, valid, arm, piece$metric[1], gamma, spec, r4)
    m <- match(piece$estimator, errors$estimator)
    piece$estimate_mc_se <- errors$estimate_mc_se[m]
    piece$interval_low_mc_se <- errors$interval_low_mc_se[m]
    piece$interval_high_mc_se <- errors$interval_high_mc_se[m]
    piece
  }))
  rownames(out) <- NULL
  out$monte_carlo_se <- NULL
  out$draws <- k
  out$valid_fraction <- out$valid_draws / out$planned_draws
  out$spec_version <- paste0(r4$version, " (fits: ", spec$version, ")")
  out
}

r4_arm_table <- function(rows, spec) {
  out <- r3_arm_summary(rows, spec)
  boot <- rows[rows$draw > 0L & rows$status == "ok", , drop = FALSE]
  out$mean_oob_mc_se <- mapply(function(arm, metric) {
    stats::sd(boot[[paste0("oob_", arm, "_", metric)]]) / sqrt(nrow(boot))
  }, out$arm, out$metric)
  out
}

r4_validity <- function(rows, spec, ks) {
  do.call(rbind, lapply(ks, function(k) {
    boot <- rows[rows$draw > 0L & rows$draw <= k, , drop = FALSE]
    do.call(rbind, lapply(c("hydra", "ridge"), function(arm) do.call(rbind, lapply(c("c", "brier3"), function(m) {
      valid <- nrow(r4_valid_rows(boot, arm, m))
      data.frame(draws = k, contrast = paste0(arm, "_minus_clinical"), metric = m, planned = nrow(boot),
                 status_ok = sum(boot$status == "ok"), status_failed = sum(boot$status == "failed"),
                 status_brier_unsupported = sum(boot$status == "brier_unsupported"), valid = valid,
                 valid_fraction = valid / nrow(boot), meets_min_valid = valid / nrow(boot) >= spec$min_valid_fraction,
                 stringsAsFactors = FALSE)
    }))))
  }))
}

# ---- stability diagnostics -------------------------------------------------------

# Pairwise Jaccard overlap of gene sets. A pair of two empty sets is undefined.
r4_jaccard <- function(sets) {
  genes <- unique(unlist(sets))
  incidence <- matrix(0, max(1L, length(genes)), length(sets))
  for (i in seq_along(sets)) if (length(sets[[i]])) incidence[match(sets[[i]], genes), i] <- 1
  shared <- crossprod(incidence)
  size <- diag(shared)
  union <- outer(size, size, "+") - shared
  out <- shared / union
  out[union == 0] <- NA_real_
  diag(out) <- NA_real_
  out
}

# Mean over unordered pairs with a delete-one-draw jackknife standard error.
r4_pair_mean <- function(matrix) {
  values <- matrix
  values[is.na(values)] <- 0
  present <- !is.na(matrix)
  total <- sum(values) / 2
  count <- sum(present) / 2
  leave_one <- (total - rowSums(values)) / (count - rowSums(present))
  b <- nrow(matrix)
  c(mean = total / count, se = sqrt((b - 1) / b * sum((leave_one - mean(leave_one))^2)))
}

r4_entropy_bits <- function(labels) {
  p <- as.numeric(table(labels)) / length(labels)
  -sum(p * log2(p))
}

# `selections[[d]]` holds draw d's shortlist and reproducible-DEG ids; `full` is
# the full-cohort fit's. Failed draws have no fit and are left out and counted.
r4_stability <- function(rows, selections, full, r4, k) {
  boot <- rows[rows$draw > 0L & rows$draw <= k, , drop = FALSE]
  fitted <- boot[boot$status != "failed", , drop = FALSE]
  b <- nrow(fitted)
  shortlists <- lapply(selections[fitted$draw], `[[`, "shortlist")
  repro <- lapply(selections[fitted$draw], `[[`, "repro")
  gene <- ifelse(is.na(fitted$hydra_gene), "none", fitted$hydra_gene)
  counts <- table(gene)
  proportion <- function(x) c(mean(x), sqrt(mean(x) * (1 - mean(x)) / length(x)))
  entropy <- r4_entropy_bits(gene)
  entropy_se <- r4_with_seed(r4$seed_new, stats::sd(replicate(r4$mc_resamples,
                                                             r4_entropy_bits(sample(gene, b, TRUE)))))
  same <- outer(gene, gene, "==") + 0
  diag(same) <- NA
  jaccard <- r4_jaccard(shortlists)
  pairs <- jaccard[upper.tri(jaccard)]
  pairs <- pairs[!is.na(pairs)]
  jaccard_mean <- r4_pair_mean(jaccard)
  repro_jaccard <- r4_jaccard(repro)
  repro_mean <- r4_pair_mean(repro_jaccard)
  to_full <- vapply(shortlists, function(s) {
    u <- length(union(s, full$shortlist))
    if (u) length(intersect(s, full$shortlist)) / u else NA_real_
  }, numeric(1))
  inclusion <- table(unlist(shortlists)) / b
  full_inclusion <- vapply(full$shortlist, function(g) mean(vapply(shortlists, function(s) g %in% s, logical(1))),
                           numeric(1))
  size <- lengths(shortlists)
  quantile_of <- function(x, p) stats::quantile(x, p, names = FALSE, type = 7)
  mean_se <- function(x) c(mean(x, na.rm = TRUE), stats::sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x))))
  entries <- list(
    fallback_frequency = proportion(fitted$hydra_fallback),
    empty_shortlist_frequency = proportion(size == 0),
    ridge_failure_frequency = proportion(fitted$ridge_reason != ""),
    replacement_fallback_draws = c(sum(fitted$replacement_fallback), NA),
    distinct_selected_genes = c(sum(names(counts) != "none"), NA),
    selection_entropy_bits = c(entropy, entropy_se),
    selection_entropy_bits_miller_madow = c(entropy + (length(counts) - 1) / (2 * b * log(2)), NA),
    effective_number_of_genes = c(2^entropy, NA),
    most_frequent_gene_frequency = proportion(gene == names(counts)[which.max(counts)]),
    same_selected_gene_pair_probability = r4_pair_mean(same),
    shortlist_size_mean = mean_se(size),
    shortlist_size_median = c(stats::median(size), NA),
    shortlist_size_min = c(min(size), NA),
    shortlist_size_max = c(max(size), NA),
    shortlist_jaccard_mean = jaccard_mean,
    shortlist_jaccard_q025 = c(quantile_of(pairs, 0.025), NA),
    shortlist_jaccard_q25 = c(quantile_of(pairs, 0.25), NA),
    shortlist_jaccard_median = c(quantile_of(pairs, 0.5), NA),
    shortlist_jaccard_q75 = c(quantile_of(pairs, 0.75), NA),
    shortlist_jaccard_q975 = c(quantile_of(pairs, 0.975), NA),
    shortlist_jaccard_zero_fraction = c(mean(pairs == 0), NA),
    shortlist_jaccard_undefined_pairs = c(choose(b, 2) - length(pairs), NA),
    shortlist_jaccard_with_full_cohort_mean = mean_se(to_full),
    genes_ever_in_shortlist = c(length(inclusion), NA),
    genes_inclusion_at_least_0.5 = c(sum(inclusion >= 0.5), NA),
    genes_inclusion_at_least_0.8 = c(sum(inclusion >= 0.8), NA),
    full_cohort_shortlist_size = c(length(full$shortlist), NA),
    full_cohort_shortlist_mean_inclusion_probability = c(mean(full_inclusion), NA),
    reproducible_deg_count_mean = mean_se(lengths(repro)),
    reproducible_deg_jaccard_mean = repro_mean
  )
  data.frame(draws = k, fitted_draws = b, diagnostic = names(entries),
             value = vapply(entries, function(e) unname(e[1]), numeric(1)),
             mc_se = vapply(entries, function(e) unname(e[2]), numeric(1)),
             row.names = NULL, stringsAsFactors = FALSE)
}

# One row per gene that was ever selected or passed every gate.
r4_selection_table <- function(rows, selections, full, symbols, ks) {
  boot <- rows[rows$draw > 0L & rows$status != "failed", , drop = FALSE]
  k_max <- max(ks)
  full_gene <- rows$hydra_gene[rows$draw == 0L]
  ids <- sort(unique(c(unlist(lapply(selections[boot$draw], `[[`, "shortlist")), full$shortlist,
                       boot$hydra_gene[!is.na(boot$hydra_gene)])))
  membership <- function(set) {
    all <- unlist(lapply(selections[boot$draw], `[[`, set))
    who <- rep(boot$draw, lengths(lapply(selections[boot$draw], `[[`, set)))
    split(who, factor(all, levels = ids))
  }
  short <- membership("shortlist")
  repro <- membership("repro")
  selected <- split(boot$draw[!is.na(boot$hydra_gene)], factor(boot$hydra_gene[!is.na(boot$hydra_gene)], ids))
  out <- data.frame(gene_id = ids, symbol = symbols$SYMBOL[match(sub("\\..*$", "", ids), symbols$ENSEMBL)],
                    stringsAsFactors = FALSE)
  for (k in ks) {
    b <- sum(boot$draw <= k)
    out[[paste0("selection_frequency_", k)]] <- vapply(selected, function(d) sum(d <= k), numeric(1)) / b
    out[[paste0("inclusion_probability_", k)]] <- vapply(short, function(d) sum(d <= k), numeric(1)) / b
  }
  b <- sum(boot$draw <= k_max)
  p <- out[[paste0("selection_frequency_", k_max)]]
  q <- out[[paste0("inclusion_probability_", k_max)]]
  out$selection_frequency_mc_se <- sqrt(p * (1 - p) / b)
  out$inclusion_probability_mc_se <- sqrt(q * (1 - q) / b)
  out$draws_selected <- vapply(selected, function(d) sum(d <= k_max), integer(1))
  out$draws_in_shortlist <- vapply(short, function(d) sum(d <= k_max), integer(1))
  out$draws_in_reproducible_degs <- vapply(repro, function(d) sum(d <= k_max), integer(1))
  out$fitted_draws <- b
  out$in_full_cohort_shortlist <- out$gene_id %in% full$shortlist
  out$selected_in_full_cohort_fit <- out$gene_id %in% full_gene
  out[order(-out$draws_selected, -out$draws_in_shortlist, out$gene_id, method = "radix"), , drop = FALSE]
}

# ---- reproduction checks ---------------------------------------------------------

r4_max_abs <- function(a, b) {
  if (length(a) != length(b) || !identical(is.na(a), is.na(b))) return(Inf)
  keep <- !is.na(a)
  if (!any(keep)) 0 else max(abs(a[keep] - b[keep]))
}

# Compares a pair of draw records for the same draw.
r4_compare_records <- function(a, b, selection = TRUE) {
  numeric <- names(a$row)[vapply(a$row, is.double, logical(1))]
  other <- setdiff(names(a$row), numeric)
  data.frame(
    draw = a$row$draw,
    status = a$row$status,
    row_identical = identical(a$row, b$row),
    non_numeric_fields_identical = identical(a$row[other], b$row[other]),
    metrics_max_abs_diff = r4_max_abs(unlist(a$row[numeric]), unlist(b$row[numeric])),
    hydra_gene_identical = identical(a$row$hydra_gene, b$row$hydra_gene),
    bootstrap_rows_identical = identical(a$predictions$rows, b$predictions$rows) &&
      identical(a$predictions$oob, b$predictions$oob),
    lp_max_abs_diff = r4_max_abs(a$predictions$lp, b$predictions$lp),
    risk3_max_abs_diff = r4_max_abs(a$predictions$risk3, b$predictions$risk3),
    predictions_identical = identical(a$predictions, b$predictions),
    gene_sets_identical = if (selection) identical(a$selection, b$selection) else NA,
    stringsAsFactors = FALSE
  )
}

r4_comparison_passes <- function(table, tolerance) {
  all(table$non_numeric_fields_identical, table$bootstrap_rows_identical,
      table$metrics_max_abs_diff <= tolerance, table$lp_max_abs_diff <= tolerance,
      table$risk3_max_abs_diff <= tolerance, table$gene_sets_identical %in% c(TRUE, NA))
}

# Draws 0..k of the extension against the stored Round 3 records.
r4_prefix_check <- function(records, ids, key, r3_directory) {
  do.call(rbind, lapply(seq_along(ids), function(i) {
    path <- r3_draw_path(r3_directory, ids[i])
    if (!file.exists(path)) stop("No Round 3 record for draw ", ids[i], " in ", r3_directory, ".")
    old <- readRDS(path)
    out <- r4_compare_records(records[[i]], old, selection = FALSE)
    out$same_rng_stream <- identical(old$key$stream, records[[i]]$key$stream)
    out$same_inputs <- identical(old$key$inputs, key$inputs) && identical(old$key$cohort, key$cohort)
    shared <- intersect(names(old$key$sources), names(key$sources))
    out$same_round3_sources <- identical(old$key$sources[shared], key$sources[shared])
    out$same_versions <- identical(old$key$versions, key$versions)
    out
  }))
}

# ---- figures ---------------------------------------------------------------------

r4_theme <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#e6e6e6", linewidth = 0.3),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   text = ggplot2::element_text(colour = "#191919"),
                   axis.text = ggplot2::element_text(colour = "#666666"),
                   plot.caption = ggplot2::element_text(colour = "#666666", hjust = 0),
                   legend.position = "top")
}

r4_figure_convergence <- function(convergence, path) {
  data <- convergence[convergence$estimator != "apparent" & convergence$estimator != "not_reported", ]
  labels <- c(harrell_optimism_corrected = "Harrell corrected", bootstrap_632 = ".632",
              bootstrap_632plus = ".632+", oob_mean = "OOB mean")
  data$estimator <- factor(labels[data$estimator], labels)
  data$metric <- factor(c(c = "Harrell C difference", brier3 = "3-year Brier difference")[data$metric],
                        c("Harrell C difference", "3-year Brier difference"))
  data$contrast <- factor(ifelse(data$contrast == "hydra_minus_clinical", "HYDRA minus clinical",
                                 "Ridge minus clinical"), c("HYDRA minus clinical", "Ridge minus clinical"))
  dodge <- ggplot2::position_dodge(width = 0.55)
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = factor(draws), y = estimate, colour = contrast)) +
    ggplot2::geom_hline(yintercept = 0, colour = "#666666", linewidth = 0.5, linetype = "42") +
    ggplot2::geom_linerange(ggplot2::aes(ymin = interval_low, ymax = interval_high), position = dodge,
                            linewidth = 0.5, alpha = 0.55) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = estimate - 1.96 * estimate_mc_se,
                                        ymax = estimate + 1.96 * estimate_mc_se),
                           position = dodge, width = 0.45, linewidth = 0.9) +
    ggplot2::geom_point(position = dodge, size = 2.2) +
    ggplot2::facet_grid(metric ~ estimator, scales = "free_y") +
    ggplot2::scale_colour_manual(values = c("#257de0", "#f47230")) +
    ggplot2::labs(x = "Bootstrap draws used", y = "Difference (arm minus clinical)", colour = NULL,
                  caption = paste("Capped bar: estimate \u00b1 1.96 Monte Carlo SE. Thin line: 95% location-shifted",
                                  "bootstrap interval;\nfor OOB mean, the 2.5th-97.5th percentile sensitivity range,",
                                  "which is not a confidence interval.\nBrier: negative favours the expression arm.")) +
    r4_theme()
  ggplot2::ggsave(path, plot, width = 10, height = 6, dpi = 150, bg = "white")
}

r4_figure_selection <- function(selection, k, path, top = 20L) {
  data <- utils::head(selection[selection$draws_selected > 0, ], top)
  name <- ifelse(is.na(data$symbol), data$gene_id, data$symbol)
  name <- paste0(name, ifelse(data$selected_in_full_cohort_fit, " *", ""))
  panels <- c("Chosen as HYDRA's one gene", "Passed every gate (inclusion probability)")
  long <- data.frame(gene = factor(rep(name, 2L), rev(name)),
                     panel = factor(rep(panels, each = nrow(data)), panels),
                     value = c(data[[paste0("selection_frequency_", k)]], data[[paste0("inclusion_probability_", k)]]))
  plot <- ggplot2::ggplot(long, ggplot2::aes(x = value, y = gene)) +
    ggplot2::geom_col(fill = "#257de0", width = 0.65) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f%%", 100 * value)), hjust = -0.15, size = 3,
                       colour = "#666666") +
    ggplot2::facet_wrap(~ panel, nrow = 1L, scales = "free_x") +
    ggplot2::scale_x_continuous(labels = function(x) paste0(round(100 * x), "%"),
                                expand = ggplot2::expansion(mult = c(0, 0.14))) +
    ggplot2::labs(x = sprintf("Share of %d bootstrap refits", data$fitted_draws[1]), y = NULL,
                  caption = paste0("The ", nrow(data), " most often chosen genes. * chosen by the full-cohort fit.\n",
                                   "Bootstrap stability diagnostic; no false-selection error control is claimed.")) +
    r4_theme()
  ggplot2::ggsave(path, plot, width = 10, height = 6, dpi = 150, bg = "white")
}

# ---- WP5 predictions (ignored, patient level) ------------------------------------

r4_write_gz <- function(data, path) {
  temporary <- file.path(dirname(path), paste0("new_", basename(path)))
  readr::write_csv(data, temporary)
  if (!file.rename(temporary, path)) stop("Could not move ", temporary, " into place.")
}

r4_oob_predictions <- function(records, patients, symbols) {
  do.call(rbind, lapply(records, function(record) {
    row <- record$row
    if (row$draw == 0L || row$status == "failed") return(NULL)
    oob <- record$predictions$oob
    lp <- record$predictions$lp[oob, , drop = FALSE]
    data.frame(draw = row$draw, patient_id = patients$patient_barcode[oob], selected_gene = row$hydra_gene,
               selected_symbol = symbols$SYMBOL[match(sub("\\..*$", "", row$hydra_gene), symbols$ENSEMBL)],
               hydra_fallback = row$hydra_fallback, ridge_fitted = row$ridge_reason == "",
               clinical_lp = lp[, "clinical"], hydra_lp = lp[, "hydra"], ridge_lp = lp[, "ridge"],
               row.names = NULL, stringsAsFactors = FALSE)
  }))
}
