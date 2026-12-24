# WP6 step 2: GSE29609 gene associations, funnel comparisons and direction counts under both
# orientations, side by side. The deposited results of stages 13, 24 and 46 must reproduce first.
# No orientation is chosen here, and survival results play no part in any orientation decision.
source("analysis/r4/external/setup.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(dplyr)
  library(tidyr)
})
table_path <- function(name) file.path(DIRS$tables, name)
close_to <- function(a, b, tolerance = 1e-8) {
  length(a) == length(b) && identical(is.na(a), is.na(b)) && all(abs(a - b) <= tolerance, na.rm = TRUE)
}

gse <- read_required_rds(file.path(DIRS$processed, "gse29609_series_matrix.rds"))
pd <- pData(gse)
features <- fData(gse)
# Gene collapse of stage 13 (first symbol of a multi-symbol annotation, arithmetic mean).
symbol_column <- names(features)[grepl("gene symbol", tolower(names(features)))][1L]
symbols <- trimws(sub("( /// | // |;|,).*", "", as.character(features[[symbol_column]])))
symbols[!nzchar(symbols)] <- NA_character_
keep <- !is.na(symbols)
sums <- rowsum(exprs(gse)[keep, , drop = FALSE], symbols[keep], na.rm = FALSE)
expr <- sums / as.numeric(table(symbols[keep])[rownames(sums)])
clinical <- data.frame(sample = rownames(pd),
                       os_time = as.numeric(pd[["survival time:ch1"]]),
                       os_event = as.numeric(pd[["death (1=yes, 0=no):ch1"]]),
                       age = as.numeric(pd[["age at diagnosis (y):ch1"]]),
                       grade_high = as.numeric(as.numeric(pd[["fuhrman grade:ch1"]]) >= 3),
                       t_high = as.numeric(as.numeric(pd[["t (tnm stage):ch1"]]) >= 3))
stopifnot(nrow(clinical) == 39L, sum(clinical$os_event) == 17, all(clinical$os_time > 0),
          !anyNA(clinical))

# ---- candidate genes (stage 13 and stage 46 models) -------------------------------------------------
priority <- r4x_read(table_path("candidate_interpretation_context.csv"))
genes <- r4x_gene_models(expr, clinical, priority$symbol)
genes$reference_tcga_log_hr <- priority$main_log_hr[match(genes$symbol, priority$symbol)]
genes <- genes |> group_by(orientation, model) |>
  mutate(fdr_bh = replace(rep(NA_real_, n()), present, p.adjust(p_value[present], "BH"))) |> ungroup() |>
  mutate(same_direction = ifelse(present, sign(log_hr) == sign(reference_tcga_log_hr), NA)) |> as.data.frame()

# The deposited orientation must equal the published stage 13 and stage 46 tables.
dep <- genes[genes$orientation == "as_deposited", ]
s13 <- r4x_read(table_path("external_survival_gse29609.csv"))
pick <- function(model) dep[dep$model == model, ][match(s13$symbol, dep$symbol[dep$model == model]), ]
s46 <- r4x_read(table_path("limitations_harmonized_cox.csv"))
s46 <- s46[s46$cohort == "GSE29609", ]
m46 <- dep[match(paste(s46$symbol, s46$model), paste(dep$symbol, dep$model)), ]
checks <- data.frame(
  source = c("stage13 unadjusted log HR", "stage13 unadjusted p", "stage13 adjusted log HR",
             "stage46 harmonized log HR", "stage46 harmonized SE"),
  rows = c(nrow(s13), nrow(s13), nrow(s13), nrow(s46), nrow(s46)),
  reproduced = c(close_to(pick("unadjusted")$log_hr, s13$external_log_hr),
                 close_to(pick("unadjusted")$p_value, s13$external_p_value),
                 close_to(pick("age_grade_t")$log_hr, s13$external_adjusted_log_hr),
                 close_to(m46$log_hr, s46$log_hr), close_to(m46$se, s46$se)))
stopifnot(all(checks$reproduced))

rev <- genes[genes$orientation == "sign_reversed", ]
stopifnot(identical(dep$symbol, rev$symbol), identical(dep$model, rev$model),
          close_to(rev$log_hr, -dep$log_hr), close_to(rev$p_value, dep$p_value))
wide <- data.frame(symbol = dep$symbol, model = dep$model, present = dep$present, n = dep$n, events = dep$events,
                   tcga_log_hr = dep$reference_tcga_log_hr, log_hr_as_deposited = dep$log_hr,
                   log_hr_sign_reversed = rev$log_hr, se = dep$se, p_value = dep$p_value, fdr_bh = dep$fdr_bh,
                   same_direction_as_deposited = dep$same_direction,
                   same_direction_sign_reversed = rev$same_direction)
r4x_write(wide[order(wide$model, wide$symbol, method = "radix"), ], "gse29609_genes")

# ---- funnel lists (stage 24) --------------------------------------------------------------------
lists <- r4x_read(table_path("funnel_matched_lists.csv"))
funnel <- do.call(rbind, lapply(unique(lists$rule), function(rule) {
  one <- lists[lists$rule == rule, ]
  models <- r4x_gene_models(expr, clinical, one$symbol)
  models <- models[models$model == "unadjusted", ]
  models$rule <- rule
  models$rank <- rep(one$rank, 2L)
  models$reference <- rep(one$tcga_log_hr, 2L)
  models
}))
s24 <- r4x_read(table_path("funnel_external_gene_results.csv"))
g24 <- s24[s24$cohort == "GSE29609", ]
fdep <- funnel[funnel$orientation == "as_deposited", ]
fm <- fdep[match(paste(g24$rule, g24$rank), paste(fdep$rule, fdep$rank)), ]
stopifnot(identical(fm$symbol, g24$symbol), close_to(fm$log_hr, g24$log_hr), close_to(fm$p_value, g24$p_value))
checks <- rbind(checks, data.frame(source = "stage24 funnel gene log HR and p", rows = nrow(g24), reproduced = TRUE))

# ---- direction counts, GSE29609 both orientations; E-MTAB-1980 as published for reference -----------
count_row <- function(x, set, model, cohort, orientation, source) {
  data.frame(gene_set = set, model = model, cohort = cohort, orientation = orientation, source = source,
             r4x_direction_counts(x))
}
counts <- list()
for (o in c("as_deposited", "sign_reversed")) {
  for (model in unique(genes$model)) {
    x <- genes[genes$orientation == o & genes$model == model, ]
    x$reference <- x$reference_tcga_log_hr
    counts[[length(counts) + 1L]] <- count_row(x, "candidates_23", model, "GSE29609", o, "refit in this step")
  }
  for (rule in unique(funnel$rule)) {
    counts[[length(counts) + 1L]] <- count_row(funnel[funnel$orientation == o & funnel$rule == rule, ], rule,
                                               "unadjusted", "GSE29609", o, "refit in this step")
  }
}
s14 <- r4x_read(table_path("external_survival_emtab1980.csv"))
counts[[length(counts) + 1L]] <- count_row(
  data.frame(present = s14$external_present, log_hr = s14$external_log_hr, p_value = s14$external_p_value,
             reference = s14$main_log_hr),
  "candidates_23", "unadjusted", "E-MTAB-1980", "as_deposited", "stage 14 table, not refit")
for (rule in unique(funnel$rule)) {
  x <- s24[s24$cohort == "E-MTAB-1980" & s24$rule == rule, ]
  x$reference <- lists$tcga_log_hr[match(paste(x$rule, x$rank), paste(lists$rule, lists$rank))]
  counts[[length(counts) + 1L]] <- count_row(x, rule, "unadjusted", "E-MTAB-1980", "as_deposited",
                                             "stage 24 table, not refit")
}
counts <- do.call(rbind, counts)
published <- r4x_read(table_path("funnel_external_summary.csv"))
published <- published[published$cohort == "GSE29609", ]
i <- match(paste("GSE29609", "as_deposited", published$rule), paste(counts$cohort, counts$orientation, counts$gene_set))
stopifnot(counts$same_direction[i] == published$same_direction, counts$present[i] == published$present,
          counts$same_bh[i] == published$same_direction_fdr, counts$opposite_bh[i] == published$opposite_direction_fdr)
checks <- rbind(checks, data.frame(source = "stage24 funnel summary counts", rows = nrow(published), reproduced = TRUE))
counts$reading <- ifelse(counts$cohort != "GSE29609", "unaffected by the GSE29609 sign question",
                         "orientation not chosen by survival; reversal does not make pooled-reference ratios abundance ranks")
r4x_write(counts, "gse29609_direction_counts")

# ---- funnel comparisons: complete rule minus each other rule ------------------------------------
# The complete-rule versus survival-only gene bootstrap is that of stage 24 (same seed, order of
# resampling and 2,000 draws), so the deposited interval must reproduce.
comparison <- list()
for (o in c("as_deposited", "sign_reversed")) {
  x <- funnel[funnel$orientation == o, ]
  x$same <- x$present & sign(x$log_hr) == sign(x$reference)
  x$same[!x$present] <- NA
  for (other in setdiff(unique(x$rule), "complete_rule")) {
    a <- x$same[x$rule == "complete_rule"]
    b <- x$same[x$rule == other]
    row <- data.frame(orientation = o, comparison = paste("complete_rule minus", other),
                      rate_complete_rule = mean(a, na.rm = TRUE), rate_other = mean(b, na.rm = TRUE),
                      difference = mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE), lower = NA_real_, upper = NA_real_,
                      interval = "none (descriptive; no published interval)")
    if (other == "survival_only") {
      d <- x[x$rule %in% c("complete_rule", "survival_only"), c("rule", "symbol", "same")]
      w <- pivot_wider(d, names_from = rule, values_from = same) |> as.data.frame()
      genes_union <- w$symbol
      set.seed(RESAMPLING$seed + 25L)
      draws <- replicate(2000L, {
        s <- w[match(sample(genes_union, length(genes_union), replace = TRUE), genes_union), ]
        mean(s$complete_rule, na.rm = TRUE) - mean(s$survival_only, na.rm = TRUE)
      })
      row$lower <- unname(quantile(draws, 0.025, na.rm = TRUE))
      row$upper <- unname(quantile(draws, 0.975, na.rm = TRUE))
      row$interval <- "stage 24 paired gene bootstrap, 2,000 draws, percentile 95%"
    }
    comparison[[length(comparison) + 1L]] <- row
  }
}
comparison <- do.call(rbind, comparison)
old <- r4x_read(table_path("funnel_external_paired_bootstrap.csv"))
old <- old[old$cohort == "GSE29609", ]
new <- comparison[comparison$orientation == "as_deposited" & comparison$comparison == "complete_rule minus survival_only", ]
stopifnot(close_to(new$difference, old$difference), close_to(new$lower, old$ci_low), close_to(new$upper, old$ci_high))
checks <- rbind(checks, data.frame(source = "stage24 paired gene bootstrap", rows = 1L, reproduced = TRUE))
r4x_write(comparison, "gse29609_funnel_comparisons")

# ---- cross-cohort coefficient heterogeneity (stage 46) under both orientations ----------------------
harmonized <- r4x_read(table_path("limitations_harmonized_cox.csv"))
heterogeneity <- function(sign_gse) {
  h <- harmonized
  h$log_hr[h$cohort == "GSE29609"] <- sign_gse * h$log_hr[h$cohort == "GSE29609"]
  h |> filter(status == "fit", is.finite(se), se > 0) |> group_by(symbol, model) |>
    group_modify(function(dat, key) {
      w <- 1 / dat$se^2
      center <- sum(w * dat$log_hr) / sum(w)
      q <- sum(w * (dat$log_hr - center)^2)
      df <- nrow(dat) - 1L
      tibble(cohorts = nrow(dat), q, df, p_value = if (df > 0) pchisq(q, df, lower.tail = FALSE) else NA_real_,
             i2 = if (q > 0 && df > 0) max(0, (q - df) / q) else 0)
    }) |> ungroup() |> group_by(model) |> mutate(fdr = p.adjust(p_value, "BH", n = nrow(priority))) |>
    ungroup() |> arrange(symbol, model) |> as.data.frame()
}
h_dep <- heterogeneity(1)
h_rev <- heterogeneity(-1)
old <- r4x_read(table_path("limitations_heterogeneity.csv"))
old <- old[match(paste(h_dep$symbol, h_dep$model), paste(old$symbol, old$model)), ]
stopifnot(close_to(h_dep$q, old$q, 1e-6), close_to(h_dep$fdr, old$fdr, 1e-6))
checks <- rbind(checks, data.frame(source = "stage46 heterogeneity", rows = nrow(h_dep), reproduced = TRUE))
het <- data.frame(symbol = h_dep$symbol, model = h_dep$model, cohorts = h_dep$cohorts,
                  q_as_deposited = h_dep$q, i2_as_deposited = h_dep$i2, fdr_as_deposited = h_dep$fdr,
                  q_sign_reversed = h_rev$q, i2_sign_reversed = h_rev$i2, fdr_sign_reversed = h_rev$fdr)
r4x_write(het, "gse29609_heterogeneity")
r4x_write(checks, "gse29609_reproduction_checks")

r4x_finish("orientation", c(
  "analysis/r4/external/functions.R", "analysis/r4/external/orientation.R",
  "data/processed/gse29609_series_matrix.rds", "results/tables/candidate_interpretation_context.csv",
  "results/tables/funnel_matched_lists.csv", "results/tables/funnel_external_gene_results.csv",
  "results/tables/funnel_external_summary.csv", "results/tables/funnel_external_paired_bootstrap.csv",
  "results/tables/external_survival_gse29609.csv", "results/tables/external_survival_emtab1980.csv",
  "results/tables/limitations_harmonized_cox.csv", "results/tables/limitations_heterogeneity.csv"),
  seeds = RESAMPLING$seed + 25L, notes = "stage 24 bootstrap seed reused to reproduce the published interval")
