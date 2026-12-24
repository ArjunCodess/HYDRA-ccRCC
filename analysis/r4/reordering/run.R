# WP5: do independent refits correct or harm the same patient pairs? Exploratory, research use only.
# Run from the repository root: Rscript analysis/r4/reordering/run.R
suppressPackageStartupMessages(library(survival))
source("analysis/r4/reordering/functions.R")

SEED <- 2026122305L
PERMUTATIONS <- 1000L
ARMS <- c("hydra", "ridge")
inputs <- c(oob = "tmp/r4/refit/oob_predictions.csv.gz", patients = "tmp/r4/refit/patients.csv.gz")
scratch <- "tmp/r4/reordering"
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
started <- Sys.time()
write_table <- function(x, name) {
  write.csv(x, file.path("results/tables", paste0("r4_reordering_", name, ".csv")),
            row.names = FALSE, na = "")
}

stopifnot(all(file.exists(inputs)))
patients <- read.csv(inputs[["patients"]], stringsAsFactors = FALSE)
oob <- read.csv(inputs[["oob"]], stringsAsFactors = FALSE, na.strings = "NA")
N <- nrow(patients)
D <- 500L
row <- match(oob$patient_id, patients$patient_barcode)
stopifnot(N == 517L, !anyDuplicated(patients$patient_barcode), !anyNA(row),
          !anyDuplicated(paste(oob$draw, oob$patient_id)), setequal(oob$draw, seq_len(D)),
          all(is.finite(oob$clinical_lp)), all(is.finite(oob$hydra_lp)), all(is.finite(oob$ridge_lp)))
as_matrix <- function(x) {
  m <- matrix(NA_real_, N, D)
  m[cbind(row, oob$draw)] <- x
  m
}
lp <- list(clinical = as_matrix(oob$clinical_lp), hydra = as_matrix(oob$hydra_lp),
           ridge = as_matrix(oob$ridge_lp))
first_row <- match(seq_len(D), oob$draw)
gene_name <- oob$selected_gene[first_row]
fallback <- as.logical(oob$hydra_fallback[first_row])
stopifnot(identical(is.na(gene_name), fallback),
          all(oob$hydra_lp[oob$hydra_fallback %in% c(TRUE, "TRUE")] ==
                oob$clinical_lp[oob$hydra_fallback %in% c(TRUE, "TRUE")]))
gene <- match(gene_name, sort(unique(gene_name[!fallback])))

pairs <- comparable_pairs(patients$os_time, patients$os_event)
P <- length(pairs$first)

totals <- summaries <- distribution <- permutation <- recurrence <- participation_rows <- list()
reconciliation <- acceptance <- sensitivity <- list()
runtime <- data.frame(step = character(0), seconds = numeric(0))
pair_level <- list()

for (a in seq_along(ARMS)) {
  arm <- ARMS[a]
  t0 <- Sys.time()
  obs <- observe(pairs, lp$clinical, lp[[arm]])
  code <- category_code(obs$cc, obs$ac)
  counts <- pair_counts(obs$pair, code, P)
  m <- pair_measures(counts)
  keep <- m$eligible

  # Reconcile every draw with survival::concordance, computed from the raw predictions.
  for (model in c("clinical", arm)) {
    credit_obs <- if (model == "clinical") obs$cc else obs$ac
    mine <- cbind(tabulate(obs$draw[credit_obs == 1], D), tabulate(obs$draw[credit_obs == 0], D),
                  tabulate(obs$draw[credit_obs == 0.5], D))
    theirs <- t(vapply(seq_len(D), function(d) {
      w <- !is.na(lp[[model]][, d])
      unname(concordance(Surv(patients$os_time[w], patients$os_event[w]) ~ lp[[model]][w, d],
                         reverse = TRUE)$count[c("concordant", "discordant", "tied.x")])
    }, numeric(3)))
    reconciliation[[paste(arm, model)]] <- data.frame(
      arm = arm, model = model, draw = seq_len(D),
      concordant = mine[, 1], discordant = mine[, 2], tied = mine[, 3],
      survival_concordant = theirs[, 1], survival_discordant = theirs[, 2],
      survival_tied = theirs[, 3], match = rowSums(mine != theirs) == 0)
  }

  # Label swap and identical predictors, on the real predictions.
  swapped <- observe(pairs, lp[[arm]], lp$clinical)
  s <- pair_measures(pair_counts(swapped$pair, category_code(swapped$cc, swapped$ac), P))
  same <- observe(pairs, lp$clinical, lp$clinical)
  z <- pair_measures(pair_counts(same$pair, category_code(same$cc, same$ac), P))
  acceptance[[arm]] <- data.frame(
    arm = arm,
    check = c("per-draw counts match survival::concordance (clinical and arm)",
              "swapping model labels reverses every net change",
              "identical predictors give zero change"),
    passed = c(all(reconciliation[[paste(arm, "clinical")]]$match,
                   reconciliation[[paste(arm, arm)]]$match),
               all(s$net == -m$net, na.rm = TRUE) && identical(s$corrections, m$harms) &&
                 identical(s$harms, m$corrections),
               sum(z$corrections) == 0 && sum(z$harms) == 0 && all(z$net == 0, na.rm = TRUE)))
  rm(swapped, same, s, z)

  totals[[arm]] <- data.frame(arm = arm, category = CATEGORIES,
                              pair_draws_all = colSums(counts),
                              pair_draws_eligible = colSums(counts[keep, , drop = FALSE]))

  net <- m$net[keep]
  changes <- m$corrections + m$harms
  directional <- keep & changes >= MIN_CHANGED
  correctable <- keep & rowSums(counts[, 1:3, drop = FALSE]) >= THRESHOLD * m$joint
  harmable <- keep & rowSums(counts[, 7:9, drop = FALSE]) >= THRESHOLD * m$joint
  q <- function(x, p) unname(quantile(x, p))
  values <- c(
    patients = N, comparable_pairs = P, eligible_pairs = sum(keep),
    excluded_under_30_draws = sum(!keep),
    joint_draws_min = min(m$joint), joint_draws_median = median(m$joint),
    joint_draws_max = max(m$joint),
    net_mean = mean(net), net_sd = sd(net), net_q01 = q(net, .01), net_q05 = q(net, .05),
    net_q25 = q(net, .25), net_median = median(net), net_q75 = q(net, .75),
    net_q95 = q(net, .95), net_q99 = q(net, .99),
    pairs_net_positive = sum(net > 0), pairs_net_negative = sum(net < 0),
    pairs_net_zero = sum(net == 0), pairs_never_changed = sum(keep & changes == 0),
    consistently_beneficial = sum(m$beneficial), consistently_harmful = sum(m$harmful),
    fraction_beneficial = mean(m$beneficial[keep]), fraction_harmful = mean(m$harmful[keep]),
    pairs_clinically_wrong_80pct = sum(correctable),
    fraction_beneficial_among_those = sum(m$beneficial) / sum(correctable),
    pairs_clinically_right_80pct = sum(harmable),
    fraction_harmful_among_those = sum(m$harmful) / sum(harmable),
    directional_pairs_changed_10 = sum(directional),
    directional_fraction_beneficial =
      mean(m$corrections[directional] >= THRESHOLD * changes[directional] - 1e-9),
    directional_fraction_harmful =
      mean(m$harms[directional] >= THRESHOLD * changes[directional] - 1e-9))
  summaries[[arm]] <- data.frame(arm = arm, measure = names(values), value = unname(values))

  g <- if (arm == "hydra") gene else NULL
  if (arm == "hydra") {
    for (category in c("corrections", "harms")) {
      r <- gene_agreement(obs, gene, keep, P, code, category)
      recurrence[[category]] <- data.frame(arm = arm, change = category, measure = names(r),
                                           value = unname(r))
      # Genes behind each consistent pair.
      consistent <- if (category == "corrections") m$beneficial else m$harmful
      use <- consistent[obs$pair] & code == match(category, CATEGORIES) & !is.na(gene[obs$draw])
      per_pair <- tabulate(unique(data.frame(obs$pair[use], gene[obs$draw[use]]))[[1]], P)[consistent]
      recurrence[[paste0(category, "_genes")]] <- data.frame(
        arm = arm, change = category,
        measure = c("consistent_pairs", "distinct_genes_median", "distinct_genes_min",
                    "distinct_genes_max", "pairs_with_two_or_more_genes"),
        value = c(sum(consistent), median(per_pair), min(per_pair), max(per_pair),
                  sum(per_pair >= 2)))
    }
    # Sensitivity: fallback draws removed from the joint draws.
    use <- !fallback[obs$draw]
    f <- pair_measures(pair_counts(obs$pair[use], code[use], P))
    sensitivity[[arm]] <- data.frame(
      arm = arm, analysis = c("primary", "without_fallback_draws"),
      fallback_draws = sum(fallback),
      fallback_pair_draws = c(sum(!use), 0),
      changes_in_fallback_draws = c(sum(!use & obs$cc != obs$ac), 0),
      eligible_pairs = c(sum(keep), sum(f$eligible)),
      consistently_beneficial = c(sum(m$beneficial), sum(f$beneficial)),
      consistently_harmful = c(sum(m$harmful), sum(f$harmful)),
      net_mean = c(mean(net), mean(f$net[f$eligible])))
  }

  observed <- reference_statistics(obs, obs$ac, P, g)
  set.seed(SEED + a, "Mersenne-Twister", "Inversion", "Rejection")
  null_stats <- matrix(NA_real_, PERMUTATIONS, length(observed$statistics),
                       dimnames = list(NULL, names(observed$statistics)))
  null_hist <- matrix(NA_real_, PERMUTATIONS, length(observed$histogram))
  for (k in seq_len(PERMUTATIONS)) {
    perm <- reference_statistics(obs, permute_labels(obs), P, g)
    null_stats[k, ] <- perm$statistics
    null_hist[k, ] <- perm$histogram
    if (k %% 100 == 0) cat(format(Sys.time(), "%H:%M:%S"), arm, "permutation", k, "\n")
  }
  band <- function(x, p) apply(x, 2, quantile, probs = p, names = FALSE)
  permutation[[arm]] <- data.frame(
    arm = arm, statistic = names(observed$statistics), observed = unname(observed$statistics),
    reference_mean = colMeans(null_stats), reference_q025 = band(null_stats, .025),
    reference_q975 = band(null_stats, .975), reference_min = apply(null_stats, 2, min),
    reference_max = apply(null_stats, 2, max),
    permutations_at_least_observed =
      colSums(sweep(null_stats, 2, observed$statistics - 1e-12, ">=")),
    permutations = PERMUTATIONS, seed = SEED + a)
  distribution[[arm]] <- data.frame(
    arm = arm, bin = names(observed$histogram), observed_fraction = unname(observed$histogram),
    observed_pairs = round(unname(observed$histogram) * sum(keep)),
    reference_mean = colMeans(null_hist), reference_q025 = band(null_hist, .025),
    reference_q975 = band(null_hist, .975))

  part <- participation(pairs, counts, keep, N)
  for (grouping in c("all", "stage", "grade")) {
    level <- if (grouping == "all") rep("all", N) else patients[[grouping]]
    for (l in sort(unique(level))) {
      w <- level == l & part$pair_draws > 0
      rate <- part[w, c("corrections", "harms", "net_credit")] / part$pair_draws[w]
      participation_rows[[paste(arm, grouping, l)]] <- data.frame(
        arm = arm, grouping = grouping, level = l, patients = sum(level == l),
        patients_with_eligible_pairs = sum(w), deaths = sum(patients$os_event[level == l]),
        correction_rate_pooled = sum(part$corrections[w]) / sum(part$pair_draws[w]),
        harm_rate_pooled = sum(part$harms[w]) / sum(part$pair_draws[w]),
        correction_rate_mean = mean(rate$corrections),
        correction_rate_median = median(rate$corrections),
        harm_rate_mean = mean(rate$harms), harm_rate_median = median(rate$harms),
        net_rate_mean = mean(rate$net_credit), net_rate_q25 = q(rate$net_credit, .25),
        net_rate_median = median(rate$net_credit), net_rate_q75 = q(rate$net_credit, .75),
        fraction_patients_net_positive = mean(rate$net_credit > 0))
    }
  }
  pair_level[[arm]] <- counts
  runtime[nrow(runtime) + 1, ] <- list(arm, as.numeric(difftime(Sys.time(), t0, units = "secs")))
  rm(obs, code)
  invisible(gc())
}

bind <- function(x) do.call(rbind, unname(x))
write_table(bind(summaries), "summary")
write_table(bind(totals), "totals")
write_table(bind(distribution), "distribution")
write_table(bind(permutation), "permutation")
write_table(bind(recurrence), "gene_recurrence")
write_table(bind(sensitivity), "fallback")
write_table(bind(participation_rows), "participation")
rec <- bind(reconciliation)
write_table(rec[!(rec$arm == "ridge" & rec$model == "clinical"), ], "reconciliation")
acceptance <- bind(acceptance)
write_table(acceptance, "acceptance")
saveRDS(list(pairs = pairs, counts = pair_level), file.path(scratch, "pair_counts.rds"))

sources <- c(inputs, functions = "analysis/r4/reordering/functions.R",
             run = "analysis/r4/reordering/run.R", amendment = "analysis/r4/reordering/amendment.md")
write_table(data.frame(
  item = c("seed", "permutations", "min_joint_draws", "agreement_threshold", "margin_bins",
           "draws", paste0("md5_", names(sources)), "R", "survival"),
  value = c(SEED, PERMUTATIONS, MIN_JOINT, THRESHOLD, MARGIN_BINS, D,
            unname(tools::md5sum(sources)), R.version.string,
            as.character(packageVersion("survival")))), "provenance")

# One aggregate stability figure: distribution of the net correction probability per arm.
dist <- bind(distribution)
png("results/figures/r4_reordering_stability.png", width = 2000, height = 1000, res = 200)
par(mfrow = c(1, 2), mar = c(6.2, 4.2, 2.4, 0.6), oma = c(1.6, 0, 0, 0), las = 2)
floor_at <- 0.5 / min(as.numeric(vapply(summaries, function(s) s$value[s$measure == "eligible_pairs"],
                                        numeric(1))))
for (arm in ARMS) {
  d <- dist[dist$arm == arm, ]
  x <- seq_len(nrow(d))
  clip <- function(v) pmax(v, floor_at)
  plot(x, clip(d$observed_fraction), type = "n", log = "y", ylim = c(floor_at, 1), xaxt = "n",
       xlab = "", ylab = "Fraction of eligible patient pairs",
       main = if (arm == "hydra") "HYDRA vs clinical" else "Ridge vs clinical")
  rect(x - 0.4, floor_at, x + 0.4, clip(d$observed_fraction),
       col = ifelse(x < 11, "#D55E00", ifelse(x > 11, "#0072B2", "grey60")), border = NA)
  segments(x, clip(d$reference_q025), x, clip(d$reference_q975), lwd = 1.6)
  points(x, clip(d$reference_mean), pch = 21, bg = "white", cex = 0.8)
  axis(1, at = c(1, 3, 6, 9, 11, 13, 16, 19, 21),
       labels = c("-1", "-0.8", "-0.5", "-0.2", "0", "0.2", "0.5", "0.8", "1"), cex.axis = 0.8)
  abline(v = c(2.5, 19.5), lty = 3)
  mtext("Net correction probability per pair", 1, line = 3, las = 0, cex = 0.9)
}
mtext(paste("Bars: observed. Points and lines: label-permutation reference (mean, central 95%).",
            "Dotted: |net| = 0.8. Empty bins sit on the floor."), 1, outer = TRUE, cex = 0.65, las = 0)
invisible(dev.off())

runtime[nrow(runtime) + 1, ] <- list("total", as.numeric(difftime(Sys.time(), started, units = "secs")))
write_table(runtime, "runtime")
stopifnot(all(acceptance$passed))
cat("WP5 complete. All acceptance checks passed.\n")
