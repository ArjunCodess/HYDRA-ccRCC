# Synthetic fixtures for WP5. No project data is read. Run: Rscript analysis/r4/reordering/test.R
suppressPackageStartupMessages(library(survival))
source("analysis/r4/reordering/functions.R")

check <- function(name, ok) {
  if (!isTRUE(ok)) stop("FAILED: ", name)
  cat("ok -", name, "\n")
}

# Comparability: event/censor ties compare, event/event ties and censored-first pairs do not.
time <- c(1, 2, 2, 2, 3, 4)
event <- c(1, 1, 1, 0, 0, 1)
p <- comparable_pairs(time, event)
got <- paste(p$first, p$second)
want <- c(paste(1, 2:6), "2 4", "2 5", "2 6", "3 4", "3 5", "3 6")
check("comparable pairs by hand", setequal(got, want) && length(got) == length(want))

# Every transition category.
codes <- outer(c(0, 0.5, 1), c(0, 0.5, 1), category_code)
check("category codes", identical(CATEGORIES[t(codes)], CATEGORIES) &&
        CATEGORIES[category_code(0, 1)] == "corrections" && CATEGORIES[category_code(1, 0)] == "harms")
check("gains equal credit differences",
      all(GAIN[category_code(rep(c(0, .5, 1), each = 3), rep(c(0, .5, 1), 3))] ==
            rep(c(0, .5, 1), 3) - rep(c(0, .5, 1), each = 3)))

# Random cohort with ties in time and in scores.
set.seed(1)
n <- 60
draws <- 120
time <- sample(1:25, n, TRUE)
event <- rbinom(n, 1, 0.5)
pairs <- comparable_pairs(time, event)
P <- length(pairs$first)
clinical <- matrix(sample(1:15, n * draws, TRUE), n, draws)
augmented <- clinical + matrix(sample(-3:3, n * draws, TRUE), n, draws)
out <- matrix(runif(n * draws) > 0.6, n, draws)
clinical[out] <- NA
augmented[out] <- NA
obs <- observe(pairs, clinical, augmented)
counts <- pair_counts(obs$pair, category_code(obs$cc, obs$ac), P)

# Independent reconciliation with survival::concordance, draw by draw.
reconciled <- vapply(seq_len(draws), function(d) {
  keep <- !out[, d]
  vapply(list(list(clinical, obs$cc), list(augmented, obs$ac)), function(arm) {
    k <- concordance(Surv(time[keep], event[keep]) ~ arm[[1]][keep, d], reverse = TRUE)$count
    mine <- arm[[2]][obs$draw == d]
    all(c(sum(mine == 1), sum(mine == 0), sum(mine == 0.5)) ==
          k[c("concordant", "discordant", "tied.x")])
  }, logical(1))
}, logical(2))
check("counts match survival::concordance", all(reconciled))

# Brute force for one pair.
target <- which.max(rowSums(counts))
i <- pairs$first[target]
j <- pairs$second[target]
both <- which(!out[i, ] & !out[j, ])
cc <- sign(clinical[i, both] - clinical[j, both]) / 2 + 0.5
ac <- sign(augmented[i, both] - augmented[j, both]) / 2 + 0.5
m <- pair_measures(counts)
check("pair counts by brute force",
      m$joint[target] == length(both) && abs(m$net[target] - mean(ac - cc)) < 1e-12 &&
        m$corrections[target] == sum(cc == 0 & ac == 1) && m$harms[target] == sum(cc == 1 & ac == 0))

# Swapping model labels reverses every net change.
swapped <- observe(pairs, augmented, clinical)
s <- pair_measures(pair_counts(swapped$pair, category_code(swapped$cc, swapped$ac), P))
check("swap reverses net", all(s$net == -m$net, na.rm = TRUE) && identical(s$joint, m$joint))
check("swap exchanges corrections and harms",
      identical(s$corrections, m$harms) && identical(s$harms, m$corrections) &&
        identical(s$beneficial, m$harmful) && identical(s$harmful, m$beneficial))

# Identical predictors give zero change.
same <- observe(pairs, clinical, clinical)
z <- pair_measures(pair_counts(same$pair, category_code(same$cc, same$ac), P))
check("identical predictors change nothing",
      all(z$net == 0, na.rm = TRUE) && sum(z$corrections) == 0 && sum(z$harms) == 0 &&
        !any(z$beneficial | z$harmful))

# 30-draw rule and the 80% threshold are inclusive.
toy <- matrix(0L, 4, 9, dimnames = list(NULL, CATEGORIES))
toy[1, c("corrections", "right_right")] <- c(24L, 6L)   # 30 draws, exactly 80%
toy[2, c("corrections", "right_right")] <- c(23L, 7L)
toy[3, "corrections"] <- 29L                             # too few draws
toy[4, c("harms", "wrong_wrong")] <- c(40L, 10L)
t4 <- pair_measures(toy)
check("threshold and minimum draws",
      identical(unname(t4$beneficial), c(TRUE, FALSE, FALSE, FALSE)) &&
        identical(unname(t4$harmful), c(FALSE, FALSE, FALSE, TRUE)) &&
        identical(unname(t4$eligible), c(TRUE, TRUE, FALSE, TRUE)))

# Gene recurrence against a brute-force loop over ordered pairs of draws.
gene <- sample(c(1:4, NA), draws, TRUE)
code <- category_code(obs$cc, obs$ac)
keep <- m$eligible
a <- gene_agreement(obs, gene, keep, P, code, "corrections")
num <- den <- c(0, 0)
for (pp in which(keep)) {
  w <- which(obs$pair == pp & !is.na(gene[obs$draw]))
  g <- gene[obs$draw[w]]
  k <- code[w] == 3L
  equal <- outer(g, g, "==")
  off <- !diag(length(w))
  num <- num + c(sum(outer(k, k) & equal & off), sum(outer(k, k) & !equal))
  den <- den + c(sum((k & off) & equal), sum(k * !equal))
}
check("gene recurrence by brute force",
      isTRUE(all.equal(unname(a[c("same_gene", "different_gene")]), num / den)))

# A fallback draw (augmented = clinical) adds joint draws and no change.
with_fallback <- observe(pairs, cbind(clinical, clinical[, 1]), cbind(augmented, clinical[, 1]))
f <- pair_counts(with_fallback$pair, category_code(with_fallback$cc, with_fallback$ac), P)
check("fallback draw changes nothing",
      identical(f[, "corrections"], counts[, "corrections"]) &&
        identical(f[, "harms"], counts[, "harms"]) && sum(f) > sum(counts))

# Permutation keeps every draw x stratum count, only allows admissible labels, and is seeded.
set.seed(2)
one <- permute_labels(obs)
set.seed(2)
two <- permute_labels(obs)
check("permutation deterministic", identical(one, two) && !identical(one, obs$ac))
check("permutation keeps stratum counts",
      identical(as.vector(table(obs$stratum, obs$ac)), as.vector(table(obs$stratum, one))))
check("strata fix draw and clinical ordering",
      all(tapply(obs$cc, obs$stratum, function(x) length(unique(x))) == 1) &&
        all(tapply(obs$draw, obs$stratum, function(x) length(unique(x))) == 1))

# Participation: each pair-draw event is counted for both members.
part <- participation(pairs, counts, m$eligible, n)
check("participation totals",
      sum(part$corrections) == 2 * sum(m$corrections[m$eligible]) &&
        sum(part$harms) == 2 * sum(m$harms[m$eligible]) &&
        sum(part$pair_draws) == 2 * sum(m$joint[m$eligible]))
h <- net_histogram(c(-1, -0.05, 0, 0, 0.05, 0.1, 1))
check("histogram covers all values", abs(sum(h) - 1) < 1e-12 && h[["0"]] == 2 / 7 && length(h) == 21)
cat("All WP5 synthetic tests passed.\n")
