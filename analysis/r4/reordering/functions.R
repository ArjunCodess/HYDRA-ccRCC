# Pure functions for WP5 (patient-pair ranking changes). No file access, no random seeds set here.

# Code of a (clinical credit, augmented credit) combination is 6 * clinical + 2 * augmented + 1.
CATEGORIES <- c("wrong_wrong", "errors_softened_to_ties", "corrections",
                "ties_resolved_wrongly", "tied_tied", "ties_resolved_correctly",
                "harms", "correct_softened_to_ties", "right_right")
GAIN <- c(0, 0.5, 1, -0.5, 0, 0.5, -1, -0.5, 0)
MIN_JOINT <- 30L
THRESHOLD <- 0.8
MIN_CHANGED <- 10L
MARGIN_BINS <- 10L
NET_BREAKS <- seq(-1, 1, by = 0.1)

# Survival-comparable pairs: `first` has the event and the shorter time, or an equal time while
# `second` is censored (survival::concordance's rule; two events at one time do not compare).
comparable_pairs <- function(time, event) {
  stopifnot(length(time) == length(event), all(is.finite(time)), all(event %in% c(0, 1)))
  second <- lapply(seq_along(time), function(i) {
    if (event[i] != 1) return(integer(0))
    which(time > time[i] | (time == time[i] & event == 0))
  })
  list(first = rep.int(seq_along(time), lengths(second)), second = as.integer(unlist(second)))
}

credit <- function(lp, i, j) (lp[i] > lp[j]) + 0.5 * (lp[i] == lp[j])

# Long table of (pair, draw) observations. `clinical` and `augmented` are patient x draw matrices
# holding NA where the patient is not out of bag in that draw.
observe <- function(pairs, clinical, augmented, bins = MARGIN_BINS) {
  stopifnot(identical(dim(clinical), dim(augmented)), identical(is.na(clinical), is.na(augmented)))
  per_draw <- lapply(seq_len(ncol(clinical)), function(d) {
    cl <- clinical[, d]
    oob <- !is.na(cl)
    id <- which(oob[pairs$first] & oob[pairs$second])
    i <- pairs$first[id]
    j <- pairs$second[id]
    cc <- credit(cl, i, j)
    ac <- credit(augmented[, d], i, j)
    # Margin strata: equal-count bins of |clinical margin| within draw and clinical status.
    margin <- abs(cl[i] - cl[j])
    status <- as.integer(2 * cc) + 1L
    bin <- integer(length(id))
    for (s in unique(status)) {
      w <- which(status == s)
      bin[w] <- as.integer(ceiling(bins * rank(margin[w], ties.method = "first") / length(w)))
    }
    list(pair = id, draw = rep.int(d, length(id)), cc = cc, ac = ac,
         stratum = (d - 1L) * 3L * bins + (status - 1L) * bins + bin)
  })
  out <- lapply(setNames(nm = c("pair", "draw", "cc", "ac", "stratum")),
                function(name) unlist(lapply(per_draw, `[[`, name), use.names = FALSE))
  o <- order(out$stratum, method = "radix")
  lapply(out, `[`, o)
}

category_code <- function(cc, ac) as.integer(6 * cc + 2 * ac) + 1L

# Pair x category counts of draws.
pair_counts <- function(pair, code, n_pairs) {
  matrix(tabulate((code - 1L) * n_pairs + pair, nbins = 9L * n_pairs), n_pairs, 9L,
         dimnames = list(NULL, CATEGORIES))
}

pair_measures <- function(counts, min_joint = MIN_JOINT, threshold = THRESHOLD) {
  joint <- rowSums(counts)
  corrections <- counts[, "corrections"]
  harms <- counts[, "harms"]
  eligible <- joint >= min_joint
  list(joint = joint, eligible = eligible,
       net = ifelse(joint > 0, drop(counts %*% GAIN) / joint, NA_real_),
       corrections = corrections, harms = harms,
       beneficial = eligible & corrections >= threshold * joint - 1e-9,
       harmful = eligible & harms >= threshold * joint - 1e-9)
}

# Fraction of eligible pairs per bin of the net correction probability. Exact zero has its own bin;
# the other bins are (lower, upper] above zero and [lower, upper) below it.
net_histogram <- function(net, breaks = NET_BREAKS) {
  neg <- breaks[breaks <= 1e-9]
  pos <- breaks[breaks >= -1e-9]
  x <- round(net, 10)
  c(table(cut(x[x < 0], round(neg, 10), right = FALSE)), "0" = sum(x == 0),
    table(cut(x[x > 0], round(pos, 10), right = TRUE))) / length(x)
}

# Does a change seen in one draw recur in another draw with the same / a different selected gene?
# Ordered pairs of distinct draws, pooled over patient pairs. `gene` is an integer per draw, NA
# for a fallback draw, which is left out. Returns the counts needed for the three proportions.
gene_agreement <- function(obs, gene, keep_pair, n_pairs, code, category) {
  g <- gene[obs$draw]
  use <- keep_pair[obs$pair] & !is.na(g)
  n_genes <- max(gene, na.rm = TRUE)
  cell <- (g[use] - 1L) * n_pairs + obs$pair[use]
  n <- matrix(tabulate(cell, n_pairs * n_genes), n_pairs, n_genes)
  k <- matrix(tabulate(cell[code[use] == match(category, CATEGORIES)], n_pairs * n_genes),
              n_pairs, n_genes)
  total_n <- rowSums(n)
  total_k <- rowSums(k)
  same_num <- sum(k * (k - 1))
  same_den <- sum(k * pmax(n - 1, 0))
  diff_num <- sum(total_k^2) - sum(k^2)
  diff_den <- sum(total_k * total_n) - sum(k * n)
  c(events = sum(total_k), observations = sum(total_n), marginal = sum(total_k) / sum(total_n),
    same_gene = same_num / same_den, different_gene = diff_num / diff_den,
    same_gene_trials = same_den, different_gene_trials = diff_den)
}

# Statistics shared by the observed labels and their permutations.
reference_statistics <- function(obs, ac, n_pairs, gene = NULL) {
  code <- category_code(obs$cc, ac)
  m <- pair_measures(pair_counts(obs$pair, code, n_pairs))
  net <- m$net[m$eligible]
  stats <- c(fraction_beneficial = mean(m$beneficial[m$eligible]),
             fraction_harmful = mean(m$harmful[m$eligible]),
             mean_net = mean(net), mean_absolute_net = mean(abs(net)), sd_net = sd(net))
  if (!is.null(gene)) {
    for (category in c("corrections", "harms")) {
      a <- gene_agreement(obs, gene, m$eligible, n_pairs, code, category)
      stats[paste0(category, "_recurrence_same_gene")] <- a[["same_gene"]]
      stats[paste0(category, "_recurrence_different_gene")] <- a[["different_gene"]]
    }
  }
  list(statistics = stats, histogram = net_histogram(net))
}

# Permute augmented orderings among observations that share draw, clinical ordering and margin bin
# (`obs` is sorted by stratum). The number of each category per draw and stratum is unchanged.
permute_labels <- function(obs) {
  obs$ac[order(obs$stratum, runif(length(obs$ac)), method = "radix")]
}

# Participation of patients in pair changes, over eligible pairs only.
participation <- function(pairs, counts, eligible, n_patients) {
  sum_by_patient <- function(x) {
    x <- x * eligible
    out <- numeric(n_patients)
    for (side in pairs) {
      s <- rowsum(x, side)
      index <- as.integer(rownames(s))
      out[index] <- out[index] + s[, 1]
    }
    out
  }
  data.frame(pair_draws = sum_by_patient(rowSums(counts)),
             corrections = sum_by_patient(counts[, "corrections"]),
             harms = sum_by_patient(counts[, "harms"]),
             net_credit = sum_by_patient(drop(counts %*% GAIN)))
}
