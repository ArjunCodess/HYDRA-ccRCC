transfer_seed <- 2026122102L
transfer_grid <- 10^seq(1, -3, length.out = 12L)
transfer_min_shared <- 500L
transfer_panel_size <- 200L
transfer_clinical_terms <- c("age", "grade_high", "t_high")

transfer_mapping_summary <- function(mapping, universe, annotation_version) {
  do.call(rbind, lapply(unique(mapping$platform), function(platform) {
    rows <- mapping[mapping$platform == platform, , drop = FALSE]
    data.frame(platform, org_hs_eg_db_version = annotation_version,
               n_measurements = nrow(rows),
               n_unique_measurements = sum(rows$mapping_status == "unique"),
               n_ambiguous = sum(rows$mapping_status == "ambiguous"),
               n_unmapped = sum(rows$mapping_status == "unmapped"),
               n_unique_symbols = length(unique(na.omit(rows$symbol))),
               n_shared_measurements = sum(rows$symbol %in% universe),
               n_shared_symbols = sum(universe %in% rows$symbol),
               n_required_shared_symbols = transfer_min_shared)
  }))
}

transfer_fit_summary <- function(fit = NULL) {
  tuning <- fit$tuning
  data.frame(status = if (is.null(fit)) "blocked_mapping" else "trained",
             n_clinical_terms = if (is.null(fit)) NA_integer_ else length(fit$terms),
             panel_size = if (is.null(fit)) NA_integer_ else length(fit$panel),
             panel_size_limit = transfer_panel_size,
             selected_lambda = if (is.null(fit)) NA_real_ else fit$lambda,
             lambda_grid_size = length(transfer_grid), lambda_min = min(transfer_grid),
             lambda_max = max(transfer_grid),
             tuning_folds = if (is.null(tuning)) NA_integer_ else tuning$folds,
             tuning_comparable_pairs = if (is.null(tuning)) NA_real_ else tuning$pairs,
             tuning_selected_c = if (is.null(tuning)) NA_real_ else tuning$concordance,
             tuning_best_grid_points = if (is.null(tuning)) NA_integer_ else tuning$best_grid_points,
             seed = transfer_seed)
}

transfer_annotation <- function(ids, keys, hits, platform) {
  stopifnot(length(ids) == length(keys), !anyNA(ids), !anyDuplicated(ids))
  hits <- unique(hits[!is.na(hits$symbol) & nzchar(hits$symbol), ])
  hits <- hits[order(hits$symbol, method = "radix"), ]
  lookup <- split(hits$symbol, hits$key)
  candidates <- unname(lookup[match(keys, names(lookup))])
  n_hits <- lengths(candidates)
  data.frame(platform, measurement = ids, annotation_key = keys,
             symbol = vapply(candidates, function(x) if (length(x) == 1L) x else NA_character_,
                             character(1)),
             candidate_symbols = vapply(candidates, base::paste, character(1), collapse = "|"),
             mapping_status = ifelse(n_hits == 1L, "unique",
                                     ifelse(n_hits > 1L, "ambiguous", "unmapped")))
}

transfer_db_hits <- function(keys, keytype, db) {
  keys <- intersect(unique(keys), AnnotationDbi::keys(db, keytype = keytype))
  found <- AnnotationDbi::select(db, keys = keys, keytype = keytype, columns = "SYMBOL")
  data.frame(key = found[[keytype]], symbol = found$SYMBOL)
}

transfer_geo_hits <- function(keys, db) {
  valid <- AnnotationDbi::keys(db, keytype = "SYMBOL")
  keys <- unique(keys[!is.na(keys) & nzchar(keys) & !keys %in% c("---", "--", "-")])
  tokens <- lapply(strsplit(keys, "[[:space:]]*(?:///|//|/|;|,|[|])[[:space:]]*", perl = TRUE),
                   function(x) unique(trimws(x[nzchar(x)])))
  # Keep each distinct token on a multi-symbol annotation, including retired tokens.
  # This rejects the probe even if only one token survives in the pinned vocabulary.
  keep <- lengths(tokens) > 1L | vapply(tokens, function(x) length(x) == 1L && x %in% valid,
                                       logical(1))
  data.frame(key = rep(keys[keep], lengths(tokens[keep])), symbol = unlist(tokens[keep]))
}

transfer_rank <- function(expr, mapping, universe) {
  stopifnot(identical(rownames(expr), mapping$measurement), !anyDuplicated(universe),
            length(universe) > 0)
  retained <- mapping$symbol %in% universe
  symbols <- mapping$symbol[retained]
  collapsed <- rowsum(expr[retained, , drop = FALSE], symbols, reorder = TRUE)
  collapsed <- collapsed[universe, , drop = FALSE] /
    as.numeric(table(factor(symbols, levels = universe)))
  valid <- colSums(!is.finite(collapsed)) == 0L
  ranked <- matrix(NA_real_, length(universe), ncol(expr),
                   dimnames = list(universe, colnames(expr)))
  tied <- rep(NA_integer_, ncol(expr))
  for (i in which(valid)) {
    values <- collapsed[, i]
    ranked[, i] <- (rank(values, ties.method = "average") - 0.5) / length(universe)
    tied[i] <- sum(duplicated(values) | duplicated(values, fromLast = TRUE))
  }
  list(values = ranked, valid = valid, tied = tied)
}

transfer_preprocess <- function(clinical, ranks, train) {
  x <- as.matrix(clinical[train, transfer_clinical_terms, drop = FALSE])
  kept <- character()
  for (term in colnames(x)) {
    candidate <- cbind(1, x[, c(kept, term), drop = FALSE])
    if (qr(candidate)$rank == ncol(candidate)) kept <- c(kept, term)
  }
  train_ranks <- ranks[, train, drop = FALSE]
  variance <- apply(train_ranks, 1L, var)
  variable <- which(is.finite(variance) & variance > 0)
  order_by_variance <- variable[order(-variance[variable], rownames(ranks)[variable], method = "radix")]
  panel <- rownames(ranks)[head(order_by_variance, transfer_panel_size)]
  if (!length(panel) || !length(kept)) stop("Insufficient variable training predictors.")
  list(terms = kept, panel = panel,
       center = rowMeans(train_ranks[panel, , drop = FALSE]), scale = sqrt(variance[panel]),
       grade_support = sort(unique(x[, "grade_high"])), t_support = sort(unique(x[, "t_high"])))
}

transfer_design <- function(contract, clinical, ranks) {
  stopifnot(identical(clinical$sample, as.character(colnames(ranks))))
  x <- as.matrix(clinical[, contract$terms, drop = FALSE])
  r <- t((ranks[contract$panel, , drop = FALSE] - contract$center) / contract$scale)
  colnames(r) <- paste0("rank:", contract$panel)
  list(clinical = x, augmented = cbind(x, r))
}

transfer_group_folds <- function(patient, event, k = 3L) {
  patients <- unique(patient)
  labels <- event[match(patients, patient)]
  stopifnot(all(labels[match(patient, patients)] == event))
  fold <- integer(length(patients))
  for (label in 0:1) {
    group <- which(labels == label)
    if (length(group) < k) stop("Insufficient patients per event stratum.")
    fold[group[sample.int(length(group))]] <- rep_len(seq_len(k), length(group))
  }
  fold[match(patient, patients)]
}

transfer_concordance <- function(time, event, scores) {
  counts <- survival::concordance(survival::Surv(time, event) ~ scores, reverse = TRUE)$count
  c(credit = unname(counts["concordant"] + 0.5 * counts["tied.x"]),
    pairs = unname(sum(counts[c("concordant", "discordant", "tied.x")])))
}

transfer_ridge <- function(x, clinical, n_clinical) {
  fit <- glmnet::glmnet(x, survival::Surv(clinical$os_time, clinical$os_event), family = "cox",
                        cox.ties = "efron", alpha = 0, lambda = transfer_grid, standardize = FALSE,
                        penalty.factor = c(rep(0, n_clinical), rep(1, ncol(x) - n_clinical)))
  if (!identical(fit$lambda, transfer_grid) || fit$jerr != 0L || any(!is.finite(fit$beta))) {
    stop("The Efron ridge path did not fit the complete fixed lambda grid.")
  }
  as.matrix(fit$beta)
}

transfer_fit <- function(clinical, ranks) {
  stopifnot(identical(clinical$sample, colnames(ranks)))
  set.seed(transfer_seed)
  fold <- transfer_group_folds(clinical$patient, clinical$os_event)
  pooled <- numeric(length(transfer_grid))
  pairs <- 0
  for (i in sort(unique(fold))) {
    train <- which(fold != i)
    test <- which(fold == i)
    spec <- transfer_preprocess(clinical, ranks, train)
    design <- transfer_design(spec, clinical, ranks)
    beta <- transfer_ridge(design$augmented[train, , drop = FALSE], clinical[train, ],
                           length(spec$terms))
    lp <- design$augmented[test, , drop = FALSE] %*% beta
    metrics <- apply(lp, 2L, function(score) {
      transfer_concordance(clinical$os_time[test], clinical$os_event[test], score)
    })
    stopifnot(all(metrics["pairs", ] > 0), length(unique(metrics["pairs", ])) == 1L)
    pooled <- pooled + metrics["credit", ]
    pairs <- pairs + metrics["pairs", 1L]
  }
  best <- which.max(pooled)  # descending grid gives the larger lambda on ties
  spec <- transfer_preprocess(clinical, ranks, seq_len(nrow(clinical)))
  design <- transfer_design(spec, clinical, ranks)
  os <- survival::Surv(clinical$os_time, clinical$os_event)
  common <- survival::coxph(os ~ design$clinical, ties = "efron")
  beta <- transfer_ridge(design$augmented, clinical, length(spec$terms))
  spec$lambda <- transfer_grid[best]
  spec$tuning <- list(folds = length(unique(fold)), pairs = pairs, concordance = pooled[best] / pairs,
                      best_grid_points = sum(pooled == pooled[best]))
  spec$clinical <- setNames(unname(coef(common)), spec$terms)
  spec$augmented <- beta[, best]
  stopifnot(all(is.finite(spec$clinical)), identical(names(spec$augmented), colnames(design$augmented)))
  spec
}

transfer_ids_valid <- function(x) {
  length(x) > 0L && !anyNA(x) && all(nzchar(x)) && !anyDuplicated(x)
}

transfer_score <- function(spec, clinical, ranks) {
  stopifnot(transfer_ids_valid(clinical$sample), transfer_ids_valid(colnames(ranks)),
            identical(rownames(ranks), spec$universe))
  match_expr <- match(clinical$sample, colnames(ranks))
  present <- !is.na(match_expr)
  mapped <- present
  mapped[present] <- colSums(!is.finite(ranks[, match_expr[present], drop = FALSE])) == 0L
  supported <- is.finite(clinical$age) & clinical$grade_high %in% spec$grade_support &
    clinical$t_high %in% spec$t_support
  keep <- mapped & supported
  dat <- clinical[keep, , drop = FALSE]
  design <- transfer_design(spec, dat, ranks[, match_expr[keep], drop = FALSE])
  list(scores = data.frame(sample = dat$sample,
                           clinical_lp = drop(design$clinical %*% spec$clinical),
                           augmented_lp = drop(design$augmented %*% spec$augmented)),
       present = present, mapped = mapped, supported = supported)
}

transfer_join_labels <- function(scores, labels) {
  stopifnot(transfer_ids_valid(labels$sample))
  i <- match(scores$sample, labels$sample)
  scores$os_time <- labels$os_time[i]
  scores$os_event <- labels$os_event[i]
  scores[is.finite(scores$os_time) & scores$os_time > 0 & scores$os_event %in% 0:1, , drop = FALSE]
}

transfer_metrics <- function(data, draws = 1000L) {
  paired <- function(i) {
    clinical <- transfer_concordance(data$os_time[i], data$os_event[i], data$clinical_lp[i])
    augmented <- transfer_concordance(data$os_time[i], data$os_event[i], data$augmented_lp[i])
    stopifnot(clinical["pairs"] == augmented["pairs"])
    a <- unname(clinical["credit"] / clinical["pairs"])
    b <- unname(augmented["credit"] / clinical["pairs"])
    c(clinical_c = a, augmented_c = b, delta_c = b - a, pairs = unname(clinical["pairs"]))
  }
  point <- paired(seq_len(nrow(data)))
  set.seed(transfer_seed)
  boot <- replicate(draws, paired(sample.int(nrow(data), replace = TRUE)))
  valid <- is.finite(boot["delta_c", ])
  estimates <- boot[1:3, valid, drop = FALSE]
  interval <- if (any(valid)) t(apply(estimates, 1L, quantile, probs = c(0.025, 0.975))) else
    matrix(NA_real_, 3L, 2L)
  data.frame(metric = names(point)[1:3], estimate = unname(point[1:3]),
             lower = interval[, 1L], upper = interval[, 2L], comparable_pairs = point[[4L]],
             draws = draws, valid_draws = sum(valid))
}
