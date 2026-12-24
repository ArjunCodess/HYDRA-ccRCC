# WP6 step 5: the one evaluation of the locked Round 2 score in ICGC RECA-EU, exactly as frozen in
# analysis/r4/external/recaeu_contract.md. Scores are written and hashed before outcomes are read.
source("analysis/r4/external/setup.R")
contract <- "analysis/r4/external/recaeu_contract.md"
contract_sha256 <- "95a9c0cdb7abfba34fc237d41740b7cc56882930a013c4e7feac1ac51c6bd4bf"
# Line endings are normalized so that a Windows checkout verifies too.
text <- paste0(paste(readLines(contract, warn = FALSE), collapse = "\n"), "\n")
if (!identical(digest::digest(text, algo = "sha256", serialize = FALSE), contract_sha256)) {
  stop("The frozen RECA-EU contract has changed.")
}
dir <- file.path(R4X$scratch, "icgc_reca_eu")
inputs <- c(counts_raw.tsv.gz = "4decc8044c6f8ba6580ee74e0ccca75600a3aa07606d12278b7b8aa4bbf50f2f",
            covariates.tsv.gz = "5104dca5005467e920bf0fe1e2f59a2d8f6e625884793db3f17b54ea249e982d",
            specimen.tsv.gz = "41edca443c9eb811c8a1ce1f19e16d16ce00a9d158c4188350d37ea1967ce4fa",
            outcomes.tsv.gz = "9197d2152cbb69ed3af4c121d818912e6e717aa5bd479afedbed8cef9ef2b34d")
for (name in names(inputs)) {
  if (!identical(r4x_sha256(file.path(dir, name)), unname(inputs[name]))) stop("Input hash mismatch: ", name)
}
read_tsv_gz <- function(name, ...) read.delim(gzfile(file.path(dir, name)), colClasses = "character",
                                              check.names = FALSE, quote = "", ...)

# ---- expression and covariates only -----------------------------------------------------------------
model <- r3_check_model()
raw <- read_tsv_gz("counts_raw.tsv.gz")
counts <- vapply(raw[, -1L], as.numeric, numeric(nrow(raw)))
rownames(counts) <- raw$gene_id
stopifnot(nrow(counts) == 53598L, ncol(counts) == 136L, all(is.finite(counts)), all(counts >= 0),
          all(counts == floor(counts)))
parts <- do.call(rbind, strsplit(colnames(counts), "|", fixed = TRUE))
specimen <- read_tsv_gz("specimen.tsv.gz")
tumour <- grepl("^Primary tumour", specimen$specimen_type[match(parts[, 2L], specimen$icgc_specimen_id)])
samples <- data.frame(donor = parts[tumour, 1L], specimen = parts[tumour, 2L])
tumour_counts <- counts[, tumour, drop = FALSE]
colnames(tumour_counts) <- samples$donor
donors <- read_tsv_gz("covariates.tsv.gz")
covariates <- r4x_recaeu_covariates(donors, specimen, samples)
stopifnot(nrow(covariates) == 91L)
tcga_patients <- read.csv(FILES$tcga_clinical, stringsAsFactors = FALSE)$submitter_id
tcga_overlap <- length(intersect(c(donors$icgc_donor_id, donors$submitted_donor_id), tcga_patients))
stopifnot(tcga_overlap == 0L)

collapsed <- r3_collapse(tumour_counts, r3_ensembl_symbols(model, rownames(tumour_counts)), model$universe)
ranks <- r3_rank_cols(collapsed)
stopifnot(all(ranks$valid))
features <- r3_features("H0", model, collapsed, ranks = ranks)
covered <- sum(rowSums(!is.na(collapsed)) > 0)
panel_covered <- attr(features, "n_panel_present")

score <- function(t_column, label) {
  dat <- covariates
  dat$t_high <- dat[[t_column]]
  use <- is.finite(dat$age) & dat$grade_high %in% model$grade_support & dat$t_high %in% model$t_support
  dat <- dat[use, ]
  scores <- r3_scores(model, dat, features[, dat$sample, drop = FALSE])
  scores <- scores[order(scores$sample, method = "radix"), ]
  path <- file.path(R4X$scores, paste0("RECA_EU_", label, "_scores.csv"))
  write_csv_atomic(scores, path)
  list(scores = scores, md5 = unname(tools::md5sum(path)), path = path)
}
analyses <- list(primary_pathologic_T = score("t_high", "primary"),
                 sensitivity_donor_stage_T = score("t_high_donor", "donor_t"))
message("Scores written and hashed; reading outcomes.")

# ---- outcomes ----------------------------------------------------------------------------------------
labels <- r4x_recaeu_labels(read_tsv_gz("outcomes.tsv.gz"))
flow <- list()
metrics <- list()
for (label in names(analyses)) {
  s <- analyses[[label]]$scores
  lab <- labels[match(s$sample, labels$sample), ]
  dat <- transfer_join_labels(s, labels)
  deaths <- sum(dat$os_event)
  censor <- if (nrow(dat)) survfit(Surv(os_time, 1 - os_event) ~ 1, data = dat) else NULL
  flow[[label]] <- data.frame(
    analysis = label, donors_with_rna = nrow(covariates), expression_samples = ncol(counts), tumour_samples = nrow(samples),
    universe_symbols_covered = covered, universe_symbols = length(model$universe),
    panel_genes_covered = panel_covered, age_available = sum(is.finite(covariates$age)),
    grade_available = sum(!is.na(covariates$grade_high)), scored = nrow(s),
    excluded_covariates = nrow(covariates) - nrow(s), excluded_unknown_vital_status = sum(is.na(lab$os_event)),
    excluded_no_positive_time = sum(!is.na(lab$os_event) & !(is.finite(lab$os_time) & lab$os_time > 0)),
    analysed = nrow(dat), deaths = deaths,
    t_from_specimen = sum(covariates$t_source[match(s$sample, covariates$sample)] == "specimen_stage"),
    median_followup_days_reverse_km = if (is.null(censor)) NA_real_ else unname(quantile(censor, 0.5)$quantile),
    max_time_days = max(dat$os_time), overlap_with_tcga_patient_ids = tcga_overlap, score_md5 = analyses[[label]]$md5)
  if (deaths < 10) {
    metrics[[label]] <- data.frame(analysis = label, metric = NA_character_, estimate = NA_real_, lower = NA_real_,
                                   upper = NA_real_, p_null_centred = NA_real_, n = nrow(dat), deaths = deaths,
                                   comparable_pairs = NA_real_, draws = 0L, status = "suppressed: fewer than 10 deaths")
    next
  }
  boot <- r4x_paired_bootstrap(dat, draws = r4x_boot_draws, seed = r4x_seed + 2L)
  stopifnot(abs(boot$point["clinical_c"] - r4x_c(dat$os_time, dat$os_event, dat$clinical_lp)) < 1e-12,
            abs(boot$point["augmented_c"] - r4x_c(dat$os_time, dat$os_event, dat$augmented_lp)) < 1e-12)
  q <- apply(boot$draws, 2L, quantile, probs = c(0.025, 0.975))
  metrics[[label]] <- data.frame(
    analysis = label, metric = names(boot$point), estimate = unname(boot$point),
    lower = unname(q[1L, names(boot$point)]), upper = unname(q[2L, names(boot$point)]),
    p_null_centred = c(NA, NA, r4x_null_p(boot$point["delta_c"], boot$draws[, "delta_c"])),
    n = nrow(dat), deaths = deaths, comparable_pairs = boot$pairs, draws = r4x_boot_draws,
    status = "evaluated once")
}
flow <- do.call(rbind, flow)
metrics <- do.call(rbind, metrics)
rownames(flow) <- rownames(metrics) <- NULL
r4x_write(flow, "recaeu_flow")
r4x_write(metrics, "recaeu_metrics")

r4x_finish("recaeu", c(contract, "analysis/r4/external/functions.R", "analysis/r4/external/recaeu.R",
                       "analysis/r4/external/download_recaeu.py", "tmp/r2-transfer/locked_model.rds", FILES$tcga_clinical,
                       file.path(dir, c(names(inputs), "download_manifest.csv"))),
           seeds = r4x_seed + 2L, notes = paste("contract sha256 (LF)", contract_sha256))
