args <- commandArgs(trailingOnly = TRUE)
# Avoid R 4.6.1 locked-binding errors in repeatedly invoked annotation methods.
invisible(compiler::enableJIT(0L))
if (identical(args, "--smoke")) {
  source("analysis/tests/test_r2_transfer.R")
  quit(save = "no")
}
if (length(args)) stop("Usage: Rscript analysis/54_r2_transfer.R [--smoke]")
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_transfer.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(SummarizedExperiment)
  library(dplyr)
})
start <- proc.time()[["elapsed"]]
stopifnot(as.character(packageVersion("org.Hs.eg.db")) == "3.23.1",
          as.character(packageVersion("glmnet")) == "5.0")
db <- org.Hs.eg.db::org.Hs.eg.db
scratch <- "tmp/r2-transfer"
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
geo_path <- "data/processed/gse29609_series_matrix.rds"
em_root <- "data/raw/arrayexpress/E-MTAB-1980"
em_expr_path <- file.path(em_root, "ccRCC_exp_log_quantile_normalized.txt")
em_clin_path <- file.path(em_root, "supplementary_table_1.xlsx")
paths <- c(FILES$tcga_se, FILES$tcga_clinical, geo_path, em_expr_path, em_clin_path,
           "data/raw/geo/GSE29609_series_matrix.txt.gz")
manifest <- read.csv("results/tables/input_manifest.csv")
i <- match(paths, manifest$path)
hashes <- tools::md5sum(paths)
stopifnot(!anyNA(i), !anyNA(hashes), all(hashes == manifest$md5[i]),
          all(file.info(paths)$size == manifest$bytes[i]))
print(hashes)

geo <- readRDS(geo_path)
geo_features <- Biobase::fData(geo)
geo_expr <- Biobase::exprs(geo)
geo_pd <- Biobase::pData(geo)
geo_keys <- trimws(geo_features[["Gene symbol"]])
geo_map <- transfer_annotation(rownames(geo_features), geo_keys, transfer_geo_hits(geo_keys, db),
                               "GSE29609")
geo_covar <- data.frame(sample = rownames(geo_pd),
                       age = as.numeric(geo_pd[["age at diagnosis (y):ch1"]]),
                       grade_high = as.numeric(geo_pd[["fuhrman grade:ch1"]]) >= 3,
                       t_high = as.numeric(geo_pd[["t (tnm stage):ch1"]]) >= 3)
stopifnot(identical(rownames(geo_features), rownames(geo_expr)))
geo_protocol <- unique(geo_pd$data_processing)
stopifnot(length(geo_protocol) == 1L, all(geo_pd$platform_id == "GPL1708"))
# Columns are converted into outcomes only after both score files are written.
geo_labels <- function() {
  time_col <- "survival time:ch1"
  event_col <- "death (1=yes, 0=no):ch1"
  if (!all(c(time_col, event_col) %in% names(geo_pd)) ||
      !all(na.omit(geo_pd[[event_col]]) %in% c("0", "1"))) return(NULL)
  data.frame(sample = rownames(geo_pd), os_time = as.numeric(geo_pd[[time_col]]),
             os_event = as.integer(geo_pd[[event_col]]))
}
rm(geo, geo_features)

em_pd <- readxl::read_excel(em_clin_path, sheet = 1, skip = 1)
em_covar <- em_pd |>
  filter(.data[["gene expression profile"]] %in% c("ccA", "ccB")) |>
  transmute(sample = as.character(.data[["sample ID"]]), age = as.numeric(Age),
            grade_high = suppressWarnings(as.numeric(.data[["Fuhrman grade"]])) >= 3,
            t_high = case_when(grepl("^pT[12]", .data[["Stage at diagnosis"]]) ~ FALSE,
                               grepl("^pT[34]", .data[["Stage at diagnosis"]]) ~ TRUE)) |>
  as.data.frame()
em_raw <- readr::read_tsv(em_expr_path, name_repair = "minimal", show_col_types = FALSE,
                          col_types = readr::cols(REF = readr::col_character(),
                                                 SystematicName = readr::col_character(),
                                                 .default = readr::col_double()))
readr::stop_for_problems(em_raw)
em_keys <- sub("\\.[0-9]+$", "", em_raw$SystematicName)
# The platform repeats some probes at distinct feature positions.
em_probe_annotation <- unique(data.frame(probe = em_raw$REF, key = em_keys))
stopifnot(transfer_ids_valid(em_probe_annotation$probe))
em_ids <- paste(em_raw$REF, em_raw[["Feature Numbers"]], sep = ":")
em_map <- transfer_annotation(em_ids, em_keys, transfer_db_hits(em_keys, "REFSEQ", db), "E-MTAB-1980")
em_expr <- as.matrix(em_raw[, setdiff(seq_along(em_raw), match(c("REF", "Feature Numbers", "SystematicName"),
                                                            names(em_raw))), drop = FALSE])
rownames(em_expr) <- em_map$measurement
rm(em_raw)
em_labels <- function() {
  time_col <- "observation period (month)"
  if (!all(c(time_col, "outcome") %in% names(em_pd))) return(NULL)
  profiled <- em_pd[em_pd[["gene expression profile"]] %in% c("ccA", "ccB"), ]
  outcome <- tolower(profiled$outcome)
  if (!all(na.omit(outcome) %in% c("alive", "dead"))) return(NULL)
  data.frame(sample = as.character(profiled[["sample ID"]]), os_time = as.numeric(profiled[[time_col]]),
             os_event = match(outcome, c("alive", "dead")) - 1L)
}
message("Loading the local TCGA assay.")
se <- readRDS(FILES$tcga_se)
counts <- SummarizedExperiment::assay(se, "unstranded")
meta <- as.data.frame(SummarizedExperiment::colData(se)) |>
  tibble::rownames_to_column("sample_barcode") |>
  filter(.data$sample_type == "Primary Tumor")
rm(se)
meta <- select_tcga_patient_samples(meta, counts)
raw_clin <- readr::read_csv(FILES$tcga_clinical, show_col_types = FALSE)
stopifnot(transfer_ids_valid(raw_clin$submitter_id), transfer_ids_valid(meta$patient_barcode))
tcga <- meta |>
  transmute(sample = sample_barcode, patient = patient_barcode) |>
  inner_join(raw_clin, by = c("patient" = "submitter_id")) |>
  transmute(sample, patient, os_time, os_event, age = as.numeric(age_at_diagnosis) / 365.25,
            grade_high = case_when(normalize_grade(tumor_grade) %in% c("G1", "G2") ~ FALSE,
                                   normalize_grade(tumor_grade) %in% c("G3", "G4") ~ TRUE),
            t_high = case_when(grepl("^T[12]", ajcc_pathologic_t) ~ FALSE,
                               grepl("^T[34]", ajcc_pathologic_t) ~ TRUE)) |>
  arrange(patient) |>
  as.data.frame()
tcga_expr <- counts[, tcga$sample, drop = FALSE]
tcga_keys <- sub("\\..*$", "", rownames(counts))
tcga_map <- transfer_annotation(rownames(counts), tcga_keys, transfer_db_hits(tcga_keys, "ENSEMBL", db),
                                "TCGA-KIRC")
rm(counts)
invisible(gc())

maps <- list("TCGA-KIRC" = tcga_map, GSE29609 = geo_map, "E-MTAB-1980" = em_map)
universe <- sort(Reduce(intersect, lapply(maps, function(x) unique(na.omit(x$symbol)))),
                 method = "radix")
mapping <- bind_rows(maps)
mapping$universe_order <- match(mapping$symbol, universe)
mapping$org_hs_eg_db_version <- as.character(packageVersion("org.Hs.eg.db"))
output <- function(table, name) {
  write_csv_atomic(table, file.path(DIRS$tables, paste0("r2_transfer_", name, ".csv")))
}
write_csv_atomic(mapping, file.path(scratch, "r2_transfer_mapping.csv"))
mapping_summary <- transfer_mapping_summary(mapping, universe, unique(mapping$org_hs_eg_db_version))
output(mapping_summary, "mapping")

expr <- list("TCGA-KIRC" = tcga_expr, GSE29609 = geo_expr, "E-MTAB-1980" = em_expr)
rm(tcga_expr, geo_expr, em_expr)
targets <- list(GSE29609 = geo_covar, "E-MTAB-1980" = em_covar)
preprocessing <- c("TCGA-KIRC" = "STAR unstranded counts",
                   GSE29609 = geo_protocol, "E-MTAB-1980" = "Depositor log quantile normalized")
endpoint <- c("TCGA-KIRC" = "TCGA overall survival (days)",
              GSE29609 = "Deposited survival time and death indicator (separate from cancer death), unit and origin unverified",
              "E-MTAB-1980" = "Deposited observation period (months) and alive/dead status, time origin unverified")
scope <- c("TCGA-KIRC" = "Model training",
           GSE29609 = "Assay mismatch stress test only (two-channel pooled tumor reference)",
           "E-MTAB-1980" = "Exploratory comparison using deposited observation time and vital status")
cohorts <- c(list("TCGA-KIRC" = tcga), targets)
flow <- bind_rows(lapply(names(cohorts), function(cohort) {
  counts <- mapping_summary[match(cohort, mapping_summary$platform),
                            c("n_measurements", "n_ambiguous", "n_unmapped", "n_unique_measurements",
                              "n_unique_symbols", "n_shared_measurements", "n_shared_symbols")]
  data.frame(cohort, preprocessing = preprocessing[[cohort]], endpoint = endpoint[[cohort]],
             n_expression_samples = ncol(expr[[cohort]]), n_metadata_eligible = nrow(cohorts[[cohort]]),
             counts,
             n_nonfinite_rank_samples = NA_integer_, n_samples_with_ties = NA_integer_,
             median_tied_symbols = NA_real_, max_tied_symbols = NA_integer_,
             n_accession_matches = NA_integer_, n_id_unmatched = NA_integer_,
             n_incomplete_or_unsupported_covariates = NA_integer_, n_scored = NA_integer_,
             n_valid_outcomes = NA_integer_, n_events_before_paired_exclusions = NA_integer_,
             n_paired = NA_integer_, n_events_paired = NA_integer_, score_md5 = NA_character_,
             model_md5 = NA_character_, status = "pending", reason = NA_character_,
             interpretation_scope = scope[[cohort]])
}))
metrics_template <- data.frame(metric = "delta_c", estimate = NA_real_, lower = NA_real_,
                               upper = NA_real_, comparable_pairs = NA_real_,
                               draws = 1000L, valid_draws = 0L)
fit_summary <- transfer_fit_summary()
coefficients <- data.frame(arm = character(), term = character(), term_order = integer(),
                           center = numeric(), scale = numeric(), beta = numeric(), lambda = numeric())
metrics <- list()
if (length(universe) < transfer_min_shared) {
  flow$status <- "blocked_mapping"
  flow$reason <- "Fewer than 500 shared symbols."
} else {
  ranked <- lapply(names(expr), function(cohort) transfer_rank(expr[[cohort]], maps[[cohort]], universe))
  names(ranked) <- names(expr)
  rm(expr)
  for (i in seq_along(ranked)) {
    r <- ranked[[i]]
    ties <- r$tied[r$valid]
    flow$n_nonfinite_rank_samples[i] <- sum(!r$valid)
    flow$n_samples_with_ties[i] <- sum(ties > 0)
    if (length(ties)) {
      flow$median_tied_symbols[i] <- median(ties)
      flow$max_tied_symbols[i] <- max(ties)
    }
  }
  tcga_clinical_ok <- is.finite(tcga$age) & complete.cases(tcga[, transfer_clinical_terms])
  tcga_endpoint_ok <- is.finite(tcga$os_time) & tcga$os_time > 0 & tcga$os_event %in% 0:1
  train <- tcga_clinical_ok & tcga_endpoint_ok & ranked[["TCGA-KIRC"]]$valid
  fit <- transfer_fit(tcga[train, ], ranked[["TCGA-KIRC"]]$values[, train, drop = FALSE])
  fit_summary <- transfer_fit_summary(fit)
  fit$tuning <- NULL
  fit$universe <- universe
  fit$contract <- list(minimum_shared = transfer_min_shared, rank = "(average rank - 0.5) / universe size",
                       collapse = "arithmetic mean; require every mapped measurement to be finite",
                       encoding = "age in years; grade 3/4 vs 1/2; T3/T4 vs T1/T2",
                       hash = hashes, lambda_grid = transfer_grid, seed = transfer_seed)
  fit$mapping <- mapping[!is.na(mapping$universe_order),
                         c("platform", "measurement", "symbol", "universe_order")]
  fit_path <- file.path(scratch, "locked_model.rds")
  write_rds_atomic(fit, fit_path)
  flow$model_md5 <- unname(tools::md5sum(fit_path))
  flow$n_incomplete_or_unsupported_covariates[1] <- sum(!tcga_clinical_ok)
  flow$n_valid_outcomes[1] <- sum(tcga_endpoint_ok)
  flow$n_events_before_paired_exclusions[1] <- sum(tcga$os_event[tcga_endpoint_ok])
  flow$n_paired[1] <- sum(train)
  flow$n_events_paired[1] <- sum(tcga$os_event[train])
  flow$status[1] <- "trained"
  coefficients <- bind_rows(
    data.frame(arm = "clinical", term = names(fit$clinical), term_order = seq_along(fit$clinical),
               center = 0, scale = 1, beta = unname(fit$clinical), lambda = NA_real_),
    data.frame(arm = "augmented", term = names(fit$augmented), term_order = seq_along(fit$augmented),
               center = c(rep(0, length(fit$terms)), unname(fit$center)),
               scale = c(rep(1, length(fit$terms)), unname(fit$scale)),
               beta = unname(fit$augmented), lambda = fit$lambda))
  scored <- list()
  for (cohort in names(targets)) {
    i <- match(cohort, flow$cohort)
    covariates <- targets[[cohort]]
    ranks <- ranked[[cohort]]$values
    target_ids <- union(covariates$sample, colnames(ranks))
    other <- targets[[setdiff(names(targets), cohort)]]
    other_ranks <- ranked[[setdiff(names(targets), cohort)]]$values
    cross <- intersect(target_ids, c(meta$sample_barcode, meta$patient_barcode,
                                     other$sample, colnames(other_ranks)))
    flow$n_accession_matches[i] <- length(cross)
    flow$n_id_unmatched[i] <- sum(!covariates$sample %in% colnames(ranks))
    if (!transfer_ids_valid(covariates$sample) || !transfer_ids_valid(colnames(ranks)) ||
        length(cross) || flow$n_id_unmatched[i] > 0L) {
      flow$status[i] <- "blocked_identity"
      flow$reason[i] <- "Blank, duplicate, unmatched or overlapping accession IDs."
      next
    }
    s <- transfer_score(fit, covariates, ranks)
    flow$n_incomplete_or_unsupported_covariates[i] <- sum(!s$supported)
    scores <- s$scores[order(s$scores$sample, method = "radix"), ]
    flow$n_scored[i] <- nrow(scores)
    if (!nrow(scores)) {
      flow$status[i] <- if (any(s$mapped)) "blocked_covariates" else "blocked_mapping"
      flow$reason[i] <- "No target rows meet the frozen assay and covariate support."
      next
    }
    path <- file.path(scratch, paste0(cohort, "_scores.csv"))
    write_csv_atomic(scores, path)
    flow$score_md5[i] <- unname(tools::md5sum(path))
    message(cohort, " pre-label score MD5: ", flow$score_md5[i])
    scored[[cohort]] <- scores
  }

  # Join labels only after all eligible targets have a locked, hashed score file.
  loaders <- list(GSE29609 = geo_labels, "E-MTAB-1980" = em_labels)
  for (cohort in names(scored)) {
    i <- match(cohort, flow$cohort)
    labels <- loaders[[cohort]]()
    if (is.null(labels)) {
      flow$status[i] <- "blocked_endpoint"
      flow$reason[i] <- "Deposited time or event fields or event coding unresolved."
      next
    }
    if (!transfer_ids_valid(labels$sample) || !all(scored[[cohort]]$sample %in% labels$sample)) {
      flow$status[i] <- "blocked_identity"
      flow$reason[i] <- "Outcome identifiers are nonunique or do not cover scored samples."
      next
    }
    valid <- is.finite(labels$os_time) & labels$os_time > 0 & labels$os_event %in% 0:1
    flow$n_valid_outcomes[i] <- sum(valid)
    flow$n_events_before_paired_exclusions[i] <- sum(labels$os_event[valid])
    dat <- transfer_join_labels(scored[[cohort]], labels)
    flow$n_paired[i] <- nrow(dat)
    flow$n_events_paired[i] <- sum(dat$os_event)
    if (nrow(dat) < 2L || !flow$n_events_paired[i] ||
        transfer_concordance(dat$os_time, dat$os_event, dat$clinical_lp)[["pairs"]] == 0) {
      flow$status[i] <- "blocked_endpoint"
      flow$reason[i] <- "No paired comparable survival observations."
      next
    }
    metrics[[cohort]] <- transfer_metrics(dat)
    flow$status[i] <- "evaluated"
  }
}
write_csv_atomic(coefficients, file.path(scratch, "r2_transfer_coefficients.csv"))
output(fit_summary, "coefficients")
output(flow, "cohort_flow")
output(bind_rows(lapply(names(targets), function(cohort) {
  i <- match(cohort, flow$cohort)
  result <- metrics[[cohort]]
  if (is.null(result)) result <- metrics_template
  data.frame(cohort, status = flow$status[i], reason = flow$reason[i],
             n = flow$n_paired[i], events = flow$n_events_paired[i], result, seed = transfer_seed,
             interval_scope = "Paired patient bootstrap conditional on locked TCGA fits")
})), "metrics")
message(sprintf("Package B finished in %.1f seconds.", proc.time()[["elapsed"]] - start))
