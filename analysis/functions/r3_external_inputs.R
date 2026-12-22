# Round 3-B input loaders. File access only; no outcome field of any target cohort is read here
# except through the explicit *_labels functions, which the run script calls after score files are
# written and hashed. Requires analysis/00_config.R, io.R, tcga_metadata.R, patient_samples.R and
# r2_transfer.R to be sourced first.

r3_check_model <- function(path = "tmp/r2-transfer/locked_model.rds") {
  md5 <- unname(tools::md5sum(path))
  if (!identical(md5, r3_model_md5)) {
    stop("Locked model MD5 mismatch: ", md5, " (expected ", r3_model_md5, ")")
  }
  model <- readRDS(path)
  stopifnot(length(model$universe) == 16180L, length(model$panel) == 200L, !is.null(model$mapping))
  model
}

# Symbols for expression row names from the model's frozen mapping table (platform-specific).
r3_symbols <- function(model, platform, ids) {
  m <- model$mapping[model$mapping$platform == platform, ]
  m$symbol[match(ids, m$measurement)]
}

# Ensembl IDs to symbols through the frozen TCGA mapping. exact = TRUE matches versioned GDC IDs
# (CPTAC-3 uses the same GDC gene model as TCGA). exact = FALSE strips versions; an unversioned ID that
# maps to two different symbols (for example a PAR_Y copy) is set to NA.
r3_ensembl_symbols <- function(model, ids, exact = FALSE) {
  m <- model$mapping[model$mapping$platform == "TCGA-KIRC", ]
  if (exact) return(m$symbol[match(ids, m$measurement)])
  m$ens <- sub("\\..*$", "", m$measurement)
  pairs <- unique(m[, c("ens", "symbol")])
  conflict <- pairs$ens[duplicated(pairs$ens)]
  pairs$symbol[pairs$ens %in% conflict] <- NA_character_
  pairs <- pairs[!duplicated(pairs$ens), ]
  pairs$symbol[match(sub("\\..*$", "", ids), pairs$ens)]
}

# Covariates only (no survival fields). Ordinal grade and T are for the orientation check.
r3_gse29609_covariates <- function(pd) {
  data.frame(sample = rownames(pd),
             age = as.numeric(pd[["age at diagnosis (y):ch1"]]),
             grade_ord = as.numeric(pd[["fuhrman grade:ch1"]]),
             t_ord = as.numeric(pd[["t (tnm stage):ch1"]]),
             stringsAsFactors = FALSE) |>
    transform(grade_high = as.numeric(grade_ord >= 3), t_high = as.numeric(t_ord >= 3))
}

r3_emtab_covariates <- function(em_pd) {
  prof <- em_pd[em_pd[["gene expression profile"]] %in% c("ccA", "ccB"), ]
  stage <- prof[["Stage at diagnosis"]]
  t_ord <- suppressWarnings(as.numeric(sub("^pT([1-4]).*$", "\\1", ifelse(grepl("^pT[1-4]", stage), stage, NA))))
  data.frame(sample = as.character(prof[["sample ID"]]), age = as.numeric(prof$Age),
             grade_ord = suppressWarnings(as.numeric(prof[["Fuhrman grade"]])), t_ord = t_ord,
             stringsAsFactors = FALSE) |>
    transform(grade_high = as.numeric(grade_ord >= 3), t_high = as.numeric(t_ord >= 3))
}

r3_load_collapsed <- function(model, cache = Sys.getenv("R3_CACHE", "tmp/r3-external/collapsed_cache.rds")) {
  geo_path <- "data/processed/gse29609_series_matrix.rds"
  em_root <- "data/raw/arrayexpress/E-MTAB-1980"
  em_expr_path <- file.path(em_root, "ccRCC_exp_log_quantile_normalized.txt")
  em_clin_path <- file.path(em_root, "supplementary_table_1.xlsx")
  paths <- c(FILES$tcga_se, FILES$tcga_clinical, geo_path, em_expr_path, em_clin_path)
  hashes <- tools::md5sum(paths)
  manifest <- read.csv("results/tables/input_manifest.csv")
  i <- match(paths, manifest$path)
  stopifnot(!anyNA(i), !anyNA(hashes), all(hashes == manifest$md5[i]))
  key <- list(hashes = unname(hashes), model = r3_model_md5, version = 1L)
  if (file.exists(cache)) {
    cached <- readRDS(cache)
    if (identical(cached$key, key)) return(cached$data)
  }
  universe <- model$universe
  geo <- readRDS(geo_path)
  geo_expr <- Biobase::exprs(geo)
  geo_pd <- Biobase::pData(geo)
  gse <- list(collapsed = r3_collapse(geo_expr, r3_symbols(model, "GSE29609", rownames(geo_expr)), universe),
              covariates = r3_gse29609_covariates(geo_pd))
  rm(geo, geo_expr)
  em_pd <- readxl::read_excel(em_clin_path, sheet = 1, skip = 1)
  em_raw <- readr::read_tsv(em_expr_path, name_repair = "minimal", show_col_types = FALSE,
                            col_types = readr::cols(REF = readr::col_character(),
                                                   SystematicName = readr::col_character(),
                                                   .default = readr::col_double()))
  readr::stop_for_problems(em_raw)
  em_ids <- paste(em_raw$REF, em_raw[["Feature Numbers"]], sep = ":")
  em_expr <- as.matrix(em_raw[, setdiff(seq_along(em_raw), match(c("REF", "Feature Numbers", "SystematicName"),
                                                              names(em_raw))), drop = FALSE])
  rownames(em_expr) <- em_ids
  em <- list(collapsed = r3_collapse(em_expr, r3_symbols(model, "E-MTAB-1980", em_ids), universe),
             covariates = r3_emtab_covariates(em_pd))
  rm(em_raw, em_expr)
  se <- readRDS(FILES$tcga_se)
  counts <- SummarizedExperiment::assay(se, "unstranded")
  meta <- as.data.frame(SummarizedExperiment::colData(se)) |>
    tibble::rownames_to_column("sample_barcode") |>
    dplyr::filter(.data$sample_type == "Primary Tumor")
  rm(se)
  meta <- select_tcga_patient_samples(meta, counts)
  raw_clin <- readr::read_csv(FILES$tcga_clinical, show_col_types = FALSE)
  tcga <- meta |>
    dplyr::transmute(sample = sample_barcode, patient = patient_barcode) |>
    dplyr::inner_join(raw_clin, by = c("patient" = "submitter_id")) |>
    dplyr::transmute(sample, patient, os_time, os_event, age = as.numeric(age_at_diagnosis) / 365.25,
                     grade_ord = suppressWarnings(as.numeric(sub("^G", "", normalize_grade(tumor_grade)))),
                     t_ord = suppressWarnings(as.numeric(sub("^T([1-4]).*$", "\\1", ifelse(
                       grepl("^T[1-4]", ajcc_pathologic_t), ajcc_pathologic_t, NA_character_)))),
                     grade_high = dplyr::case_when(normalize_grade(tumor_grade) %in% c("G1", "G2") ~ 0,
                                                   normalize_grade(tumor_grade) %in% c("G3", "G4") ~ 1),
                     t_high = dplyr::case_when(grepl("^T[12]", ajcc_pathologic_t) ~ 0,
                                               grepl("^T[34]", ajcc_pathologic_t) ~ 1)) |>
    dplyr::arrange(patient) |>
    as.data.frame()
  tcga_collapsed <- r3_collapse(counts[, tcga$sample, drop = FALSE],
                                r3_symbols(model, "TCGA-KIRC", rownames(counts)), universe)
  rm(counts)
  invisible(gc())
  data <- list(tcga = list(collapsed = tcga_collapsed, covariates = tcga), gse29609 = gse, emtab1980 = em)
  # The cache only saves time. A failed write (for example a full disk) is ignored and removed.
  dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)
  part <- paste0(cache, ".part")
  saved <- tryCatch({
    saveRDS(list(key = key, data = data), part)
    file.rename(part, cache)
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!isTRUE(saved)) unlink(part)
  data
}

# TCGA training mask exactly as in Round 2 (stage 54): complete clinical terms, valid endpoint, full ranks.
r3_tcga_training <- function(model, tcga) {
  ranks <- r3_rank_cols(tcga$collapsed)
  cov <- tcga$covariates
  clinical_ok <- is.finite(cov$age) & complete.cases(cov[, model$terms])
  endpoint_ok <- is.finite(cov$os_time) & cov$os_time > 0 & cov$os_event %in% 0:1
  train <- clinical_ok & endpoint_ok & ranks$valid
  list(train = train, ranks = ranks)
}

# ---- Outcome loaders (called only after score files are hashed) ----
r3_gse29609_labels <- function() {
  geo_pd <- Biobase::pData(readRDS("data/processed/gse29609_series_matrix.rds"))
  time_col <- "survival time:ch1"
  event_col <- "death (1=yes, 0=no):ch1"
  stopifnot(all(c(time_col, event_col) %in% names(geo_pd)), all(na.omit(geo_pd[[event_col]]) %in% c("0", "1")))
  data.frame(sample = rownames(geo_pd), os_time = as.numeric(geo_pd[[time_col]]),
             os_event = as.integer(geo_pd[[event_col]]))
}

r3_emtab_labels <- function() {
  em_pd <- readxl::read_excel("data/raw/arrayexpress/E-MTAB-1980/supplementary_table_1.xlsx", sheet = 1, skip = 1)
  profiled <- em_pd[em_pd[["gene expression profile"]] %in% c("ccA", "ccB"), ]
  outcome <- tolower(profiled$outcome)
  stopifnot(all(na.omit(outcome) %in% c("alive", "dead")))
  data.frame(sample = as.character(profiled[["sample ID"]]),
             os_time = as.numeric(profiled[["observation period (month)"]]),
             os_event = match(outcome, c("alive", "dead")) - 1L)
}

# ---- CPTAC-3 ----
r3_cptac_expression <- function(dir = "tmp/r3-external/cptac3") {
  m <- readr::read_tsv(file.path(dir, "counts_unstranded.tsv.gz"), show_col_types = FALSE,
                       col_types = readr::cols(gene_id = readr::col_character(), .default = readr::col_double()))
  ids <- m$gene_id
  mat <- as.matrix(m[, -1L])
  rownames(mat) <- ids
  parts <- strsplit(colnames(mat), "|", fixed = TRUE)
  manifest <- read.csv(file.path(dir, "file_manifest.csv"), stringsAsFactors = FALSE)
  list(counts = mat, sample = vapply(parts, `[`, character(1), 1L), file = vapply(parts, `[`, character(1), 2L),
       manifest = manifest)
}

# One primary tumor per patient: largest library, ties broken by lowest sample barcode (pre-registered).
r3_cptac_select <- function(counts, sample, case) {
  lib <- colSums(counts)
  ord <- order(case, -lib, sample, method = "radix")
  keep <- ord[!duplicated(case[ord])]
  sort(keep)
}

r3_cptac_read <- function(path = "tmp/r3-external/cptac3/clinical_outcomes.csv") {
  read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
}

# Covariates only. Does not touch vital status, days to death or follow-up.
r3_cptac_covariates <- function(path = "tmp/r3-external/cptac3/clinical_outcomes.csv") {
  d <- r3_cptac_read(path)
  data.frame(patient = d$case_submitter_id, n_diagnoses = d$n_diagnoses,
             age = as.numeric(d$age_at_diagnosis) / 365.25,
             grade_high = ifelse(d$tumor_grade %in% c("G1", "G2"), 0, ifelse(d$tumor_grade %in% c("G3", "G4"), 1, NA)),
             t_high = ifelse(grepl("^T[12]", d$ajcc_pathologic_t), 0, ifelse(grepl("^T[34]", d$ajcc_pathologic_t), 1, NA)),
             stringsAsFactors = FALSE)
}

# Outcomes: dead -> days_to_death, otherwise days_to_last_follow_up; positive times only downstream.
r3_cptac_labels <- function(path = "tmp/r3-external/cptac3/clinical_outcomes.csv") {
  d <- r3_cptac_read(path)
  time <- ifelse(d$vital_status == "Dead", d$days_to_death, d$days_to_last_follow_up)
  data.frame(patient = d$case_submitter_id, os_time = as.numeric(time),
             os_event = ifelse(d$vital_status == "Dead", 1L, ifelse(d$vital_status == "Alive", 0L, NA_integer_)),
             stringsAsFactors = FALSE)
}

# ---- Dartmouth (GSE337928) ----
r3_dartmouth_expression <- function(dir = "tmp/r3-external/dartmouth") {
  # Base reader on purpose: readr drops the last data row of this file (checked: 24,525 rows).
  d <- read.csv(gzfile(file.path(dir, "GSE337928_DCC_gene_counts.csv.gz")), check.names = FALSE,
                stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 24525L, !anyDuplicated(d$gene_id))
  mat <- as.matrix(d[, setdiff(names(d), c("gene_id", "gene_name"))])
  storage.mode(mat) <- "double"
  rownames(mat) <- d$gene_id
  mat
}

r3_dartmouth_read <- function(path = "tmp/r3-external/dartmouth/clinical_outcomes.csv") {
  read.csv(path, stringsAsFactors = FALSE, na.strings = c("", "NA"))
}

# Covariates only (age, sex, grade, AJCC stage). T category is not recorded in this cohort.
r3_dartmouth_covariates <- function(path = "tmp/r3-external/dartmouth/clinical_outcomes.csv") {
  d <- r3_dartmouth_read(path)
  data.frame(sample = d$library_id, age = as.numeric(d$age),
             grade_high = ifelse(d$grade %in% 1:2, 0, ifelse(d$grade %in% 3:4, 1, NA)),
             stage_high = ifelse(d$stage_ajcc %in% 1:2, 0, ifelse(d$stage_ajcc %in% 3:4, 1, NA)),
             sex = d$sex, stringsAsFactors = FALSE)
}

r3_dartmouth_labels <- function(path = "tmp/r3-external/dartmouth/clinical_outcomes.csv") {
  d <- r3_dartmouth_read(path)
  data.frame(sample = d$library_id, os_time = as.numeric(d$os_days),
             os_event = ifelse(d$vital_status == "Event", 1L, ifelse(d$vital_status == "Censored", 0L, NA_integer_)),
             stringsAsFactors = FALSE)
}
