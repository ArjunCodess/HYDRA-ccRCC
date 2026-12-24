# Round 4 WP1: file access. Sourced by run.R, panels.R and the local part of the tests.
# Run from the repository root.

source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/frozen_normalization.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/r4/nulls/functions.R")
suppressPackageStartupMessages(library(survival))

r4n_tmp <- file.path("tmp", "r4", "nulls")

r4n_table <- function(name) file.path(DIRS$tables, name)
r4n_read <- function(name) utils::read.csv(r4n_table(name), stringsAsFactors = FALSE, check.names = FALSE)

r4n_say <- function(...) {
  message(format(Sys.time(), "%H:%M:%S "), ...)
  flush(stderr())
}

r4n_write <- function(data, name) {
  path <- r4n_table(name)
  part <- paste0(path, ".part")
  utils::write.csv(data, part, row.names = FALSE)
  if (file.exists(path)) unlink(path)
  stopifnot(file.rename(part, path))
  invisible(path)
}

# The 517 complete-case patients of analysis/31_nested_selection_benchmark.R, same order.
r4n_patients <- function(meta) {
  clinical <- readr::read_csv(FILES$tcga_clinical, show_col_types = FALSE) |>
    dplyr::transmute(patient_barcode = submitter_id, os_time, os_event,
      age = suppressWarnings(as.numeric(age_at_diagnosis)) / 365.25,
      sex = factor(gender), stage = factor(normalize_stage(ajcc_pathologic_stage)),
      grade = factor(dplyr::case_when(
        normalize_grade(tumor_grade) %in% c("G1", "G2") ~ "Low grade",
        normalize_grade(tumor_grade) %in% c("G3", "G4") ~ "High grade",
        TRUE ~ NA_character_)))
  patients <- meta |>
    dplyr::filter(.data$condition == "TP") |>
    dplyr::inner_join(clinical, by = "patient_barcode") |>
    dplyr::filter(is.finite(os_time), os_time > 0, os_event %in% c(0L, 1L),
                  is.finite(age), !is.na(sex), !is.na(stage), !is.na(grade)) |>
    dplyr::arrange(patient_barcode)
  stopifnot(!anyDuplicated(patients$patient_barcode), nrow(patients) == 517L)
  as.data.frame(patients)
}

# Counts, sample metadata, patients, normals and outer folds, as stage 31 builds them.
r4n_load_counts <- function() {
  se <- readRDS(FILES$tcga_se)
  counts <- SummarizedExperiment::assay(se, "unstranded")
  meta <- as.data.frame(SummarizedExperiment::colData(se)) |>
    tibble::rownames_to_column("sample_barcode") |>
    dplyr::mutate(patient_barcode = substr(sample_barcode, 1, 12),
                  condition = factor(shortLetterCode, levels = c("NT", "TP")))
  rm(se)
  meta <- select_tcga_patient_samples(meta, counts)
  invisible(gc())
  patients <- r4n_patients(meta)
  normals <- meta$sample_barcode[meta$condition == "NT"]
  normal_patients <- meta$patient_barcode[meta$condition == "NT"]
  folds <- lapply(seq_len(10L), function(r) {
    set.seed(RESAMPLING$seed + 22L + r)
    event_stratified_folds(patients$os_event, 5L)
  })
  mm <- stats::model.matrix(~ age + sex + stage + grade, data = patients)
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  list(counts = counts, patients = patients, normals = normals,
       normal_patients = normal_patients, folds = folds, clinical_mm = mm)
}

# Training matrix and fold indices for one outer fold.
r4n_outer_fold <- function(d, repeat_id, fold) {
  test_idx <- which(d$folds[[repeat_id]] == fold)
  train_idx <- which(d$folds[[repeat_id]] != fold)
  normals <- d$normals[!d$normal_patients %in% d$patients$patient_barcode[test_idx]]
  expr <- r4n_fold_expression(d$counts, d$patients$sample_barcode, normals, train_idx, test_idx,
                              THRESHOLDS$min_count, THRESHOLDS$min_samples)
  train <- d$patients[train_idx, ]
  foldid <- with_random_seed(RESAMPLING$seed + 31000L + repeat_id * 10L + fold,
                             event_stratified_folds(train$os_event, 5L))
  list(expr = expr, train_idx = train_idx, test_idx = test_idx, foldid = foldid)
}

# ---- TCGA pools and covariates (no external data) ----

r4n_observed_lists <- function() {
  matched <- r4n_read("funnel_matched_lists.csv")
  matched <- matched[matched$rule == "complete_rule", ]
  full <- r4n_read("high_confidence_candidate_genes.csv")
  stopifnot(nrow(matched) == 22L, nrow(full) == 23L, all(matched$gene_id %in% full$tcga_gene_id))
  list(hydra22 = data.frame(symbol = matched$symbol, gene_id = matched$gene_id,
                            tcga_log_hr = matched$tcga_log_hr),
       hydra23 = data.frame(symbol = full$symbol, gene_id = full$tcga_gene_id,
                            tcga_log_hr = full$main_log_hr))
}

r4n_tcga_pools <- function() {
  all_gene <- r4n_read("tcga_kirc_apeglm_all_gene_survival.csv")
  all_gene <- all_gene[all_gene$model_status == "ok", ]
  rep <- r4n_read("reproducible_deg_tcga_gse40435_gse53757.csv")
  rep <- rep[rep$reproducible_deg %in% c(TRUE, "TRUE"), ]
  i <- match(rep$tcga_gene_id, all_gene$gene_id)
  stopifnot(!anyNA(i), !anyDuplicated(rep$symbol))
  pool_rep <- data.frame(symbol = rep$symbol, all_gene[i, c("gene_id", "log_hr", "statistic")])
  sig <- all_gene[which(all_gene$global_fdr < 0.05), ]
  n_sig <- nrow(sig)
  sig <- sig[!is.na(sig$symbol) & !sig$symbol %in% c("", "NA"), ]
  n_symbol <- nrow(sig)
  sig <- sig[order(sig$global_fdr, sig$gene_id, method = "radix"), ]
  sig <- sig[!duplicated(sig$symbol), ]
  pool_sig <- sig[, c("symbol", "gene_id", "log_hr", "statistic")]
  observed <- r4n_observed_lists()
  for (pool in list(pool_rep, pool_sig)) {
    j <- match(observed$hydra23$gene_id, pool$gene_id)
    stopifnot(!anyNA(j), all(pool$symbol[j] == observed$hydra23$symbol),
              all(sign(pool$log_hr[j]) == sign(observed$hydra23$tcga_log_hr)))
  }
  list(pools = list(reproducible_deg = pool_rep[order(pool_rep$symbol, method = "radix"), ],
                    survival_fdr = pool_sig[order(pool_sig$symbol, method = "radix"), ]),
       flow = data.frame(step = c("reproducible DEG rows", "global survival FDR < 0.05 transcripts",
                                  "of those with a gene symbol", "distinct symbols (survival-FDR pool)"),
                         n = c(nrow(pool_rep), n_sig, n_symbol, nrow(pool_sig))))
}

# Mean and SD of VST over the 517 complete-case tumours.
r4n_tcga_abundance <- function(gene_ids) {
  vst <- readRDS(FILES$tcga_vst)
  coldata <- read_selected_tcga_coldata(FILES$tcga_coldata, FILES$tcga_counts)
  coldata <- coldata[coldata$sample_type == "Primary Tumor", ]
  coldata$condition <- "TP"
  coldata$patient_barcode <- substr(coldata$sample_barcode, 1, 12)
  patients <- r4n_patients(coldata)
  stopifnot(all(gene_ids %in% rownames(vst)), all(patients$sample_barcode %in% colnames(vst)))
  x <- vst[gene_ids, patients$sample_barcode, drop = FALSE]
  rm(vst)
  invisible(gc())
  x
}

# ---- External expression (no outcome field is read by these) ----

r4n_gse29609_expression <- function() {
  gse <- readRDS(file.path(DIRS$processed, "gse29609_series_matrix.rds"))
  feature <- Biobase::fData(gse)
  column <- names(feature)[grepl("gene symbol", tolower(names(feature)), fixed = TRUE)][1]
  symbol <- trimws(sub("( /// | // |;|,).*$", "", as.character(feature[[column]])))
  e <- Biobase::exprs(gse)
  keep <- !is.na(symbol) & symbol != ""
  collapsed <- as.data.frame(e[keep, , drop = FALSE]) |>
    dplyr::mutate(symbol = symbol[keep]) |>
    dplyr::group_by(symbol) |>
    dplyr::summarise(dplyr::across(dplyr::where(is.numeric), mean), .groups = "drop") |>
    tibble::column_to_rownames("symbol") |>
    as.matrix()
  collapsed
}

# Returns the probe matrix and its RefSeq-to-symbol map; genes are averaged on demand.
r4n_emtab_expression <- function() {
  raw <- readr::read_tsv(file.path(DIRS$raw, "arrayexpress", "E-MTAB-1980",
                                   "ccRCC_exp_log_quantile_normalized.txt"),
                         show_col_types = FALSE, progress = FALSE, name_repair = "minimal")
  refseq <- sub("\\.\\d+$", "", as.character(raw$SystematicName))
  ref_map <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db,
                                   keys = unique(refseq[!is.na(refseq) & refseq != ""]),
                                   keytype = "REFSEQ", columns = "SYMBOL")
  ref_map <- unique(ref_map[!is.na(ref_map$SYMBOL), c("REFSEQ", "SYMBOL")])
  raw$refseq <- refseq
  list(raw = raw, map = ref_map)
}

r4n_emtab_collapse <- function(em, symbols, samples) {
  em$raw |>
    dplyr::inner_join(em$map[em$map$SYMBOL %in% symbols, ], by = c("refseq" = "REFSEQ"),
                      relationship = "many-to-many") |>
    dplyr::select(SYMBOL, dplyr::all_of(samples)) |>
    dplyr::mutate(dplyr::across(dplyr::all_of(samples), as.numeric)) |>
    dplyr::group_by(SYMBOL) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(samples), ~ mean(.x, na.rm = TRUE)), .groups = "drop") |>
    tibble::column_to_rownames("SYMBOL") |>
    as.matrix()
}

r4n_md5_table <- function(paths) {
  data.frame(item = "input_md5", key = paths, value = unname(tools::md5sum(paths)))
}
