source("analysis/00_config.R")
source("analysis/functions/io.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

source_rows <- tribble(
  ~source_id, ~role, ~url,
  "TCGA-KIRC", "discovery expression and survival", SOURCE_URLS$tcga_gdc,
  "GSE40435", "tumor-normal expression validation", SOURCE_URLS$geo_gse40435,
  "GSE53757", "tumor-normal expression validation", SOURCE_URLS$geo_gse53757,
  "GSE29609", "previously inspected exploratory external survival direction check", SOURCE_URLS$geo_gse29609,
  "E-MTAB-1980", "previously inspected exploratory external survival comparison", SOURCE_URLS$emtab1980,
  "HPA-v25.1", "normal-tissue single-cell source context", SOURCE_URLS$hpa_single_cell,
  "TRACERx-Renal", "multiregion transportability sensitivity", SOURCE_URLS$tracerx_renal,
  "CheckMate-025-Braun", "randomized nivolumab-versus-everolimus treatment-interaction analysis", SOURCE_URLS$checkmate_braun,
  "Aran-2015-CPE", "published consensus TCGA tumor-purity sensitivity", SOURCE_URLS$aran2015_purity_study
) |>
  mutate(
    access_date = NA_character_,
    retrieval = "cached public input; original retrieval date not recorded",
    candidate_definition_role = if_else(
      source_id %in% c("GSE29609", "E-MTAB-1980", "HPA-v25.1", "TRACERx-Renal", "CheckMate-025-Braun", "Aran-2015-CPE"),
      "downstream evaluation only; not used to define the reviewer-driven revised candidate set",
      "part of discovery or upstream replication"
    )
  )

write_csv_atomic(source_rows, file.path(DIRS$tables, "source_provenance.csv"))

input_files <- list.files(DIRS$raw, recursive = TRUE, full.names = TRUE)
input_files <- c(input_files, FILES$tcga_se, FILES$tcga_counts, FILES$tcga_coldata,
                 FILES$tcga_clinical,
                 file.path(DIRS$processed, paste0(c("gse40435", "gse53757", "gse29609"), "_series_matrix.rds")))
input_files <- sort(unique(input_files[file.exists(input_files) & !dir.exists(input_files)]))
input_info <- file.info(input_files)
input_manifest <- tibble(
  path = gsub("\\\\", "/", input_files),
  bytes = as.numeric(input_info$size),
  md5 = unname(tools::md5sum(input_files)),
  provenance = "cached public input; original retrieval date unknown"
)
write_csv_atomic(input_manifest, file.path(DIRS$tables, "input_manifest.csv"))

# A binary connection keeps LF endings on Windows.
session_file <- file("environment/sessionInfo.txt", "wb")
writeLines(sub("[[:space:]]+$", "", capture.output(sessionInfo())), session_file)
close(session_file)

roots <- c("analysis", "results", "docs")
files <- unlist(lapply(roots, function(root) {
  list.files(root, recursive = TRUE, full.names = TRUE, all.files = FALSE)
}))
files <- c(files, "README.md", "protocol.md", "plan.md", "run_pipeline.ps1", "build_paper.ps1",
           "environment/sessionInfo.txt", "environment/package_versions.csv",
           "paper/main.tex", "paper/results_macros.tex", "paper/evidence_matrix.tex",
           "paper/benchmark_table.tex", "paper/ridge_spec_table.tex",
           "paper/main.pdf", "paper/figures/hydra_evidence_overview.svg",
           "paper/figures/hydra_evidence_overview.pdf")
files <- files[file.exists(files) & !dir.exists(files)]
files <- c(files, list.files("paper", pattern = "\\.(tex|bib|csv|pdf|svg)$", full.names = TRUE),
           "environment/review_figures_sessionInfo.txt", "environment/review_tool_versions.txt")
files <- c(files, "environment/limitations_sensitivity_sessionInfo.txt",
           "environment/normalization_correction_sessionInfo.txt", "environment/plate_sensitivity_sessionInfo.txt",
           "rebuild_prediction.ps1", "verify.py", ".github/workflows/verify.yml")
files <- sort(unique(files[file.exists(files) & !dir.exists(files)]))
# Command logging continues after manifest generation. It is an execution record,
# not an immutable result dependency, and is deliberately excluded here.
files <- files[!grepl("(run_manifest|revision_command_log)\\.csv$", files)]
# Local pre-correction RDS backups preserve the audit trail but are ignored by
# Git. Published manifests must not require those workstation-only backups.
files <- files[!grepl("results/archive/normalization_20261004/.*checkpoints/", gsub("\\\\", "/", files))]
# Python bytecode caches are ignored by Git and absent from clean checkouts.
files <- files[!grepl("__pycache__", files, fixed = TRUE)]
info <- file.info(files)

manifest <- tibble(
  path = gsub("\\\\", "/", files),
  bytes = as.numeric(info$size),
  md5 = unname(tools::md5sum(files))
) |>
  arrange(path)

write_csv_atomic(manifest, file.path(DIRS$tables, "run_manifest.csv"))

message("Run manifest complete. Files checksummed: ", nrow(manifest))
