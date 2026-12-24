# Shared loading for the WP4 entry points. Run from the repository root.

source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/frozen_normalization.R")
source("analysis/functions/nested_benchmark.R")
source("analysis/functions/r2_refit.R")
source("analysis/functions/r3_full_refit.R")
source("analysis/r4/refit/fit.R")
suppressPackageStartupMessages(library(survival))

R4_ROOT <- file.path("tmp", "r4", "refit")
R3_DRAWS <- file.path("tmp", "r3-full-refit", "full", "draws")

# Stream 1 is the full-cohort fit (draw 0), stream d + 1 is draw d. Streams are
# generated in sequence from the Round 3 seed, so the first 61 are Round 3's.
r4_streams <- function(spec, r4) r2_draw_streams(spec$seed, r4$draws + 1L)

r4_sources <- c("analysis/r4/refit/fit.R", "analysis/functions/r3_full_refit.R",
                "analysis/functions/nested_benchmark.R", "analysis/functions/frozen_normalization.R",
                "analysis/functions/r2_refit.R", "analysis/functions/tcga_metadata.R",
                "analysis/functions/patient_samples.R", "analysis/functions/io.R", "analysis/00_config.R")

r4_geo_paths <- function() file.path(DIRS$tables, c("gse40435_limma_tumor_vs_normal.csv",
                                                    "gse53757_limma_tumor_vs_normal.csv"))

r4_load <- function(spec, r4) {
  suppressPackageStartupMessages(library(DESeq2))
  geo_paths <- r4_geo_paths()
  inputs <- c(r2_check_inputs(c(FILES$tcga_se, FILES$tcga_clinical),
                              file.path(DIRS$tables, "input_manifest.csv")),
              tools::md5sum(geo_paths))
  packages <- c("DESeq2", "survival", "glmnet", "dplyr", "readr", "SummarizedExperiment",
                "AnnotationDbi", "org.Hs.eg.db")
  key <- list(
    spec = spec, r4_version = r4$version, inputs = inputs, sources = tools::md5sum(r4_sources),
    versions = c(R = as.character(getRversion()),
                 vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)))
  )
  cohort <- r3_load_cohort(FILES$tcga_se, FILES$tcga_clinical, geo_paths, spec)
  key$cohort <- r3_cohort_digest(cohort)
  invisible(gc())
  list(cohort = cohort, key = key)
}

# The key is frozen by the first process that computes it. A later process whose
# key differs (changed source, input or package) stops instead of mixing records.
r4_freeze_key <- function(key, root = R4_ROOT) {
  path <- file.path(root, "key.rds")
  if (!file.exists(path)) {
    temporary <- paste0(path, ".", Sys.getpid(), ".tmp")
    saveRDS(key, temporary)
    if (!file.exists(path)) file.rename(temporary, path)
    unlink(temporary)
  }
  frozen <- readRDS(path)
  if (!identical(frozen, key)) {
    differs <- names(key)[!vapply(names(key), function(n) identical(frozen[[n]], key[[n]]), logical(1))]
    stop("The checkpoint key differs from ", path, " in: ", paste(differs, collapse = ", "))
  }
  invisible(path)
}

r4_say <- function(...) {
  message(format(Sys.time(), "%d %H:%M:%S "), ...)
  flush(stderr())
}
