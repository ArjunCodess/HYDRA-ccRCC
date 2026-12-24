# Round 4 WP1 `nulls`: entry point. Run from the repository root.
#   Rscript analysis/r4/nulls/run.R                 everything; the random-panel part resumes
#   Rscript analysis/r4/nulls/run.R --skip-panels   part (a) and aggregation of saved panel fits
# The long part (b) is normally run first with two workers:
#   powershell -File analysis/r4/nulls/launch.ps1
# Set LC_ALL=C, OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1.

invisible(compiler::enableJIT(0L))
invisible(Sys.setlocale("LC_ALL", "C"))
source("analysis/r4/nulls/data.R")
source("analysis/r4/nulls/associations.R")
source("analysis/r4/nulls/panels.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(setdiff(args, "--skip-panels"))) stop("Usage: run.R [--skip-panels]")

elapsed <- list()
timed <- function(name, expr) {
  t0 <- proc.time()[["elapsed"]]
  force(expr)
  elapsed[[name]] <<- proc.time()[["elapsed"]] - t0
}

timed("prepare_pools_and_draws", r4n_prepare())
timed("external_associations", r4n_associations())
timed("reference_distributions", r4n_reference_distributions())
timed("reproduction_checks", r4n_reproduction_checks())
timed("gene_correlation", r4n_correlation_diagnostic())

if (!"--skip-panels" %in% args) timed("panel_fits", r4n_worker(Inf))
if (dir.exists(r4n_panel_dir)) timed("panel_aggregation", r4n_aggregate())

source("analysis/r4/nulls/figures.R")
timed("figures", r4n_figures())

inputs <- c(FILES$tcga_se, FILES$tcga_vst, FILES$tcga_clinical, FILES$tcga_coldata, FILES$tcga_counts,
            r4n_table(c("tcga_kirc_apeglm_all_gene_survival.csv",
                        "reproducible_deg_tcga_gse40435_gse53757.csv", "funnel_matched_lists.csv",
                        "high_confidence_candidate_genes.csv", "gse40435_limma_tumor_vs_normal.csv",
                        "gse53757_limma_tumor_vs_normal.csv", "nested_benchmark_folds.csv",
                        "nested_benchmark_predictions.csv")),
            file.path(DIRS$processed, "gse29609_series_matrix.rds"),
            file.path(DIRS$raw, "arrayexpress", "E-MTAB-1980",
                      c("ccRCC_exp_log_quantile_normalized.txt", "supplementary_table_1.xlsx")))
code <- c(file.path("analysis", "r4", "nulls",
                    c("run.R", "functions.R", "data.R", "associations.R", "panels.R", "figures.R",
                      "amendment.md")),
          "analysis/functions/nested_benchmark.R", "analysis/functions/frozen_normalization.R")
packages <- c("survival", "glmnet", "DESeq2", "SummarizedExperiment", "org.Hs.eg.db", "AnnotationDbi",
              "Biobase", "readr", "readxl", "dplyr", "ggplot2")
state <- readRDS(file.path(r4n_tmp, "draws.rds"))
info <- rbind(
  r4n_md5_table(inputs),
  data.frame(item = "code_md5", key = code, value = unname(tools::md5sum(code))),
  data.frame(item = "version", key = c("R", packages),
             value = c(as.character(getRversion()),
                       vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1)))),
  data.frame(item = "rng", key = "RNGkind", value = paste(RNGkind(), collapse = " / ")),
  data.frame(item = "seed", key = "package_seed", value = as.character(r4n_seed)),
  data.frame(item = "seed", key = names(state$draws),
             value = as.character(vapply(state$draws, `[[`, numeric(1), "seed"))),
  data.frame(item = "seed", key = "random_panel",
             value = "seed + 1000000 + (10*repeat + fold)*1000 + draw"),
  data.frame(item = "draws_md5", key = file.path(r4n_tmp, "draws.rds"),
             value = unname(tools::md5sum(file.path(r4n_tmp, "draws.rds")))),
  data.frame(item = "elapsed_seconds", key = names(elapsed), value = sprintf("%.1f", unlist(elapsed))),
  data.frame(item = "command", key = "run.R", value = paste(c("Rscript analysis/r4/nulls/run.R", args),
                                                             collapse = " ")))
r4n_write(info, "r4_nulls_run_info.csv")
r4n_say("WP1 run complete.")
