# Copies of four saved-table figures that print the procedure name, redrawn with a
# neutral name for the double-blind builds (paper/chil_main.tex, paper/workshop.tex).
# Run from the repository root:  Rscript analysis/blind_figures.R
# The plotting code is read from the maintained scripts and only the label is
# replaced, so those scripts and their default figures are unchanged. No model is
# fitted and nothing but results/figures/blind/ is written.
# HYDRA_BLIND_LABEL=HYDRA redraws the originals there, for comparison.
source("analysis/00_config.R")
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
})
label <- Sys.getenv("HYDRA_BLIND_LABEL", "SIG")
out <- file.path(DIRS$figures, "blind")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
table_path <- function(name) file.path(DIRS$tables, paste0(name, ".csv"))

# Lines from the one starting with `first` through the next one matching `last`, relabelled.
block <- function(path, first, last) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  start <- which(startsWith(lines, first))
  stopifnot(length(start) == 1L)
  end <- which(grepl(last, lines) & seq_along(lines) >= start)[1L]
  stopifnot(!is.na(end))
  gsub("HYDRA", label, lines[start:end], fixed = TRUE)
}
run <- function(code, env) eval(parse(text = code, encoding = "UTF-8"), env)

# 1. Selection frequency over the full-pipeline refits.
refit <- new.env(parent = globalenv())
run(block("analysis/r4/refit/summarize.R", "r4_theme <- function()", "^}"), refit)
run(block("analysis/r4/refit/summarize.R", "r4_figure_selection <- function", "^}"), refit)
selection <- as.data.frame(read_csv(table_path("r4_refit_selection"), show_col_types = FALSE))
draws <- max(read_csv(table_path("r4_refit_stability"), show_col_types = FALSE)$draws)
refit$r4_figure_selection(selection, draws, file.path(out, "r4_refit_selection.png"))

# 2. Pair-recurrence distribution.
pairs <- new.env(parent = globalenv())
pairs$ARMS <- c("hydra", "ridge")
pairs$dist <- read.csv(table_path("r4_reordering_distribution"), stringsAsFactors = FALSE)
summary_rows <- read.csv(table_path("r4_reordering_summary"), stringsAsFactors = FALSE)
pairs$summaries <- split(summary_rows, summary_rows$arm)
code <- block("analysis/r4/reordering/run.R", "png(\"results/figures/r4_reordering_stability.png\"",
              "^invisible\\(dev\\.off\\(\\)\\)")
code[1L] <- sub("results/figures/", paste0(out, "/"), code[1L], fixed = TRUE)
run(code, pairs)

# 3. Three-year calibration curves. The function also draws two figures that do not
# name the procedure; only the calibration figure is kept.
metrics <- new.env(parent = globalenv())
run(gsub("HYDRA", label, readLines("analysis/r4/metrics/figures.R", encoding = "UTF-8"), fixed = TRUE), metrics)
scratch <- tempfile("blind_metrics_")
dir.create(scratch)
metrics$r4_figures(DIRS$tables, scratch)
stopifnot(file.copy(file.path(scratch, "r4_metrics_calibration_3y.png"), out, overwrite = TRUE))
unlink(scratch, recursive = TRUE)

# 4. Repeat-level benchmark increments.
review <- new.env(parent = globalenv())
review$tab <- function(name) read_csv(file.path(DIRS$tables, name), show_col_types = FALSE)
run(block("analysis/40_review_figures.R", "theme_review <- function()", "plot\\.margin"), review)
run(block("analysis/40_review_figures.R", "benchmark <- tab(", "^  theme_review\\(\\)"), review)
# The maintained caption names a results file, so the blinded copy drops that sentence.
if (label != "HYDRA") {
  review$p_benchmark <- review$p_benchmark +
    labs(caption = "Repeat-level variation is not an independent-cohort confidence interval.")
}
ggsave(file.path(out, "nested_selection_benchmark.png"), review$p_benchmark,
       width = 8.4, height = 4.8, dpi = 180, bg = "white")

message("Wrote four figures labelled '", label, "' to ", out)
