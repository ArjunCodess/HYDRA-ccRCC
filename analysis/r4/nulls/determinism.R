# Round 4 WP1 determinism check: rerun part (a) and a subset of part (b) and compare exactly.
#   Rscript analysis/r4/nulls/determinism.R
# Run after run.R. LC_ALL=C, single-threaded BLAS.

invisible(compiler::enableJIT(0L))
invisible(Sys.setlocale("LC_ALL", "C"))
source("analysis/r4/nulls/data.R")
source("analysis/r4/nulls/associations.R")
source("analysis/r4/nulls/panels.R")

checks <- list()
add <- function(part, item, identical_output, detail = "") {
  checks[[length(checks) + 1L]] <<- data.frame(part = part, item = item, identical = identical_output,
                                               detail = detail)
}

# Part (a): draws, gene associations and reference tables, recomputed from the inputs.
files <- c(file.path(r4n_tmp, "draws.rds"),
           r4n_table(c("r4_nulls_matching_balance.csv", "r4_nulls_matching_relaxation.csv",
                       "r4_nulls_pool_flow.csv", "r4_nulls_external_gene_associations.csv",
                       "r4_nulls_reference_summary.csv", "r4_nulls_reference_histogram.csv")))
before <- tools::md5sum(files)
r4n_prepare()
r4n_associations()
r4n_reference_distributions()
after <- tools::md5sum(files)
for (i in seq_along(files)) add("a", basename(files[i]), identical(unname(before[i]), unname(after[i])),
                                unname(after[i]))

# Part (b): refit a fixed spread of saved panels on the same folds.
w <- r4n_worker_setup()
tasks <- r4n_tasks()
subset_wanted <- list(c("random", 1, 1, 1), c("random", 1, 1, 2), c("random", 3, 2, 17),
                      c("random", 5, 3, 33), c("random", 8, 4, 48), c("random", 10, 5, 100),
                      c("allqc", 1, 2, 0))
for (item in subset_wanted) {
  kind <- item[1]; r <- as.integer(item[2]); fold <- as.integer(item[3]); draw <- as.integer(item[4])
  name <- if (kind == "allqc") sprintf("allqc_r%02d_f%d", r, fold) else
    sprintf("random_c%02d_r%02d_f%d", (draw - 1L) %/% r4n_chunk + 1L, r, fold)
  saved <- r4n_read_checkpoint(name, w$spec)
  old <- saved$fits[[as.character(draw)]]
  label <- paste0(name, " draw ", draw)
  if (is.null(old)) {
    add("b", label, NA, "not computed in this run")
    next
  }
  f <- r4n_outer_fold(w$data, r, fold)
  universe <- r4n_panel_universe(f$expr, f$train_idx)
  size <- w$sizes$n_model_genes[w$sizes$repeat_id == r & w$sizes$fold == fold]
  ids <- if (kind == "allqc") universe else r4n_panel(universe, size, r, fold, draw)
  new <- r4n_fit_panel(w$data, f, ids)
  same <- identical(new$lp, old$lp) && identical(new$risk3, old$risk3) && identical(new$lambda, old$lambda) &&
    identical(new$genes_key, old$genes_key)
  add("b", label, same, sprintf("max abs lp difference %.3g", max(abs(new$lp - old$lp))))
  invisible(gc())
}
out <- do.call(rbind, checks)
r4n_write(out, "r4_nulls_determinism.csv")
print(out, row.names = FALSE)
if (!all(out$identical[!is.na(out$identical)])) stop("Determinism check failed.")
message("Determinism check passed.")
