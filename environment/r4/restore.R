# Restore the locked R packages from renv.lock. Run from the repository root.
#   Rscript environment/r4/restore.R                      # everything, into environment/R-library
#   Rscript environment/r4/restore.R --tests              # only what the test suite needs
#   Rscript environment/r4/restore.R --library DIR        # into another library
# Windows source builds need Rtools45; Linux source builds need a compiler and the usual headers.
source("environment/r4/common.R")
load_renv()

library_path <- option_value("--library", file.path("environment", "R-library"))
dir.create(library_path, recursive = TRUE, showWarnings = FALSE)
library_path <- normalizePath(library_path, winslash = "/", mustWork = TRUE)

lock <- renv::lockfile_read("renv.lock")
packages <- names(lock$Packages)
if ("--tests" %in% commandArgs(trailingOnly = TRUE)) {
  packages <- lock_closure(lock$Packages, test_roots())
}
message("Restoring ", length(packages), " of ", length(lock$Packages), " locked packages into ", library_path)

# Real copies in the target library rather than links into a per-user renv cache.
options(repos = c(CRAN = CRAN_SNAPSHOT), renv.bioconductor.repos = BIOC_REPOS,
        renv.config.cache.enabled = FALSE, timeout = 900)
project <- tempfile("renv-project-")
dir.create(project)
# Only R's base library is kept beside the target, so a system copy cannot stand in for a locked one.
renv::restore(project = project, library = library_path, lockfile = "renv.lock",
              packages = packages, prompt = FALSE, clean = FALSE)

# renv can skip a package it finds in another library, so check the target (plus R's own library).
found <- utils::installed.packages(lib.loc = c(library_path, .Library))
found <- found[!duplicated(found[, "Package"]), "Version", drop = FALSE]
version <- found[match(packages, rownames(found)), "Version"]
locked <- vapply(lock$Packages[packages], function(x) x$Version, character(1))
bad <- is.na(version) | version != locked
if (any(bad)) {
  stop("Restore incomplete: ", paste0(packages[bad], " ", locked[bad], collapse = ", "))
}
message("Restored and checked ", length(packages), " packages.")
