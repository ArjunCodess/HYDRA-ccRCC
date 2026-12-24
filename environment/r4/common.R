# Shared settings for the Round 4 environment scripts (make_lock.R, restore.R).
# Run all of them from the repository root.

R_VERSION <- "4.6.1"
BIOC_VERSION <- "3.23"
# Dated CRAN snapshot. It serves Windows and Linux binaries for most of the locked versions; renv
# falls back to the CRAN archive for the rest.
CRAN_SNAPSHOT <- "https://packagemanager.posit.co/cran/2026-07-24"
# Bioconductor, in order. The release repository comes first because renv takes the first repository
# holding the wanted version, even as source only. The dated snapshot then supplies Windows binaries of
# versions that bioconductor.org has since replaced; on its own it lacks binaries for some current ones.
BIOC_SNAPSHOT <- "https://packagemanager.posit.co/bioconductor/2026-07-24/packages/3.23"
BIOC_RELEASE <- paste0("https://bioconductor.org/packages/", BIOC_VERSION)
BIOC_REPOS <- c(CRAN = CRAN_SNAPSHOT,
                BioCsoft = paste0(BIOC_RELEASE, "/bioc"),
                BioCsoftSnapshot = paste0(BIOC_SNAPSHOT, "/bioc"),
                BioCann = paste0(BIOC_RELEASE, "/data/annotation"),
                BioCexp = paste0(BIOC_RELEASE, "/data/experiment"))
RENV_VERSION <- "1.3.1"
TOOL_LIB <- file.path("tmp", "r4", "environment", "toollib")

if (!file.exists("environment/r4/common.R")) stop("Run from the repository root.")
if (getRversion() != package_version(R_VERSION)) {
  stop("R ", R_VERSION, " is required; this is R ", getRversion(), ".")
}

# renv is a pure-R tool kept outside the project library, so it never enters the lock.
load_renv <- function() {
  dir.create(TOOL_LIB, recursive = TRUE, showWarnings = FALSE)
  have <- tryCatch(as.character(utils::packageVersion("renv", lib.loc = TOOL_LIB)), error = function(e) "")
  if (!identical(have, RENV_VERSION)) {
    file <- paste0("renv_", RENV_VERSION, ".tar.gz")
    urls <- paste0("https://cloud.r-project.org/src/contrib/", c(file, paste0("Archive/renv/", file)))
    target <- file.path(tempdir(), file)
    for (url in urls) {
      ok <- tryCatch(utils::download.file(url, target, mode = "wb", quiet = TRUE) == 0L,
                     error = function(e) FALSE, warning = function(w) FALSE)
      if (ok) break
    }
    if (!ok) stop("Could not download renv ", RENV_VERSION, ".")
    utils::install.packages(target, lib = TOOL_LIB, repos = NULL, type = "source")
  }
  suppressPackageStartupMessages(loadNamespace("renv", lib.loc = TOOL_LIB))
}

# Value of a "--name value" command line option, or `default`.
option_value <- function(name, default = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  i <- match(name, args)
  if (is.na(i)) return(default)
  if (i == length(args)) stop(name, " needs a value.")
  args[i + 1L]
}

# Packages in `roots` plus their hard dependencies, as recorded in the lock.
lock_closure <- function(packages, roots) {
  unknown <- setdiff(roots, names(packages))
  base <- rownames(utils::installed.packages(lib.loc = .Library, priority = "base"))
  unknown <- setdiff(unknown, base)
  if (length(unknown)) stop("Not in renv.lock: ", paste(unknown, collapse = ", "))
  seen <- character()
  queue <- setdiff(roots, base)
  while (length(queue)) {
    package <- queue[1L]
    queue <- queue[-1L]
    if (package %in% seen) next
    seen <- c(seen, package)
    record <- packages[[package]]
    needs <- unlist(record[c("Depends", "Imports", "LinkingTo")], use.names = FALSE)
    needs <- trimws(unlist(strsplit(as.character(needs), ",")))
    needs <- sub("[[:space:]]*\\(.*$", "", needs)
    queue <- c(queue, intersect(needs, setdiff(names(packages), seen)))
  }
  sort(seen)
}

test_roots <- function(path = "environment/r4/test-packages.txt") {
  lines <- trimws(sub("#.*$", "", readLines(path, warn = FALSE)))
  lines[nzchar(lines)]
}
