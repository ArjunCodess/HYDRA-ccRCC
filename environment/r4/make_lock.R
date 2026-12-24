# Regenerate renv.lock from the working installation (the project library plus R's own
# recommended packages). Nothing is installed or changed in the library.
#   Rscript environment/r4/make_lock.R [--output renv.lock]
source("environment/r4/common.R")
load_renv()

output <- option_value("--output", "renv.lock")
library_path <- normalizePath(file.path("environment", "R-library"), winslash = "/", mustWork = TRUE)
libraries <- c(library_path, normalizePath(.Library, winslash = "/"))
installed <- utils::installed.packages(lib.loc = libraries)
installed <- installed[!duplicated(installed[, "Package"]), ]
# Base packages and the R message translations come with R itself.
wanted <- installed[!installed[, "Priority"] %in% "base" & installed[, "Package"] != "translations", "Package"]

options(repos = c(CRAN = CRAN_SNAPSHOT))
.libPaths(libraries)
# An empty project directory keeps renv from reading or writing anything else in the repository.
project <- tempfile("renv-project-")
dir.create(project)
raw <- tempfile(fileext = ".lock")
invisible(utils::capture.output(
  renv::snapshot(project = project, library = libraries, lockfile = raw, type = "all",
                 prompt = FALSE, force = TRUE)
))
lock <- renv::lockfile_read(raw)

lock$R$Version <- R_VERSION
lock$R$Repositories <- c(CRAN = CRAN_SNAPSHOT)
lock$Bioconductor <- list(Version = BIOC_VERSION)
# Some Bioconductor binaries were installed from r-universe, which only serves the newest build.
# Restore them from the Bioconductor release repositories (and their archive) instead.
for (name in names(lock$Packages)) {
  if (identical(lock$Packages[[name]]$Source, "Bioconductor")) lock$Packages[[name]]$Repository <- NULL
}

missing <- setdiff(wanted, names(lock$Packages))
extra <- setdiff(names(lock$Packages), wanted)
if (length(missing) || length(extra)) {
  stop("Lock differs from the library. Missing: ", paste(missing, collapse = " "),
       ". Extra: ", paste(extra, collapse = " "))
}
locked <- vapply(lock$Packages[wanted], function(x) x$Version, character(1))
stopifnot(identical(unname(locked), unname(installed[match(wanted, installed[, "Package"]), "Version"])))

renv::lockfile_write(lock, file = output)
message("Wrote ", output, ": ", length(lock$Packages), " packages, R ", R_VERSION,
        ", Bioconductor ", BIOC_VERSION, ".")
