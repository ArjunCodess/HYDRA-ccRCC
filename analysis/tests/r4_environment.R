# Offline consistency checks of the Round 4 environment pins (WP8). No raw data and no randomness.
#   Rscript analysis/tests/r4_environment.R
source("environment/r4/common.R")

near_hash <- "--hash=sha256:[0-9a-f]{64}"
passed <- function(name) message("ok: ", name)

# ---- renv.lock agrees with the committed record of the working installation --------------------
lock <- jsonlite::fromJSON("renv.lock", simplifyVector = FALSE)
stopifnot(identical(lock$R$Version, R_VERSION), identical(lock$Bioconductor$Version, BIOC_VERSION),
          identical(lock$R$Repositories[[1L]]$URL, CRAN_SNAPSHOT))
versions <- vapply(lock$Packages, function(x) x$Version, character(1))
recorded <- read.csv("environment/package_versions.csv", stringsAsFactors = FALSE)
base <- rownames(installed.packages(lib.loc = .Library, priority = "base"))
# Base packages and the R message translations ship with R and are not lock entries.
recorded <- recorded[!recorded$Package %in% c(base, "translations"), ]
stopifnot(!anyDuplicated(recorded$Package), setequal(recorded$Package, names(versions)),
          identical(unname(versions[recorded$Package]), recorded$Version),
          identical(unname(vapply(lock$Packages, function(x) x$Package, character(1))), names(versions)),
          all(vapply(lock$Packages, function(x) x$Source %in% c("Repository", "Bioconductor"), logical(1))),
          # r-universe serves only the newest build, so no entry may be tied to it.
          !any(grepl("r-universe", unlist(lapply(lock$Packages, `[[`, "Repository")))))
passed(sprintf("renv.lock holds the %d recorded package versions for R %s", length(versions), R_VERSION))

# ---- the tests run on the locked versions -------------------------------------------------------
roots <- test_roots()
closure <- lock_closure(lock$Packages, roots)
stopifnot(all(roots %in% closure), !any(closure %in% base))
running <- vapply(closure, function(p) as.character(utils::packageVersion(p)), character(1))
same <- package_version(running) == package_version(unname(versions[closure]))
if (!all(same)) {
  stop("Installed versions differ from renv.lock: ", paste(closure[!same], running[!same], collapse = ", "))
}
passed(sprintf("all %d packages behind the test suite are at their locked versions", length(closure)))

toy <- list(a = list(Imports = list("b (>= 1.0)", "stats"), LinkingTo = list("c")),
            b = list(Depends = list("R (>= 4.0)", "a")), c = list(), d = list())
stopifnot(identical(lock_closure(toy, "a"), c("a", "b", "c")),
          identical(lock_closure(toy, c("d", "stats")), "d"),
          inherits(try(lock_closure(toy, "absent"), silent = TRUE), "try-error"))
passed("dependency closure follows Depends, Imports and LinkingTo and rejects unknown names")

# ---- Python pins carry hashes -------------------------------------------------------------------
lines <- readLines("requirements-lock.txt", warn = FALSE)
lines <- lines[!grepl("^\\s*(#|$)", lines)]
joined <- trimws(strsplit(gsub("\\\\\n", " ", paste(lines, collapse = "\n")), "\n", fixed = TRUE)[[1L]])
stopifnot(length(joined) >= 1L, all(grepl("^[A-Za-z0-9._-]+==[0-9][0-9A-Za-z.]*( ;[^-]+)?\\s+--hash", joined)),
          all(grepl(near_hash, joined)), any(startsWith(joined, "pypdf==")))
passed("every Python requirement is pinned exactly and hashed")

# ---- CI uses the same pins and entry points -----------------------------------------------------
workflow <- readLines(".github/workflows/r-tests.yml", warn = FALSE)
has <- function(text) any(grepl(text, workflow, fixed = TRUE))
stopifnot(has(paste0("r-version: \"", R_VERSION, "\"")), has("ubuntu-24.04"), has("windows-2025"),
          has("run: Rscript environment/r4/restore.R --tests"),
          has("run: Rscript environment/r4/run_r_tests.R"), !any(grepl("docker", workflow, ignore.case = TRUE)))
passed("the workflow restores from the lock and runs the shared test entry point")
message("All environment checks passed.")
