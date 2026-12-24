# Round 4 WP8 checks. From the repository root:
#   Rscript analysis/r4/environment/test.R
# environment/r4/run_r_tests.R runs this with the rest of the suite.
local_library <- file.path("environment", "R-library")
if (dir.exists(local_library)) .libPaths(c(normalizePath(local_library, winslash = "/"), .libPaths()))
source("analysis/tests/r4_environment.R")
