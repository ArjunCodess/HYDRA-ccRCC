source("analysis/functions/run_manifest.R")

local({
  scratch <- tempfile("run-manifest-test-")
  dir.create(scratch)
  previous <- setwd(scratch)
  on.exit({
    setwd(previous)
    unlink(scratch, recursive = TRUE)
  })

  write_text <- function(body) {
    writeBin(c(as.raw(c(0xef, 0xbb, 0xbf, 0xc3, 0xa9)), charToRaw(body)), "example.csv")
  }
  expect_failure <- function(message) {
    error <- tryCatch(validate_run_manifest("manifest.csv"), error = identity)
    stopifnot(inherits(error, "error"), grepl(message, conditionMessage(error), fixed = TRUE))
  }

  write_text(",value\nsecond,2\nthird,3\rlast,4\n")
  writeBin(charToRaw("binary\r\n"), "example.rds")
  writeBin(raw(), "empty.txt")
  paths <- c("example.csv", "example.rds", "empty.txt")
  manifest <- artifact_manifest_rows(paths)
  stopifnot(identical(manifest$bytes, unname(file.size(paths))),
            identical(manifest$md5, unname(tools::md5sum(paths))))
  readr::write_csv(manifest, "manifest.csv")
  stopifnot(validate_run_manifest("manifest.csv") == length(paths))

  # CRLF and mixed line endings use the same size and digest as LF.
  for (body in c(",value\r\nsecond,2\r\nthird,3\rlast,4\r\n",
                 ",value\r\nsecond,2\nthird,3\rlast,4\r\n")) {
    write_text(body)
    stopifnot(identical(artifact_manifest_rows(paths), manifest),
              validate_run_manifest("manifest.csv") == length(paths))
  }

  for (body in c(",value\nsecond,9\nthird,3\rlast,4\n",
                 ",value\nsecond,2\nthird,3\nlast,4\n",
                 ",value\nsecond,2\nthird,3\rlast,4")) {
    write_text(body)
    expect_failure("Generated output differs from the run manifest: example.csv")
  }
  writeBin(c(as.raw(c(0xc3, 0xa9)), charToRaw(",value\nsecond,2\nthird,3\rlast,4\n")), "example.csv")
  expect_failure("Generated output differs from the run manifest: example.csv")
  write_text(",value\nsecond,2\nthird,3\rlast,4\n")
  writeBin(charToRaw("binary\n"), "example.rds")
  expect_failure("Generated output differs from the run manifest: example.rds")
  writeBin(charToRaw("Binary\r\n"), "example.rds")
  expect_failure("Generated output differs from the run manifest: example.rds")
  unlink("example.rds")
  expect_failure("Missing run manifest artifact: example.rds")
  writeBin(charToRaw("binary\r\n"), "example.rds")

  manifest$bytes[1L] <- manifest$bytes[1L] + 1
  readr::write_csv(manifest, "manifest.csv")
  expect_failure("Generated output differs from the run manifest: example.csv")
  manifest$contract[1L] <- "unknown"
  readr::write_csv(manifest, "manifest.csv")
  expect_failure("Run manifest requires contract artifact-bytes-v1")
})

message("Run manifest tests passed.")
