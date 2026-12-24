RUN_MANIFEST_CONTRACT <- "artifact-bytes-v1"

# Keep this allowlist in sync with .gitattributes and stage 42.
artifact_is_text <- function(paths) {
  basename(paths) %in% c(".gitattributes", ".gitignore", "LICENSE") |
    tools::file_ext(paths) %in% c(
      "R", "bib", "cff", "csv", "lock", "log", "md", "ps1", "py", "sty", "svg",
      "tex", "tsv", "txt", "yaml", "yml"
    )
}

artifact_manifest_rows <- function(paths) {
  if (anyDuplicated(paths)) stop("Run manifest contains duplicate paths.")
  info <- file.info(paths)
  missing <- is.na(info$size) | info$isdir
  if (any(missing)) stop("Missing run manifest artifact: ", paths[which(missing)[1L]])

  text <- artifact_is_text(paths)
  sizes <- info$size
  sums <- character(length(paths))
  sums[!text] <- unname(tools::md5sum(paths[!text]))
  canonical <- tempfile("artifact-bytes-")
  on.exit(unlink(canonical), add = TRUE)
  for (i in which(text)) {
    bytes <- readBin(paths[[i]], "raw", n = sizes[[i]])
    crlf <- grepRaw("\r\n", bytes, fixed = TRUE, all = TRUE)
    if (length(crlf)) {
      bytes <- bytes[-crlf]
      writeBin(bytes, canonical)
      sizes[[i]] <- length(bytes)
      sums[[i]] <- unname(tools::md5sum(canonical))
    } else {
      sums[[i]] <- unname(tools::md5sum(paths[[i]]))
    }
  }
  if (anyNA(sums)) stop("Could not checksum run manifest artifacts.")

  data.frame(path = paths, bytes = sizes, md5 = sums, contract = RUN_MANIFEST_CONTRACT)
}

validate_run_manifest <- function(path) {
  manifest <- readr::read_csv(
    path, show_col_types = FALSE,
    col_types = readr::cols(path = "c", bytes = "d", md5 = "c", contract = "c")
  )
  if (!"contract" %in% names(manifest) || !nrow(manifest) ||
      any(is.na(manifest$contract) | manifest$contract != RUN_MANIFEST_CONTRACT)) {
    stop("Run manifest requires contract ", RUN_MANIFEST_CONTRACT, ". Regenerate with stage 18.")
  }
  if (!all(c("path", "bytes", "md5") %in% names(manifest)) ||
      nrow(readr::problems(manifest)) || anyNA(manifest[c("path", "bytes", "md5")]) ||
      any(!nzchar(manifest$path) | !grepl("^[0-9a-f]{32}$", manifest$md5) |
          !is.finite(manifest$bytes) | manifest$bytes < 0 | manifest$bytes %% 1 != 0)) {
    stop("Run manifest contains invalid artifact metadata.")
  }
  actual <- artifact_manifest_rows(manifest$path)
  changed <- actual$bytes != manifest$bytes | actual$md5 != manifest$md5
  if (any(changed)) {
    stop("Generated output differs from the run manifest: ", manifest$path[which(changed)[1L]])
  }
  invisible(nrow(manifest))
}
