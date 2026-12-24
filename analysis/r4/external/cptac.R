# Shared CPTAC-3 input of the precision and simulation steps: the locked-score file rebuilt by
# reconcile.R (identical to the Round 3 file) joined to the Round 3 outcome loader.
r4x_cptac_data <- function() {
  path <- file.path(R4X$scores, "CPTAC_3_as_deposited_H0_scores.csv")
  flow <- r4x_read(file.path(DIRS$tables, "r3_external_flow.csv"))
  stopifnot(file.exists(path),
            unname(tools::md5sum(path)) == flow$score_md5[flow$cell == "CPTAC-3|as_deposited|H0"])
  labels <- r3_cptac_labels()
  data <- transfer_join_labels(r4x_read(path),
                               data.frame(sample = labels$patient, os_time = labels$os_time, os_event = labels$os_event))
  stopifnot(nrow(data) == 171L, sum(data$os_event) == 30)
  data[order(data$sample, method = "radix"), ]
}
