# Round 3-B: orientation check for GSE29609 (pre-registered rule, docs/R3_EXTERNAL.md section 1.7).
# Uses expression and non-survival covariates only. Survival fields are never read here.
#   Rscript analysis/r3_external_orientation.R [--smoke]
# Needs results/tables/r3_external_gse29609_channels.csv (from analysis/r3_external_gse29609_channels.py).
args <- commandArgs(trailingOnly = TRUE)
invisible(compiler::enableJIT(0L))
if (identical(args, "--smoke")) {
  source("analysis/tests/test_r3_external.R")
  quit(save = "no")
}
if (length(args)) stop("Usage: Rscript analysis/r3_external_orientation.R [--smoke]")
stopifnot(Sys.setlocale("LC_ALL", "C") == "C")
source("analysis/00_config.R")
source("analysis/functions/io.R")
source("analysis/functions/tcga_metadata.R")
source("analysis/functions/patient_samples.R")
source("analysis/functions/r2_transfer.R")
source("analysis/functions/r3_external_core.R")
source("analysis/functions/r3_external_inputs.R")
suppressPackageStartupMessages({
  library(Biobase)
  library(SummarizedExperiment)
})
model <- r3_check_model()
data <- r3_load_collapsed(model)
tr <- r3_tcga_training(model, data$tcga)
tcga_cols <- which(tr$train)
tcga_cov <- data$tcga$covariates[tcga_cols, ]
tcga_e <- data$tcga$collapsed[, tcga_cols, drop = FALSE]

cohort_assoc <- function(e, cov, column) {
  idx <- match(cov$sample, colnames(e))
  keep <- !is.na(idx) & is.finite(cov[[column]])
  r3_spearman_rows(e[, idx[keep], drop = FALSE], cov[[column]][keep])
}
refs_grade <- list("E-MTAB-1980" = cohort_assoc(data$emtab1980$collapsed, data$emtab1980$covariates, "grade_ord"),
                   "TCGA-KIRC" = cohort_assoc(tcga_e, tcga_cov, "grade_ord"))
refs_t <- list("E-MTAB-1980" = cohort_assoc(data$emtab1980$collapsed, data$emtab1980$covariates, "t_ord"),
               "TCGA-KIRC" = cohort_assoc(tcga_e, tcga_cov, "t_ord"))
gse_e <- data$gse29609$collapsed
gse_cov <- data$gse29609$covariates
gse_idx <- match(gse_cov$sample, colnames(gse_e))
stopifnot(!anyNA(gse_idx))
gse_e <- gse_e[, gse_idx, drop = FALSE]
n_grade <- sum(is.finite(gse_cov$grade_ord))
n_t <- sum(is.finite(gse_cov$t_ord))

control_grade <- r3_assoc_agreement(refs_grade[["E-MTAB-1980"]], refs_grade[["TCGA-KIRC"]])
control_t <- r3_assoc_agreement(refs_t[["E-MTAB-1980"]], refs_t[["TCGA-KIRC"]])
ok_g <- is.finite(gse_cov$grade_ord)
ok_t <- is.finite(gse_cov$t_ord)
grade <- r3_assoc_bootstrap(gse_e[, ok_g, drop = FALSE], gse_cov$grade_ord[ok_g], refs_grade)
tstage <- r3_assoc_bootstrap(gse_e[, ok_t, drop = FALSE], gse_cov$t_ord[ok_t], refs_t, draws = 1000L)
gse_grade <- r3_spearman_rows(gse_e[, ok_g, drop = FALSE], gse_cov$grade_ord[ok_g])
gse_t <- r3_spearman_rows(gse_e[, ok_t, drop = FALSE], gse_cov$t_ord[ok_t])

markers <- intersect(r3_marker_panel, model$universe)
marker_median <- c("GSE29609" = median(gse_grade[match(markers, model$universe)], na.rm = TRUE),
                   "E-MTAB-1980" = median(refs_grade[["E-MTAB-1980"]][match(markers, model$universe)], na.rm = TRUE),
                   "TCGA-KIRC" = median(refs_grade[["TCGA-KIRC"]][match(markers, model$universe)], na.rm = TRUE))

channels <- read.csv("results/tables/r3_external_gse29609_channels.csv", stringsAsFactors = FALSE)
s_o2 <- as.numeric(channels$value[channels$item == "s_O2_orientation"])
stopifnot(length(s_o2) == 1L, s_o2 %in% c(-1, 0, 1))
s_o3 <- r3_s_o3(grade, tstage, control_grade)
decision <- r3_orientation_decision(s_o2, s_o3)

rows <- rbind(
  data.frame(item = "O1_metadata", detail = "GSM733579 record: VALUE = -INV_VALUE (normalized Cy3/Cy5); INV_VALUE = normalized log10 ratio Cy5/Cy3; ch1 Cy3 = sample, ch2 Cy5 = pooled tumor RNA",
             estimate = NA_real_, lower = NA_real_, upper = NA_real_, n = NA_integer_),
  data.frame(item = "O2_raw_channel_test", detail = paste0("s_O2=", s_o2, "; see r3_external_gse29609_channels.csv"),
             estimate = s_o2, lower = NA_real_, upper = NA_real_, n = NA_integer_),
  data.frame(item = "O3_control_grade_Emtab_vs_TCGA", detail = "across-gene Spearman of grade associations",
             estimate = control_grade, lower = NA_real_, upper = NA_real_, n = length(refs_grade[[1]])),
  data.frame(item = "O3_control_t_Emtab_vs_TCGA", detail = "across-gene Spearman of T associations",
             estimate = control_t, lower = NA_real_, upper = NA_real_, n = length(refs_t[[1]])),
  data.frame(item = paste0("O3_grade_GSE29609_vs_", grade$reference), detail = "patient bootstrap 1000 draws seed 2026122201",
             estimate = grade$estimate, lower = grade$lower, upper = grade$upper, n = n_grade),
  data.frame(item = paste0("O3_t_GSE29609_vs_", tstage$reference), detail = "patient bootstrap 1000 draws seed 2026122201",
             estimate = tstage$estimate, lower = tstage$lower, upper = tstage$upper, n = n_t),
  data.frame(item = paste0("O4_marker_median_grade_rho_", names(marker_median)),
             detail = paste0(length(markers), " proliferation markers in universe: ", paste(markers, collapse = " ")),
             estimate = unname(marker_median), lower = NA_real_, upper = NA_real_, n = NA_integer_),
  data.frame(item = "s_O3", detail = "pre-registered thresholds", estimate = s_o3, lower = NA_real_, upper = NA_real_, n = NA_integer_),
  data.frame(item = "decision_sign", detail = decision$status,
             estimate = decision$sign, lower = NA_real_, upper = NA_real_, n = NA_integer_))
# Number of bootstrap draws that entered each interval. r3_assoc_bootstrap stops instead of dropping a
# draw, so every bootstrap row must show all 1000 draws.
rows$valid_draws <- NA_integer_
j_grade <- match(paste0("O3_grade_GSE29609_vs_", grade$reference), rows$item)
j_t <- match(paste0("O3_t_GSE29609_vs_", tstage$reference), rows$item)
stopifnot(!anyNA(c(j_grade, j_t)))
rows$valid_draws[j_grade] <- as.integer(grade$valid_draws)
rows$valid_draws[j_t] <- as.integer(tstage$valid_draws)
stopifnot(all(rows$valid_draws[c(j_grade, j_t)] == 1000L))
rows$estimate <- signif(rows$estimate, 8)
rows$lower <- signif(rows$lower, 8)
rows$upper <- signif(rows$upper, 8)
write_csv_atomic(rows, file.path(DIRS$tables, "r3_external_orientation.csv"))
print(rows[, c("item", "estimate", "lower", "upper", "n")], row.names = FALSE)
message("Orientation decision: ", decision$status, " sign=", decision$sign)
