# Round 4 WP1: random-gene and matched-null comparisons

Research use only. Exploratory: every cohort used here had already been inspected. Nothing here changes the original prediction criterion or its failure, and nothing is a clinical claim.

Frozen rules: [R4_SPEC.md](R4_SPEC.md) (seed 2026122301) and [analysis/r4/nulls/amendment.md](../analysis/r4/nulls/amendment.md), which fixes the parameters the spec leaves open. The amendment should be appended to `R4_SPEC.md` by its owner.

## Answer

- **Gene lists (a).** In E-MTAB-1980 the 22-gene list is supported far more often than uniformly drawn gene lists, but not more than lists matched on TCGA expression and survival strength. GSE29609 as deposited gives no support.
- **Prediction (b).** Random panels of the same size as the eligible ridge panel (about 3,300 genes) reach almost the same gain over the clinical model: mean C difference 0.0253 against 0.0257 for the reproducible-DEG panel. Restricting ridge to reproducible DEGs gives no detectable discrimination gain.

Both parts are complete: 10,000 lists per pool and scheme; 100 of 100 planned random panels in all 50 folds; all-QC ridge in 50 of 50 folds.

## (a) What was compared

- **Observed list.** The 22-gene matched list (primary). The 23-gene priority shortlist is secondary; all its rows are in the CSVs.
- **Pools.** Reproducible DEGs (3,323 symbols; 3,281 present in E-MTAB-1980, 3,199 in GSE29609) and genes with all-gene survival FDR < 0.05 (8,692 symbols from 12,630 transcripts; 6,557 and 5,947 present).
- **Draws.** 10,000 lists of the same size per pool and scheme. *Uniform*: simple random sampling. *Matched*: each observed gene is replaced by a pool gene from the same stratum of mean VST expression (4 bins), SD (4 bins), absolute adjusted TCGA Wald statistic (20 bins) and exact external mapping pattern.
- **Statistics.** Share of mapped genes with the TCGA direction; same direction with p < 0.05; same direction with BH < 0.05 computed within the list. Each list keeps its own mapped denominator. Cohorts: E-MTAB-1980 and GSE29609 as deposited and sign-reversed (the reversed orientation is inferred; see [R3_EXTERNAL.md](R3_EXTERNAL.md)).
- **Test quantity.** Plus-one upper-tail probability, (1 + null draws at least as high as observed) / 10,001. All p values here are raw. The primary 22-gene grid has 36 of them (3 cohort orientations × 3 statistics × 2 pools × 2 schemes); multiplicity adjustment belongs to WP7. The Monte Carlo standard error of any p value is at most 0.005.

## (a) Results, 22-gene list

Null columns show the mean share and the 2.5–97.5% range over 10,000 lists.

| Cohort | Support | Observed | Pool | Uniform null | p | Matched null | p |
| --- | --- | --- | --- | --- | --- | --- | --- |
| E-MTAB-1980 | same direction | 21/21 | Reproducible DEG | 0.719 [0.524, 0.909] | 0.0009 | 0.906 [0.810, 1.000] | 0.096 |
| E-MTAB-1980 | same direction | 21/21 | Survival FDR | 0.777 [0.562, 0.947] | 0.020 | 0.940 [0.810, 1.000] | 0.261 |
| E-MTAB-1980 | + p < 0.05 | 13/21 | Reproducible DEG | 0.273 [0.091, 0.455] | 0.0004 | 0.646 [0.476, 0.810] | 0.707 |
| E-MTAB-1980 | + p < 0.05 | 13/21 | Survival FDR | 0.367 [0.133, 0.611] | 0.021 | 0.698 [0.524, 0.857] | 0.874 |
| E-MTAB-1980 | + BH < 0.05 | 13/21 | Reproducible DEG | 0.183 [0.000, 0.409] | 0.0001 | 0.643 [0.429, 0.810] | 0.707 |
| E-MTAB-1980 | + BH < 0.05 | 13/21 | Survival FDR | 0.278 [0.000, 0.562] | 0.010 | 0.681 [0.476, 0.857] | 0.808 |
| GSE29609 deposited | same direction | 4/20 | Reproducible DEG | 0.364 [0.182, 0.571] | 0.945 | 0.128 [0.000, 0.250] | 0.234 |
| GSE29609 deposited | same direction | 4/20 | Survival FDR | 0.338 [0.111, 0.583] | 0.887 | 0.171 [0.050, 0.350] | 0.458 |
| GSE29609 deposited | + p < 0.05 | 0/20 | Reproducible DEG | 0.017 [0.000, 0.095] | 1.000 | 0.000 [0.000, 0.000] | 1.000 |
| GSE29609 deposited | + p < 0.05 | 0/20 | Survival FDR | 0.012 [0.000, 0.083] | 1.000 | 0.002 [0.000, 0.050] | 1.000 |
| GSE29609 deposited | + BH < 0.05 | 0/20 | Reproducible DEG | 0.001 [0.000, 0.000] | 1.000 | 0.000 [0.000, 0.000] | 1.000 |
| GSE29609 deposited | + BH < 0.05 | 0/20 | Survival FDR | 0.001 [0.000, 0.000] | 1.000 | 0.000 [0.000, 0.000] | 1.000 |
| GSE29609 reversed | same direction | 16/20 | Reproducible DEG | 0.636 [0.429, 0.818] | 0.063 | 0.872 [0.750, 1.000] | 0.920 |
| GSE29609 reversed | same direction | 16/20 | Survival FDR | 0.662 [0.417, 0.889] | 0.140 | 0.829 [0.650, 0.950] | 0.765 |
| GSE29609 reversed | + p < 0.05 | 4/20 | Reproducible DEG | 0.072 [0.000, 0.190] | 0.021 | 0.203 [0.050, 0.350] | 0.622 |
| GSE29609 reversed | + p < 0.05 | 4/20 | Survival FDR | 0.079 [0.000, 0.235] | 0.069 | 0.236 [0.100, 0.400] | 0.753 |
| GSE29609 reversed | + BH < 0.05 | 2/20 | Reproducible DEG | 0.010 [0.000, 0.091] | 0.013 | 0.031 [0.000, 0.150] | 0.116 |
| GSE29609 reversed | + BH < 0.05 | 2/20 | Survival FDR | 0.009 [0.000, 0.083] | 0.022 | 0.031 [0.000, 0.200] | 0.140 |

Reading:

- **Against uniform lists**, E-MTAB-1980 support for the observed list is high for all three statistics in both pools.
- **Against matched lists**, it is not distinguishable. For p < 0.05 and BH support the observed share (0.619) is below the matched null mean (0.643–0.698). The external support is about what genes with similar TCGA expression and survival strength also show, and matching still left the observed list somewhat stronger on the TCGA statistic (below).
- **GSE29609 as deposited** shows no support. **Sign-reversed**, the counts exceed some uniform nulls but no primary matched null; the BH result rests on 2 genes.

The 23-gene list gives the same pattern: matched p values for E-MTAB-1980 run from 0.35 to 0.90.

Figures: [22-gene](../results/figures/r4_nulls_figure_association.png), [23-gene](../results/figures/r4_nulls_figure_association_23gene.png).

## (a) Descriptive sensitivities

Two extra matched schemes, outside every test family: candidates excluding the observed genes, and the 50 pool genes of the same mapping pattern nearest in absolute statistic. Entries are null mean share and upper p.

| Cohort | Support | Pool | Observed | Matched p | Excluding observed | Nearest statistic |
| --- | --- | --- | --- | --- | --- | --- |
| E-MTAB-1980 | same direction | Reproducible DEG | 1.000 | 0.096 | 0.881, 0.043 | 0.895, 0.074 |
| E-MTAB-1980 | same direction | Survival FDR | 1.000 | 0.261 | 0.937, 0.240 | 0.894, 0.087 |
| E-MTAB-1980 | + p < 0.05 | Reproducible DEG | 0.619 | 0.707 | 0.654, 0.755 | 0.607, 0.549 |
| E-MTAB-1980 | + p < 0.05 | Survival FDR | 0.619 | 0.874 | 0.702, 0.883 | 0.588, 0.476 |
| E-MTAB-1980 | + BH < 0.05 | Reproducible DEG | 0.619 | 0.707 | 0.652, 0.755 | 0.576, 0.442 |
| E-MTAB-1980 | + BH < 0.05 | Survival FDR | 0.619 | 0.808 | 0.684, 0.814 | 0.555, 0.369 |
| GSE29609 reversed | same direction | Reproducible DEG | 0.800 | 0.920 | 0.890, 0.965 | 0.807, 0.665 |
| GSE29609 reversed | same direction | Survival FDR | 0.800 | 0.765 | 0.833, 0.772 | 0.738, 0.364 |
| GSE29609 reversed | + p < 0.05 | Reproducible DEG | 0.200 | 0.622 | 0.197, 0.597 | 0.163, 0.412 |
| GSE29609 reversed | + p < 0.05 | Survival FDR | 0.200 | 0.753 | 0.236, 0.753 | 0.135, 0.279 |
| GSE29609 reversed | + BH < 0.05 | Reproducible DEG | 0.100 | 0.116 | 0.001, 0.003 | 0.017, 0.037 |
| GSE29609 reversed | + BH < 0.05 | Survival FDR | 0.100 | 0.140 | 0.023, 0.107 | 0.018, 0.063 |

The smaller values for the sign-reversed BH count depend on which genes are allowed into the null and rest on 2 of 20 genes. They do not overturn the primary matched result.

## (a) Matching balance and relaxation

Standardized mean differences, observed list minus null genes. The last column is the mean number of observed genes in a null list.

| Pool | Scheme | Expression | Variability | \|Wald\| | Observed genes per list |
| --- | --- | --- | --- | --- | --- |
| Reproducible DEG | uniform | 1.06 | −0.29 | 2.59 | 0.15 |
| Reproducible DEG | matched | 0.24 | −0.35 | 0.46 | 4.40 |
| Reproducible DEG | excluding observed | 0.26 | −0.44 | 0.54 | 0.00 |
| Reproducible DEG | nearest statistic | 0.85 | −0.24 | 0.43 | 3.14 |
| Survival FDR | uniform | 1.08 | 0.46 | 2.44 | 0.06 |
| Survival FDR | matched | 0.21 | −0.28 | 0.24 | 1.27 |
| Survival FDR | excluding observed | 0.21 | −0.27 | 0.26 | 0.00 |
| Survival FDR | nearest statistic | 0.71 | 0.08 | 0.20 | 1.15 |

Matching is incomplete. Mapping availability matches exactly. Expression and variability differences remain around 0.2–0.45 SD, and |Wald| stays higher in the observed list (means 5.62 vs 4.97 and 5.41). Finer bins did not remove this (amendment addendum). In the reproducible-DEG pool a matched list also contains 4.4 observed genes on average, which pulls that null towards the observed value.

Relaxation (a cell needs 25 candidates), per observed gene:

| Pool | None | Variability dropped | Expression also dropped | Statistic bin widened |
| --- | --- | --- | --- | --- |
| Reproducible DEG | 0 | 19 | 0 | 3 (two by 3 bins, CYFIP2 by 18) |
| Survival FDR | 10 | 9 | 2 | 1 (by 3 bins) |

So in the reproducible-DEG pool variability was in practice not matched. Per-gene levels and candidate counts are in `r4_nulls_matching_relaxation.csv`.

## (a) Residual gene correlation

A list's support is not a count of independent findings. Mean absolute pairwise correlation in TCGA, and an effective number of genes (first 1,000 lists):

| Pool | Scheme | Mean \|r\| (null) | Effective genes (null) |
| --- | --- | --- | --- |
| Reproducible DEG | uniform | 0.156 | 11.9 |
| Reproducible DEG | matched | 0.329 | 5.5 |
| Survival FDR | uniform | 0.203 | 9.7 |
| Survival FDR | matched | 0.363 | 5.0 |

The observed list has mean |r| 0.387 and 4.6 effective genes of 22. Uniform lists are much less correlated than the observed list, so their null ranges are too narrow and their p values too small for that comparison. Matched lists are closer but still less correlated.

## (b) What was compared

- **Folds.** The 50 outer folds (10 repeats of 5) and inner folds of the stage-31 benchmark, 517 patients.
- **Random panels.** 100 per outer fold, each the size of that fold's eligible ridge panel (3,057–3,447 genes), drawn without replacement from the genes passing count QC on the training data (31,116–31,599). By chance about one gene in nine of a random panel is also in the eligible panel.
- **All-QC ridge.** One fit per outer fold on every count-QC gene.
- **Model.** `fit_ridge_cox` unchanged: same clinical terms, same penalty rule (`lambda.min` on deviance).
- **Metric.** Held-out Harrell C minus the clinical model's C, per repeat, averaged over 10 repeats. Draw `b` pools the `b`-th panel of each fold. Secondary: the same for the 3-year IPCW Brier score and for within-fold C.

## (b) Results

| Arm | C | C − clinical | Brier 3 y − clinical | Within-fold C − clinical |
| --- | --- | --- | --- | --- |
| Clinical | 0.7436 | 0 | 0 | 0 |
| HYDRA (saved) | 0.7482 | 0.0047 | −0.0010 | 0.0076 |
| Ridge, eligible (saved) | 0.7692 | 0.0257 | −0.0062 | 0.0259 |
| Ridge, all count-QC genes | 0.7695 | 0.0260 | −0.0047 | 0.0249 |
| Ridge, random panels: mean | 0.7689 | 0.0253 | −0.0056 | 0.0250 |
| Ridge, random panels: range of 100 | 0.7680 to 0.7698 | 0.0245 to 0.0262 | −0.0058 to −0.0053 | 0.0243 to 0.0258 |

Lower Brier is better. Where the two observed ridge arms fall among the 100 random panels:

| Arm | Metric | Role | Random at least as good | Plus-one p |
| --- | --- | --- | --- | --- |
| Eligible | C − clinical | primary | 23/100 (exact 95% 15–32%) | 0.238 |
| Eligible | Brier − clinical | secondary | 0/100 | 0.0099 |
| Eligible | within-fold C − clinical | secondary | 0/100 | 0.0099 |
| All-QC | C − clinical | secondary | 6/100 | 0.069 |
| All-QC | Brier − clinical | secondary | 100/100 | 1.000 |
| All-QC | within-fold C − clinical | secondary | 66/100 | 0.663 |

Paired patient bootstrap of the C difference (1,000 draws, seed 2026123201, conditional on the saved fits):

| Contrast | Difference | 95% interval |
| --- | --- | --- |
| Eligible − clinical | 0.0257 | 0.0114 to 0.0412 |
| All-QC − clinical | 0.0260 | 0.0106 to 0.0425 |
| Eligible − all-QC | −0.0003 | −0.0043 to 0.0038 |

Reading:

- The primary comparison does not separate the eligible panel from random panels. Most of the ridge gain over the clinical model is available from any panel of about 3,300 count-QC genes.
- On the two secondary metrics the eligible panel is better than all 100 random panels, but by little: about 0.0007 in Brier score and 0.0009 in within-fold C against the random mean.
- The random-panel spread reflects panel choice only. Each draw averages 50 independently drawn panels, so it is narrow (SD 0.0004 in C − clinical), far narrower than the patient-sampling interval. A small offset can fall outside it.
- Fold by fold, the eligible panel is above the random-panel mean in 30 of 50 test folds (mean difference 0.0009, range −0.013 to 0.014).
- 2 of 50 all-QC fits chose a penalty at which genes contribute nothing; no random-panel fit did.

Figure: [random panels](../results/figures/r4_nulls_figure_random_panels.png).

**Compute.** 16.3 CPU-hours of the 24-hour cap (random fits 9.7, all-QC 5.7, the rest loading and pilot), about 6.5 hours of wall time with two workers (13:31 to 19:59 on 2026-12-23). No failed attempts and no fits with warnings.

## Checks

- **Reproduction of earlier results** (`r4_nulls_reproduction_checks.csv`): 11 of 11 pass. Log hazard ratios and p values of the 23-gene list in both cohorts agree to 5e-16; funnel and shortlist counts agree exactly.
- **Fold rebuild**: every rebuilt fold matches the saved predictions exactly (maximum difference 0); the replayed eligible ridge panel in the pilot also matches exactly.
- **Saved arms** (`r4_nulls_panel_reproduction.csv`): the clinical, HYDRA and eligible-ridge summaries recomputed here agree with stage 31 to 6e-17.
- **Unit tests** (`Rscript analysis/r4/nulls/test.R`): pass. They cover bins, candidate sets, draws, list statistics against the stage-24 rules, plus-one tails, matching with no access to outcomes, a training-only leakage fixture, seeds and the balanced count.
- **Determinism** (`r4_nulls_determinism.csv`): part (a) rerun gives byte-identical draws and tables; 6 random-panel fits and 1 all-QC fit refitted give identical linear predictors.

## Limitations

- Every cohort had been inspected before this work. These comparisons describe the observed list; they do not confirm it.
- All comparisons are conditional on the pools, the TCGA covariates and the existing cohort models. The observed list was selected using TCGA survival evidence, and matching does not fully reproduce that selection (|Wald| SMD 0.24–0.46).
- Residual gene correlation makes the effective list size much smaller than 22.
- GSE29609 is small and its sign orientation is inferred, not documented by the depositor.
- Random panels are unmatched on expression level or variability, so (b) asks only whether the reproducible-DEG filter beats chance selection among count-QC genes.
- Panels share patients, folds and correlated genes, and 100 draws give a p value no smaller than 0.0099.
- p values are unadjusted.

## Reproduce

From the repository root, with `LC_ALL=C`, `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`:

```powershell
Rscript analysis/r4/nulls/test.R
powershell -ExecutionPolicy Bypass -File analysis/r4/nulls/launch.ps1 -Workers 2   # part (b), about 6.5 h
powershell -ExecutionPolicy Bypass -File analysis/r4/nulls/launch.ps1 -Status
Rscript analysis/r4/nulls/run.R --skip-panels    # part (a), aggregation, figures
Rscript analysis/r4/nulls/determinism.R
```

The detached launcher survives the calling shell, and rerunning it reuses completed fits from `tmp/r4/nulls/panels/`. `run.R` without `--skip-panels` also fits any missing part (b) tasks in a single process. Seeds, input and code hashes, versions and elapsed times are in `r4_nulls_run_info.csv`.

## Files

All tables are in `results/tables/` with the prefix `r4_nulls_`.

| Table | Content |
| --- | --- |
| `reference_summary`, `reference_histogram` | (a) reference distributions and tail probabilities |
| `external_gene_associations` | (a) per-gene estimates in both external cohorts |
| `matching_balance`, `matching_relaxation`, `pool_flow` | (a) matching diagnostics and pool sizes |
| `gene_correlation` | (a) correlation and effective list size |
| `reproduction_checks` | (a) agreement with earlier results |
| `panel_draws`, `panel_summary`, `panel_folds` | (b) per draw, tail probabilities, per fold |
| `panel_paired_bootstrap` | (b) patient bootstrap |
| `panel_compute`, `panel_pilot`, `panel_reproduction` | (b) cost, pilot, agreement with stage 31 |
| `determinism`, `run_info` | determinism and provenance |

## Pipeline switch (for WP10)

`run_pipeline.ps1` is not edited here. Suggested additions:

```powershell
# param block
  [switch]$R4Nulls

# beside the other opt-in routes
if ($R4Nulls) {
  $steps += @("analysis/r4/nulls/test.R", "analysis/r4/nulls/run.R")
}

# in Invoke-RStep, so WP1 gets the locale and thread settings it was run with
  if ($Step -like "analysis/r4/nulls/*") {
    $r3Env["LC_ALL"] = "C"; $r3Env["OMP_NUM_THREADS"] = "1"; $r3Env["OPENBLAS_NUM_THREADS"] = "1"
  }
```

Also add `$R4Nulls` to the `-R2Cached` exclusion check and to the final command-log line. From an empty `tmp/`, `run.R` fits part (b) in one process (about 16 CPU-hours), resumes after interruption, and stops at the 24 CPU-hour cap.
