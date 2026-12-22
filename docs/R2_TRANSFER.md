# Round 2 cross-cohort score transfer

> **Superseded for GSE29609 (Round 3).** The GSE29609 rows below use the deposited expression values as deposited. The Round 3 orientation check found them very probably sign-inverted ([R3_EXTERNAL.md](R3_EXTERNAL.md)). The -0.1670 change is therefore an as-deposited number only, and the readings of GSE29609 as an "assay mismatch stress test" below are withdrawn. With the inferred reversal the same Round 2 score changes concordance by +0.0550 (-0.0323 to +0.1409). E-MTAB-1980 is unaffected. The text below is kept as the Round 2 record.

This exploratory analysis applies a new TCGA score to the deposited time and event fields in E-MTAB-1980 and uses GSE29609 solely as an assay mismatch stress test. Both cohorts were inspected previously in HYDRA stages 13 and 14, the matched-list funnel in stage 24, and the covariate analysis in stage 46. The transfer design followed that inspection and selected its expression panel from TCGA rank variance. These are exploratory comparisons in previously inspected cohorts.

## Endpoint and identity audit

| Cohort | Cached provenance and endpoint | Follow-up time |
| --- | --- | --- |
| TCGA-KIRC | The frozen clinical CSV supplies the harmonized OS event and time used in stage 31. The stage-46 common covariate definitions replace the stage-31 adjustment set for this transfer. | Days. |
| GSE29609 | The cached GPL1708 GEO metadata distinguishes `survival time`, `death (1=yes, 0=no)` and `death from cancer (1=yes, 0=no)`. As in stage 13, the stress test pairs survival time with the deposited death indicator. | Unit and time origin are unverified. The series describes tumors sampled at recent nephrectomies, which establishes specimen provenance. |
| E-MTAB-1980 | Supplementary table 1, sheet 1, pairs the `outcome` field (alive/dead) with `observation period (month)`. The stage-14 expression-profile gate uses ccA and ccB only to identify rows with expression available. | Months as labeled in the workbook. The start of the observation period is unverified. |

Concordance orders each cohort's positive deposited times with its own event coding. The endpoint definitions and time origins remain unverified across cohorts, so the analysis is limited to separate within-cohort comparisons. It checks unique, nonblank IDs and clinical-to-expression linkage, exact accession overlap among cohorts, and the outcome link after scoring. Different identifier namespaces and the absence of an independent patient crosswalk leave patient independence unverified.

## Frozen scoring contract

- TCGA uses unstranded STAR counts and E-MTAB-1980 uses the depositor's log quantile-normalized expression. The cached GSE29609 sample metadata and raw GEO header record two channels, with Cy3 labeling the sample and Cy5 labeling total RNA from pooled tumor RNA samples. The deposited values were background-subtracted and LOWESS-normalized by Agilent Feature Extraction 8.5.1.1 and are centered near zero (median 0 across the cached matrix). They rank signal relative to a gene-specific pooled reference, so the resulting gene order has a different meaning from the order of raw count abundance in TCGA.
- Version suffixes are stripped for Ensembl and RefSeq lookup in org.Hs.eg.db 3.23.1. The code keeps a unique symbol only after considering all distinct lookup hits. GEO platform annotations with several distinct tokens are rejected even if just one is a current org.Hs.eg.db symbol. A single GEO token must match the pinned symbol vocabulary exactly. E-MTAB RefSeq mappings use REF and feature position to identify individual measurements, and the same REF must carry one RefSeq annotation. No target expression or outcome enters the mapping.
- Each platform contributes its set of uniquely annotated symbols. The common universe is the sorted intersection, with a floor of 500. Within a sample, the score takes the arithmetic mean of the retained measurements for each symbol and computes (midrank minus 0.5) divided by universe size. This gives each retained measurement equal weight, including separately positioned E-MTAB probe replicates. A nonfinite value or an unavailable symbol prevents a full rank vector. A common positive library-size scaling preserves TCGA count ranks and their extensive ties. Gene length and detection influence count order, and probe response, the reference channel and platform normalization influence array order, so percentile ranks preserve these sources of bias. The tie diagnostics count symbols belonging to tied groups.
- The models use age in years, grade 3/4 versus 1/2, and T3/T4 versus T1/T2. The stage-46 definitions use TCGA harmonized grade and AJCC T, GEO Fuhrman grade and numerical T, and workbook Fuhrman grade and the pT prefix. The binary recoding cannot harmonize grade assignment or historical staging conventions. GSE29609 has no sex field, so the common model omits sex. Age must be finite and no target age range restriction is applied. Both binary values must have training support. The paired score requires all three covariates and the full mapped rank universe for both arms.
- The code selects one deepest-library primary tumor per TCGA patient, using the accession as a tie-breaker. Each of three patient-grouped, event-balanced inner folds recomputes the expression panel and its means and sample SDs from its own training split. The panel contains up to 200 positive-variance features, with symbol order breaking variance ties. Fixed clinical columns are retained in age, grade, T order if adding each column to the training design with an intercept increases its rank. Both Cox fits use Efron ties. The ridge penalty applies only to expression, with alpha zero, standardize false and 12 log-spaced lambda values from 10 to 0.001. Inner tuning maximizes the sum of Harrell pair credits across held-out folds divided by their total comparable pairs. The larger lambda wins exact ties. The final refit recomputes the panel and scaling on all eligible TCGA training patients.
- The model file freezes coefficients, support, feature order, means, SDs, annotation and universe before outcome joins. The target scores use these fixed quantities, are sorted by accession, and are written and hashed before either target outcome join. The pre-label hashes document output identity and the scoring order within a run. They come from same-environment replay only, and the repository has not shown that they reproduce across operating systems, R builds or BLAS libraries. Prior cohort inspection and assay-informed design still limit what that order establishes. Concordance uses `survival::concordance` with higher score denoting earlier failure, half credit for tied scores and its default tied-time convention. Each target's bootstrap resamples paired patient rows 1,000 times and reports percentile intervals conditional on the two locked TCGA fits. The intervals capture target sampling variation with the TCGA fit held fixed.

## Replay

Run from the repository root in PowerShell.

```powershell
$env:LC_ALL='C'
$env:OMP_NUM_THREADS='1'
$env:OPENBLAS_NUM_THREADS='1'
$transferR='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
& $transferR analysis/tests/test_r2_transfer.R
& $transferR analysis/54_r2_transfer.R --smoke
New-Item -ItemType Directory -Force tmp/r2-transfer | Out-Null
Copy-Item results/tables/r2_transfer_metrics.csv tmp/r2-transfer/baseline_metrics.csv
& $transferR analysis/54_r2_transfer.R
```

The three-fold split and each target bootstrap separately reset the RNG to seed 2026122102. The synthetic full-fit fixture uses seed 703 for its inputs. The standalone test and smoke command use synthetic inputs. The production entry point disables JIT for its R 4.6.1 process to work around locked-binding errors in annotation dispatch. The full run checks file sizes and MD5 checksums for six cached inputs against the input manifest before fitting.

The full coefficient and mapping CSVs, per-patient scores and model RDS (the private fitted weights) are written to `tmp/r2-transfer/`, which `.gitignore` excludes (`git check-ignore -v tmp/r2-transfer/locked_model.rds` reports the `tmp/` rule). Only the aggregate tables below are tracked candidates. The existing public filenames `r2_transfer_coefficients.csv` and `r2_transfer_mapping.csv` now expose aggregate schemas. The first has one fit summary with panel size, selected lambda and pooled tuning diagnostics. The second has one row per platform with annotation and shared-universe counts. The `cohort_flow` schema adds `interpretation_scope` and the metrics schema continues to expose paired C estimates and intervals.

## Observed results

The shared universe contained 16,180 symbols. TCGA contributed 533 selected primary tumors, with 529 valid positive-time outcomes and 520 complete training rows (171 deaths). Transfer requires age, collapsed grade, pathologic T, and a complete rank vector. The separate 517-patient refit uses the stage-31 complete-case rules for age, sex, normalized AJCC stage and collapsed grade. These different inclusion rules produce different denominators. E-MTAB-1980 lost two rows to missing or nonnumeric Fuhrman grade, leaving 99 patients and all 23 deaths. GSE29609 retained 39 patients and 17 deaths. Both target cohorts had zero unmatched clinical accessions and zero exact cross-cohort accession matches. Every expression sample yielded a full rank vector.

| Cohort | Unique measurements | Ambiguous measurements | Unmapped measurements | Unique symbols before intersection | Measurements in shared universe | Tied symbols per sample, median (max) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| TCGA-KIRC | 36,184 | 593 | 23,883 | 36,127 | 16,212 | 13,114 (15,663) |
| GSE29609 | 28,250 | 120 | 15,561 | 17,373 | 26,671 | 188 (461) |
| E-MTAB-1980 | 34,456 | 0 | 8,662 | 19,571 | 29,621 | 6 (28) |

The TCGA fit retained all three clinical terms and 200 rank features at lambda 1.8738174228603839. The selected grid point was the sole maximizer, with pooled inner concordance of 0.7443 over 18,258 comparable pairs. TCGA's substantially greater number of tied symbols limits the resolution of its abundance ranks relative to the array ranks.

| Target | Patients / deaths | Comparable pairs | Clinical C | Augmented C | Paired delta C (95% percentile interval) | Valid draws |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GSE29609 (as deposited; superseded) | 39 / 17 | 464 | 0.7705 | 0.6034 | -0.1670 [-0.2713, -0.0791] | 1,000 / 1,000 |
| E-MTAB-1980 | 99 / 23 | 1,719 | 0.7656 | 0.8005 | +0.0349 [-0.0060, +0.0773] | 1,000 / 1,000 |

The augmented score had lower concordance in the GSE29609 assay mismatch stress test. This measures performance when a count-trained score is applied to reference-relative ranks, so the decrease cannot establish a biological failure of the expression predictors. E-MTAB-1980 showed a positive point estimate with a conditional interval spanning zero. Both cohorts are small, the paired metrics and cohort comparisons were exploratory, and the intervals are unadjusted for multiplicity. Resampling the available patients quantifies uncertainty within each comparison.

## Verification and provenance

The standalone test, smoke test and full replay above exited successfully under R 4.6.1 with survival 3.8.6, glmnet 5.0, org.Hs.eg.db 3.23.1, Biobase 2.72.0, SummarizedExperiment 1.42.0 and readxl 1.5.0. The synthetic fixture checks the 200-feature cap on a wide rank matrix, exercises the fixed lambda grid on a smaller panel, and verifies that changing coefficient values, centers, scales and panel identities leaves the public fit summary identical.

The analysis uses MD5 for the input manifest, model and pre-label score checksums. The following commands calculate the published artifact checksums and the SHA-256 used for the byte-for-byte metrics comparison.

```powershell
Get-FileHash -Algorithm MD5 -Path (Get-Item results/tables/r2_transfer_*.csv).FullName
Get-FileHash -Algorithm SHA256 results/tables/r2_transfer_metrics.csv
fc.exe /b results\tables\r2_transfer_metrics.csv tmp\r2-transfer\baseline_metrics.csv
```

The binary comparison used a scratch copy of the metrics CSV saved before this export change and found identical bytes. The baseline and replay both have SHA-256 `bf4216df758b645909fec40ecfd1eb9f68616249af6d618bc005cf1e2a5179cd`. The locked model and both score files also reproduced their original MD5 checksums. A final single-process replay of `analysis/54_r2_transfer.R` (JIT disabled by the script, one thread, about 35 s on this machine) started from copies of all four public tables and left every one byte-identical, with the MD5 values below. The aggregate coefficient and mapping tables also agreed with the private detail files under `tmp/r2-transfer/` in an export consistency check run locally; that check script is scratch code and is not tracked.

| Artifact | MD5 |
| --- | --- |
| `results/tables/r2_transfer_mapping.csv` | `c79f64223fa5f55164e1aa70f6a90442` |
| `results/tables/r2_transfer_coefficients.csv` | `f53ba570b606b1a5fdbcb550909ad0b8` |
| `results/tables/r2_transfer_cohort_flow.csv` | `621c8f59e1a6159d222e083e3dd49452` |
| `results/tables/r2_transfer_metrics.csv` | `8d0c7e7205d5d9f3d0f6d62e6784f9ce` |
| Locked TCGA model | `391e1186c0e5859d15d887bc22b40e87` |
| GSE29609 score before joining labels | `e61aa50e882cf47382d1cfd4797db4d9` |
| E-MTAB-1980 score before joining labels | `2a3f0073f96426848ba1f42727a95671` |

The integration source for concordance values and intervals is `r2_transfer_metrics.csv`. Pair it with `r2_transfer_cohort_flow.csv` for eligibility, event counts, endpoint caveats and pre-label score hashes. The production command fits from cached inputs and belongs behind an opt-in execution path. The smoke command provides the lightweight check.
