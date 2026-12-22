# Reduced TCGA refit with out-of-bag evaluation

We refitted a reduced clinical model and a clinical-plus-ridge model on 250 patient bootstraps of the 517-patient TCGA-KIRC cohort and scored both on the patients each draw left out. Ridge minus clinical Harrell C averaged +0.0166 (median +0.0172), its 2.5th to 97.5th percentile range across draws was −0.0127 to +0.0410, and ridge ranked better in 222 of 249 valid draws. The paired three-year Brier difference was centered near zero, with a mean of +0.00017, a median of −0.0030 and a 2.5th to 97.5th percentile range of −0.0150 to +0.0298. These ranges show how much the comparison moves under refitting and resampling. They are not confidence intervals, the lower ends rest on a handful of draws and would move with another set of draws, and they do not show that expression improves absolute three-year risk.

This is an exploratory analysis designed after the Round 1 results were known. It does not change the HYDRA selection rule, the benchmark or the acceptance criterion, and it is for research use only.

## What was refitted

This is a separate, reduced model. It is **not** a refit of HYDRA or of the benchmark's `ridge_eligible` arm.

| | Benchmark (stage 31) | This refit |
| --- | --- | --- |
| Expression | DESeq2 size factors, frozen for test tumors | `log2(1 + CPM)` from each sample's own full library |
| Genes offered to ridge | Reproducible tumor-versus-normal genes, using two GEO cohorts | The 500 most variable genes in the training rows |
| Normal tissue, DE tests, survival screen | Used | Not used |
| Resampling | 10 repeats of 5-fold cross-validation, fits held fixed in the bootstrap | Every model refitted on each patient bootstrap |
| Tuning | Five inner folds, partial-likelihood deviance, glmnet lambda path | Three inner folds, pooled same-fold concordance over replicated rows, fixed 12-value grid |

The Round 1 ridge increment (+0.0259 within fold) and these numbers therefore estimate different things and should not be read as replicating one another.

## Specification

The specification is `r2_spec()` in [r2_refit.R](../analysis/functions/r2_refit.R). Version `r2-refit-1` was fixed before any comparative result was read. Only the runtime and status of the pilot were inspected before the full run, and no comparative metric was opened until two independent full runs matched. Version `r2-refit-1.1` was made after the results were known, in response to an independent review, and it changes only how a draw fails: a training set in which a clinical level has no death now stops with a named reason before any fit, where version 1 relied on the solver failing. The same seed, draws, grid and tuning rule were kept, and the rerun reproduced every valid estimate byte for byte (see Reproducibility).

- **Cohort.** Primary tumors, one per patient by `select_tcga_patient_samples()`, with the stage-31 survival endpoint and complete age (years), sex, AJCC stage and collapsed grade. This gives 517 patients and 170 deaths. Both inputs must match the MD5 in `input_manifest.csv`, compared without regard to case.
- **Draws.** 250 draws of 517 patients with replacement. Each draw has its own L'Ecuyer-CMRG stream, assigned in advance from seed 2026122101, and each draw row records its stream state. Models are fitted on replicated rows and evaluated once on each patient the draw missed.
- **Preprocessing, repeated in every inner and final fit.** Keep genes with at least 10 counts in at least 10% of training rows. Rank them by training variance of log CPM, break ties by versioned Ensembl ID, and keep up to 500. Center and scale with training means and standard deviations. Rows count with their multiplicity throughout. Genes that never reach 10 counts in any of the 517 patients are dropped once at load time (43,544 of 60,660 remain). They could never pass a training filter, so this saves memory and changes no fit.
- **Clinical columns.** Both arms use the same columns, with fixed factor levels and treatment coding. Before every inner and final fit, each level of sex, stage and grade, the reference levels included, must have at least one death among the distinct training patients, or the draw fails with `level_without_death` and names the fit, the level and its number of distinct patients. Copies of a patient count once, and the inner folds keep a patient's copies together. An absent level has no death, so it fails the same check. A column is also dropped if it adds no rank to the intercept and the columns before it, which guards against aliasing between different factors. Absent levels and dropped columns are recorded for each draw. Age is centered and scaled for numerical conditioning, which does not change an unpenalized fit.
- **Clinical arm.** `survival::coxph` with Efron ties.
- **Ridge arm.** The same unpenalized clinical columns plus the scaled genes, minimizing `-loglik/n + (lambda/2) * sum(beta_gene^2)` with the Efron partial likelihood.
- **Tuning.** Lambda takes 12 log-spaced values from 10 to 0.001. All copies of a patient stay in one of three inner folds balanced on deaths. The chosen value has the highest pooled concordance (credits summed over folds divided by pairs summed over folds), and the larger lambda wins ties. Concordance is counted on the replicated held-out rows, so a pair of distinct patients drawn k and m times counts k × m times, while copies of one patient share a time and status and never form a pair with each other. Tuning is therefore weighted by multiplicity, unlike the out-of-bag evaluation, where each patient appears once.
- **Absolute risk.** Both arms use the Efron cumulative hazard at day 1,095, estimated from the training rows at the fitted linear predictor.
- **Metrics.** The primary metric is the paired difference in Harrell C, ridge minus clinical, computed with `survival::concordance`. The secondary metric is the paired difference in three-year Brier score, where a negative value favors ridge. Censoring weights are estimated once from the out-of-bag patients and shared by both arms. They follow [RISK_AUDIT.md](RISK_AUDIT.md): uncapped, with the exact left limit for deaths and zero weight for patients censored by the horizon.
- **Failures.** A failed draw keeps its row and reason and is never redrawn. A percentile range is reported only if at least 95% of planned draws are valid for that metric.

### Solver

The plan did not name a solver. glmnet 5.0 was tried first on synthetic data of the same shape. At the small end of this grid it stopped at its iteration limit, and its returned solutions violated the optimality conditions by up to 0.14. The refit therefore uses damped Newton steps on the exact Efron objective, after rotating the genes onto the singular vectors of the training rows. Rotation leaves a ridge penalty unchanged. Every fit must bring the largest gradient component below 1e-8 or the draw fails. In the full run the largest value was 9.98e-9, just inside that limit. The tests check the solver against `coxph`, `coxph` with `ridge()`, and glmnet at penalties where glmnet converges.

The gradient limit can't be relied on to catch a level without deaths, because the gradient of a coefficient running off toward minus infinity also vanishes. On a synthetic fold built that way, Newton met the 1e-8 limit at Stage II coefficients between −17 and −31 across the test's four penalties, and `coxph` only warned that the coefficient may be infinite. That is why the level check runs before any fit, and the test suite keeps this fixture.

## Results

The source files are [r2_refit_summary.csv](../results/tables/r2_refit_summary.csv) and [r2_refit_draws.csv](../results/tables/r2_refit_draws.csv). 249 of 250 planned draws were valid for both metrics (99.6%), which meets the 95% rule.

| Paired metric | Valid draws | Mean | Median | SD | 2.5th to 97.5th percentile | Draws above zero |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| Harrell C, ridge − clinical (primary) | 249 | +0.0166 | +0.0172 | 0.0150 | −0.0127 to +0.0410 | 222 |
| 3-year Brier, ridge − clinical (secondary) | 249 | +0.00017 | −0.00297 | 0.0133 | −0.0150 to +0.0298 | 92 |

For Brier, a draw above zero is one where ridge scored worse. No draw had a difference of exactly zero on either metric.

| Arm | Mean OOB Harrell C | Mean OOB 3-year Brier |
| --- | ---: | ---: |
| Clinical | 0.7501 | 0.1514 |
| Clinical + ridge | 0.7667 | 0.1516 |

**Draw composition.** Per draw, 313 to 340 distinct patients were drawn into training (2.5th to 97.5th percentile; minimum to maximum 307 to 345), with a mean of 327, or 63% of the cohort. The out-of-bag sets had a mean of 190 patients and 63 deaths, and 30 to 48 of those deaths fell by day 1,095 (2.5th to 97.5th percentile; minimum to maximum 27 to 53). Each out-of-bag set contributed a mean of about 7,300 comparable pairs. Censoring survival at the horizon averaged 0.73, and every draw passed the censoring support check. The largest censoring weight in any draw was 1.533 (draw 64), and the 97.5th percentile of the per-draw maximum weight was 1.48. No absent factor level, dropped clinical column or coxph warning occurred in any final fit, and no inner fit dropped a column.

**Chosen penalty.** Every fit kept the full 500 genes, from a mean of about 26,300 that passed the filter. The largest lambda on the grid, 10, was chosen in 78 of 249 draws (31%), 4.33 in 58 draws and smaller values in the rest. Because the upper edge of the grid was often binding, a grid extending to stronger shrinkage might have selected larger penalties. The grid was fixed in advance and was not extended after this was seen.

**Reading.** Ridge ranked out-of-bag patients better than the clinical model in most refits, but the percentile range crosses zero and 27 of 249 draws went the other way. The Brier difference is centered near zero with a wide spread, so these refits give no evidence that the transcriptomic arm improves three-year absolute risk. Within a draw the two differences moved together (correlation −0.69 between the C and Brier differences), as expected when both depend on the same out-of-bag patients.

**Failed draw.** Draw 109 fails because its inner fit holding out fold 2 had 19 distinct Stage II patients in training and no Stage II death among them, so the unpenalized Stage II coefficient had no finite optimum. Version 1 found this only because the Newton step happened to fail (`the leading minor of order 3 is not positive`). Version 1.1 records `level_without_death in the inner fit holding out fold 2: stage=Stage II (19 distinct patients)` before fitting. Applying only the check to all 1,000 training sets of the 250 draws (three inner and one final per draw) flagged this one set and no other. Four inner fits in draws 17, 33 and 132 had a single Stage II death among their training patients, so they pass the check and stay valid, but their Stage II contrast rests on one death. The failure reproduced in both version 1 runs, on a direct rerun and in the version 1.1 run, and it is kept rather than redrawn.

## What the ranges mean

The percentiles describe how the paired difference moves when the training patients, the tuned model and the evaluation patients all change together. They are sensitivity ranges, and four properties keep them from being calibrated 95% confidence intervals for a model fitted to all 517 patients.

- Each model sees about 63% of the distinct patients, so it reflects a smaller training set than a model fitted to all 517.
- The out-of-bag sets overlap between draws and are small, so the spread mixes evaluation noise with refitting variation.
- The draws reuse one cohort. More draws reduce Monte Carlo error and add no information about other patients. The Monte Carlo standard error of the mean C difference is about 0.0150 / √249 ≈ 0.001.
- The lower ends rest on a handful of draws and are Monte Carlo unstable. With 249 valid draws, the 2.5th percentile interpolates between the 7th and 8th smallest values. For the C difference, the six draws below it run from −0.0508 to −0.0246, and then the values jump to −0.0127. A distribution-free order-statistic bound for the 2.5th percentile (ranks 2 to 12, about 96% coverage) spans −0.0502 to −0.0067, so a different set of 250 draws could place the lower end well away from −0.0127. The same bound for the 97.5th percentile spans +0.0380 to +0.0452.

The count of draws above zero is descriptive and is not a p-value.

## Reproduce

Run from the repository root with R 4.6.1 and the project library. The commands below were run with `LC_ALL=C`, `R_NSIZE=5000000` and `R_VSIZE=500M`, one raw-count job at a time. The larger starting heap is not required, but it made the intermittent fault described below less frequent.

```
LC_ALL=C R_NSIZE=5000000 R_VSIZE=500M Rscript analysis/tests/test_r2_refit.R
LC_ALL=C R_NSIZE=5000000 R_VSIZE=500M Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot
LC_ALL=C R_NSIZE=5000000 R_VSIZE=500M Rscript analysis/53_r2_refit.R
```

The full run writes the two tables in `results/tables`, with one aggregate row per draw and no patient identifiers or patient-level values. Each finished draw is saved under `tmp/r2-refit/full/draws` and reused only if the specification, input hashes, source hashes (the stage script, `r2_refit.R`, `tcga_metadata.R`, `patient_samples.R`, `io.R` and `00_config.R`), package versions, loaded cohort digest and random stream all match. Fewer than 100 draws must go to `--output-dir` so a pilot cannot overwrite the results tables.

**Version 1.1 rerun.** Adding `io.R` to the source digest and changing the version meant no earlier checkpoint could be reused, so the version 1 scratch directories (`full`, `replicate`, `pilot` and `pilot-repeat`) were moved unchanged to `tmp/r2-refit/r2-refit-1/` to keep them apart from the new records. On 22 December 2026 the tests passed, the 10-draw pilot reproduced the version 1 pilot tables byte for byte, and the full run refitted all 250 draws from seed 2026122101 with none reused. It ran from commit `a6db01f` plus the uncommitted Round 2 edits, and the command, R version, source MD5s and exit status are in `tmp/r2-refit/full/provenance.txt`, with the log in `tmp/r2-refit/full/run.log`. It loaded the same in-memory cohort digest as version 1 (`c1a385631bbec0757dcbaa1e6ddd3422 f7b6031aee37dcf69efa304e69b1a1a3 62c2c3d74d8ed9a8f13aa890c823898b`).

| Table | Version 1 MD5 | Version 1.1 MD5 | Difference |
| --- | --- | --- | --- |
| `r2_refit_summary.csv` | `00068fba31f78719433b331f59c7d4f5` | `00068fba31f78719433b331f59c7d4f5` | None |
| `r2_refit_draws.csv` | `c64bb51993ac4179467cb4cc5fec3a95` | `3bfd3716cb5330e7ffcafb42b953babd` | The reason for draw 109 only |

Every other cell of the draws table, including all 249 valid estimates and every aggregate in the summary, is unchanged. The level-only check of all 1,000 training sets is `tmp/r2-refit/level-scan/scan.R`, and its per-fit counts are in `level_scan.csv` beside it. Both stay in ignored scratch and hold no patient identifiers.

**Version 1 history.** A repeated pilot reproduced both CSV files byte for byte. Deleting draw 4's record caused exactly that draw to be refitted, and the outputs stayed identical. A second, independent 250-draw run (now `tmp/r2-refit/r2-refit-1/replicate`) produced tables byte-identical to the first run's, with the MD5s in the table above.

**Runtime.** The version 1.1 pilot took 31 s in total, with 9 s to load and a median of 2.1 s per draw, and it peaked at 2.2 GiB of working set. The version 1.1 full run took 563 s in total, with 9 s to load and 552 s for the 250 fits (median 2.1 s, longest 4.4 s). It peaked at 2.2 GiB of working set, grew scratch by 0.42 MiB, and ran with no other raw-count job on the machine. In version 1 the 10-draw pilot took 30 s and extrapolated to about 9 minutes for 250 draws, inside the two-hour serial target, so the planned 250 draws were kept on runtime grounds alone. The version 1 fits took 831 s in total, with a median of 3.3 s, because the package B transfer run and this run's replicate were running at the same time.

## Checks

The tests cover duplicate-patient containment, training-only gene filtering and scaling, absent and aliased clinical levels, Efron ties with duplicated rows, baseline risk, hand-calculated censoring weights, and patient and outcome alignment. Changing the expression, clinical values or outcomes of held-out patients leaves every fitted parameter identical. A level without a training death fails by name, including a reference level, with several problems named together and a patient's copies counted once. An inner training set without Stage II deaths fails at that fold through `r2_fit_draw` and `r2_run_draw`, and the same fixture shows that the solver alone would have accepted the fit. Input hashes are compared without regard to case, and a mismatch names only the file that differs. The Brier code reproduces the stored overall scores in `risk_audit.csv` for two arms of repeat 1 within 1e-12. With the local inputs present, the tests also confirm the same 517 patient IDs, times and events as the stored benchmark, which no fitting code reads.

### Intermittent runtime faults on this machine

While this package was running, R on the analysis machine failed intermittently on identical inputs. Namespace loading failed in 2 of 20 default trials, and `readRDS` of the counts file reported `invalid or incomplete compressed data` in 1 of 6 trials, while `gzip -t` and the file MD5 passed every time. The cause was not established: it may lie in the R runtime or the hardware. Because silent corruption could not be excluded, the following safeguards were used.

- Any warning while reading the counts stops the run. This happened once, and the run was restarted.
- Each draw record is keyed to a digest of the cohort held in memory, not only to the file hash.
- The version 1 analysis was run twice independently, and the outputs were compared byte for byte before any metric was read.

One fault reached a draw: in the first version 1 run, draw 65 failed with `embedded nul in string: '~\0st'`, which no statistical condition produces. The same draw succeeded in the replicate, and the other 249 rows matched exactly. Following a rule fixed before any metric was opened (a failure reproduced in both runs stands, and one seen in only one run is re-executed on the same preassigned stream), draw 65's record was logged in `tmp/r2-refit/r2-refit-1/full/runtime_faults.csv`, deleted, and refitted. This re-executed the same draw rather than drawing a new one. The run also stopped once on a full system drive. Records are written atomically and none was lost. The version 1.1 run showed no fault, and draw 65 succeeded in it with the same row as before.

## Limitations

- One cohort and one assay. Patients from the same institution or plate can fall on both sides of a draw, and nothing here tests transport to another cohort.
- The 500-gene limit, the variance ranking and the lambda grid are fixed choices whose alternatives were not explored. The upper edge of the grid was chosen in 31% of draws.
- Only 30 to 48 out-of-bag deaths per draw (2.5th to 97.5th percentile; minimum to maximum 27 to 53) fell by day 1,095, so each Brier estimate is noisy.
- Harrell C depends on the censoring pattern, and the Brier score assumes independent censoring.
- Sampling with replacement creates tied deaths. Efron handling is the stated convention for them and does not make the copies independent.
- Tuning uses about two thirds of each draw's distinct patients and counts pairs with their multiplicity, so the chosen lambda suits a smaller, reweighted training set rather than the final fit.
- Unpenalized clinical coefficients have no finite optimum when a training set has a level without a death, as in draw 109. Such draws fail by name rather than being stabilized, and the level check was added after the results were known.
- The comparison is with age, sex, stage and grade only. No clinical utility is evaluated or implied.
