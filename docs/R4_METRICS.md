# Round 4, WP2: censoring, discrimination and calibration

Research use only. Not for clinical use. Exploratory work: the underlying predictions and several of their summaries had already been inspected.

## 1. Rules fixed before any WP2 result (2026-12-23)

[R4_SPEC.md](R4_SPEC.md) leaves some parameters open and requires a dated amendment before comparative results are computed. This package does not own that file, so the rules are recorded here, written before `analysis/r4/metrics/run.R` was first run, and should be appended to the specification by its owner.

**Supported predictions for calibration curves (the item the specification names).**
A curve is drawn only if the 3-year horizon passes the suppression rule. Its range of predicted 3-year risk runs from the 5th to the 95th percentile (R `quantile`, type 7) of the arm's out-of-fold predictions, intersected over the ten repeats (largest 5th percentile to smallest 95th percentile). The grid has 101 equally spaced points in that range. Nothing outside it is extrapolated or plotted.

**Other choices.**

- Horizons: 365, 1,095 and 1,825 days; 12, 36 and 60 months where a cohort's time is deposited in months. A cohort whose time unit is unverified (GSE29609) gets no horizon metric: those cells are unavailable.
- Censoring distribution G: reverse Kaplan-Meier within the evaluation cohort, re-estimated in every bootstrap draw. At tied times deaths precede censorings, the convention of `survival::concordance(timewt = "n/G2")`.
- Uno's C truncated at t: deaths at or before t, weight G(T-)^-2, comparable pairs as in `survival::concordance`, half credit for tied scores.
- Cumulative/dynamic AUC at t: cases died at or before t with weight 1/G(T-); controls are followed beyond t and share one weight.
- Suppression at t: G(t) below 0.10, fewer than 10 deaths by t, or fewer than 10 patients followed beyond t. It applies to Uno's C, AUC and the calibration curve.
- TCGA: each metric is computed per repeat and averaged over the ten repeats. Intervals are 95% percentiles of 2,000 patient draws (seed 2026122302), one draw matrix shared by all strategies and repeats. They are conditional on the saved fits.
- Within-fold sensitivity: only pairs scored in the same fold; numerators and denominators are summed over folds, as in [WITHIN_FOLD.md](WITHIN_FOLD.md).
- External cohorts: seed 2026122302 + 1 (GSE29609), + 2 (E-MTAB-1980), + 3 (CPTAC-3), + 4 (Dartmouth D1), + 5 (Dartmouth D2), 2,000 draws. Variants and orientations of one cohort share draws.
- Calibration curve: weighted binomial regression of the 3-year status on a natural spline (3 degrees of freedom) of log(-log(1 - predicted risk)), complementary log-log link, IPCW weights. Knots are set from the full sample of each repeat and held fixed in bootstrap draws. Curves are averaged over repeats; the band is pointwise.
- Calibration slope: the Cox coefficient of the saved linear predictor (Efron ties), per repeat, averaged. For external linear predictors it is a relative-risk slope only. External absolute calibration is unavailable.

## 2. What was run

| Item | Value |
| --- | --- |
| TCGA | Saved benchmark, 517 patients, 170 deaths, 6 arms, 10 repeats of 5 folds. No model refitted |
| External | All 14 Round 3 cells; clinical and augmented locked linear predictors, score files verified against the hashes in `r3_external_flow.csv` |
| Draws | 2,000 per cohort; seeds in section 1 |
| Runtime | 238 s, one process (second full run) |
| Retries / excluded draws | 0 retried computations; 29 of 12,000 arm-by-draw calibration fits did not converge and are left out of the bands (counts in the calibration table) |
| Comparison software | `survival` 3.8.6. `timeROC` and `survAUC` are not installed in the project library, so cumulative/dynamic AUC is checked against a case-weighted `survival::concordance` identity and hand-computed fixtures, not against `timeROC` |

Every interval below is a 95% patient-bootstrap percentile interval, **conditional on the saved fits** and unadjusted for multiplicity. It omits refitting, tuning and fold-assignment variability.

## 3. Results

**Uno's truncated C** (mean over ten repeats)

| Arm | 1 year | 3 years | 5 years |
| --- | --- | --- | --- |
| Clinical | 0.816 [0.759, 0.868] | 0.763 [0.721, 0.803] | 0.722 [0.683, 0.763] |
| DE only | 0.812 [0.757, 0.865] | 0.755 [0.715, 0.797] | 0.723 [0.685, 0.763] |
| Survival only | 0.813 [0.762, 0.860] | 0.759 [0.722, 0.795] | 0.724 [0.689, 0.760] |
| HYDRA | 0.819 [0.768, 0.867] | 0.760 [0.720, 0.799] | 0.732 [0.696, 0.769] |
| Matched control | 0.816 [0.760, 0.868] | 0.766 [0.724, 0.805] | 0.725 [0.686, 0.765] |
| Ridge eligible | 0.840 [0.788, 0.887] | 0.784 [0.746, 0.823] | 0.752 [0.715, 0.789] |

**Cumulative/dynamic AUC** (mean over ten repeats)

| Arm | 1 year | 3 years | 5 years |
| --- | --- | --- | --- |
| Clinical | 0.834 [0.773, 0.886] | 0.777 [0.726, 0.823] | 0.724 [0.668, 0.783] |
| DE only | 0.829 [0.772, 0.880] | 0.768 [0.718, 0.817] | 0.728 [0.671, 0.784] |
| Survival only | 0.830 [0.777, 0.877] | 0.775 [0.732, 0.818] | 0.739 [0.687, 0.790] |
| HYDRA | 0.835 [0.784, 0.883] | 0.777 [0.730, 0.821] | 0.743 [0.690, 0.794] |
| Matched control | 0.834 [0.774, 0.886] | 0.780 [0.730, 0.826] | 0.729 [0.673, 0.786] |
| Ridge eligible | 0.857 [0.804, 0.902] | 0.801 [0.754, 0.846] | 0.770 [0.717, 0.821] |

**Change in Uno's C against clinical**

| Arm | 1 year | 3 years | 5 years |
| --- | --- | --- | --- |
| DE only | −0.0031 [−0.0168, +0.0111] | −0.0078 [−0.0205, +0.0053] | +0.0006 [−0.0100, +0.0114] |
| Survival only | −0.0021 [−0.0247, +0.0199] | −0.0044 [−0.0206, +0.0123] | +0.0019 [−0.0138, +0.0180] |
| HYDRA | +0.0037 [−0.0160, +0.0248] | −0.0030 [−0.0179, +0.0124] | +0.0098 [−0.0044, +0.0248] |
| Matched control | +0.0004 [−0.0020, +0.0028] | +0.0026 [+0.0001, +0.0051] | +0.0026 [+0.0005, +0.0048] |
| Ridge eligible | +0.0247 [+0.0011, +0.0480] | +0.0203 [+0.0043, +0.0370] | +0.0301 [+0.0143, +0.0465] |

**Change in AUC against clinical**

| Arm | 1 year | 3 years | 5 years |
| --- | --- | --- | --- |
| DE only | −0.0053 [−0.0193, +0.0088] | −0.0088 [−0.0237, +0.0063] | +0.0032 [−0.0115, +0.0171] |
| Survival only | −0.0039 [−0.0272, +0.0197] | −0.0019 [−0.0219, +0.0180] | +0.0147 [−0.0075, +0.0377] |
| HYDRA | +0.0017 [−0.0190, +0.0242] | −0.0000 [−0.0181, +0.0187] | +0.0190 [−0.0020, +0.0404] |
| Matched control | +0.0003 [−0.0023, +0.0029] | +0.0033 [+0.0004, +0.0064] | +0.0043 [+0.0013, +0.0074] |
| Ridge eligible | +0.0229 [−0.0019, +0.0478] | +0.0237 [+0.0044, +0.0438] | +0.0453 [+0.0213, +0.0704] |

**Change in within-fold Uno's C against clinical (sensitivity)**

| Arm | 1 year | 3 years | 5 years |
| --- | --- | --- | --- |
| DE only | −0.0021 [−0.0168, +0.0122] | −0.0094 [−0.0233, +0.0045] | +0.0000 [−0.0117, +0.0121] |
| Survival only | −0.0017 [−0.0238, +0.0202] | −0.0042 [−0.0213, +0.0132] | +0.0044 [−0.0122, +0.0211] |
| HYDRA | +0.0076 [−0.0122, +0.0289] | −0.0003 [−0.0159, +0.0163] | +0.0124 [−0.0031, +0.0287] |
| Matched control | −0.0007 [−0.0036, +0.0026] | +0.0014 [−0.0017, +0.0046] | +0.0011 [−0.0018, +0.0040] |
| Ridge eligible | +0.0231 [−0.0015, +0.0475] | +0.0205 [+0.0029, +0.0387] | +0.0311 [+0.0131, +0.0489] |

### Calibration (TCGA)

| Arm | Cox slope | Supported predicted risk | Predictions inside range | Largest absolute gap | Grid points where the band excludes the diagonal | Valid draws |
| --- | --- | --- | --- | --- | --- | --- |
| Clinical | 0.857 [0.700, 1.050] | 0.062 to 0.620 | 87.8% | 0.053 | 0 of 101 | 1998 |
| DE only | 0.812 [0.660, 1.002] | 0.058 to 0.626 | 88.5% | 0.066 | 0 of 101 | 1989 |
| Survival only | 0.711 [0.594, 0.853] | 0.045 to 0.683 | 88.0% | 0.123 | 12 of 101 | 1988 |
| HYDRA | 0.764 [0.644, 0.907] | 0.050 to 0.680 | 87.9% | 0.085 | 0 of 101 | 1997 |
| Matched control | 0.857 [0.702, 1.047] | 0.061 to 0.624 | 87.9% | 0.053 | 0 of 101 | 1999 |
| Ridge eligible | 0.870 [0.737, 1.043] | 0.054 to 0.685 | 86.7% | 0.081 | 5 of 101 | 2000 |

### External cohorts: augmented minus clinical

| Cell | n / deaths | Harrell C change | Uno C, 1 y | Uno C, 3 y | Uno C, 5 y | AUC, 1 y | AUC, 3 y | AUC, 5 y |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE29609, deposited, H0 | 39 / 17 | −0.167 [−0.267, −0.070] | unavailable | unavailable | unavailable | unavailable | unavailable | unavailable |
| GSE29609, flipped, H0 | 39 / 17 | +0.055 [−0.032, +0.142] | unavailable | unavailable | unavailable | unavailable | unavailable | unavailable |
| E-MTAB-1980, deposited, H0 | 99 / 23 | +0.035 [−0.005, +0.076] | unavailable | +0.038 [+0.004, +0.079] | +0.024 [−0.022, +0.068] | unavailable | +0.042 [+0.004, +0.090] | +0.009 [−0.048, +0.061] |
| GSE29609, deposited, H1 | 39 / 17 | −0.096 [−0.171, −0.026] | unavailable | unavailable | unavailable | unavailable | unavailable | unavailable |
| GSE29609, flipped, H1 | 39 / 17 | +0.036 [−0.037, +0.110] | unavailable | unavailable | unavailable | unavailable | unavailable | unavailable |
| E-MTAB-1980, deposited, H1 | 99 / 23 | +0.036 [−0.008, +0.082] | unavailable | +0.039 [+0.001, +0.085] | +0.028 [−0.021, +0.079] | unavailable | +0.040 [−0.003, +0.091] | +0.011 [−0.049, +0.068] |
| GSE29609, deposited, H2 | 39 / 17 | −0.111 [−0.186, −0.032] | unavailable | unavailable | unavailable | unavailable | unavailable | unavailable |
| GSE29609, flipped, H2 | 39 / 17 | +0.044 [−0.027, +0.119] | unavailable | unavailable | unavailable | unavailable | unavailable | unavailable |
| E-MTAB-1980, deposited, H2 | 99 / 23 | +0.038 [−0.005, +0.083] | unavailable | +0.042 [+0.005, +0.087] | +0.031 [−0.022, +0.082] | unavailable | +0.043 [+0.003, +0.091] | +0.016 [−0.049, +0.077] |
| CPTAC-3, deposited, H0 | 171 / 30 | +0.048 [+0.007, +0.089] | unavailable | +0.050 [−0.000, +0.099] | +0.029 [−0.005, +0.065] | unavailable | +0.040 [−0.013, +0.098] | +0.008 [−0.056, +0.089] |
| CPTAC-3, deposited, H1 | 171 / 30 | +0.048 [+0.006, +0.091] | unavailable | +0.048 [−0.003, +0.100] | +0.033 [−0.005, +0.074] | unavailable | +0.037 [−0.017, +0.100] | +0.015 [−0.057, +0.103] |
| CPTAC-3, deposited, H2 | 171 / 30 | +0.048 [+0.010, +0.085] | unavailable | +0.047 [+0.001, +0.090] | +0.023 [−0.025, +0.064] | unavailable | +0.042 [−0.009, +0.094] | +0.019 [−0.065, +0.117] |
| Dartmouth, deposited, H0, D1 | 111 / 43 | +0.055 [−0.011, +0.134] | +0.054 [−0.063, +0.183] | +0.111 [+0.032, +0.209] | +0.079 [+0.003, +0.164] | +0.072 [−0.056, +0.206] | +0.147 [+0.047, +0.263] | +0.083 [−0.018, +0.192] |
| Dartmouth, deposited, H0, D2 | 102 / 39 | +0.032 [−0.019, +0.091] | +0.014 [−0.067, +0.105] | +0.065 [+0.007, +0.139] | +0.043 [−0.008, +0.108] | +0.020 [−0.066, +0.115] | +0.093 [+0.017, +0.185] | +0.054 [−0.023, +0.146] |

### External relative-risk slopes

Absolute calibration is unavailable in all 14 cells: the locked model has no training baseline hazard, and the time origins are not verified as transferable.

| Cell | Clinical score | Augmented score |
| --- | --- | --- |
| GSE29609, deposited, H0 | 1.52 [0.82, 2.84] | 0.28 [−0.32, 0.95] |
| GSE29609, flipped, H0 | 1.52 [0.82, 2.84] | 1.39 [0.87, 2.82] |
| E-MTAB-1980, deposited, H0 | 1.46 [0.85, 2.14] | 1.30 [0.92, 1.95] |
| GSE29609, deposited, H1 | 1.52 [0.82, 2.84] | 0.70 [0.05, 1.70] |
| GSE29609, flipped, H1 | 1.52 [0.82, 2.84] | 1.29 [0.73, 2.63] |
| E-MTAB-1980, deposited, H1 | 1.46 [0.85, 2.14] | 1.21 [0.86, 1.89] |
| GSE29609, deposited, H2 | 1.52 [0.82, 2.84] | 0.65 [0.01, 1.51] |
| GSE29609, flipped, H2 | 1.52 [0.82, 2.84] | 1.54 [0.92, 3.07] |
| E-MTAB-1980, deposited, H2 | 1.46 [0.85, 2.14] | 1.19 [0.86, 1.83] |
| CPTAC-3, deposited, H0 | 1.12 [0.58, 1.85] | 1.19 [0.66, 1.87] |
| CPTAC-3, deposited, H1 | 1.12 [0.58, 1.85] | 1.15 [0.65, 1.78] |
| CPTAC-3, deposited, H2 | 1.12 [0.58, 1.85] | 1.32 [0.73, 2.12] |
| Dartmouth, deposited, H0, D1 | 0.40 [−0.20, 1.08] | 0.57 [0.03, 1.33] |
| Dartmouth, deposited, H0, D2 | 0.42 [0.01, 0.96] | 0.45 [0.05, 1.07] |

### Risk sets, weights and suppressed cells

Cells of one cohort that share patients have identical support; one row is shown for each. The full table is `r4_metrics_support.csv`.

| Cohort | Horizon | n | Deaths by horizon | Censored by horizon | Followed beyond | G(t) | Largest case weight | Effective cases | Status |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| TCGA-KIRC | 1y | 517 | 48 | 41 | 428 | 0.917 | 1.08 | 48.0 | available |
| TCGA-KIRC | 3y | 517 | 108 | 122 | 287 | 0.730 | 1.37 | 107.1 | available |
| TCGA-KIRC | 5y | 517 | 147 | 223 | 147 | 0.449 | 2.02 | 140.2 | available |
| GSE29609 | 1y | 39 |  |  |  |  |  |  | unavailable: survival time unit unverified |
| GSE29609 | 3y | 39 |  |  |  |  |  |  | unavailable: survival time unit unverified |
| GSE29609 | 5y | 39 |  |  |  |  |  |  | unavailable: survival time unit unverified |
| E-MTAB-1980 | 1y | 99 | 7 | 3 | 89 | 0.968 | 1.03 | 7.0 | unavailable: fewer than 10 events |
| E-MTAB-1980 | 3y | 99 | 15 | 14 | 70 | 0.838 | 1.08 | 15.0 | available |
| E-MTAB-1980 | 5y | 99 | 19 | 38 | 42 | 0.536 | 1.33 | 18.8 | available |
| CPTAC-3 | 1y | 171 | 9 | 34 | 128 | 0.795 | 1.20 | 9.0 | unavailable: fewer than 10 events |
| CPTAC-3 | 3y | 171 | 19 | 68 | 84 | 0.578 | 1.69 | 18.4 | available |
| CPTAC-3 | 5y | 171 | 30 | 122 | 19 | 0.156 | 3.21 | 27.5 | available |
| Dartmouth D1 | 1y | 111 | 11 | 25 | 75 | 0.762 | 1.31 | 10.9 | available |
| Dartmouth D1 | 3y | 111 | 23 | 43 | 45 | 0.576 | 1.74 | 22.1 | available |
| Dartmouth D1 | 5y | 111 | 28 | 49 | 34 | 0.492 | 2.03 | 26.9 | available |
| Dartmouth D2 | 1y | 102 | 10 | 23 | 69 | 0.762 | 1.31 | 9.9 | available |
| Dartmouth D2 | 3y | 102 | 22 | 40 | 40 | 0.570 | 1.75 | 21.2 | available |
| Dartmouth D2 | 5y | 102 | 27 | 46 | 29 | 0.475 | 2.10 | 26.0 | available |

## 4. Reading

All of this is exploratory and changes neither the original prediction criterion nor its failure.

- **TCGA, HYDRA.** Every interval for the change against clinical includes zero: Uno's C and AUC at 1, 3 and 5 years, and the within-fold sensitivity.
- **TCGA, ridge eligible.** Uno's C is higher than clinical at all three horizons. AUC is higher at 3 and 5 years; the 1-year interval includes zero, as does the 1-year within-fold Uno's C.
- **Controls.** The matched-control arm also has intervals just above zero at 3 and 5 years, for changes of 0.003 to 0.004. A conditional interval above zero is therefore not, by itself, evidence of a useful gain.
- **Horizon.** Discrimination falls as the horizon lengthens in every arm.
- **TCGA calibration.** All six slopes are below 1. The intervals for Survival only and HYDRA exclude 1. In every arm the smooth curve shows less observed than predicted risk at the top of the supported range. The pointwise band excludes the diagonal only for Survival only (predicted 0.61 to 0.68) and Ridge eligible (predicted 0.05 to 0.08).
- **External, 3 and 5 years.** The augmented-minus-clinical point estimate is positive in every supported cell. Intervals mostly include zero for CPTAC-3. Several 3-year intervals for E-MTAB-1980 and Dartmouth exclude zero. These cells rest on 15 to 30 deaths (E-MTAB-1980, CPTAC-3) or 22 to 28 (Dartmouth), variants of a cohort reuse the same patients, nothing is adjusted for the number of cells, and the Round 3 all-follow-up Harrell C intervals for E-MTAB-1980 and Dartmouth include zero. They are not additional validation.
- **Fragile cells.** CPTAC-3 at 5 years is close to the limits (G = 0.156, 19 patients followed beyond, largest Uno weight 10.3). Dartmouth D2 at 1 year has exactly 10 deaths.
- **External cohorts carry their Round 3 caveats.** Dartmouth departs from the locked contract (T omitted in D1, stage proxy in D2, reduced gene universe; event definition unverified). The E-MTAB-1980 time origin is unverified. GSE29609 orientation is inferred from data.

## 5. Unavailable cells

| What | Cells | Reason |
| --- | --- | --- |
| Uno's C, AUC at 1, 3, 5 years | GSE29609, all 6 cells | Survival time unit unverified (repository records and the GEO record state none; the paper's abstract states none). Untruncated Harrell C and relative-risk slopes do not depend on the unit and are reported |
| Uno's C, AUC at 1 year | E-MTAB-1980, H0, H1, H2 | 7 deaths |
| Uno's C, AUC at 1 year | CPTAC-3, H0, H1, H2 | 9 deaths |
| Absolute calibration (slope of absolute risk, calibration curve) | All 14 external cells | No training baseline hazard in the locked model; time origin not verified as transferable |

No TCGA horizon is suppressed. In the CSV files a suppressed cell has `status = unavailable`, a reason, and empty estimates.

## 6. Checks

- `analysis/tests/r4_metrics.R`: hand-computed fixture with tied times and scores; Harrell C, Uno's C and censoring survival agree with `survival` on tied synthetic data; draw multiplicities equal explicit resampling with censoring re-estimated; suppression rules; the IPCW event fraction equals one minus Kaplan-Meier; the calibration curve recovers a known diagonal and detects under-prediction; Cox slopes equal `coxph`. Run twice with identical output, and once with `R4_SKIP_LOCAL=1`.
- `r4_metrics_reproduction.csv`: the 60 stored Cox slopes and Harrell C values, the 6 mean slopes, the within-fold changes in `within_fold.csv`, the stored stage-31 bootstrap intervals of the change in C (stage-31 seed and 1,000 draws), and the 28 Round 3 external C values reproduce. Uno's C on the real data equals `survival::concordance(timewt = "n/G2")`.
- The stored stage-31 intervals reproduce to 1e-16, so the differences between them and the all-follow-up intervals here come from the seed and draw count.
- The stage-31 interval check was added after the first full run. No rule in section 1 changed. All other tables and the three figures were byte-identical between the two full runs.

History: the rules in section 1 were written first. A 40-draw pilot (for timing; its tables were not read) and one full run that was interrupted during the third repeat, before writing any table, preceded the two full runs.

## 7. Limits

- Censoring is assumed independent of outcome within each cohort, without conditioning on covariates.
- Uno's C truncates at deaths at or before the horizon, following `survival`'s `ymax`.
- The TCGA calibration curve averages repeats and uses one spline per repeat with knots held fixed across draws. Its band is pointwise.
- The stored benchmark Brier score uses a different censoring convention (G at day t−1 with a 0.01 floor); it is not recomputed here.
- No clinical utility is evaluated.

## 8. Reproduce and integrate

```powershell
Rscript analysis/r4/metrics/test.R
Rscript analysis/r4/metrics/run.R            # --draws N --output-dir DIR for a pilot
```

`run.R` needs the stored benchmark and the Round 3 inputs and score files (`run_pipeline.ps1 -R3External`). It sets the C locale itself.

Snippet for `run_pipeline.ps1` (owned by WP10, not applied here):

```powershell
# param block
[switch]$R4Metrics

# after the $R3External step block, so that new score files exist first
if ($R4Metrics) {
  $steps += @("analysis/r4/metrics/test.R", "analysis/r4/metrics/run.R")
}

# with the other preconditions
if ($R4Metrics -and -not $R3External -and -not (Test-Path -LiteralPath "tmp/r3-external/scores/CPTAC_3_as_deposited_H0_scores.csv")) {
  throw "-R4Metrics needs the Round 3 score files in tmp/r3-external/scores. Run with -R3External first or in the same command."
}
```

Also add `-or $R4Metrics` (and its name in the message) to the `-R2Cached` guard, and `R4Metrics=$R4Metrics` to the command-log line. CI can run `R4_SKIP_LOCAL=1 Rscript analysis/tests/r4_metrics.R`, which needs only `survival` and `splines`.

Outputs (aggregate only): `results/tables/r4_metrics_{support,tcga_repeat,tcga_summary,external,slopes,calibration_curve,calibration_distribution,reproduction,provenance}.csv` and `results/figures/r4_metrics_{calibration_3y,discrimination,external_delta}.png`.
