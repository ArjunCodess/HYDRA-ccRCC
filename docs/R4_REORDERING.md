# Are the same patient pairs corrected again and again? (Round 4, WP5 `reordering`)

**Status: exploratory, research use only. Nothing here is for clinical use.** The original HYDRA prediction criterion and its failure are unchanged.

**Summary.** A change seen in one refit tends to recur for the same patient pair, and part of that recurrence survives a change of HYDRA's gene. This holds for harms as well as corrections. Few pairs are changed consistently: under the 80% rule HYDRA consistently corrects 236 of 54,340 pairs (0.43%) and consistently harms 79 (0.15%); ridge corrects 781 (1.44%) and harms 359 (0.66%). Recurrence shows that the change is tied to the two patients, not that it is right.

The inputs are the out-of-bag linear predictors of the 500 WP4 refits ([R4_REFIT.md](R4_REFIT.md)). Predictors are compared only within one draw and one arm.

## 1. Amendment of 24 December 2026: parameters fixed before any result

The text is in [analysis/r4/reordering/amendment.md](../analysis/r4/reordering/amendment.md), whose MD5 is recorded in `r4_reordering_provenance.csv`. In short: the `survival::concordance` pair rule; at least 30 jointly out-of-bag draws; "consistent" means a correction (or a harm) in at least 80% of a pair's joint draws; 1,000 permutations per arm, within draw, clinical credit and decile of the clinical margin; seeds 2026122306 (HYDRA) and 2026122307 (ridge).

## 2. Results

All 54,340 comparable pairs are eligible, with 36 to 102 joint draws (median 67). No two linear predictors in a comparable pair were tied, so all tie counts are zero.

### 2.1 Net correction probability per pair

A pair's net correction probability is the share of its joint draws with a correction minus the share with a harm. Sources: `summary`, `distribution`, figure `r4_reordering_stability.png`.

| | HYDRA | Ridge |
| --- | --- | --- |
| Mean over pairs | +0.001 | +0.022 |
| 1st, 5th, 95th, 99th percentile | −0.59, −0.30, +0.35, +0.68 | −0.72, −0.25, +0.43, +0.88 |
| Pairs positive / negative / zero | 12,783 / 19,491 / 22,066 | 11,927 / 8,938 / 33,475 |
| Pairs never changed | 21,512 (39.6%) | 33,168 (61.0%) |
| Consistently beneficial | 236 (0.43%) | 781 (1.44%) |
| Consistently harmful | 79 (0.15%) | 359 (0.66%) |
| Beneficial, among the 10,994 pairs the clinical model gets wrong in ≥80% of draws | 2.1% | 7.1% |
| Harmful, among the 38,362 pairs it gets right in ≥80% of draws | 0.21% | 0.94% |
| Secondary: of pairs changed in ≥10 draws, ≥80% of changes corrections / harms | 38.9% / 38.5% (16,481 pairs) | 58.0% / 36.7% (11,016 pairs) |

Ridge changes fewer distinct pairs than HYDRA but changes them more persistently, and more often in the helpful direction. HYDRA's changes split almost evenly.

Over all pair-draws, corrections minus harms is +0.0004 for HYDRA (222,540 against 220,969) and +0.0219 for ridge (214,481 against 134,910). This agrees with the out-of-bag mean C differences in WP4 (+0.0004 and +0.0218), which weight draws equally.

### 2.2 Against the permutation reference

Source: `permutation`. The reference keeps each draw's number of corrections and harms at each level of clinical margin and assigns them to pairs at random.

| Statistic | HYDRA observed | HYDRA reference, mean (95%) | Ridge observed | Ridge reference, mean (95%) |
| --- | --- | --- | --- | --- |
| Fraction consistently beneficial | 0.43% | 0.00002% (0 to 0) | 1.44% | 0.0003% (0 to 0.0018%) |
| Fraction consistently harmful | 0.15% | 0 (0 to 0) | 0.66% | 0 (0 to 0) |
| SD of net correction probability | 0.192 | 0.140 (0.140 to 0.140) | 0.217 | 0.124 (0.123 to 0.124) |
| Mean absolute net | 0.101 | 0.091 (0.091 to 0.091) | 0.092 | 0.070 (0.070 to 0.070) |

None of the 1,000 permutations reached an observed value in this table. The reference is descriptive only: pairs share patients, draws share patients in training, and the narrow reference ranges are not uncertainty about patients. No p-value is claimed. The mean net is also in the file; it averages per-pair ratios with unequal denominators and is not a useful comparison.

### 2.3 Same or different selected gene (HYDRA)

Source: `gene_recurrence`. Given that a pair was corrected (harmed) in one draw, the probability that it is corrected (harmed) in another of its joint draws:

| | Corrections: observed | Reference | Harms: observed | Reference |
| --- | --- | --- | --- | --- |
| Unconditional | 6.1% | | 6.1% | |
| Other draw chose the same gene | 60.8% | 26.7% | 61.5% | 14.5% |
| Other draw chose a different gene | 35.2% | 25.5% | 26.7% | 15.0% |

- The reference is far above 6.1% because it already knows that the clinical model gets certain pairs wrong (only those can be corrected) and that the margin is small. That part of the recurrence says nothing about expression.
- With a **different** gene, recurrence is still above the reference, by about 10 points for corrections and 12 for harms. Different genes therefore tend to move some of the same pairs. Correlated genes capturing a shared signal would produce this, but it was not tested.
- With the **same** gene the excess is much larger (34 and 47 points), so which pairs change depends strongly on the gene chosen.
- The 236 consistently beneficial pairs are each corrected under 14 to 33 different genes (median 23). The 79 harmful pairs are harmed under 16 to 30 (median 22). No consistent pair depends on a single gene.

### 2.4 Participation by stage and grade

Source: `participation`. Share of a group's pair-draws with a correction / harm, over eligible pairs. A pair counts for both of its patients, and groups overlap through shared pairs.

| Group | Patients (deaths) | HYDRA corrections / harms | Ridge corrections / harms |
| --- | --- | --- | --- |
| All | 517 (170) | 6.1% / 6.1% | 5.9% / 3.7% |
| Stage I | 259 (43) | 5.8% / 5.9% | 5.4% / 3.3% |
| Stage II | 54 (13) | 8.0% / 6.6% | 7.5% / 4.0% |
| Stage III | 121 (47) | 7.1% / 7.7% | 7.1% / 4.8% |
| Stage IV | 83 (67) | 5.0% / 4.7% | 4.9% / 3.2% |
| High grade | 278 (126) | 6.4% / 6.1% | 6.3% / 3.9% |
| Low grade | 239 (44) | 5.5% / 6.0% | 5.2% / 3.4% |

Ridge corrects more than it harms in every group. HYDRA's balance is near zero everywhere, slightly positive for stage II, stage IV and high grade. These group differences have no uncertainty estimate and should not be read as subgroup effects. The file also gives per-patient means, medians and quartiles.

### 2.5 The fallback draw

One HYDRA draw had no qualifying gene. It counts as a joint draw with no change (7,462 pair-draws, zero changes) and is left out of section 2.3. Removing it gives 240 beneficial and 79 harmful pairs instead of 236 and 79, and a mean net of 0.00083 instead of 0.00080 (`fallback`).

## 3. Checks

- Per-draw concordant, discordant and tied counts equal `survival::concordance` for the clinical, HYDRA and ridge predictors in all 500 draws (`reconciliation`, `acceptance`).
- Swapping the model labels reverses every net change; identical predictors give no change (`acceptance`).
- A separate Python recomputation from the input files, run once outside the tracked code, gave the same pair count, joint-draw range, correction and harm totals and consistent-pair counts.
- A full rerun reproduced every table (except `runtime`), the figure and the saved pair counts byte for byte.
- [Synthetic tests](../analysis/tests/r4_reordering.R) cover the pair rule, all nine transitions, reconciliation with tied scores, brute-force pair and gene-recurrence counts, the threshold and 30-draw boundaries, the fallback draw and the permutation.

## 4. Limitations

- Exploratory, one cohort (TCGA-KIRC). No external validation.
- Recurrence is not correctness or benefit. Each patient's expression and clinical values are fixed, so models fitted to overlapping bootstrap samples are expected to move the same patients in the same direction, rightly or wrongly. Harms recur as well.
- Each consistent pair is defined by one observed survival ordering. Pair comparability ignores censoring weights.
- Pairs, draws and genes are all dependent. There are no intervals or tests here, and the 517 patients are the only independent units.
- The permutation reference conditions on the decile of the clinical margin, not its exact value. Some of the excess over the reference may come from variation within a decile.
- The reference does not separate a gene effect from other stable patient features. "Different gene" does not mean independent information, since genes are correlated.
- The 80% threshold and the 30-draw minimum are conventions. The full distribution is reported for that reason.
- Concordance measures ranking only, not calibration, absolute risk or clinical benefit.

## 5. Runtime and reproduction

About 13 minutes on one core (`runtime`). From the repository root, after WP4 has written `tmp/r4/refit/`:

```powershell
$env:LC_ALL = 'C'; $env:OMP_NUM_THREADS = '1'
Rscript --no-init-file analysis/r4/reordering/test.R
Rscript --no-init-file analysis/r4/reordering/run.R
```

The first two attempts at the run were cut off by the calling session (a time limit, then a server restart) before writing any output. The completed run and its rerun were started detached, with the same code and seeds.

## Outputs

Aggregate tables `results/tables/r4_reordering_*.csv`: `summary`, `distribution`, `totals` (all nine ordering transitions), `permutation`, `gene_recurrence`, `participation`, `fallback`, `reconciliation`, `acceptance`, `provenance`, `runtime`. Figure: `results/figures/r4_reordering_stability.png`. Pair-level counts stay in the ignored `tmp/r4/reordering/`.

## Pipeline integration (proposed `-R4Reordering`, for WP10)

Needs the WP4 outputs, so it must follow `-R4Refit`.

```powershell
# param block
  [switch]$R4Reordering,
# step list, after the R4Refit block
if ($R4Reordering) {
  $steps += @("analysis/r4/reordering/test.R", "analysis/r4/reordering/run.R")
}
# add `-or $R4Reordering` to the -R2Cached guard and its message
# Invoke-RStep, next to the other environment settings
  if ($Step -like "analysis/r4/reordering/*") {
    $r3Env["LC_ALL"] = "C"; $r3Env["OMP_NUM_THREADS"] = "1"
  }
# record R4Reordering=$R4Reordering in the final command-log line
```

`Invoke-RStep` turns the R JIT off; the run reported here used the default.
