# Within-fold ranking audit

The published benchmark computes concordance after pooling out-of-fold scores within each repeat, so it also ranks patients scored by different fold models. This audit keeps only the pairs scored by the same fitted model and asks whether each strategy still ranks them better than the clinical model. It is a retrospective, exploratory audit of fixed predictions, and it leaves the published estimand and stored results unchanged.

## Why it was added

A change in pooled concordance is one net number. It mixes pairs scored by the same model with pairs scored by different fold models, and it does not show how many orderings a strategy improved or worsened. The audit addresses both points.

| Standard practice | What this audit does instead | Cost |
| --- | --- | --- |
| Pooled concordance ranks patients across fold models. Pooling cross-validation rounds is a known source of bias for AUC. | Uses only pairs scored by the same fitted model, so an offset added to one fold model has no effect. | Drops about four fifths of the pairs and changes the estimand. |
| Leave-pair-out cross-validation also compares patients scored in the same round, but refits a model for each held-out pair. | Reuses the saved five-fold predictions and refits nothing. | Folds are fixed, so the interval omits refitting uncertainty. |
| Reclassification measures count favorable and unfavorable movement in predicted risk. | Counts favorable and unfavorable movement in pair order. No risk category is needed, and gain minus loss equals the concordance change exactly. | Says nothing about absolute risk. See `docs/RISK_AUDIT.md`. |

These are known principles applied to a comparison of gene-selection procedures. No new estimator is claimed. Sources are listed in `docs/REVIEW_SOURCE_VERIFICATION.md`.

## Running it

Run these commands from the repository root. They need Python 3.10 or later and no packages. The audit takes about ten seconds, and the unit tests take a few more.

```
python analysis/within_fold.py
python -m unittest discover -s analysis/tests
python verify.py
```

`python verify.py` runs the same unit tests, regenerates this table in an isolated copy and compares it with the committed file (see `docs/VERIFY.md`).

The script reads `results/tables/nested_benchmark_predictions.csv` and writes `results/tables/within_fold.csv`, which has one row per strategy and no patient rows. The bootstrap uses 1000 draws and seed 20260778, which is the pipeline seed 20260725 plus a stage offset of 53. Windows runs under Python 3.10, 3.11, 3.12.7, and 3.14 reproduced the file byte for byte.

## Definition

A pair is comparable when both patients share a repeat and fold and the earlier patient died. At equal times a death counts as earlier than a censored patient, and two deaths do not form a pair. This follows the rule of `survival::concordance`, which the published benchmark uses.

A pair earns credit 1 when the patient who died earlier has the higher linear predictor, 0.5 when the scores are exactly equal and 0 otherwise. Each strategy is compared with clinical on identical pairs.

| Column | Meaning |
| --- | --- |
| `comparable_pairs` | Pairs summed over folds and repeats. A patient pair can recur in several repeats. |
| `corrections`, `harms` | Pairs moving from wrong to right, and from right to wrong. |
| `ties_resolved_correctly`, `errors_softened_to_ties` | Half-credit gains that involve a tie. |
| `ties_resolved_wrongly`, `correct_softened_to_ties` | Half-credit losses that involve a tie. |
| `clinical_tied_pairs`, `strategy_tied_pairs` | Comparable pairs with equal scores under each model. |
| `gain`, `loss` | Credit gained and lost per comparable pair, averaged over repeats. |
| `delta_c` | `gain` minus `loss`, the change in within-fold concordance. |

Folds are weighted by their comparable pairs, and repeats are weighted equally. Interval columns are the 2.5 and 97.5 percentiles of the bootstrap draws, computed with inclusive interpolation (`statistics.quantiles(..., n=40, method="inclusive")`). Each bootstrap draw resamples patients once and applies the same patient weights to every repeat, fold and strategy, which preserves the pairing. A pair is weighted by the product of its two patients' weights.

The loader stops if a strategy differs from clinical in patients or splits, if outcomes conflict, if repeats cover different patients, if a patient is scored twice, if a time or score is not finite, or if a time is negative.

## Results

There are 517 patients, 10 repeats and 107851 comparable pairs, which is 20% of the 543400 pairs used by the pooled metric. No comparable pair has tied scores in the current predictions, so all tie columns are zero. The pooled column is `mean_delta_c` from `nested_benchmark_summary.csv`.

| Strategy | Pooled change | Within-fold change | 95% interval | Corrections | Harms |
| --- | --- | --- | --- | --- | --- |
| `hydra` | 0.0047 | 0.0076 | -0.0066 to 0.0212 | 6316 | 5502 |
| `survival_only` | -0.0010 | -0.0001 | -0.0152 to 0.0136 | 6804 | 6816 |
| `de_only` | -0.0014 | -0.0020 | -0.0123 to 0.0083 | 3741 | 3955 |
| `ridge_eligible` | 0.0257 | 0.0259 | 0.0103 to 0.0409 | 6914 | 4120 |
| `matched_control` | 0.0018 | 0.0005 | -0.0020 to 0.0032 | 1364 | 1308 |

`gain` plus `loss` is the share of comparable pairs a strategy reordered, because no scores are tied. The shares are 11.0% for HYDRA, 12.6% for survival only, 7.1% for DE only, 10.2% for ridge and 2.5% for the matched control. Survival-only selection moved the most pairs with almost no net change, which a concordance difference alone would not show.

The ridge gain also appears among pairs scored by the same fitted model, so it does not depend on ranking patients across fold models. The within-fold figure is not a corrected pooled estimate: keeping only same-fold pairs also changes which pairs count, so a difference between the two columns cannot be attributed to offsets between fold models. The other four intervals include zero. HYDRA corrects more pairs than it harms, but the interval leaves the direction of its change unresolved.

## Checks

The unit tests in `analysis/tests/test_within_fold.py` cover hand-counted pairs, every type of change, patient weighting, inclusive percentiles, seeding and rejected inputs, including negative times. They write nothing to `results/`.

- **Agreement with the R benchmark.** `analysis/tests/test_benchmark_agreement.py` treats each repeat as a single fold with `within_fold.repeat_delta_c` and requires every `delta_c` in `nested_benchmark_repeat_metrics.csv` to match within 1e-12, for every repeat and strategy. It also passes the actual predictions through `risk_audit.verify_reference`, which requires the stored `brier3`, `clinical_brier3` and `delta_brier3` to agree within 1e-12. Both tests read the stored files and fail if a repeat-strategy pair is missing on either side. Changed or missing reference rows are rejected on temporary copies.
- **Offsets between fold models.** `test_fold_offsets_and_seed` adds fixed constants to the scores of each fold on a synthetic cohort. The within-fold table is identical, while the pooled difference from `repeat_delta_c` changes. This shows by construction that the pooled metric depends on offsets, and does not estimate their size in the fitted models.

## Limitations

- The intervals hold the fitted models, selected genes and splits fixed. They omit the uncertainty from refitting and reselecting genes.
- The intervals are pointwise across five strategies, with no multiplicity correction. They are not significance tests.
- Repeats reuse the same patients, so pair counts are not independent observations.
- Dropping cross-fold pairs changes the estimand as well as removing offsets. A difference from the pooled value cannot be attributed to offsets alone.
- Pairs use observed follow-up without censoring weights, so the result depends on the censoring pattern in this cohort.
- Concordance measures ranking only. It says nothing about calibration, absolute risk or clinical benefit, and no external cohort is used here.
