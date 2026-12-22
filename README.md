# HYDRA-ccRCC

![HYDRA evidence overview](paper/figures/hydra_evidence_overview.svg)

The overview is the author-supplied SVG. The paper uses a PDF conversion of this same artwork.

HYDRA is a computational-genomics evidence-hardening study. It asks which tumor-normal transcriptomic associations in clear cell renal cell carcinoma retain prognostic support under expression replication, clinical adjustment, held-out evaluation, and tissue-composition checks. It contributes a reproducible workflow and evidence audit, not a new statistical algorithm or a validated clinical panel.

The discovery funnel is 8,534 -> 3,323 -> 1,186 -> 1,117 -> 538 -> 23 genes. External survival, coefficient uncertainty, prediction, purity, and cell-source analyses assess the shortlist; they are not further exclusion gates.

Survival direction agrees for 5/21 mapped genes in GSE29609 and 21/22 in E-MTAB-1980. Both cohorts were previously inspected. The selection-aware one-gene procedure changes pooled held-out concordance by 0.0047 in 517 patients, with a conditional patient-bootstrap 95% interval of -0.0079 to 0.0174, and fails the project's prediction criterion. These results do not establish clinical utility. Round 2 adds three exploratory analyses, described below; they leave this prediction criterion and its failure unchanged.

## Manuscript and evidence

- [Revised manuscript](paper/main.pdf) and [LaTeX source](paper/main.tex), with procedural details and complete tables in [the supplement](paper/supplement.tex).
- [Candidate ledger](results/tables/candidate_ledger.csv) contains one row per mapped gene and cohort/model evidence; [the schema](docs/CANDIDATE_LEDGER_SCHEMA.md) explains missing assessments and diagnostic branches.
- [Review response matrix](docs/ICBINB_REVIEW_RESPONSE_MATRIX.md) connects the revision to the supplied review summary.
- Round 2 methods, results and limits: [reduced refit](docs/R2_REFIT.md), [score transfer](docs/R2_TRANSFER.md), [decision curves](docs/R2_DECISION_CURVE.md), and the [plan with its status](docs/IMPROVEMENT_PLAN_R2.md). Generated paper pieces are `paper/r2_macros.tex`, `paper/r2_results.tex` and `paper/r2_curve_figure.tex`.
- [Validation record](docs/REVIEW_VALIDATION.md) and [command log](results/tables/revision_command_log.csv) report execution status; the [artifact inventory](results/tables/review_artifact_sources.csv) links every maintained output to its source and producer.
- [Overview figure edit guide](docs/HYDRA_OVERVIEW_FIGURE_EDIT_GUIDE.md) records the author-maintained SVG and its scripted PDF export.
- [Protocol](protocol.md), [input hashes](results/tables/input_manifest.csv), and [package versions](environment/package_versions.csv) specify reproduction. Original cached-input retrieval dates are unknown.

## Exploratory prediction audits

Standard reporting gives one net concordance change and one Brier change per strategy. The pooled concordance also ranks patients scored by different fold models. Two paired audits of the saved predictions show what those net numbers can hide: how many pair orderings each strategy corrects and harms when the same fitted model scores both patients, and how far predicted risk is from observed risk within clinical-risk groups. Same-round comparison, reclassification, and censoring-weighted Brier scores are established ideas. Their joint use on identical patients, folds, and pairs is the contribution here, not a new estimator.

Findings from the current tables:

- HYDRA made 6,316 corrections and 5,502 harms, a change of +0.0076 (95% interval -0.0066 to +0.0212) among 107,851 same-model pairs summed over 10 repeats. The interval includes zero.
- Ridge made 6,914 corrections and 4,120 harms, a change of +0.0259 (95% interval +0.0103 to +0.0409). Its gain does not depend on comparing patients across fold models, but it has not been tested externally.
- Survival-only selection reordered 12.6% of the pairs, with 6,804 corrections and 6,816 harms, a change of -0.0001 (95% interval -0.0152 to +0.0136).
- In the highest third of clinical predicted risk, mean predicted three-year risk minus the Kaplan-Meier estimate was -3.00 percentage points for clinical, -3.65 for HYDRA, and -1.33 for ridge.

Both audits were specified after the benchmark results were known. They reuse one cohort, omit refitting uncertainty, and support research use only.

The [within-fold ranking audit](docs/WITHIN_FOLD.md) compares clinical with HYDRA, DE only, survival only, matched control, and ridge on the same comparable pairs scored by the same fitted model. It separates corrected and harmed pairs and accounts for ties. The paired patient bootstrap uses 1,000 draws with seed 20260778, sharing the patient weights across repeats and strategies. The pointwise intervals are conditional on the fitted models, selected genes, and splits.

The [three-year absolute-risk audit](docs/RISK_AUDIT.md) compares mean predicted risk with Kaplan-Meier event risk and reports paired IPCW Brier differences overall and within clinical-risk groups. It reports censoring support and sensitivity to weight caps. These descriptive comparisons use fixed predictions and add no selection gates. They address ranking and absolute risk in the observed cohort. Generalization and clinical benefit require separate evaluation.

The pipeline runs these commands after the nested benchmark and generates the [supplementary comparison](paper/paired_audit.tex) and the [numbers quoted in the paper](paper/paired_macros.tex). Run them directly from the repository root to use the saved predictions:

```powershell
python analysis/within_fold.py
python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv
python analysis/paired_figure.py
```

The `--reference` option stops the risk audit before it writes a table if the uncapped overall Brier scores differ from the stored benchmark repeat metrics.

Run `python verify.py` for [offline verification](docs/VERIFY.md) with Python 3.10 or newer. It checks the saved predictions against a pinned SHA-256, reports source hashes, runs syntax checks and the Python unit tests, and compares two isolated regenerations of each audit table, now including the Round 2 decision-curve table, with the saved copy. The tests use hand-checked synthetic data and also check the saved results. They recompute the per-repeat concordance changes and Brier metrics from the predictions, recompute the Brier interval bounds from the saved patient-bootstrap draws, and regenerate the supplementary comparison in a temporary directory to compare it with the saved copy. [CI](.github/workflows/verify.yml) runs the same command on Ubuntu 24.04 and Windows Server 2025 for every push and pull request, asserting Python 3.12.7. Hosted results for the Round 2 commit are pending, so the portability repairs below are unconfirmed on GitHub until that matrix passes. The R tests run in the pipeline and are not part of CI. This check uses the saved predictions without fitting the R models or fetching cohort data.

**Portability.** An earlier hosted run failed when `verify.py` compared a regenerated `risk_audit.csv` with the committed table. The first differing column was not recorded, so the following repairs target suspected platform-dependent floating-point rounding and serialization and are not a confirmed root-cause fix. The risk audit now squares residuals by multiplication and writes its three Brier columns to 14 decimal places, keeping the strict 1e-12 reference check against the stored benchmark metrics. `.gitattributes` fixes LF endings for maintained text files and marks binaries. The run manifest uses contract `artifact-bytes-v1`: text paths hash with only CRLF converted to LF, and every other path hashes its exact bytes. `Rscript analysis/12_validate_outputs.R --manifest-only` checks that manifest without raw inputs. These steps support byte-level traceability across checkouts, not scientific validity.

## Round 2 exploratory analyses

Three analyses were designed after the Round 1 results were known. They add no selection gate. They do not change the HYDRA selection rule, the nested benchmark or the acceptance criterion, which the one-gene procedure still fails. They support research use only and make no clinical recommendation: no threshold, intervention, treatment decision or patient benefit is evaluated or implied.

- **A. Reduced TCGA refit with out-of-bag scoring.** Raw STAR counts were converted to log2(1 + CPM). A clinical Cox model (age, sex, stage, grade) and the same model plus ridge-penalized expression (up to 500 genes chosen by training-set variance, a fixed grid of 12 penalties) were refitted on each of 250 patient bootstraps of the 517 complete-case patients and scored on the patients each draw left out. 249 of 250 draws were valid. Ridge minus clinical Harrell C averaged +0.0166 (median +0.0172; 2.5th to 97.5th percentile -0.0127 to +0.0410) and was above zero in 222 draws. The three-year Brier difference averaged +0.00017 (median -0.00297; percentiles -0.0150 to +0.0298), with ridge scoring worse in 92 draws, so these refits give no sign that expression improves absolute three-year risk. The percentile ranges describe sensitivity to refitting and out-of-bag composition (each draw trains on about 63% of the distinct patients). They are not confidence intervals. This is a separate reduced model, **not a refit of HYDRA** or of the benchmark's ridge arm, and it does not test the HYDRA selection rule. 1 of 250 planned draws failed and was kept without redrawing (draw 109: "level_without_death in the inner fit holding out fold 2: stage=Stage II (19 distinct patients)"). The largest penalty on the grid was chosen in 78 of 249 valid draws, so the grid's upper edge was often binding. Specification version 1 was fixed before any comparative result was read, and its two independent full runs produced byte-identical tables. After those results were reviewed, version 1.1 added an explicit check, not pre-specified, that fails a draw by name when a training set has a clinical level with no death, where version 1 relied on the solver failing. The saved tables come from a full version 1.1 rerun that refitted all 250 draws from the same seed: the summary table and all 249 valid rows were byte-identical to version 1, and only the stated reason for draw 109 changed. Each percentile rests on a few draws, and the lower concordance tail is sparse, so the limit carries Monte Carlo error.
- **B. Score transfer to two external cohorts.** A separate TCGA-trained clinical-plus-rank-expression ridge score (up to 200 features, percentile ranks within a shared universe of 16,180 symbols, age, collapsed grade and T category as clinical terms) was frozen and hashed before any target outcome was joined, then applied to deposited survival fields. TCGA training used 520 patients (171 deaths). This differs from the 517 patients in A because B needs grade and T category and A uses the stage-31 complete-case rules for age, sex, stage and grade. In E-MTAB-1980 (99 patients, 23 deaths) concordance was 0.7656 for the clinical model and 0.8005 with the score, a paired change of +0.0349 (95% bootstrap percentile interval -0.0060 to +0.0773, which includes zero). The deposited observation period is in months, and its time origin and the identity of its endpoint are unverified. In GSE29609 (39 patients, 17 deaths) the paired change was -0.1670 (-0.2713 to -0.0791), but this cohort is solely an assay-mismatch stress test: its two-channel values are relative to a pooled tumor reference and rank differently from raw counts, so the decrease does not show that the expression predictors failed biologically. Its time unit and origin are also unverified. Both cohorts are small and were inspected in earlier stages, the intervals condition on the locked TCGA fits and are unadjusted for multiplicity, and exact accession overlap across cohorts was zero, which does not prove patient independence. This is not an external validation, and absolute-risk transfer was not attempted.
- **C. Decision curves on the saved three-year risks.** Net benefit at day 1,095 was computed for the six benchmark strategies plus treat-all and treat-none at six thresholds fixed in advance (0.05 to 0.30), with censoring weights shared across strategies and a paired patient bootstrap (1,000 draws, seed 2026122103). No model was refit, and the thresholds are illustrative analytic scenarios, not recommended cutoffs. Of the 30 strategy-by-threshold contrasts against clinical, 4 have 95% intervals that exclude zero, at 0.05 (HYDRA, ridge, survival-only) and at 0.15 (ridge), with no multiplicity adjustment. At 0.05 the clinical rule already flags 97.5% of patients, close to treat-all, so those contrasts say little about discrimination. The largest contrast was +0.0120 (ridge at 0.15). Treat-all is below clinical at every threshold in point estimate. The intervals condition on the saved predictions and omit refitting and split uncertainty, and the saved risks underestimate three-year mortality in the highest clinical-risk third (see the absolute-risk audit above). A cap of 10 on the censoring weights left every point estimate unchanged. The data are one cohort and one horizon.

**Strength of evidence.** All three analyses reuse TCGA-KIRC, two previously inspected external cohorts, or predictions saved from Round 1. They are hypothesis-generating. Ridge ranks patients better than the clinical model in most refits and in the E-MTAB-1980 point estimate, but the refit percentile range and the E-MTAB interval include zero, the GSE29609 stress test is negative, the refits show no improvement in absolute risk, and the net-benefit contrasts are small with most intervals including zero. The one-gene criterion still fails, and HYDRA's within-fold change remains unresolved. None of these analyses replaces the benchmark, tests the full selection procedure under refitting, or establishes transportability or clinical utility.

**Future work.** A full selection-aware HYDRA refit with calibrated uncertainty, held-out institutions or plates, an untouched external cohort with independently verified patient identity and endpoint, absolute-risk transport with independent recalibration fitted inside each training set, and prospective evaluation of any intervention. These need further compute or data and are outside this work.

### Round 2 commands and workflow flags

Set `LC_ALL=C`. Stages 53 and 54 read the verified local TCGA counts and cohort files in place and use R 4.6.1, so run only one count-heavy R process at a time. Scratch data and per-draw checkpoints go under ignored `tmp/r2-*` directories, and the committed tables hold aggregate rows only. Seeds are 2026122101 (refit), 2026122102 (transfer) and 2026122103 (decision curve).

```powershell
$env:LC_ALL = 'C'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
Rscript analysis/tests/test_r2_refit.R
Rscript analysis/53_r2_refit.R --draws 10 --output-dir tmp/r2-refit/pilot
Rscript analysis/53_r2_refit.R
Rscript analysis/tests/test_r2_transfer.R
Rscript analysis/54_r2_transfer.R --smoke
Rscript analysis/54_r2_transfer.R
python analysis/r2_decision_curve.py
python analysis/r2_curve_figure.py
python analysis/r2_paper.py
```

A run of fewer than 100 draws must use `--output-dir`, so a pilot cannot overwrite the results tables. The full refit and transfer are opt-in pipeline stages:

| Command | Runs |
| --- | --- |
| `.\run_pipeline.ps1 -SkipInstall` | The standard pipeline. Round 2 contributes only the cached steps `r2_decision_curve.py`, `r2_curve_figure.py` and `r2_paper.py`, which reuse the saved refit and transfer tables. |
| `.\run_pipeline.ps1 -SkipInstall -R2Refit` | Adds `tests/test_r2_refit.R` and `53_r2_refit.R`, which refit the 250 bootstrap models from raw counts. |
| `.\run_pipeline.ps1 -SkipInstall -R2Transfer` | Adds `tests/test_r2_transfer.R` and `54_r2_transfer.R`, which refit the TCGA score and re-score both cohorts. |
| `.\run_pipeline.ps1 -R2Cached` | Only the three cached steps above, with no R, cohort inputs or provenance refresh. It rejects `-ForceDownload`, `-R2Refit` and `-R2Transfer`. |

`-StartAt` resumes from a named step in any of these routes. After any of them, refresh the provenance records in the order given under Regeneration. `python analysis/r2_paper.py` writes `paper/r2_macros.tex` and `paper/r2_results.tex` from the saved aggregate tables, and `python analysis/r2_curve_figure.py` writes `paper/r2_curve_figure.tex`. Stage 53 reuses a saved per-draw record only when its specification, inputs, sources, package versions and cohort digest match. Stage 54 refits from the cached inputs on every run.

## Regeneration

From the repository root, using R 4.6.1, the locked local R library, Python, Chrome/Edge for SVG export, and MiKTeX:

```powershell
.\run_pipeline.ps1 -SkipInstall
.\build_paper.ps1
```

The build rewrites the PDF and appends to the command log, so the pipeline's provenance records are stale afterwards. Refresh them in this order, using the R 4.6.1 `Rscript`:

```powershell
python analysis/41_review_claim_audit.py
python analysis/42_review_artifact_manifest.py
Rscript analysis/18_write_manifest.R
Rscript analysis/12_validate_outputs.R
```

The R2 flags (`-R2Refit`, `-R2Transfer`, `-R2Cached`) are described in the Round 2 section above. Stage 41 checks the manuscript's claim links, citations, and counts, and updates the command table in the validation record. Stage 42 rebuilds the artifact inventory, stage 18 hashes the final files, and stage 12 checks those hashes. The [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) explains why the inventory and manifest come last. These checks establish traceability, not scientific or clinical validity.

The pipeline validates cached public input hashes before analysis. Primary and benchmark checkpoints are reused only when recorded source/input signatures match. The normalization audit preserved original outputs, reproduced all original primary predictions before correcting test transforms, and required fresh benchmark fits. Stage 44's historical migration does not authorize reuse across this preprocessing change. `-ForceDownload` refreshes inputs and is a new retrieval, not reproduction from the saved inputs. Leave several gigabytes of free disk space for atomic DESeq2 cache writes and Windows paging.

Full regeneration requires local cohort inputs. The [source provenance table](results/tables/source_provenance.csv) lists public dataset locations, and the [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) identifies the inputs each stage needs. The Python audits use the saved benchmark prediction CSV and write aggregate outputs.

After a failed stage has been repaired and successfully rerun, `-StartAt analysis/11_hardening_outputs.R` can resume from that named stage; prior outputs must already be validated. [Validation record](docs/REVIEW_VALIDATION.md) distinguishes failures, retries, and cache checks from scientific results.

Stage 33 can reuse a complete permutation result only when source, inputs, first-repeat caches, R/package versions, and resampling count match its recorded signature. Cached resampling results are identified in the execution log.

The submitted commit is `1f345735013853f3a3c09a088475fc177329369f`, preserved under `icbinb-bio-2026-submitted`. The revision branch is `icbinb-review-improvements`. AI assisted this development draft; author verification is required before submission. No clinical decision or patient benefit was evaluated.
