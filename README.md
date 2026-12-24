# HYDRA-ccRCC

![HYDRA evidence overview](paper/figures/hydra_evidence_overview.svg)

The overview is the author-supplied SVG. The paper uses a PDF conversion of this same artwork.

> **Research use only. Not for clinical use.** Nothing in this repository is a validated clinical tool, diagnostic or prognostic test. No result here should inform patient care, treatment decisions or clinical risk estimates, and no clinical decision or patient benefit was evaluated.

HYDRA is a computational-genomics evidence-hardening study. It asks which tumor-normal transcriptomic associations in clear cell renal cell carcinoma retain prognostic support under expression replication, clinical adjustment, held-out evaluation, and tissue-composition checks. It contributes a reproducible workflow and evidence audit, not a new statistical algorithm or a validated clinical panel.

The discovery funnel is 8,534 -> 3,323 -> 1,186 -> 1,117 -> 538 -> 23 genes. External survival, coefficient uncertainty, prediction, purity, and cell-source analyses assess the shortlist; they are not further exclusion gates.

As deposited, survival direction agrees for 5/21 mapped genes in GSE29609 and 21/22 in E-MTAB-1980. Both cohorts were previously inspected. **The GSE29609 figures are superseded.** The Round 3 orientation check (below) found that GSE29609's deposited expression values are very probably sign-inverted, so its agreement count and every earlier GSE29609 survival and transfer number are kept only as a record of what was computed and have not been recomputed. The E-MTAB-1980 and TCGA-KIRC numbers are not affected. The selection-aware one-gene procedure changes pooled held-out concordance by 0.0047 in 517 patients, with a conditional patient-bootstrap 95% interval of -0.0079 to 0.0174, and fails the project's prediction criterion. These results do not establish clinical utility. Rounds 2, 3 and 4 add exploratory analyses, described below; they leave this prediction criterion and its failure unchanged.

## Cohort inspection status

Read this before interpreting any external result.

- **TCGA-KIRC** is the discovery and training cohort.
- **E-MTAB-1980 and GSE29609 were previously inspected** in earlier stages of this project (stages 13, 14, 24 and 46, and Round 2). Neither is an untouched validation cohort, and every analysis on them is exploratory.
- **Only CPTAC-3 and RECA-EU were not inspected before their analyses were locked.** Both have been inspected since, so any further analysis of them is exploratory.
- **CPTAC-3 clear cell RCC (GDC)** had not been inspected before the Round 3 specification was locked. Before the lock only aggregate GDC and PDC metadata were read (event counts and the marginal grade and T-category counts). No survival time, no expression value and no outcome-versus-score relation had been read, and the TCGA-trained model had been frozen and hashed earlier. It was evaluated once. It is an untouched-cohort evaluation within this repository, not independent clinical validation.
- **Dartmouth (GSE337928)** was not used in earlier stages, but its GEO header marginals (event, grade, stage and sex counts) were read before its specification was locked, and it departs from the locked contract in three documented ways. It is a transport probe, not an untouched validation.
- **RECA-EU (ICGC CAGEKID)** was added in Round 4. Its mapping and analysis contract was frozen before any vital status, survival time or follow-up value was read, and it was evaluated once. It may share patients with GSE40435, which entered the repository only as a tumor-versus-normal filter, and patient independence cannot be checked with open data.

## Quickstart

Offline verification needs only Python 3.10 or newer and the standard library; the saved aggregate tables and predictions are in the repository, so no raw data, R or network access is required:

```powershell
git clone https://github.com/ArjunCodess/HYDRA-ccRCC.git
cd HYDRA-ccRCC
python verify.py
```

`python verify.py` ends with `ok verify.py` and exits nonzero with a `FAIL` message otherwise. It checks the saved predictions against a pinned SHA-256, runs the Python unit tests (including the checks of the saved Round 3 and Round 4 tables), and regenerates the Python audit tables twice each, comparing them with the saved copies (see [verification](docs/VERIFY.md)).

Full regeneration is a Windows PowerShell workflow and needs more:

- R 4.6.1 with the packages in [environment/package_versions.csv](environment/package_versions.csv) (`.\run_pipeline.ps1` installs them unless `-SkipInstall` is given), and Python 3.10 or newer.
- For a pinned environment, `renv.lock` (R), `requirements-lock.txt` (Python, with hashes) and `Rscript environment/r4/restore.R` restore the recorded versions; see [the environment notes](docs/R4_ENVIRONMENT.md). No Dockerfile or other container files are provided, by choice. The restore was checked on one Windows machine and has not been run on Linux.
- The cohort inputs under `data/`, which are not tracked. Stages 01 and 02 download them, and `-ForceDownload` refreshes them as a new retrieval. Several gigabytes of free disk space are needed. The Round 3 external route downloads further public inputs into the ignored `tmp/r3-external/`.
- Chrome or Edge for the overview SVG export, and MiKTeX (`pdflatex` and `bibtex`) for the paper.

| Goal | Command |
| --- | --- |
| Verify the saved results offline | `python verify.py` |
| Standard pipeline (cached Round 2 and Round 3 aggregates reused) | `.\run_pipeline.ps1 -SkipInstall` |
| Prediction audits from the saved predictions | `python analysis/within_fold.py`, `python analysis/risk_audit.py --reference results/tables/nested_benchmark_repeat_metrics.csv`, `python analysis/paired_figure.py` |
| Round 2 refit, transfer, cached curves | `-R2Refit`, `-R2Transfer`, `-R2Cached` (see Round 2 commands) |
| Round 3 refit, external check, baselines | `-R3FullRefit`, `-R3External`, `-R3Baselines` (see Round 3 commands) |
| Round 4 analyses | `-R4Refit`, `-R4Reordering`, `-R4Nulls`, `-R4Metrics`, `-R4Endpoints`, `-R4External`, `-R4Inference` (see Round 4 commands) |
| Rebuild the paper | `.\build_paper.ps1` (`-Target chil2027`, `workshop` or `all` for the blinded conference versions; `chil2027-camera` and `workshop-camera` write untracked copies with the author name), then refresh the provenance records in the order given under Regeneration |
| Regenerate this README from the saved tables | `Rscript analysis/30_update_readme.R` |

## Manuscript and evidence

- Submission versions: [double-blind CHIL 2027 paper](paper/chil2027.pdf) in the official PMLR/JMLR template and [blinded 4-page version](paper/workshop.pdf), not in a venue template, with [submission notes](docs/SUBMISSION_NOTES.md), a [TRIPOD+AI self-assessment](docs/TRIPOD_AI_CHECKLIST.md) and [artifact statements](docs/ARTIFACT_STATEMENTS.md). `analysis/paper_final.py` writes their extra macros, tables and blinded inputs; `Rscript analysis/blind_figures.R` redraws the four figures that name the procedure. `python tools/make_anonymous_export.py` writes the anonymised code supplement outside the repository.
- [Revised manuscript](paper/main.pdf) and [LaTeX source](paper/main.tex), with procedural details and complete tables in [the supplement](paper/supplement.tex).
- [Candidate ledger](results/tables/candidate_ledger.csv) contains one row per mapped gene and cohort/model evidence; [the schema](docs/CANDIDATE_LEDGER_SCHEMA.md) explains missing assessments and diagnostic branches.
- [Review response matrix](docs/ICBINB_REVIEW_RESPONSE_MATRIX.md) connects the revision to the supplied review summary.
- Round 2 methods, results and limits: [reduced refit](docs/R2_REFIT.md), [score transfer](docs/R2_TRANSFER.md), [decision curves](docs/R2_DECISION_CURVE.md), and the [plan with its status](docs/IMPROVEMENT_PLAN_R2.md). Generated paper pieces are `paper/r2_macros.tex`, `paper/r2_results.tex` and `paper/r2_curve_figure.tex`.
- Round 3 methods, results and limits: [selection-aware refit](docs/R3_FULL_REFIT.md), [external cohorts and orientation](docs/R3_EXTERNAL.md), [stage and grade baselines](docs/R3_BASELINES.md), the [red-team review](docs/R3_REDTEAM.md) that prompted them, and the [bibliography verification](docs/BIB_VERIFICATION.md).
- Round 4 methods, results and limits: [refit and selection stability](docs/R4_REFIT.md), [patient-pair ranking changes](docs/R4_REORDERING.md), [random-gene and matched nulls](docs/R4_NULLS.md), [censoring, discrimination and calibration](docs/R4_METRICS.md), [M0 disease and other endpoints](docs/R4_ENDPOINTS.md), [external evidence and precision](docs/R4_EXTERNAL.md), [multiplicity audit](docs/R4_INFERENCE.md), [environment](docs/R4_ENVIRONMENT.md), [artifact hygiene](docs/R4_ARTIFACTS.md), and the [frozen specification](docs/R4_SPEC.md) with its dated amendments.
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

Run `python verify.py` for [offline verification](docs/VERIFY.md) with Python 3.10 or newer. It checks the saved predictions against a pinned SHA-256, reports source hashes, runs syntax checks and the Python unit tests, and compares two isolated regenerations of each audit table, now including the Round 2 decision-curve table, with the saved copy. The tests use hand-checked synthetic data and also check the saved results. They recompute the per-repeat concordance changes and Brier metrics from the predictions, recompute the Brier interval bounds from the saved patient-bootstrap draws, and regenerate the supplementary comparison in a temporary directory to compare it with the saved copy. They also check the saved Round 3 tables: pinned headers and digests, a scan for patient identifiers, the refit estimators recomputed from the saved draws, the paired concordance differences and the orientation decision rule recomputed from the saved tables, and the baseline summaries recomputed from the per-repeat metrics. [CI](.github/workflows/verify.yml) runs the same command on Ubuntu 24.04 and Windows Server 2025 for every push and pull request, asserting Python 3.12.7. A second workflow, [r-tests.yml](.github/workflows/r-tests.yml), restores the locked R test packages and runs the R tests that need no raw data on the same two systems. The `verify` and `r-tests` workflows passed on Ubuntu 24.04 and Windows Server 2025 at commit `0397b06`; later edits are covered by the CI run of their own commit (see Actions). `verify.py` itself runs no R and uses the saved predictions without fitting the R models or fetching cohort data.

**Portability.** An earlier hosted run failed when `verify.py` compared a regenerated `risk_audit.csv` with the committed table. The first differing column was not recorded, so the following repairs target suspected platform-dependent floating-point rounding and serialization and are not a confirmed root-cause fix. The risk audit now squares residuals by multiplication and writes its three Brier columns to 14 decimal places, keeping the strict 1e-12 reference check against the stored benchmark metrics. `.gitattributes` fixes LF endings for maintained text files and marks binaries. The run manifest uses contract `artifact-bytes-v1`: text paths hash with only CRLF converted to LF, and every other path hashes its exact bytes. `Rscript analysis/12_validate_outputs.R --manifest-only` checks that manifest without raw inputs. These steps support byte-level traceability across checkouts, not scientific validity.

## Round 2 exploratory analyses

Three analyses were designed after the Round 1 results were known. They add no selection gate. They do not change the HYDRA selection rule, the nested benchmark or the acceptance criterion, which the one-gene procedure still fails. They support research use only and make no clinical recommendation: no threshold, intervention, treatment decision or patient benefit is evaluated or implied.

- **A. Reduced TCGA refit with out-of-bag scoring.** Raw STAR counts were converted to log2(1 + CPM). A clinical Cox model (age, sex, stage, grade) and the same model plus ridge-penalized expression (up to 500 genes chosen by training-set variance, a fixed grid of 12 penalties) were refitted on each of 250 patient bootstraps of the 517 complete-case patients and scored on the patients each draw left out. 249 of 250 draws were valid. Ridge minus clinical Harrell C averaged +0.0166 (median +0.0172; 2.5th to 97.5th percentile -0.0127 to +0.0410) and was above zero in 222 draws. The three-year Brier difference averaged +0.00017 (median -0.00297; percentiles -0.0150 to +0.0298), with ridge scoring worse in 92 draws, so these refits give no sign that expression improves absolute three-year risk. The percentile ranges describe sensitivity to refitting and out-of-bag composition (each draw trains on about 63% of the distinct patients). They are not confidence intervals. This is a separate reduced model, **not a refit of HYDRA** or of the benchmark's ridge arm, and it does not test the HYDRA selection rule. 1 of 250 planned draws failed and was kept without redrawing (draw 109: "level_without_death in the inner fit holding out fold 2: stage=Stage II (19 distinct patients)"). The largest penalty on the grid was chosen in 78 of 249 valid draws, so the grid's upper edge was often binding. Specification version 1 was fixed before any comparative result was read, and its two independent full runs produced byte-identical tables. After those results were reviewed, version 1.1 added an explicit check, not pre-specified, that fails a draw by name when a training set has a clinical level with no death, where version 1 relied on the solver failing. The saved tables come from a full version 1.1 rerun that refitted all 250 draws from the same seed: the summary table and all 249 valid rows were byte-identical to version 1, and only the stated reason for draw 109 changed. Each percentile rests on a few draws, and the lower concordance tail is sparse, so the limit carries Monte Carlo error.
- **B. Score transfer to two external cohorts.** A separate TCGA-trained clinical-plus-rank-expression ridge score (up to 200 features, percentile ranks within a shared universe of 16,180 symbols, age, collapsed grade and T category as clinical terms) was frozen and hashed before any target outcome was joined, then applied to deposited survival fields. TCGA training used 520 patients (171 deaths). This differs from the 517 patients in A because B needs grade and T category and A uses the stage-31 complete-case rules for age, sex, stage and grade. In E-MTAB-1980 (99 patients, 23 deaths) concordance was 0.7656 for the clinical model and 0.8005 with the score, a paired change of +0.0349 (95% bootstrap percentile interval -0.0060 to +0.0773, which includes zero). The deposited observation period is in months, and its time origin and the identity of its endpoint are unverified. In GSE29609 (39 patients, 17 deaths) the as-deposited paired change was -0.1670 (-0.2713 to -0.0791). **Superseded by Round 3-B:** the orientation check below finds that this cohort's deposited sign is very probably inverted, so this value and its earlier reading as an assay-mismatch stress test are withdrawn. Its time unit and origin are also unverified. Both cohorts are small and were inspected in earlier stages, the intervals condition on the locked TCGA fits and are unadjusted for multiplicity, and exact accession overlap across cohorts was zero, which does not prove patient independence. This is not an external validation, and absolute-risk transfer was not attempted.
- **C. Decision curves on the saved three-year risks.** Net benefit at day 1,095 was computed for the six benchmark strategies plus treat-all and treat-none at six thresholds fixed in advance (0.05 to 0.30), with censoring weights shared across strategies and a paired patient bootstrap (1,000 draws, seed 2026122103). No model was refit, and the thresholds are illustrative analytic scenarios, not recommended cutoffs. Of the 30 strategy-by-threshold contrasts against clinical, 4 have 95% intervals that exclude zero, at 0.05 (HYDRA, ridge, survival-only) and at 0.15 (ridge), with no multiplicity adjustment. At 0.05 the clinical rule already flags 97.5% of patients, close to treat-all, so those contrasts say little about discrimination. The largest contrast was +0.0120 (ridge at 0.15). Treat-all is below clinical at every threshold in point estimate. The intervals condition on the saved predictions and omit refitting and split uncertainty, and the saved risks underestimate three-year mortality in the highest clinical-risk third (see the absolute-risk audit above). A cap of 10 on the censoring weights left every point estimate unchanged. The data are one cohort and one horizon.

**Strength of evidence.** All three analyses reuse TCGA-KIRC, two previously inspected external cohorts, or predictions saved from Round 1. They are hypothesis-generating. Ridge ranks patients better than the clinical model in most refits and in the E-MTAB-1980 point estimate, but the refit percentile range and the E-MTAB interval include zero, the GSE29609 as-deposited result is superseded by Round 3-B and supports no reading either way, the refits show no improvement in absolute risk, and the net-benefit contrasts are small with most intervals including zero. The one-gene criterion still fails, and HYDRA's within-fold change remains unresolved. None of these analyses replaces the benchmark, tests the full selection procedure under refitting, or establishes transportability or clinical utility.

**Future work (as stated after Round 2; Round 3 below partly addresses the first and third items).** A full selection-aware HYDRA refit with calibrated uncertainty, held-out institutions or plates, an untouched external cohort with independently verified patient identity and endpoint, absolute-risk transport with independent recalibration fitted inside each training set, and prospective evaluation of any intervention. These need further compute or data and are outside this work.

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

## Round 3 exploratory analyses

Round 3 followed a red-team review of the revised paper ([review](docs/R3_REDTEAM.md)). The analyses are post hoc relative to Rounds 1 and 2: TCGA-KIRC, E-MTAB-1980 and GSE29609 had already been inspected, and nothing here is confirmatory. Each specification was written before its full run, and each document records what had been seen first. A bootstrap pilot of the baselines package showed its comparative metrics before the full runs, so that specification was frozen before the full runs and not before every number was seen. The external package's orientation rule was written after the reviewer's survival-direction counts were known, and uses none of them. The refit's version 1.1 changed one runtime-fault rule before any comparative metric was read. Specifications, seeds and every caveat are in the [refit](docs/R3_FULL_REFIT.md), [external](docs/R3_EXTERNAL.md) and [baselines](docs/R3_BASELINES.md) documents. All three leave the HYDRA selection rule, the nested benchmark and the acceptance criterion unchanged, add no selection gate, make no clinical recommendation and support research use only.

- **A. Selection-aware bootstrap refit of HYDRA.** The tumor-versus-normal differential expression, replication filter, survival gates, evidence-score selection and ridge tuning were rerun on each of 60 patient bootstraps of the 517 complete-case TCGA-KIRC patients and once on the full cohort; every fit was valid. The preregistered primary estimate, the Harrell optimism-corrected concordance difference (HYDRA minus clinical), is +0.0119 (95% location-shifted bootstrap interval -0.0010 to +0.0337, which includes zero). The .632+ estimate is +0.0081 (-0.0049 to +0.0298) and the mean out-of-bag difference is +0.0011, with HYDRA ahead out of bag in 31 of 60 draws. The estimators disagree, and the preregistered one is the most favorable to HYDRA. None of the three corrected estimates pairs a point estimate of at least 0.01 with an interval above zero. The selected gene was unstable: 28 different genes in 60 draws, the most frequent in 10. Ridge on the same in-resample reproducible genes had a Harrell-corrected concordance difference of +0.0401 (+0.0130 to +0.0670) and was ahead out of bag in 58 of 60 draws. Its three-year Brier difference was -0.0126 (-0.0290 to -0.0018) by the Harrell estimator and -0.0100 (-0.0264 to +0.0008) by .632+. The intervals come from 60 draws, rest on tail percentiles that carry Monte Carlo error, and the location-shifted construction can undercover. The Round 4 extension of this refit supersedes these estimates (see Round 4). They condition on the fixed GEO tables and cover no other cohort, institution or platform.
- **B1. Untouched-cohort evaluation and harmonization.** The Round 2 locked score, frozen and hashed before any CPTAC-3 data were obtained, was evaluated once, as specified beforehand, in CPTAC-3 clear cell RCC from the GDC (171 patients, 30 deaths after the exclusions in the [flow table](results/tables/r3_external_cptac3_flow.csv); zero patient overlap with TCGA-KIRC). Clinical concordance was 0.6899 and 0.7382 with the expression score, a paired change of +0.0483 (95% bootstrap percentile interval +0.0064 to +0.0886, which excludes zero). The two secondary harmonization checks gave the same point estimate (intervals +0.0037 to +0.0917 and +0.0122 to +0.0866). This is an untouched-cohort evaluation within this repository, not independent clinical validation: it has few events, its follow-up fields are GDC fields not verified against source protocols, two GDC workflow versions are mixed, and the case mix is a proteogenomic series. A second public cohort (Dartmouth, GSE337928) records no T category and covers only part of the model's gene universe, so it was scored under documented departures from the locked contract. With T omitted the paired change was +0.0552 (-0.0147 to +0.1324; 111 patients, 43 events), and with AJCC stage III/IV as a stand-in for T it was +0.0319 (-0.0179 to +0.0832; 102 patients, 39 events). Both intervals include zero, and these are transport probes, not validations. Cohort-level within-gene rank alignment (H1) and z-scoring (H2) were specified beforehand and evaluated in full. They moved the panel features onto the locked scale (mean absolute panel-feature mean 0.915 in GSE29609 before and 0.0015 after H1, in units of the locked SD) but did not improve transfer over the sign-corrected rank score, and left E-MTAB-1980 essentially unchanged (+0.0361 under H1 against +0.0349 under the reproduced Round 2 score). Harmonized scores depend on the other patients in a cohort and cannot be computed for a single patient. The panel's co-expression structure agreed less well with TCGA-KIRC in GSE29609 (0.59) than in E-MTAB-1980 (0.85) or CPTAC-3 (0.91). All 14 evaluated outcome cells are reported; Round 3 adjusted none of them for multiplicity (Round 4 does so retrospectively). A search of GEO, BioStudies, cBioPortal, GDC, PDC and ICGC logged 69 candidates ([log](results/tables/r3_external_search_log.csv)).
- **B2. GSE29609 orientation (supersedes the earlier GSE29609 results).** A red-team review suspected that GSE29609's expression values are sign-inverted. A rule written before any GSE29609 survival evaluation in this package used the sample record, the raw Agilent files, and expression-versus-grade and expression-versus-T associations against two references. It read no survival field. The deposited sample record describes the values as tumor over pooled reference, and the raw-file reference-channel test was inconclusive. The genome-wide association of expression with grade in GSE29609 correlates -0.504 with E-MTAB-1980 and -0.549 with TCGA-KIRC, against +0.627 between those two references, and the median grade correlation of the pre-registered proliferation markers is -0.597 in GSE29609 against +0.332 in E-MTAB-1980 and +0.238 in TCGA-KIRC. The rule therefore decided, on that one line of evidence, that the deposited sign is inverted. The deposit and the data conflict and the cause could not be determined here, so the orientation is **inferred from data and not confirmed by the data submitters**. As deposited, the locked score's paired change was -0.1670 (-0.2713 to -0.0791). With the inferred sign it is +0.0550 (-0.0323 to +0.1409) with the unharmonized score and +0.0356 (-0.0443 to +0.1120) under the pre-registered primary harmonization. Every sign-corrected interval includes zero, with 17 deaths, so GSE29609 supports neither a gain nor a loss. **The earlier GSE29609 numbers are superseded:** the Round 2 transfer change, the survival-direction agreement counts, the hazard ratios and opposite-direction statements from stages 13, 24 and 46, and the GSE29609 rows of the candidate ledger were computed on the deposited sign and have not been recomputed. The E-MTAB-1980 and TCGA-KIRC results are not affected.
- **C. Established-score and stage/grade baselines.** On the same patients, folds and endpoint as the stage-31 benchmark, pooled Harrell C was 0.7196 for AJCC stage alone, 0.7239 for stage and grade, and 0.7436 for age, sex, stage and grade. SSIGN, Leibovich 2003 score, and UISS could not be computed because tumor size, necrosis and performance status are absent from the TCGA-KIRC files, and the two models fitted on the components that do exist are not those scores. Adding ridge-penalized expression (the Round 2 reduced pipeline) to the same covariates changed concordance by +0.0355 over stage alone (+0.0157 to +0.0542), +0.0272 over stage and grade (+0.0089 to +0.0468) and +0.0123 over age, sex, stage and grade (-0.0030 to +0.0294) (95% patient-bootstrap intervals conditional on the out-of-fold predictions; over age, sex, stage and grade the interval includes zero). Across the 6 covariate sets the concordance interval excludes zero for 3, and the three-year Brier interval includes zero for 6. The stored stage-31 HYDRA arm minus the age, sex, stage and grade model was +0.0047 (-0.0069 to +0.0191).

**Strength of evidence, Round 3.** The refit gives no HYDRA estimate that combines a worthwhile point estimate with an interval above zero, while ridge on the same genes improves concordance under every estimator. In the untouched CPTAC-3 cohort the locked score's interval excludes zero, but it rests on few events, one comparison and a case mix that is not unbiased, and the intervals for E-MTAB-1980, Dartmouth and the sign-corrected GSE29609 include zero. The orientation finding removes GSE29609 as evidence in either direction until its sign is confirmed with the data submitters. Expression adds less concordance over stronger clinical baselines than over weaker ones. All intervals are conditional on what each document states, none of the intervals is adjusted for multiplicity, and nothing here establishes transportability or clinical utility.

### Round 3 commands and workflow flags

Set `LC_ALL=C`, and run only one count-heavy R process at a time. Downloads, per-patient scores, count matrices and per-draw records go under ignored `tmp/r3-*` directories, and the committed tables hold aggregate rows only. Seeds are 2026122201 (refit and orientation bootstrap), 2026122102 (external bootstraps) and 20260756 (baseline bootstrap). The external route needs the locked Round 2 model that `-R2Transfer` writes to `tmp/r2-transfer/locked_model.rds`.

```powershell
$env:LC_ALL = 'C'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
Rscript analysis/tests/r3_full_refit_test.R
Rscript analysis/r3_full_refit.R --draws 5 --workers 3 --output-dir tmp/r3-full-refit/pilot
Rscript analysis/r3_full_refit.R --workers 2
Rscript analysis/tests/test_r3_baselines.R
Rscript analysis/r3_baselines.R --workers 2
python -I analysis/r3_external_download_cptac3.py
python -I analysis/r3_external_download_dartmouth.py
python -I analysis/r3_external_gse29609_channels.py
Rscript analysis/tests/test_r3_external.R
Rscript analysis/r3_external_orientation.R
Rscript analysis/r3_external_run.R
```

A refit run of fewer than the planned draws must use `--output-dir` and writes only a status table. The three routes are opt-in pipeline stages:

| Command | Runs |
| --- | --- |
| `.\run_pipeline.ps1 -SkipInstall -R3FullRefit` | Adds `tests/r3_full_refit_test.R` and `r3_full_refit.R` (two workers), the selection-aware bootstrap refit. |
| `.\run_pipeline.ps1 -SkipInstall -R3Baselines` | Adds `tests/test_r3_baselines.R` and `r3_baselines.R`, the stage and grade baselines with and without expression. |
| `.\run_pipeline.ps1 -SkipInstall -R2Transfer -R3External` | Adds the CPTAC-3, Dartmouth and raw GSE29609 downloads (isolated Python), `tests/test_r3_external.R`, the orientation check and the external evaluation. `-R2Transfer` can be omitted if `tmp/r2-transfer/locked_model.rds` exists. |
| `.\run_pipeline.ps1 -R2Cached` | Rejects `-R3FullRefit`, `-R3External`, `-R3Baselines` and the Round 4 switches, as well as the Round 2 flags. |

`analysis/r3_external_search.py` is a dated network snapshot of the cohort search and belongs to no route. A default run reuses the saved `results/tables/r3_*.csv` tables and runs `python analysis/paper_round3.py`, which writes `paper/r3_*.tex` and `results/tables/gse29609_orientation_views.csv` from them. `-StartAt` works in every route. After any of them, refresh the provenance records in the order given under Regeneration.

## Round 4 exploratory analyses

Round 4 adds the analyses in the [frozen specification](docs/R4_SPEC.md): a longer refit, matched and random-gene nulls, censoring-aware metrics, M0 and alternative endpoints, patient-pair ranking changes, external precision with one more cohort, and a multiplicity audit. Each package's open parameters are recorded as dated amendments. **All of it is exploratory**, because the existing results had been inspected. It leaves the HYDRA selection rule and the failed prediction criterion unchanged, gives no clinical recommendation and supports research use only.

- **Selection-aware refit, 500 draws** (supersedes the 60-draw Round 3 refit). The Harrell optimism-corrected concordance difference against the clinical model is +0.0107 (-0.0025 to +0.0360) for HYDRA, which includes zero, and +0.0379 (+0.0104 to +0.0805) for ridge; .632+ gives +0.0076 (-0.0055 to +0.0329) and +0.0322 (+0.0047 to +0.0748). The first 61 draws and 20 rerun draws reproduced row by row. Selection was unstable: 77 different genes were chosen, and the full-cohort choice, CYFIP2, in 17.4% of draws.
- **Null comparisons.** In E-MTAB-1980 the 22-gene list is supported more often than uniformly drawn gene lists (6 of 6 primary comparisons with unadjusted p < 0.05), but **not more often than lists matched on TCGA expression and survival strength** (0 of 18 below 0.05 across both pools and all three cohort orientations). The random-panel result is also null on the primary metric: ridge on the eligible panel gained +0.0257 in concordance over the clinical model, against a mean of +0.0253 for random panels of the same size, with 23 of 100 random panels at least as good (plus-one p 0.238). Secondary Brier and within-fold results favor the eligible panel by little.
- **Censoring-aware metrics** (saved predictions). For HYDRA, 11 of 11 Uno C and AUC differences against clinical have intervals that include zero. At three years Uno C changes by -0.0030 (-0.0179 to +0.0124) for HYDRA and +0.0203 (+0.0043 to +0.0370) for ridge. Every TCGA calibration slope point estimate is below 1 (0.71 to 0.87).
- **M0 disease and other endpoints.** In 411 documented M0 patients (104 deaths), refitted ridge minus refitted clinical concordance is +0.0400 (+0.0149 to +0.0640) and HYDRA minus clinical +0.0112 (-0.0120 to +0.0343). The disease-specific and progression-free ridge refits are suppressed, because 8 of 50 DSS folds and 1 of 50 PFI folds failed.
- **Patient-pair ranking changes.** Of 54,340 comparable pairs, under the 80% rule HYDRA has 236 pairs (0.43%) corrected and 79 (0.15%) harmed consistently; ridge has 781 pairs (1.44%) corrected and 359 (0.66%) harmed. Recurrence shows that a change is tied to the two patients, not that it is right, and the permutation reference is descriptive.
- **External evidence.** In RECA-EU (90 patients, 29 deaths) the locked score's concordance change is +0.0142 (-0.0441 to +0.0790), which includes zero. The CPTAC-3 change of +0.0483 has a 10,000-draw interval of +0.0065 to +0.0894. In a scenario simulation at that cohort size, the interval excluded zero with probability 0.16 for a true gain of 0.025 and 0.51 for 0.05. This is a design analysis under stated assumptions, not a power statement about the observed estimate.
- **Multiplicity audit.** 242 contrasts were tested in 15 Holm families: 68 have unadjusted p < 0.05 and 23 remain below 0.05 after adjustment. In the 14 external transfer contrasts, 6 are nominally significant and 1 survives. The CPTAC-3 primary contrast has Holm p 0.22. 0 of 12 refit contrasts survive. A further 84 Round 3 baseline contrasts have intervals but no test.

**Multiplicity caveat.** The audit is retrospective: families were defined after the estimates were known, and adjustment is within a family only, so the error rate across families and across rounds is not controlled. Surviving adjustment does not make a result confirmatory, and the intervals quoted above are unadjusted. Tests hold fitted models fixed except the refit contrasts.

### Round 4 commands and workflow flags

Each route is opt-in and runs the package's `test.R` and `run.R` with a C locale and single-threaded BLAS; a default run reuses the saved `results/tables/r4_*.csv` tables. Run times are approximate, from the machine used here.

| Switch (after `.\run_pipeline.ps1 -SkipInstall`) | Needs | Approximate time |
| --- | --- | --- |
| `-R4Refit` | the Round 3 refit records (`-R3FullRefit`) | 26 h with two workers, including interruptions; resumable |
| `-R4Reordering` | the `-R4Refit` outputs | 13 min |
| `-R4Nulls` | the stored benchmark and cohort inputs | about 6.5 h wall with the two-worker `analysis/r4/nulls/launch.ps1`; this route fits in one process, about 16 CPU-hours |
| `-R4Metrics` | Round 3 score files (`-R3External`) | 4 min |
| `-R4Endpoints` | the stored benchmark; network access once | 3.5 h with two workers; resumable |
| `-R4External` | `-R2Transfer` and `-R3External` outputs; network access once | 1 h |
| `-R4Inference` | `-R3External`, `-R4Nulls` and `-R4Endpoints` outputs; run last | 2 min |

`-ListSteps` prints the stages a set of switches would run, after the input checks, and runs nothing. `-R2Cached` rejects every Round 4 switch. When `analysis/paper_round4.py` is present the pipeline runs it after `paper_round3.py`.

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

The Round 2 flags (`-R2Refit`, `-R2Transfer`, `-R2Cached`) and Round 3 flags (`-R3FullRefit`, `-R3External`, `-R3Baselines`) and the Round 4 flags are described in the Round 2, Round 3 and Round 4 sections above. Stage 41 checks the manuscript's claim links, citations, and counts, and updates the command table in the validation record. Stage 42 rebuilds the artifact inventory, stage 18 hashes the final files, and stage 12 checks those hashes. The [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) explains why the inventory and manifest come last. These checks establish traceability, not scientific or clinical validity.

The pipeline validates cached public input hashes before analysis. Primary and benchmark checkpoints are reused only when recorded source/input signatures match. The normalization audit preserved original outputs, reproduced all original primary predictions before correcting test transforms, and required fresh benchmark fits. Stage 44's historical migration does not authorize reuse across this preprocessing change. `-ForceDownload` refreshes inputs and is a new retrieval, not reproduction from the saved inputs. Leave several gigabytes of free disk space for atomic DESeq2 cache writes and Windows paging.

Full regeneration requires local cohort inputs. The [source provenance table](results/tables/source_provenance.csv) lists public dataset locations, and the [artifact source map](docs/REVIEW_ARTIFACT_SOURCES.md) identifies the inputs each stage needs. The Python audits use the saved benchmark prediction CSV and write aggregate outputs.

After a failed stage has been repaired and successfully rerun, `-StartAt analysis/11_hardening_outputs.R` can resume from that named stage; prior outputs must already be validated. [Validation record](docs/REVIEW_VALIDATION.md) distinguishes failures, retries, and cache checks from scientific results.

Stage 33 can reuse a complete permutation result only when source, inputs, first-repeat caches, R/package versions, and resampling count match its recorded signature. Cached resampling results are identified in the execution log.

The submitted commit is `1f345735013853f3a3c09a088475fc177329369f`, preserved under `icbinb-bio-2026-submitted`. The revision branch is `icbinb-review-improvements`. AI assisted this development draft; author verification is required before submission. No clinical decision or patient benefit was evaluated.

## License

The code and the aggregate tables in this repository are released under the [MIT License](LICENSE). The cohort data the analyses read are public datasets under their own terms (see the [source provenance table](results/tables/source_provenance.csv)); they are not redistributed here. The license covers the software, not any claim about clinical use, which is not supported.

## Citation

If you use this software or its derived results, please cite it with the metadata in [CITATION.cff](CITATION.cff); GitHub offers a ready-made citation from that file. The work is for research use only.
