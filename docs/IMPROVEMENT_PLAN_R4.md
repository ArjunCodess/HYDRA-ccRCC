# Round 4 — How specific, stable and transferable is the signal?

Round 4 should establish whether HYDRA captures more prognostic information than comparable gene sets, whether the same patients benefit across independent refits, and how much uncertainty remains in external transfer. Keep the original prediction criterion and its failure unchanged. Every new scientific analysis is exploratory, since the existing results have already been inspected.

## Execution contract

Freeze the Round 4 specification, estimands, seeds and exclusions before computing new comparative results. Preserve all Round 1–3 outputs. Use separate entry points and scratch directories, with existing analysis functions treated as read-only dependencies.

Each package below owns `analysis/r4/<id>/`, `analysis/tests/r4_<id>.*`, `results/tables/r4_<id>_*.csv`, `results/figures/r4_<id>_*`, `docs/R4_<ID>.md` and `tmp/r4/<id>/`, plus any explicitly listed exceptions. Each scientific package supplies `run.R` and `test.R`, records input hashes, software versions, seeds, elapsed time, exclusions and failures, and writes aggregate results only to tracked paths. Verification commands run from the repository root.

Runtime estimates assume this Windows machine, CPU execution and no concurrent memory-intensive jobs. Benchmark the first few iterations before scheduling long runs.

## Scientific work packages

**WP1 — Random-gene and matched-null comparisons (`nulls`, exploratory, 1–5 hours)**

Determine whether the 22-gene shortlist performs unusually well compared with other plausible selections. The existing matched-control benchmark and funnel comparisons answer narrower questions.

- Generate 10,000 equal-sized lists without replacement within each draw from the reproducible-DEG pool and the globally survival-FDR-significant pool. Add matched draws controlling for TCGA expression abundance, variability, absolute survival statistic and external mapping availability. Use quantile strata, document sparse-stratum relaxation and report balance.
- Precompute external gene associations once using the existing cohort-specific models. Compare direction concordance, nominal same-direction support and within-list BH support in E-MTAB-1980 and both GSE29609 orientations. Preserve each observed list's mapped denominator.
- Add a predictive comparator using 100 random panels per outer fold, matched to the eligible ridge panel's size, drawn from training-only count-QC genes. Reuse the ridge tuning grid and inner folds. Include all-QC ridge once per outer fold. Pilot five panels first and cap the random-panel run at 24 CPU-hours, reporting the completed balanced draw count.
- Report empirical reference distributions, Monte Carlo uncertainty and plus-one tail probabilities. These are conditional gene-set comparisons, with residual gene correlation and selection bias explicitly acknowledged.

Accept when observed statistics reproduce existing results where applicable, no external outcomes influence matching, and training-only selection passes a leakage fixture.

Verify with `Rscript analysis/r4/nulls/test.R` and `Rscript analysis/r4/nulls/run.R`.

**WP2 — Censoring, discrimination and calibration (`metrics`, exploratory, 20–90 minutes)**

Extend the saved 517-patient benchmark and recover locked external scores through the Round 3 loaders. Existing calibration slopes and grouped risk audits provide regression checks.

- Calculate Uno’s truncated C and cumulative/dynamic IPCW AUC at one, three and five years where supported. Estimate censoring separately within evaluation cohorts, report risk sets and effective weights, and suppress horizons with censor survival below 0.10, fewer than 10 events or fewer than 10 controls.
- For TCGA, calculate metrics per repeat and pair patient resampling across strategies and repeats. Include within-fold concordance sensitivity. Use 2,000 bootstrap draws and label uncertainty conditional on saved fits.
- Reproduce existing Cox calibration slopes, add bootstrap intervals and three-year smooth IPCW calibration curves using a three-degree-of-freedom spline on the complementary log-log risk scale. Show observed risk distributions and restrict curves to supported predictions.
- External linear predictors support relative-risk slopes. Absolute calibration requires a transferable training baseline hazard and compatible time origin. Mark it unavailable wherever those conditions fail.

Accept when synthetic censoring and tie fixtures agree with an established R implementation, existing slopes reproduce, and unsupported horizons remain visibly unavailable.

Verify with `Rscript analysis/r4/metrics/test.R` and `Rscript analysis/r4/metrics/run.R`.

**WP3 — M0 disease and alternative endpoints (`endpoints`, exploratory, 3–10 hours)**

Separate the contribution of metastatic status from the prognostic signal and test whether conclusions depend on overall survival.

- Restrict to explicitly documented pathologic M0 patients, excluding MX and missing values. Report the complete exclusion and event flow. Refit clinical, richer clinical, HYDRA and eligible ridge models using repeated five-fold cross-validation, stratified by event and stage, with selection and tuning inside training folds. Remove the constant M term.
- Retrieve and checksum the published [TCGA Clinical Data Resource](https://pmc.ncbi.nlm.nih.gov/articles/PMC6066282/) supplementary endpoint table. It isn't cached locally. Join unique KIRC patient barcodes, reconcile OS discrepancies and document DSS and PFI definitions, missingness and endpoint-specific eligibility.
- Evaluate existing OS-trained out-of-fold scores against DSS and PFI first, then refit endpoint-specific models using the same nested design. Use cause-specific Cox analysis for DSS with competing deaths censored, and report cumulative incidence with competing mortality separately. Never infer cause of death from vital status alone.
- Suppress failed or unsupported fits with explicit reasons. If the curated download cannot be verified, complete M0 OS and publish a blocked endpoint audit.

Accept when no MX patient enters M0, endpoint joins are one-to-one, competing deaths are distinguishable, and every reported comparison uses identical eligible patients.

Verify with `Rscript analysis/r4/endpoints/test.R` and `Rscript analysis/r4/endpoints/run.R`.

**WP4 — Extended full refit and stability (`refit`, exploratory, approximately 21–25 hours)**

Extend Round 3 version 1.1 to 500 bootstrap draws on two workers. The measured 60-draw runtime was approximately 2.5 hours, with a median 277 seconds per fit. A complete independent 500-draw replication would cost roughly another day.

- Preserve the original RNG streams, DESeq2 safeguards, normalization, fixed external evidence, retry policy, statistical failures and 95% validity rule. Add keyed resume checkpoints and a separate output namespace.
- Reproduce the original 60-draw prefix before accepting the extension. Independently rerun 20 deterministically sampled draws, comparing selected genes, predictions and metrics.
- Report Harrell optimism correction, OOB, .632 and .632+ estimates, Monte Carlo standard errors and convergence at 60, 100, 250 and 500 draws. Keep OOB percentile ranges distinct from confidence intervals.
- Record selection frequencies, fallback frequency, inclusion probabilities, selection entropy and pairwise shortlist Jaccard overlap. Describe these as bootstrap stability diagnostics, without formal stability-selection error guarantees.
- Persist ignored, keyed OOB predictions for WP5 with draw ID, patient ID, selected gene and clinical/HYDRA/ridge linear predictors.

Accept when original-prefix numerical comparisons pass, interrupted runs resume identically and all failures remain accounted for.

Verify with `Rscript analysis/r4/refit/test.R` and `Rscript analysis/r4/refit/run.R --draws 500 --workers 2`.

**WP5 — New contribution: patient-level reproducibility of ranking changes (`reordering`, exploratory, 15–60 minutes after WP4)**

The existing within-fold audit establishes how often expression corrects or harms a ranking. Extend it to ask whether independent refits repeatedly correct the *same* patient pairs, even when HYDRA selects different genes.

For each survival-comparable pair, use only draws where both patients are OOB. Record clinical ordering, augmented ordering, corrections, harms and ties separately for HYDRA and ridge. Require at least 30 jointly OOB draws. Report the distribution of net correction probability, the fraction of consistently beneficial or harmful pairs using a prespecified 80% agreement threshold, and results stratified by same versus different selected gene across draws.

Summarize participation in corrections and harms per patient, then aggregate by stage and grade. Compare observed stability against permutations of draw-specific correction labels within clinical-margin strata. Treat this as a descriptive reference, since overlapping pairs and bootstrap fits are dependent. Publish an aggregate stability plot and no patient identifiers.

Accept when pair counts reconcile with independently recomputed OOB concordance, swapping model labels reverses net changes, and identical predictors yield zero change.

Verify with `Rscript analysis/r4/reordering/test.R` and `Rscript analysis/r4/reordering/run.R`.

**WP6 — External evidence, precision and orientation (`external`, exploratory, 1–3 hours)**

- Reconcile all 14 Round 3 transfer cells. Extend the existing two-orientation GSE29609 work to gene associations, funnel comparisons and direction counts. Report deposited and inverted results side by side. Never select orientation using survival performance. A sign reversal still leaves pooled-reference ratios unsuitable as abundance ranks.
- For CPTAC-3's 171 patients and 30 deaths, provide paired bootstrap precision and a scenario-based power analysis. Simulate correlated clinical and augmented scores with the observed score distribution and censoring pattern, calibrating scenarios to true ΔC values of 0, 0.01, 0.025 and 0.05. Use 2,000 simulated cohorts per scenario, report coverage and probability of excluding zero, and repeat at larger sample sizes. Label assumptions and avoid retrospective observed-power claims.
- Extend the existing accession search log using GEO, BioStudies, GDC and published cohort metadata. Require public expression, linked survival times and events, compatible covariates, primary ccRCC and a defensible independence check. Freeze any qualifying cohort's mapping and analysis contract before inspecting outcomes.

No additional untouched qualifying cohort is established by this review. Restricted-access cohorts, uncertain overlap and missing endpoints remain documented exclusions. A new validation run requires a separately locked specification.

Accept when Round 3 point estimates reproduce, simulation null behavior is documented, and every accession decision has a source and reason.

Verify with `Rscript analysis/r4/external/test.R` and `Rscript analysis/r4/external/run.R`.

**WP7 — Multiplicity and inference audit (`inference`, exploratory, 10–30 minutes)**

Create a machine-readable inventory of reported contrasts, including cohort, endpoint, model, variant, horizon, inspection history and uncertainty type. Preserve existing gene-level FDR families. Apply Holm adjustment within the 14 external transfer contrasts using paired, null-centered bootstrap tests, and separately within each new endpoint-by-model and null-comparison family. Report raw and adjusted values together. Keep descriptive diagnostics outside formal hypothesis families.

Accept when every reported inferential cell is accounted for, missing tests have reasons, and no retrospective adjustment is presented as restoring confirmatory status.

Verify with `Rscript analysis/r4/inference/test.R` and `Rscript analysis/r4/inference/run.R`.

## Engineering and publication

**WP8 — Reproducible environment and CI (`environment`, engineering, 2–5 hours)**

Additionally owns `renv.lock`, `renv/activate.R`, `.Rprofile`, `requirements-lock.txt`, `Dockerfile`, `.dockerignore`, `.github/workflows/r-tests.yml` and `environment/r4/`.

Pin R 4.6.1, compatible Bioconductor and exact package versions from the working installation, plus Python dependencies with hashes. Provide a CPU-only container and native Windows restoration instructions. Add synthetic R CI alongside the existing Python workflow, including the existing `R3_SKIP_LOCAL=1` route and all new synthetic tests. Keep raw-data runs opt-in.

Accept after a clean restore, synthetic R suite and Python verification. Record container validation as unavailable if Docker isn't installed.

Verify with `Rscript analysis/r4/environment/test.R`, `python verify.py` and `docker build -t hydra-r4 .` where supported.

**WP9 — Artifact hygiene and verification (`artifacts`, engineering, 1–3 hours)**

Additionally owns `.gitignore`, `verify.py`, `.github/workflows/verify.yml`, `analysis/tests/test_verify.py`, `analysis/42_review_artifact_manifest.py` and the existing tracked tables selected by its frozen migration inventory.

Inventory all eight current tracked blobs exceeding 5,000,000 bytes and all patient-level outputs regardless of size. Separate redistributable aggregate artifacts from patient-level files. Package permitted aggregates with SHA-256 manifests and retrieval instructions. Keep patient-level data local unless redistribution is explicitly authorized. Preserve compact fixtures and aggregate checks for offline CI.

Remove migrated files from the Git index only after validating restoration or regeneration. Preserve working copies, existing history and original hashes. Update verification to distinguish lightweight checkout, restored artifacts and full local reproduction. Add typed Python interfaces and tests for missing, corrupted and line-ending-normalized files.

Accept when a clean lightweight checkout verifies offline, restored outputs reproduce aggregate checks and no newly tracked patient-level table remains. Existing Git history will retain historical blobs.

Verify with `python -m unittest discover -s analysis/tests`, `python verify.py` and `git ls-tree -rl HEAD` after integration.

**WP10 — Manuscript and integration (`integration`, engineering/editorial, 3–6 hours)**

Additionally owns `README.md`, `protocol.md`, `run_pipeline.ps1`, `paper/`, `analysis/paper_round4.py`, `analysis/41_review_claim_audit.py`, `analysis/43_review_pdf_audit.py`, `docs/VERIFY.md` and regenerated global provenance manifests.

Freeze the specification first. Integrate aggregate results through generated macros, keeping the main paper near eight pages. Lead with the failed HYDRA criterion, ridge comparison and external precision. Use the new ranking-stability figure in the main text if interpretable. Move detailed nulls, endpoint flows, calibration, multiplicity and computational diagnostics to the supplement. Reconcile stale GSE29609 wording across the abstract, figures, README and historical results.

Explicitly distinguish the internally evaluated eligible ridge model from the locked external transfer model. Retain research-use-only language. Exact SSIGN or Leibovich scoring, prospective clinical utility, independently verified patient identity and reliable external absolute-risk calibration remain unavailable without additional fields or data.

Verify with `python verify.py`, `powershell -File build_paper.ps1`, the existing PDF audit and provenance stages 41, 42, 18 and 12 in order. Require generated-number consistency, readable figures and hosted CI evidence at the integration SHA.

## Scheduling and acceptance

Start WP8 and the specification freeze first. Run WP1–4 and WP6 independently, scheduling heavy R jobs sequentially. WP5 consumes WP4's ignored predictions, WP7 consumes completed aggregate tables, and WP9 migrates artifacts after scientific regression checks. WP10 integrates last.

Budget approximately three to five elapsed days on one machine, allowing for the extended bootstrap, random-panel pilot and recovery from Windows memory faults. If compute becomes limiting, preserve the 500-draw refit and reduce the balanced random-panel count as specified. A negative result, unstable selection or absence of another eligible cohort is an acceptable outcome when the evidence and limitations are fully reported.
