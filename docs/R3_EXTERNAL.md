# Round 3-B: untouched-cohort search and cross-platform harmonization

Research use only. Nothing here is a clinical claim.

Status: sections 1.1 to 1.7 are the pre-registration. They were written before any CPTAC-3 or Dartmouth expression value or outcome field was read by analysis code (only gene identifiers and sample column names of the Dartmouth matrix had been inspected), and before any GSE29609 survival evaluation in this package (sections 1.6 and 1.7 were added later the same day, after the CPTAC-3 search but before scoring and, for 1.7, at the lead's request). Results begin at section 2 and were written after the runs. Section 8 has the manuscript wording and section 9 the integration snippets.

## 1. Pre-registration (written 2026-12-22, before scoring)

### 1.1 What was already seen before this lock (disclosure)

- The repository's cohort ledger (`results/tables/cohort_dictionary.csv`, `source_provenance.csv`) lists TCGA-KIRC, GSE40435, GSE53757, GSE29609, E-MTAB-1980, TRACERx Renal and CheckMate 025 as used or inspected. CPTAC-3 is not mentioned anywhere in the repository (`grep -ril cptac analysis docs paper protocol.md results/tables` returned nothing at lock time).
- While scouting candidates I read GDC and PDC *metadata* for CPTAC-3 kidney cases. This included aggregate counts of GDC `vital_status` (33 "Dead" among the 219 clear cell cases, 37 among all 261 kidney cases) and the marginal distributions of grade and T category. I did not read any survival time, did not relate any outcome to any score, and no expression data had been downloaded. The event count is therefore known in advance; no outcome-versus-score information is.
- The TCGA model (below) was frozen and hashed in Round 2, before this work and before any CPTAC data existed locally.
- GSE29609 and E-MTAB-1980 outcomes were already inspected in HYDRA stages 13, 14, 24, 46 and Round 2. Harmonization on those two cohorts is therefore NOT untouched validation; it is a second exploratory look, and the number of variants is bounded below.

### 1.2 Locked TCGA model (unchanged from Round 2; no refit in Round 3-B)

| Item | Value |
| --- | --- |
| Model file | `tmp/r2-transfer/locked_model.rds` (private; ignored by git) |
| MD5 | `391e1186c0e5859d15d887bc22b40e87` (same as recorded in `docs/R2_TRANSFER.md` and `results/tables/r2_transfer_cohort_flow.csv`) |
| SHA-256 | `d271412ea18d4d9c408d1e459db2a9937ea21c41c56c63d2d313e1208fb5a074` |
| Git blob of `analysis/functions/r2_transfer.R` | `fb3acaedf51ee29381dd4c2e104597d57cf4b64b` |
| Git blob of `analysis/54_r2_transfer.R` | `d221b86f28c139f4e9a9db32d38eba8c1c904b3b` |
| Git blob of `analysis/tests/test_r2_transfer.R` | `f4759f1ca207b1dbdfcb775fa6e9bbd7c65f9fd4` |
| Repository HEAD at lock | `83d4f99e725772588f9b0935a17e01efd9a8a353` |
| Model content | 3 clinical terms (age in years, grade 3/4 vs 1/2, T3/T4 vs T1/T2), 200 percentile-rank features in a 16,180-symbol universe, ridge lambda 1.8738174228603839, Efron Cox, trained on 520 TCGA-KIRC patients (171 deaths) |
| Pre-label R2 score MD5 | GSE29609 `e61aa50e882cf47382d1cfd4797db4d9`, E-MTAB-1980 `2a3f0073f96426848ba1f42727a95671` |

The run script refuses to start unless the model MD5 equals the value above.

### 1.3 Untouched-cohort evaluation (CPTAC-3 clear cell RCC, GDC open access)

- **Cohort definition (fixed from public metadata, not from outcomes).** Cases whose GDC `submitter_id` appears in PDC study PDC000127 (CPTAC CCRCC Discovery, primary diagnosis "Renal cell carcinoma, NOS") or PDC000411 (CPTAC CCRCC Confirmatory), restricted to GDC project CPTAC-3 and primary site Kidney. Cases in the PDC non-ccRCC study PDC000464 are excluded. PDC rows with primary diagnosis "Not Reported" in PDC000127 (normal-only cases) are excluded. At lock time this gives 219 unique cases (110 + 110 with one case in both).
- **Expression.** GDC open-access "STAR - Counts" gene quantification files, `unstranded` column, `Primary Tumor` samples only. One sample per patient: largest total unstranded count, ties broken by lowest sample barcode. Each file is verified against the GDC-provided MD5.
- **Scoring.** The R2 scoring contract is reused unchanged: Ensembl IDs (version stripped) to symbols through the locked model's own TCGA mapping table, arithmetic mean over duplicated symbols, midrank percentile within the 16,180-symbol universe, features centred and scaled by the locked centres and SDs, linear predictors from the locked clinical and augmented coefficients. No target-cohort centring or recalibration. This is the pre-specified primary analysis for CPTAC-3 (variant H0).
- **Covariates.** Age = `age_at_diagnosis` (days) / 365.25. Grade high = G3/G4, low = G1/G2 (GX excluded). T high = T3/T4 (any suffix), low = T1/T2 (TX, T0 and missing excluded). Excluded rows are counted, not imputed.
- **Endpoint.** Overall survival: `days_to_death` if `vital_status` is Dead, otherwise `days_to_last_follow_up`; positive times only. Time in days, from the GDC index date (same convention as the TCGA clinical file).
- **Order of operations.** Expression is downloaded and scored; the score file is written and its MD5 recorded; only then are outcome fields joined. Outcome fields are fetched into a separate file by the download script and are not read by the scoring step until the score hash is written.
- **Metrics.** Same as Round 2: Harrell-type concordance via `survival::concordance` (higher score = earlier failure, half credit for ties) for the clinical-only linear predictor, the augmented linear predictor, and their difference, with 1,000 paired patient-bootstrap percentile intervals (seed 2026122102, as in Round 2). One evaluation. No success threshold is set; the interval is descriptive.
- **No rerun after seeing results.** If the run fails for a technical reason (not a result), the reason is logged and the identical spec is rerun. Any spec change would be reported as a new variant.

### 1.4 Harmonization for the two array cohorts (pre-specified; at most two variants)

Diagnosis from expression data and the platform descriptions only (no outcome was consulted to choose these): the Round 2 score ranks genes *within a sample*. TCGA counts rank genes by absolute abundance. GSE29609 values are log ratios against a pooled tumor reference (a per-gene constant), so the within-sample gene order mostly reflects each gene's deviation from the reference, not its abundance. Across patients, however, a log ratio against a constant reference is a monotone function of the gene's abundance, so the *within-gene, across-sample* ordering is preserved. E-MTAB-1980 is a single-channel log quantile-normalized array and has the same issue to a lesser degree (probe response differs from count abundance). Harmonization therefore moves from within-sample cross-gene ranks to within-gene cross-sample ranks and maps them onto the TCGA training feature scale.

Let `e[g, i]` be the cohort's collapsed expression for universe symbol `g` in sample `i` (same symbol mapping and arithmetic mean collapse as Round 2) for the 200 panel genes, `N` the number of cohort samples with a complete finite panel, and `Q_g` the empirical quantile function (R `quantile`, type 7) of the 520 TCGA training rank values of gene `g` (the quantity the model centres and scales).

- **H0, Round 2 baseline.** Unchanged within-sample rank features. Recomputed here and checked against the Round 2 table.
- **H1, primary harmonization.** Within-gene quantile alignment: `u[g, i] = (rank_i(e[g, i]) - 0.5) / N` (average ranks over the cohort), feature value `Q_g(u[g, i])`, then the locked centre and SD. Rank-based; assumes the cohort's marginal distribution of each panel gene is comparable to TCGA's.
- **H2, location-scale sensitivity.** Within-gene cohort z-score `(e[g, i] - mean_i e[g, i]) / sd_i e[g, i]` used directly as the standardized feature (the locked centre and SD are replaced by cohort ones). Not rank-based; Gaussian-calibrated.

H1 and H2 use cohort-level information, so a patient's score depends on the other patients in the same cohort. They cannot score one patient in isolation, which is a deployment limitation. They can absorb real biological differences in case mix (for example sex or stage mix) in the 200 panel genes, and the panel is dominated by sex-linked and tumor-biology genes (the first panel entries are RPS4Y1, XIST, DDX3Y). GSE29609 has no sex field, so this cannot be checked there.

Rules: H1 is the single primary harmonization; H2 is a pre-declared sensitivity; no other variant will be run. The number of variants evaluated against outcomes is reported as exactly 3 including the baseline (H0, H1, H2) on each array cohort. If H1 does not recover a positive augmented-versus-clinical change, no tuning follows; the paper wording in section 8 is used. Variant choice is justified only by expression-only diagnostics (feature mean and SD against the locked centre and scale, and agreement of the panel's correlation structure with TCGA), which are also reported.

CPTAC-3 additionally receives H1 and H2 under identical code as a secondary check that harmonization does not distort an assay-matched cohort. These are labelled secondary and do not replace the H0 primary result there.

### 1.5 Candidate search protocol

Sources searched on 2026-12-22 UTC: NCBI GEO (E-utilities `esearch`/`esummary` on `gds`, ccRCC/RCC/kidney terms combined with survival/prognosis/recurrence, then header inspection of series matrices), BioStudies/ArrayExpress (`renal cell carcinoma survival`), cBioPortal public API (all 556 studies filtered for kidney/renal/RCC, molecular profiles and clinical attributes read per study), GDC (project CPTAC-3 and the TCGA/other kidney projects), PDC GraphQL (CPTAC kidney studies), ICGC DCC. Accessions in this document are only those whose metadata was actually fetched; the log is `results/tables/r3_external_search_log.csv`, regenerated by `analysis/r3_external_search.py`.

Inclusion: human ccRCC tumors; tumor expression (any platform) with sample-level overall survival time and event; age, grade and T category (or enough to derive them); not used or inspected in this repository; open access; modest size; reproducible download.

### 1.6 Second untouched cohort: Dartmouth renal tumor bank (GSE337928), added before any outcome was used

Found during the search (section 1.5). GEO series GSE337928 (submitted 2026-07-08): "RNASeq profiling of 127 ccRCC tumors and 33 adjacent normal samples from Dartmouth Cancer Center Renal Tumor Bank", `GSE337928_DCC_gene_counts.csv.gz` (6,384,008 bytes at check time), sample characteristics with age, sex, grade 1-4, AJCC stage, `os days` and `vital status` (Censored/Event). Not used anywhere in this repository. What I read before locking: the GEO header for the 127 tumor samples, including the marginal counts (56 `Event`, 71 `Censored`; grade 1/2/3/4 = 5/48/34/24, NA 16; stage I-IV = 53/15/25/18, NA 16; 83 male, 44 female). I did not read any expression value or relate any outcome to a score.

- **T category is not recorded** (only AJCC stage), so the locked model cannot be applied as written. Two documented deviations, both fixed now:
  - **D1 (primary for this cohort): T term omitted.** Clinical arm = locked clinical coefficients for age and grade only. Augmented arm = locked augmented coefficients for age and grade plus the 200 rank features. The delta isolates the contribution of the rank features given age and grade. It is not the Round 2 contract.
  - **D2 (sensitivity): AJCC stage III/IV as a stand-in for T3/T4**, with the locked T coefficients. Stage mixes N and M and is not T, so D2 is a proxy and is labelled one.
- **D0, reduced gene universe (found by a coverage check on gene IDs only, before scoring).** The deposited count matrix has 24,525 genes (Ensembl IDs without version suffix, rounded non-integer expected counts, columns `DCC1`... for tumors and `DCC1N`... for normals). Through the locked TCGA mapping, 15,484 of the 16,180 universe symbols (95.7%) are present, and 190 of the 200 panel genes. The Round 2 contract requires the full universe, so it cannot hold. Fixed adaptation: percentile ranks are taken within the available symbols, (midrank - 0.5) / number available; the 10 missing panel genes get feature value 0 (locked centre, no contribution); a symbol with two Ensembl IDs uses the mean of the available ones. Pinned inputs (first retrieval 2026-12-22): `GSE337928_DCC_gene_counts.csv.gz` 6,384,008 bytes, SHA-256 `510d4400572dc7fd53e49361b4ac03cefa02f7d0b85b8536e622ca9f447f7cb7`; `GSE337928_series_matrix.txt.gz` 12,428 bytes, SHA-256 `755bce7c709081cec86941b27b7df0d6673b8a151db414c7983d2cfa6d21540b`.
- Consequently the Dartmouth analysis departs from the locked contract in three ways (T omitted or proxied, reduced universe, stranded ribo-depleted library on a different sequencer). It is a transport probe of the locked score under documented deviations, not an exact replication of Round 2, and its result must not be reported as a validation of the locked model.
- Event definition: the GEO field is `vital status` Event/Censored with `os days`; the series text does not define "Event" as death from any cause, so the OS interpretation is unverified and is reported as such.
- Only tumor samples (`ccRCC tumor DCC*`) are scored. Adjacent normals are ignored. Tumor and normal share a patient number (DCC1 and DCC1N); one tumor per patient, so no duplication.
- Counts: `GSE337928_DCC_gene_counts.csv.gz`, Nextflow pipeline (STAR alignment to GRCh38.p13, ribo-depleted stranded libraries on NovaSeq 6000). TCGA used unstranded STAR counts; strandedness and library prep differ and are not harmonized. The score is rank-based within sample, as in Round 2, with no recalibration.
- Same order of operations, metrics, seed and bootstrap as CPTAC-3 (section 1.3). Two evaluations for this cohort (D1, D2), both reported. Secondary H1/H2 harmonization is not applied (the assay matches TCGA closely enough for the locked score; the contract is unchanged).

### 1.7 GSE29609 orientation rule (added at the lead's request before any GSE29609 survival evaluation in this package)

A red-team review (R3, finding 0) reported that GSE29609 may be sign-inverted. The reviewer's evidence included survival-direction counts (5/21 versus 16/21 genes) and an expression-versus-grade comparison. Disclosure: I was told those numbers before writing this rule. They are survival-derived in part, so they play no role below; the rule relies on (i) the GEO sample record, (ii) a direct measurement from the raw Agilent files, and (iii) expression-versus-clinical-covariate associations against two independent references, none of which touches survival time or event. No survival field of GSE29609 is read by the orientation code.

Evidence lines, each computed from expression and non-survival covariates only:

- **O1, metadata.** The GSM sample record's `#VALUE` and `#INV_VALUE` definitions and channel labels.
- **O2, raw-file channel test.** For each GSE29609 sample, the Agilent Feature Extraction supplementary file gives `gProcessedSignal` (Cy3), `rProcessedSignal` (Cy5) and `LogRatio`. Verify the arithmetic: the correlation of the matrix `VALUE` with `LogRatio` (expected -1 if `VALUE = -LogRatio` as the record states). Then identify the pooled-reference channel as the one with lower median across-array per-probe variance of log2 processed signal (a constant pooled reference varies only technically; individual tumors vary biologically). Coding: s_O2 = +1 if the reference channel is Cy5 and `VALUE` is Cy3/Cy5 (tumor over reference, not inverted); s_O2 = -1 if the reference is Cy3 or `VALUE` is Cy5/Cy3 with a Cy5 tumor (inverted); s_O2 = 0 if the ratio of channel variances is within [0.8, 1.25].
- **O3, grade and T association.** For every universe symbol, Spearman correlation of collapsed expression with ordinal Fuhrman/ISUP grade and with ordinal T category, in GSE29609 (n 39), E-MTAB-1980 (n 99 profiled) and the 520 TCGA training patients (same collapse as Round 2). Compute the across-gene Spearman correlation of GSE29609's association vector with each reference, with 95% percentile intervals from 1,000 patient bootstrap draws of GSE29609 (seed 2026122201). Positive control: the E-MTAB-1980 versus TCGA agreement must exceed +0.20 or O3 is uninformative (s_O3 = 0). s_O3 = +1 if both grade intervals lie above +0.10 and both T-association point estimates are positive; s_O3 = -1 if both grade intervals lie below -0.10 and both T point estimates are negative; otherwise 0.
- **O4, marker panel (fixed list, not data-driven).** Median grade association of MKI67, TOP2A, CDK1, CCNB1, CCNB2, BUB1, AURKA, PLK1, MCM2, PCNA, CENPF, UBE2C (those present in the universe) in each cohort. In ccRCC these proliferation genes rise with grade; reported as supporting evidence only.

Decision rule: if s_O2 and s_O3 are both nonzero and equal, the orientation is that sign. If both are nonzero and disagree, the orientation is declared unresolved. If exactly one is nonzero, that sign is used and labelled single-line evidence. If both are zero the orientation is unresolved. When unresolved, both orientations are reported, no GSE29609 conclusion is drawn, and the cohort is excluded from claims. The chosen orientation `s` is applied as `e <- s * e` in a single loader before ranking; the decision is written to `results/tables/r3_external_orientation.csv` before the survival script runs.

GSE29609 evaluation grid (survival outcomes touched exactly once per cell): orientation {as deposited, corrected as decided} x variant {H0, H1, H2} = 6 evaluations (3 if the orientation is declared unresolved and treated only as-is plus flipped sensitivity, which makes 6 as well). Superseded numbers if an inversion is accepted are listed in section 6.

---

# Results (written after the runs; the sections above were fixed before them)

All numbers below come from the commands in section 7 and the CSV files named next to them. Seeds: bootstrap 2026122102 (same as Round 2, so the resampled patient indices pair across variants), orientation bootstrap 2026122201. Intervals are 95% percentile intervals from 1,000 paired patient-bootstrap draws, conditional on the locked TCGA fit, unadjusted for multiplicity. This package evaluated outcomes in 14 cells: 6 for GSE29609 (2 orientations x 3 variants), 3 for E-MTAB-1980, 3 for CPTAC-3 (1 primary, 2 secondary), 2 for Dartmouth. Nothing was tuned: every variant and every cell is reported.

## 2. Search for an untouched cohort (`results/tables/r3_external_search_log.csv`, regenerated by `analysis/r3_external_search.py` on 2026-12-22 UTC)

69 rows. The GEO screen (267 hits for the fixed query) was cut to 31 renal expression series with at least 40 samples, whose series-matrix headers were then read; cBioPortal's 556 studies were filtered to 21 kidney studies and their molecular profiles and clinical attributes read; BioStudies, GDC, PDC and ICGC were queried. Outcome of the screen:

| Decision | Count | Examples (reason, all fetched) |
| --- | ---: | --- |
| selected (primary, untouched) | 1 | CPTAC-3 clear cell RCC via GDC project CPTAC-3 and PDC studies PDC000127 and PDC000411 (219 cases) |
| selected (secondary, contract deviations) | 1 | GSE337928, Dartmouth Renal Tumor Bank, 127 ccRCC tumors |
| cBioPortal pointer to the selected CPTAC data | 1 | `rcc_cptac_gdc` (mRNA and OS, but no grade or T there, so GDC clinical is used) |
| rejected, already used in this repository | 14 | GSE29609, GSE40435, GSE53757, and the TCGA kidney studies on cBioPortal |
| rejected, not suitable | 52 | see the log, one reason per row |

Specific rejections that a reader might expect to be candidates:

- **GSE304059** (614 samples with age, grade, stage, `futime`, `fustat`): the series is a TCGA-KIRC re-deposit. Its design text reads "RNA-seq data from TCGA-KIRC; tumor (n=542) and normal (n=72)", and its grade, M, N and vital-status counts equal the repository's TCGA clinical table (G3 207, M1 79, MX 30, NX 280, 177 deaths). Using it would be circular.
- **GSE167093** (609 tumors; age, sex, stage, grade): no survival or follow-up field in the GEO record. **GSE73731** (265): no survival or age. **GSE3538** (177 cDNA arrays against a reference RNA): no clinical or survival field in GEO, and a reference-relative design. **GSE16449** (no clinical fields), **GSE254566** (endpoint is disease-free survival, no OS or covariates in GEO), **GSE22541** (disease-free interval of metastasis), **GSE40914/GSE40911** (22 tumor patients), **GSE105288** (mostly metastases): reasons in the log.
- **cBioPortal**: `ccrcc_irc_2014` (79), `ccrcc_utokyo_2013` (106) and `kirc_bgi` (98) have no mRNA profile; `ccrcc_sjuh_2023` (943) has no mRNA; `rcc_iatlas_immotion150_2018` has mRNA but no OS, grade or stage attribute in the open copy; `ccrcc_iatlas_choueiri_2016` has 16 patients.
- **ICGC RECA-EU**: the DCC projects API returned an HTML redirect, not data, on the check date, and the cBioPortal copy has no mRNA. Not reproducibly fetchable here.
- **IMmotion150/151 and JAVELIN Renal 101 raw data**: I did not find an open, reproducibly fetchable expression-plus-OS source for them and did not look up controlled-access accessions; they are metastatic, treated-trial cohorts, so they would not be a prognostic test of this locked score even if available.

Conclusion: a candidate that is open, expression-plus-OS-plus-grade-and-T, and unused in this repository exists (CPTAC-3), plus a second with documented deviations (Dartmouth). The statement "a truly untouched external validation is not possible here" is therefore false for CPTAC-3 and is not made. What remains true: CPTAC-3 has few events, short follow-up and a selected case mix, and its covariates and OS fields are GDC fields whose derivation I did not verify against the source protocols.

## 3. CPTAC-3 untouched evaluation (`r3_external_metrics.csv`, `r3_external_flow.csv`, `r3_external_cptac3_flow.csv`)

Flow: 219 cohort cases (PDC000127 plus PDC000411, one case in both) -> 286 GDC primary-tumor STAR-count files from 195 patients (24 cohort cases have no primary-tumor RNA-seq in GDC) -> 195 patients after the one-per-patient rule -> 178 with age, grade (G1-G4) and T category (17 excluded: GX, TX, T0 or missing) -> 171 with a positive follow-up time and a recorded vital status (7 excluded: GDC records a follow-up of 0 or a negative number of days). Zero overlap with TCGA patient identifiers. The files come from two GDC STAR workflow versions (two different `workflow_version` hashes among the 286 files); this is not harmonized and is a stated limitation. All 16,180 universe symbols mapped. Descriptives of the 171: median age 61.9 y; grade G1/G2/G3/G4 = 16/83/52/20; T1/T2/T3/T4 = 84/18/67/2; median follow-up (reverse Kaplan-Meier) 3.9 y; maximum observed time 1,952 days; 30 deaths.

| Evaluation | Clinical C | Augmented C | Delta C (95% interval) |
| --- | ---: | ---: | ---: |
| **H0 locked score, as written (primary, one evaluation)** | 0.6899 [0.5615, 0.7979] | 0.7382 [0.6133, 0.8420] | **+0.0483 [+0.0064, +0.0886]** |
| H1, secondary check | 0.6899 | 0.7382 [0.6133, 0.8394] | +0.0483 [+0.0037, +0.0917] |
| H2, secondary check | 0.6899 | 0.7382 [0.6208, 0.8369] | +0.0483 [+0.0122, +0.0866] |

3,044 comparable pairs, 171 patients, 30 deaths, 1,000 of 1,000 valid draws. The three variants share the point estimate to ten digits although their score vectors differ (Spearman of augmented scores 0.963 to 0.996 between variants); an independent pair count in Python reproduced the near-equality (H0 0.7385, H1 0.7382, H2 0.7385 under a different tied-time convention with 3,040 pairs), so the coincidence is real but fragile. Harmonization is neither needed nor harmful in this assay-matched cohort.

Reading: the locked score adds +0.048 concordance over the locked clinical model in a cohort never inspected in this repository, and the unadjusted interval excludes zero. It rests on 30 deaths, a mostly early-stage proteogenomic case mix with a moderate follow-up, GDC vital-status OS, and one comparison. The interval is conditional on the TCGA fit. It does not establish clinical utility or transportability to other settings, and the clinical comparator is a three-term TCGA-trained model, not a validated clinical risk score. The point estimate agrees in sign with E-MTAB-1980 (+0.035, interval includes zero).

## 4. Dartmouth (GSE337928), transport probe under deviations D0, D1, D2

127 tumors (111 with age and grade, 102 with age, grade and stage; 56 events before exclusions; count matrix with 24,525 gene rows, 15,484 of the 16,180 universe symbols and 190 of the 200 panel genes).

| Analysis | n / deaths | Clinical C | Augmented C | Delta C (95% interval) |
| --- | ---: | ---: | ---: | ---: |
| D1 age and grade only (T omitted), primary for this cohort | 111 / 43 | 0.6054 [0.5082, 0.6918] | 0.6606 [0.5604, 0.7434] | +0.0552 [-0.0147, +0.1324] |
| D2 AJCC stage III/IV as proxy for T | 102 / 39 | 0.6689 [0.5598, 0.7628] | 0.7008 [0.5890, 0.7912] | +0.0319 [-0.0179, +0.0832] |

Both intervals include zero. These are not exact replications of the locked contract and must not be described as validation of the locked model. The event definition in the deposit is unverified.

## 5. GSE29609 orientation (`r3_external_orientation.csv`, `r3_external_gse29609_channels.csv`)

The red-team concern is **supported by expression evidence and contradicted by the deposited text**, and the two are not reconciled:

- **O1, metadata.** GSM733579 states `#VALUE = -INV_VALUE: normalized Cy3/Cy5` and `#INV_VALUE = normalized log10 ratio Cy5/Cy3`; channel 1 is Cy3 (the tumor sample), channel 2 is Cy5 ("Total RNA from pooled tumor RNA samples"). As written, `VALUE` is log10(tumor / pooled reference), i.e. not inverted. This contradicts the premise that the matrix holds Cy5/Cy3.
- **O2, raw Agilent files.** For all 39 arrays, the series-matrix `VALUE` correlates -1.000000 with the Feature Extraction `LogRatio` (log10 red/green = Cy5/Cy3) over 41,675 non-control probes, so the arithmetic in the deposit is as described. The reference-channel test was **inconclusive** under the pre-registered cutoff: the median across-array variance of log2 signal is 0.2325 for Cy3 and 0.2784 for Cy5 (ratio 0.835, inside 0.8 to 1.25). s_O2 = 0.
- **O3, grade and T associations (the deciding line).** Across 16,180 symbols, the gene-versus-grade Spearman vector of GSE29609 (39 patients) correlates **-0.504** with E-MTAB-1980 (bootstrap percentile interval -0.5065 to -0.3271) and **-0.549** with TCGA training patients (-0.5377 to -0.3718); for T category -0.362 and -0.350. The positive control, E-MTAB-1980 versus TCGA, is **+0.627** (grade) and **+0.586** (T). Pre-registered proliferation markers (MKI67, TOP2A, CDK1, CCNB1, CCNB2, BUB1, AURKA, PLK1, MCM2, PCNA, CENPF, UBE2C): median grade correlation **-0.597** in GSE29609 versus **+0.332** in E-MTAB-1980 and **+0.238** in TCGA. s_O3 = -1.
- **Rule outcome (pre-registered):** `decided_single_line_O3`, sign -1, applied as `e <- -e` before ranking. The TCGA reference was not part of the red-team evidence, so the result is an independent confirmation of the E-MTAB-based finding. I was told the red-team's survival-direction counts before fixing the rule; none was used.
- **Unresolved conflict.** The data behave as if the deposited values were reference/tumor, while the deposit says tumor/reference. Possible causes (not distinguishable here): the Cy3/Cy5 sample labels in the GEO record are swapped relative to the physical labeling, or the `#VALUE` definition is wrong. The orientation is therefore *inferred from data*, not verified from the submitters. Recommended action: ask the series contact. Until then every GSE29609 statement should say "orientation inferred".

## 6. GSE29609 and E-MTAB-1980 transfer: Round 2 next to as-deposited and orientation-corrected, with harmonization

Delta C = augmented minus clinical Harrell C; 95% interval from 1,000 paired bootstrap draws. Clinical C is the same in every row of a cohort (GSE29609 0.7705 [0.6574, 0.8676]; E-MTAB-1980 0.7656 [0.6459, 0.8624]).

| Cohort and orientation | Variant | Augmented C (95% interval) | Delta C (95% interval) |
| --- | --- | ---: | ---: |
| GSE29609 as deposited | H0 = Round 2 (reproduced to 4e-15) | 0.6034 [0.4628, 0.7408] | -0.1670 [-0.2713, -0.0791] |
| GSE29609 as deposited | H1 | 0.6746 [0.5382, 0.8123] | -0.0959 [-0.1702, -0.0236] |
| GSE29609 as deposited | H2 | 0.6595 [0.5159, 0.7964] | -0.1110 [-0.1861, -0.0362] |
| **GSE29609 sign-corrected (rule outcome)** | H0 | 0.8254 [0.7374, 0.9064] | +0.0550 [-0.0323, +0.1409] |
| **GSE29609 sign-corrected** | **H1 (pre-registered primary)** | 0.8060 [0.6993, 0.8998] | **+0.0356 [-0.0443, +0.1120]** |
| GSE29609 sign-corrected | H2 | 0.8147 [0.7086, 0.9059] | +0.0442 [-0.0306, +0.1169] |
| E-MTAB-1980 | H0 = Round 2 (reproduced to 4e-15) | 0.8005 [0.6928, 0.8939] | +0.0349 [-0.0060, +0.0773] |
| E-MTAB-1980 | **H1 (pre-registered primary)** | 0.8016 [0.7012, 0.8916] | **+0.0361 [-0.0099, +0.0826]** |
| E-MTAB-1980 | H2 | 0.8034 [0.6987, 0.8934] | +0.0378 [-0.0080, +0.0869] |

Outcome-free diagnostics (`r3_external_harmonization_diagnostics.csv`; mean absolute panel-feature mean in locked SD units, and Spearman agreement of the 200-gene co-expression structure with TCGA training):

| Cohort / variant | Mean abs feature mean | Mean abs (SD - 1) | Co-expression agreement with TCGA |
| --- | ---: | ---: | ---: |
| GSE29609 H0 (as deposited / flipped) | 0.788 / 0.915 | 0.509 | 0.621 |
| GSE29609 H1 | 0.0015 | 0.0074 | 0.593 |
| E-MTAB-1980 H0 / H1 | 0.593 / 0.010 | 0.210 / 0.006 | 0.847 / 0.848 |
| CPTAC-3 H0 / H1 | 0.266 / 0.022 | 0.088 / 0.010 | 0.906 / 0.908 |

Reading. (i) The Round 2 GSE29609 decrease is reproduced exactly under the deposited sign, and is also present, though smaller, with H1 or H2 on the deposited sign. With the inferred sign the point estimate is positive under every variant (+0.036 to +0.055) and every interval includes zero, so GSE29609 supports neither a gain nor a loss. (ii) Harmonization (H1, H2) shifts the panel features onto the locked scale (mean offset 0.79 SD to 0.002 SD) but does not improve the outcome metric over the sign-corrected H0 (0.806 versus 0.825 augmented C, well inside the intervals), and leaves E-MTAB-1980 essentially unchanged (+0.0361 versus +0.0349). It cannot repair co-expression structure (GSE29609 agreement 0.59 to 0.62 against 0.85 for E-MTAB and 0.91 for CPTAC; a 39-patient cohort also adds sampling noise). (iii) Evaluated cells per array cohort: 3 variants (and 2 orientations for GSE29609), all reported; no choice was made from outcomes.

**What is superseded if the authors accept the inferred sign.** (a) Round 2 GSE29609 rows in `r2_transfer_metrics.csv` and `r2_transfer_cohort_flow.csv` (augmented C 0.6034, Delta C -0.1670 [-0.2713, -0.0791]) and every sentence calling it an "assay-mismatch stress test" whose decrease reflects reference-relative ranks (R2_TRANSFER.md, README.md lines 11 and 59, `paper/r2_results.tex`, `paper/r2_macros.tex`, `paper/main.tex` lines 22, 66, 106, 121, `paper/supplement.tex` line 138-140). (b) Everything computed from the GSE29609 expression sign by `analysis/13_external_survival_gse29609.R`, `24_funnel_ablations.R` and `46_limitations_sensitivity.R`: log hazard ratios and the same-direction counts (5/21, funnel 4/20), the DDC/TCIRG1/RBM47/CLCN5 "opposite-direction" statements and ACADM caption (`main.tex` lines 77-85, 111-115; `supplement.tex` lines 168-191), `external_survival_gse29609*.csv`, `funnel_external_*.csv`, `external_log_hr_forest.csv`, the GSE29609 rows of `candidate_ledger.csv` (stage 39), Figure 1's "5/21". I did not recompute these; they require a rerun of those stages with one shared sign-correcting loader and their p-values are unchanged in magnitude. The E-MTAB-1980 and TCGA numbers are not affected.

## 7. Replay

From the repository root, PowerShell, R 4.6.1 (survival 3.8.6, glmnet 5.0, readxl 1.5.0, readr, dplyr; no new packages). Network is needed only for the first three commands.

```powershell
$env:LC_ALL='C'; $env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'
$R='C:/Program Files/R/R-4.6.1/bin/Rscript.exe'
python -I analysis/r3_external_search.py                      # search log, ~3 min
python -I analysis/r3_external_download_cptac3.py             # 286 GDC files, ~1 h, MD5-verified, resumable
python -I analysis/r3_external_download_dartmouth.py          # 6.4 MB
python -I analysis/r3_external_gse29609_channels.py           # 39 raw Agilent files streamed (505 MB), ~25 min
& $R analysis/tests/test_r3_external.R
& $R analysis/r3_external_orientation.R                       # ~13 min, writes r3_external_orientation.csv
& $R analysis/r3_external_run.R                               # ~10 min cold, 30 s with the RDS cache
```

The model gate stops the run unless `tmp/r2-transfer/locked_model.rds` has MD5 `391e1186c0e5859d15d887bc22b40e87` (produced by `Rscript analysis/54_r2_transfer.R`). The run script also stops unless the Dartmouth files match the pinned SHA-256 values in section 1.6. Patient-level files, score files and the CPTAC/Dartmouth matrices live under `tmp/r3-external/` (git-ignored). The input cache `tmp/r3-external/collapsed_cache.rds` is optional and keyed by input MD5s.

## 8. Recommended manuscript wording (research use only; no clinical claim)

Use the numbers in sections 3 to 6 only after the replay in section 7 has been repeated on the final machine. Values are written to `results/tables/r3_external_metrics.csv`; take macros from that file, not from this text.

**CPTAC-3 (new, untouched in this repository).** "We evaluated the Round 2 locked TCGA-trained score (clinical terms plus 200 percentile-rank features, frozen and hashed before any CPTAC-3 data were obtained) in the CPTAC-3 clear cell RCC cohort, which this study had not previously used. Of 219 cohort cases, 195 had primary-tumor RNA-seq in the GDC and 171 had complete age, grade, T category and a positive follow-up time (30 deaths). Harrell C was 0.690 (95% bootstrap percentile interval 0.562 to 0.798) for the clinical model and 0.738 (0.613 to 0.842) with the expression score, a paired difference of +0.048 (+0.006 to +0.089). This is a single pre-specified comparison in a small cohort with 30 events and about four years of median follow-up; the interval conditions on the TCGA fit, is unadjusted for multiplicity, and does not establish transportability across assays, cohorts or clinical settings. The CPTAC-3 files come from two GDC workflow versions and the case mix is a proteogenomic series, so this is not an unbiased sample of patients."

**Honest label.** Call it "an untouched-cohort evaluation within this repository". Do not call it independent clinical validation: the cohort is public, the follow-up fields are GDC fields not verified against source protocols, and the model, the endpoint choice and the analysis plan were fixed by the authors of this study.

**Dartmouth (GSE337928).** "In a second public cohort (127 tumors) the T category was not recorded and the count matrix covered 95.7% of the model universe. With the T term omitted (age and grade only) the paired change was +0.055 (-0.015 to +0.132; 111 patients, 43 events); with AJCC stage III/IV substituted for T it was +0.032 (-0.018 to +0.083; 102 patients, 39 events). These departures from the locked contract make this a transport probe, not a replication, and both intervals include zero."

**GSE29609.** Choose one of two statements and keep it consistent across the abstract, Figure 1, the funnel text and the supplement.

- *Option A (recommended while the sign cannot be confirmed):* "GSE29609 is a two-channel array whose deposited values are log ratios against a pooled tumor reference. The deposited sample record describes the values as tumor over reference, but the genome-wide association of expression with Fuhrman grade and T category is inverted relative to both E-MTAB-1980 and TCGA-KIRC (across-gene Spearman -0.50 and -0.55 for grade, against +0.63 between the two references; proliferation markers fall with grade, median rho -0.60, whereas they rise in both references), and a pre-registered test on the raw files could not identify the reference channel. We therefore infer that the deposited sign is reversed and report GSE29609 both as deposited and sign-corrected. With the deposited sign the locked score has lower concordance than the clinical model (paired change -0.167, -0.271 to -0.079), which we attribute to this inversion; with the inferred sign the paired change is +0.055 (-0.032 to +0.141) and +0.036 (-0.044 to +0.112) after cohort-level rank harmonization. All intervals from the corrected analyses include zero, 17 deaths are too few for a conclusion, and the orientation is inferred from data, not confirmed by the data submitters. We make no claim from GSE29609."
- *Option B (most conservative):* drop GSE29609 from every claim and from the transfer analysis, and state that its deposited orientation is unresolved; keep only the diagnostic paragraph above in the supplement.

**Harmonization claim.** "Cohort-level within-gene rank alignment to the TCGA training scale (pre-specified; two variants tried: quantile mapping and z-scoring) moved the panel features onto the locked scale (mean offset 0.79 SD to 0.002 SD in GSE29609) but did not improve concordance over the sign-corrected rank transfer and left the E-MTAB-1980 estimate unchanged (+0.036 versus +0.035). We do not claim that harmonization rescues cross-platform transfer. The panel's co-expression structure agreed less well in GSE29609 (Spearman 0.59 to 0.62) than in E-MTAB-1980 (0.85) or CPTAC-3 (0.91). Harmonized scores depend on the other patients in a cohort and cannot be computed for a single patient."

**Replace in existing text.** Wherever Round 2 describes GSE29609 as an "assay mismatch stress test" in which a "decrease cannot establish biological failure", replace with the orientation statement above. The Round 2 sentence "This is not an external validation" stays true for GSE29609 and E-MTAB-1980; it is not true to apply it unchanged to CPTAC-3, which gets the "untouched-cohort evaluation within this repository" label.

## 9. Pipeline integration (applied) and snippets

This route is now `run_pipeline.ps1 -R3External`, an opt-in route mirroring `-R2Transfer`: the three downloads run with `python -I`, then `tests/test_r3_external.R`, `r3_external_orientation.R` and `r3_external_run.R`, each R step with `LC_ALL=C` and single-threaded BLAS. All steps except the R tests need the downloaded inputs in `tmp/r3-external/`, which are not tracked. The route refuses to start unless `tmp/r2-transfer/locked_model.rds` exists or `-R2Transfer` is given, and `-R2Cached` rejects it. The original snippet follows for the record.

```powershell
# parameter: [switch]$R3External
if ($R3External) {
  & $python -I analysis/r3_external_download_cptac3.py
  & $python -I analysis/r3_external_download_dartmouth.py
  & $python -I analysis/r3_external_gse29609_channels.py
  & $rscript analysis/tests/test_r3_external.R
  & $rscript analysis/r3_external_orientation.R
  & $rscript analysis/r3_external_run.R
}
```

Set `$env:LC_ALL='C'; $env:OMP_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'` first, run it after `-R2Transfer` (it needs `tmp/r2-transfer/locked_model.rds`), and run only one count-heavy R process at a time. The search log is a network snapshot (`analysis/r3_external_search.py`); do not rerun it in the default pipeline.

Tracked outputs (aggregate only): `results/tables/r3_external_{search_log,orientation,gse29609_channels,metrics,flow,cptac3_flow,dartmouth_flow,harmonization_diagnostics,r2_replication_check,variants}.csv`. Not tracked: everything under `tmp/r3-external/` (expression matrices, per-patient clinical and score files, locked weights).

README text: the README is generated by `analysis/30_update_readme.R` from the saved tables, which now writes the Round 3 section; the block below was the proposal and is superseded by the generated text:

> **Round 3-B external check.** The locked Round 2 score was evaluated, once and with the specification written beforehand, in CPTAC-3 clear cell RCC (GDC), a cohort not previously used in this repository: paired C change +0.048 (95% interval +0.006 to +0.089; 171 patients, 30 deaths). A second public cohort (Dartmouth, GSE337928) lacks T category and was scored under documented deviations (+0.055, -0.015 to +0.132 with T omitted). Orientation of GSE29609 was checked from its sample record, raw Agilent files and grade/T associations against E-MTAB-1980 and TCGA: the associations are inverted relative to both references, the sample record says otherwise, and the Round 2 value -0.167 is superseded by a sign-corrected +0.055 (-0.032 to +0.141) whose interpretation remains unresolved. Within-gene rank harmonization did not improve transfer. Research use only. See `docs/R3_EXTERNAL.md`.

## 10. What was not done, and limits

- A truly untouched cohort *was* found and evaluated (CPTAC-3), so the "not possible" fallback was not needed. It has 30 deaths and a short median follow-up; its OS fields were taken from the GDC as deposited.
- I did not recompute GSE29609 survival-direction counts, the funnel, or the stage 13/24/46 tables with the corrected sign (they belong to files I do not own). I also did not choose the sign from survival results; I was aware of the red team's survival-based counts when writing the rule.
- The orientation conflict (deposit text versus data) is unresolved, and I could not contact the data submitters. The reference-channel test was inconclusive at a 0.8 to 1.25 variance-ratio band chosen before the run (observed 0.835); a version that first removes array-level median offsets was not run and would be a new, post hoc variant.
- Dartmouth: T category absent, 95.7% of the universe present, event definition not stated; two documented deviations, both reported.
- CPTAC-3: two GDC workflow versions mixed; library preparation and capture differ from TCGA and were not harmonized; 24 of 219 cohort cases lacked primary-tumor RNA-seq; 7 of 178 scored patients had a non-positive recorded follow-up time and were excluded.
- Every interval is a within-cohort bootstrap conditional on the locked TCGA fit, unadjusted for the 14 evaluated cells.
- Environment: the system drive was full (at times under 10 MB free) during this work. One R temp-file failure and one transient package-load failure occurred and the affected commands were rerun unchanged; a probe folder `G:\claude_r3_scratch` was created on another drive while trying to work around the full disk and is now access-denied to this session; it holds nothing needed and can be deleted by the user.

## 11. Verification record (2026-12-22)

**Output files (md5, `results/tables/`)**

| file | md5 |
| --- | --- |
| r3_external_cptac3_flow.csv | eb99077ea60ce437dd06172612fa4c5e |
| r3_external_dartmouth_flow.csv | a61d210752fdaeb91e3642668496f7de |
| r3_external_flow.csv | 18643e4b647b40076e28b15288652147 |
| r3_external_gse29609_channels.csv | 83bb7a116b3fa22ae076cde18a67628d |
| r3_external_harmonization_diagnostics.csv | 91e18ff3b6950693dcb63d38bb8c7a88 |
| r3_external_metrics.csv | db2c3b0c5f7a0f0b43a225a142ac49fd |
| r3_external_orientation.csv | 4fe4eaf0aaabfd8552fa6aca8e200efa (76e044e9a51dc0467cef2115ea16d910 before the `valid_draws` column was added) |
| r3_external_r2_replication_check.csv | 0288979444c99aa2c266427c7160a4dc |
| r3_external_search_log.csv | c9d24c2fea7cba8afe35190dfd94cc00 |
| r3_external_variants.csv | f94a696f57b2100afe1e979267e8c7af |

**Code (git blob hashes of the files as run; repository HEAD 83d4f99e725772588f9b0935a17e01efd9a8a353, nothing committed)**

| file | blob |
| --- | --- |
| analysis/r3_external_search.py | 15f29a6d63a4e8203743f019cf7c3f922e3eb463 |
| analysis/r3_external_download_cptac3.py | 7474d3d43ca582a3c29f63e93db643b560a31491 |
| analysis/r3_external_download_dartmouth.py | 661bd86d3103ebf77585446d74cd1162ac0e946d |
| analysis/r3_external_gse29609_channels.py | 7c963c394fb06134de7e0d2fb5a04c6d0c7e4257 |
| analysis/r3_external_orientation.R | f9d614a10a5da7377868a884d2278157fc2d9cc8 |
| analysis/r3_external_run.R | 1656feb52117272d3f1543dd694a00123326b05e |
| analysis/functions/r3_external_core.R | b00d734f94d705ae73f64b697693942c245f793f |
| analysis/functions/r3_external_inputs.R | 25320f7926c09fdc47d214ebcca95eb8d6b5dd1f |
| analysis/tests/test_r3_external.R | 3e94150fb2896d5cd1fa23f205f98011a7fa1ddd |
| analysis/tests/test_r3_external_python.py | 4ec0475c41978785e5d093970edee050ca6a000f |

Locked Round 2 code at lock time: `analysis/functions/r2_transfer.R` fb3acaed..., `analysis/54_r2_transfer.R` d221b86f..., `analysis/tests/test_r2_transfer.R` f4759f1c....

**Checks run, all passing:** `Rscript analysis/tests/test_r3_external.R`; `Rscript analysis/r3_external_run.R --smoke`; `Rscript analysis/r3_external_orientation.R --smoke`; `Rscript analysis/tests/test_r2_transfer.R`; `python -I analysis/tests/test_r3_external_python.py` (5 tests); R2 replication (as-deposited H0 scores equal the Round 2 score CSVs to 4.4e-15, metrics equal Round 2).

**Repeat runs**

- Main run `analysis/r3_external_run.R`: a cold run (no input cache) and a warm rerun produced byte-identical CSVs (md5 compared file by file). One earlier run differed only in `r3_external_dartmouth_flow.csv` (`n_genes` 24,524 versus 24,525) because `readr` silently dropped the last row of the Dartmouth count file; the reader was changed to base `read.csv` with a row-count assertion and all metrics were unchanged.
- CPTAC-3 downloader: a second run reproduced `download_summary.csv` exactly (counts matrix SHA-256 5c97cb16...14cf650).
- Cold-cache rerun after disk space was freed (2026-12-22, second session): `R3_CACHE` pointed at a non-existent file so the collapsed inputs were rebuilt from the raw downloads, then `Rscript analysis/r3_external_run.R` was run once. All nine non-orientation `r3_external_*.csv` files were byte-identical to the published ones, and all 14 score files had identical md5 (`tmp/r3-external/verify2/`, git-ignored). Code blobs above were unchanged.
- `analysis/r3_external_orientation.R`: **cause of the earlier grade-bootstrap discrepancy found.** The bootstrap loop (`r3_assoc_bootstrap` in `analysis/functions/r3_external_core.R`) wraps each draw in `try(..., silent = TRUE)` and drops failed draws. In this environment R occasionally raises spurious errors in base code that have nothing to do with the data (observed messages: `cannot change value of locked binding for 'choices'`, `... for 'what'`, `'arg' must be of length 1`, and the same locked-binding error at package load for `SummarizedExperiment`). A failing draw is silently removed from the percentile calculation, so which draws survive varies from process to process and the interval bounds move in the fourth decimal. Evidence: four fresh processes recomputing 200 draws produced bit-identical vectors except for the draws that errored (draws 162 and 176 in one process, 140 in another, none in two); in six further 200-draw processes with error capture, four showed one failed draw each, with the messages above. Across six runs of the unmodified script (first run, second run, cold-cache run and three fresh-process runs) the output md5 took five different values (`66cf9471...`, `76e044e9...` (published), `95e7aaf6...`, `39e9b36b...`, `dff7d8ac...`); the point estimates, the decision (`s_O3 = -1`, sign -1) and every conclusion were identical in all of them.
- **Resolution (verification only, owned files unchanged).** A throwaway copy of the script (`tmp/r3-external/verify2/orient_retry.R`, not part of the deliverable) that retries a draw when an error occurs gave, in three fresh processes (0 to 2 retried transient errors each, 0 NA draws), output md5 `76e044e9a51dc0467cef2115ea16d910` every time, identical to the published `r3_external_orientation.csv`. So the published file is the version in which all 1000 draws per association were valid, and the other variants are artefacts of dropped draws. Recommendation for the lead: replace `try(..., silent = TRUE)` in `r3_assoc_bootstrap` by a retry that stops loudly after a few attempts, and report `valid_draws` in the CSV; this was not applied here because the owned files were to remain unchanged, and the same pattern in other bootstraps (`r3_external_run.R` uses the Round 2 functions) was not audited beyond the fact that its cold and warm outputs matched byte for byte.

**Hardening applied afterwards (integration, 2026-12-23).** `r3_assoc_bootstrap` now recomputes a draw that raises an error on the same resampled indices, up to 5 attempts, and stops with the draw number and the error message if it still fails or yields a non-finite agreement. The resampled indices are drawn before the attempt, so a retry never advances the random stream and a retried draw equals the draw that would have succeeded first time. `tests/test_r3_external.R` injects a transient fault (the result is identical to the fault-free run) and a persistent fault (the run stops at the named draw). `r3_external_orientation.R` now writes a `valid_draws` column to `r3_external_orientation.csv` (1,000 on the four bootstrap rows and `NA` elsewhere) and stops unless all four are 1,000. The script was rerun once from the cached collapsed inputs. It logged 24 transient base-R error messages across the 4,000 draws (23 draws failed their first attempt, 22 recovered on the first retry and one on the second), and every draw was valid. In the regenerated file every earlier column equals the published file cell for cell, and the published file (md5 `76e044e9a51dc0467cef2115ea16d910`) is an exact line prefix of the new one, so only the `valid_draws` column was added. The new file's md5 is `4fe4eaf0aaabfd8552fa6aca8e200efa`, which replaces the orientation md5 in the verification table above. `r3_external_run.R` now also stops if any `valid_draws` in `r3_external_metrics.csv` is below `draws`. The audit of the other Round 3 bootstraps found no further silent drop. `transfer_metrics()` (Round 2) uses `replicate()` with no error handling, so an error stops the run, and it reports `valid_draws` (1,000 of 1,000 in every cell). The baselines bootstrap uses preassigned multiplicities, retries a failed worker pool once and then runs serially, and any failed fold stops the run. The refit keeps every failed draw with its reason and re-executes runtime faults on the same stream.
- Smoke/test failures caused by the full disk were rerun with space available: `analysis/tests/test_r3_external.R`, `analysis/r3_external_run.R --smoke`, `analysis/r3_external_orientation.R --smoke`, `analysis/tests/test_r2_transfer.R` and `python -I analysis/tests/test_r3_external_python.py` all passed; published CSV md5s and code blob hashes unchanged.
