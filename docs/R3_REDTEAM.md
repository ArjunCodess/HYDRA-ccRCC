# R3 red-team review: HYDRA-ccRCC

Reviewer stance: a skeptical reviewer for a bioinformatics, ML-for-health or TMLR venue. Scope: `paper/main.tex`, `paper/supplement.tex`, the generated macro files, `README.md`, `protocol.md`, `docs/*.md`, and the result tables in `results/tables/`. This review changes no analysis file. Line numbers refer to the files as of commit `83d4f99`.

Labels used below:

- **[DOABLE]**: can be done with the data and compute already in the repo.
- **[DOABLE-HEAVY]**: possible with repo data, but needs hours of R refitting.
- **[NEW-DATA]**: needs a public download that is not cached here.
- **[NOT DOABLE]**: needs new patients, prospective data or restricted data.
- **VERIFY**: a literature or fact claim I am not certain of. The author must check it before citing.

---

## 0. Headline finding: GSE29609 expression is very likely sign-inverted

This is the most consequential issue. It is new in this round. No document in the repo raises it.

**Evidence.** I gathered it read-only, using a script in my scratchpad; no repo file was changed.

1. The GSE29609 series matrix shows `!Sample_label_ch1 = Cy3` for the tumor and `!Sample_label_ch2 = Cy5` for "Total RNA from pooled tumor RNA samples". The processing was "Agilent Feature Extraction ... LOWESS". Values are centered at 0: the median is 0.000, the quartiles are −0.082 and 0.094, and the range is about ±2.9. That fits a log10 ratio. Agilent Feature Extraction reports LogRatio as log10(red/green), which is Cy5/Cy3 (VERIFY against the GSM `VALUE` column definition). Here that would mean **log(reference/tumor)**: the negative of tumor expression.
2. Empirical check. I computed each gene's Spearman correlation with Fuhrman grade in GSE29609 (n = 39) and in E-MTAB-1980 (n = 99, single-channel). Across 16,177 shared symbols, those gene–grade correlations correlate at **−0.51** between the two cohorts. Of the 961 genes with |ρ| > 0.3 in E-MTAB-1980, only **96 (10%)** have the same sign in GSE29609. Proliferation markers rise with grade in E-MTAB-1980 but fall in GSE29609: TOP2A is +0.29 vs −0.60, and MKI67 is +0.23 vs −0.30. A genome-wide anti-correlation like this is what a global sign flip produces. Platform, sample size and spatial sampling do not produce it.
3. The analysis code applies no sign correction. `analysis/13_external_survival_gse29609.R:104-107` uses `exprs(gse)` as is. Stages 24, 46 and 54 use the same values.

**What it would change, if confirmed.** These follow from `results/tables/external_survival_gse29609.csv` with the sign negated:

- Direction agreement would go from **5/21 to 16/21**.
- The four "opposite-direction nominal" genes (DDC p = 0.002, TCIRG1 p = 0.001, RBM47 p = 0.013, CLCN5 p = 0.035) would become **same-direction** nominal support. DDC and TCIRG1 would have same-direction FDR support.
- The matched-list funnel's GSE29609 rate of 4/20 (`funnel_external_summary.csv`) is below chance. That is itself a warning sign: strongly prognostic genes agreeing at 20% is what an inversion looks like.
- The R2 transfer drop of −0.167 (`r2_transfer_metrics.csv`) is consistent with scoring an inverted profile. Note that within-sample ranks of a *ratio* against a pooled reference are still not abundance ranks after a sign fix, so the rank-transfer representation is unsuitable for GSE29609 either way.

**Text affected.**

- `main.tex`: lines 22 (abstract), 77, 79, 81 and 85 (ACADM caption), 106, 111 and 115 (the entire DDC "contradiction" figure), and 121.
- `supplement.tex`: lines 168, 171, 174, 176 and 180, plus line 191, where the TRACERx analysis exists to explain GSE29609 reversals.
- `README.md:11` and `README.md:59`.
- Figure 1 ("GSE29609: 5/21 agree").

The paper's second headline, that survival evidence depends on the cohort, rests largely on this cohort.

**Fix [DOABLE].**

1. Confirm the `VALUE` definition from the GSM records or the GEO submission text. Or confirm empirically, as above, against grade, stage and proliferation genes in TCGA or E-MTAB-1980.
2. If the inversion is confirmed, negate GSE29609 in a single loader shared by stages 13, 24, 46 and 54. Rerun those stages and the figure stages.
3. Rewrite the external-evidence narrative.
4. For the transfer analysis, drop GSE29609, or use a declared within-cohort per-gene standardization. Disclose that as target-cohort centering.
5. Add an automatic sanity check for every external cohort: the sign of the proliferation-grade association. Report it in the supplement.
6. Credit the correction openly. A self-auditing paper that finds its own sign error has a stronger story than one that explains the error away as "cohort-specific".

---

## (a, b) The ten weakest points, ranked by severity

### 1. External "disagreement" is probably an artifact (critical)

See section 0. **Location:** `main.tex:22, 77-81, 85, 106, 111-115, 121`; `supplement.tex:168-191`; `analysis/13_external_survival_gse29609.R:104-107`; `analysis/54_r2_transfer.R`. **Why it matters:** it is a data-processing error that reverses a headline conclusion. It also produced a mechanistic-sounding main figure (DDC) and a TRACERx analysis built to explain a non-phenomenon. **Fix [DOABLE]:** as in section 0. Afterwards, re-examine whether the extra cautionary text about "assay mismatch" is still needed.

### 2. The clinical baseline is weaker than standard ccRCC practice, and no established prognostic score is used (major)

**Location:** `main.tex:56, 60`; `supplement.tex:8` (grade collapsed to G1+G2 vs G3+G4; stage as a 4-level AJCC factor); `protocol.md` (Survival selection section). The only published comparator is the adapted ClearCode34 (`main.tex:43`, `supplement.tex:17`).

**Why it matters.** Every "beyond clinical variables" claim is measured against age, sex, 4-level stage and binary grade. Its pooled C is 0.744 (`nested_benchmark_summary.csv`). Clinical reviewers will ask for:

- **SSIGN**: stage, size, grade, necrosis (Frank et al., J Urol 2002).
- **Leibovich 2003**: pT, pN, size, grade, necrosis; metastasis-free survival in localized ccRCC (Cancer 2003).
- **UISS**: TNM, Fuhrman grade, ECOG (Zisman et al., JCO 2001).
- **Karakiewicz nomogram** (JCO 2007).
- For metastatic disease, **MSKCC** (Motzer, JCO 1999) and **IMDC** (Heng, JCO 2009).

Collapsing grade throws away G4. TCGA has G4 = 78 vs G3 = 207 (`data/metadata/tcga_kirc_clinical.csv`), and G4 is strongly prognostic. Stage IV mixes M1 patients (79 M1 and 30 MX in the clinical table) into an OS analysis, while SSIGN and Leibovich are defined for M0 disease. The ridge gain (+0.026) and the E-MTAB transfer gain (+0.035) may shrink against a richer clinical block.

**Which scores the repo's fields can support:**

| Score | Needed fields | TCGA (`tcga_kirc_clinical.csv`) | E-MTAB-1980 workbook | GSE29609 series matrix |
| --- | --- | --- | --- | --- |
| SSIGN (Frank 2002) | pT (1a…4), pN, M, size ≥5 cm, grade 1–2/3/4, necrosis | T with substage (22 "T1" lack a/b), N (280 NX), M, G1–4. **No size, no necrosis.** | pTNM string, Fuhrman grade, sarcomatoid. **No size, no necrosis.** | T, N, M, Fuhrman grade, **tumor necrosis**, sarcomatoid, microvascular invasion. **No size.** |
| Leibovich 2003 | pT, pN, size <10 cm, grade, necrosis | No size or necrosis | No size or necrosis | Size missing only |
| UISS | TNM stage, Fuhrman grade, ECOG PS | No ECOG in this table (legacy TCGA XML may hold ECOG/Karnofsky: VERIFY) | No ECOG | No ECOG |
| MSKCC / IMDC | KPS, Hb, Ca, LDH, neutrophils, platelets, time to treatment | Not in this table; metastatic-only scores | No | No |
| Full TNM + G1–4 clinical block | T substage, N, M, 4-level grade | **Yes** | **Yes** | **Yes** |

**Fix:**

- **[DOABLE]** Refit the clinical arm and the ridge arm with a richer clinical block: 4-level grade, T category, N (N1 vs N0/NX), M (M1 vs M0/MX), age and sex. Report ΔC against both baselines. The clinical-only refit is cheap. The ridge refit is [DOABLE-HEAVY].
- **[DOABLE]** Compute a **partial SSIGN** (TNM + grade points only) in all three cohorts, and SSIGN with necrosis in GSE29609. Label both "partial", since they are not the validated score.
- **[DOABLE]** Add an M0-only sensitivity.
- **[NEW-DATA]** Tumor size and necrosis for TCGA may be recoverable from TCGA pathology reports or biospecimen slide annotations (`percent_necrosis` is slide-level, not the SSIGN necrosis variable: VERIFY). With those, compute full SSIGN and Leibovich.
- **[NOT DOABLE]** here: UISS, MSKCC and IMDC.

### 3. The contribution and novelty are unclear, and related work is thin for the venue (major)

**Location:** `main.tex:36` ("HYDRA introduces no statistical algorithm"), `main.tex:41-51`, and `main.tex:121` ("It does not prove that evidence hardening is universally superior").

**Why it matters.** The paper disclaims a new method, a validated panel and clinical utility. Its stated contribution is a "linked record" and a "workflow". For TMLR or an ML-for-health venue, the publishable unit has to be a *generalizable empirical claim*. One candidate: "in ccRCC, tumor–normal-first filtering does not add held-out prognostic information beyond clinical covariates, whereas unfiltered multigene shrinkage does". The acronym HYDRA suggests a method when there is none.

The main text cites 13 works, all of them methods references. Missing literature:

- ccRCC clinical scores (item 2).
- ccRCC molecular prognostics: ccA/ccB (Brannon et al., Genes & Cancer 2010); the 16-gene recurrence score (Rini et al., Lancet Oncol 2015); BAP1/PBRM1 (Kapur et al., Lancet Oncol 2013); TCGA KIRC (Nature 2013, which is in `references.bib` but not cited in the main text); Sato et al., Nat Genet 2013, the E-MTAB-1980 source.
- Random-signature and instability work: Venet et al., PLoS Comput Biol 2011; Michiels et al., Lancet 2005; Ein-Dor et al., Bioinformatics 2005.
- Added value of omics over clinical data: Boulesteix & Sauerbrei, Brief Bioinform 2011; De Bin et al., Stat Med 2014 (VERIFY); Bøvelstad et al., Bioinformatics 2007; Herrmann et al., Brief Bioinform 2021.
- Reporting and validation: TRIPOD (Collins et al., 2015) and TRIPOD+AI (BMJ 2024); Royston & Altman, BMC Med Res Methodol 2013, on external validation of Cox models; Riley et al., BMJ 2020, on sample size; Uno et al., Stat Med 2011, on C under censoring; TCGA-CDR (Liu et al., Cell 2018) on TCGA endpoints.

**Fix [DOABLE].** Rewrite the contribution as falsifiable empirical findings (section c). Separate them from the standard methods used. Add a 1-page related-work section with the references above. Consider dropping the HYDRA name or defining it as the funnel only.

### 4. Researcher degrees of freedom: previously inspected cohorts and serial post hoc rounds (major)

**Location:** `main.tex:22, 36, 54, 62, 64`; `protocol.md` ("The current candidate definition is a reviewer-driven reanalysis"); `supplement.tex:43` ("Relative to the previous 27-gene run, 3 genes entered and 7 left"); `supplement.tex:134` (refit specification v1.1 written after the results).

**Why it matters.** Both external survival cohorts were inspected in earlier versions. The shortlist was redefined after review. Round 1 audits and Round 2 analyses were designed after the earlier results were known. The paper is honest about all of this, but honesty does not restore error control (a "garden of forking paths": Gelman & Loken). Any positive result, such as the ridge gain, the E-MTAB +0.035, or the 4/30 decision-curve contrasts, is hypothesis-generating at best. The paper's own "hardening" framing is undercut by a design that was hardened *in response to* results.

**Fix:**

- **[DOABLE]** Freeze the current pipeline, tag it, and write a short preregistration-style lock file. Record which analyses are confirmatory, with none on inspected data. Cut Rounds 1/2 language from the paper (see item 10).
- **[NEW-DATA / NOT DOABLE]** Get an untouched cohort with OS and RNA. Candidates: CPTAC-ccRCC (Clark et al., Cell 2019; follow-up adequacy VERIFY), ICGC RECA-EU (VERIFY availability of outcomes), or a new institutional cohort. Score it once, with the locked model.

### 5. The prediction estimands are fragile, and the headline "failure" was nearly guaranteed by design (major)

**Location:** `main.tex:22, 60, 62, 90, 94`; `supplement.tex:11, 77`; `acceptance_criteria.csv`.

**Why it matters.**

- *Strawman procedure.* Adding **one** gene to a stage+grade model is expected to give ΔC well below 0.01 in ccRCC, because most single-gene prognostic signal is collinear with grade and stage. Failing the project's 0.01 criterion (an arbitrary threshold, `supplement.tex:11`) is therefore weakly informative about tumor–normal-first filtering.
- *No power or minimum-detectable-effect statement.* With 170 deaths, what ΔC can the conditional bootstrap resolve? The intervals are ±0.012, wider than the criterion.
- *Conditional intervals.* The bootstraps resample saved predictions. They omit selection and refit variance, and the paper says so repeatedly. Several conclusions still lean on whether an interval crosses zero.
- *Harrell's C* depends on the censoring distribution. No Uno C, time-dependent AUC or held-out partial-likelihood deviance is reported.
- *Two different intervals for the same quantity.* The abstract, `main.tex:90` and `README.md:11` give [−0.0079, 0.0174] (`nested_cv_summary.csv`). Figure 1 (SVG text "[−0.0069, +0.0191]") and the benchmark table give [−0.0069, 0.0191] (`nested_benchmark_summary.csv`), for the identical point estimate 0.004680. This is Monte Carlo variation between two bootstrap runs, but readers will see a contradiction.

**Fix:**

- **[DOABLE]** Report one interval for HYDRA ΔC. Mention the other run as a Monte Carlo check.
- **[DOABLE]** Add Uno's C and the held-out deviance or likelihood-ratio increment. Both can be computed from the saved predictions and outcomes.
- **[DOABLE]** Add a minimum-detectable ΔC from the bootstrap SD.
- **[DOABLE-HEAVY]** Run a selection-aware bootstrap: refit the full nested selection on bootstrap resamples, as R2 did for the reduced ridge. This gives an unconditional interval.
- **[DOABLE]** Reframe the one-gene criterion as a pre-specified project rule. Do not present it as evidence about the filtering philosophy.

### 6. Key baselines are missing: random gene sets, generic multigene models and published signatures (major)

**Location:** `main.tex:92-94`; `supplement.tex:15, 57, 77, 89`.

**Why it matters.**

- The all-gene sensitivity finds **12,630 of 32,192** genes at FDR < 0.05 for OS (`tcga_kirc_apeglm_all_gene_survival_summary.csv`). In ccRCC, prognostic association is close to generic, as Venet et al. 2011 showed for breast cancer. A "23 priority associations" claim needs a null: how often do *random* 23-gene sets drawn from the 3,323 reproducible DEGs, or from the 12,630 FDR-significant genes, show 21/22 direction agreement in E-MTAB-1980? The single expression-matched control list (11/22, `funnel_external_summary.csv`) is one draw, not a distribution.
- In prediction, the multigene comparator is ridge on reproducible DEGs. Comparators that would isolate *what the tumor–normal gate contributes* are missing: ridge on *all* count-QC genes, ridge on random gene subsets of equal size, the first principal components, and ccA/ccB as a single covariate in TCGA. R2's 500-most-variable ridge is a separate cohort, estimand and tuning rule, so it does not fill this gap.

**Fix:**

- **[DOABLE]** Build a random-gene-set null for external direction agreement and FDR support. Use 1,000 draws of matched size, from two pools: the reproducible DEGs and all FDR-significant genes.
- **[DOABLE-HEAVY]** In the benchmark folds, add ridge on all genes, ridge on random size-matched subsets, and the top-k principal components.
- **[DOABLE]** Add a TCGA ccA/ccB call from ClearCode34 as a categorical covariate.

### 7. The 23 genes are not independent, and the composition interpretation is confounded (moderate)

**Location:** `main.tex:77, 111`; `supplement.tex:32, 183`; `composition_adjustment_display.csv`.

**Why it matters.**

- Many candidates are proximal-tubule or metabolic genes that fall in ccRCC and carry protective HRs: ACADM, CRYL1, KL, CLCN5, HIBCH, PANK1, GJB1, DDC. Others are inflammatory genes with harmful HRs: TCIRG1, TNFAIP2, LTB4R, C1QTNF6. They probably load on one or two axes, close to ccA/ccB. "21/22 agree" is therefore a few effective replications, not 21.
- The proximal-tubule marker score in tumor tissue mixes normal-tissue contamination with tumor dedifferentiation (ccRCC arises from proximal tubule). So the six genes that marker adjustment "removes" may be over-adjusted, not confounded. The two adjustments disagree for a reason the paper does not discuss: consensus purity retains all 23 at log HR ≈ −0.44, while marker scores attenuate them to ≈ −0.28.

**Fix [DOABLE].** Report the eigen-structure of the 23 genes in TCGA: the variance explained by PC1–PC2 and an effective number of tests. Correlate PC1 with the ClearCode34 score. Report external agreement for PC1. Discuss PT-score over-adjustment explicitly, or drop the PT component in a sensitivity analysis.

### 8. Endpoint and cohort definitions are loose, and better endpoints in the data go unused (moderate)

**Location:** `main.tex:54, 66`; `supplement.tex:20, 27, 140`; `analysis/13_external_survival_gse29609.R:111-113`; `analysis/14_external_survival_emtab1980.R:49-87`.

**Why it matters.**

- TCGA OS includes M1 patients and other-cause deaths. TCGA-CDR (Liu et al., Cell 2018) gives curated DSS and PFI; its per-cancer endpoint recommendations should be checked (VERIFY).
- GSE29609 deposits *cancer-specific death* and *progression*. E-MTAB-1980 deposits "metastases during the observation period" and VHL status. None of these is used.
- The E-MTAB time origin and the GSE29609 time unit are flagged as unverified but never cross-checked. Kaplan–Meier median follow-up against Sato et al. 2013 would settle it.

**Fix:**

- **[DOABLE]** Add a cancer-specific survival sensitivity in GSE29609 and an M0-only TCGA sensitivity.
- **[DOABLE]** Cross-check E-MTAB follow-up against the published cohort description.
- **[NEW-DATA]** Use TCGA-CDR DSS and PFI.

### 9. The R2 refit, transfer and decision-curve analyses are underpowered and design-sensitive, yet they occupy the abstract (moderate)

**Location:** `main.tex:22` (about 40% of the abstract), `main.tex:64-66, 104-108`; `supplement.tex:130-144`; `r2_refit_summary.csv`; `r2_decision_curve.csv`.

**Why it matters.**

- *Refit.* The penalty grid's upper edge (λ = 10) was chosen in **78/249 (31%)** draws, and the grid was not widened. The tuning criterion (pooled inner concordance) differs from the benchmark's (deviance, λ_min). Percentiles are acknowledged not to be confidence intervals.
- *Transfer.* E-MTAB has 23 events and its interval spans zero. GSE29609 is uninterpretable (item 1).
- *Decision curves.* 3 of the 4 "positive" contrasts occur at 5%, where ≥91% of patients are flagged. The differences are tiny: 0.0017–0.0019, about 1–2 net true positives per 1,000. There are 30 unadjusted contrasts, and the saved risks underpredict in the high-risk third. Decision curves on uncalibrated, research-only risks with thresholds tied to no decision add little.

**Fix:**

- **[DOABLE-HEAVY]** Widen the λ grid and rerun the refit, or report the binding fraction prominently.
- **[DOABLE]** Move the decision curves to the supplement, or keep one sentence.
- **[DOABLE]** Drop GSE29609 from the transfer analysis, or redo it after the sign fix with per-gene standardization.
- **[DOABLE]** Summarize R2 in about two sentences in the abstract.

### 10. Presentation and length: revision-history narrative, heavy hedging, engineering detail (moderate, and easy to fix)

**Location:** the whole of `main.tex`. Examples:

- `main.tex:36` ("This revision adds three exploratory Round 2 analyses").
- `main.tex:64` ("Round 2").
- `main.tex:104` (one paragraph covers a failed draw, the byte-identical rerun and interpolated percentile neighbors).
- `main.tex:132` (git ignore paths).
- The Figure 1 caption ("author-supplied artwork").
- `supplement.tex:132-134` (version 1 vs 1.1 runtime faults).

**Why it matters.** The PDF runs 34 pages with the supplement appended. The abstract (`main.tex:22`) holds about 20 numeric macros. Most paragraphs contain two or three disclaimers ("does not establish…", "is not…"). Reviewers will read the paper as a revision log rather than a scientific argument. "Round 1/Round 2", "project criterion" and "priority association" are internal vocabulary. The README's mention of submission tags and branch names (`README.md:124`) is also not paper material.

**Fix [DOABLE].** Restructure around findings (section c). Put each limitation once, in a limitations table that `limitations_table.tex` already supports. Move provenance, byte-identity and runtime-failure material to a reproducibility appendix or the repo docs. Cut the abstract to about 200 words with at most 6 numbers.

---

## Number verification against source tables

I checked about 70 quoted values against the CSVs. That covers macros in `results_macros.tex`, `review_macros.tex`, `paired_macros.tex` and `r2_macros.tex`, plus the numbers printed in the overview SVG.

**Values that match:**

- **Funnel:** 8,534 → 3,323 → 1,186 → 1,117 → 538 → 23 (`evidence_funnel.csv`). The SVG percentages are correct: 39%, 36%, 94%, 48%, 4.3%.
- **External survival:** GSE29609 5/21 same direction, 0 same-direction nominal, 4 opposite-direction nominal, 39 patients and 17 deaths. E-MTAB-1980 21/22 same direction, 12 strict, 101 patients and 23 deaths (`external_survival_*_summary.csv`).
- **Matched-list comparison:** DE-only vs complete rule gives 18/20 vs 21/21 in E-MTAB-1980 and 5/16 vs 4/20 in GSE29609; FDR support 3 vs 13 (`funnel_external_summary.csv`).
- **Nested CV:** ΔC 0.0047 [−0.0079, 0.0174], ΔBrier −0.0010 (`nested_cv_summary.csv`).
- **Benchmark:** HYDRA +0.0047, DE-only −0.0014, survival-only −0.0010, matched control +0.0018 [0.0001, 0.0039], ridge +0.0257 [0.0115, 0.0412] with ΔBrier −0.0062 [−0.0141, 0.0017], clinical C 0.744 (`nested_benchmark_summary.csv`).
- **Within-fold audit:** 107,851 pairs. HYDRA 6,316 corrections, 5,502 harms, +0.0076 [−0.0066, 0.0212]. Ridge 6,914 / 4,120, +0.0259 [0.0103, 0.0409]. Survival-only 6,804 / 6,816 (`within_fold.csv`).
- **Risk audit:** high-third gaps −3.00 / −3.65 / −1.33; whole-cohort gaps −0.41 / −0.75 / −0.10. All six whole-cohort gaps are under 1 point, which supports `main.tex:101` (`risk_audit.csv`, averaged over repeats).
- **R2 refit:** 249/250 valid, mean ΔC +0.0166, median +0.0172, percentiles [−0.0127, 0.0410], 222 draws above zero, ΔBrier +0.00017, λ at the top of the grid in 78 draws (`r2_refit_summary.csv`).
- **R2 transfer:** E-MTAB-1980 0.7656 → 0.8005, +0.0349 [−0.0060, 0.0773]. GSE29609 0.7705 → 0.6034, −0.1670 [−0.2713, −0.0791] (`r2_transfer_metrics.csv`).
- **Decision curves:** 4/30 contrasts above zero, at 5% (HYDRA, ridge, survival-only) and 15% (ridge, +0.0120 [0.0023, 0.0227]). At 5% the clinical model flags 97.5% and every arm at least 91.4% (`r2_decision_curve.csv`). The matched control at 15% has a lower bound of −1.2e−5, the borderline case that is correctly excluded.
- **Composition:** 6 genes fail under marker scores (CLCN5, DDC, GJB1, HIBCH, KL, PODXL), purity retains 23 (`composition_adjustment_display.csv`).

**Values that do not match or need attention:**

1. **The HYDRA ΔC interval appears with two different values.** The abstract and `main.tex:90` give [−0.0079, 0.0174]. Figure 1 and the supplement benchmark give [−0.0069, 0.0191]. Same estimate, different bootstrap runs (item 5).
2. **The GSE29609 counts are numerically faithful to the tables, but the tables are probably sign-inverted** (section 0). Every GSE29609-derived number in the paper needs regeneration once this is confirmed.
3. `main.tex:54` gives E-MTAB-1980 as 101 patients. Grade-adjusted and transfer analyses use 99. This is explained in `supplement.tex:20`, but the main text should say so where 99 first appears (`main.tex:106`).

---

## (c) Suggested 8–10 page main-text outline

**Candidate novelty statement.** It separates new empirical findings from standard methods.

> *Standard methods (not claimed as new):* DESeq2/limma replication, Cox models with BH control, nested cross-validation with in-fold selection, ridge Cox, IPCW Brier, decision curves.
>
> *New empirical findings, conditional on fixing GSE29609:*
>
> 1. In TCGA-KIRC, tumor–normal-first filtering followed by single-gene addition yields no resolvable held-out gain over a clinical model, while shrinkage over the same eligible genes yields about +0.026 C. The gain persists within folds, so it is not a cross-fold pooling artifact.
> 2. Single-gene selection is unstable even after a six-gate funnel: 9 distinct genes in 50 folds. Pooled ΔC near zero hides substantial reordering in both directions.
> 3. A sign-convention error in a two-channel external cohort can produce apparent "cohort-specific reversal". A genome-wide proliferation/grade sign check detects it. We propose this as a routine external-validation sanity check.
> 4. The prognostic shortlist's external agreement is (or is not) better than random gene sets of equal size. *State this only after item 6 is run.*

**Outline.** About 8.5 pages plus references.

1. **Introduction (1 p).** The ccRCC prognostic context: stage, grade, SSIGN/Leibovich and molecular signatures. Why tumor–normal-first discovery is common. Three questions. The contribution in the form above.
2. **Related work (0.75 p).** Clinical scores, ccRCC signatures, random-signature and instability literature, added value of omics over clinical data, selection-aware validation.
3. **Data and design (1.25 p).** One cohort table: TCGA, GSE40435, GSE53757, E-MTAB-1980, GSE29609, with platforms, n and events. The funnel in one figure: keep the overview, regenerated. Clinical baselines: the original, plus the full-TNM/4-grade block and partial SSIGN. Endpoints. Estimands: pooled vs within-fold C, Uno C, IPCW Brier. A pre-declaration of what is exploratory.
4. **Results.**
   - 4.1 Funnel and stability (0.75 p): counts, the aliquot sensitivity, and the 9-gene fold instability.
   - 4.2 Held-out prediction against clinical baselines (1.5 p): one table of all arms × two clinical baselines, and the within-fold correction/harm figure.
   - 4.3 External association after the sign correction (1 p): the forest figure, the random-gene-set null and the effective number of axes. Replace the DDC "contradiction" figure.
   - 4.4 Transfer (0.5 p): E-MTAB-1980 only.
5. **Discussion and limitations (1 p).** One consolidated limitations table: previously inspected cohorts, conditional intervals, composition proxies, missing size/necrosis.
6. **Reproducibility statement (0.25 p).**

**Moves to the supplement:**

- Aliquot and plate details, the GSE53757 pairing, and collection-site and missing-covariate completion scenarios.
- The R2 refit details: failed draw 109, v1 vs v1.1, Monte Carlo tail neighbors.
- Decision curves, the risk-audit tables and weight caps.
- TRACERx (largely moot after the sign fix) and the CheckMate 025 interactions.
- HPA cell-source cautions, the clinical-only and permutation nulls, the ClearCode34 adaptation details, and the PH and shape diagnostics.

**Cut entirely, or keep in the repo docs only:**

- Byte-identity, CRLF and manifest contracts.
- Git branch and tag references.
- Version-history wording ("this revision", "Round 1/2").
- AI-assistance detail beyond a one-line disclosure.

---

## Literature referenced in this review

Confident unless marked VERIFY.

- Frank I, et al. SSIGN score. *J Urol* 2002.
- Leibovich BC, et al. Progression after radical nephrectomy, ccRCC. *Cancer* 2003.
- Zisman A, et al. UISS. *J Clin Oncol* 2001.
- Karakiewicz PI, et al. Renal cancer-specific survival nomogram. *J Clin Oncol* 2007.
- Motzer RJ, et al. MSKCC prognostic stratification, advanced RCC. *J Clin Oncol* 1999.
- Heng DYC, et al. IMDC model. *J Clin Oncol* 2009.
- Brannon AR, et al. ccA/ccB subtypes. *Genes & Cancer* 2010.
- Brooks SA, et al. ClearCode34. *Eur Urol* 2014 (already cited).
- Rini B, et al. 16-gene recurrence score, localized RCC. *Lancet Oncol* 2015.
- Kapur P, et al. BAP1 and PBRM1 mutations and survival. *Lancet Oncol* 2013.
- Cancer Genome Atlas Research Network. ccRCC. *Nature* 2013 (in the bib, not cited in the main text).
- Sato Y, et al. Integrated molecular analysis of ccRCC. *Nat Genet* 2013 (source of E-MTAB-1980).
- Liu J, et al. TCGA Pan-Cancer Clinical Data Resource. *Cell* 2018. Per-cancer endpoint advice: VERIFY.
- Clark DJ, et al. CPTAC ccRCC proteogenomics. *Cell* 2019. Survival follow-up adequacy: VERIFY.
- Venet D, et al. Random signatures associated with outcome. *PLoS Comput Biol* 2011.
- Michiels S, et al. Multiple random validation. *Lancet* 2005.
- Ein-Dor L, et al. Outcome signature genes: is there a unique set? *Bioinformatics* 2005.
- Boulesteix AL, Sauerbrei W. Added predictive value of high-throughput data. *Brief Bioinform* 2011.
- De Bin R, Sauerbrei W, Boulesteix AL. Clinical plus omics survival prediction. *Stat Med* 2014 (VERIFY).
- Bøvelstad HM, et al. Predicting survival from microarray data, comparative study. *Bioinformatics* 2007.
- Herrmann M, et al. Benchmark of multi-omics survival prediction. *Brief Bioinform* 2021.
- Collins GS, et al. TRIPOD, 2015. TRIPOD+AI. *BMJ* 2024.
- Royston P, Altman DG. External validation of a Cox prognostic model. *BMC Med Res Methodol* 2013.
- Riley RD, et al. Sample size for clinical prediction models. *BMJ* 2020.
- Uno H, et al. C-statistics for censored survival data. *Stat Med* 2011.
- Gelman A, Loken E. The garden of forking paths, 2013/2014.
- Agilent Feature Extraction LogRatio = log10(Cy5/Cy3) (VERIFY against the GSE29609 GSM records).
