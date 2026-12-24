# TRIPOD+AI reporting checklist and PROBAST-style self-assessment

Research use only. Not for clinical use.

This is a retrospective self-assessment of an exploratory prognostic-signature analysis. It is not a claim of TRIPOD+AI compliance, and many items are only partly met or not met. No independent reviewer has checked the ratings. The study developed no model intended for deployment.

**Sources.** Item numbers, the D/E flags and the topics below were checked against Table 2 of Collins et al., "TRIPOD+AI statement", BMJ 2024;385:e078378, doi:10.1136/bmj-2023-078378 (bib key `collins_tripod_ai_2024`), using an [open-access copy of the publisher PDF](https://epub.ub.uni-muenchen.de/116670/1/bmj-2023-078378.full.pdf). The item descriptions here are short paraphrases, not the official wording. Use the official checklist when submitting it to a journal.

**Scope and state assessed.** The three manuscript versions in the working tree after the final revision: the long paper (`paper/main.tex` with `paper/supplement.tex`), the CHIL 2027 paper (`paper/chil2027.tex`, same supplement) and the 4-page version (`paper/workshop.tex`). "Paper" below names sections of the long paper; "CHIL" and "Workshop" name the conference versions; "Supp." names supplement parts, which the long and CHIL versions both carry. A status is that of the long paper unless the row says otherwise. The 4-page version omits much of the detail and was not rated item by item beyond the notes given. Later manuscript edits need a re-check. The study both develops models (D) and evaluates them (E), so D, E and D;E items all apply.

**Status.** *Reported*: the information is there. *Partial*: some of it is missing. *Not met*: absent. *N/A*: does not apply. "Reported" means the item is described, not that the method is free of bias.

## Checklist

### Title, abstract, introduction

| Item | D/E | Topic | Status | Where, or why not |
| --- | --- | --- | --- | --- |
| 1 | D;E | Title names the study type, target population and outcome | Partial | The long paper's title names ccRCC but not model development or evaluation, and not overall survival; the Workshop title does not name overall survival either. The CHIL title is reported: it names development and evaluation, overall survival and ccRCC, though not the source population (public research cohorts). |
| 2 | D;E | Abstract (see the separate TRIPOD+AI for Abstracts list) | Partial | Paper abstract gives objective, methods, key estimates and limits. It lacks participant and event counts, an explicit outcome and time horizon, eligibility, and a registration statement. The CHIL abstract gives participant and death counts and names overall survival, but still lacks time horizon, eligibility and registration. The Workshop abstract has the same gaps as the long paper. |
| 3a | D;E | Healthcare context, rationale, existing models | Partial | Paper "Introduction" and "Related work" (SSIGN, Leibovich, ClearCode34). The clinical setting of a prognostic decision is not developed. CHIL "Introduction" and "Related work"; Workshop "Introduction" is shorter. |
| 3b | D;E | Target population, intended purpose and users in the care pathway | Not met | No intended use or user is defined. The work is a research audit and is stated to be not for clinical use. |
| 3c | D;E | Known health inequalities | Not met | Not discussed. |
| 4 | D;E | Objectives, development and/or evaluation | Reported | Paper "Introduction" (primary and three secondary questions); [protocol.md](../protocol.md) "Research question". CHIL and Workshop "Introduction" list the contributions rather than the primary and secondary questions. |

### Methods

| Item | D/E | Topic | Status | Where, or why not |
| --- | --- | --- | --- | --- |
| 5a | D;E | Data sources, rationale, representativeness | Partial | Paper "Data and design"; `results/tables/source_provenance.csv`, `cohort_dictionary.csv`; [R3_EXTERNAL.md](R3_EXTERNAL.md), [R4_EXTERNAL.md](R4_EXTERNAL.md). Representativeness of the intended population is not assessed. RECA-EU and TCGA-CDR are recorded in package documents, not in `source_provenance.csv`. CHIL "Data, design and estimands"; Workshop "Data and design" is brief. |
| 5b | D;E | Accrual dates and end of follow-up | Not met | Not reported for any cohort. Retrieval dates of the earliest cached inputs are also unknown. |
| 6a | D;E | Study setting and number and location of centres | Partial | Cohort names and a TCGA source-site stratified sensitivity (Supp. "Cohort-specific survival models"). Settings and centres are not described per cohort. |
| 6b | D;E | Eligibility criteria | Partial | Paper "Data and design"; Supp. "Inputs, patient identity, and discovery"; `results/tables/nested_cohort_exclusions.csv`, `r3_external_*flow.csv`, `r4_external_recaeu_flow.csv`. The source studies' own eligibility criteria are not restated. CHIL "Data and design". The Workshop version gives no eligibility detail. |
| 6c | D;E | Treatments received and their handling | Not met | Treatment is not described or modelled for the prognostic cohorts. CheckMate 025 is a separate treatment-interaction association check, not part of the prediction models. |
| 7 | D;E | Pre-processing and quality checks, across sociodemographic groups | Partial | Supp. "Supplementary methods"; [protocol.md](../protocol.md); [R2_TRANSFER.md](R2_TRANSFER.md). Consistency across sociodemographic groups is not examined. |
| 8a | D;E | Outcome, horizon, assessment, rationale, consistency across groups | Partial | Overall survival, with 1-, 3- and 5-year horizons; DSS and PFI from TCGA-CDR ([R4_ENDPOINTS.md](R4_ENDPOINTS.md)). Deposited fields were used as given. The E-MTAB-1980 time origin, GSE29609 time unit and Dartmouth event definition are unverified. |
| 8b | D;E | Outcome assessors, if assessment is subjective | N/A for overall survival | DSS rests on cause-of-death attribution by the source resource, which approximates it. Assessor details are not available. |
| 8c | D;E | Blinding of outcome assessment | Partial | Source assessment could not be controlled. External scores were computed and hashed before outcomes were joined ([R2_TRANSFER.md](R2_TRANSFER.md), [R3_EXTERNAL.md](R3_EXTERNAL.md), [R4_EXTERNAL.md](R4_EXTERNAL.md)). That blinds scoring, not outcome assessment. |
| 9a | D | Choice and pre-selection of predictors | Reported | Paper "Data and design" (six-gate funnel; clinical covariates); [protocol.md](../protocol.md); Supp. baselines. CHIL "Data and design". |
| 9b | D;E | Predictor definitions, timing, blinding | Partial | Clinical and expression predictors are defined. Measurement timing and pathology blinding are not reported. Platforms differ between cohorts. |
| 9c | D;E | Assessors of subjective predictors | Not met | Grade and stage are pathology judgments. Assessor qualifications are not available. |
| 10 | D;E | Sample size and its justification | Not met | No sample-size calculation was done for development or evaluation. The only related work is a post hoc precision simulation at CPTAC-3 size ([R4_EXTERNAL.md](R4_EXTERNAL.md)). |
| 11 | D;E | Missing data | Reported | Complete-case analysis with counted exclusions (16 TCGA patients), eight completion scenarios, unavailable genes retained in the ledger. No multiple imputation. CHIL "Limitations" and Supp.; not in the Workshop version. |
| 12a | D | Use and partitioning of data | Reported | 10×5-fold nested CV, patient bootstrap refits, external cohorts: paper "Data and design"; [R3_FULL_REFIT.md](R3_FULL_REFIT.md), [R4_REFIT.md](R4_REFIT.md). Also CHIL and Workshop "Data and design". |
| 12b | D | Predictor handling | Reported | Supp. "Supplementary methods"; [protocol.md](../protocol.md). |
| 12c | D | Model type, building steps, tuning, internal validation | Reported | Cox and ridge Cox; [protocol.md](../protocol.md), [R2_REFIT.md](R2_REFIT.md), [R3_FULL_REFIT.md](R3_FULL_REFIT.md). |
| 12d | D;E | Heterogeneity across clusters | Partial | Source-site stratified sensitivity and cross-cohort Q/I² for gene coefficients. Model performance heterogeneity across sites or countries is not quantified. |
| 12e | D;E | Performance measures and model comparison | Reported | Harrell and Uno C, AUC, IPCW Brier, calibration slope and curve, decision curves: [R4_METRICS.md](R4_METRICS.md), [R2_DECISION_CURVE.md](R2_DECISION_CURVE.md), [RISK_AUDIT.md](RISK_AUDIT.md). |
| 12f | E | Model updating or recalibration | N/A (none done) | External absolute recalibration was not possible: the locked model has no baseline hazard. Rank harmonizations are reported separately in [R3_EXTERNAL.md](R3_EXTERNAL.md). |
| 12g | E | How predictions were calculated at evaluation | Partial | [R2_TRANSFER.md](R2_TRANSFER.md) gives the scoring contract and code. The fitted model object is not distributed. |
| 13 | D;E | Class imbalance | N/A | Time-to-event models; no imbalance method used. |
| 14 | D;E | Fairness approaches | Not met | None used. No performance by sex, age, race or ethnicity, or socioeconomic group. |
| 15 | D | Model output and any thresholds | Partial | Cox linear predictor and 3-year risk. No classification rule. Decision-curve thresholds are illustrative only ([R2_DECISION_CURVE.md](R2_DECISION_CURVE.md)). |
| 16 | D;E | Differences between development and evaluation data | Partial | Platform, pipeline, T-category and case-mix differences are described ([R3_EXTERNAL.md](R3_EXTERNAL.md), [R4_EXTERNAL.md](R4_EXTERNAL.md)). There is no side-by-side comparison table. |
| 17 | D;E | Ethics approval and consent | Not met | Paper "Ethics": public de-identified data, no new recruitment, no new approval claimed, local requirements need author review. No committee is named, and the source studies' consent is not documented here. CHIL "Institutional Review Board (IRB)" states that approval is not required, with a reason; the author has to confirm this. It does not name a committee or document the source studies' consent. Workshop "Data, code, ethics and AI use". |

### Open science and involvement

| Item | D/E | Topic | Status | Where, or why not |
| --- | --- | --- | --- | --- |
| 18a | D;E | Funding and funders' role | Reported, long paper only | Paper "Funding and conflicts of interest": no funding. Withheld from the double-blind CHIL build (camera-ready `\acks`) and absent from the Workshop version. |
| 18b | D;E | Conflicts of interest | Reported, long paper only | Same section: none. CHIL camera-ready `\acks` only; absent from the Workshop version. |
| 18c | D;E | Protocol availability | Reported | [protocol.md](../protocol.md), [R4_SPEC.md](R4_SPEC.md). The protocol grew across rounds; it was not fixed before the first results. The conference versions do not cite the protocol. |
| 18d | D;E | Registration | Not met | No registration is recorded, and the paper does not say so. Suggested sentence, if true: "The study was not registered." Frozen specifications in Git are not a registry. |
| 18e | D;E | Data availability | Reported | Paper "Data availability and reproducibility"; [ARTIFACT_STATEMENTS.md](ARTIFACT_STATEMENTS.md). CHIL "Data and Code Availability"; Workshop "Data, code, ethics and AI use". |
| 18f | D;E | Code availability | Reported | Paper "Data availability and reproducibility"; [VERIFY.md](VERIFY.md), [R4_ENVIRONMENT.md](R4_ENVIRONMENT.md). The CHIL version says anonymised code is provided with the submission, which holds only once the export zip is attached. The Workshop version says an anonymised copy is not yet available, so for it this is only partly met. |
| 19 | D;E | Patient and public involvement | Not met | None is recorded, and the paper does not say so. Suggested sentence, if true: "Patients and the public were not involved in the design, conduct, reporting or dissemination of this study." |

### Results

| Item | D/E | Topic | Status | Where, or why not |
| --- | --- | --- | --- | --- |
| 20a | D;E | Participant flow, events, follow-up | Partial | Supp. cohort-flow figure and `r3_external_*flow.csv`, `r4_external_recaeu_flow.csv`. Follow-up time is not summarised for every cohort. The cohort-flow figure is in the long and CHIL supplement, not the Workshop version. |
| 20b | D;E | Participant characteristics per data source | Partial | `results/tables/clinical_factor_counts.csv` (TCGA stage and grade) and cohort counts. The paper has no characteristics table with age, sex, treatment, follow-up and missingness by cohort. |
| 20c | E | Comparison of predictor and outcome distributions with development data | Not met | No such table. |
| 21 | D;E | Participants and events per analysis | Reported | 517 patients and 170 deaths for TCGA prediction; CPTAC-3 171/30; RECA-EU 90/29; E-MTAB-1980 101/23 (99/23 in adjusted and transfer analyses); GSE29609 39/17; M0 411/104. See paper "Data and design" and the flow tables. CHIL "Data, design and estimands" (cohort table) and the scorecard table; Workshop "Data and design". |
| 22 | D | Full model specification for new individuals, access restrictions | Not met | Code and contracts are public, but the locked model (coefficients, scaling, universe) stays in ignored scratch storage and there is no baseline hazard. `r2_transfer_coefficients.csv` holds a fit summary only. No one can compute a risk for a new patient from the repository alone without refitting. |
| 23a | D;E | Performance with confidence intervals, including key subgroups | Partial | Intervals are reported (paper "Results", Supp.). No sociodemographic subgroups. Risk thirds in [RISK_AUDIT.md](RISK_AUDIT.md) are not a fairness analysis. Most intervals are conditional and unadjusted. CHIL "Results"; Workshop "Results". |
| 23b | D;E | Heterogeneity in performance across clusters | Not met | Not examined. |
| 24 | E | Results of model updating | N/A | No model was updated. |

### Discussion

| Item | D/E | Topic | Status | Where, or why not |
| --- | --- | --- | --- | --- |
| 25 | D;E | Overall interpretation, including fairness | Partial | Paper "Discussion". Fairness is not addressed. CHIL "Discussion"; Workshop "What this means for signature studies". |
| 26 | D;E | Limitations | Reported | Paper "Discussion", limitations paragraph; README "Cohort inspection status". Non-representativeness across sociodemographic groups should be added. CHIL "Limitations" (within "Discussion"); Workshop "Limitations", which is shorter. |
| 27a | D | Handling poor or missing input data at implementation | Not met | No implementation is proposed. The Dartmouth handling of missing features is a documented deviation, not guidance. |
| 27b | D | User interaction and expertise needed | Not met | No users are defined. |
| 27c | D;E | Next research steps | Partial | [protocol.md](../protocol.md) and README "Future work" list them. The main-text Discussion does not. |

## PROBAST-style risk-of-bias self-assessment

PROBAST (Wolff et al., Ann Intern Med 2019;170:51-58, bib key `wolff_probast_2019`) rates four domains. This is an informal, author-side judgment organised by those domains. **The official signalling questions were not retrieved or answered, so this is not a completed PROBAST assessment.** Verify against the official tool before citing it as one. Applicability to a defined clinical question cannot be rated, because no intended use is defined.

| Domain | Development (TCGA) | External evaluation | Main reasons |
| --- | --- | --- | --- |
| Participants | High | High | Retrospective public research cohorts with unreported accrual dates, settings and representativeness. Complete-case selection. E-MTAB-1980 and GSE29609 were previously inspected. CPTAC-3 and RECA-EU were uninspected before lock but have been inspected since, and RECA-EU patient independence from GSE40435 cannot be checked. |
| Predictors | Unclear | High | Clinical predictors are standard fields with unreported assessor detail and timing. Expression platforms and pipelines differ between cohorts. Dartmouth lacks T category and part of the gene universe. The GSE29609 sign is inferred, not confirmed by the submitters. |
| Outcome | Unclear | High | Overall survival is objective, but follow-up fields were not verified against source protocols. Time origin, time unit or event definition is unverified in E-MTAB-1980, GSE29609 and Dartmouth. TCGA DSS is approximated. |
| Analysis | High | High | See below. |
| **Overall** | **High** | **High** | |

**Analysis domain, in favour.** Selection is repeated inside cross-validation and, separately, inside 500 bootstrap refits; optimism-corrected, .632+ and out-of-bag estimates are reported; discrimination and calibration are both examined; failed criteria and suppressed fits are reported; external scores were hashed before outcomes were joined.

**Analysis domain, against.**

- Small event counts relative to the number of candidate predictors: 170 TCGA deaths against thousands of screened genes, and no sample-size calculation.
- Few external events (17 to 43 per evaluation), so intervals are wide.
- Researcher degrees of freedom: the shortlist was redefined after review and analyses were added over four rounds after earlier results were seen.
- Cross-validation intervals hold fitted models fixed; bootstrap intervals can undercover.
- Holm adjustment is retrospective and within families only.
- Calibration slopes were below 1 and three-year risk was underpredicted in the highest clinical-risk third. Calibration was not assessed at any intended point of use, because none is defined, and external absolute calibration was not possible.
- Complete-case analysis without multiple imputation.
- The selected gene was unstable across refits.

## Main gaps before claiming adherence

Items not met: 3b, 3c, 5b, 6c, 9c, 10, 14, 17, 18d, 19, 20c, 22, 23b, 27a, 27b. Several need only a sentence or table (18d, 19, 20c). Item 1 is met only by the CHIL title. Others cannot be fixed from public data (5b, 9c) or would need new work (10, 14, 22, 23b).
