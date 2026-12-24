# Locked specification: one evaluation of the Round 2 score in ICGC RECA-EU

Frozen 2026-12-23, before any vital-status value, survival time or follow-up interval of this cohort was read. Exploratory and research use only. This is the separately locked specification that `docs/R4_SPEC.md` requires for a validation run. `analysis/r4/external/run.R` stops if this file's SHA-256 changes.

## Disclosure: what was seen before the freeze

- Round 3 results for all 14 transfer cells, including CPTAC-3.
- RECA-EU metadata and covariates: 91 donors with RNA-seq; 136 expression samples (91 primary tumour, 45 adjacent normal); age range; donor-level stage strings; specimen grade and stage counts; specimen types; the number of non-blank values (not the values) of the survival fields; gene-identifier coverage (15,962 of 16,180 universe symbols, 197 of 200 panel genes).
- The CAGEKID publication abstract (PMID 25351205).
- No outcome value, and no relation between any outcome and any expression value or score.

## Why the cohort qualifies

- Public: ICGC release 28 open object store (`object.genomeinformatics.org/icgc25k-open/release_28/data/RECA-EU/`), no access application.
- Primary ccRCC (histology 8310/3), tumour RNA-seq with raw read counts, age, grade, T category and overall survival fields.
- Independent of TCGA: a European consortium series (project RECA-EU; TCGA is the separate ICGC project KIRC-US) with its own donor identifiers. Genotype-level identity cannot be checked with open data.
- Never used in this repository. Round 3 rejected it only because the retired DCC API did not respond.
- Possible patient overlap with GSE40435 (both from IARC) cannot be excluded. GSE40435 entered this repository only as a tumour-versus-normal direction filter for the candidate shortlist. It contributed nothing to the locked score, which uses TCGA alone, and it has no survival data here.

## Inputs (SHA-256)

Produced by `python -I analysis/r4/external/download_recaeu.py`.

| file in `tmp/r4/external/icgc_reca_eu/` | SHA-256 |
| --- | --- |
| counts_raw.tsv.gz | 4decc8044c6f8ba6580ee74e0ccca75600a3aa07606d12278b7b8aa4bbf50f2f |
| covariates.tsv.gz | 5104dca5005467e920bf0fe1e2f59a2d8f6e625884793db3f17b54ea249e982d |
| specimen.tsv.gz | 41edca443c9eb811c8a1ce1f19e16d16ce00a9d158c4188350d37ea1967ce4fa |
| outcomes.tsv.gz | 9197d2152cbb69ed3af4c121d818912e6e717aa5bd479afedbed8cef9ef2b34d |

Locked model: `tmp/r2-transfer/locked_model.rds`, MD5 `391e1186c0e5859d15d887bc22b40e87`. No refit, recalibration or target-cohort centring.

## Mapping

- **Sample.** The primary-tumour sample of each donor (one per donor). Adjacent normals are ignored.
- **Expression.** `raw_read_count` (htseq, unstranded, exon level). Ensembl IDs to symbols through the locked TCGA mapping with versions stripped; arithmetic mean over duplicated symbols.
- **Score.** Within-sample percentile ranks, (midrank - 0.5) / number of universe symbols available; panel genes absent from the cohort contribute feature value 0. This is the reduced-universe rule used for Dartmouth in Round 3 (deviation D0).
- **Age.** `donor_age_at_diagnosis`, years.
- **Grade.** `tumour_grade` of the sequenced specimen: 3 or 4 is high, 1 or 2 is low. A blank grading system is read as Fuhrman, the system named on the other specimens. A blank grade excludes the patient.
- **T category.** Pathologic T of the sequenced specimen (`tumour_stage`, the analogue of TCGA `ajcc_pathologic_t`); where blank, T from `donor_tumour_stage_at_diagnosis`. T3 or T4 is high.
- **Treatment** fields do not exclude anyone.

## Endpoint

Overall survival. Event: vital status deceased (or code 2); censored: alive (code 1); any other value excludes. Time in days: `donor_survival_time` if deceased, otherwise `donor_interval_of_last_followup`; if that field is blank, the other one. Positive times only.

## Order of operations and analysis

1. Score all patients from expression and covariates; write the score file and record its MD5.
2. Only then read `outcomes.tsv.gz` and join.
3. Report Harrell C (higher score = earlier death, half credit for ties) for the clinical and augmented linear predictors and their difference, with 95% percentile intervals from 10,000 paired patient-bootstrap draws, seed 2026122308 (package seed 2026122306 + 2), and a two-sided null-centred bootstrap p value for the difference, (1 + #{|d* - d| >= |d|}) / (B + 1).
4. **Primary:** the mapping above. **One pre-declared sensitivity:** T from the donor-level stage for every patient. No other variant, subgroup or harmonization will be run.
5. **Suppression:** with fewer than 10 deaths among scored patients, report the flow only and no concordance.
6. No success threshold. One evaluation; a rerun is allowed only after a technical failure, with the reason recorded, or to check determinism.

This contrast is reported on its own. It is not added to the 14 Round 3 cells and does not change the original prediction criterion or its failure.
