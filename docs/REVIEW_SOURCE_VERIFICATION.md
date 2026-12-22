# Scientific source verification

Sources below were checked through the browsing tool on **2026-10-01**, the user's local date. This is a literature verification date, not the unknown original retrieval date of cached study data. Primary sources support the added related-work claims. No citations were invented.

| Citation | Verified source | Supported use |
| --- | --- | --- |
| McShane et al., REMARK, 2005, BJC 93:387–391 | [Publisher](https://www.nature.com/articles/6602678), DOI 10.1038/sj.bjc.6602678 | Reporting patient selection, assay methods, covariates, and validation. |
| Simon et al., 2003, JNCI 95:14–18 | [NCI full paper](https://brb.nci.nih.gov/techreport/JNCICommentary.pdf), [PubMed](https://pubmed.ncbi.nlm.nih.gov/12509396/), DOI 10.1093/jnci/95.1.14 | Feature selection belongs inside validation of a research procedure. |
| Brooks et al., ClearCode34, 2014, Eur Urol 66:77–84 | [Full paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4058355/), [PubMed](https://pubmed.ncbi.nlm.nih.gov/24613583/), DOI 10.1016/j.eururo.2014.02.035 | Original subtype classifier and clinical-specimen evaluation; HYDRA's signed mean is an adaptation. Missing author Oishee Sen restored in bibliography. |
| Love et al., DESeq2, 2014 | [Publisher](https://link.springer.com/article/10.1186/s13059-014-0550-8) | Count-based differential-expression method in retained supplement. |
| Colaprico et al., TCGAbiolinks, 2016 | [Full paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4856967/) | Retained TCGA retrieval workflow. |
| Zhu et al., apeglm, 2019 | [Full paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6581436/) | Shrinkage of differential-expression effects; not the survival-test engine. |
| Ritchie et al., limma, 2015 | [PubMed](https://pubmed.ncbi.nlm.nih.gov/25605792/) | Retained microarray differential-expression method. |
| Leek et al., sva, 2012 | [Full paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC3307112/) | Assessment of unwanted variation; zero surrogate variables does not establish successful batch removal. |
| Simon et al., glmnet Cox, 2011 | [Journal](https://www.jstatsoft.org/article/view/v039i05) | Retained ridge-Cox method. |
| Aran et al., purity, 2015 | [Publisher](https://www.nature.com/articles/ncomms9971) | Consensus purity and transcriptomic confounding; retained bibliography article number 8971 is correct. |
| Fernández-Sanromán et al., TRACERx, 2025 | [Full paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC11873726/) | Retained multiregion source. |
| Braun et al., CheckMate RNA, 2020 | [PubMed](https://pubmed.ncbi.nlm.nih.gov/32472114/) | Retained treatment-interaction input. First ten author names corrected against the bibliographic record. |
| Cox, 1972 | [Publisher](https://academic.oup.com/jrsssb/article/34/2/187/7027194), [original paper](https://web.stanford.edu/~lutian/coursepdf/cox1972paper.pdf), DOI 10.1111/j.2517-6161.1972.tb00899.x | Retained proportional-hazards regression method. |

Bibliographic existence checks do not certify every interpretation in older project notes. The main scientific results are supported by study artifacts and the executable claim/ledger checks. The retained supplement describes the all-gene Cox sensitivity accurately: apeglm estimates are differential-expression annotations, not its survival-test engine.

## Limitation-audit source checks, 2026-10-04

The [official GDC barcode documentation](https://docs.gdc.cancer.gov/Encyclopedia/pages/TCGA_Barcode/) identifies the two-character field after `TCGA-` as tissue source site. Stage 46 uses that field for collection-site baseline-hazard strata. It does not treat site as a measured technical batch. The same documentation defines the four-character plate field used by stage 49 as a technical-processing proxy, with full-rank designs checked locally.

The [DESeq2 primary source](https://github.com/thelovelab/DESeq2/blob/devel/R/core.R) implements median ratios and re-centers their geometric mean when a reference is supplied. The installed DESeq2 1.52.0 function was inspected directly and the behavior reproduced in `test_frozen_normalization.R`. A one-sample supplied-reference call returns factor one; the corrected helper retains the training scale and passes batch-invariance and depth-scaling tests. The live development source supports the mechanism; installed runtime behavior and study corrections are verified locally rather than assumed identical to a moving branch.

White and Royston's [primary imputation study](https://pmc.ncbi.nlm.nih.gov/articles/PMC2998703/) was consulted when defining the missing-covariate threat. No multiple-imputation result is claimed or citation added to imply that the eight deterministic completion scenarios implement that method.

## Paired-audit source checks, 2026-12-21

These sources support the comparison of the paired audits with standard prediction assessment. The bibliography was checked against the articles' publisher or repository records and PubMed. The last column records the primary material consulted.

| Citation | DOI | Supported use | Content checked |
| --- | --- | --- | --- |
| Airola et al., 2011, Comput Stat Data Anal 55(4):1828–1844 | 10.1016/j.csda.2010.11.018 | Pooling predictions across fits can bias binary AUC. Leave-pair-out fits one model for each held-out positive–negative pair. | Cross-validation methods and discussion in the [accepted manuscript](https://www.utupub.fi/server/api/core/bitstreams/f3f92ff6-7bbd-4122-9388-18dca9330521/content) |
| Montoya Perez et al., 2019, Stat Methods Med Res 28(10–11):2975–2991 | 10.1177/0962280218795190 | Cross-fit comparisons can bias binary AUC, and leave-pair-out compares scores from one fit per pair. | Introduction and methods in the [published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC6745617/pdf/) |
| Pencina et al., 2008, Stat Med 27(2):157–172 | 10.1002/sim.2929 | The original net reclassification improvement compares movement between risk categories after adding a marker to a baseline model. | [Original PubMed record](https://pubmed.ncbi.nlm.nih.gov/17569110/), [publisher abstract](https://onlinelibrary.wiley.com/doi/10.1002/sim.2929), and published article's reclassification methods. PMID 17671958 is a commentary. |
| Graf et al., 1999, Stat Med 18(17–18):2529–2545 | `10.1002/(SICI)1097-0258(19990915/30)18:17/18<2529::AID-SIM274>3.0.CO;2-5` | Censoring-adjusted prediction error for patient-specific survival probabilities. | [Publisher abstract and metadata](https://onlinelibrary.wiley.com/doi/abs/10.1002/%28SICI%291097-0258%2819990915/30%2918%3A17/18%3C2529%3A%3AAID-SIM274%3E3.0.CO%3B2-5). Gerds and Schumacher's abstract identifies Graf's weighting assumption. |
| Gerds and Schumacher, 2006, Biom J 48(6):1029–1040 | 10.1002/bimj.200610301 | The authors establish consistency for censoring-weighted Brier estimation under independent censoring and describe a modified estimator for conditional independence given covariates. | [Publisher abstract](https://onlinelibrary.wiley.com/doi/abs/10.1002/bimj.200610301) and [PubMed record](https://pubmed.ncbi.nlm.nih.gov/17240660/) |

The AUC papers motivate comparing scores from one fitted model. HYDRA applies that principle to survival concordance within existing test folds, with an offset example in `analysis/tests/test_within_fold.py`. The size and direction of any bias in the pooled HYDRA benchmark remain unknown. The reclassification paper provides context for baseline comparisons. HYDRA counts changes in pair ordering rather than changes in risk category. The Brier review was limited to the original abstracts and bibliographic records, so it establishes methodological precedent without validating HYDRA's implementation or its censoring assumptions.

## Round 2 source checks, 2026-12-22

These sources support the Round 2 related-work paragraph and the supplement. Bibliographic fields (authors, title, journal, volume, issue, pages or article number, DOI) were checked against each DOI's Crossref record on 2026-12-22. The last column records the primary material consulted for the supported use.

| Citation | DOI | Supported use | Content checked |
| --- | --- | --- | --- |
| Efron and Tibshirani, 1997, J Am Stat Assoc 92(438):548–560 | 10.1080/01621459.1997.10474007 | The leave-one-out bootstrap predicts the error at a point only from bootstrap samples that do not contain it, and a point enters a bootstrap sample with probability 1 − (1 − 1/n)^n ≈ 0.632. | Section 2 of the [published article](https://sites.stat.washington.edu/courses/stat527/s14/readings/EfronTibshirani_JASA_1997.pdf) (JSTOR reprint), pages 549–550. |
| Verweij and Van Houwelingen, 1994, Stat Med 13(23–24):2427–2436 | 10.1002/sim.4780132307 | Penalizing the Cox partial log-likelihood to stabilize coefficient estimates. | PubMed record (PMID 7701144) abstract: "instability of the estimated regression coefficients can be reduced by maximizing a penalized partial log-likelihood". Full text not consulted. |
| Vickers and Elkin, 2006, Med Decis Making 26(6):565–574 | 10.1177/0272989X06295361 | Net benefit is the true-positive proportion minus the false-positive proportion weighted by pt/(1 − pt), plotted against threshold probability with treat-all and treat-none strategies. | Abstract and "Application: Decision curve analysis" in the [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2577036/) (PMID 17099194). |
| Vickers, Cronin, Elkin and Gonen, 2008, BMC Med Inform Decis Mak 8:53 | 10.1186/1472-6947-8-53 | Decision curves have published extensions to censored data and bootstrap confidence intervals. | Abstract, background and "Confidence intervals for net benefits" in the [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC2611975/) (PMID 19036144). The censored-data method itself was not reviewed in detail. |

The manuscript cites these as precedents only. HYDRA's refit reports each draw's paired out-of-bag difference, not the .632+ estimator. Its decision curves use an inverse-probability-of-censoring-weighted net benefit, as in the [decision-curve note](R2_DECISION_CURVE.md), rather than reproducing the 2008 censored-data method. Its ridge fits use the solver documented in [R2_REFIT.md](R2_REFIT.md). The existing glmnet Cox citation (Simon et al., 2011) is reused for penalized Cox modeling. No citation was added for the cross-platform rank transfer. The transfer note documents that design and its limitations directly, and the manuscript makes no claim that the representation is an established cross-platform method.
