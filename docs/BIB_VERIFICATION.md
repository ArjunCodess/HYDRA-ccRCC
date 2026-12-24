# Bibliography verification (Round 3, package R3-E)

Scope: every entry in `paper/references.bib`, checked on 2026-12-22.

## Method

- **Crossref** (`api.crossref.org/works/<DOI>`): title, author list and order, container title, year, volume, issue and pages, compared with each bib entry. Authors were compared name by name in order. Entries that end in `and others` were compared on the authors they list.
- **PubMed** (E-utilities `esearch` on `"<DOI>"[AID]`, then `esummary`): an independent record for the PMID, title, journal, volume, issue and pages.
- **Web search** for the four items with no PMID (Cox 1972, Airola 2011, Efron and Tibshirani 1997, Harrell 1982) and for the Harrell book edition and place.
- **Compile check**: `references.bib` was built with `pdflatex`, `bibtex` (`plainnat`) and `pdflatex` twice on `main.tex`, in a scratch copy under `tmp/bibcheck-r3e/`. `paper/` outputs were not touched. A second scratch document used `\nocite{*}`. Result: BibTeX exit 0 with no warnings, 0 undefined citations and 0 overfull boxes.
- "Verified" means that every field in the bib entry matched the sources above. Nothing was added from memory without a matching source record.

## Summary

| Item | Count |
|---|---|
| Original entries | 29 |
| Original entries fully verified | 29 |
| Original entries with a factual metadata error | 0 |
| Original entries with a rendering fix (title case protection) | 9 |
| Original entries unverifiable | 0 |
| New verified entries added (for later citation) | 10 |
| Total entries now | 39 |
| Cite keys used in `main.tex` and `supplement.tex` | 22, and all 22 resolve |

Unused original entries (kept, not deleted): `tcga_kirc_2013`, `barrett_geo_2013`, `subramanian_gsea_2005`, `vhl_hif_review_2024`, `gerlinger_multiregion_2012`, `motzer_checkmate214_2018`, `tannir_sarcomatoid_2021`.
None of the 10 new entries is cited yet.

## Original entries

PMID "none" means PubMed has no record for the DOI. The entry was then verified by Crossref plus a web source.

| Key | Verified? | Source / identifier | Changes made |
|---|---|---|---|
| `tcga_kirc_2013` | Yes | Crossref and PubMed. DOI 10.1038/nature12222, PMID 23792563 | None. Unused. |
| `love_deseq2_2014` | Yes | DOI 10.1186/s13059-014-0550-8, PMID 25516281 | Title: `{RNA-seq}`, `{DESeq2}` protected so `plainnat` does not lowercase them. |
| `ritchie_limma_2015` | Yes | DOI 10.1093/nar/gkv007, PMID 25605792 | Title: `{RNA}-sequencing`. |
| `subramanian_gsea_2005` | Yes | DOI 10.1073/pnas.0506580102, PMID 16199517 | None. Unused. |
| `colaprico_tcgabiolinks_2016` | Yes | DOI 10.1093/nar/gkv1507, PMID 26704973. Vol. 44 is the 2016 print year. | Title: `{TCGAbiolinks}`, `{R}`, `{Bioconductor}`, `{TCGA}` protected. |
| `barrett_geo_2013` | Yes | DOI 10.1093/nar/gks1193, PMID 23193258. Online Nov 2012, vol. 41 Jan 2013. | Title: `{NCBI} {GEO}` protected, `---update` dash. Unused. |
| `brooks_clearcode34_2014` | Yes | DOI 10.1016/j.eururo.2014.02.035, PMID 24613583. All 15 authors match. | None. |
| `simon_glmnet_cox_2011` | Yes | DOI 10.18637/jss.v039.i05, PMID 27065756. Pages 1-13 from PubMed. | None. |
| `cox_1972` | Yes | Crossref DOI 10.1111/j.2517-6161.1972.tb00899.x. PMID none. Web search confirmed JRSS B 34(2). | None. **Page range note:** Crossref and Wiley give 187-202 (paper only). JSTOR cites 187-220 (paper plus discussion). The bib keeps 187-202. |
| `zhu_apeglm_2019` | Yes | DOI 10.1093/bioinformatics/bty895, PMID 30395178. Online 2018, vol. 35 Jun 2019. | None. |
| `aran_purity_2015` | Yes | DOI 10.1038/ncomms9971, PMID 26634437 | None. |
| `vhl_hif_review_2024` | Yes, but **the key's year is wrong** | DOI 10.1038/s41591-020-1093-z, PMID 33020645. Choueiri and Kaelin, Nat Med 26(10):1519-1530, **2020**. | Title: `{HIF2}--{VEGF}`. The key says 2024 but the entry is correct (2020). The key is kept so citations do not break, and a `%` comment flags it. Unused. |
| `leek_sva_2012` | Yes | DOI 10.1093/bioinformatics/bts034, PMID 22257669 | None. |
| `gerlinger_multiregion_2012` | Yes | DOI 10.1056/NEJMoa1113205, PMID 22397650. All 30 authors match. | None. Unused. |
| `fernandez_sanroman_tracerx_2025` | Yes | DOI 10.1158/2159-8290.CD-24-0499, PMID 39774619. Vol. 15(3) pp. 530-552 per Crossref. PubMed shows the early-access page range OF1-OF23. | Title: `{ccRCC}`, `{TRACERx}` protected. |
| `motzer_checkmate214_2018` | Yes | DOI 10.1056/NEJMoa1712126, PMID 29562145 | None. Unused. |
| `tannir_sarcomatoid_2021` | Yes | DOI 10.1158/1078-0432.CCR-20-2063, PMID 32873572 | None. Unused. |
| `braun_checkmate_2020` | Yes | DOI 10.1038/s41591-020-0839-y, PMID 32472114 | None. |
| `mcshane_remark_2005` | Yes | DOI 10.1038/sj.bjc.6602678, PMID 16106245. Crossref also lists the group author "Statistics Subcommittee of the NCI-EORTC Working Group on Cancer Diagnostics". | Title: `({REMARK})` protected. |
| `simon_pitfalls_2003` | Yes | DOI 10.1093/jnci/95.1.14, PMID 12509396 | Title: `{DNA}` protected. |
| `airola_cv_auc_2011` | Yes | Crossref DOI 10.1016/j.csda.2010.11.018. PMID none. Web search: dblp, RePEc and the University of Turku repository confirm CSDA 55(4):1828-1844. | None. |
| `montoya_perez_tlpo_2019` | Yes | DOI 10.1177/0962280218795190, PMID 30126322 | None. |
| `pencina_reclassification_2008` | Yes | DOI 10.1002/sim.2929, PMID 17569110. Online 2007, vol. 27 2008. | None. |
| `graf_brier_1999` | Yes | DOI 10.1002/(SICI)1097-0258(19990915/30)18:17/18<2529::AID-SIM274>3.0.CO;2-5, PMID 10474158 | None. |
| `gerds_brier_2006` | Yes | DOI 10.1002/bimj.200610301, PMID 17240660 | None. |
| `efron_tibshirani_632_1997` | Yes | Crossref DOI 10.1080/01621459.1997.10474007. PMID none. Web search confirmed JASA 92(438):548-560. The JSTOR DOI is 10.2307/2965703. | Title: `{.632+}` protected. |
| `verweij_penalized_cox_1994` | Yes | DOI 10.1002/sim.4780132307, PMID 7701144 | None. |
| `vickers_dca_2006` | Yes | DOI 10.1177/0272989X06295361, PMID 17099194 | None. |
| `vickers_dca_extensions_2008` | Yes | DOI 10.1186/1472-6947-8-53, PMID 19036144 | None. |

## New verified entries (not yet cited)

| Key | Verified? | Source / identifier | Notes |
|---|---|---|---|
| `frank_ssign_2002` | Yes | Crossref and PubMed. DOI 10.1016/S0022-5347(05)64153-5, PMID 12441925. J Urol 168(6):2395-2400. | SSIGN score. |
| `leibovich_progression_2003` | Yes | DOI 10.1002/cncr.11234, PMID 12655523. Cancer 97(7):1663-1671. | The Leibovich score paper. Its title does not contain the word "score". |
| `collins_tripod_2015` | Yes | DOI 10.7326/M14-0697, PMID 25560714. Ann Intern Med 162(1):55-63. | The same statement was co-published in BMJ (DOI 10.1136/bmj.g7594, PMID 25569120). Only the Annals version was added. |
| `collins_tripod_ai_2024` | Yes | DOI 10.1136/bmj-2023-078378, PMID 38626948. BMJ 385:e078378. | The first 12 of 34 authors are listed, then `and others`. |
| `wolff_probast_2019` | Yes | DOI 10.7326/M18-1376, PMID 30596875. Ann Intern Med 170(1):51-58. | The group author "PROBAST Group" is omitted. The companion explanation and elaboration paper is DOI 10.7326/M18-1377 (Moons et al.), not added. |
| `harrell_multivariable_1996` | Yes | DOI 10.1002/(SICI)1097-0258(19960229)15:4<361::AID-SIM168>3.0.CO;2-4, PMID 8668867. Stat Med 15(4):361-387. | Source for the optimism-corrected bootstrap and validation. |
| `harrell_yield_1982` | Yes | Crossref DOI 10.1001/jama.1982.03320430047030. PMID none. Crossref lists only the first author. The five-author list (Harrell, Califf, Pryor, Lee, Rosati) and pages 2543-2546 come from Duke Scholars and scilit via web search. | Original Harrell C paper. |
| `harrell_rms_2015` | Yes | Crossref DOI 10.1007/978-3-319-19425-7 (eBook). Web search: Springer lists the 2nd edition (hardcover ISBN 978-3-319-19424-0) as Springer, Cham, 2015. | Textbook source for optimism-corrected bootstrap and Harrell C. |
| `uno_cstat_2011` | Yes | DOI 10.1002/sim.4154, PMID 21484848. Stat Med 30(10):1105-1117. | Uno C. |
| `steyerberg_performance_2010` | Yes | DOI 10.1097/EDE.0b013e3181c30fb2, PMID 20010215. Epidemiology 21(1):128-138. | Optional framework paper for performance measures. |

Already present for the requested topics: TCGA KIRC (`tcga_kirc_2013`), decision curve analysis (`vickers_dca_2006`, `vickers_dca_extensions_2008`), .632+ (`efron_tibshirani_632_1997`), glmnet Cox (`simon_glmnet_cox_2011`) and Graf 1999 Brier weights (`graf_brier_1999`, plus `gerds_brier_2006`).

## Round 4 additions (checked 2026-12-24)

| Key | Verified? | Source / identifier | Notes |
|---|---|---|---|
| `liu_tcga_cdr_2018` | Yes | Crossref DOI 10.1016/j.cell.2018.02.052. Cell 173(2):400-416.e11. PMID not checked. | TCGA Clinical Data Resource (DSS, PFI). The first 8 authors are listed, then `and others`. |
| `scelo_recaeu_2014` | Yes | Crossref DOI 10.1038/ncomms6135. Nat Commun 5:5135. PMID not checked. | Published description of the RECA-EU (CAGEKID) cohort. The first 8 authors are listed, then `and others`. |
| `venet_random_2011` | Yes | Crossref DOI 10.1371/journal.pcbi.1002240. PLoS Comput Biol 7(10):e1002240. PMID not checked. | Random-signature comparisons. |

## Not added, because I could not verify a usable record

No requested item was left out because it was unverifiable. No separate Efron-1983 or Harrell-textbook-chapter entries were created.

## Notes for the manuscript and README owners

- `vhl_hif_review_2024` has a misleading key (the paper is 2020). Rename it only together with any citation of it.
- Seven original entries are never cited (listed above). BibTeX does not print uncited entries, so they cost nothing.
- Titles now carry brace protection for acronyms. The compiled bibliography shows `{DESeq2}`, `{TRIPOD+AI}` and similar with their intended capitalisation.
- Other `.tex` files could not introduce additional `\cite` keys: a grep of `paper/*.tex` and the analysis scripts found only the 22 keys listed in the summary.
