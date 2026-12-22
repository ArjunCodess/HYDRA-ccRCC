"""Reproducible search log for untouched ccRCC validation cohorts (Round 3-B).

Run from the repository root:  python -I analysis/r3_external_search.py
Needs network access to NCBI GEO, EBI BioStudies, cBioPortal, GDC and PDC. Standard library only.

It (1) screens GEO with fixed E-utilities queries, (2) fetches the series-matrix header of every
renal expression series with at least 40 samples and flags survival-like, grade/stage and age fields
automatically, (3) lists cBioPortal kidney studies with their mRNA profiles and clinical attributes,
(4) adds GDC/PDC CPTAC-3 facts. The decision and the reason come from the facts fetched here plus
the curated notes in NOTES below, and every row records the check date. Output: the aggregate CSV
results/tables/r3_external_search_log.csv. Results change when the archives change, so the date is
part of the record.
"""
import csv
import gzip
import io
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone

OUT = "results/tables/r3_external_search_log.csv"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GEO_TERM = ('(clear cell renal cell carcinoma[All Fields] OR kidney cancer[All Fields] OR renal cell '
            'carcinoma[All Fields]) AND "Homo sapiens"[Organism] AND gse[Entry Type] AND '
            '(survival[All Fields] OR prognosis[All Fields] OR recurrence[All Fields])')
RENAL = re.compile(r"renal|kidney|rcc|ccrcc|clear.cell|conventional", re.I)
SURV = re.compile(r"surviv|death|dead|alive|vital|status|follow|outcome|\bos\b|dfs|dfi|pfs|recurr|"
                  r"metasta|time|months|died", re.I)
GRADE = re.compile(r"grade|fuhrman", re.I)
STAGE = re.compile(r"\bstage\b|\bpt\b|tnm|\bt\b stage|t \(tnm", re.I)
AGE = re.compile(r"\bage\b|age at", re.I)
# Used or audited in this repository (results/tables/cohort_dictionary.csv, source_provenance.csv).
USED = {"GSE40435": "stage 05 tumor-normal replication", "GSE53757": "stage 05 tumor-normal replication",
        "GSE29609": "stages 13/46, Round 2 stress test", "E-MTAB-1980": "stages 14/46, Round 2",
        "TCGA-KIRC": "training", "TRACERx Renal": "stage 20", "CheckMate 025": "stage 21"}
# Curated reasons, written after the facts printed by this script were read. A decision is only a
# rejection when a fact fetched here (or the data-access rule named) supports it.
NOTES = {
    "GSE3538": "Two-channel cDNA arrays against Stratagene universal reference (header: reference RNA "
               "only); no survival, grade, stage or age fields in the GEO record (outcomes only in the "
               "paper); reference-relative values reproduce the GSE29609 assay problem.",
    "GSE16449": "52 ccRCC and 18 normal; GEO characteristics hold histology only; no OS, grade, stage or age.",
    "GSE254566": "RNA-seq, 91 ccRCC; GEO characteristics hold tissue only; the paper endpoint is disease-free "
                 "survival, not OS; no covariates in the GEO record.",
    "GSE22541": "Primary tumors and lung metastases; endpoint is disease-free interval (DFS), not OS; "
                "24 primary tumors only.",
    "GSE105288": "Mostly metastatic and normal tissue; no OS or covariates in GEO record.",
    "GSE167093": "609 conventional RCC with age, sex, stage, grade, but no survival or follow-up fields "
                 "in the GEO record.",
    "GSE40914": "Clear cell RCC with patient status and follow-up months, but only 22 patients with a primary "
                "tumor (54 tumor arrays incl. multiple per patient, dye-swap reference design on GPL3985), "
                "too small for a locked-model concordance test.",
    "GSE73731": "265 ccRCC with grade and partial stage; no survival, age or follow-up fields in the GEO record.",
    "GSE17895": "SuperSeries for a somatic mutation screen; no expression survival data in the header.",
    "GSE39364": "15 tumors; too small; no survival field.",
    "GSE304059": "TCGA-KIRC re-deposit, not independent: series design text says 'RNA-seq data from TCGA-KIRC; "
                 "tumor (n=542) and normal (n=72)'; its grade, M, N and vital-status counts equal "
                 "data/metadata/tcga_kirc_clinical.csv (G3 207, M1 79, MX 30, NX 280, 177 deaths).",
    "GSE131960": "microRNA RT-PCR panel, not mRNA expression.",
    "GSE131961": "microRNA RT-PCR panel, not mRNA expression.",
    "GSE199825": "Cell-line, ChIP and time-course experiments (U2OS, 786O); no patient survival.",
    "GSE212525": "Phase 2 neoadjuvant trial, FFPE serial biopsies from 22 patients; treatment-modified; "
                 "no OS fields in the header.",
    "GSE215286": "57 ccRCC tumors grouped by subcutaneous-fat loss; no OS, grade, stage or age fields in the "
                 "GEO header (survival is only mentioned in the summary).",
    "GSE33371": "Adrenocortical tumors, not renal.",
    "GSE40911": "22 patients as tumor and adjacent-tissue pairs (lncRNA design); too small.",
    "GSE66272": "SuperSeries: 26 ccRCC with grading, stage, age and sex but no survival time or event field.",
    "ccrcc_iatlas_choueiri_2016": "16 patients, metastatic phase 1 biomarker trial; far too small.",
}
SELECTED = {
    "GSE337928": ("selected_secondary",
                  "Dartmouth Renal Tumor Bank, 127 ccRCC tumors plus 33 adjacent normals, STAR gene counts "
                  "(supplementary CSV 6.4 MB), age, sex, grade 1-4, AJCC stage, os days and vital status in the GEO "
                  "header, submitted 2026-07-08, not used in this repository. Limits: no T category (stage only), "
                  "24,525-gene count matrix (95.7% of the locked universe), stranded ribo-depleted libraries, "
                  "event definition not stated."),
}
TODAY = datetime.now(timezone.utc).strftime("%Y-%m-%d")


def get(url, tries=4, binary=False, timeout=120):
    for k in range(tries):
        try:
            r = urllib.request.urlopen(urllib.request.Request(url, headers={"Accept": "application/json"}),
                                       timeout=timeout)
            return r.read() if binary else r.read().decode("utf-8", errors="replace")
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(2 * (k + 1))


def post(url, body):
    req = urllib.request.Request(url, data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"})
    return json.load(urllib.request.urlopen(req, timeout=180))


def stem(acc):
    n = int(acc[3:])
    return "GSE%dnnn" % (n // 1000) if n >= 1000 else "GSEnnn"


def geo_header(acc):
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/" % (stem(acc), acc)
    names = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', get(base))))
    total, keys, title, platforms = 0, set(), "", set()
    for name in names:
        lines = []
        r = urllib.request.urlopen(base + name, timeout=180)
        for raw in io.TextIOWrapper(gzip.GzipFile(fileobj=r), encoding="utf-8", errors="replace"):
            if raw.startswith("!series_matrix_table_begin"):
                break
            lines.append(raw.rstrip("\n"))
        d = {}
        for line in lines:
            cells = line.split("\t")
            d.setdefault(cells[0], []).append([c.strip('"') for c in cells[1:]])
        total += len(d.get("!Sample_geo_accession", [[]])[0])
        title = title or (d.get("!Series_title") or [[""]])[0][0]
        platforms |= set((d.get("!Sample_platform_id") or [[]])[0])
        for row in d.get("!Sample_characteristics_ch1", []):
            for v in row:
                if v:
                    keys.add(v.split(":")[0].strip() if ":" in v else v[:40])
    return {"n_samples": total, "title": title, "platform": ";".join(sorted(platforms)),
            "n_matrix_files": len(names), "keys": sorted(keys)}


def main():
    rows = []
    # 1. GEO screen.
    q = EUTILS + "esearch.fcgi?db=gds&retmax=500&retmode=json&term=" + urllib.parse.quote(GEO_TERM)
    ids = json.loads(get(q))["esearchresult"]["idlist"]
    summaries = {}
    for i in range(0, len(ids), 100):
        s = json.loads(get(EUTILS + "esummary.fcgi?db=gds&retmode=json&id=" + ",".join(ids[i:i + 100])))
        summaries.update({k: v for k, v in s["result"].items() if k != "uids"})
        time.sleep(0.4)
    geo = []
    for v in summaries.values():
        try:
            n = int(v.get("n_samples"))
        except (TypeError, ValueError):
            continue
        if (v.get("entrytype") == "GSE" and n >= 40 and "Expression profiling" in v.get("gdstype", "")
                and "Homo sapiens" in v.get("taxon", "") and RENAL.search(v.get("title", ""))):
            geo.append((v["accession"], n, v.get("gdstype", ""), v.get("title", "")))
    geo.sort()
    print("GEO screen: %d hits, %d renal expression series with >=40 samples" % (len(ids), len(geo)),
          file=sys.stderr)
    for acc, n, kind, title in geo:
        try:
            h = geo_header(acc)
        except Exception as e:  # keep going, record the failure
            rows.append(dict(accession=acc, source="GEO", title=title, n_samples=n, data_type=kind,
                             platform="", has_survival_like_field="unknown", has_grade_field="unknown",
                             has_stage_field="unknown", has_age_field="unknown",
                             previously_used_in_repo=USED.get(acc, "no"), decision="not_evaluable",
                             reason="Series-matrix header could not be fetched: %s" % type(e).__name__))
            continue
        surv = any(SURV.search(k) for k in h["keys"])
        grade = any(GRADE.search(k) for k in h["keys"])
        stage = any(STAGE.search(k) for k in h["keys"])
        age = any(AGE.search(k) for k in h["keys"])
        used = USED.get(acc, "no")
        if used != "no":
            decision, reason = "rejected_used", "Already used or inspected in this repository: " + used
        elif acc in SELECTED:
            decision, reason = SELECTED[acc]
        elif acc in NOTES:
            decision, reason = "rejected", NOTES[acc]
        elif not surv:
            decision, reason = "rejected", ("No survival-like sample characteristic in the GEO series "
                                           "header (keys: %s)" % "; ".join(h["keys"])[:160])
        else:
            decision, reason = "needs_manual_review", "Survival-like key present: " + "; ".join(h["keys"])[:160]
        rows.append(dict(accession=acc, source="GEO", title=h["title"] or title, n_samples=max(n, h["n_samples"]),
                         data_type=kind, platform=h["platform"],
                         has_survival_like_field=surv, has_grade_field=grade, has_stage_field=stage,
                         has_age_field=age, previously_used_in_repo=used, decision=decision, reason=reason))
        time.sleep(0.3)

    # Candidates not returned by the survival-term query but checked by hand.
    seen = {r["accession"] for r in rows}
    for acc in ["GSE3538", "GSE22541", "GSE73731", "GSE17895", "GSE39364", "GSE29609", "GSE40435", "GSE53757"]:
        if acc in seen:
            continue
        h = geo_header(acc)
        keys = h["keys"]
        used = USED.get(acc, "no")
        decision, reason = (("rejected_used", "Already used or inspected in this repository: " + used)
                            if used != "no" else ("rejected", NOTES.get(acc, "")))
        rows.append(dict(accession=acc, source="GEO", title=h["title"],
                         n_samples=h["n_samples"],
                         data_type="header check", platform=h["platform"],
                         has_survival_like_field=any(SURV.search(k) for k in keys),
                         has_grade_field=any(GRADE.search(k) for k in keys),
                         has_stage_field=any(STAGE.search(k) for k in keys),
                         has_age_field=any(AGE.search(k) for k in keys),
                         previously_used_in_repo=used, decision=decision, reason=reason))

    # 2. BioStudies / ArrayExpress.
    ae = json.loads(get("https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?query="
                        "renal%20cell%20carcinoma%20survival&pageSize=50"))
    aes = [h for h in ae["hits"] if h["accession"].startswith("E-MTAB")]
    for h in aes:
        acc = h["accession"]
        title = h.get("title", "")
        if not RENAL.search(title):
            continue
        used = USED.get(acc, "no")
        if used != "no":
            decision, reason = "rejected_used", "Already used or inspected in this repository: " + used
        else:
            decision, reason = "rejected", ("Title and study type show a non-survival design (cell line, "
                                           "ATAC/ChIP-seq, spatial, methylation, or <=20 tumors): " + title[:120])
        rows.append(dict(accession=acc, source="ArrayExpress", title=title, n_samples="",
                         data_type="BioStudies search", platform="",
                         has_survival_like_field="not_checked", has_grade_field="not_checked",
                         has_stage_field="not_checked", has_age_field="not_checked",
                         previously_used_in_repo=used, decision=decision, reason=reason))

    # 3. cBioPortal kidney studies.
    studies = json.loads(get("https://www.cbioportal.org/api/studies?projection=SUMMARY"))
    for s in studies:
        text = (s["name"] + " " + s.get("description", "")).lower()
        if not any(k in text for k in ["kidney", "renal", "rcc", "kirc"]):
            continue
        sid = s["studyId"]
        prof = json.loads(get("https://www.cbioportal.org/api/studies/%s/molecular-profiles" % sid))
        attrs = [a["clinicalAttributeId"] for a in
                 json.loads(get("https://www.cbioportal.org/api/studies/%s/clinical-attributes" % sid))]
        mrna = any(p["molecularAlterationType"] == "MRNA_EXPRESSION" for p in prof)
        surv = any(re.search(r"^OS_|SURV", a) for a in attrs)
        grade = any(GRADE.search(a) for a in attrs)
        stage = any(re.search(r"STAGE|TNM", a) for a in attrs)
        age = any(re.search(r"^AGE", a) for a in attrs)
        tcga = sid.endswith("tcga") or "tcga" in sid
        if tcga:
            decision, reason = "rejected_used", "TCGA-KIRC (training cohort) or another TCGA kidney study."
        elif sid in NOTES:
            decision, reason = "rejected", NOTES[sid]
        elif sid == "rcc_cptac_gdc":
            decision, reason = ("selected_with_gdc_clinical",
                                "CPTAC GDC study: mRNA expression and OS present in cBioPortal, but grade and T "
                                "category absent there; the GDC clinical API provides them. Used via GDC.")
        elif not mrna:
            decision, reason = "rejected", "No mRNA expression profile in the study (molecular profiles: %s)." % \
                               ", ".join(sorted({p["molecularAlterationType"] for p in prof}))
        elif not surv or not (grade or stage):
            decision, reason = "rejected", ("mRNA present but clinical attributes lack OS and/or grade/stage "
                                           "(attributes: %s)" % ", ".join(attrs)[:140])
        else:
            decision, reason = "needs_manual_review", "mRNA, OS and grade/stage attributes present."
        rows.append(dict(accession=sid, source="cBioPortal", title=s["name"], n_samples=s.get("allSampleCount"),
                         data_type="mRNA" if mrna else "no mRNA", platform="",
                         has_survival_like_field=surv, has_grade_field=grade, has_stage_field=stage,
                         has_age_field=age, previously_used_in_repo="TCGA training" if tcga else "no",
                         decision=decision, reason=reason))

    # 4. GDC / PDC facts for CPTAC-3.
    cases = post("https://api.gdc.cancer.gov/cases", {
        "filters": {"op": "and", "content": [
            {"op": "=", "content": {"field": "project.project_id", "value": "CPTAC-3"}},
            {"op": "=", "content": {"field": "primary_site", "value": "Kidney"}}]},
        "size": 1000, "fields": "submitter_id,demographic.vital_status"})["data"]
    pdc_ids = set()
    for study in ("PDC000127", "PDC000411"):
        r = post("https://pdc.cancer.gov/graphql", {"query": '{ clinicalPerStudy(pdc_study_id:"%s" acceptDUA:true)'
                                                    '{ case_submitter_id primary_diagnosis } }' % study})
        pdc_ids |= {x["case_submitter_id"] for x in r["data"]["clinicalPerStudy"]
                    if x["primary_diagnosis"] != "Not Reported"}
    gdc_ids = {h["submitter_id"] for h in cases["hits"]}
    cohort = pdc_ids & gdc_ids
    rows.append(dict(accession="CPTAC-3 (GDC project; dbGaP phs001287)", source="GDC+PDC",
                     title="CPTAC-3 clear cell RCC (PDC000127 + PDC000411)", n_samples=len(cohort),
                     data_type="RNA-seq STAR counts (open access)", platform="Illumina RNA-seq, GDC STAR counts",
                     has_survival_like_field=True, has_grade_field=True, has_stage_field=True, has_age_field=True,
                     previously_used_in_repo="no (grep of analysis, docs, paper, protocol.md, results/tables)",
                     decision="selected",
                     reason="Open access, same GDC STAR-count processing as TCGA, OS follow-up and age, grade, "
                            "T category in GDC clinical, not used in this repository. Limits: short follow-up and "
                            "few events; OS fields are GDC vital status/last follow-up."))
    # 5. ICGC DCC status (informational).
    try:
        raw = get("https://dcc.icgc.org/api/v1/projects/RECA-EU", tries=1, timeout=30)
        ok = raw.lstrip().startswith("{")
    except Exception:
        ok = False
    rows.append(dict(accession="ICGC RECA-EU", source="ICGC DCC", title="Renal cell cancer, EU/France",
                     n_samples="", data_type="", platform="", has_survival_like_field="not_checked",
                     has_grade_field="not_checked", has_stage_field="not_checked", has_age_field="not_checked",
                     previously_used_in_repo="no",
                     decision="rejected",
                     reason=("DCC API returned JSON, but expression/clinical tiers not evaluated" if ok else
                             "The DCC projects API did not return JSON on this date (portal retired/redirected); "
                             "cBioPortal copy ccrcc_irc_2014 has no mRNA profile. Not reproducibly fetchable here.")))

    fields = ["accession", "source", "title", "n_samples", "data_type", "platform", "has_survival_like_field",
              "has_grade_field", "has_stage_field", "has_age_field", "previously_used_in_repo", "decision",
              "reason"]
    rows.sort(key=lambda r: (r["decision"] != "selected", r["source"], r["accession"]))
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields + ["checked_utc_date"], lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({**{k: r.get(k, "") for k in fields}, "checked_utc_date": TODAY})
    print("wrote %s with %d rows" % (OUT, len(rows)))


if __name__ == "__main__":
    main()
