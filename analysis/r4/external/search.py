"""Round 4 extension of the ccRCC accession search log (WP6).

Run from the repository root:  python -I analysis/r4/external/search.py
Network access to NCBI GEO, EBI BioStudies and Europe PMC, GDC, the ICGC open object store, cBioPortal
and the EGA metadata API. Standard library only. Downloaded text is parsed, never executed.

Only field *names* are read from GEO sample records and ArrayExpress SDRF files; no outcome value is
read. The log is a dated snapshot, so it changes when the archives change.

Output: results/tables/r4_external_search_log.csv. Round 3 rows are carried forward (re-verified where
the archive offers a metadata call) and are never edited; a row that Round 4 overturns is marked in
`superseded_by`.
"""
import concurrent.futures as cf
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

R3_LOG = "results/tables/r3_external_search_log.csv"
OUT = "results/tables/r4_external_search_log.csv"
TODAY = datetime.now(timezone.utc).strftime("%Y-%m-%d")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GEO_TERM = ('("renal cell carcinoma"[All Fields] OR "kidney cancer"[All Fields] OR ccRCC[All Fields] OR '
            '"renal clear cell"[All Fields] OR "kidney neoplasms"[All Fields] OR "kidney tumor"[All Fields]) '
            'AND "Homo sapiens"[Organism] AND gse[Entry Type]')
AE_QUERIES = ["renal cell carcinoma", "kidney cancer", "clear cell renal", "kidney carcinoma"]
ICGC = "https://object.genomeinformatics.org/icgc25k-open/"
CBIOPORTAL = "https://www.cbioportal.org/api/studies?projection=SUMMARY"
DATAHUB = "https://api.github.com/repos/cBioPortal/datahub/contents/public"
RENAL = re.compile(r"renal|kidney|rcc|ccrcc|nephrec", re.I)
SURVIVAL = re.compile(r"surviv|death|dead|alive|vital|deceas|follow|\bos\b|os[ _.(]|overall|died|futime|"
                      r"fustat|censor|months", re.I)
GRADE = re.compile(r"grade|fuhrman", re.I)
STAGE = re.compile(r"\bstage\b|\bpt\b|tnm|t[ _]stage|t \(tnm", re.I)
AGE = re.compile(r"\bage\b|age at", re.I)
USED = {"GSE40435": "stage 05 tumor-normal replication", "GSE53757": "stage 05 tumor-normal replication",
        "GSE29609": "stages 13/46, Round 2, Round 3", "E-MTAB-1980": "stages 14/46, Round 2, Round 3",
        "GSE337928": "Round 3 evaluation"}
FIELDS = ["accession", "source", "title", "n_samples", "data_type", "platform", "has_survival_like_field",
          "has_grade_field", "has_stage_field", "has_age_field", "previously_used_in_repo", "decision",
          "reason", "metadata_url", "search_round", "verified_round4", "superseded_by", "checked_utc_date"]

# Curated reasons, written after reading the facts this script fetches.
GEO_NOTES = {
    "GSE10927": "Adrenocortical tumors, not renal (has follow-up fields).",
    "GSE167573": "TFE3-translocation renal cell carcinoma and adjacent normal, not clear cell (has OS fields).",
    "GSE143630": "Endpoint is metastatic progression; no overall survival time or death field.",
    "GSE155209": "Endpoint is metastatic progression; no overall survival time or death field.",
    "GSE155210": "Endpoint is metastatic progression; no overall survival time or death field.",
    "GSE193321": "Erythropoietin-producing cell study; not a tumour survival cohort.",
}
AE_NOTES = {
    "E-MTAB-3218": "Biopsies of metastatic ccRCC before and on nivolumab (trial CA209-009), expression arrays; "
                   "OS column, but no age, grade or T category column in the SDRF. Incompatible with the locked "
                   "clinical model.",
    "E-MTAB-10592": "Tumour expression array with survival time, but metastatic VEGFR-TKI-treated patients, no "
                    "grade or T category, and the vital field is coded 'no or censored', which does not separate "
                    "deaths from censoring. Incompatible with the locked clinical model.",
    "E-MTAB-10586": "microRNA sequencing only (no mRNA), treated metastatic patients; no grade or T category.",
    "E-MTAB-3267": "Sunitinib-treated metastatic series: progression-free survival only; no overall survival, "
                   "grade or T category.",
    "E-MTAB-3269": "Genotyping array; no expression.",
    "E-MTAB-3274": "Methylation array; no expression.",
    "E-MTAB-9380": "microRNA sequencing only; no mRNA expression (has survival fields).",
    "E-MTAB-3580": "Rhabdomyosarcoma, not a kidney tumour (has survival fields).",
    "E-MTAB-659": "Adrenocortical tumors, not renal (has follow-up fields).",
}


def get(url, tries=5, timeout=120, data=None, headers=None):
    head = {"Accept": "application/json", "User-Agent": "research-metadata-client"}
    head.update(headers or {})
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=head),
                                        timeout=timeout) as response:
                return response.read().decode("utf-8", errors="replace")
        except Exception:
            if attempt == tries - 1:
                raise
            time.sleep(3 * (attempt + 1))


def post_json(url, body):
    return json.loads(get(url, data=json.dumps(body).encode(), headers={"Content-Type": "application/json"}))


def row(**kw):
    out = {k: "" for k in FIELDS}
    out.update(previously_used_in_repo="no", search_round="4", verified_round4="yes", checked_utc_date=TODAY)
    out.update(kw)
    return out


def flags(keys):
    return dict(has_survival_like_field=any(SURVIVAL.search(k) for k in keys),
                has_grade_field=any(GRADE.search(k) for k in keys),
                has_stage_field=any(STAGE.search(k) for k in keys),
                has_age_field=any(AGE.search(k) for k in keys))


# ---- GEO -----------------------------------------------------------------------------------------------
def geo_url(acc):
    return "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + acc


def geo_keys(acc):
    stem = "GSE%snnn" % (acc[3:-3] if len(acc) > 6 else "")
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/matrix/" % (stem, acc)
    names = sorted(set(re.findall(r'href="([^"]+_series_matrix\.txt\.gz)"', get(base))))
    if not names:
        raise RuntimeError("no series matrix")
    keys, platforms = set(), set()
    for name in names:
        for attempt in range(4):
            try:
                with urllib.request.urlopen(base + name, timeout=120) as response:
                    for line in io.TextIOWrapper(gzip.GzipFile(fileobj=response), encoding="utf-8",
                                                 errors="replace"):
                        if line.startswith("!series_matrix_table_begin"):
                            break
                        cells = [c.strip('"') for c in line.rstrip("\n").split("\t")]
                        if cells[0].startswith("!Sample_characteristics_ch"):
                            keys |= {c.split(":")[0].strip().lower() for c in cells[1:] if ":" in c}
                        elif cells[0] == "!Sample_platform_id":
                            platforms |= set(cells[1:])
                break
            except Exception:
                if attempt == 3:
                    raise
                time.sleep(3 * (attempt + 1))
    return sorted(keys), ";".join(sorted(platforms))


def geo_rows(known):
    found = json.loads(get(EUTILS + "esearch.fcgi?db=gds&retmax=10000&retmode=json&term=" +
                           urllib.parse.quote(GEO_TERM)))["esearchresult"]
    summaries = {}
    for i in range(0, len(found["idlist"]), 200):
        part = json.loads(get(EUTILS + "esummary.fcgi?db=gds&retmode=json&id=" +
                              ",".join(found["idlist"][i:i + 200])))["result"]
        summaries.update({k: v for k, v in part.items() if k != "uids"})
        time.sleep(0.4)
    series = []
    for v in summaries.values():
        try:
            n = int(v.get("n_samples"))
        except (TypeError, ValueError):
            continue
        if (v.get("entrytype") == "GSE" and n >= 40 and "Expression profiling" in v.get("gdstype", "")
                and "Homo sapiens" in v.get("taxon", "")
                and RENAL.search(v.get("title", "") + " " + v.get("summary", ""))):
            series.append((v["accession"], n, v.get("title", ""), v.get("gdstype", "")))
    series.sort()
    new = [s for s in series if s[0] not in known]
    print("GEO: %d hits, %d renal expression series with >=40 samples, %d new" %
          (int(found["count"]), len(series), len(new)), file=sys.stderr)

    def one(s):
        acc, n, title, kind = s
        base = dict(accession=acc, source="GEO", title=title, n_samples=n, data_type=kind, metadata_url=geo_url(acc),
                    previously_used_in_repo=USED.get(acc, "no"))
        try:
            keys, platform = geo_keys(acc)
        except Exception as e:
            return row(**base, decision="not_evaluable", verified_round4="no",
                       reason="Series-matrix header could not be fetched (%s)." % type(e).__name__)
        f = flags(keys)
        if acc in USED:
            decision, reason = "rejected_used", "Already used in this repository: " + USED[acc]
        elif acc in GEO_NOTES:
            decision, reason = "rejected", GEO_NOTES[acc]
        elif not f["has_survival_like_field"]:
            decision, reason = "rejected", ("No survival time or event field in the GEO sample records (fields: %s)."
                                           % ("; ".join(keys)[:150] or "none"))
        else:
            decision, reason = "needs_manual_review", "Survival-like field: " + "; ".join(keys)[:150]
        return row(**base, platform=platform, decision=decision, reason=reason, **f)

    with cf.ThreadPoolExecutor(4) as pool:
        return list(pool.map(one, new))


# ---- ArrayExpress (BioStudies) ------------------------------------------------------------------------
def ae_url(acc):
    return "https://www.ebi.ac.uk/biostudies/arrayexpress/studies/" + acc


def ae_rows(known):
    titles = {}
    for query in AE_QUERIES:
        page = 1
        while True:
            r = json.loads(get("https://www.ebi.ac.uk/biostudies/api/v1/arrayexpress/search?pageSize=100&page=%d&query=%s"
                               % (page, urllib.parse.quote('"%s"' % query))))
            for hit in r["hits"]:
                titles[hit["accession"]] = hit.get("title", "")
            if page * 100 >= r.get("totalHits", 0) or not r["hits"]:
                break
            page += 1
    # E-GEOD records mirror GEO series, which are screened above.
    own = sorted(a for a in titles if not a.startswith("E-GEOD") and a not in known)
    print("ArrayExpress: %d hits, %d screened (GEO mirrors and Round 3 rows excluded)" % (len(titles), len(own)),
          file=sys.stderr)

    def one(acc):
        base = dict(accession=acc, source="ArrayExpress", title=titles[acc], metadata_url=ae_url(acc),
                    previously_used_in_repo=USED.get(acc, "no"))
        try:
            study = json.dumps(json.loads(get("https://www.ebi.ac.uk/biostudies/api/v1/studies/" + acc)))
            kinds = sorted(set(re.findall(r'"name": "Study type", "value": "([^"]+)"', study)))
            files = re.findall(r'"path": "([^"]+\.sdrf\.txt)"', study)
            columns, n = [], ""
            if files:
                text = get("https://www.ebi.ac.uk/biostudies/files/%s/%s" % (acc, urllib.parse.quote(files[0])))
                lines = text.rstrip("\n").split("\n")
                columns = [c for c in lines[0].rstrip("\r").split("\t") if re.match(r"(Characteristics|Factor)", c)]
                n = len({line.split("\t")[0] for line in lines[1:]})
        except Exception as e:
            return row(**base, decision="not_evaluable", verified_round4="no",
                       reason="Study record or SDRF could not be fetched (%s)." % type(e).__name__)
        names = [re.sub(r"^[^\[]*\[|\]$", "", c) for c in columns]
        f = flags(names)
        kind = "; ".join(kinds)
        if acc in USED:
            decision, reason = "rejected_used", "Already used in this repository: " + USED[acc]
        elif acc in AE_NOTES:
            decision, reason = "rejected", AE_NOTES[acc]
        elif not RENAL.search(titles[acc]):
            decision, reason = "rejected", "Full-text search hit; the study title does not concern kidney tumours."
        elif not columns:
            decision, reason = "rejected", "No SDRF sample table, so no sample-level survival field is available."
        elif not f["has_survival_like_field"]:
            decision, reason = "rejected", "No survival time or event column in the SDRF."
        else:
            decision, reason = "needs_manual_review", "Survival-like SDRF column: " + "; ".join(names)[:150]
        return row(**base, n_samples=n, data_type=kind, decision=decision, reason=reason, **f)

    with cf.ThreadPoolExecutor(5) as pool:
        return list(pool.map(one, own))


# ---- GDC ------------------------------------------------------------------------------------------------
def gdc_rows():
    kidney = {"op": "=", "content": {"field": "primary_site", "value": "Kidney"}}
    cases = post_json("https://api.gdc.cancer.gov/cases",
                      {"filters": kidney, "facets": "project.project_id", "size": 0})
    out = []
    for bucket in sorted(cases["data"]["aggregations"]["project.project_id"]["buckets"], key=lambda b: b["key"]):
        project = bucket["key"]
        files = post_json("https://api.gdc.cancer.gov/files", {"size": 0, "filters": {"op": "and", "content": [
            {"op": "=", "content": {"field": "cases.project.project_id", "value": project}},
            {"op": "=", "content": {"field": "cases.primary_site", "value": "Kidney"}},
            {"op": "=", "content": {"field": "analysis.workflow_type", "value": "STAR - Counts"}},
            {"op": "=", "content": {"field": "access", "value": "open"}}]}})["data"]["pagination"]["total"]
        facets = post_json("https://api.gdc.cancer.gov/cases", {"size": 0, "facets": "diagnoses.morphology", "filters": {
            "op": "and", "content": [{"op": "=", "content": {"field": "project.project_id", "value": project}}, kidney]}})
        morphology = {b["key"]: b["doc_count"] for b in facets["data"]["aggregations"]["diagnoses.morphology"]["buckets"]}
        clear = morphology.get("8310/3", 0)
        if project.startswith("TCGA-"):
            decision, reason = "rejected_used", "TCGA (training cohort or another TCGA study)."
        elif project == "CPTAC-3":
            decision, reason = "rejected_used", "Evaluated in Round 3."
        elif project.startswith(("TARGET-", "MP2PRT-")):
            decision, reason = "rejected", "Paediatric programme (TARGET or MP2PRT), not adult ccRCC."
        elif files == 0:
            decision, reason = "rejected", "No open STAR-count expression files."
        else:
            decision, reason = "rejected", "Only %d kidney cases, %d coded clear cell (8310/3): too few." % (
                bucket["doc_count"], clear)
        out.append(row(accession=project, source="GDC", title="GDC project %s, primary site Kidney" % project,
                       n_samples=bucket["doc_count"], data_type="%d open STAR-count files" % files,
                       decision=decision, reason=reason,
                       previously_used_in_repo="yes" if decision == "rejected_used" else "no",
                       metadata_url="https://portal.gdc.cancer.gov/projects/" + project))
    return out


# ---- ICGC -----------------------------------------------------------------------------------------------
# The store answers in JSON to the default Accept header of get(), so XML is requested explicitly.
XML = {"Accept": "application/xml"}


def icgc_keys(prefix):
    token, keys = None, []
    while True:
        query = {"list-type": "2", "prefix": prefix}
        if token:
            query["continuation-token"] = token
        text = get(ICGC + "?" + urllib.parse.urlencode(query), headers=XML)
        keys += re.findall(r"<Key>([^<]+)</Key>", text)
        match = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", text)
        if not match:
            return keys
        token = match.group(1)


def icgc_rows():
    listing = get(ICGC + "?list-type=2&prefix=release_28/data/&delimiter=/", headers=XML)
    projects = [p.split("/")[2] for p in re.findall(r"<Prefix>(release_28/data/[^<]+/)</Prefix>", listing)]
    if not {"RECA-EU", "RECA-CN"} <= set(projects):
        raise RuntimeError("ICGC project listing is empty or incomplete")
    out = []
    for project in sorted(p for p in projects if p.startswith("RECA-")):
        donors = {}
        for key in icgc_keys("release_28/data/%s/" % project):
            parts = key.split("/")
            if len(parts) >= 6:
                donors.setdefault(parts[4], set()).add(parts[3])
        total, expression = len(donors.get("donor", ())), len(donors.get("exp_seq", ()))
        common = dict(accession=project, source="ICGC 25K open data (release 28)", n_samples=total,
                      data_type="%d donors with RNA-seq" % expression,
                      metadata_url=ICGC + "?list-type=2&prefix=release_28/data/%s/" % project)
        if total == 0:
            raise RuntimeError("no donor files listed for " + project)
        if project == "RECA-EU":
            out.append(row(**common, title="Renal clear cell carcinoma, EU/France (CAGEKID)", platform="Illumina HiSeq",
                           has_survival_like_field=True, has_grade_field=True, has_stage_field=True, has_age_field=True,
                           decision="selected",
                           reason="Open access; %d donors with tumour RNA-seq raw counts, age, Fuhrman grade, TNM and "
                                  "vital status with survival time; independent of TCGA; not used before. Possible "
                                  "patient overlap with GSE40435 (both IARC). Evaluated once under the frozen contract "
                                  "analysis/r4/external/recaeu_contract.md; result in results/tables/"
                                  "r4_external_recaeu_metrics.csv." % expression))
        else:
            decision, reason = (("rejected", "No expression data in the open release (%d donors)." % total)
                                if expression == 0 else
                                ("needs_manual_review", "%d donors have expression files." % expression))
            out.append(row(**common, title="Renal cancer, China (%s)" % project, has_survival_like_field="not_checked",
                           decision=decision, reason=reason))
    return out


# ---- cBioPortal -----------------------------------------------------------------------------------------
def cbioportal_studies():
    try:
        return json.loads(get(CBIOPORTAL, tries=3, timeout=90))
    except Exception:
        return None


def datahub_rows(known):
    """Fallback when the portal API is down: study folders of the public cBioPortal datahub repository.
    Portal-only studies (for example the GDC-derived ones) are not in that repository."""
    folders = sorted(i["name"] for i in json.loads(get(DATAHUB, tries=3)) if i["type"] == "dir")
    kidney = [n for n in folders if re.search(r"rcc|kirc|kirp|kich|kidney|renal|wilms|rhabdoid", n, re.I)]
    new = [n for n in kidney if n not in known]
    print("cBioPortal datahub: %d folders, %d kidney, %d new" % (len(folders), len(kidney), len(new)),
          file=sys.stderr)
    out = [row(accession=n, source="cBioPortal datahub", title="cBioPortal datahub study folder " + n,
               decision="needs_manual_review", reason="Kidney study folder not in the Round 3 listing.",
               metadata_url="https://github.com/cBioPortal/datahub/tree/master/public/" + n) for n in new]
    return out, "%d public folders, %d of them kidney studies, %d not in the Round 3 listing" % (
        len(folders), len(kidney), len(new))


def cbioportal_rows(known, studies):
    if studies is None:
        print("cBioPortal: API unavailable; using the datahub folder listing", file=sys.stderr)
        try:
            out, checked = datahub_rows(known)
        except Exception as e:
            out, checked = [], "the datahub listing also failed (%s)" % type(e).__name__
        return out + [row(accession="cBioPortal study list", source="cBioPortal",
                          title="Kidney studies added since Round 3", decision="not_evaluable", verified_round4="no",
                          metadata_url=CBIOPORTAL,
                          reason="The public API redirected to an outage page on this date, so portal studies were not "
                                 "listed and Round 3 cBioPortal rows were not re-verified. Fallback: %s; portal-only "
                                 "studies are not covered." % checked)]
    out = []
    for s in studies:
        text = (s["name"] + " " + s.get("description", "")).lower()
        if any(k in text for k in ["kidney", "renal", "rcc", "kirc"]) and s["studyId"] not in known:
            out.append(row(accession=s["studyId"], source="cBioPortal", title=s["name"],
                           n_samples=s.get("allSampleCount", ""), decision="needs_manual_review",
                           reason="Kidney study added since Round 3.",
                           metadata_url="https://www.cbioportal.org/study/summary?id=" + s["studyId"]))
    print("cBioPortal: %d studies listed, %d new kidney studies" % (len(studies), len(out)), file=sys.stderr)
    return out


# ---- published cohorts ----------------------------------------------------------------------------------
def europepmc(query):
    r = json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?format=json&resultType=core&query=" +
                       urllib.parse.quote(query)))["resultList"]["result"]
    return r[0] if r else None


def ega_title(acc):
    return json.loads(get("https://metadata.ega-archive.org/studies/" + acc)).get("title", "")


def published_rows():
    out = []
    for acc, label, reason in [
        ("EGAS00001004353", "IMmotion151 (metastatic ccRCC trial)",
         "EGA study: controlled access; treated metastatic trial population."),
        ("EGAS00001004292", "CheckMate 025 raw data", "EGA study: controlled access; CheckMate 025 already used."),
        ("EGAS00001000083", "CAGEKID raw data (same patients as ICGC RECA-EU)",
         "Raw reads are controlled access; the open processed data are the ICGC RECA-EU row."),
    ]:
        title = ega_title(acc)
        out.append(row(accession=acc, source="EGA metadata API", title="%s: %s" % (label, title),
                       decision="rejected", reason=reason,
                       previously_used_in_repo="yes" if acc == "EGAS00001004292" else "no",
                       metadata_url="https://metadata.ega-archive.org/studies/" + acc))
    for pmid, accession, label, facts, extra in [
        ("32895571", "doi:10.1038/s41591-020-1044-8", "JAVELIN Renal 101 biomarker supplement",
         "Open supplementary table holds expression with PFS, age and sex only (sheet S11 columns ID, PFS_P, "
         "PFS_P_CNSR, AGE, SEX, TRT01P, PDL1FL, TCGA_cluster; file SHA-256 673c5fd66813e3267b3a514074ac22d090a258b1"
         "094b45119d592405d5f663ed, checked 2026-12-23): no overall survival, grade or T category.",
         dict(has_survival_like_field=False, has_grade_field=False, has_stage_field=False, has_age_field=True)),
        ("32472114", "doi:10.1038/s41591-020-0839-y", "CheckMate 009 and 010 (Braun et al.)",
         "Open supplementary clinical sheet (same workbook as CheckMate 025) has expression, age, sex and OS but "
         "no grade or T category; previously treated metastatic patients. Columns read from the cached workbook, "
         "2026-12-23.",
         dict(has_survival_like_field=True, has_grade_field=False, has_stage_field=False, has_age_field=True)),
        ("35440542", "OEP000796;EGAD00001008556;PXD030344", "Chinese ccRCC proteogenomic cohort (Qu et al.)",
         "Data availability statement lists proteome (PXD030344) and whole-exome data (OEP000796, "
         "EGAD00001008556); no tumour mRNA expression deposit.",
         dict(has_survival_like_field="not_checked", has_grade_field="not_checked",
              has_stage_field="not_checked", has_age_field="not_checked")),
    ]:
        paper = europepmc("EXT_ID:%s AND SRC:MED" % pmid)
        if paper is None:
            raise RuntimeError("publication record not found: " + pmid)
        out.append(row(accession=accession, source="Publication (Europe PMC PMID %s)" % pmid,
                       title="%s: %s" % (label, paper.get("title", "")), decision="rejected", reason=facts,
                       metadata_url="https://europepmc.org/article/MED/" + pmid, **extra))
    return out


def carried_rows(studies):
    with open(R3_LOG, newline="", encoding="utf-8") as handle:
        old = list(csv.DictReader(handle))
    ids = {s["studyId"] for s in studies or []}
    geo_ids = [r["accession"] for r in old if r["source"] == "GEO"]

    def exists(r):
        acc = r["accession"]
        try:
            if r["source"] == "GEO":
                found = json.loads(get(EUTILS + "esearch.fcgi?db=gds&retmode=json&term=%s[ACCN]+AND+gse[ETYP]" % acc))
                time.sleep(0.5)
                url, ok = geo_url(acc), int(found["esearchresult"]["count"]) >= 1
            elif r["source"] == "ArrayExpress":
                get("https://www.ebi.ac.uk/biostudies/api/v1/studies/" + acc)
                url, ok = ae_url(acc), True
            elif r["source"] == "cBioPortal":
                url, ok = "https://www.cbioportal.org/study/summary?id=" + acc, acc in ids
            else:
                return "", False
            return url, ok
        except Exception:
            return "", False

    print("Re-verifying %d Round 3 rows (%d GEO)" % (len(old), len(geo_ids)), file=sys.stderr)
    out = []
    for r in old:
        url, ok = exists(r)
        item = {k: r.get(k, "") for k in FIELDS}
        item.update(search_round="3 (carried forward)", metadata_url=url, verified_round4="yes" if ok else "no",
                    superseded_by="")
        if r["accession"] == "ICGC RECA-EU":
            item["superseded_by"] = "RECA-EU (ICGC 25K open data): the data moved to a public object store"
        out.append(item)
    return out


def main():
    studies = cbioportal_studies()
    carried = carried_rows(studies)
    known = {r["accession"] for r in carried}
    rows = (carried + geo_rows(known) + ae_rows(known) + gdc_rows() + icgc_rows() +
            cbioportal_rows(known, studies) + published_rows())
    order = {"selected": 0, "selected_secondary": 1, "selected_with_gdc_clinical": 2}
    rows.sort(key=lambda r: (order.get(r["decision"], 3), r["search_round"], r["source"], r["accession"]))
    with open(OUT, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n", extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)
    counts = {}
    for r in rows:
        counts[(r["search_round"], r["decision"])] = counts.get((r["search_round"], r["decision"]), 0) + 1
    print("wrote %s with %d rows" % (OUT, len(rows)))
    for key in sorted(counts):
        print("  round %-20s %-28s %d" % (key[0], key[1], counts[key]))
    for r in rows:
        if r["decision"] in ("needs_manual_review", "not_evaluable"):
            print("  REVIEW", r["accession"], r["source"], r["reason"][:150])


if __name__ == "__main__":
    main()
