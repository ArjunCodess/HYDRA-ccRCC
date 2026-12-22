"""Download CPTAC-3 clear cell RCC expression (GDC open access) and clinical fields.

Round 3-B untouched-cohort package. Standard library only. Run from the repository root:

    python -I analysis/r3_external_download_cptac3.py [--out tmp/r3-external/cptac3]

Outputs (all under the ignored tmp/ tree; nothing patient-level is tracked):
    pdc_membership.csv          cohort membership taken from PDC study clinical tables
    file_manifest.csv           GDC file ids, sample barcodes, sizes and verified MD5 values
    counts_unstranded.tsv.gz    genes x samples matrix of STAR unstranded counts (ENSG rows only)
    clinical_outcomes.csv       GDC clinical fields, including outcome fields. The scoring step must
                                not read this file before the score file is hashed.
    download_summary.csv        aggregate counts and SHA-256 of the produced files (publishable)
Every GDC file is verified against the MD5 reported by the GDC API before use. Cached per-file
columns make reruns resumable and deterministic. The output order is sorted by sample barcode.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

GDC = "https://api.gdc.cancer.gov/"
PDC = "https://pdc.cancer.gov/graphql"
COHORT_STUDIES = {"PDC000127": "CPTAC CCRCC Discovery", "PDC000411": "CPTAC CCRCC Confirmatory"}
EXCLUDE_STUDY = "PDC000464"  # CPTAC non-ccRCC


def post_json(url, body, tries=4):
    data = json.dumps(body).encode()
    for k in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers={"Content-Type": "application/json"})
            return json.load(urllib.request.urlopen(req, timeout=180))
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(2 * (k + 1))


def pdc_clinical(study):
    q = ('{ clinicalPerStudy(pdc_study_id:"%s" acceptDUA:true){ case_submitter_id primary_diagnosis '
         'morphology } }' % study)
    return post_json(PDC, {"query": q})["data"]["clinicalPerStudy"]


def md5_bytes(b):
    return hashlib.md5(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_file(item, cache):
    path = os.path.join(cache, item["file_id"] + ".tsv.gz")
    if os.path.exists(path):
        return item["file_id"], path
    for k in range(8):
        try:
            raw = urllib.request.urlopen(GDC + "data/" + item["file_id"], timeout=300).read()
            if md5_bytes(raw) != item["md5sum"]:
                raise ValueError("md5 mismatch for " + item["file_id"])
            break
        except Exception:
            if k == 7:
                raise
            time.sleep(5 * (k + 1) ** 2)
    lines = raw.decode("utf-8").splitlines()
    header = None
    rows = []
    for line in lines:
        if line.startswith("#"):
            continue
        parts = line.split("\t")
        if header is None:
            header = parts
            col = header.index("unstranded")
            continue
        if parts[0].startswith("ENSG"):
            rows.append((parts[0], parts[col]))
    tmp = path + ".part"
    with gzip.open(tmp, "wt", newline="\n") as out:
        for gid, value in rows:
            out.write(gid + "\t" + value + "\n")
    os.replace(tmp, path)
    return item["file_id"], path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="tmp/r3-external/cptac3")
    ap.add_argument("--workers", type=int, default=4)
    args = ap.parse_args()
    out = args.out
    cache = os.path.join(out, "cache")
    os.makedirs(cache, exist_ok=True)

    # 1. Cohort membership from PDC (public metadata; no outcome fields).
    members = {}
    for study in COHORT_STUDIES:
        for row in pdc_clinical(study):
            if row["primary_diagnosis"] and row["primary_diagnosis"] != "Not Reported":
                members.setdefault(row["case_submitter_id"], []).append(study)
    excluded = {r["case_submitter_id"] for r in pdc_clinical(EXCLUDE_STUDY)}
    cases = sorted(c for c in members if c not in excluded)
    with open(os.path.join(out, "pdc_membership.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case_submitter_id", "pdc_studies"])
        for c in cases:
            w.writerow([c, "|".join(sorted(members[c]))])

    # 2. GDC file list for those cases.
    flt = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": "CPTAC-3"}},
        {"op": "in", "content": {"field": "cases.submitter_id", "value": cases}},
        {"op": "=", "content": {"field": "data_type", "value": "Gene Expression Quantification"}},
        {"op": "=", "content": {"field": "analysis.workflow_type", "value": "STAR - Counts"}}]}
    res = post_json(GDC + "files", {
        "filters": flt, "size": 2000,
        "fields": "file_id,file_name,file_size,md5sum,access,cases.submitter_id,"
                  "cases.samples.sample_type,cases.samples.submitter_id,analysis.workflow_version"})
    items = []
    for h in res["data"]["hits"]:
        if h["access"] != "open" or len(h["cases"]) != 1 or len(h["cases"][0]["samples"]) != 1:
            continue
        s = h["cases"][0]["samples"][0]
        if s["sample_type"] != "Primary Tumor":
            continue
        items.append({"file_id": h["file_id"], "case": h["cases"][0]["submitter_id"],
                      "sample": s["submitter_id"], "size": h["file_size"], "md5sum": h["md5sum"],
                      "workflow_version": h["analysis"]["workflow_version"]})
    items.sort(key=lambda x: (x["sample"], x["file_id"]))
    print("cohort cases:", len(cases), "primary tumor files:", len(items), flush=True)

    # 3. Download in parallel, verify MD5, keep the unstranded column.
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        paths = dict(ex.map(lambda it: fetch_file(it, cache), items))

    # 4. Build the matrix in sorted sample order and verify identical gene order everywhere.
    genes = None
    cols = []
    for it in items:
        ids, vals = [], []
        with gzip.open(paths[it["file_id"]], "rt") as f:
            for line in f:
                g, v = line.rstrip("\n").split("\t")
                ids.append(g)
                vals.append(v)
        if genes is None:
            genes = ids
        elif ids != genes:
            raise SystemExit("gene order differs in " + it["file_id"])
        cols.append(vals)
    counts_path = os.path.join(out, "counts_unstranded.tsv.gz")
    with gzip.GzipFile(counts_path, "wb", mtime=0) as raw_out:
        out_txt = io.TextIOWrapper(raw_out, encoding="utf-8", newline="\n")
        out_txt.write("gene_id\t" + "\t".join(it["sample"] + "|" + it["file_id"] for it in items) + "\n")
        for gi, g in enumerate(genes):
            out_txt.write(g + "\t" + "\t".join(c[gi] for c in cols) + "\n")
        out_txt.flush()
    with open(os.path.join(out, "file_manifest.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file_id", "case_submitter_id", "sample_submitter_id", "size", "md5sum",
                    "workflow_version"])
        for it in items:
            w.writerow([it["file_id"], it["case"], it["sample"], it["size"], it["md5sum"],
                        it["workflow_version"]])

    # 5. Clinical fields, including outcomes, in a separate file (read only after scoring).
    cres = post_json(GDC + "cases", {
        "filters": {"op": "in", "content": {"field": "submitter_id", "value": cases}}, "size": 1000,
        "fields": "submitter_id,project.project_id,demographic.vital_status,demographic.days_to_death,"
                  "demographic.gender,diagnoses.days_to_last_follow_up,diagnoses.age_at_diagnosis,"
                  "diagnoses.tumor_grade,diagnoses.ajcc_pathologic_t,diagnoses.ajcc_pathologic_stage"})
    with open(os.path.join(out, "clinical_outcomes.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case_submitter_id", "project_id", "n_diagnoses", "vital_status", "days_to_death",
                    "days_to_last_follow_up", "age_at_diagnosis", "tumor_grade", "ajcc_pathologic_t",
                    "ajcc_pathologic_stage", "gender"])
        for h in sorted(cres["data"]["hits"], key=lambda x: x["submitter_id"]):
            if h["project"]["project_id"] != "CPTAC-3":
                continue
            dg = h.get("diagnoses") or [{}]
            dm = h.get("demographic") or {}
            d0 = dg[0]
            w.writerow([h["submitter_id"], h["project"]["project_id"], len(dg),
                        dm.get("vital_status", ""), dm.get("days_to_death", ""),
                        d0.get("days_to_last_follow_up", ""), d0.get("age_at_diagnosis", ""),
                        d0.get("tumor_grade", ""), d0.get("ajcc_pathologic_t", ""),
                        d0.get("ajcc_pathologic_stage", ""), dm.get("gender", "")])

    summary = [("n_cohort_cases", len(cases)), ("n_primary_tumor_files", len(items)),
               ("n_distinct_cases_with_files", len({it["case"] for it in items})),
               ("n_genes", len(genes)),
               ("n_workflow_versions", len({it["workflow_version"] for it in items})),
               ("sha256_counts_matrix", sha256_file(counts_path)),
               ("sha256_file_manifest", sha256_file(os.path.join(out, "file_manifest.csv"))),
               ("sha256_pdc_membership", sha256_file(os.path.join(out, "pdc_membership.csv")))]
    with open(os.path.join(out, "download_summary.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["item", "value"])
        w.writerows(summary)
    for k, v in summary:
        print(k, v)


if __name__ == "__main__":
    sys.exit(main())
