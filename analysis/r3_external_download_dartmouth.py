"""Download the Dartmouth ccRCC cohort (GEO GSE337928): gene counts and sample metadata.

Run from the repository root:  python -I analysis/r3_external_download_dartmouth.py [--out DIR]

GEO publishes no checksums for these files, so the SHA-256 values written to
`download_summary.csv` are the first-retrieval record; `--expect` in the scoring script compares them
with the values pinned in docs/R3_EXTERNAL.md. Output (ignored tmp/ tree):
    GSE337928_DCC_gene_counts.csv.gz     raw supplementary counts, unchanged bytes
    GSE337928_series_matrix.txt.gz       raw series matrix, unchanged bytes
    clinical_outcomes.csv                tumor-sample rows with age, sex, grade, stage, os days, vital status
    download_summary.csv                 sizes and SHA-256 (publishable aggregate)
The scoring step must not read clinical_outcomes.csv before its score file is hashed.
"""
import argparse
import csv
import gzip
import hashlib
import os
import sys
import time
import urllib.request

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE337nnn/GSE337928/"
FILES = {"GSE337928_DCC_gene_counts.csv.gz": BASE + "suppl/GSE337928_DCC_gene_counts.csv.gz",
         "GSE337928_series_matrix.txt.gz": BASE + "matrix/GSE337928_series_matrix.txt.gz"}


def download(url, dest):
    if os.path.exists(dest):
        return
    for k in range(5):
        try:
            data = urllib.request.urlopen(url, timeout=300).read()
            break
        except Exception:
            if k == 4:
                raise
            time.sleep(3 * (k + 1))
    with open(dest + ".part", "wb") as f:
        f.write(data)
    os.replace(dest + ".part", dest)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="tmp/r3-external/dartmouth")
    out = ap.parse_args().out
    os.makedirs(out, exist_ok=True)
    for name, url in FILES.items():
        download(url, os.path.join(out, name))
    # Sample metadata from the series matrix header (tumor samples only).
    meta = {}
    with gzip.open(os.path.join(out, "GSE337928_series_matrix.txt.gz"), "rt", encoding="utf-8",
                   errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            c = [x.strip('"') for x in line.rstrip("\n").split("\t")]
            if c[0] in ("!Sample_title", "!Sample_geo_accession"):
                meta[c[0]] = c[1:]
            elif c[0] == "!Sample_characteristics_ch1":
                for i, v in enumerate(c[1:]):
                    if ":" in v:
                        k, val = v.split(":", 1)
                        meta.setdefault("char:" + k.strip(), [""] * (len(c) - 1))[i] = val.strip()
    n = len(meta["!Sample_title"])
    keys = ["age", "Sex", "grade", "stage ajcc", "os days", "vital status", "condition"]
    with open(os.path.join(out, "clinical_outcomes.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["title", "geo_accession", "library_id", "age", "sex", "grade", "stage_ajcc", "os_days",
                    "vital_status", "condition"])
        for i in range(n):
            title = meta["!Sample_title"][i]
            if "tumor" not in title:
                continue
            lib = title.split()[-1]
            w.writerow([title, meta["!Sample_geo_accession"][i], lib] +
                       [meta.get("char:" + k, [""] * n)[i] for k in keys])
    rows = []
    for name in FILES:
        p = os.path.join(out, name)
        rows += [("size_" + name, os.path.getsize(p)), ("sha256_" + name, sha256(p))]
    with gzip.open(os.path.join(out, "GSE337928_DCC_gene_counts.csv.gz"), "rt") as f:
        header = f.readline().rstrip("\n").split(",")
        n_genes = sum(1 for _ in f)
    rows += [("counts_columns", len(header)), ("counts_rows", n_genes), ("counts_first_columns", "|".join(header[:4]))]
    with open(os.path.join(out, "download_summary.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["item", "value"])
        w.writerows(rows)
    for k, v in rows:
        print(k, v)


if __name__ == "__main__":
    sys.exit(main())
