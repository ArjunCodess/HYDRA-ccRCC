"""Download the open ICGC release 28 RECA-EU files used by WP6.

Run from the repository root:  python -I analysis/r4/external/download_recaeu.py

Writes to tmp/r4/external/icgc_reca_eu/ (git-ignored). Donor records are split on arrival into a
covariate file (no survival field) and an outcome file, so the scoring step never opens an outcome.
Nothing is printed from the outcome file. Standard library only; downloaded text is parsed, never run.
Every object is checked against its listed size and, where the ETag is a plain MD5, its MD5.
"""
import concurrent.futures as cf
import csv
import gzip
import hashlib
import io
import os
import re
import time
import urllib.parse
import urllib.request

BASE = "https://object.genomeinformatics.org/icgc25k-open/"
PREFIX = "release_28/data/RECA-EU/"
OUT = os.path.join("tmp", "r4", "external", "icgc_reca_eu")
KINDS = ("donor", "specimen", "sample", "exp_seq")
OUTCOME_FIELDS = ("donor_vital_status", "donor_survival_time", "donor_interval_of_last_followup",
                  "disease_status_last_followup", "donor_relapse_type", "donor_relapse_interval",
                  "donor_age_at_last_followup")
COVARIATE_FIELDS = ("icgc_donor_id", "submitted_donor_id", "project_code", "donor_sex",
                    "donor_age_at_diagnosis", "donor_diagnosis_icd10",
                    "donor_tumour_staging_system_at_diagnosis", "donor_tumour_stage_at_diagnosis")


def get(url, tries=5):
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as response:
                return response.read()
        except Exception:
            if attempt == tries - 1:
                raise
            time.sleep(3 * (attempt + 1))


def listing(prefix):
    token, out = None, []
    while True:
        query = {"list-type": "2", "prefix": prefix}
        if token:
            query["continuation-token"] = token
        text = get(BASE + "?" + urllib.parse.urlencode(query)).decode()
        for block in re.findall(r"<Contents>(.*?)</Contents>", text, re.S):
            key = re.search(r"<Key>([^<]+)</Key>", block).group(1)
            size = int(re.search(r"<Size>(\d+)</Size>", block).group(1))
            etag = re.search(r"<ETag>(.*?)</ETag>", block).group(1).replace("&quot;", "").strip('"')
            out.append((key, size, etag))
        match = re.search(r"<NextContinuationToken>([^<]+)</NextContinuationToken>", text)
        if not match:
            return out
        token = match.group(1)


def fetch(item):
    key, size, etag = item
    data = get(BASE + urllib.parse.quote(key))
    if len(data) != size:
        raise RuntimeError("size mismatch for " + key)
    if re.fullmatch(r"[0-9a-f]{32}", etag) and hashlib.md5(data).hexdigest() != etag:
        raise RuntimeError("MD5 mismatch for " + key)
    return key, data


def header(kind):
    data = get(BASE + "release_28/headers/%s.tsv.gz" % kind)
    return gzip.decompress(data).decode().rstrip("\n").split("\t")


def records(data, columns):
    for line in gzip.decompress(data).decode().split("\n"):
        if line:
            cells = line.split("\t")
            if len(cells) != len(columns):
                raise RuntimeError("unexpected column count")
            yield dict(zip(columns, cells))


def write_gz_tsv(path, columns, rows):
    # mtime=0 keeps the compressed bytes identical between runs.
    with open(path, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as zipped:
        text = io.TextIOWrapper(zipped, encoding="utf-8", newline="")
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)
        text.flush()
        text.detach()


def main():
    os.makedirs(OUT, exist_ok=True)
    items = [i for i in listing(PREFIX) if i[0].endswith(".gz") and i[0].split("/")[4] in KINDS]
    donors_with_expression = sorted({i[0].split("/")[3] for i in items if i[0].split("/")[4] == "exp_seq"})
    keep = set(donors_with_expression)
    items = sorted(i for i in items if i[0].split("/")[3] in keep)
    headers = {kind: header(kind) for kind in KINDS}
    tables = {kind: [] for kind in KINDS}
    expression = {}
    manifest = []
    with cf.ThreadPoolExecutor(6) as pool:
        for key, data in pool.map(fetch, items):
            kind = key.split("/")[4]
            manifest.append((key, len(data), hashlib.sha256(data).hexdigest()))
            if kind == "exp_seq":
                for row in records(data, headers[kind]):
                    sample = (row["icgc_donor_id"], row["icgc_specimen_id"], row["icgc_sample_id"],
                              row["analysis_id"])
                    genes = expression.setdefault(sample, {})
                    if row["gene_id"] in genes:
                        raise RuntimeError("duplicate gene in one sample")
                    genes[row["gene_id"]] = row["raw_read_count"]
            else:
                tables[kind].extend(records(data, headers[kind]))

    donors = sorted(tables["donor"], key=lambda r: r["icgc_donor_id"])
    if [r["icgc_donor_id"] for r in donors] != donors_with_expression:
        raise RuntimeError("donor rows do not match the donors with expression")
    write_gz_tsv(os.path.join(OUT, "covariates.tsv.gz"), COVARIATE_FIELDS,
                 ([r[c] for c in COVARIATE_FIELDS] for r in donors))
    write_gz_tsv(os.path.join(OUT, "outcomes.tsv.gz"), ("icgc_donor_id",) + OUTCOME_FIELDS,
                 ([r["icgc_donor_id"]] + [r[c] for c in OUTCOME_FIELDS] for r in donors))
    for kind, order in (("specimen", "icgc_specimen_id"), ("sample", "icgc_sample_id")):
        rows = sorted(tables[kind], key=lambda r: (r["icgc_donor_id"], r[order]))
        write_gz_tsv(os.path.join(OUT, kind + ".tsv.gz"), headers[kind],
                     ([r[c] for c in headers[kind]] for r in rows))

    samples = sorted(expression)
    genes = sorted(set().union(*(set(expression[s]) for s in samples)))
    if any(len(expression[s]) != len(genes) for s in samples):
        raise RuntimeError("samples do not share one gene set")
    write_gz_tsv(os.path.join(OUT, "counts_raw.tsv.gz"), ["gene_id"] + ["|".join(s) for s in samples],
                 ([g] + [expression[s][g] for s in samples] for g in genes))

    with open(os.path.join(OUT, "download_manifest.csv"), "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("key", "bytes", "sha256"))
        writer.writerows(sorted(manifest))
    print("files %d; donors with expression %d; expression samples %d; genes %d"
          % (len(manifest), len(donors), len(samples), len(genes)))
    for name in ("covariates.tsv.gz", "outcomes.tsv.gz", "specimen.tsv.gz", "sample.tsv.gz",
                 "counts_raw.tsv.gz", "download_manifest.csv"):
        with open(os.path.join(OUT, name), "rb") as handle:
            print(name, hashlib.sha256(handle.read()).hexdigest())


if __name__ == "__main__":
    main()
