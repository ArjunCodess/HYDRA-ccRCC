"""GSE29609 channel orientation test from the raw Agilent Feature Extraction files (Round 3-B, O2).

Run from the repository root:  python -I analysis/r3_external_gse29609_channels.py

Reads, per sample, the GEO sample record (channel labels, the #VALUE definition and the supplementary
file name) and streams the Feature Extraction text file without writing it to disk. Uses no survival
or clinical field. Compares the deposited series-matrix VALUE with the file's LogRatio, and measures
the across-array variance of log2 gProcessedSignal (Cy3) and rProcessedSignal (Cy5) per probe. A pooled
reference channel is constant across arrays, so its variance is technical only.

Output: results/tables/r3_external_gse29609_channels.csv (aggregate, no patient rows).
"""
import csv
import gzip
import io
import math
import re
import statistics
import sys
import time
import urllib.request

SERIES_MATRIX = "data/raw/geo/GSE29609_series_matrix.txt.gz"
OUT = "results/tables/r3_external_gse29609_channels.csv"


def fetch(url, tries=4, timeout=300):
    for k in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=timeout)
        except Exception:
            if k == tries - 1:
                raise
            time.sleep(3 * (k + 1))


def series_values():
    """Return {gsm: {id_ref: VALUE}} from the cached series matrix table (no clinical rows)."""
    gsm, values = [], {}
    with gzip.open(SERIES_MATRIX, "rt", encoding="utf-8", errors="replace") as f:
        in_table = False
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsm = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                header = next(f).rstrip("\n").split("\t")
                header = [h.strip('"') for h in header]
                values = {g: {} for g in header[1:]}
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_table:
                c = line.rstrip("\n").split("\t")
                for g, v in zip(header[1:], c[1:]):
                    if v not in ("", "null"):
                        values[g][c[0].strip('"')] = float(v)
    return gsm, values


def sample_record(gsm):
    text = fetch("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=%s&targ=self&form=text&view=full"
                 % gsm).read().decode("utf-8", errors="replace")
    d = {"ch1": re.search(r"!Sample_label_ch1 = (.*)", text).group(1).strip(),
         "ch2": re.search(r"!Sample_label_ch2 = (.*)", text).group(1).strip(),
         "src2": re.search(r"!Sample_source_name_ch2 = (.*)", text).group(1).strip(),
         "file": re.search(r"!Sample_supplementary_file = (.*)", text).group(1).strip().replace(
             "ftp://", "https://"),
         "value_def": re.search(r"#VALUE = (.*)", text).group(1).strip(),
         "inv_def": re.search(r"#INV_VALUE = (.*)", text).group(1).strip()}
    return d


def parse_fe(response):
    """Yield (feature_num, control_type, probe, log_ratio, g, r) from an Agilent FE text file."""
    cols = None
    with gzip.GzipFile(fileobj=response) as gz:
        for raw in io.TextIOWrapper(gz, encoding="utf-8", errors="replace"):
            c = raw.rstrip("\n").split("\t")
            if c[0] == "FEATURES":
                cols = {name: i for i, name in enumerate(c)}
            elif c[0] == "DATA" and cols is not None:
                yield (c[cols["FeatureNum"]], c[cols["ControlType"]], c[cols["ProbeName"]],
                       float(c[cols["LogRatio"]]), float(c[cols["gProcessedSignal"]]),
                       float(c[cols["rProcessedSignal"]]))


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    return sxy / math.sqrt(sxx * syy)


def main():
    gsm, values = series_values()
    n = len(gsm)
    sums = {}  # probe -> [n, mean_g, m2_g, mean_r, m2_r] (Welford)
    corr_value_logratio, labels, defs, files = [], set(), set(), 0
    for g in gsm:
        rec = sample_record(g)
        labels.add((rec["ch1"], rec["ch2"], rec["src2"]))
        defs.add((rec["value_def"], rec["inv_def"]))
        rows = [r for r in parse_fe(fetch(rec["file"])) if r[1] == "0"]
        files += 1
        # VALUE versus LogRatio on the probes present in both (ID_REF = FeatureNum).
        v, lr = [], []
        for feat, _, _, logratio, _, _ in rows:
            if feat in values[g]:
                v.append(values[g][feat])
                lr.append(logratio)
        corr_value_logratio.append(pearson(v, lr))
        for feat, _, probe, _, gs, rs in rows:
            if gs <= 0 or rs <= 0:
                continue
            lg, lrr = math.log2(gs), math.log2(rs)
            s = sums.setdefault(feat, [0, 0.0, 0.0, 0.0, 0.0])
            s[0] += 1
            d = lg - s[1]
            s[1] += d / s[0]
            s[2] += d * (lg - s[1])
            d = lrr - s[3]
            s[3] += d / s[0]
            s[4] += d * (lrr - s[3])
        print("processed", g, flush=True)
    var_g = [s[2] / (s[0] - 1) for s in sums.values() if s[0] == n]
    var_r = [s[4] / (s[0] - 1) for s in sums.values() if s[0] == n]
    med_g, med_r = statistics.median(var_g), statistics.median(var_r)
    ratio = med_g / med_r
    reference = ("Cy3" if ratio < 0.8 else "Cy5" if ratio > 1.25 else "inconclusive")
    # Reference channel is the less variable one. Cy3 is channel 1 (sample), Cy5 is channel 2.
    if reference == "inconclusive":
        s_o2 = 0
    else:
        # LogRatio = log10(red/green) = log10(Cy5/Cy3). Series VALUE = -LogRatio (checked below).
        value_is_cy3_over_cy5 = statistics.mean(corr_value_logratio) < -0.99
        value_is_cy5_over_cy3 = statistics.mean(corr_value_logratio) > 0.99
        if reference == "Cy5":
            s_o2 = 1 if value_is_cy3_over_cy5 else -1 if value_is_cy5_over_cy3 else 0
        else:
            s_o2 = -1 if value_is_cy3_over_cy5 else 1 if value_is_cy5_over_cy3 else 0
    rows_out = [
        ("n_samples_checked", n),
        ("n_probes_noncontrol_complete", len(var_g)),
        ("channel_labels_ch1_ch2_source2", " | ".join(" / ".join(x) for x in sorted(labels))),
        ("value_definition", " | ".join(sorted(d[0] for d in defs))),
        ("inv_value_definition", " | ".join(sorted(d[1] for d in defs))),
        ("corr_value_vs_logratio_min", "%.6f" % min(corr_value_logratio)),
        ("corr_value_vs_logratio_max", "%.6f" % max(corr_value_logratio)),
        ("median_across_array_var_log2_cy3", "%.6f" % med_g),
        ("median_across_array_var_log2_cy5", "%.6f" % med_r),
        ("variance_ratio_cy3_over_cy5", "%.6f" % ratio),
        ("reference_channel_by_variance", reference),
        ("s_O2_orientation", s_o2),
    ]
    with open(OUT, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["item", "value"])
        w.writerows(rows_out)
    for k, v in rows_out:
        print(k, v)


if __name__ == "__main__":
    sys.exit(main())
