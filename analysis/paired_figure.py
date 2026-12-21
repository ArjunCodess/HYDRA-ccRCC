"""Write the paired audit macros, figure and tables for the paper from the audit tables.

Run python analysis/paired_figure.py after within_fold.py and risk_audit.py. It writes
paper/paired_macros.tex, the numbers quoted in main.tex and supplement.tex, and
paper/paired_audit.tex, one LaTeX picture and two tables, so the paper build needs no
plotting package. The script stops if the audit tables disagree with the stored
benchmark summary or no longer support the wording in main.tex and supplement.tex.
"""
import csv
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import fmean

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
OUTPUT = ROOT / "paper" / "paired_audit.tex"
MACROS = ROOT / "paper" / "paired_macros.tex"
STRATEGIES = {
    "hydra": "HYDRA",
    "survival_only": "Survival-only",
    "de_only": "DE-only",
    "matched_control": "Matched control",
    "ridge_eligible": "Ridge",
}
GROUPS = {"all": "Overall", "low": "Low clinical risk", "middle": "Middle clinical risk",
          "high": "High clinical risk"}


def read(name):
    with (TABLES / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


within = {row["strategy"]: row for row in read("within_fold.csv")}
pooled = {row["strategy"]: row for row in read("nested_benchmark_summary.csv")}
risk = defaultdict(list)  # (weight cap, group, strategy) -> one row per repeat
for row in read("risk_audit.csv"):
    risk[row["weight_cap"], row["risk_group"], row["strategy"]].append(row)


def repeats(field, group, strategy, cap="none"):
    return [float(row[field]) for row in risk[cap, group, strategy]]


def interval(row, estimate, low, high):
    return tuple(float(row[field]) for field in (estimate, low, high))


ranking = {
    name: (interval(within[name], "delta_c", "delta_c_ci_low", "delta_c_ci_high"),
           interval(pooled[name], "mean_delta_c", "patient_bootstrap_ci_low", "patient_bootstrap_ci_high"))
    for name in STRATEGIES
}
brier_bootstrap = {
    name: interval(pooled[name], "mean_delta_brier3", "patient_bootstrap_brier_ci_low",
                   "patient_bootstrap_brier_ci_high")
    for name in STRATEGIES
}
gap = {(group, name): 100 * fmean(repeats("calibration_gap", group, name))
       for group in GROUPS for name in ("clinical", *STRATEGIES)}
# Without tied scores, gain plus loss is the share of comparable pairs that changed order.
reordered = {name: 100 * (float(row["gain"]) + float(row["loss"])) for name, row in within.items()}

# Statements made in words in main.tex and supplement.tex. Revise that text if one of these fails.
prose = {
    "the overall Brier changes match the stored benchmark": all(
        isclose(fmean(repeats("delta_brier", "all", name)), brier_bootstrap[name][0], abs_tol=1e-12)
        for name in STRATEGIES),
    "only the ridge within-fold interval excludes zero": [
        name for name in STRATEGIES if ranking[name][0][1] > 0 or ranking[name][0][2] < 0
    ] == ["ridge_eligible"] and ranking["ridge_eligible"][0][1] > 0,
    "the matched-control pooled interval lies above zero": ranking["matched_control"][1][1] > 0,
    "every overall Brier bootstrap interval includes zero": all(
        low <= 0 <= high for _, low, high in brier_bootstrap.values()),
    "ridge lowers the Brier score in every repeat overall, middle and high": all(
        max(repeats("delta_brier", group, "ridge_eligible")) < 0 for group in ("all", "middle", "high")),
    "every mean gap is positive in low and middle and negative in high": all(
        (value < 0) == (group == "high") for (group, _), value in gap.items() if group != "all"),
    "every high-group gap is negative in every repeat": all(
        max(repeats("calibration_gap", "high", name)) < 0 for name in ("clinical", *STRATEGIES)),
    "no comparable pair has tied scores": all(
        int(row["clinical_tied_pairs"]) + int(row["strategy_tied_pairs"]) == 0 for row in within.values()),
    "survival-only reorders the most pairs with more harms than corrections":
        max(reordered, key=reordered.__getitem__) == "survival_only"
        and int(within["survival_only"]["harms"]) > int(within["survival_only"]["corrections"]),
    "HYDRA reorders more pairs than ridge but gains less": reordered["hydra"] > reordered["ridge_eligible"]
        and ranking["hydra"][0][0] < ranking["ridge_eligible"][0][0],
    "HYDRA has a wider high-group gap than clinical": gap["high", "hydra"] < gap["high", "clinical"],
    "only the 1.5 cap changes weights, and only in the low group": {
        (cap, group) for (cap, group, _), rows in risk.items()
        if any(int(row["weights_truncated"]) for row in rows)} == {("1.5", "low")},
}
broken = [claim for claim, holds in prose.items() if not holds]
if broken:
    raise SystemExit("The paper no longer matches the audit tables: " + "; ".join(broken))


RISK_DOT = 0.8  # mm, small enough to leave the narrow matched-control intervals visible


def signed(value, digits=4):
    return f"${value:+.{digits}f}$"


def text(x, y, content, align="l", size="footnotesize"):
    return rf"\put({x:.2f},{y:.2f}){{\makebox(0,0)[{align}]{{\{size} {content}}}}}"


def segment(x1, x2, y):
    return rf"\put({x1:.2f},{y:.2f}){{\line(1,0){{{x2 - x1:.2f}}}}}"


def tick(x, y, height):
    return rf"\put({x:.2f},{y:.2f}){{\line(0,1){{{height:.2f}}}}}"


def bootstrap(low, estimate, high, y, marker, size=1.6):
    """Draw a thick 95% interval. An open marker keeps its interior clear."""
    clear = 0.75 if marker == "open" else 0
    circle = r"\circle{1.41}" if marker == "open" else rf"\circle*{{{size}}}"
    return [r"\linethickness{1.1pt}", segment(low, estimate - clear, y),
            segment(estimate + clear, high, y), rf"\put({estimate:.2f},{y:.2f}){{{circle}}}",
            r"\thinlines"]


def repeat_range(low, estimate, high, y):
    """Draw a thin capped line for the smallest and largest repeat."""
    return [segment(low, high, y), tick(low, y - 0.8, 1.6), tick(high, y - 0.8, 1.6),
            rf"\put({estimate:.2f},{y:.2f}){{\circle*{{{RISK_DOT}}}}}"]


def axis(left, right, y, top, scale, ticks):
    parts = [segment(left, right, y)]
    for value, label in ticks:
        parts += [tick(scale(value), y - 1, 1), text(scale(value), y - 3, label, "", "scriptsize")]
    zero = scale(0)
    count = int((top - y) / 1.5)
    return parts + [rf"\multiput({zero:.2f},{y:.2f})(0,1.5){{{count}}}{{\line(0,1){{0.6}}}}"]


picture = []

# Panel A: change in concordance, within-fold pairs against the pooled benchmark.
def x_c(value):
    return 30 + (value + 0.02) * 80 / 0.07


picture += [text(0, 139, r"\textbf{(a) Change in concordance versus clinical}", size="small")]
picture += bootstrap(31, 34, 37, 133, "filled") + [text(39, 133, "within-fold pairs")]
picture += bootstrap(67, 70, 73, 133, "open") + [text(75, 133, "all pairs, pooled across folds")]
picture += [text(160, 133, r"$\Delta C$ [95\% interval]", "r")]
picture += axis(30, 110, 82, 129, x_c, [(v / 100, f"${v / 100:.2f}$") for v in range(-2, 6)])
picture += [text(70, 75, r"$\Delta C$ (positive values favor the strategy)", "")]
for index, (name, label) in enumerate(STRATEGIES.items()):
    y = 125.0 - 9 * index
    picture.append(text(0, y - 1.9, label))
    for offset, marker, (estimate, low, high) in zip((0, 3.8), ("filled", "open"), ranking[name]):
        picture += bootstrap(x_c(low), x_c(estimate), x_c(high), y - offset, marker)
        picture.append(text(160, y - offset, f"{signed(estimate)} [{signed(low)}, {signed(high)}]",
                            "r", "scriptsize"))

# Panel B: change in the three-year Brier score by clinical risk group.
picture += [text(0, 67, r"\textbf{(b) Change in three-year Brier score versus clinical}", size="small")]
picture += bootstrap(31, 34, 37, 61, "filled", RISK_DOT) + [text(39, 61, r"95\% patient bootstrap")]
picture += repeat_range(83, 86, 89, 61) + [text(91, 61, "smallest to largest of ten repeats")]
for column, (group, heading) in enumerate(GROUPS.items()):
    left = 30 + 33.5 * column

    def x_b(value):
        return left + (value + 0.024) * 29.5 / 0.041

    rows = risk["none", group, "clinical"]
    deaths = sorted({int(row["events_by_horizon"]) for row in rows})
    span = f"{deaths[0]}--{deaths[-1]}" if len(deaths) > 1 else f"{deaths[0]}"
    picture += [text(left + 14.75, 54.5, heading, "", "scriptsize"),
                text(left + 14.75, 51, f"$n={rows[0]['n']}$; {span} deaths", "", "scriptsize")]
    picture += axis(left, left + 29.5, 10, 48, x_b, [(v / 1000, f"${v}$") for v in (-20, -10, 0, 10)])
    for index, name in enumerate(STRATEGIES):
        y = 44 - 7.5 * index
        values = repeats("delta_brier", group, name)
        if group == "all":
            estimate, low, high = brier_bootstrap[name]
            picture += bootstrap(x_b(low), x_b(estimate), x_b(high), y + 1.4, "filled", RISK_DOT)
            y -= 1.4
        picture += repeat_range(x_b(min(values)), x_b(fmean(values)), x_b(max(values)), y)
for index, label in enumerate(STRATEGIES.values()):
    picture.append(text(0, 44 - 7.5 * index, label))
picture.append(text(95, 3, r"$\Delta$Brier $\times 10^3$ (negative values favor the strategy)", ""))

low_group = risk["none", "low", "clinical"]
capped = [count for row in risk["1.5", "low", "clinical"] if (count := int(row["weights_truncated"]))]
macros = {
    "Pairs": f"{int(within['hydra']['comparable_pairs']):,}",
    "Draws": f"{int(within['hydra']['bootstrap_draws']):,}",
    "Seed": within["hydra"]["seed"],
    "MaxWeight": f"{max(float(row['max_raw_weight']) for rows in risk.values() for row in rows):.2f}",
    "CapLow": min(capped),
    "CapHigh": max(capped),
    "CapRepeats": len(capped),
    "LowDeathsMin": min(int(row["events_by_horizon"]) for row in low_group),
    "LowDeathsMax": max(int(row["events_by_horizon"]) for row in low_group),
    "HydraLowRaw": signed(1000 * fmean(repeats("delta_brier", "low", "hydra")), 2),
    "HydraLowCapped": signed(1000 * fmean(repeats("delta_brier", "low", "hydra", "1.5")), 2),
}
for prefix, name in (("Hydra", "hydra"), ("Ridge", "ridge_eligible"), ("Control", "matched_control")):
    estimate, low, high = ranking[name][0]
    macros |= {f"{prefix}C": signed(estimate), f"{prefix}CLow": signed(low), f"{prefix}CHigh": signed(high)}
for prefix, name in (("Hydra", "hydra"), ("Ridge", "ridge_eligible"), ("Survival", "survival_only")):
    macros[f"{prefix}Reordered"] = rf"{reordered[name]:.1f}\%"
    macros |= {f"{prefix}{change.title()}": f"{int(within[name][change]):,}"
               for change in ("corrections", "harms")}
for prefix, name in (("Hydra", "hydra"), ("Ridge", "ridge_eligible")):
    estimate, low, high = brier_bootstrap[name]
    macros |= {
        f"{prefix}Brier": signed(estimate), f"{prefix}BrierLow": signed(low), f"{prefix}BrierHigh": signed(high),
    }
for prefix, name in (("Clinical", "clinical"), ("Hydra", "hydra"), ("Ridge", "ridge_eligible")):
    macros |= {f"{prefix}GapAll": signed(gap["all", name], 2), f"{prefix}GapHigh": signed(gap["high", name], 2)}

table = []
for name, label in {"clinical": "Clinical", **STRATEGIES}.items():
    cells = [signed(gap[group, name], 2) for group in GROUPS]
    cells += ["reference" if group == "all" else "" for group in GROUPS] if name == "clinical" else [
        signed(1000 * fmean(repeats("delta_brier", group, name)), 2) for group in GROUPS]
    table.append(" & ".join([label, *cells]) + r" \\")

pair_table = []
for name, label in STRATEGIES.items():
    row = within[name]
    pair_table.append(" & ".join([
        label, f"{int(row['corrections']):,}", f"{int(row['harms']):,}",
        f"{float(row['gain']):.4f}", f"{float(row['loss']):.4f}", f"{reordered[name]:.1f}",
        signed(ranking[name][0][0])]) + r" \\")

header = [
    "% Generated by analysis/paired_figure.py from results/tables/within_fold.csv,",
    "% risk_audit.csv and nested_benchmark_summary.csv. Do not edit by hand.",
]
lines = [
    *header,
    r"\begin{figure}[htbp]",
    r"\centering",
    r"\setlength{\unitlength}{1mm}",
    r"\begin{picture}(160,142)",
    r"\thinlines",
    *picture,
    r"\end{picture}",
    r"\caption{Paired audits of the saved benchmark predictions, each strategy versus the clinical model on the same patients and folds. (a) Thick lines are 95\% percentile intervals from 1,000 patient-bootstrap draws. The within-fold and pooled estimates use different pair sets and separate bootstrap runs. (b) Dots are means over ten repeats. The thick line is the stored patient-bootstrap interval, which exists only for the whole cohort. Thin capped lines span the smallest and largest repeat. They show variation over redrawn folds in the same patients and are not confidence intervals. Clinical risk groups are thirds of the clinical predictions within each repeat, and deaths are counted through day 1,095. All intervals are pointwise and hold the fitted models fixed.}",
    r"\label{fig:paired-audit}",
    r"\end{figure}",
    r"\begin{table}[htbp]",
    r"\centering",
    r"\caption{Corrected and harmed pair orderings versus the clinical model, among pairs scored by the same fitted model. Counts are summed over ten repeats and reuse patients, so they are not independent observations. Gain and loss are the shares of comparable pairs corrected and harmed, averaged over repeats, and $\Delta C$ is gain minus loss. Reordered is their sum. No comparable pair had tied scores. Intervals for $\Delta C$ are in Figure~\ref{fig:paired-audit}a.}",
    r"\label{tab:paired-pairs}",
    r"\footnotesize",
    r"\begin{tabular}{lrrrrrr}",
    r"\toprule",
    r"Strategy & Corrections & Harms & Gain & Loss & Reordered (\%) & $\Delta C$ \\",
    r"\midrule",
    *pair_table,
    r"\bottomrule",
    r"\end{tabular}",
    r"\end{table}",
    r"\begin{table}[htbp]",
    r"\centering",
    r"\caption{Three-year calibration gaps and Brier changes, averaged over ten repeats. The gap is mean predicted risk minus Kaplan--Meier event risk at day 1,095 in percentage points, so positive values mean overprediction. Brier changes are strategy minus clinical, multiplied by $10^3$, with uncapped weights. Groups are thirds of clinical predicted risk. No interval was computed for the gaps or for the group-specific Brier changes.}",
    r"\label{tab:paired-audit}",
    r"\footnotesize",
    r"\setlength{\tabcolsep}{4pt}",
    r"\begin{tabular}{lrrrrrrrr}",
    r"\toprule",
    r" & \multicolumn{4}{c}{Calibration gap (points)} & \multicolumn{4}{c}{$\Delta$Brier $\times 10^3$} \\",
    r"\cmidrule(lr){2-5}\cmidrule(lr){6-9}",
    r"Strategy & Overall & Low & Middle & High & Overall & Low & Middle & High \\",
    r"\midrule",
    *table,
    r"\bottomrule",
    r"\end{tabular}",
    r"\end{table}",
]
OUTPUT.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
definitions = [rf"\newcommand{{\Audit{key}}}{{{value}}}" for key, value in macros.items()]
MACROS.write_text("\n".join(header + definitions) + "\n", encoding="utf-8", newline="\n")
print(f"Wrote {MACROS.relative_to(ROOT).as_posix()}: {len(macros)} macros")
print(f"Wrote {OUTPUT.relative_to(ROOT).as_posix()}: one figure, two tables")
