"""Compare nested benchmark strategies with clinical inside each fitted fold.

Run from the repository root with python analysis/within_fold.py. A pair counts
only when both patients were scored by the same fold model, so an offset between
fold models cannot change any result. The output holds aggregates only.
"""
import csv
import math
import random
import statistics
from collections import defaultdict
from operator import mul
from pathlib import Path

SEED = 20260725 + 53  # RESAMPLING$seed in 00_config.R plus an unused stage offset
DRAWS = 1000
PREDICTIONS = Path("results/tables/nested_benchmark_predictions.csv")
OUTPUT = Path("results/tables/within_fold.csv")

# Credit is 1 for a concordant pair, 0.5 for a tied score and 0 for a discordant
# pair. Keys are (clinical credit, strategy credit).
CHANGES = {
    (0, 1): "corrections",
    (1, 0): "harms",
    (0.5, 1): "ties_resolved_correctly",
    (0, 0.5): "errors_softened_to_ties",
    (0.5, 0): "ties_resolved_wrongly",
    (1, 0.5): "correct_softened_to_ties",
}


def load_predictions(path):
    """Return {strategy: {(repeat, patient): (fold, time, event, lp)}}, validated once."""
    strategies = defaultdict(dict)
    outcomes = {}
    repeats = defaultdict(set)
    with open(path, encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            key = row["repeat_id"], row["patient_barcode"]
            strategy = strategies[row["strategy"]]
            if key in strategy:
                raise ValueError(f"{row['strategy']} scores a patient twice in repeat {key[0]}")
            if row["os_event"] not in ("0", "1"):
                raise ValueError("os_event must be 0 or 1")
            outcome = float(row["os_time"]), int(row["os_event"])
            lp = float(row["lp"])
            if not (math.isfinite(outcome[0]) and math.isfinite(lp)):
                raise ValueError("os_time and lp must be finite")
            if outcome[0] < 0:
                raise ValueError("os_time must not be negative")
            if outcomes.setdefault(key[1], outcome) != outcome:
                raise ValueError("A patient has conflicting outcomes")
            strategy[key] = (row["fold"], *outcome, lp)
            repeats[key[0]].add(key[1])
    if "clinical" not in strategies:
        raise ValueError("The clinical strategy is missing")
    if any(patients != outcomes.keys() for patients in repeats.values()):
        raise ValueError("Repeats do not cover the same patients")
    clinical_split = {key: value[0] for key, value in strategies["clinical"].items()}
    for name, strategy in strategies.items():
        if {key: value[0] for key, value in strategy.items()} != clinical_split:
            raise ValueError(f"{name} does not match the clinical patients and splits")
    return dict(strategies)


def comparable_pairs(clinical):
    """Return {repeat: [(earlier patient, later patient)]} within folds.

    The earlier patient must have an event. At equal times an event precedes a
    censored patient, as in survival::concordance, and two events do not compare.
    """
    folds = defaultdict(list)
    for (repeat, patient), (fold, time, event, _) in clinical.items():
        folds[repeat, fold].append((time, event, patient))
    pairs = defaultdict(list)
    for (repeat, _), members in folds.items():
        pairs[repeat] += [
            (first, second)
            for time, event, first in members if event
            for other_time, other_event, second in members
            if time < other_time or (time == other_time and not other_event)
        ]
    return dict(pairs)


def classify(pairs, clinical, strategy):
    """Split the pairs of each repeat by how the strategy changed their ranking."""
    changed = {}
    ties = {"clinical_tied_pairs": 0, "strategy_tied_pairs": 0}
    for repeat, members in pairs.items():
        groups = {name: ([], []) for name in CHANGES.values()}
        for first, second in members:
            before, after = (
                (score[repeat, first][3] > score[repeat, second][3])
                + 0.5 * (score[repeat, first][3] == score[repeat, second][3])
                for score in (clinical, strategy)
            )
            ties["clinical_tied_pairs"] += before == 0.5
            ties["strategy_tied_pairs"] += after == 0.5
            if before != after:
                firsts, seconds = groups[CHANGES[before, after]]
                firsts.append(first)
                seconds.append(second)
        changed[repeat] = groups
    return changed, ties


def pair_weight(firsts, seconds, weights):
    return sum(map(mul, map(weights.__getitem__, firsts), map(weights.__getitem__, seconds)))


def gain_and_loss(changed, totals, weights):
    """Return mean credit gained and lost per comparable pair, averaged over repeats."""
    gains, losses = [], []
    for repeat, groups in changed.items():
        n = {name: pair_weight(*group, weights) for name, group in groups.items()}
        gains.append((n["corrections"] + 0.5 * (
            n["ties_resolved_correctly"] + n["errors_softened_to_ties"])) / totals[repeat])
        losses.append((n["harms"] + 0.5 * (
            n["ties_resolved_wrongly"] + n["correct_softened_to_ties"])) / totals[repeat])
    return statistics.fmean(gains), statistics.fmean(losses)


def percentile_interval(values):
    """Return the 2.5th and 97.5th percentiles with inclusive interpolation."""
    cuts = statistics.quantiles(values, n=40, method="inclusive")
    return cuts[0], cuts[-1]


def repeat_delta_c(strategies):
    """Return {(repeat, strategy): delta_c} with each repeat treated as one fold.

    Every patient pair of a repeat is then comparable, which is the pooled
    concordance difference that nested_benchmark_repeat_metrics.csv stores.
    """
    clinical = {key: ("all", *value[1:]) for key, value in strategies["clinical"].items()}
    pairs = comparable_pairs(clinical)
    weights = dict.fromkeys({patient for _, patient in clinical}, 1)
    deltas = {}
    for name, strategy in strategies.items():
        pooled = {key: ("all", *value[1:]) for key, value in strategy.items()}
        changed, _ = classify(pairs, clinical, pooled)
        for repeat, groups in changed.items():
            gain, loss = gain_and_loss({repeat: groups}, {repeat: len(pairs[repeat])}, weights)
            deltas[repeat, name] = gain - loss
    return deltas


def analyze(strategies, draws=DRAWS, seed=SEED):
    clinical = strategies["clinical"]
    pairs = comparable_pairs(clinical)
    columns = {repeat: tuple(zip(*members)) for repeat, members in pairs.items()}
    totals = {repeat: len(members) for repeat, members in pairs.items()}
    patients = sorted({patient for _, patient in clinical})
    results = {name: classify(pairs, clinical, strategy)
               for name, strategy in strategies.items() if name != "clinical"}

    # One draw reweights the same patients in every repeat, fold and strategy.
    samples = {name: [] for name in results}
    rng = random.Random(seed)
    for _ in range(draws):
        weights = dict.fromkeys(patients, 0)
        for patient in rng.choices(patients, k=len(patients)):
            weights[patient] += 1
        drawn_totals = {repeat: pair_weight(*column, weights) for repeat, column in columns.items()}
        for name, (changed, _) in results.items():
            samples[name].append(gain_and_loss(changed, drawn_totals, weights))

    rows = []
    for name, (changed, ties) in results.items():
        gain, loss = gain_and_loss(changed, totals, dict.fromkeys(patients, 1))
        row = {"strategy": name, "patients": len(patients), "repeats": len(pairs),
               "comparable_pairs": sum(totals.values())}
        for change in CHANGES.values():
            row[change] = sum(len(groups[change][0]) for groups in changed.values())
        row |= ties
        for label, estimate, drawn in (
            ("delta_c", gain - loss, [won - lost for won, lost in samples[name]]),
            ("gain", gain, [won for won, _ in samples[name]]),
            ("loss", loss, [lost for _, lost in samples[name]]),
        ):
            low, high = percentile_interval(drawn)
            row |= {label: f"{estimate:.10f}", f"{label}_ci_low": f"{low:.10f}",
                    f"{label}_ci_high": f"{high:.10f}"}
        rows.append(row | {"bootstrap_draws": draws, "seed": seed})
    return rows


if __name__ == "__main__":
    table = analyze(load_predictions(PREDICTIONS))
    with open(OUTPUT, "w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, table[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(table)
    for row in table:
        print(f"{row['strategy']}: delta_c {row['delta_c']} "
              f"[{row['delta_c_ci_low']}, {row['delta_c_ci_high']}], "
              f"{row['corrections']} corrections, {row['harms']} harms")
