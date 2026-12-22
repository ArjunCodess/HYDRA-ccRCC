"""Paired decision curves for the fixed out-of-fold three-year risks.

Net benefit uses inverse-probability-of-censoring weights at day 1,095, illustrative
thresholds, and a paired patient bootstrap conditional on the saved predictions. Nothing
here recommends a threshold or an intervention. The risk parser in analysis/risk_audit.py
is imported read-only.
"""

import argparse
import csv
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.risk_audit import HORIZON, read_predictions  # noqa: E402

TABLES = ROOT / "results" / "tables"
THRESHOLDS = (0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
CAPS = (None, 10)
DRAWS = 1000
SEED = 2026122103
MIN_VALID_FRACTION = 0.95
PRECISION = 12  # decimal places written to the CSV
REFERENCE = "clinical"
TREAT_ALL = "treat_all"
TREAT_NONE = "treat_none"
FIELDS = (
    "threshold", "strategy", "comparator", "weight_cap", "n", "events_by_horizon",
    "followed_past_horizon", "censored_by_horizon", "censor_survival_at_horizon",
    "max_raw_weight", "weights_truncated", "effective_sample_size", "zero_weight_patients",
    "ipcw_supported", "fraction_treated", "fraction_treated_ci_low",
    "fraction_treated_ci_high", "net_benefit", "net_benefit_ci_low", "net_benefit_ci_high",
    "delta_net_benefit", "delta_ci_low", "delta_ci_high", "bootstrap_draws",
    "valid_draws", "valid_fraction", "status",
)


def treat(risk, threshold):
    """A patient is flagged at the threshold when risk is greater than or equal to it."""
    return 1 if risk >= threshold else 0


def censoring_weights(times, events, multiplicity=None):
    """Return event targets, IPCW weights, censoring survival and event risk at the horizon.

    `multiplicity` repeats each patient (bootstrap copies) and refits the censoring
    Kaplan-Meier curve on the multiplicity-expanded sample. Events through the horizon
    use censoring survival just before the event time, patients observed past the horizon
    use censoring survival at the horizon, and patients censored at or before it get zero.
    At tied times both curves use the risk set just before that time.
    """
    count = len(times)
    mult = [1] * count if multiplicity is None else multiplicity
    targets = [0] * count
    weights = [0.0] * count
    at_risk = sum(mult)
    censor_survival = event_survival = 1.0
    order = sorted(i for i in range(count) if mult[i] and times[i] <= HORIZON)
    order.sort(key=lambda i: times[i])
    position = 0
    while position < len(order):
        time = times[order[position]]
        tied = []
        while position < len(order) and times[order[position]] == time:
            tied.append(order[position])
            position += 1
        total = sum(mult[i] for i in tied)
        died = sum(mult[i] for i in tied if events[i])
        for i in tied:
            if events[i]:
                targets[i] = 1
                weights[i] = 1 / censor_survival if censor_survival > 0 else math.inf
        event_survival *= (at_risk - died) / at_risk
        censor_survival *= (at_risk - total + died) / at_risk
        at_risk -= total
    for i in range(count):
        if mult[i] and times[i] > HORIZON:
            weights[i] = 1 / censor_survival if censor_survival > 0 else math.inf
    return targets, weights, censor_survival, 1 - event_survival


def supported(censor_survival, event_risk, times, mult):
    """Supported when censoring survival is positive and either follow-up reaches the
    horizon or the event Kaplan-Meier risk has already reached one (as in risk_audit)."""
    if not censor_survival > 0:
        return False
    return event_risk == 1 or any(mult[i] and times[i] >= HORIZON for i in range(len(times)))


def net_benefit(flags, targets, weights, mult, threshold):
    """[sum(w*TP) - p/(1-p) * sum(w*FP)] / n with n the total multiplicity."""
    odds = threshold / (1 - threshold)
    n = sum(mult)
    true_pos = math.fsum(mult[i] * weights[i] * flags[i] * targets[i]
                         for i in range(len(flags)) if mult[i] and flags[i] and targets[i])
    false_pos = math.fsum(mult[i] * weights[i] * flags[i] * (1 - targets[i])
                          for i in range(len(flags)) if mult[i] and flags[i] and not targets[i]
                          and weights[i] > 0)
    return (true_pos - odds * false_pos) / n


def capped(weights, cap):
    return weights if cap is None else [min(w, cap) for w in weights]


def prepare(repeats):
    """Patient-level arrays: outcomes and, per strategy and threshold, the repeat-averaged
    treatment indicator. Averaging indicators equals averaging repeat net benefits because
    weights depend only on outcomes, which are identical in every repeat."""
    ids = sorted(next(iter(repeats.values()))["clinical"])
    first = next(iter(repeats.values()))["clinical"]
    times = [first[p].time for p in ids]
    events = [first[p].event for p in ids]
    strategies = sorted(next(iter(repeats.values())))
    n_repeats = len(repeats)
    flags = {}
    for strategy in strategies:
        for threshold in THRESHOLDS:
            flags[strategy, threshold] = [
                math.fsum(treat(arms[strategy][p].risk, threshold)
                          for _, arms in sorted(repeats.items())) / n_repeats
                for p in ids
            ]
    for threshold in THRESHOLDS:
        flags[TREAT_ALL, threshold] = [1.0] * len(ids)
        flags[TREAT_NONE, threshold] = [0.0] * len(ids)
    return ids, times, events, strategies + [TREAT_ALL, TREAT_NONE], flags


def percentile(sorted_values, fraction):
    """Linear interpolation between order statistics (R quantile type 7)."""
    position = (len(sorted_values) - 1) * fraction
    low = math.floor(position)
    high = math.ceil(position)
    return (sorted_values[low]
            + (sorted_values[high] - sorted_values[low]) * (position - low))


def interval(values):
    if not values:
        return None, None
    ordered = sorted(values)
    return percentile(ordered, 0.025), percentile(ordered, 0.975)


def estimate(times, events, arms, flags, mult, cap):
    """Net benefit per (arm, threshold) for one sample. None when unsupported."""
    targets, raw, censor_survival, event_risk = censoring_weights(times, events, mult)
    if not supported(censor_survival, event_risk, times, mult):
        return None, targets, raw, censor_survival
    weights = capped(raw, cap)
    out = {(arm, p): net_benefit(flags[arm, p], targets, weights, mult, p)
           for arm in arms for p in THRESHOLDS}
    return out, targets, raw, censor_survival


def bootstrap(times, events, arms, flags, draws, seed, caps):
    """Paired patient bootstrap. Every arm and repeat reuses one multiplicity vector."""
    rng = random.Random(seed)
    count = len(times)
    results = {cap: [] for cap in caps}
    for _ in range(draws):
        mult = [0] * count
        for _ in range(count):
            mult[int(rng.random() * count)] += 1
        for cap in caps:
            sample, *_ = estimate(times, events, arms, flags, mult, cap)
            results[cap].append((sample, mult))
    return results


def fraction_treated(flag, mult):
    return math.fsum(mult[i] * flag[i] for i in range(len(flag))) / sum(mult)


def rounded(value):
    if value is None:
        return ""
    return repr(round(value, PRECISION) + 0.0)


def build_rows(repeats, draws=DRAWS, seed=SEED):
    ids, times, events, arms, flags = prepare(repeats)
    count = len(ids)
    full = [1] * count
    boot = bootstrap(times, events, arms, flags, draws, seed, CAPS)
    rows = []
    for cap in CAPS:
        point, targets, raw, censor_survival = estimate(times, events, arms, flags, full, cap)
        weights = capped(raw, cap)
        positive = [w for w in weights if w > 0 and math.isfinite(w)]
        weight_total = math.fsum(positive)
        ess = (weight_total * weight_total / math.fsum(w * w for w in positive)
               if positive else 0.0)
        is_supported = point is not None
        events_by = sum(targets)
        past = sum(t > HORIZON for t in times)
        draws_for_cap = boot[cap]
        valid = [(s, m) for s, m in draws_for_cap if s is not None]
        reliable = bool(draws) and len(valid) / draws >= MIN_VALID_FRACTION
        for p in THRESHOLDS:
            for arm in arms:
                nb_draws = [s[arm, p] for s, _ in valid]
                delta_draws = [s[arm, p] - s[REFERENCE, p] for s, _ in valid]
                fr_draws = [fraction_treated(flags[arm, p], m) for _, m in valid]
                if is_supported and reliable:
                    status = "ok"
                elif not is_supported:
                    status = "unsupported_point_estimate"
                else:
                    status = "insufficient_valid_draws"
                show = status == "ok"
                lo, hi = interval(nb_draws) if show else (None, None)
                dlo, dhi = interval(delta_draws) if show else (None, None)
                flo, fhi = interval(fr_draws) if show else (None, None)
                rows.append({
                    "threshold": p, "strategy": arm, "comparator": REFERENCE,
                    "weight_cap": "none" if cap is None else cap,
                    "n": count, "events_by_horizon": events_by,
                    "followed_past_horizon": past,
                    "censored_by_horizon": count - events_by - past,
                    "censor_survival_at_horizon": censor_survival,
                    "max_raw_weight": max(raw),
                    "weights_truncated": 0 if cap is None else sum(w > cap for w in raw),
                    "effective_sample_size": ess,
                    "zero_weight_patients": sum(w == 0 for w in weights),
                    "ipcw_supported": int(is_supported),
                    "fraction_treated": fraction_treated(flags[arm, p], full),
                    "fraction_treated_ci_low": flo, "fraction_treated_ci_high": fhi,
                    "net_benefit": point[arm, p] if is_supported else None,
                    "net_benefit_ci_low": lo, "net_benefit_ci_high": hi,
                    "delta_net_benefit": (point[arm, p] - point[REFERENCE, p]
                                          if is_supported else None),
                    "delta_ci_low": dlo, "delta_ci_high": dhi,
                    "bootstrap_draws": draws, "valid_draws": len(valid),
                    "valid_fraction": len(valid) / draws if draws else 0.0,
                    "status": status,
                })
    return rows


def write(rows, path):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(FIELDS)
        for row in rows:
            writer.writerow([
                rounded(row[f]) if isinstance(row[f], float) or row[f] is None
                else row[f] for f in FIELDS
            ])


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--input", type=Path, default=TABLES / "nested_benchmark_predictions.csv")
    parser.add_argument("--output", type=Path, default=TABLES / "r2_decision_curve.csv")
    parser.add_argument("--draws", type=int, default=DRAWS)
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    rows = build_rows(read_predictions(args.input), args.draws, args.seed)
    write(rows, args.output)
    print(f"Wrote {len(rows)} aggregate rows to {args.output}")


if __name__ == "__main__":
    main()
