"""Audit fixed out-of-fold three-year risks against the paired clinical arm."""

import argparse
import csv
from dataclasses import dataclass
from itertools import groupby
from math import isclose, isfinite
from pathlib import Path
from statistics import mean


HORIZON = 1095
WEIGHT_CAPS = (None, 5, 2, 1.5)
BRIER_CSV_DECIMALS = 14
TABLES = Path(__file__).resolve().parents[1] / "results" / "tables"


@dataclass(frozen=True)
class Prediction:
    time: float
    event: int
    fold: int
    risk: float


def read_predictions(path):
    repeats = {}
    outcomes = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"patient_barcode", "repeat_id", "strategy", "fold",
                    "os_time", "os_event", "risk3"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("Prediction CSV is missing required columns")
        for line, row in enumerate(reader, start=2):
            if any(row[key] is None or not row[key].strip() for key in required):
                raise ValueError(f"Missing prediction value on line {line}")
            patient = row["patient_barcode"]
            strategy = row["strategy"]
            repeat = int(row["repeat_id"])
            time, event = float(row["os_time"]), int(row["os_event"])
            fold, risk = int(row["fold"]), float(row["risk3"])
            if (repeat < 1 or fold < 1 or not isfinite(time) or time < 0
                    or event not in (0, 1) or not 0 <= risk <= 1):
                raise ValueError(f"Invalid prediction value on line {line}")
            arm = repeats.setdefault(repeat, {}).setdefault(strategy, {})
            if patient in arm:
                raise ValueError(f"Duplicate prediction on line {line}")
            if outcomes.setdefault(patient, (time, event)) != (time, event):
                raise ValueError(f"Outcome mismatch on line {line}")
            arm[patient] = Prediction(time, event, fold, risk)

    if not repeats:
        raise ValueError("Prediction CSV is empty")
    strategies = set(next(iter(repeats.values())))
    for repeat, arms in repeats.items():
        if arms.keys() != strategies or "clinical" not in arms:
            raise ValueError(f"Strategy mismatch or missing clinical arm in repeat {repeat}")
        for strategy, arm in arms.items():
            if arm.keys() != outcomes.keys():
                raise ValueError(f"Patient mismatch in repeat {repeat}, strategy {strategy}")
            if any(arm[patient].fold != clinical.fold
                   for patient, clinical in arms["clinical"].items()):
                raise ValueError(f"Fold mismatch in repeat {repeat}, strategy {strategy}")
    return repeats


def clinical_groups(clinical):
    patients = sorted(clinical)
    risks = sorted(clinical[patient].risk for patient in patients)
    n = len(risks)
    low = risks[(n + 2) // 3 - 1]
    high = risks[(2 * n + 2) // 3 - 1]
    return {
        "all": patients,
        "low": [patient for patient in patients if clinical[patient].risk <= low],
        "middle": [patient for patient in patients if low < clinical[patient].risk <= high],
        "high": [patient for patient in patients if clinical[patient].risk > high],
    }


def horizon_outcomes(predictions):
    """Compute event KM and shared IPCW labels from the group's outcomes."""
    at_risk = len(predictions)
    event_survival = censor_survival = 1.0
    targets = [0] * at_risk
    weights = [0.0] * at_risk
    indices = sorted(range(at_risk), key=lambda i: predictions[i].time)
    for time, tied in groupby(indices, key=lambda i: predictions[i].time):
        if time > HORIZON:
            break
        tied = list(tied)
        events = [i for i in tied if predictions[i].event]
        for i in events:
            targets[i] = 1
            weights[i] = 1 / censor_survival
        event_survival *= (at_risk - len(events)) / at_risk
        censor_survival *= (at_risk - len(tied) + len(events)) / at_risk
        at_risk -= len(tied)
    for i, pred in enumerate(predictions):
        if pred.time > HORIZON:
            weights[i] = 1 / censor_survival
    return 1 - event_survival, censor_survival, targets, weights


def squared_error(target, risk):
    # Float exponentiation calls the platform libm pow, which can round differently.
    residual = target - risk
    return residual * residual


def audit(repeats):
    for repeat, arms in sorted(repeats.items()):
        clinical = arms["clinical"]
        for group, patients in clinical_groups(clinical).items():
            if not patients:
                continue
            preds = [clinical[patient] for patient in patients]
            observed, censor_survival, targets, weights = horizon_outcomes(preds)
            n_events = sum(targets)
            known_survivors = sum(pred.time > HORIZON for pred in preds)
            supported = censor_survival > 0 and (
                observed == 1 or any(pred.time >= HORIZON for pred in preds)
            )
            clinical_losses = [squared_error(target, pred.risk)
                               for target, pred in zip(targets, preds)]
            clinical_mean_risk = mean(pred.risk for pred in preds)
            for strategy, arm in sorted(arms.items()):
                risks = [arm[patient].risk for patient in patients]
                losses = [squared_error(target, risk) for target, risk in zip(targets, risks)]
                mean_risk = mean(risks)
                for cap in WEIGHT_CAPS:
                    capped = weights if cap is None else [min(w, cap) for w in weights]
                    yield {
                        "repeat_id": repeat,
                        "risk_group": group,
                        "strategy": strategy,
                        "horizon_days": HORIZON,
                        "weight_cap": "none" if cap is None else cap,
                        "n": len(patients),
                        "events_by_horizon": n_events,
                        "followed_past_horizon": known_survivors,
                        "censored_by_horizon": len(patients) - n_events - known_survivors,
                        "censor_survival_at_horizon": censor_survival,
                        "max_raw_weight": max(weights),
                        "weights_truncated": 0 if cap is None else sum(w > cap for w in weights),
                        "ipcw_supported": int(supported),
                        "mean_risk": mean_risk,
                        "clinical_mean_risk": clinical_mean_risk,
                        "km_event_risk": observed if supported else None,
                        "calibration_gap": mean_risk - observed if supported else None,
                        "clinical_calibration_gap": clinical_mean_risk - observed if supported else None,
                        "brier": mean(w * loss for w, loss in zip(capped, losses)) if supported else None,
                        "clinical_brier": mean(w * loss for w, loss in zip(capped, clinical_losses)) if supported else None,
                        "delta_brier": mean(w * (loss - baseline) for w, loss, baseline
                                            in zip(capped, losses, clinical_losses)) if supported else None,
                    }


def verify_reference(rows, path):
    actual = {(row["repeat_id"], row["strategy"]): row for row in rows
              if row["risk_group"] == "all" and row["weight_cap"] == "none"}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for reference in csv.DictReader(stream):
            key = (int(reference["repeat_id"]), reference["strategy"])
            result = actual.pop(key, None)
            if result is None or any(
                result[field] is None or not isclose(
                    result[field], float(reference[stored]), rel_tol=0, abs_tol=1e-12
                )
                for field, stored in (("brier", "brier3"), ("clinical_brier", "clinical_brier3"),
                                      ("delta_brier", "delta_brier3"))
            ):
                raise ValueError(f"Stored Brier metrics differ for repeat {key[0]}, strategy {key[1]}")
    if actual:
        raise ValueError("Stored Brier metrics are missing repeat-strategy pairs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=TABLES / "nested_benchmark_predictions.csv")
    parser.add_argument("--output", type=Path, default=TABLES / "risk_audit.csv")
    parser.add_argument("--reference", type=Path, help="verify overall Brier against stored repeat metrics")
    args = parser.parse_args()
    rows = list(audit(read_predictions(args.input)))
    if args.reference:
        verify_reference(rows, args.reference)
    with args.output.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            serialized = row.copy()
            for field in ("brier", "clinical_brier", "delta_brier"):
                value = row[field]
                if value is not None:
                    serialized[field] = f"{value:.{BRIER_CSV_DECIMALS}f}"
            writer.writerow(serialized)
    print(f"Wrote {len(rows)} aggregate rows to {args.output}")


if __name__ == "__main__":
    main()
