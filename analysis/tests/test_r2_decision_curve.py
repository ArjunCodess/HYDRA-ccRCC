import csv
import math
import random
import tempfile
import unittest
from pathlib import Path

from analysis import r2_decision_curve as dc
from analysis.risk_audit import HORIZON, Prediction, horizon_outcomes, read_predictions

H = HORIZON


def repeats_from(outcomes, risks_by_strategy, repeat_count=1):
    """Build the parser's structure: repeat -> strategy -> patient -> Prediction."""
    out = {}
    for repeat in range(1, repeat_count + 1):
        out[repeat] = {
            strategy: {
                f"P{i:03d}": Prediction(time, event, 1, risks[repeat - 1][i]
                                        if isinstance(risks[0], list) else risks[i])
                for i, (time, event) in enumerate(outcomes)
            }
            for strategy, risks in risks_by_strategy.items()
        }
    return out


def synthetic(n=60, seed=7):
    rng = random.Random(seed)
    outcomes = []
    for _ in range(n):
        time = rng.uniform(100, 2000)
        outcomes.append((time, 1 if rng.random() < 0.5 else 0))
    clinical = [rng.random() * 0.6 for _ in range(n)]
    model = [min(1, max(0, r + rng.uniform(-0.1, 0.1))) for r in clinical]
    return outcomes, clinical, model


class WeightTest(unittest.TestCase):
    def test_hand_calculated_weights(self):
        times = [1, 2, H, H + 1]
        events = [0, 1, 0, 1]
        targets, weights, censor_survival, event_risk = dc.censoring_weights(times, events)
        self.assertEqual(targets, [0, 1, 0, 0])
        self.assertAlmostEqual(weights[1], 4 / 3)
        self.assertEqual(weights[0], 0)
        self.assertEqual(weights[2], 0)
        self.assertAlmostEqual(weights[3], 8 / 3)
        self.assertAlmostEqual(censor_survival, 3 / 8)
        self.assertAlmostEqual(event_risk, 1 / 3)

    def test_event_and_censoring_at_horizon_with_ties(self):
        times = [0, H - 0.5, H, H, H + 0.5]
        events = [0, 0, 1, 0, 0]
        targets, weights, censor_survival, event_risk = dc.censoring_weights(times, events)
        self.assertEqual(targets, [0, 0, 1, 0, 0])
        self.assertEqual((weights[0], weights[1], weights[3]), (0, 0, 0))
        # Censoring survival before the tie at H is 1/2 * ... : 5 -> 4 -> 3 at risk.
        self.assertAlmostEqual(weights[2], 5 / 3)
        self.assertAlmostEqual(weights[4], 2.5)
        self.assertAlmostEqual(censor_survival, 0.4)
        self.assertAlmostEqual(event_risk, 1 / 3)

    def test_multiplicities_equal_expanded_sample(self):
        times = [10, 500, 900, H, H + 50, 2000]
        events = [1, 0, 1, 1, 0, 0]
        mult = [2, 0, 1, 3, 1, 2]
        targets, weights, censor_survival, event_risk = dc.censoring_weights(times, events, mult)
        expanded_times, expanded_events, owner = [], [], []
        for i, m in enumerate(mult):
            expanded_times += [times[i]] * m
            expanded_events += [events[i]] * m
            owner += [i] * m
        t2, w2, g2, r2 = dc.censoring_weights(expanded_times, expanded_events)
        self.assertAlmostEqual(censor_survival, g2)
        self.assertAlmostEqual(event_risk, r2)
        for j, i in enumerate(owner):
            self.assertAlmostEqual(weights[i], w2[j])
            self.assertEqual(targets[i], t2[j])
        self.assertEqual(weights[1], 0)

    def test_support_flag(self):
        times = [1, 2]
        self.assertFalse(dc.supported(0.0, 1.0, times, [1, 1]))
        self.assertFalse(dc.supported(0.5, 0.5, [1, 1], [1, 1]))
        self.assertTrue(dc.supported(0.5, 0.5, [1, H], [1, 1]))
        self.assertTrue(dc.supported(0.5, 1.0, [1, 1], [1, 1]))
        self.assertFalse(dc.supported(0.5, 0.5, [1, H], [1, 0]))


class NetBenefitTest(unittest.TestCase):
    times = [1, 2, H, H + 1]
    events = [0, 1, 0, 1]

    def setUp(self):
        self.targets, self.weights, _, _ = dc.censoring_weights(self.times, self.events)

    def test_hand_calculated_net_benefit(self):
        risks = [0.1, 0.4, 0.3, 0.2]
        flags = [dc.treat(r, 0.25) for r in risks]
        value = dc.net_benefit(flags, self.targets, self.weights, [1] * 4, 0.25)
        self.assertAlmostEqual(value, (4 / 3) / 4)
        # Flagging the patient who survived past the horizon adds a weighted false positive.
        flags = [0, 1, 0, 1]
        value = dc.net_benefit(flags, self.targets, self.weights, [1] * 4, 0.25)
        self.assertAlmostEqual(value, (4 / 3 - (1 / 3) * (8 / 3)) / 4)

    def test_treat_all_and_none(self):
        p = 0.25
        value = dc.net_benefit([1] * 4, self.targets, self.weights, [1] * 4, p)
        self.assertAlmostEqual(value, (4 / 3 - (8 / 3) / 3) / 4)
        self.assertEqual(dc.net_benefit([0] * 4, self.targets, self.weights, [1] * 4, p), 0)

    def test_threshold_tie_is_treated(self):
        self.assertEqual(dc.treat(0.25, 0.25), 1)
        self.assertEqual(dc.treat(0.15, 0.15), 1)
        self.assertEqual(dc.treat(0.1499999, 0.15), 0)

    def test_cap_changes_weights_not_denominator(self):
        capped = dc.capped(self.weights, 2)
        self.assertAlmostEqual(capped[3], 2)
        value = dc.net_benefit([1] * 4, self.targets, capped, [1] * 4, 0.25)
        self.assertAlmostEqual(value, (4 / 3 - 2 / 3) / 4)
        self.assertEqual(dc.capped(self.weights, None), self.weights)


class IntervalTest(unittest.TestCase):
    def test_percentile_linear_interpolation(self):
        values = list(range(11))
        self.assertAlmostEqual(dc.percentile(values, 0.025), 0.25)
        self.assertAlmostEqual(dc.percentile(values, 0.975), 9.75)
        self.assertEqual(dc.interval([]), (None, None))
        self.assertEqual(dc.interval([3.0]), (3.0, 3.0))


class TableTest(unittest.TestCase):
    def setUp(self):
        self.outcomes, self.clinical, self.model = synthetic()
        self.repeats = repeats_from(self.outcomes, {
            "clinical": self.clinical, "model": self.model, "null": self.clinical})

    def rows(self, **kwargs):
        rows = dc.build_rows(self.repeats, draws=kwargs.get("draws", 60),
                             seed=kwargs.get("seed", 5))
        return {(r["threshold"], r["strategy"], r["weight_cap"]): r for r in rows}

    def test_null_paired_contrast_is_exactly_zero(self):
        rows = self.rows()
        for p in dc.THRESHOLDS:
            row = rows[p, "null", "none"]
            self.assertEqual(row["delta_net_benefit"], 0)
            self.assertEqual((row["delta_ci_low"], row["delta_ci_high"]), (0, 0))
            self.assertEqual(rows[p, "clinical", "none"]["delta_ci_low"], 0)

    def test_contrast_and_references_and_counts(self):
        rows = self.rows()
        self.assertEqual(len(rows), len(dc.THRESHOLDS) * 5 * len(dc.CAPS))
        for p in dc.THRESHOLDS:
            none = rows[p, dc.TREAT_NONE, "none"]
            self.assertEqual(none["net_benefit"], 0)
            self.assertEqual(none["fraction_treated"], 0)
            everyone = rows[p, dc.TREAT_ALL, "none"]
            self.assertEqual(everyone["fraction_treated"], 1)
            model = rows[p, "model", "none"]
            self.assertAlmostEqual(
                model["delta_net_benefit"],
                model["net_benefit"] - rows[p, "clinical", "none"]["net_benefit"])
            self.assertEqual(model["n"], len(self.outcomes))
            self.assertGreater(model["effective_sample_size"], 0)
            self.assertLessEqual(model["effective_sample_size"], model["n"])
            self.assertEqual(model["bootstrap_draws"], 60)
            self.assertEqual(model["status"], "ok")

    def test_point_estimate_matches_direct_calculation(self):
        rows = self.rows()
        targets, weights, *_ = dc.censoring_weights(
            [t for t, _ in self.outcomes], [e for _, e in self.outcomes])
        for p in (0.05, 0.3):
            flags = [dc.treat(r, p) for r in self.model]
            direct = dc.net_benefit(flags, targets, weights, [1] * len(flags), p)
            self.assertAlmostEqual(rows[p, "model", "none"]["net_benefit"], direct)

    def test_repeat_level_net_benefit_is_averaged_equally(self):
        n = len(self.outcomes)
        first = self.clinical
        second = [min(1, r + 0.2) for r in self.clinical]
        repeats = repeats_from(self.outcomes, {"clinical": [first, second]}, repeat_count=2)
        rows = {(r["threshold"], r["strategy"], r["weight_cap"]): r
                for r in dc.build_rows(repeats, draws=20, seed=1)}
        targets, weights, *_ = dc.censoring_weights(
            [t for t, _ in self.outcomes], [e for _, e in self.outcomes])
        for p in dc.THRESHOLDS:
            values = [dc.net_benefit([dc.treat(r, p) for r in risks], targets, weights,
                                     [1] * n, p) for risks in (first, second)]
            self.assertAlmostEqual(rows[p, "clinical", "none"]["net_benefit"],
                                   sum(values) / 2)

    def test_paired_bootstrap_shares_draws_and_weights(self):
        outcomes = self.outcomes
        times, events = [t for t, _ in outcomes], [e for _, e in outcomes]
        ids, t2, e2, arms, flags = dc.prepare(self.repeats)
        self.assertEqual((t2, e2), (times, events))
        boot = dc.bootstrap(t2, e2, arms, flags, 25, 11, (None,))
        for sample, mult in boot[None]:
            self.assertEqual(sum(mult), len(times))
            if sample is None:
                continue
            for p in dc.THRESHOLDS:
                # Paired contrasts are differences of same-draw estimates.
                self.assertEqual(sample["null", p] - sample["clinical", p], 0)
                targets, weights, *_ = dc.censoring_weights(times, events, mult)
                expected = dc.net_benefit(flags["model", p], targets, weights, mult, p)
                self.assertAlmostEqual(sample["model", p], expected)

    def test_reproducible_and_seed_dependent(self):
        self.assertEqual(self.rows(seed=3), self.rows(seed=3))
        a, b = self.rows(seed=3), self.rows(seed=4)
        key = (0.2, "model", "none")
        self.assertNotEqual(a[key]["net_benefit_ci_low"], b[key]["net_benefit_ci_low"])
        self.assertEqual(a[key]["net_benefit"], b[key]["net_benefit"])

    def test_unsupported_strata_are_blank_and_flagged(self):
        outcomes = [(10 + i, (i + 1) % 2) for i in range(20)]  # follow-up ends before horizon
        risks = [0.05 * (i % 8) for i in range(20)]
        repeats = repeats_from(outcomes, {"clinical": risks, "model": risks})
        rows = dc.build_rows(repeats, draws=10, seed=1)
        for row in rows:
            self.assertEqual(row["ipcw_supported"], 0)
            self.assertEqual(row["status"], "unsupported_point_estimate")
            for field in ("net_benefit", "delta_net_benefit", "net_benefit_ci_low",
                          "delta_ci_high", "fraction_treated_ci_low"):
                self.assertIsNone(row[field])
            self.assertLess(row["valid_fraction"], dc.MIN_VALID_FRACTION)

    def test_too_few_valid_draws_suppresses_intervals(self):
        # One late survivor: most bootstrap samples omit them and become unsupported.
        outcomes = [(10 + i, i % 2) for i in range(19)] + [(H + 100, 0)]
        risks = [0.05 * (i % 8) for i in range(20)]
        repeats = repeats_from(outcomes, {"clinical": risks, "model": risks})
        rows = dc.build_rows(repeats, draws=200, seed=1)
        self.assertTrue(all(r["ipcw_supported"] == 1 for r in rows))
        self.assertTrue(all(r["valid_fraction"] < dc.MIN_VALID_FRACTION for r in rows))
        for row in rows:
            self.assertEqual(row["status"], "insufficient_valid_draws")
            self.assertIsNotNone(row["net_benefit"])
            self.assertIsNone(row["net_benefit_ci_low"])
            self.assertIsNone(row["delta_ci_high"])

    def test_cap_sensitivity_matches_weight_cap_ten(self):
        rows = self.rows()
        row = rows[0.1, "model", 10]
        self.assertEqual(row["weight_cap"], 10)
        self.assertEqual(row["weights_truncated"], 0)
        self.assertAlmostEqual(row["net_benefit"], rows[0.1, "model", "none"]["net_benefit"])


class StoredPredictionTest(unittest.TestCase):
    """Cross-check against the independently written risk-audit weights on the cache."""

    path = dc.TABLES / "nested_benchmark_predictions.csv"

    @unittest.skipUnless(path.exists(), "cached predictions not present")
    def test_weights_and_net_benefit_agree_with_risk_audit(self):
        repeats = read_predictions(self.path)
        values = {p: [] for p in dc.THRESHOLDS}
        for repeat, arms in sorted(repeats.items()):
            patients = sorted(arms["clinical"])
            preds = [arms["clinical"][p] for p in patients]
            _, _, audit_targets, audit_weights = horizon_outcomes(preds)
            targets, weights, *_ = dc.censoring_weights(
                [x.time for x in preds], [x.event for x in preds])
            self.assertEqual(targets, audit_targets)
            for mine, theirs in zip(weights, audit_weights):
                self.assertAlmostEqual(mine, theirs, places=12)
            for p in dc.THRESHOLDS:
                odds = p / (1 - p)
                risks = [arms["hydra"][q].risk for q in patients]
                tp = sum(w for r, y, w in zip(risks, audit_targets, audit_weights)
                         if r >= p and y)
                fp = sum(w for r, y, w in zip(risks, audit_targets, audit_weights)
                         if r >= p and not y)
                values[p].append((tp - odds * fp) / len(patients))
        ids, times, events, arm_names, flags = dc.prepare(repeats)
        targets, weights, *_ = dc.censoring_weights(times, events)
        for p in dc.THRESHOLDS:
            mine = dc.net_benefit(flags["hydra", p], targets, weights, [1] * len(ids), p)
            self.assertAlmostEqual(mine, sum(values[p]) / len(values[p]), places=12)


class CliTest(unittest.TestCase):
    def test_write_and_parser_round_trip(self):
        outcomes, clinical, model = synthetic(40, 2)
        with tempfile.TemporaryDirectory() as folder:
            folder = Path(folder)
            source = folder / "predictions.csv"
            with source.open("w", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(["patient_barcode", "os_time", "os_event", "lp", "risk3",
                                 "repeat_id", "fold", "strategy", "selected_gene"])
                for strategy, risks in (("clinical", clinical), ("model", model)):
                    for i, (time, event) in enumerate(outcomes):
                        writer.writerow([f"P{i:03d}", time, event, 0, risks[i], 1, 1,
                                         strategy, "NA"])
            rows = dc.build_rows(read_predictions(source), draws=15, seed=9)
            first, second = folder / "a.csv", folder / "b.csv"
            dc.write(rows, first)
            dc.write(dc.build_rows(read_predictions(source), draws=15, seed=9), second)
            self.assertEqual(first.read_bytes(), second.read_bytes())
            self.assertNotIn(b"\r", first.read_bytes())
            with first.open(newline="") as stream:
                table = list(csv.DictReader(stream))
            self.assertEqual(list(table[0]), list(dc.FIELDS))
            self.assertEqual(len(table), len(rows))
            self.assertTrue(all(math.isfinite(float(r["net_benefit"])) for r in table))
            self.assertNotIn("P000", first.read_text())

    def test_invalid_inputs_are_rejected_by_parser(self):
        with tempfile.TemporaryDirectory() as folder:
            source = Path(folder) / "bad.csv"
            source.write_text("patient_barcode,os_time\nA,1\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                read_predictions(source)


if __name__ == "__main__":
    unittest.main()
