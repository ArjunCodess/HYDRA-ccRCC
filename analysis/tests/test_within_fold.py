"""Hand-checked synthetic tests for analysis/within_fold.py."""
import csv
import statistics
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import within_fold

FIELDS = ["patient_barcode", "os_time", "os_event", "lp", "repeat_id", "fold", "strategy"]
# Fold 1 has five comparable pairs: ab, ac, ad, bc and bd. c is censored before d.
# Fold 2 has one comparable pair, ef, because e has an event when f is censored.
# Fold 2 also holds g, an event tied in time with e, which gives the pair gf.
OUTCOMES = {"a": (1, 1, 1), "b": (2, 1, 1), "c": (3, 0, 1), "d": (4, 1, 1),
            "e": (5, 1, 2), "f": (5, 0, 2), "g": (5, 1, 2)}
CLINICAL = dict(a=3, b=4, c=1, d=4, e=1, f=2, g=2)
STRATEGY = dict(a=3, b=2, c=2, d=5, e=3, f=2, g=1)


def make_rows(scores, repeat="1"):
    return [dict(zip(FIELDS, (patient, *OUTCOMES[patient][:2], lp, repeat,
                              OUTCOMES[patient][2], name)))
            for name, values in scores.items() for patient, lp in values.items()]


class WithinFoldTest(unittest.TestCase):
    def load(self, rows):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "predictions.csv"
            with open(path, "w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, FIELDS)
                writer.writeheader()
                writer.writerows(rows)
            return within_fold.load_predictions(path)

    def test_comparable_pairs_by_hand(self):
        pairs = within_fold.comparable_pairs(self.load(make_rows({"clinical": CLINICAL}))["clinical"])
        self.assertEqual(sorted(pairs["1"]), [tuple(p) for p in ("ab", "ac", "ad", "bc", "bd", "ef", "gf")])

    def test_changes_and_ties_by_hand(self):
        # ab 0 to 1, ac stays 1, ad stays 0, bc 1 to 0.5, bd 0.5 to 0,
        # ef 0 to 1, gf 0.5 to 0. Gain is 2 / 7 and loss is 1.5 / 7.
        data = self.load(make_rows({"clinical": CLINICAL, "new": STRATEGY}))
        pairs = within_fold.comparable_pairs(data["clinical"])
        changed, ties = within_fold.classify(pairs, data["clinical"], data["new"])
        counts = {name: len(group[0]) for name, group in changed["1"].items() if group[0]}
        self.assertEqual(counts, {"corrections": 2, "correct_softened_to_ties": 1,
                                  "ties_resolved_wrongly": 2})
        self.assertEqual(ties, {"clinical_tied_pairs": 2, "strategy_tied_pairs": 1})
        gain, loss = within_fold.gain_and_loss(changed, {"1": 7}, dict.fromkeys(OUTCOMES, 1))
        self.assertAlmostEqual(gain, 2 / 7)
        self.assertAlmostEqual(loss, 1.5 / 7)

        # The reverse comparison swaps gain with loss and reaches the other tie changes.
        changed, _ = within_fold.classify(pairs, data["new"], data["clinical"])
        counts = {name: len(group[0]) for name, group in changed["1"].items() if group[0]}
        self.assertEqual(counts, {"harms": 2, "ties_resolved_correctly": 1,
                                  "errors_softened_to_ties": 2})

    def test_single_fold_repeat_by_hand(self):
        # With one fold, clinical scores 12 of 16 comparable pairs and the new
        # strategy scores 10.5, so delta_c is -1.5 / 16. Earlier deaths are a, b, d, e
        # and g, with c and f censored.
        data = self.load(make_rows({"clinical": CLINICAL, "new": STRATEGY}))
        deltas = within_fold.repeat_delta_c(data)
        self.assertEqual(deltas["1", "clinical"], 0)
        self.assertAlmostEqual(deltas["1", "new"], -1.5 / 16)
        self.assertEqual(sorted(deltas), [("1", "clinical"), ("1", "new")])

    def test_inclusive_percentiles_by_hand(self):
        # Inclusive interpolation puts the i-th of 40 cut points at position i of 0..40.
        # The exclusive method would give 0.05 and 40.95 instead of these.
        values = list(range(40, -1, -1))
        self.assertEqual(within_fold.percentile_interval(values), (1.0, 39.0))
        self.assertNotEqual(statistics.quantiles(values, n=40)[0], 1.0)

    def test_analyze_reports_inclusive_interval(self):
        data = self.cohort({"clinical": (0, 0), "new": (0, 0)})
        with mock.patch.object(within_fold, "percentile_interval",
                               wraps=within_fold.percentile_interval) as interval:
            row, = within_fold.analyze(data, draws=41)
        self.assertEqual(interval.call_count, 3)
        for call in interval.call_args_list:
            self.assertEqual(len(call.args[0]), 41)
        # With 41 draws the inclusive 2.5th and 97.5th percentiles are exactly the
        # second smallest and second largest draw of delta_c.
        sample = sorted(interval.call_args_list[0].args[0])
        self.assertEqual((row["delta_c_ci_low"], row["delta_c_ci_high"]),
                         (f"{sample[1]:.10f}", f"{sample[39]:.10f}"))

    def test_patient_weights_multiply_pairs(self):
        # Drawing a twice and c never leaves ab with weight 2 out of ab 2, ad 2,
        # bd 1, ef 1 and gf 1, so gain is (2 + 1) / 7 and loss is (0.5 + 0.5) / 7.
        data = self.load(make_rows({"clinical": CLINICAL, "new": STRATEGY}))
        pairs = within_fold.comparable_pairs(data["clinical"])
        changed, _ = within_fold.classify(pairs, data["clinical"], data["new"])
        weights = dict.fromkeys(OUTCOMES, 1) | {"a": 2, "c": 0}
        total = within_fold.pair_weight(*zip(*pairs["1"]), weights)
        self.assertEqual(total, 7)
        gain, loss = within_fold.gain_and_loss(changed, {"1": total}, weights)
        self.assertAlmostEqual(gain, 3 / 7)
        self.assertAlmostEqual(loss, 1 / 7)

    def cohort(self, offsets):
        """Forty synthetic patients, two repeats and two folds with score ties."""
        rows = []
        for repeat in (1, 2):
            for i in range(40):
                fold = (i // repeat) % 2
                for name, lp in (("clinical", i * 7 % 11), ("new", i * 5 % 13)):
                    rows.append(dict(zip(FIELDS, (f"p{i}", i * 3 % 17 + 1, int(i % 3 > 0),
                                                  lp + offsets[name][fold], repeat, fold, name))))
        return self.load(rows)

    def test_fold_offsets_and_seed(self):
        plain = within_fold.analyze(self.cohort({"clinical": (0, 0), "new": (0, 0)}), draws=50)
        shifted = within_fold.analyze(self.cohort({"clinical": (64, -8), "new": (-32, 16)}), draws=50)
        self.assertGreater(plain[0]["corrections"], 0)
        self.assertGreater(plain[0]["strategy_tied_pairs"], 0)
        self.assertEqual(plain, shifted)
        # Collapsing each repeat to one fold is the pooled metric, which ranks
        # patients across fold models and so does move with the same offsets.
        pooled = within_fold.repeat_delta_c(self.cohort({"clinical": (0, 0), "new": (0, 0)}))
        pooled_shifted = within_fold.repeat_delta_c(
            self.cohort({"clinical": (64, -8), "new": (-32, 16)}))
        self.assertNotEqual(pooled, pooled_shifted)
        other_seed = within_fold.analyze(self.cohort({"clinical": (0, 0), "new": (0, 0)}), draws=50, seed=1)
        self.assertEqual(plain[0]["delta_c"], other_seed[0]["delta_c"])
        self.assertNotEqual(plain[0]["delta_c_ci_low"], other_seed[0]["delta_c_ci_low"])

    def test_mismatched_inputs_fail(self):
        def broken(change):
            rows = make_rows({"clinical": CLINICAL, "new": STRATEGY})
            change(rows)
            return rows

        cases = {
            "twice": lambda rows: rows.append(rows[-1]),
            "conflicting outcomes": lambda rows: rows[-1].update(os_time=9),
            "patients and splits": lambda rows: rows.pop(),
            "new does not match": lambda rows: rows[-1].update(fold=1),
            "same patients": lambda rows: rows.extend(make_rows({"clinical": {"a": 1}}, "2")),
            "must be finite": lambda rows: rows[-1].update(lp="nan"),
            "0 or 1": lambda rows: rows[-1].update(os_event="NA"),
            "must not be negative": lambda rows: rows[0].update(os_time=-1),
            "not be negative": lambda rows: rows[-1].update(os_time="-1e-9"),
        }
        for message, change in cases.items():
            with self.subTest(message), self.assertRaisesRegex(ValueError, message):
                self.load(broken(change))

    def test_zero_follow_up_time_is_allowed(self):
        rows = make_rows({"clinical": CLINICAL})
        for row in rows:
            if row["patient_barcode"] == "a":
                row["os_time"] = 0
        pairs = within_fold.comparable_pairs(self.load(rows)["clinical"])
        self.assertIn(("a", "b"), pairs["1"])


if __name__ == "__main__":
    unittest.main()
