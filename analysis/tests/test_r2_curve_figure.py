import csv
import re
import unittest

from analysis import r2_curve_figure as figure


class CurveFigureTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tex = figure.render_figure(figure.DEFAULT_INPUT)

    def test_regeneration_matches_saved_artifact(self):
        self.assertEqual(self.tex.encode("utf-8"), figure.DEFAULT_OUTPUT.read_bytes())

    def test_all_plotted_estimates_and_intervals_match_csv(self):
        with figure.DEFAULT_INPUT.open(encoding="utf-8", newline="") as source:
            rows = {
                (float(row["threshold"]), row["strategy"]): row
                for row in csv.DictReader(source)
                if row["weight_cap"] == "none" and row["comparator"] == "clinical"
            }

        ticks = dict(re.findall(r"\\put\((\d+),22\)\{\\makebox\(0,0\)\{(\d+)\}\}", self.tex))
        self.assertEqual(list(map(int, ticks.values())), [5, 10, 15, 20, 25, 30])
        y_ticks = re.findall(
            r"\\put\(32,([\d.]+)\)\{\\makebox\(0,0\)\[r\]\{\$([\d.-]+)\$\}\}", self.tex
        )
        first_y, first_value = map(float, y_ticks[0])
        last_y, last_value = map(float, y_ticks[-1])
        units_per_point = (last_value - first_value) / (last_y - first_y)
        intervals = {
            int(x): (float(y), float(height))
            for x, y, height in re.findall(r"\\rTwoInterval\{(\d+)\}\{([\d.]+)\}\{([\d.]+)\}", self.tex)
        }
        points = re.findall(r"\\put\((\d+),(\d+\.\d+)\)\{\\rTwo(Hydra|Ridge)Mark\}", self.tex)
        self.assertEqual(len(intervals), 12)
        self.assertEqual(len(points), 12)
        seen = set()
        for x, y, marker in points:
            offset, strategy = (-5, "hydra") if marker == "Hydra" else (5, "ridge_eligible")
            threshold = int(ticks[str(int(x) - offset)])
            seen.add((threshold, strategy))
            row = rows[threshold / 100, strategy]
            lower_y, height = intervals[int(x)]
            for field, coordinate in (
                ("delta_net_benefit", float(y)),
                ("delta_ci_low", lower_y),
                ("delta_ci_high", lower_y + height),
            ):
                value = first_value + (coordinate - first_y) * units_per_point
                with self.subTest(threshold=threshold, strategy=strategy, field=field):
                    self.assertAlmostEqual(value, float(row[field]), delta=1e-6)
        self.assertEqual(len(seen), 12)


if __name__ == "__main__":
    unittest.main()
