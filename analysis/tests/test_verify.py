"""Exercise verify.py on temporary fixtures, including deliberate failures."""
import hashlib
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path

VERIFY = Path(__file__).resolve().parents[2] / "verify.py"
INPUT = "results/tables/nested_benchmark_predictions.csv"
PREDICTIONS = "patient_barcode,lp\nA,1.5\nB,-0.5\n"
STUB = """
from pathlib import Path
rows = Path("results/tables/nested_benchmark_predictions.csv").read_text().splitlines()
Path("results/tables/{name}.csv").write_text("rows\\n" + str(len(rows) - 1) + "\\n")
"""


class VerifyFixtures(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        (self.root / "analysis/tests").mkdir(parents=True)
        (self.root / "results/tables").mkdir(parents=True)
        (self.root / INPUT).write_text(PREDICTIONS)
        for name in ("within_fold", "risk_audit", "r2_decision_curve"):
            self.write(f"analysis/{name}.py", STUB.format(name=name))
            self.write(f"results/tables/{name}.csv", "rows\n2\n")
        self.write("analysis/tests/test_stub.py", """
            import unittest
            class Stub(unittest.TestCase):
                def test_true(self):
                    self.assertTrue(True)
        """)

    def write(self, relative, text):
        (self.root / relative).write_text(textwrap.dedent(text) if text.startswith("\n") else text, newline="")

    def verify(self, input_sha256=None):
        expected = input_sha256 or hashlib.sha256(PREDICTIONS.encode()).hexdigest()
        return subprocess.run(
            [sys.executable, str(VERIFY), "--root", str(self.root), "--input-sha256", expected],
            capture_output=True, text=True, timeout=300,
        )

    def assert_fails(self, message, **options):
        result = self.verify(**options)
        self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
        self.assertIn(message, result.stdout + result.stderr)

    def test_clean_fixture_passes(self):
        result = self.verify()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertRegex(result.stdout, r"ok regeneration [0-9a-f]{64} results/tables/r2_decision_curve\.csv")
        self.assertIn("ok verify.py", result.stdout)

    def test_crlf_committed_table_passes(self):
        self.write("results/tables/risk_audit.csv", "rows\r\n2\r\n")
        self.assertEqual(self.verify().returncode, 0)

    def test_mixed_endings_pass_but_risk_audit_value_drift_fails(self):
        name = "results/tables/risk_audit.csv"
        self.write(name, "rows\r\n2\n")
        self.assertEqual(self.verify().returncode, 0)
        self.write(name, "rows\r\n3\n")
        self.assert_fails(f"differs from committed {name}")

    def test_wrong_input_hash_fails(self):
        self.assert_fails("input hash mismatch", input_sha256="0" * 64)

    def test_changed_input_fails(self):
        self.write(INPUT, PREDICTIONS + "C,0.1\n")
        self.assert_fails("input hash mismatch", input_sha256=hashlib.sha256(PREDICTIONS.encode()).hexdigest())

    def test_syntax_error_fails(self):
        self.write("analysis/broken.py", "def broken(:\n")
        self.assert_fails("syntax check exited")

    def test_failing_unit_test_fails(self):
        self.write("analysis/tests/test_bad.py", """
            import unittest
            class Bad(unittest.TestCase):
                def test_false(self):
                    self.assertTrue(False)
        """)
        self.assert_fails("unit tests exited")

    def test_empty_test_directory_fails(self):
        (self.root / "analysis/tests/test_stub.py").unlink()
        self.assertNotEqual(self.verify().returncode, 0)

    def test_missing_script_fails(self):
        (self.root / "analysis/risk_audit.py").unlink()
        self.assert_fails("missing analysis/risk_audit.py")

    def test_missing_committed_table_fails(self):
        (self.root / "results/tables/within_fold.csv").unlink()
        self.assert_fails("missing committed results/tables/within_fold.csv")

    def test_stale_committed_table_fails(self):
        self.write("results/tables/within_fold.csv", "rows\n3\n")
        self.assert_fails("differs from committed results/tables/within_fold.csv")

    def test_stale_committed_decision_curve_fails(self):
        name = "results/tables/r2_decision_curve.csv"
        self.write(name, "rows\n3\n")
        self.assert_fails(f"differs from committed {name}")

    def test_script_without_output_fails(self):
        self.write("analysis/risk_audit.py", "pass\n")
        self.assert_fails("did not write results/tables/risk_audit.csv")

    def test_nondeterministic_script_fails(self):
        self.write("analysis/r2_decision_curve.py", """
            import uuid
            from pathlib import Path
            Path("results/tables/r2_decision_curve.csv").write_text(uuid.uuid4().hex)
        """)
        self.assert_fails("r2_decision_curve is not deterministic")

    def test_script_modifying_input_fails(self):
        self.write("analysis/risk_audit.py", STUB.format(name="risk_audit") + "\nPath('" + INPUT + "').write_text('x')\n")
        self.assert_fails("modified its input predictions")

    def test_script_failure_reports_output(self):
        self.write("analysis/risk_audit.py", "raise SystemExit('boom')\n")
        self.assert_fails("boom")


if __name__ == "__main__":
    unittest.main()
