"""Offline tests for the pure helpers in the Round 3-B Python scripts (no network).

Run from the repository root:  python -I analysis/tests/test_r3_external_python.py
"""
import gzip
import importlib.util
import io
import os
import tempfile
import unittest

ROOT = os.getcwd()


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


channels = load("r3_channels", "analysis/r3_external_gse29609_channels.py")
cptac = load("r3_cptac", "analysis/r3_external_download_cptac3.py")
search = load("r3_search", "analysis/r3_external_search.py")


class ChannelHelpers(unittest.TestCase):
    def test_pearson_is_minus_one_for_negated_series(self):
        x = [0.1, -0.4, 2.0, 1.1, -0.7]
        self.assertAlmostEqual(channels.pearson(x, [-v for v in x]), -1.0, places=12)

    def test_parse_fe_reads_data_rows_only(self):
        text = ("TYPE\tFeatureNum\tControlType\tProbeName\tLogRatio\tgProcessedSignal\trProcessedSignal\n"
                "FEPARAMS\tx\n"
                "FEATURES\tFeatureNum\tControlType\tProbeName\tLogRatio\tgProcessedSignal\trProcessedSignal\n"
                "DATA\t1\t0\tA_23_P1\t0.5\t100.0\t316.0\n"
                "DATA\t2\t1\tDarkCorner\t0.0\t1.0\t1.0\n")
        buf = io.BytesIO()
        with gzip.GzipFile(fileobj=buf, mode="wb") as g:
            g.write(text.encode())
        buf.seek(0)
        rows = list(channels.parse_fe(buf))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0][:3], ("1", "0", "A_23_P1"))
        self.assertAlmostEqual(rows[0][3], 0.5)


class CptacHelpers(unittest.TestCase):
    def test_md5_and_sha256(self):
        self.assertEqual(cptac.md5_bytes(b"abc"), "900150983cd24fb0d6963f7d28e17f72")
        with tempfile.NamedTemporaryFile(delete=False) as f:
            f.write(b"abc")
        try:
            self.assertEqual(cptac.sha256_file(f.name),
                             "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
        finally:
            os.unlink(f.name)


class SearchHelpers(unittest.TestCase):
    def test_geo_stem(self):
        self.assertEqual(search.stem("GSE337928"), "GSE337nnn")
        self.assertEqual(search.stem("GSE29609"), "GSE29nnn")
        self.assertEqual(search.stem("GSE3"), "GSEnnn")

    def test_survival_flag_regex(self):
        self.assertTrue(search.SURV.search("os days"))
        self.assertTrue(search.SURV.search("vital status"))
        self.assertFalse(search.SURV.search("tissue"))
        self.assertTrue(search.GRADE.search("Fuhrman grade"))


if __name__ == "__main__":
    unittest.main(argv=["test_r3_external_python"], verbosity=1)
