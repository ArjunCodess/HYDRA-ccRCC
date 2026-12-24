"""Tests for the standard-library workbook reader of Round 4 WP3.

Run from the repository root: python analysis/tests/r4_endpoints.py
The workbooks here are synthetic and built in a temporary directory.
"""

from __future__ import annotations

import importlib.util
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

sys.dont_write_bytecode = True
MODULE = Path(__file__).resolve().parents[1] / "r4" / "endpoints" / "extract_cdr.py"
spec = importlib.util.spec_from_file_location("r4_extract_cdr", MODULE)
extract_cdr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(extract_cdr)

MAIN = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'


class WorkbookReader(unittest.TestCase):
    def workbook(self, directory: str, sheet: str) -> Path:
        path = Path(directory) / "w.xlsx"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("xl/sharedStrings.xml",
                             f"<sst {MAIN}><si><t>bcr_patient_barcode</t></si><si><t>type</t></si></sst>")
            archive.writestr("xl/worksheets/sheet1.xml", sheet)
        return path

    def test_cells_keep_their_columns(self) -> None:
        sheet = (f'<worksheet {MAIN}><sheetData>'
                 '<row><c r="B1" t="s"><v>0</v></c><c r="C1" t="s"><v>1</v></c></row>'
                 '<row><c r="B2" t="inlineStr"><is><t>TCGA-A</t></is></c><c r="D2"><v>7</v></c></row>'
                 '</sheetData></worksheet>')
        with tempfile.TemporaryDirectory() as directory:
            with zipfile.ZipFile(self.workbook(directory, sheet)) as archive:
                rows = extract_cdr.sheet_rows(archive, "xl/worksheets/sheet1.xml",
                                              extract_cdr.shared_strings(archive))
        self.assertEqual(rows, [["", "bcr_patient_barcode", "type"], ["", "TCGA-A", "", "7"]])

    def test_kirc_rows_must_be_unique(self) -> None:
        header = ["", "bcr_patient_barcode", "type", "OS"]
        rows = [header, ["1", "TCGA-A", "KIRC"], ["2", "TCGA-B", "BRCA", "1"], ["3", "TCGA-C", "KIRC", "0"]]
        table = extract_cdr.kirc_table(rows)
        self.assertEqual(table[0][0], "row_index")
        self.assertEqual([r[1] for r in table[1:]], ["TCGA-A", "TCGA-C"])
        self.assertEqual(table[1], ["1", "TCGA-A", "KIRC", ""])
        with self.assertRaises(ValueError):
            extract_cdr.kirc_table(rows + [["4", "TCGA-A", "KIRC", "1"]])
        with self.assertRaises(ValueError):
            extract_cdr.kirc_table([header, ["1", "TCGA-A", "BRCA", "1"]])

    def test_document_type_declarations_are_refused(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            with zipfile.ZipFile(self.workbook(directory, "<!DOCTYPE x []><x/>")) as archive:
                with self.assertRaises(ValueError):
                    extract_cdr.read_member(archive, "xl/worksheets/sheet1.xml")

    def test_an_unverified_workbook_stops(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = self.workbook(directory, f"<worksheet {MAIN}/>")
            with self.assertRaisesRegex(ValueError, "does not match the verified table"):
                extract_cdr.extract(path, Path(directory) / "out")


if __name__ == "__main__":
    unittest.main()
