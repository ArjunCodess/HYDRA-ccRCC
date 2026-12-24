"""Extract sheets of the TCGA-CDR workbook to CSV with the standard library only.

Run isolated, from the repository root:
    python -I analysis/r4/endpoints/extract_cdr.py WORKBOOK OUTPUT_DIR

The workbook is untrusted input. Only cell text is read; formulas are never
evaluated (their cached values are read) and no external reference is followed.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
PKG = "{http://schemas.openxmlformats.org/package/2006/relationships}"

# The copy distributed by the GDC PanCanAtlas publication page. A different file
# is not the verified table and stops the run.
EXPECTED_SHA256 = "ea594c0fbb6731477c7ac511fab449ca9c38b0d42d269591ed9f5c4090e75a5a"
EXPECTED_BYTES = 2945129
MAX_MEMBER_BYTES = 100_000_000


def read_member(archive: zipfile.ZipFile, name: str) -> bytes:
    info = archive.getinfo(name)
    if info.file_size > MAX_MEMBER_BYTES:
        raise ValueError(f"workbook member too large: {name}")
    data = archive.read(info)
    if b"<!DOCTYPE" in data[:4096] or b"<!ENTITY" in data[:4096]:
        raise ValueError(f"unexpected document type declaration in {name}")
    return data


def column_index(reference: str) -> int:
    letters = "".join(c for c in reference if c.isalpha())
    index = 0
    for c in letters:
        index = index * 26 + (ord(c.upper()) - ord("A") + 1)
    return index - 1


def shared_strings(archive: zipfile.ZipFile) -> list[str]:
    root = ET.fromstring(read_member(archive, "xl/sharedStrings.xml"))
    return ["".join(t.text or "" for t in item.iter(NS + "t")) for item in root.findall(NS + "si")]


def sheet_paths(archive: zipfile.ZipFile) -> dict[str, str]:
    workbook = ET.fromstring(read_member(archive, "xl/workbook.xml"))
    relations = ET.fromstring(read_member(archive, "xl/_rels/workbook.xml.rels"))
    targets = {r.get("Id"): r.get("Target") for r in relations.findall(PKG + "Relationship")}
    out = {}
    for sheet in workbook.find(NS + "sheets"):
        target = targets[sheet.get(REL + "id")].lstrip("/")
        out[sheet.get("name")] = target if target.startswith("xl/") else "xl/" + target
    return out


def sheet_rows(archive: zipfile.ZipFile, path: str, strings: list[str]) -> list[list[str]]:
    root = ET.fromstring(read_member(archive, path))
    rows = []
    for row in root.iter(NS + "row"):
        values: dict[int, str] = {}
        for position, cell in enumerate(row.findall(NS + "c")):
            reference = cell.get("r")
            index = column_index(reference) if reference else position
            kind = cell.get("t")
            if kind == "inlineStr":
                text = "".join(t.text or "" for t in cell.iter(NS + "t"))
            else:
                node = cell.find(NS + "v")
                text = "" if node is None or node.text is None else node.text
                if kind == "s" and text != "":
                    text = strings[int(text)]
            values[index] = text
        width = max(values) + 1 if values else 0
        rows.append([values.get(i, "") for i in range(width)])
    return rows


def write_csv(path: Path, rows: list[list[str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        csv.writer(handle, lineterminator="\n").writerows(rows)


def kirc_table(rows: list[list[str]]) -> list[list[str]]:
    header = rows[0]
    header = ["row_index" if i == 0 and name == "" else name for i, name in enumerate(header)]
    if "bcr_patient_barcode" not in header or "type" not in header:
        raise ValueError("the sheet lacks bcr_patient_barcode or type")
    barcode, kind = header.index("bcr_patient_barcode"), header.index("type")
    width = len(header)
    padded = [r + [""] * (width - len(r)) for r in rows[1:]]
    kept = [r[:width] for r in padded if r[kind] == "KIRC"]
    identifiers = [r[barcode] for r in kept]
    if not kept or len(set(identifiers)) != len(identifiers):
        raise ValueError("KIRC patient barcodes are missing or not unique")
    return [header] + kept


def extract(workbook: Path, output: Path) -> dict:
    payload = workbook.read_bytes()
    digest = hashlib.sha256(payload).hexdigest()
    if digest != EXPECTED_SHA256 or len(payload) != EXPECTED_BYTES:
        raise ValueError(f"workbook does not match the verified table: sha256 {digest}, {len(payload)} bytes")
    output.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(workbook) as archive:
        strings = shared_strings(archive)
        paths = sheet_paths(archive)
        record = {"sha256": digest, "md5": hashlib.md5(payload).hexdigest(), "bytes": len(payload), "sheets": {}}
        for name, filename, subset in (
            ("TCGA-CDR", "cdr_kirc.csv", True),
            ("ExtraEndpoints", "extra_endpoints_kirc.csv", True),
            ("TCGA-CDR_Notes", "cdr_notes.csv", False),
            ("ExtraEndpoints_Notes", "extra_endpoints_notes.csv", False),
        ):
            rows = sheet_rows(archive, paths[name], strings)
            record["sheets"][name] = {"rows_including_header": len(rows)}
            if subset:
                rows = kirc_table(rows)
                record["sheets"][name]["kirc_patients"] = len(rows) - 1
            write_csv(output / filename, rows)
    (output / "extract_record.json").write_text(json.dumps(record, indent=1, sort_keys=True), encoding="utf-8")
    return record


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: extract_cdr.py WORKBOOK OUTPUT_DIR")
    print(json.dumps(extract(Path(sys.argv[1]), Path(sys.argv[2])), indent=1, sort_keys=True))
