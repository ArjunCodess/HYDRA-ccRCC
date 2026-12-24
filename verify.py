"""Run the offline Python verification for the cached nested benchmark audits.

Run from anywhere with `python verify.py` (Python 3.10 or newer, standard library only;
CI pins the interpreter). It hashes the cached predictions and Python sources, syntax
checks every Python file, runs `unittest discover -s analysis/tests` and regenerates
analysis/within_fold.py, analysis/risk_audit.py and analysis/r2_decision_curve.py
twice each in concurrent, isolated temporary workspaces. Regenerated tables must
match each other and the committed tables byte for byte after normalizing line
endings. The unit tests include the checks of the saved Round 3 tables
(analysis/tests/test_r3_tables.py, test_r3_full_refit.py, test_r3_external_python.py).
It also runs each analysis/tests/r4_*.py, which the discover pattern misses, and
checks that no Round 4 result holds a patient identifier or exceeds 5,000,000 bytes.

This checks saved results only. It reports whether local inputs are present but never
uses them: R fits are not run, so a pass is not a full local reproduction.
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import NoReturn

INPUT = "results/tables/nested_benchmark_predictions.csv"
# SHA-256 of the cached predictions with CRLF normalized to LF. Update only when the
# R benchmark is deliberately refit and the committed audit tables are regenerated.
INPUT_SHA256 = "53fae4c4e74774b7e75aa082bf8df4b88a1aa64f9bdf5fdb930a226fd35a931e"
SCRIPTS = ("within_fold", "risk_audit", "r2_decision_curve")
TIMEOUT_SECONDS = 900
# Inputs that Git does not carry. A lightweight checkout has none of them.
LOCAL_INPUTS = {
    "raw downloads": "data/raw",
    "processed inputs": "data/processed",
    "locked transfer model": "tmp/r2-transfer/locked_model.rds",
    "Round 3 score files": "tmp/r3-external/scores",
    "project R library": "environment/R-library",
}
R4_MAX_BYTES = 5_000_000
# TCGA, CPTAC-3, Dartmouth, GEO sample file and ICGC donor identifiers.
IDENTIFIER_PATTERN = re.compile(
    r"TCGA-[0-9A-Z]{2}-[0-9A-Z]{4}|\bC3[LN]-\d{5}|\bDCC\d+N?\b|\bGSM\d{6,}_|\bDO\d{4,}\b"
)

parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
parser.add_argument("--input-sha256", default=INPUT_SHA256)
args = parser.parse_args()
root = args.root.resolve()
env = {
    **os.environ,
    "PYTHONHASHSEED": "0",
    "PYTHONDONTWRITEBYTECODE": "1",
    # Dead local proxy so an accidental download fails instead of changing results.
    "HTTP_PROXY": "http://127.0.0.1:9",
    "HTTPS_PROXY": "http://127.0.0.1:9",
    "ALL_PROXY": "http://127.0.0.1:9",
}
# r4_refit.py would otherwise check whatever tables this variable points at.
env.pop("R4_REFIT_TABLES", None)


def fail(message: str) -> NoReturn:
    raise SystemExit(f"FAIL {message}")


def content(path: Path) -> bytes:
    return path.read_bytes().replace(b"\r\n", b"\n")


def digest(path: Path) -> str:
    return hashlib.sha256(content(path)).hexdigest()


def run(label: str, command: list[str], cwd: Path) -> subprocess.CompletedProcess[str]:
    result = subprocess.run(
        command, cwd=cwd, env=env, capture_output=True, text=True, timeout=TIMEOUT_SECONDS
    )
    if result.returncode:
        fail(f"{label} exited {result.returncode}\n{result.stdout}{result.stderr}")
    return result


def regenerate(name: str, attempt: int, scratch: Path) -> bytes:
    work = scratch / f"{name}-{attempt}"
    shutil.copytree(root / "analysis", work / "analysis", ignore=shutil.ignore_patterns("__pycache__"))
    (work / INPUT).parent.mkdir(parents=True)
    shutil.copyfile(root / INPUT, work / INPUT)
    output = work / f"results/tables/{name}.csv"
    run(f"regeneration of {name} (run {attempt})", [sys.executable, f"analysis/{name}.py"], work)
    if not output.is_file():
        fail(f"{name} (run {attempt}) did not write results/tables/{name}.csv")
    if digest(work / INPUT) != args.input_sha256:
        fail(f"{name} (run {attempt}) modified its input predictions")
    return content(output)


def describe_checkout() -> str:
    present = [label for label, path in LOCAL_INPUTS.items() if (root / path).exists()]
    if not present:
        return "lightweight checkout (no local inputs); checking saved results only"
    return f"local inputs present ({', '.join(present)}) but not used; checking saved results only"


def check_r4_outputs() -> int:
    outputs = sorted(path for folder in ("tables", "figures")
                     for path in root.glob(f"results/{folder}/**/r4_*") if path.is_file())
    for path in outputs:
        name = path.relative_to(root).as_posix()
        if path.stat().st_size > R4_MAX_BYTES:
            fail(f"{name} exceeds {R4_MAX_BYTES} bytes; keep it under tmp/r4/")
        # Do not echo the match: this message lands in public CI logs.
        if path.suffix == ".csv" and IDENTIFIER_PATTERN.search(path.read_text(encoding="utf-8-sig")):
            fail(f"{name} contains a patient or sample identifier")
    return len(outputs)


print(f"ok mode {describe_checkout()}")
if digest(root / INPUT) != args.input_sha256:
    fail(f"input hash mismatch for {INPUT}: expected {args.input_sha256}, got {digest(root / INPUT)}")
print(f"ok input {digest(root / INPUT)} {INPUT}")

# Round 3 aggregate tables: hashes are recorded here and pinned, with schema and consistency checks,
# by analysis/tests/test_r3_tables.py, which the unit-test step below runs.
for table in sorted(root.glob("results/tables/r3_*.csv")):
    print(f"ok table {digest(table)} {table.relative_to(root).as_posix()}")

sources = sorted(root.glob("*.py")) + sorted(root.glob("analysis/**/*.py"))
for source in sources:
    print(f"ok source {digest(source)} {source.relative_to(root).as_posix()}")

run(
    "syntax check",
    [sys.executable, "-c", "import ast, sys\nfor p in sys.argv[1:]: ast.parse(open(p, 'rb').read(), p)"]
    + [str(source) for source in sources],
    root,
)
print(f"ok syntax {len(sources)} files")

tests = run("unit tests", [sys.executable, "-m", "unittest", "discover", "-s", "analysis/tests"], root)
if "Ran 0 tests" in tests.stderr:
    fail("unit tests discovered no tests in analysis/tests")
print("ok unit tests " + next(line for line in tests.stderr.splitlines() if line.startswith("Ran ")))

for script in sorted(root.glob("analysis/tests/r4_*.py")):
    name = script.relative_to(root).as_posix()
    lines = run(f"Round 4 test {name}", [sys.executable, str(script)], root).stderr.splitlines()
    ran = next((line for line in lines if line.startswith("Ran ")), None)
    if ran is None:
        fail(f"Round 4 test {name} reported no unittest result")
    skipped = next((line for line in lines if line.startswith("OK (skipped=")), "")
    if ran.startswith("Ran 0 ") and not skipped:
        fail(f"Round 4 test {name} discovered no tests")
    label = "skip" if ran.startswith("Ran 0 ") else "ok"
    print(f"{label} round 4 test {name}: {ran} {skipped}".rstrip())

print(f"ok round 4 outputs {check_r4_outputs()} files, no identifiers, none over {R4_MAX_BYTES} bytes")

for name in SCRIPTS:
    if not (root / f"analysis/{name}.py").is_file():
        fail(f"missing analysis/{name}.py")
    if not (root / f"results/tables/{name}.csv").is_file():
        fail(f"missing committed results/tables/{name}.csv")
with tempfile.TemporaryDirectory(prefix="hydra-verify-") as scratch:
    with ThreadPoolExecutor(max_workers=2 * len(SCRIPTS)) as pool:
        runs = {(name, attempt): pool.submit(regenerate, name, attempt, Path(scratch)) for name in SCRIPTS for attempt in (1, 2)}
    for name in SCRIPTS:
        first, second = runs[(name, 1)].result(), runs[(name, 2)].result()
        if first != second:
            fail(f"{name} is not deterministic: two isolated runs differ")
        if first != content(root / f"results/tables/{name}.csv"):
            fail(f"{name} regeneration differs from committed results/tables/{name}.csv")
        print(f"ok regeneration {hashlib.sha256(first).hexdigest()} results/tables/{name}.csv")
print("ok verify.py")
