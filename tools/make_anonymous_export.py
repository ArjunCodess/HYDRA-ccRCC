"""Build the anonymised code supplement for a double-blind submission.

Run from the repository root:  python tools/make_anonymous_export.py

Copies the tracked files into a directory outside the repository (default
../_anonymous_export), renames the procedure the way the paper does, replaces
author names, the account handle, repository links and commit identifiers,
leaves out internal notes and figures that print the old name, re-pins the
file hashes that the renaming changed, audits every byte for identity terms and
writes a zip. It never changes the repository, and it uploads nothing.
"""
import argparse
import hashlib
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MARKER = ".anonymous_export"
LARGE_BYTES = 5_000_000

# Internal notes, repository provenance manifests and documents that describe the public project.
EXCLUDED = (
    r"tools/.*",
    r"README\.md",
    r"docs/(SUBMISSION_NOTES|ARTIFACT_STATEMENTS|ICBINB_REVIEW_RESPONSE_MATRIX|IMPROVEMENT_PLAN\w*|"
    r"REVIEW_VALIDATION|\w*OVERVIEW_FIGURE_EDIT_GUIDE)\.md",
    r"analysis/(30_update_readme\.R|43_review_pdf_audit\.py|45_evidence_overview\.py)",
    r"results/tables/(run_manifest|review_artifact_sources|revision_command_log)\.csv",
    r"results/tables/review_artifact_coverage\.txt",
    r"paper/figures/.*",
    r"paper/.*\.pdf",
)
# Figures are images, so a printed name cannot be rewritten. Only the blinded copies and the
# figures the manuscript includes, all of which were checked by eye, are exported.
FIGURES = {
    "aliquot_sensitivity", "cohort_flow", "composition_marker_fdr", "gse53757_pairing_sensitivity",
    "nested_cv_increment", "nested_gene_selection_frequency", "r4_endpoints_cumulative_incidence",
    "r4_external_simulation", "r4_nulls_figure_association", "r4_nulls_figure_random_panels",
    "tracerx_sampling_distributions",
}
BLIND_FIGURES = "results/figures/blind/"


def procedure(match: re.Match) -> str:
    word = match[0]
    return "SIG" if word.isupper() else "Sig" if word[0].isupper() else "sig"


# "carbohydrate" and "hydratase" are not the procedure.
PROCEDURE = re.compile(r"(?<!carbo)hydra(?!t)", re.I)


def repository_commits() -> list[str]:
    result = subprocess.run(["git", "rev-list", "--all"], cwd=ROOT, capture_output=True, text=True, check=True)
    return result.stdout.split()


def scrub(text: str, commits: list[str]) -> str:
    text = re.sub(r"https?://github\.com/ArjunCodess/[\w.-]+(/[\w./#?=-]*)?", "<anonymised repository>", text, flags=re.I)
    text = re.sub(r"ArjunCodess", "anonymous", text, flags=re.I)
    text = re.sub(r"[\w.+-]*(vpanand|arjun|prakash)[\w.+-]*@[\w-]+\.\w+", "anonymous@example.org", text, flags=re.I)
    text = re.sub(r"Arjun\s+Vijay\s+\{?Prakash\}?", "Anonymous Authors", text)
    text = re.sub(r"icbinb[\w-]*", "earlier-submission", text, flags=re.I)
    # The long manuscript's title finds the public project.
    text = re.sub(r"Hardening\s+Transcriptomic\s+Prognostic\s+Evidence",
                  "Audit of Transcriptomic Prognostic Associations", text, flags=re.I)

    def commit(match: re.Match) -> str:
        return "<commit>" if any(full.startswith(match[0]) for full in commits) else match[0]

    text = re.sub(r"\b(?=[0-9a-f]*[a-f])(?=[0-9a-f]*\d)[0-9a-f]{7,40}\b", commit, text)
    return PROCEDURE.sub(procedure, text)


def special(name: str, text: str) -> str:
    """Files whose identity fields need more than a substitution."""
    if name == "CITATION.cff":
        text = re.sub(r"(?ms)^authors:\n.*?(?=^license:)", 'authors:\n  - name: "Anonymous"\n', text)
        text = re.sub(r"(?m)^repository-code:.*\n", "", text)
        text = text.replace("evidence-hardening", "evidence-audit")
    elif name == "LICENSE":
        text = re.sub(r"(?m)^(Copyright \(c\) \d{4}).*$", r"\1 Anonymous authors", text)
    elif name == "analysis/tests/test_paper_final.py":
        # The test's own search pattern spells out the author names.
        text = text.replace(r'r"prakash|arjun|github|', 'r"github|')
        # In the supplement the neutral label is the only name, so this guard has nothing to check.
        text, removed = re.subn(r"(?ms)^    def test_blinded_inputs_do_not_name_the_procedure.*?(?=^    def )", "", text)
        assert removed == 1, "expected the blinded-input test"
    return text


def digests(data: bytes) -> tuple[str, str]:
    return hashlib.sha256(data).hexdigest(), hashlib.sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def repin(files: dict[str, bytes], original: dict[str, tuple[str, str]], texts: set[str]) -> None:
    """Replace hashes of original files with the hashes of their exported copies, wherever pinned."""
    previous = dict(original)
    for _ in range(6):
        mapping = {}
        for name, data in files.items():
            current = digests(data)
            for old, new in zip(previous[name], current):
                if old != new:
                    mapping[old.encode()] = new.encode()
            previous[name] = current
        if not mapping:
            return
        pattern = re.compile(b"|".join(sorted(mapping)))
        for name in texts:
            files[name] = pattern.sub(lambda match: mapping[match[0]], files[name])


README = """# Anonymised code supplement

Code and saved aggregate results for the submitted study of transcriptomic prediction
models for overall survival in clear cell renal cell carcinoma. The procedure is called
SIG, as in the paper. Research use only: no clinical decision, safety or patient benefit
was evaluated.

## Check the saved results (no raw data, no R, standard library only)

    python verify.py

Needs Python 3.10 or newer. It hashes the cached predictions, syntax checks the Python
sources, runs the unit tests and regenerates the within-fold, three-year risk and
decision-curve tables twice, comparing them with the committed tables.

    python check_claim_links.py

checks that every source file in the claim ledger still has its recorded SHA-256.

## Rerun the analyses

    powershell -ExecutionPolicy Bypass -File run_pipeline.ps1

downloads the public inputs named in the paper and reruns the R pipeline. Package versions
are pinned in `renv.lock`, `requirements-lock.txt` and `environment/package_versions.csv`.
Model refits are expensive and are enabled by the switches listed at the top of
`run_pipeline.ps1`. `protocol.md` and `docs/` hold the analysis specifications.

## Contents

- `analysis/`: analysis scripts and tests.
- `results/tables/`: aggregate tables and some derived patient-level tables with public
  study identifiers, survival outcomes and model predictions. `results/archive/` holds
  earlier outputs cited by the supplement.
- `paper/`: manuscript sources and the generated number files.
- `docs/TRIPOD_AI_CHECKLIST.md`: self-assessment that records unmet items.

Raw cohort files are not redistributed; obtain them from the providers under their terms.
External-cohort score files and the locked model object are not included. Some audit
scripts (`analysis/12`, `18`, `41`, `42`) maintain the full project tree and are not
expected to run on this supplement. MIT License.
"""

CHECK_LINKS = '''"""Check that each source file in the claim ledger has its recorded SHA-256."""
import csv
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parent
checked, absent = 0, []
with (root / "results/tables/claim_evidence_ledger.csv").open(encoding="utf-8", newline="") as stream:
    for row in csv.DictReader(stream):
        path = root / row["source"]
        if not path.is_file():
            absent.append(row["source"])
            continue
        data = path.read_bytes()
        found = {hashlib.sha256(data).hexdigest(), hashlib.sha256(data.replace(b"\\r\\n", b"\\n")).hexdigest()}
        assert row["source_sha256"] in found, f"{row['claim_id']}: {row['source']} changed"
        checked += 1
print(f"PASS: {checked} claim links match; {len(set(absent))} internal files are not part of this supplement.")
'''

IDENTITY = {
    "surname": rb"prakash",
    "given name": rb"arjun",
    # One third-party package maintainer in renv.lock shares the middle name.
    "middle name": rb"vijay(?!\W{1,12}lulla)",
    "email local part": rb"vpanand",
    "account handle": rb"arjuncodess",
    "user path": rb"[a-z]:[\\/]+users[\\/]+",
    "earlier venue": rb"icbinb",
    "procedure name": rb"(?<!carbo)hydra(?!t)",
    "public title": rb"hardening\s+transcriptomic",
}


def audit(tree: Path) -> list[str]:
    hits = []
    for path in sorted(tree.rglob("*")):
        name = path.relative_to(tree).as_posix()
        if path.name == ".git":
            hits.append(f"{name}: git metadata")
        data = name.encode() + (b"\n" + path.read_bytes() if path.is_file() else b"")
        for label, pattern in IDENTITY.items():
            if re.search(pattern, data, re.I):
                hits.append(f"{name}: {label}")
    return hits


def write_tree(tree: Path, files: dict[str, bytes]) -> None:
    for name, data in files.items():
        target = tree / name
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)


def reorder_audit_tables(tree: Path, files: dict[str, bytes]) -> None:
    """The renamed strategy sorts differently, so regenerate the audit tables; only row order may change."""
    for script in ("within_fold", "risk_audit", "r2_decision_curve"):
        table = f"results/tables/{script}.csv"
        rows = sorted(files[table].splitlines())
        subprocess.run([sys.executable, "-B", f"analysis/{script}.py"], cwd=tree, check=True, capture_output=True)
        files[table] = (tree / table).read_bytes()
        assert sorted(files[table].splitlines()) == rows, f"{table} changed by more than row order"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT.parent / "_anonymous_export")
    out = parser.parse_args().out.resolve()
    if out == ROOT or ROOT in out.parents or out in ROOT.parents:
        sys.exit("The output directory must be outside the repository.")
    if out.exists():
        if any(out.iterdir()) and not (out / MARKER).is_file():
            sys.exit(f"{out} is not empty and was not created by this script.")
        shutil.rmtree(out)
    tree = out / "code"
    tree.mkdir(parents=True)
    (out / MARKER).write_text("created by tools/make_anonymous_export.py\n", encoding="utf-8")

    listed = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True)
    commits = repository_commits()
    files: dict[str, bytes] = {}
    original: dict[str, tuple[str, str]] = {}
    texts: set[str] = set()
    for source in filter(None, listed.stdout.decode().split("\0")):
        if any(re.fullmatch(pattern, source) for pattern in EXCLUDED):
            continue
        if source.startswith("results/figures/") and not source.startswith(BLIND_FIGURES):
            if Path(source).suffix != ".png" or Path(source).stem not in FIGURES:
                continue
        data = (ROOT / source).read_bytes()
        name = PROCEDURE.sub(procedure, source)
        if name in files:
            sys.exit(f"Two files would export to {name}.")
        original[name] = digests(data)
        if not source.endswith(".png"):
            text = data.decode("utf-8")
            newline = "\r\n" if "\r\n" in text else "\n"
            text = special(source, text.replace("\r\n", "\n"))
            data = scrub(text, commits).replace("\n", newline).encode("utf-8")
            texts.add(name)
        files[name] = data
    # Documents that include the original figures get the copies drawn with the neutral name.
    for name in [name for name in files if name.startswith(BLIND_FIGURES)]:
        copy = "results/figures/" + name.removeprefix(BLIND_FIGURES)
        files[copy], original[copy] = files[name], original[name]
    for name, content in (("README.md", README), ("check_claim_links.py", CHECK_LINKS)):
        files[name] = content.encode("utf-8")
        original[name] = digests(files[name])
        texts.add(name)
    write_tree(tree, files)
    reorder_audit_tables(tree, files)
    repin(files, original, texts)
    write_tree(tree, files)

    hits = audit(tree)
    if hits:
        sys.exit("FAIL identity audit:\n" + "\n".join(hits[:60]) + f"\n{len(hits)} hits in total.")
    archive = out / "anonymised_code.zip"
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as bundle:
        for name in sorted(files):
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            bundle.writestr(info, files[name])
    size = sum(map(len, files.values()))
    print(f"PASS identity audit: 0 matches in {len(files)} files.")
    print(f"Tree: {tree} ({size / 1e6:.1f} MB)")
    print(f"Zip:  {archive} ({archive.stat().st_size / 1e6:.1f} MB)")
    print(f"Files over {LARGE_BYTES / 1e6:.0f} MB (anonymous.4open.science may reject them):")
    for name in sorted(files):
        if len(files[name]) > LARGE_BYTES:
            print(f"  {name} ({len(files[name]) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
