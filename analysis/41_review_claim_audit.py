"""Audit manuscript evidence links, citation keys, generated counts and readability.

Run from the repository root with Python 3. This complements the numerical R
ledger tests; it does not automatically establish causality or scientific validity.
"""
import csv
import hashlib
import re
import xml.etree.ElementTree as ET
from pathlib import Path

root = Path.cwd()
# Keep the readable execution record complete after follow-up builds. The CSV
# remains authoritative for invocation timestamps and intentional stops.
validation_path = root / "docs/REVIEW_VALIDATION.md"
validation = validation_path.read_text(encoding="utf-8")
with (root / "results/tables/revision_command_log.csv").open(encoding="utf-8-sig", newline="") as stream:
    statuses: dict[str, set[int]] = {}
    for record in csv.DictReader(stream):
        statuses.setdefault(record["command"].strip(), set()).add(int(record["exit_status"]))
table_start = validation.index("| Command | Observed exit statuses |")
table_end = validation.index("\n## Author confirmation record", table_start)
command_table = ["| Command | Observed exit statuses |", "| --- | --- |"]
for command, codes in sorted(statuses.items()):
    command = command.replace("|", "&#124;").replace("`", "&#96;")
    command_table.append(f"| `{command}` | {', '.join(map(str, sorted(codes)))} |")
updated_validation = validation[:table_start] + "\n".join(command_table) + "\n" + validation[table_end:]
if updated_validation != validation:
    validation_path.write_text(updated_validation, encoding="utf-8", newline="\n")
main = (root / "paper/main.tex").read_text(encoding="utf-8")
supplement = (root / "paper/supplement.tex").read_text(encoding="utf-8")
all_text = main + "\n" + supplement
bib = (root / "paper/references.bib").read_text(encoding="utf-8")
keys = set(re.findall(r"@\w+\s*\{\s*([^,]+),", bib))
cited = {key.strip() for group in re.findall(r"\\cite\w*\{([^}]+)\}", all_text) for key in group.split(",")}
assert cited <= keys, f"Undefined citation keys: {cited - keys}"
macros = {}
for name in ("results_macros.tex", "review_macros.tex", "limitations_macros.tex", "plate_macros.tex",
             "r2_macros.tex", "r3_macros.tex", "r4_macros.tex", "final_macros.tex"):
    source = (root / "paper" / name).read_text(encoding="utf-8")
    for key, value in re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}", source):
        assert key not in macros, f"Duplicate generated macro: {key}"
        macros[key] = value
svg_text = {"".join(node.itertext()).strip() for node in
            ET.parse(root / "paper/figures/hydra_evidence_overview.svg").iter()
            if node.tag.endswith("}text")}
for name in ("OriginalTumorSamples", "TumorPatients", "NormalPatients", "MappedDeg",
             "ReproDeg", "MainSurvival", "SensitivityPass", "StrictGenes", "HighGenes"):
    assert macros[name] in svg_text, f"Author overview count does not match manuscript ledger macro: {name}"
for cohort, same, mapped in (("E-MTAB-1980", "EmSame", "EmMapped"),
                             ("GSE29609", "GseSame", "GseMapped")):
    assert any(re.search(re.escape(cohort) + r":\s*" + macros[same] + "/" + macros[mapped], text)
               for text in svg_text), f"Author overview external direction count differs: {cohort}"
# GSE29609 appears in both orientations: as deposited, then with the inferred sign reversal.
assert any(re.search(r"GSE29609:\s*" + macros["RthreeGseDepSame"] + "/" + macros["RthreeGseMappedAll"]
                     + r" or " + macros["RthreeGseCorSame"] + "/" + macros["RthreeGseMappedAll"], text)
           for text in svg_text), "Author overview must show GSE29609 in both orientations"
assert macros["RthreeGseDepSame"] == macros["GseSame"] and macros["RthreeGseMappedAll"] == macros["GseMapped"]
# Prediction labels are deliberately preserved as historical author artwork;
# stage 48 supplies replacements and the caption identifies their scope.
for key in macros:
    all_text = re.sub(r"\\" + key + r"\b", lambda _: macros[key], all_text)
assert not re.search(r"\\(?:Review\w+|Limit\w+|Rtwo\w+|Rthree\w+|Rfour\w+|Final\w+|MappedDeg|ReproDeg|MainSurvival|SensitivityPass|StrictGenes|HighGenes)\b", all_text)
def latex_targets(source):
    """Files a source inputs or includes, in the default (not blinded) build."""
    source = source.replace("\\namedfigdir ", "../results/figures/")
    found = re.findall(r"\\(?:input|paperinput|includegraphics)(?:\[[^]]*\])?\{([^}]+)\}", source)
    return [target for target in found if "#" not in target]  # macro definitions, not files


for target in latex_targets(main + supplement):
    # LaTeX's \input adds .tex to an extensionless name, as in \input{r2_curve_figure}.
    candidates = [root / "paper" / target]
    if not Path(target).suffix:
        candidates.append(root / "paper" / f"{target}.tex")
    assert any(path.is_file() for path in candidates), f"Missing LaTeX dependency: {target}"
# Figure 1 is the author overview; a generated LaTeX picture shows the external transfer; the only
# other image is the Round 4 pair-recurrence figure.
assert re.findall(r"\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}", main) == [
    "figures/hydra_evidence_overview.pdf", "../results/figures/r4_reordering_stability.png"
], "The main manuscript must contain the overview and the reordering figure only."
assert main.count(r"\input{r4_transfer_figure.tex}") == 1, "The main manuscript must include the transfer figure."
assert re.findall(r"\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}", main)[0] == "figures/hydra_evidence_overview.pdf"
assert main.index("figures/hydra_evidence_overview.pdf") < main.index(r"\section{Introduction}")
readme = (root / "README.md").read_text(encoding="utf-8")
assert re.findall(r"!\[[^]]*\]\(([^)]+)\)", readme)[0] == "paper/figures/hydra_evidence_overview.svg"
assert "primary question" in main and "Three secondary questions" in main
assert "validated panel" in main and "Clinical utility is not evaluated" in main
assert "no funding and no conflicts" in main

# Conference versions: same citation keys, macros and dependencies, and every limiting result stated.
paired = dict(re.findall(r"\\newcommand\{\\(\w+)\}\{([^}]*)\}",
                         (root / "paper/paired_macros.tex").read_text(encoding="utf-8")))
for name in ("chil_main.tex", "workshop.tex"):
    source = (root / "paper" / name).read_text(encoding="utf-8")
    used = {key.strip() for group in re.findall(r"\\cite\w*\{([^}]+)\}", source) for key in group.split(",")}
    assert used <= keys, f"Undefined citation keys in {name}: {used - keys}"
    cited |= used
    for target in latex_targets(source):
        path = root / "paper" / target
        assert path.is_file() or (not Path(target).suffix and path.with_suffix(".tex").is_file()), \
            f"Missing LaTeX dependency in {name}: {target}"
    for key, value in {**macros, **paired}.items():
        source = re.sub(r"\\" + key + r"\b", lambda _: value, source)
    assert not re.search(r"\\(?:Rtwo|Rthree|Rfour|Final|Review|Limit|Audit)\w+", source), f"Unexpanded macro in {name}"
    for phrase in ("including zero", "Holm", "criterion", "inferred", "previously inspected|been inspected",
                   "research use only|Research use only", "random", "Clinical utility|clinical use"):
        assert re.search(phrase, source), f"{name} lacks a required limiting statement: {phrase}"

rows = []
with (root / "paper/claim_evidence.csv").open(encoding="utf-8", newline="") as stream:
    claims = list(csv.DictReader(stream))
assert len({c["claim_id"] for c in claims}) == len(claims)
for claim in claims:
    if claim["claim_id"] in {"A1", "A2", "A3", "A4"}:
        audit_check = "paired audit checks in verify.py"
    elif claim["claim_id"] in {"N1", "N2", "N3"}:
        audit_check = "Round 2 wording checks in r2_paper.py and test_r2_paper.py"
    elif claim["claim_id"].startswith("K"):
        audit_check = "require() checks in paper_final.py and test_paper_final.py"
    elif claim["claim_id"].startswith("W"):
        audit_check = "Round 4 require() checks in paper_round4.py and test_paper_round4.py"
    elif claim["claim_id"].startswith("S"):
        audit_check = "Round 3 require() checks in paper_round3.py and test_paper_round3.py"
    else:
        audit_check = "numerical assertions in test_candidate_ledger.R"
    for source in claim["evidence"].split(";"):
        path = root / source
        assert path.is_file(), f"Missing claim evidence: {source}"
        rows.append({**claim, "source": source, "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                     "audit_status": f"linked; {audit_check}; interpretive claims reviewed manually"})
output = root / "results/tables/claim_evidence_ledger.csv"
with output.open("w", encoding="utf-8", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

# Flag long sentences instead of pretending this heuristic is a biology review.
plain = main[main.index(r"\begin{abstract}"):main.index(r"\bibliographystyle")]
for key, value in sorted(macros.items(), key=lambda item: -len(item[0])):
    plain = re.sub(r"\\" + key + r"\b", lambda _: value, plain)
plain = re.sub(r"\\begin\{figure\}.*?\\end\{figure\}", "", plain, flags=re.S)
plain = re.sub(r"\\(?:cite\w*|ref|label|path)\{[^}]*\}", "", plain)
plain = re.sub(r"\\(?:section\*?|subsection)\{[^}]*\}", "", plain)
plain = re.sub(r"\\\w+\*?(?:\[[^]]*\])?", "", plain)
plain = re.sub(r"[{}$]", "", plain)
sentences = re.split(r"(?<=[.!?])\s+(?=[A-Z0-9])", plain)
lengths = [len(re.findall(r"\b[\w'-]+\b", text)) for text in sentences if text.strip()]
assert lengths and max(lengths) <= 65, f"Sentence exceeds readability ceiling: {max(lengths)} words"
report = [f"Main prose sentence count: {len(lengths)}", f"Mean words per sentence: {sum(lengths)/len(lengths):.1f}",
          f"Longest sentence: {max(lengths)} words", "Sentences above 40 words require manual inspection:"]
report.extend(text.strip() for text, n in zip([x for x in sentences if x.strip()], lengths) if n > 40)
(root / "results/tables/review_readability.txt").write_text("\n".join(report) + "\n", encoding="utf-8", newline="\n")
print(f"PASS: {len(claims)} linked claims, {len(cited)} citation keys, all LaTeX dependencies, overview and transfer figures in the main text.")
print(f"Main prose: {len(lengths)} sentences, mean {sum(lengths)/len(lengths):.1f} words, maximum {max(lengths)} words.")
