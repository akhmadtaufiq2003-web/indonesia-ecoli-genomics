#!/usr/bin/env python3

from pathlib import Path
import csv
import re
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"
META = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUTDIR = ROOT / "24_mobilome_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_FILES = OUTDIR / "mobilome_candidate_files_189.tsv"
OUT_SUMMARY = OUTDIR / "mobilome_candidate_summary.txt"

# Candidate tool / content keywords.
KEYWORDS = {
    "plasmidfinder": ["plasmidfinder"],
    "mob_suite": ["mob_suite", "mobsuite", "mobtyper", "mob_typer", "mob_recon", "mobrecon"],
    "integronfinder": ["integronfinder", "integron_finder"],
    "abricate_plasmid": ["abricate", "plasmid"],
    "platon": ["platon"],
    "plasflow": ["plasflow"],
    "mlplasmids": ["mlplasmids"],
    "plasmid_general": ["plasmid"],
    "integron_general": ["integron"],
    "replicon": ["replicon"],
}

def read_accessions(meta_path):
    with meta_path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        rows = list(r)

    candidates = [
        "Experiment_Accession",
        "Experiment accession",
        "Experiment",
        "Accession",
    ]
    acc_col = next((c for c in candidates if c in r.fieldnames), None)
    if not acc_col:
        raise SystemExit("Could not find accession column in final_cohort_189.tsv")

    accs = [str(row[acc_col]).strip() for row in rows if str(row[acc_col]).strip()]
    return accs

def guess_tool(path_str):
    low = path_str.lower()

    # More specific guesses first.
    for tool in [
        "plasmidfinder",
        "mob_suite",
        "integronfinder",
        "platon",
        "plasflow",
        "mlplasmids",
    ]:
        if any(k in low for k in KEYWORDS[tool]):
            return tool

    if "replicon" in low:
        return "replicon"
    if "integron" in low:
        return "integron_general"
    if "plasmid" in low:
        return "plasmid_general"

    return "other"

accessions = read_accessions(META)
accset = set(accessions)

records = []

# Scan all files once.
for p in ROOT.rglob("*"):
    if not p.is_file():
        continue

    path_str = str(p)
    low = path_str.lower()

    # Fast reject: no mobilome-related keyword anywhere.
    if not any(
        key in low
        for key in [
            "plasmid", "integron", "mob_", "mobsuite", "mobtyper",
            "mobrecon", "platon", "plasflow", "mlplasmids", "replicon"
        ]
    ):
        continue

    # Avoid rescanning our own output folder.
    if OUTDIR in p.parents:
        continue

    matched = None

    # Prefer path-part match.
    parts = set(p.parts)
    for acc in accessions:
        if acc in parts:
            matched = acc
            break

    # Fallback to filename/path substring.
    if matched is None:
        for acc in accessions:
            if acc in p.name or acc in path_str:
                matched = acc
                break

    if matched is None:
        continue

    try:
        st = p.stat()
    except OSError:
        continue

    records.append({
        "Experiment_Accession": matched,
        "tool_guess": guess_tool(path_str),
        "filename": p.name,
        "suffix": p.suffix.lower(),
        "size_bytes": st.st_size,
        "path": path_str,
    })

# Write detailed inventory.
with OUT_FILES.open("w", encoding="utf-8", newline="") as f:
    fields = [
        "Experiment_Accession",
        "tool_guess",
        "filename",
        "suffix",
        "size_bytes",
        "path",
    ]
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader()
    for row in sorted(
        records,
        key=lambda x: (
            x["tool_guess"],
            x["Experiment_Accession"],
            x["path"],
        )
    ):
        w.writerow(row)

# Summaries.
tool_files = Counter(r["tool_guess"] for r in records)
tool_isolates = defaultdict(set)
isolate_tools = defaultdict(set)

for r in records:
    tool_isolates[r["tool_guess"]].add(r["Experiment_Accession"])
    isolate_tools[r["Experiment_Accession"]].add(r["tool_guess"])

isolates_with_any = set(isolate_tools)
isolates_without_any = [a for a in accessions if a not in isolates_with_any]

with OUT_SUMMARY.open("w", encoding="utf-8") as f:
    f.write("MOBILOME / PLASMID / INTEGRON CANDIDATE AUDIT\n")
    f.write("=============================================\n\n")
    f.write(f"Final cohort isolates: {len(accessions)}\n")
    f.write(f"Candidate files found: {len(records)}\n")
    f.write(f"Isolates with >=1 mobilome-related candidate file: {len(isolates_with_any)}\n")
    f.write(f"Isolates with no candidate file: {len(isolates_without_any)}\n\n")

    f.write("By tool/content guess\n")
    f.write("---------------------\n")
    for tool in sorted(tool_files):
        f.write(
            f"{tool}: {tool_files[tool]} files; "
            f"{len(tool_isolates[tool])}/189 isolates\n"
        )

    f.write("\nPer-isolate tool coverage\n")
    f.write("-------------------------\n")
    coverage_patterns = Counter(
        ",".join(sorted(isolate_tools[a])) if isolate_tools[a] else "NONE"
        for a in accessions
    )
    for pattern, n in coverage_patterns.most_common():
        f.write(f"{n} isolates: {pattern}\n")

    if isolates_without_any:
        f.write("\nIsolates with no mobilome-related candidate file\n")
        f.write("-----------------------------------------------\n")
        for acc in isolates_without_any:
            f.write(acc + "\n")

print("DONE")
print("Candidate inventory:", OUT_FILES)
print("Summary:", OUT_SUMMARY)
