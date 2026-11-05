#!/usr/bin/env python3
"""
Audit raw AMRFinderPlus outputs for resistance-associated point mutations
before constructing a genotypic MDR (gMDR) classification.

This script does NOT classify gMDR yet. It only checks whether the original
AMRFinderPlus result files contain non-AMR rows such as POINT mutation calls
that were excluded by the previous Type == AMR consolidation.

Expected prior file
-------------------
~/THESIS_WGS/23_resistome_189/amrfinderplus_selected_files_189_v2.tsv

Outputs
-------
~/THESIS_WGS/23_resistome_189/gmdr_audit_v1/
    amrfinder_raw_type_counts.tsv
    amrfinder_raw_non_AMR_hits.tsv
    amrfinder_point_mutation_hits.tsv
    amrfinder_raw_schema_audit.txt
    GMDR_POINT_MUTATION_AUDIT_v1.txt
"""

from pathlib import Path
import csv, re
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"
SEL = ROOT / "23_resistome_189" / "amrfinderplus_selected_files_189_v2.tsv"
OUTDIR = ROOT / "23_resistome_189" / "gmdr_audit_v1"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_TYPES = OUTDIR / "amrfinder_raw_type_counts.tsv"
OUT_NONAMR = OUTDIR / "amrfinder_raw_non_AMR_hits.tsv"
OUT_POINT = OUTDIR / "amrfinder_point_mutation_hits.tsv"
OUT_SCHEMA = OUTDIR / "amrfinder_raw_schema_audit.txt"
OUT_SUM = OUTDIR / "GMDR_POINT_MUTATION_AUDIT_v1.txt"

def norm(s):
    return re.sub(r"[^a-z0-9]+", "_", str(s).strip().lower()).strip("_")

def first_col(fields, candidates):
    fmap = {norm(x): x for x in fields}
    for c in candidates:
        if norm(c) in fmap:
            return fmap[norm(c)]
    return None

def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        rows = list(r)
        return r.fieldnames or [], rows

def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

# ---------------------------------------------------------------------
# Read selected raw-file manifest
# ---------------------------------------------------------------------
if not SEL.exists():
    raise SystemExit(f"Selected-file manifest not found: {SEL}")

sfields, srows = read_tsv(SEL)

acc_col = first_col(sfields, [
    "Experiment_Accession", "Experiment accession", "Accession",
    "sample_id", "Sample", "Name"
])

path_col = first_col(sfields, [
    "selected_path", "Selected_Path",
    "Selected_File", "selected_file", "File", "file",
    "File_Path", "file_path", "Path", "path",
    "Result_File", "result_file"
])

if not acc_col or not path_col:
    raise SystemExit(
        "Could not identify accession/path columns in selected-files manifest.\n"
        f"Fields: {sfields}\n"
        f"Detected accession={acc_col}, path={path_col}"
    )

# ---------------------------------------------------------------------
# Parse all raw AMRFinderPlus result files
# ---------------------------------------------------------------------
schema_counter = Counter()
type_counter = Counter()
subtype_counter = Counter()
method_counter = Counter()

all_non_amr = []
point_rows = []

files_ok = 0
missing_files = []
parse_errors = []

union_fields = ["Experiment_Accession", "Source_File"]
seen_union = set(union_fields)

for sr in srows:
    acc = str(sr.get(acc_col, "")).strip()
    raw_path = str(sr.get(path_col, "")).strip()

    if not raw_path:
        missing_files.append((acc, "<blank path>"))
        continue

    p = Path(raw_path).expanduser()

    # If manifest stored a relative path, interpret relative to home first,
    # then THESIS_WGS as fallback.
    if not p.is_absolute():
        p1 = Path.home() / p
        p2 = ROOT / p
        if p1.exists():
            p = p1
        elif p2.exists():
            p = p2

    if not p.exists():
        missing_files.append((acc, str(p)))
        continue

    try:
        fields, rows = read_tsv(p)
    except Exception as e:
        parse_errors.append((acc, str(p), repr(e)))
        continue

    files_ok += 1
    schema_counter[tuple(fields)] += 1

    for c in fields:
        if c not in seen_union:
            union_fields.append(c)
            seen_union.add(c)

    type_col = first_col(fields, ["Type"])
    subtype_col = first_col(fields, ["Subtype"])
    method_col = first_col(fields, ["Method"])
    element_col = first_col(fields, [
        "Element symbol", "Element_symbol", "Gene symbol", "Gene"
    ])
    element_name_col = first_col(fields, [
        "Element name", "Element_name", "Gene name"
    ])

    for r in rows:
        typ = str(r.get(type_col, "")).strip() if type_col else ""
        subtype = str(r.get(subtype_col, "")).strip() if subtype_col else ""
        method = str(r.get(method_col, "")).strip() if method_col else ""

        type_counter[typ or "<blank>"] += 1
        subtype_counter[subtype or "<blank>"] += 1
        method_counter[method or "<blank>"] += 1

        # Preserve every non-AMR row for manual inspection.
        if typ.upper() != "AMR":
            out = {"Experiment_Accession": acc, "Source_File": str(p)}
            out.update(r)
            all_non_amr.append(out)

            # Be deliberately broad: AMRFinderPlus mutation rows may be
            # represented by POINT / POINTP / mutation-related subtype/method.
            text = " ".join([
                typ,
                subtype,
                method,
                str(r.get(element_col, "")) if element_col else "",
                str(r.get(element_name_col, "")) if element_name_col else "",
            ]).lower()

            if (
                "point" in text
                or "mutation" in text
                or "snp" in text
                or typ.upper() == "POINT"
            ):
                point_rows.append(out)

# ---------------------------------------------------------------------
# Write detailed tables
# ---------------------------------------------------------------------
type_rows = [
    {"Type": k, "n_hits": v}
    for k, v in sorted(type_counter.items(), key=lambda x: (-x[1], x[0]))
]
write_tsv(OUT_TYPES, ["Type", "n_hits"], type_rows)

if all_non_amr:
    write_tsv(OUT_NONAMR, union_fields, all_non_amr)
else:
    write_tsv(OUT_NONAMR, union_fields, [])

if point_rows:
    write_tsv(OUT_POINT, union_fields, point_rows)
else:
    write_tsv(OUT_POINT, union_fields, [])

# ---------------------------------------------------------------------
# Schema audit
# ---------------------------------------------------------------------
with OUT_SCHEMA.open("w", encoding="utf-8") as f:
    f.write("AMRFINDERPLUS RAW SCHEMA AUDIT\n")
    f.write("==============================\n\n")
    f.write(f"Selected raw files in manifest: {len(srows)}\n")
    f.write(f"Successfully parsed files: {files_ok}\n")
    f.write(f"Missing files: {len(missing_files)}\n")
    f.write(f"Parse errors: {len(parse_errors)}\n")
    f.write(f"Unique schemas: {len(schema_counter)}\n\n")

    for i, (schema, n) in enumerate(schema_counter.most_common(), 1):
        f.write(f"Schema {i}: {n} file(s)\n")
        for c in schema:
            f.write(f"  - {c}\n")
        f.write("\n")

# ---------------------------------------------------------------------
# Human-readable summary
# ---------------------------------------------------------------------
point_by_gene = Counter()
point_by_method = Counter()
point_by_type = Counter()
point_by_subtype = Counter()
point_isolates = set()

if point_rows:
    # Detect columns from first point row's raw schema keys
    point_fields = list(point_rows[0].keys())
    pgene = first_col(point_fields, ["Element symbol", "Gene symbol", "Gene"])
    pmethod = first_col(point_fields, ["Method"])
    ptype = first_col(point_fields, ["Type"])
    psubtype = first_col(point_fields, ["Subtype"])

    for r in point_rows:
        point_isolates.add(str(r.get("Experiment_Accession", "")).strip())
        if pgene:
            point_by_gene[str(r.get(pgene, "")).strip() or "<blank>"] += 1
        if pmethod:
            point_by_method[str(r.get(pmethod, "")).strip() or "<blank>"] += 1
        if ptype:
            point_by_type[str(r.get(ptype, "")).strip() or "<blank>"] += 1
        if psubtype:
            point_by_subtype[str(r.get(psubtype, "")).strip() or "<blank>"] += 1

with OUT_SUM.open("w", encoding="utf-8") as f:
    f.write("gMDR POINT-MUTATION AUDIT v1\n")
    f.write("============================\n\n")

    f.write(f"Selected raw AMRFinderPlus files: {len(srows)}\n")
    f.write(f"Successfully parsed: {files_ok}\n")
    f.write(f"Missing: {len(missing_files)}\n")
    f.write(f"Parse errors: {len(parse_errors)}\n\n")

    f.write("Raw AMRFinderPlus Type counts\n")
    f.write("-----------------------------\n")
    for k, v in sorted(type_counter.items(), key=lambda x: (-x[1], x[0])):
        f.write(f"{k}\t{v}\n")

    f.write("\nSubtype counts\n")
    f.write("--------------\n")
    for k, v in sorted(subtype_counter.items(), key=lambda x: (-x[1], x[0]))[:30]:
        f.write(f"{k}\t{v}\n")

    f.write("\nMethod counts\n")
    f.write("-------------\n")
    for k, v in sorted(method_counter.items(), key=lambda x: (-x[1], x[0]))[:30]:
        f.write(f"{k}\t{v}\n")

    f.write("\nPotential resistance-associated point-mutation rows\n")
    f.write("---------------------------------------------------\n")
    f.write(f"Rows detected: {len(point_rows)}\n")
    f.write(f"Isolates represented: {len(point_isolates)}\n")

    if point_rows:
        f.write("\nTop point-mutation element symbols\n")
        f.write("----------------------------------\n")
        for k, v in point_by_gene.most_common(30):
            f.write(f"{k}\t{v}\n")

        f.write("\nPoint-row methods\n")
        f.write("-----------------\n")
        for k, v in point_by_method.most_common():
            f.write(f"{k}\t{v}\n")

        f.write("\nPoint-row Type values\n")
        f.write("---------------------\n")
        for k, v in point_by_type.most_common():
            f.write(f"{k}\t{v}\n")

        f.write("\nPoint-row Subtype values\n")
        f.write("------------------------\n")
        for k, v in point_by_subtype.most_common():
            f.write(f"{k}\t{v}\n")

    if missing_files:
        f.write("\nMissing files\n")
        f.write("-------------\n")
        for acc, p in missing_files[:50]:
            f.write(f"{acc}\t{p}\n")

    if parse_errors:
        f.write("\nParse errors\n")
        f.write("------------\n")
        for acc, p, e in parse_errors[:50]:
            f.write(f"{acc}\t{p}\t{e}\n")

    f.write("\nDecision rule for next step\n")
    f.write("---------------------------\n")
    f.write(
        "If bona fide resistance-associated point-mutation rows are present, "
        "inspect their schema and antimicrobial-class interpretation before "
        "building gMDR. Do not combine them blindly with acquired ARGs. "
        "If no usable mutation calls are present, retain resistance-class breadth "
        "as an ARG-based descriptive metric rather than calling standard MDR.\n"
    )

print("DONE")
print("Summary:", OUT_SUM)
print("Point rows:", OUT_POINT)
print("Non-AMR rows:", OUT_NONAMR)
