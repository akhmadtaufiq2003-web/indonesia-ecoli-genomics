import csv
from pathlib import Path
from openpyxl import Workbook

ROOT = Path.home() / "THESIS_WGS"
META = ROOT / "00_metadata"

INPUT = META / "master_qc_illumina.tsv"
OUT_TSV = META / "master_qc_illumina_final.tsv"
OUT_XLSX = META / "master_qc_illumina_final.xlsx"
MANIFEST = META / "final_cohort_189.tsv"

rows = []

with INPUT.open("r", encoding="utf-8") as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:
        if row["Master_ID"] == "ECI_001":
            row["Final_Analysis_Status"] = "EXCLUDE_QC"
            row["Final_Exclusion_Reason"] = (
                "HIGH_FRAGMENTATION;LOW_N50"
            )
        else:
            row["Final_Analysis_Status"] = "INCLUDE"
            row["Final_Exclusion_Reason"] = ""

        rows.append(row)

fields = list(rows[0].keys())

# Full QC table
with OUT_TSV.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

# Excel version
wb = Workbook()
ws = wb.active
ws.title = "MASTER_QC_FINAL"

ws.append(fields)

for row in rows:
    ws.append([row[f] for f in fields])

ws.freeze_panes = "A2"
ws.auto_filter.ref = ws.dimensions

for col in ws.columns:
    letter = col[0].column_letter
    width = min(
        max(len(str(c.value or "")) for c in col) + 2,
        45
    )
    ws.column_dimensions[letter].width = max(width, 10)

wb.save(OUT_XLSX)

# Final 189-sample manifest
manifest_fields = [
    "Master_ID",
    "BioSample",
    "Experiment_Accession",
    "Analysis_Group",
    "Platform",
    "Source_Directory",
]

included = [
    row for row in rows
    if row["Final_Analysis_Status"] == "INCLUDE"
]

with MANIFEST.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=manifest_fields,
        delimiter="\t",
        lineterminator="\n",
        extrasaction="ignore"
    )
    writer.writeheader()
    writer.writerows(included)

# Summary
blood = sum(
    r["Analysis_Group"] == "Bloodstream/invasive"
    for r in included
)

intestinal = sum(
    r["Analysis_Group"] == "Intestinal carriage"
    for r in included
)

print("========================================")
print("FINAL COHORT FROZEN")
print("========================================")
print(f"Initial Illumina cohort : {len(rows)}")
print(f"Excluded after QC       : {len(rows)-len(included)}")
print(f"Final analytical cohort : {len(included)}")
print(f"Bloodstream/invasive    : {blood}")
print(f"Intestinal carriage     : {intestinal}")
print()
print(f"QC TSV   : {OUT_TSV}")
print(f"QC XLSX  : {OUT_XLSX}")
print(f"Manifest : {MANIFEST}")
