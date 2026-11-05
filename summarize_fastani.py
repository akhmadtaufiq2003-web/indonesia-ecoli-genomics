import csv
import statistics
from pathlib import Path
from collections import defaultdict
from openpyxl import Workbook

ROOT = Path.home() / "THESIS_WGS"

ANI_FILE = (
    ROOT / "14_fastani_189" /
    "bactopia-runs" /
    "fastani-20261005-044259" /
    "merged-results" /
    "fastani.tsv"
)

MANIFEST = ROOT / "00_metadata" / "final_cohort_189.tsv"

OUT_TSV = ROOT / "00_metadata" / "fastani_189_summary.tsv"
OUT_XLSX = ROOT / "00_metadata" / "fastani_189_summary.xlsx"

# ------------------------------
# accession -> metadata
# ------------------------------
meta = {}

with MANIFEST.open() as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        exp = row["Experiment_Accession"]
        meta[exp] = {
            "Master_ID": row["Master_ID"],
            "Analysis_Group": row["Analysis_Group"],
        }

# ------------------------------
# collect non-self comparisons
# ------------------------------
hits = defaultdict(list)

with ANI_FILE.open() as fh:
    reader = csv.DictReader(fh, delimiter="\t")

    for row in reader:
        q = row["query"].replace(".fna", "")
        r = row["reference"].replace(".fna", "")

        if q == r:
            continue

        ani = float(row["ani"])
        mapped = int(row["mapped_fragments"])
        total = int(row["total_fragments"])

        mapped_fraction = mapped / total if total else 0

        hits[q].append({
            "reference": r,
            "ani": ani,
            "mapped_fraction": mapped_fraction,
        })

# ------------------------------
# summarize each genome
# ------------------------------
results = []

for accession in sorted(meta):
    comparisons = hits.get(accession, [])

    if not comparisons:
        continue

    anis = [x["ani"] for x in comparisons]
    mapped_fracs = [x["mapped_fraction"] for x in comparisons]

    nearest = max(
        comparisons,
        key=lambda x: x["ani"]
    )

    results.append({
        "Master_ID": meta[accession]["Master_ID"],
        "Experiment_Accession": accession,
        "Analysis_Group": meta[accession]["Analysis_Group"],
        "N_Nonself_Comparisons": len(comparisons),
        "Nearest_Neighbor": nearest["reference"],
        "Nearest_Neighbor_Master_ID":
            meta.get(nearest["reference"], {}).get("Master_ID", ""),
        "Nearest_ANI_pct": round(nearest["ani"], 5),
        "Mean_ANI_pct": round(statistics.mean(anis), 5),
        "Median_ANI_pct": round(statistics.median(anis), 5),
        "Minimum_ANI_pct": round(min(anis), 5),
        "Maximum_ANI_pct": round(max(anis), 5),
        "Mean_Mapped_Fraction": round(
            statistics.mean(mapped_fracs), 5
        ),
        "Minimum_Mapped_Fraction": round(
            min(mapped_fracs), 5
        ),
        "Comparisons_ANI_lt_95": sum(x < 95 for x in anis),
        "Comparisons_ANI_lt_96": sum(x < 96 for x in anis),
    })

# Sort by median ANI ascending:
# most genomically divergent isolates appear first
results.sort(key=lambda x: x["Median_ANI_pct"])

fields = list(results[0].keys())

# TSV
with OUT_TSV.open("w", newline="") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(results)

# XLSX
wb = Workbook()
ws = wb.active
ws.title = "FASTANI_SUMMARY"

ws.append(fields)

for row in results:
    ws.append([row[f] for f in fields])

ws.freeze_panes = "A2"
ws.auto_filter.ref = ws.dimensions

for col in ws.columns:
    letter = col[0].column_letter
    width = min(
        max(len(str(c.value or "")) for c in col) + 2,
        35
    )
    ws.column_dimensions[letter].width = max(width, 12)

wb.save(OUT_XLSX)

# ------------------------------
# console summary
# ------------------------------
print("========================================")
print("FASTANI 189 SUMMARY")
print("========================================")
print("Genomes summarized:", len(results))

all_pair_ani = [
    x["ani"]
    for accession in hits
    for x in hits[accession]
]

print("Non-self comparisons:", len(all_pair_ani))
print("Global minimum ANI:", round(min(all_pair_ani), 5))
print("Global median ANI:", round(statistics.median(all_pair_ani), 5))
print("Global maximum ANI:", round(max(all_pair_ani), 5))
print("ANI <95 comparisons:", sum(x < 95 for x in all_pair_ani))
print()

print("=== 10 LOWEST MEDIAN ANI GENOMES ===")
for r in results[:10]:
    print(
        r["Master_ID"],
        r["Experiment_Accession"],
        "median=", r["Median_ANI_pct"],
        "nearest=", r["Nearest_Neighbor_Master_ID"],
        "nearestANI=", r["Nearest_ANI_pct"],
        "min=", r["Minimum_ANI_pct"],
    )

print()
print("=== ECI_005 ===")
for r in results:
    if r["Master_ID"] == "ECI_005":
        for k, v in r.items():
            print(f"{k}: {v}")

print()
print("TSV :", OUT_TSV)
print("XLSX:", OUT_XLSX)
