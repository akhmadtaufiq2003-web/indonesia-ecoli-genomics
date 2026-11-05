import csv
from pathlib import Path

ROOT = Path.home() / "THESIS_WGS"

MANIFEST = ROOT / "00_metadata" / "final_cohort_189.tsv"
CLERMONT = ROOT / "00_metadata" / "clermont_189_summary.tsv"
ECTYPER = ROOT / "00_metadata" / "ectyper_189_summary.tsv"
MLST = ROOT / "00_metadata" / "mlst_achtman_189_summary.tsv"

OUT = ROOT / "00_metadata" / "tree_annotation_189.tsv"

def read_tsv(path, key):
    data = {}
    with path.open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            data[r[key]] = r
    return data

manifest = read_tsv(MANIFEST, "Experiment_Accession")
clermont = read_tsv(CLERMONT, "Experiment_Accession")
ectyper = read_tsv(ECTYPER, "Experiment_Accession")
mlst = read_tsv(MLST, "Experiment_Accession")

rows = []

for acc, m in manifest.items():
    rows.append({
        "Experiment_Accession": acc,
        "Master_ID": m["Master_ID"],
        "Analysis_Group": m["Analysis_Group"],
        "Phylogroup": clermont.get(acc, {}).get("Phylogroup", ""),
        "ST": mlst.get(acc, {}).get("ST", ""),
        "Serotype": ectyper.get(acc, {}).get("Serotype", ""),
    })

rows.sort(key=lambda x: x["Master_ID"])

with OUT.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=[
            "Experiment_Accession",
            "Master_ID",
            "Analysis_Group",
            "Phylogroup",
            "ST",
            "Serotype",
        ],
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

print("Wrote:", OUT)
print("Samples:", len(rows))

# quick QC
missing = {
    "Phylogroup": 0,
    "ST": 0,
    "Serotype": 0,
}

for r in rows:
    if not r["Phylogroup"]:
        missing["Phylogroup"] += 1
    if not r["ST"]:
        missing["ST"] += 1
    if not r["Serotype"]:
        missing["Serotype"] += 1

print("Missing fields:", missing)
