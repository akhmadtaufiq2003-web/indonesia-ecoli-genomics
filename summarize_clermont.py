import csv
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"

CLERMONT = (
    ROOT / "16_clermont_189" /
    "bactopia-runs" /
    "clermontyping-20261005-142552" /
    "merged-results" /
    "clermontyping.tsv"
)

MANIFEST = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUT = ROOT / "00_metadata" / "clermont_189_summary.tsv"

# -----------------------------------
# Metadata
# -----------------------------------
meta = {}

with MANIFEST.open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        meta[row["Experiment_Accession"]] = {
            "Master_ID": row["Master_ID"],
            "Analysis_Group": row["Analysis_Group"],
        }

# -----------------------------------
# Clermont results
# -----------------------------------
rows = []

with CLERMONT.open() as f:
    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:
        accession = r["sample"].replace(".fna", "")

        rows.append({
            "Master_ID": meta[accession]["Master_ID"],
            "Experiment_Accession": accession,
            "Analysis_Group": meta[accession]["Analysis_Group"],
            "Phylogroup": r["phylogroup"],
            "Mash_Group": r["mash_group"],
            "Detected_Genes": r["detected_genes"],
            "Quadruplex_Genes": r["quadruplex_genes"],
            "Quadruplex_Alleles": r["quadruplex_alleles"],
        })

# -----------------------------------
# Save per-isolate table
# -----------------------------------
fields = list(rows[0].keys())

with OUT.open("w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(rows)

# -----------------------------------
# Overall distribution
# -----------------------------------
overall = Counter(r["Phylogroup"] for r in rows)

print("=" * 60)
print("CLERMONTYPING SUMMARY")
print("=" * 60)
print("Samples:", len(rows))

print("\n=== OVERALL PHYLOGROUP ===")
for pg, n in overall.most_common():
    print(f"{pg:12s} {n:3d}  ({n/len(rows)*100:5.1f}%)")

# -----------------------------------
# By clinical group
# -----------------------------------
groups = defaultdict(Counter)

for r in rows:
    groups[r["Analysis_Group"]][r["Phylogroup"]] += 1

all_phylogroups = sorted(overall.keys())

print("\n=== PHYLOGROUP x ANALYSIS GROUP ===")

header = ["Phylogroup"] + list(groups.keys())
print("\t".join(header))

for pg in all_phylogroups:
    vals = [pg]
    for group in groups:
        vals.append(str(groups[group][pg]))
    print("\t".join(vals))

print("\n=== ANALYSIS GROUP TOTALS ===")
for group in groups:
    print(group, sum(groups[group].values()))

# -----------------------------------
# ANI-interest isolates
# -----------------------------------
targets = {"ECI_005", "ECI_068", "ECI_099", "ECI_154"}

print("\n=== SELECTED ISOLATES ===")
for r in rows:
    if r["Master_ID"] in targets:
        print(
            r["Master_ID"],
            r["Experiment_Accession"],
            "group=" + r["Analysis_Group"],
            "phylogroup=" + r["Phylogroup"],
            "mash=" + r["Mash_Group"]
        )

# -----------------------------------
# Phylogroup vs mash disagreement
# -----------------------------------
discordant = [
    r for r in rows
    if r["Phylogroup"] != r["Mash_Group"]
]

print("\n=== PHYLOGROUP / MASH DISCORDANCE ===")
print("Discordant:", len(discordant))

for r in discordant[:30]:
    print(
        r["Master_ID"],
        r["Experiment_Accession"],
        r["Phylogroup"],
        r["Mash_Group"]
    )

print("\nOutput:", OUT)
