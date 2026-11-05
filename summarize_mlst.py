import csv
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"

MANIFEST = ROOT / "00_metadata" / "final_cohort_189.tsv"
CLERMONT = ROOT / "00_metadata" / "clermont_189_summary.tsv"
ECTYPER = ROOT / "00_metadata" / "ectyper_189_summary.tsv"
BACTOPIA = ROOT / "13_final_cohort_bactopia"

OUT = ROOT / "00_metadata" / "mlst_189_summary.tsv"

# -----------------------------
# metadata
# -----------------------------
meta = {}
with MANIFEST.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        meta[r["Experiment_Accession"]] = {
            "Master_ID": r["Master_ID"],
            "Analysis_Group": r["Analysis_Group"],
        }

# -----------------------------
# phylogroup
# -----------------------------
phy = {}
with CLERMONT.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        phy[r["Experiment_Accession"]] = r["Phylogroup"]

# -----------------------------
# serotype
# -----------------------------
sero = {}
with ECTYPER.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sero[r["Experiment_Accession"]] = r["Serotype"]

# -----------------------------
# MLST
# -----------------------------
rows = []

for accession in sorted(meta):
    p = (
        BACTOPIA /
        accession /
        "tools" /
        "mlst" /
        f"{accession}.tsv"
    )

    if not p.exists():
        print("MISSING:", accession)
        continue

    with p.open() as f:
        mlst_rows = list(csv.DictReader(f, delimiter="\t"))

    if len(mlst_rows) != 1:
        print("UNEXPECTED ROW COUNT:", accession, len(mlst_rows))
        continue

    r = mlst_rows[0]

    rows.append({
        "Master_ID": meta[accession]["Master_ID"],
        "Experiment_Accession": accession,
        "Analysis_Group": meta[accession]["Analysis_Group"],
        "Phylogroup": phy.get(accession, ""),
        "Serotype": sero.get(accession, ""),
        "MLST_Scheme": r["SCHEME"],
        "ST": r["ST"],
        "MLST_Status": r["STATUS"],
        "MLST_Score": r["SCORE"],
        "Alleles": r["ALLELES"],
    })

# -----------------------------
# save
# -----------------------------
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

# -----------------------------
# summaries
# -----------------------------
print("=" * 70)
print("MLST SUMMARY")
print("=" * 70)

print("Samples:", len(rows))

schemes = Counter(r["MLST_Scheme"] for r in rows)
statuses = Counter(r["MLST_Status"] for r in rows)
sts = Counter(r["ST"] for r in rows)

print("\n=== MLST SCHEMES ===")
for x, n in schemes.most_common():
    print(x, n)

print("\n=== MLST STATUS ===")
for x, n in statuses.most_common():
    print(x, n)

print("\nUnique STs:", len(sts))

print("\n=== TOP 20 STs OVERALL ===")
for st, n in sts.most_common(20):
    print(f"ST{st:10s} {n:3d}")

# -----------------------------
# by clinical group
# -----------------------------
group_st = defaultdict(Counter)

for r in rows:
    group_st[r["Analysis_Group"]][r["ST"]] += 1

print("\n=== TOP STs BY ANALYSIS GROUP ===")

for group, counts in group_st.items():
    print(f"\n{group}")
    total = sum(counts.values())

    for st, n in counts.most_common(15):
        print(
            f"ST{st:10s} "
            f"{n:3d} "
            f"({100*n/total:5.1f}%)"
        )

# -----------------------------
# ST x phylogroup
# -----------------------------
print("\n=== TOP ST + PHYLOGROUP COMBINATIONS ===")

combo = Counter(
    (r["ST"], r["Phylogroup"])
    for r in rows
)

for (st, pg), n in combo.most_common(20):
    print(f"ST{st:10s} phylogroup={pg:8s} n={n}")

# -----------------------------
# ST x serotype
# -----------------------------
print("\n=== TOP ST + SEROTYPE COMBINATIONS ===")

combo2 = Counter(
    (r["ST"], r["Serotype"])
    for r in rows
)

for (st, serotype), n in combo2.most_common(20):
    print(f"ST{st:10s} serotype={serotype:25s} n={n}")

# -----------------------------
# O25:H4 isolates
# -----------------------------
print("\n=== O25:H4 ISOLATES ===")

for r in rows:
    if r["Serotype"] == "O25:H4":
        print(
            r["Master_ID"],
            r["Experiment_Accession"],
            r["Analysis_Group"],
            "ST" + r["ST"],
            r["Phylogroup"]
        )

# -----------------------------
# selected isolates
# -----------------------------
targets = {"ECI_005", "ECI_068", "ECI_099", "ECI_154"}

print("\n=== SELECTED ISOLATES ===")

for r in rows:
    if r["Master_ID"] in targets:
        print(
            r["Master_ID"],
            r["Experiment_Accession"],
            "group=" + r["Analysis_Group"],
            "phylogroup=" + r["Phylogroup"],
            "serotype=" + r["Serotype"],
            "ST=" + r["ST"],
            "status=" + r["MLST_Status"]
        )

print("\nOutput:", OUT)
