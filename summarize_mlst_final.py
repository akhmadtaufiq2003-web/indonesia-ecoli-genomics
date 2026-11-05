import csv
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"

MLST = (
    ROOT / "18_mlst_test_one" /
    "bactopia-runs" /
    "mlst-20261006-002254" /
    "merged-results" /
    "mlst.tsv"
)

MANIFEST = ROOT / "00_metadata" / "final_cohort_189.tsv"
CLERMONT = ROOT / "00_metadata" / "clermont_189_summary.tsv"
ECTYPER = ROOT / "00_metadata" / "ectyper_189_summary.tsv"

OUT = ROOT / "00_metadata" / "mlst_achtman_189_summary.tsv"

meta = {}
with MANIFEST.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        meta[r["Experiment_Accession"]] = {
            "Master_ID": r["Master_ID"],
            "Analysis_Group": r["Analysis_Group"],
        }

phy = {}
with CLERMONT.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        phy[r["Experiment_Accession"]] = r["Phylogroup"]

sero = {}
with ECTYPER.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sero[r["Experiment_Accession"]] = r["Serotype"]

rows = []

with MLST.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        accession = r["FILE"]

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

print("=" * 70)
print("FINAL ACHTMAN MLST SUMMARY")
print("=" * 70)

print("Samples:", len(rows))

schemes = Counter(r["MLST_Scheme"] for r in rows)
statuses = Counter(r["MLST_Status"] for r in rows)
sts = Counter(r["ST"] for r in rows)

print("\n=== SCHEME ===")
for x, n in schemes.most_common():
    print(x, n)

print("\n=== STATUS ===")
for x, n in statuses.most_common():
    print(x, n)

print("\nUnique STs:", len(sts))

print("\n=== TOP 20 STs OVERALL ===")
for st, n in sts.most_common(20):
    print(f"ST{st:10s} {n:3d}")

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

combo = Counter(
    (r["ST"], r["Phylogroup"])
    for r in rows
)

print("\n=== TOP ST + PHYLOGROUP ===")
for (st, pg), n in combo.most_common(20):
    print(f"ST{st:10s} phylogroup={pg:8s} n={n}")

combo2 = Counter(
    (r["ST"], r["Serotype"])
    for r in rows
)

print("\n=== TOP ST + SEROTYPE ===")
for (st, serotype), n in combo2.most_common(20):
    print(f"ST{st:10s} serotype={serotype:25s} n={n}")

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
