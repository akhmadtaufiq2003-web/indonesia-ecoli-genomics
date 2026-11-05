import csv
from pathlib import Path
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"

ECTYPER = (
    ROOT / "17_ectyper_189" /
    "bactopia-runs" /
    "ectyper-20261005-153802" /
    "merged-results" /
    "ectyper.tsv"
)

MANIFEST = ROOT / "00_metadata" / "final_cohort_189.tsv"
CLERMONT = ROOT / "00_metadata" / "clermont_189_summary.tsv"

OUT = ROOT / "00_metadata" / "ectyper_189_summary.tsv"

# --------------------------------------------------
# Metadata
# --------------------------------------------------
meta = {}

with MANIFEST.open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    for r in reader:
        meta[r["Experiment_Accession"]] = {
            "Master_ID": r["Master_ID"],
            "Analysis_Group": r["Analysis_Group"],
        }

# --------------------------------------------------
# Clermont phylogroups
# --------------------------------------------------
phylogroup = {}

with CLERMONT.open() as f:
    reader = csv.DictReader(f, delimiter="\t")
    for r in reader:
        phylogroup[r["Experiment_Accession"]] = r["Phylogroup"]

# --------------------------------------------------
# ECTyper
# --------------------------------------------------
rows = []

with ECTYPER.open() as f:
    reader = csv.DictReader(f, delimiter="\t")

    for r in reader:
        accession = r["Name"].replace(".fna", "")

        row = {
            "Master_ID": meta[accession]["Master_ID"],
            "Experiment_Accession": accession,
            "Analysis_Group": meta[accession]["Analysis_Group"],
            "Phylogroup": phylogroup.get(accession, ""),
            "Species": r["Species"],
            "O_type": r["O-type"],
            "H_type": r["H-type"],
            "Serotype": r["Serotype"],
            "QC": r["QC"],
            "Warnings": r["Warnings"],
            "Pathotype": r["Pathotype"],
            "StxSubtypes": r["StxSubtypes"],
            "SpeciesMashRatio": r["SpeciesMashRatio"],
            "SpeciesMashDistance": r["SpeciesMashDistance"],
            "SpeciesMashTopID": r["SpeciesMashTopID"],
        }

        rows.append(row)

# --------------------------------------------------
# Save per-isolate summary
# --------------------------------------------------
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

# --------------------------------------------------
# Counts
# --------------------------------------------------
print("=" * 70)
print("ECTYPER SUMMARY")
print("=" * 70)
print("Samples:", len(rows))

species = Counter(r["Species"] for r in rows)

print("\n=== SPECIES ===")
for x, n in species.most_common():
    print(f"{x:30s} {n:3d}")

otypes = Counter(r["O_type"] for r in rows)
htypes = Counter(r["H_type"] for r in rows)
serotypes = Counter(r["Serotype"] for r in rows)

print("\n=== TOP 15 O-TYPES ===")
for x, n in otypes.most_common(15):
    print(f"{x:25s} {n:3d}")

print("\n=== TOP 15 H-TYPES ===")
for x, n in htypes.most_common(15):
    print(f"{x:25s} {n:3d}")

print("\n=== TOP 20 SEROTYPES ===")
for x, n in serotypes.most_common(20):
    print(f"{x:30s} {n:3d}")

# --------------------------------------------------
# Typability
# --------------------------------------------------
o_missing = sum(r["O_type"] in ("", "-", "ND") for r in rows)
h_missing = sum(r["H_type"] in ("", "-", "ND") for r in rows)

o_ambiguous = sum("/" in r["O_type"] for r in rows)
h_ambiguous = sum("/" in r["H_type"] for r in rows)

complete_serotype = sum(
    r["O_type"] not in ("", "-", "ND")
    and r["H_type"] not in ("", "-", "ND")
    for r in rows
)

print("\n=== TYPABILITY ===")
print("Complete O:H type :", complete_serotype)
print("Missing O-type    :", o_missing)
print("Missing H-type    :", h_missing)
print("Ambiguous O-type  :", o_ambiguous)
print("Ambiguous H-type  :", h_ambiguous)

# --------------------------------------------------
# Warnings/QC
# --------------------------------------------------
warnings = [
    r for r in rows
    if r["Warnings"] not in ("", "-", "--")
]

qc_flags = [
    r for r in rows
    if r["QC"] not in ("", "-", "--")
]

print("\n=== ECTYPER QC ===")
print("Samples with warnings:", len(warnings))
print("Samples with QC flag :", len(qc_flags))

print("\n=== WARNING EXAMPLES ===")
for r in warnings[:20]:
    print(
        r["Master_ID"],
        r["Experiment_Accession"],
        r["Serotype"],
        r["Warnings"]
    )

# --------------------------------------------------
# Serotype by clinical group
# --------------------------------------------------
group_serotype = defaultdict(Counter)

for r in rows:
    group_serotype[r["Analysis_Group"]][r["Serotype"]] += 1

print("\n=== TOP SEROTYPES BY ANALYSIS GROUP ===")

for group, counts in group_serotype.items():
    print(f"\n{group}")
    total = sum(counts.values())

    for serotype, n in counts.most_common(15):
        print(
            f"{serotype:30s} "
            f"{n:3d} "
            f"({100*n/total:5.1f}%)"
        )

# --------------------------------------------------
# Pathotype/Stx
# --------------------------------------------------
pathotypes = Counter(
    r["Pathotype"]
    for r in rows
    if r["Pathotype"] not in ("", "-", "--")
)

stx = [
    r for r in rows
    if r["StxSubtypes"] not in ("", "-", "--")
]

print("\n=== PATHOTYPE CALLS ===")
if pathotypes:
    for x, n in pathotypes.most_common():
        print(x, n)
else:
    print("None reported")

print("\nSamples with Stx subtype:", len(stx))

for r in stx:
    print(
        r["Master_ID"],
        r["Experiment_Accession"],
        r["StxSubtypes"],
        r["Serotype"]
    )

# --------------------------------------------------
# Selected isolates
# --------------------------------------------------
targets = {"ECI_005", "ECI_068", "ECI_099", "ECI_154"}

print("\n=== SELECTED ISOLATES ===")
for r in rows:
    if r["Master_ID"] in targets:
        print(
            r["Master_ID"],
            r["Experiment_Accession"],
            "phylogroup=" + r["Phylogroup"],
            "serotype=" + r["Serotype"],
            "species=" + r["Species"]
        )

print("\nOutput:", OUT)
