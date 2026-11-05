from pathlib import Path
import csv
from collections import Counter, defaultdict

from Bio import Phylo

ROOT = Path.home() / "THESIS_WGS"

TREE = ROOT / "19_pangenome_189/bactopia-runs/pangenome-20261007-212807/core-genome.treefile"
ANN = ROOT / "00_metadata/tree_annotation_189.tsv"

tree = Phylo.read(TREE, "newick")

meta = {}
with ANN.open() as f:
    for r in csv.DictReader(f, delimiter="\t"):
        meta[r["Experiment_Accession"]] = r

print("=" * 70)
print("TREE STRUCTURE SANITY CHECK")
print("=" * 70)

print("Tips:", len(tree.get_terminals()))

# overall composition
phy = Counter(meta[t.name]["Phylogroup"] for t in tree.get_terminals())
st = Counter(meta[t.name]["ST"] for t in tree.get_terminals())

print("\n=== PHYLOGROUP COUNTS ===")
for k, n in phy.most_common():
    print(f"{k:10s} {n:3d}")

print("\n=== TOP ST COUNTS ===")
for k, n in st.most_common(20):
    print(f"ST{k:10s} {n:3d}")

# nearest-neighbor agreement
def nearest_neighbor(tree, tip):
    best = None
    best_d = None
    for other in tree.get_terminals():
        if other == tip:
            continue
        d = tree.distance(tip, other)
        if best_d is None or d < best_d:
            best = other
            best_d = d
    return best, best_d

phy_match = 0
st_match = 0
n = 0

discordant_phy = []

for tip in tree.get_terminals():
    nn, dist = nearest_neighbor(tree, tip)
    if nn is None:
        continue

    n += 1

    pg1 = meta[tip.name]["Phylogroup"]
    pg2 = meta[nn.name]["Phylogroup"]

    st1 = meta[tip.name]["ST"]
    st2 = meta[nn.name]["ST"]

    if pg1 == pg2:
        phy_match += 1
    else:
        discordant_phy.append(
            (tip.name, pg1, nn.name, pg2, dist)
        )

    if st1 == st2:
        st_match += 1

print("\n=== NEAREST-NEIGHBOR AGREEMENT ===")
print(f"Phylogroup agreement: {phy_match}/{n} ({100*phy_match/n:.1f}%)")
print(f"ST agreement:         {st_match}/{n} ({100*st_match/n:.1f}%)")

print("\n=== PHYLOGROUP-DISCORDANT NEAREST NEIGHBORS ===")
for x in sorted(discordant_phy, key=lambda z: z[4])[:30]:
    print(
        f"{x[0]:12s} {x[1]:8s}  <->  "
        f"{x[2]:12s} {x[3]:8s}  "
        f"distance={x[4]:.6f}"
    )

# selected lineages
print("\n=== ST131 ISOLATES ===")
for tip in tree.get_terminals():
    r = meta[tip.name]
    if r["ST"] == "131":
        print(
            r["Master_ID"],
            tip.name,
            r["Analysis_Group"],
            r["Phylogroup"],
            r["Serotype"]
        )

print("\n=== SELECTED ISOLATES ===")
targets = {"ECI_005", "ECI_068", "ECI_099", "ECI_154"}

for tip in tree.get_terminals():
    r = meta[tip.name]
    if r["Master_ID"] in targets:
        print(
            r["Master_ID"],
            tip.name,
            "phylogroup=" + r["Phylogroup"],
            "ST=" + r["ST"],
            "serotype=" + r["Serotype"]
        )
