#!/usr/bin/env python3

from pathlib import Path
import csv
from collections import defaultdict, Counter

ROOT = Path.home() / "THESIS_WGS"

INFILE = (
    ROOT
    / "28_integron_amr_mob_master_189"
    / "integron_amr_mob_master_189.tsv"
)

OUTDIR = ROOT / "30_lineage_adjustment_audit_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

PHY_OUT = OUTDIR / "collection_by_phylogroup.tsv"
ST_OUT = OUTDIR / "collection_by_ST.tsv"
AUDIT_OUT = OUTDIR / "LINEAGE_OVERLAP_AUDIT_v1.txt"

G1 = "Bloodstream/invasive"
G0 = "Intestinal carriage"


def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)


rows = read_tsv(INFILE)

if len(rows) != 189:
    raise SystemExit(
        f"Expected 189 isolates; found {len(rows)}"
    )


# ============================================================
# Phylogroup table
# ============================================================

phy = defaultdict(Counter)

for r in rows:
    phy[r["Phylogroup"]][r["Analysis_Group"]] += 1


phy_rows = []

for pg, c in sorted(
    phy.items(),
    key=lambda x: -(x[1][G1] + x[1][G0])
):
    b = c[G1]
    i = c[G0]
    n = b + i

    phy_rows.append({
        "Phylogroup": pg,
        "Bloodstream_invasive": b,
        "Intestinal_carriage": i,
        "Total": n,
        "Both_groups_present": (
            "YES" if b > 0 and i > 0 else "NO"
        ),
        "Bloodstream_fraction": (
            f"{b/n:.3f}" if n else ""
        ),
    })


# ============================================================
# ST table
# ============================================================

sts = defaultdict(Counter)

for r in rows:
    st = (r["ST"] or "").strip()

    if not st:
        st = "Unassigned"

    sts[st][r["Analysis_Group"]] += 1


st_rows = []

for st, c in sorted(
    sts.items(),
    key=lambda x: -(x[1][G1] + x[1][G0])
):
    b = c[G1]
    i = c[G0]
    n = b + i

    st_rows.append({
        "ST": st,
        "Bloodstream_invasive": b,
        "Intestinal_carriage": i,
        "Total": n,
        "Both_groups_present": (
            "YES" if b > 0 and i > 0 else "NO"
        ),
        "Bloodstream_fraction": (
            f"{b/n:.3f}" if n else ""
        ),
    })


write_tsv(
    PHY_OUT,
    phy_rows,
    [
        "Phylogroup",
        "Bloodstream_invasive",
        "Intestinal_carriage",
        "Total",
        "Both_groups_present",
        "Bloodstream_fraction",
    ]
)

write_tsv(
    ST_OUT,
    st_rows,
    [
        "ST",
        "Bloodstream_invasive",
        "Intestinal_carriage",
        "Total",
        "Both_groups_present",
        "Bloodstream_fraction",
    ]
)


# ============================================================
# Overlap diagnostics
# ============================================================

phy_both = [
    r for r in phy_rows
    if r["Both_groups_present"] == "YES"
]

st_both = [
    r for r in st_rows
    if r["Both_groups_present"] == "YES"
]

st_ge4 = [
    r for r in st_rows
    if int(r["Total"]) >= 4
]

st_ge4_both = [
    r for r in st_ge4
    if r["Both_groups_present"] == "YES"
]


with AUDIT_OUT.open("w", encoding="utf-8") as f:

    f.write(
        "COLLECTION x LINEAGE OVERLAP AUDIT v1\n"
    )
    f.write(
        "=====================================\n\n"
    )

    f.write(f"Total isolates: {len(rows)}\n")
    f.write(
        f"Bloodstream/invasive: "
        f"{sum(r['Analysis_Group'] == G1 for r in rows)}\n"
    )
    f.write(
        f"Intestinal carriage: "
        f"{sum(r['Analysis_Group'] == G0 for r in rows)}\n"
    )

    f.write("\nPHYLOGROUP OVERLAP\n")
    f.write("-----------------\n")
    f.write(
        f"Distinct phylogroups: {len(phy_rows)}\n"
    )
    f.write(
        f"Phylogroups represented in both groups: "
        f"{len(phy_both)}/{len(phy_rows)}\n\n"
    )

    for r in phy_rows:
        f.write(
            f"{r['Phylogroup']}\t"
            f"Bloodstream={r['Bloodstream_invasive']}\t"
            f"Carriage={r['Intestinal_carriage']}\t"
            f"Total={r['Total']}\t"
            f"Both={r['Both_groups_present']}\n"
        )

    f.write("\nST OVERLAP\n")
    f.write("----------\n")
    f.write(
        f"Distinct STs: {len(st_rows)}\n"
    )
    f.write(
        f"STs represented in both collection groups: "
        f"{len(st_both)}/{len(st_rows)}\n"
    )
    f.write(
        f"STs with n>=4: {len(st_ge4)}\n"
    )
    f.write(
        f"STs with n>=4 represented in both groups: "
        f"{len(st_ge4_both)}/{len(st_ge4)}\n\n"
    )

    f.write("Major STs (n>=4)\n")
    f.write("----------------\n")

    for r in st_ge4:
        f.write(
            f"ST{r['ST']}\t"
            f"Bloodstream={r['Bloodstream_invasive']}\t"
            f"Carriage={r['Intestinal_carriage']}\t"
            f"Total={r['Total']}\t"
            f"Both={r['Both_groups_present']}\n"
        )

    f.write("\nDECISION GUIDE\n")
    f.write("--------------\n")
    f.write(
        "Phylogroup adjustment is reasonable only if adequate "
        "within-phylogroup overlap exists between collection groups.\n"
    )
    f.write(
        "ST-stratified inference becomes unstable when many STs occur "
        "in only one collection group or contain very small cell counts.\n"
    )


print("DONE")
print("Phylogroup:", PHY_OUT)
print("ST        :", ST_OUT)
print("Audit     :", AUDIT_OUT)
