#!/usr/bin/env python3

from pathlib import Path
import csv
from collections import defaultdict, Counter
from statistics import median

ROOT = Path.home() / "THESIS_WGS"

META = ROOT / "00_metadata" / "tree_annotation_189.tsv"

INT_SUM = (
    ROOT
    / "25_integronfinder_189"
    / "consolidated"
    / "integron_isolate_summary_189.tsv"
)

AIM_SUM = (
    ROOT
    / "27_amr_integron_mob_189"
    / "amr_integron_mob_isolate_summary_189.tsv"
)

AIM_HITS = (
    ROOT
    / "27_amr_integron_mob_189"
    / "amr_integron_mob_context_189.tsv"
)

OUTDIR = ROOT / "28_integron_amr_mob_master_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

MASTER_OUT = OUTDIR / "integron_amr_mob_master_189.tsv"
GROUP_OUT = OUTDIR / "integron_amr_mob_by_collection.tsv"
AUDIT_OUT = OUTDIR / "INTEGRON_AMR_MOB_MASTER_AUDIT_v1.txt"


def read_tsv(path):
    with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)


def as_int(x):
    try:
        return int(float(x))
    except Exception:
        return 0


def pct(n, d):
    return (100.0 * n / d) if d else 0.0


def q1_q3(values):
    vals = sorted(values)

    if not vals:
        return "", ""

    n = len(vals)

    def interp(p):
        if n == 1:
            return float(vals[0])

        pos = (n - 1) * p
        lo = int(pos)
        hi = min(lo + 1, n - 1)
        frac = pos - lo

        return vals[lo] + frac * (vals[hi] - vals[lo])

    return interp(0.25), interp(0.75)


for p in [META, INT_SUM, AIM_SUM, AIM_HITS]:
    if not p.exists():
        raise SystemExit(f"Missing required file: {p}")


meta = read_tsv(META)
int_sum = read_tsv(INT_SUM)
aim_sum = read_tsv(AIM_SUM)
aim_hits = read_tsv(AIM_HITS)


if len(meta) != 189:
    raise SystemExit(f"Expected 189 metadata rows; found {len(meta)}")

if len(int_sum) != 189:
    raise SystemExit(f"Expected 189 integron summary rows; found {len(int_sum)}")

if len(aim_sum) != 189:
    raise SystemExit(f"Expected 189 ARG-integron-MOB summary rows; found {len(aim_sum)}")

if len(aim_hits) != 2042:
    raise SystemExit(f"Expected 2042 AMR context rows; found {len(aim_hits)}")


meta_idx = {
    r["Experiment_Accession"]: r
    for r in meta
}

int_idx = {
    r["Experiment_Accession"]: r
    for r in int_sum
}

aim_idx = {
    r["Experiment_Accession"]: r
    for r in aim_sum
}


# ------------------------------------------------------------
# Derive total plasmid/chromosome ARG burden per isolate
# ------------------------------------------------------------

mob_burden = defaultdict(lambda: {
    "total": 0,
    "plasmid": 0,
    "chromosome": 0,
    "other": 0,
    "plasmid_genes": set(),
    "chromosome_genes": set(),
})

for r in aim_hits:
    acc = r["Experiment_Accession"]
    loc = (r.get("MOB_Location_Prediction") or "").strip()
    gene = (r.get("Element_symbol") or "").strip()

    b = mob_burden[acc]
    b["total"] += 1

    if loc == "predicted_plasmid_associated":
        b["plasmid"] += 1
        if gene:
            b["plasmid_genes"].add(gene)

    elif loc == "predicted_chromosome_associated":
        b["chromosome"] += 1
        if gene:
            b["chromosome_genes"].add(gene)

    else:
        b["other"] += 1


# ------------------------------------------------------------
# Build one-row-per-isolate master table
# ------------------------------------------------------------

master = []

missing_meta = []
missing_integron = []
missing_aim = []

for acc in sorted(meta_idx):

    m = meta_idx.get(acc)
    i = int_idx.get(acc)
    a = aim_idx.get(acc)

    if m is None:
        missing_meta.append(acc)
        continue

    if i is None:
        missing_integron.append(acc)
        continue

    if a is None:
        missing_aim.append(acc)
        continue

    b = mob_burden[acc]

    complete_n = as_int(i.get("Complete_Count"))
    calin_n = as_int(i.get("CALIN_Count"))
    in0_n = as_int(i.get("In0_Count"))

    strict_n = as_int(a.get("Strict_Complete_Integron_ARG_Hits"))
    strict_plasmid = as_int(a.get("Strict_Complete_Integron_ARG_Plasmid"))
    strict_chr = as_int(a.get("Strict_Complete_Integron_ARG_Chromosome"))

    master.append({
        "Master_ID": m.get("Master_ID", ""),
        "Experiment_Accession": acc,
        "Analysis_Group": m.get("Analysis_Group", ""),
        "Phylogroup": m.get("Phylogroup", ""),
        "ST": m.get("ST", ""),
        "Serotype": m.get("Serotype", ""),

        "Integron_Positive": i.get("Integron_Positive", ""),
        "CALIN_Count": calin_n,
        "Complete_Integron_Count": complete_n,
        "In0_Count": in0_n,
        "Total_Integron_Structures": as_int(i.get("Total_Structures")),

        "AMR_Hit_Count": b["total"],
        "Plasmid_Associated_ARG_Hits": b["plasmid"],
        "Chromosome_Associated_ARG_Hits": b["chromosome"],
        "Other_Unclassified_ARG_Hits": b["other"],
        "Distinct_Plasmid_Associated_ARGs": len(b["plasmid_genes"]),
        "Distinct_Chromosome_Associated_ARGs": len(b["chromosome_genes"]),

        "Strict_Complete_Integron_ARG_Hits": strict_n,
        "Strict_Complete_Integron_ARG_Plasmid": strict_plasmid,
        "Strict_Complete_Integron_ARG_Chromosome": strict_chr,

        "CALIN_Inside_ARG_Hits": as_int(a.get("CALIN_Inside_ARG_Hits")),
        "Boundary_Overlap_ARG_Hits": as_int(a.get("Boundary_Overlap_ARG_Hits")),

        "Has_Complete_Integron": "YES" if complete_n > 0 else "NO",
        "Has_Strict_Complete_Integron_ARG": "YES" if strict_n > 0 else "NO",
        "Has_Strict_Plasmid_Associated_Integron_ARG": (
            "YES" if strict_plasmid > 0 else "NO"
        ),
        "Has_Strict_Chromosome_Associated_Integron_ARG": (
            "YES" if strict_chr > 0 else "NO"
        ),
    })


# ------------------------------------------------------------
# Group summary
# ------------------------------------------------------------

by_group = defaultdict(list)

for r in master:
    by_group[r["Analysis_Group"]].append(r)

group_rows = []

for group, rows in sorted(by_group.items()):

    n = len(rows)

    integron_pos = sum(
        r["Integron_Positive"] == "YES"
        for r in rows
    )

    complete_pos = sum(
        r["Has_Complete_Integron"] == "YES"
        for r in rows
    )

    strict_pos = sum(
        r["Has_Strict_Complete_Integron_ARG"] == "YES"
        for r in rows
    )

    strict_plasmid_pos = sum(
        r["Has_Strict_Plasmid_Associated_Integron_ARG"] == "YES"
        for r in rows
    )

    plasmid_burden = [
        r["Plasmid_Associated_ARG_Hits"]
        for r in rows
    ]

    strict_burden = [
        r["Strict_Complete_Integron_ARG_Hits"]
        for r in rows
    ]

    strict_plasmid_burden = [
        r["Strict_Complete_Integron_ARG_Plasmid"]
        for r in rows
    ]

    p_q1, p_q3 = q1_q3(plasmid_burden)
    s_q1, s_q3 = q1_q3(strict_burden)
    sp_q1, sp_q3 = q1_q3(strict_plasmid_burden)

    group_rows.append({
        "Analysis_Group": group,
        "N": n,

        "Integron_Positive_n": integron_pos,
        "Integron_Positive_pct": f"{pct(integron_pos, n):.1f}",

        "Complete_Integron_Positive_n": complete_pos,
        "Complete_Integron_Positive_pct": f"{pct(complete_pos, n):.1f}",

        "Strict_Complete_Integron_ARG_Positive_n": strict_pos,
        "Strict_Complete_Integron_ARG_Positive_pct": f"{pct(strict_pos, n):.1f}",

        "Strict_Plasmid_Integron_ARG_Positive_n": strict_plasmid_pos,
        "Strict_Plasmid_Integron_ARG_Positive_pct": (
            f"{pct(strict_plasmid_pos, n):.1f}"
        ),

        "Median_Plasmid_ARG_Hits": f"{median(plasmid_burden):.2f}",
        "IQR_Plasmid_ARG_Hits": f"{p_q1:.2f}-{p_q3:.2f}",

        "Median_Strict_Integron_ARG_Hits": f"{median(strict_burden):.2f}",
        "IQR_Strict_Integron_ARG_Hits": f"{s_q1:.2f}-{s_q3:.2f}",

        "Median_Strict_Plasmid_Integron_ARG_Hits": (
            f"{median(strict_plasmid_burden):.2f}"
        ),
        "IQR_Strict_Plasmid_Integron_ARG_Hits": (
            f"{sp_q1:.2f}-{sp_q3:.2f}"
        ),
    })


# ------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------

master_fields = [
    "Master_ID",
    "Experiment_Accession",
    "Analysis_Group",
    "Phylogroup",
    "ST",
    "Serotype",

    "Integron_Positive",
    "CALIN_Count",
    "Complete_Integron_Count",
    "In0_Count",
    "Total_Integron_Structures",

    "AMR_Hit_Count",
    "Plasmid_Associated_ARG_Hits",
    "Chromosome_Associated_ARG_Hits",
    "Other_Unclassified_ARG_Hits",
    "Distinct_Plasmid_Associated_ARGs",
    "Distinct_Chromosome_Associated_ARGs",

    "Strict_Complete_Integron_ARG_Hits",
    "Strict_Complete_Integron_ARG_Plasmid",
    "Strict_Complete_Integron_ARG_Chromosome",

    "CALIN_Inside_ARG_Hits",
    "Boundary_Overlap_ARG_Hits",

    "Has_Complete_Integron",
    "Has_Strict_Complete_Integron_ARG",
    "Has_Strict_Plasmid_Associated_Integron_ARG",
    "Has_Strict_Chromosome_Associated_Integron_ARG",
]

group_fields = list(group_rows[0].keys())

write_tsv(MASTER_OUT, master, master_fields)
write_tsv(GROUP_OUT, group_rows, group_fields)


# ------------------------------------------------------------
# Audit
# ------------------------------------------------------------

analysis_groups = Counter(
    r["Analysis_Group"]
    for r in master
)

phylogroups = Counter(
    r["Phylogroup"]
    for r in master
)

strict_hits_total = sum(
    r["Strict_Complete_Integron_ARG_Hits"]
    for r in master
)

strict_plasmid_total = sum(
    r["Strict_Complete_Integron_ARG_Plasmid"]
    for r in master
)

strict_chr_total = sum(
    r["Strict_Complete_Integron_ARG_Chromosome"]
    for r in master
)

with AUDIT_OUT.open("w", encoding="utf-8") as f:

    f.write("INTEGRON-AMR-MOB MASTER TABLE AUDIT v1\n")
    f.write("=====================================\n\n")

    f.write(f"Metadata rows: {len(meta)}\n")
    f.write(f"Integron summary rows: {len(int_sum)}\n")
    f.write(f"ARG-integron-MOB summary rows: {len(aim_sum)}\n")
    f.write(f"AMR context rows: {len(aim_hits)}\n")
    f.write(f"Final master rows: {len(master)}\n\n")

    f.write(f"Missing metadata joins: {len(missing_meta)}\n")
    f.write(f"Missing IntegronFinder joins: {len(missing_integron)}\n")
    f.write(f"Missing ARG-integron-MOB joins: {len(missing_aim)}\n\n")

    f.write("Analysis groups\n")
    f.write("---------------\n")
    for k, v in analysis_groups.items():
        f.write(f"{k}\t{v}\n")

    f.write("\nPhylogroups\n")
    f.write("-----------\n")
    for k, v in phylogroups.most_common():
        f.write(f"{k}\t{v}\n")

    f.write("\nCross-check totals\n")
    f.write("------------------\n")
    f.write(
        f"Total AMR hits: "
        f"{sum(r['AMR_Hit_Count'] for r in master)}\n"
    )
    f.write(
        f"Total plasmid-associated ARG hits: "
        f"{sum(r['Plasmid_Associated_ARG_Hits'] for r in master)}\n"
    )
    f.write(
        f"Total chromosome-associated ARG hits: "
        f"{sum(r['Chromosome_Associated_ARG_Hits'] for r in master)}\n"
    )
    f.write(
        f"Total strict complete-integron ARG hits: "
        f"{strict_hits_total}\n"
    )
    f.write(
        f"Strict plasmid-associated complete-integron ARG hits: "
        f"{strict_plasmid_total}\n"
    )
    f.write(
        f"Strict chromosome-associated complete-integron ARG hits: "
        f"{strict_chr_total}\n"
    )

    f.write("\nExpected benchmark totals\n")
    f.write("-------------------------\n")
    f.write("AMR hits expected: 2042\n")
    f.write("Plasmid-associated expected: 1050\n")
    f.write("Chromosome-associated expected: 992\n")
    f.write("Strict complete-integron expected: 116\n")
    f.write("Strict plasmid-associated expected: 108\n")
    f.write("Strict chromosome-associated expected: 8\n")


print("DONE")
print("Master :", MASTER_OUT)
print("Groups :", GROUP_OUT)
print("Audit  :", AUDIT_OUT)
