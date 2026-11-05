#!/usr/bin/env python3

from pathlib import Path
import csv
import math
from statistics import median

ROOT = Path.home() / "THESIS_WGS"

INFILE = (
    ROOT
    / "28_integron_amr_mob_master_189"
    / "integron_amr_mob_master_189.tsv"
)

OUTDIR = ROOT / "31_phylogroup_sensitivity_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTFILE = OUTDIR / "within_phylogroup_sensitivity_v1.tsv"
AUDIT = OUTDIR / "PHYLOGROUP_SENSITIVITY_AUDIT_v1.txt"

G1 = "Bloodstream/invasive"
G0 = "Intestinal carriage"

# Only strata with >=5 isolates in both collection groups
TARGET_PHYLOGROUPS = ["A", "B1"]


def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")
    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
    )


def hypergeom_prob(x, row1, row2, col1, total):
    return math.exp(
        log_comb(row1, x)
        + log_comb(row2, col1 - x)
        - log_comb(total, col1)
    )


def fisher_two_sided(a, b, c, d):
    row1 = a + b
    row2 = c + d
    col1 = a + c
    total = row1 + row2

    lo = max(0, col1 - row2)
    hi = min(row1, col1)

    pobs = hypergeom_prob(a, row1, row2, col1, total)

    p = 0.0
    for x in range(lo, hi + 1):
        px = hypergeom_prob(x, row1, row2, col1, total)
        if px <= pobs + 1e-12:
            p += px

    return min(p, 1.0)


def avg_ranks(values):
    indexed = sorted(enumerate(values), key=lambda x: x[1])
    ranks = [0.0] * len(values)
    ties = []

    i = 0
    while i < len(indexed):
        j = i + 1
        while j < len(indexed) and indexed[j][1] == indexed[i][1]:
            j += 1

        rank = ((i + 1) + j) / 2.0

        for k in range(i, j):
            ranks[indexed[k][0]] = rank

        ties.append(j - i)
        i = j

    return ranks, ties


def normal_cdf(z):
    return 0.5 * (
        1 + math.erf(z / math.sqrt(2))
    )


def mann_whitney(x, y):
    n1 = len(x)
    n2 = len(y)

    vals = x + y
    ranks, ties = avg_ranks(vals)

    rx = sum(ranks[:n1])

    U = rx - n1 * (n1 + 1) / 2

    N = n1 + n2
    meanU = n1 * n2 / 2

    tie_term = sum(
        t**3 - t for t in ties if t > 1
    )

    varU = (
        n1 * n2 / 12
        * (
            (N + 1)
            - tie_term / (N * (N - 1))
        )
    )

    if varU <= 0:
        z = 0.0
        p = 1.0
    else:
        diff = U - meanU

        if diff > 0:
            diff -= 0.5
        elif diff < 0:
            diff += 0.5

        z = diff / math.sqrt(varU)
        p = 2 * (1 - normal_cdf(abs(z)))

    rbc = 2 * U / (n1 * n2) - 1

    return U, z, p, rbc


rows = read_tsv(INFILE)

if len(rows) != 189:
    raise SystemExit(
        f"Expected 189 isolates, found {len(rows)}"
    )


binary_endpoints = [
    (
        "Integron_Positive",
        "Any IntegronFinder structure"
    ),
    (
        "Has_Strict_Plasmid_Associated_Integron_ARG",
        ">=1 strict plasmid-associated complete-integron ARG"
    ),
]

burden_endpoints = [
    (
        "AMR_Hit_Count",
        "Total AMR burden"
    ),
    (
        "Plasmid_Associated_ARG_Hits",
        "Plasmid-associated ARG burden"
    ),
    (
        "Chromosome_Associated_ARG_Hits",
        "Chromosome-associated ARG burden"
    ),
    (
        "Total_Integron_Structures",
        "IntegronFinder structure burden"
    ),
    (
        "Strict_Complete_Integron_ARG_Plasmid",
        "Strict plasmid-associated complete-integron ARG burden"
    ),
]


results = []


for pg in TARGET_PHYLOGROUPS:

    sub = [
        r for r in rows
        if r["Phylogroup"] == pg
    ]

    bld = [
        r for r in sub
        if r["Analysis_Group"] == G1
    ]

    car = [
        r for r in sub
        if r["Analysis_Group"] == G0
    ]

    if len(bld) < 5 or len(car) < 5:
        raise SystemExit(
            f"Phylogroup {pg} does not meet >=5 per group rule"
        )


    # Binary endpoints
    for var, label in binary_endpoints:

        a = sum(r[var] == "YES" for r in bld)
        b = len(bld) - a

        c = sum(r[var] == "YES" for r in car)
        d = len(car) - c

        p = fisher_two_sided(a, b, c, d)

        OR = (
            (a * d) / (b * c)
            if b > 0 and c > 0
            else float("inf")
        )

        results.append({
            "Phylogroup": pg,
            "Endpoint_Type": "binary",
            "Endpoint": label,
            "Bloodstream_n": len(bld),
            "Carriage_n": len(car),
            "Bloodstream_value": f"{a}/{len(bld)} ({100*a/len(bld):.1f}%)",
            "Carriage_value": f"{c}/{len(car)} ({100*c/len(car):.1f}%)",
            "Effect_Size": f"OR={OR:.3f}",
            "P_value": f"{p:.6g}",
        })


    # Burden endpoints
    for var, label in burden_endpoints:

        x = [float(r[var]) for r in bld]
        y = [float(r[var]) for r in car]

        U, z, p, rbc = mann_whitney(x, y)

        results.append({
            "Phylogroup": pg,
            "Endpoint_Type": "burden",
            "Endpoint": label,
            "Bloodstream_n": len(x),
            "Carriage_n": len(y),
            "Bloodstream_value": f"median={median(x):.2f}",
            "Carriage_value": f"median={median(y):.2f}",
            "Effect_Size": f"RBC={rbc:.3f}",
            "P_value": f"{p:.6g}",
        })


fields = [
    "Phylogroup",
    "Endpoint_Type",
    "Endpoint",
    "Bloodstream_n",
    "Carriage_n",
    "Bloodstream_value",
    "Carriage_value",
    "Effect_Size",
    "P_value",
]

with OUTFILE.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    w.writeheader()
    w.writerows(results)


with AUDIT.open("w", encoding="utf-8") as f:

    f.write(
        "WITHIN-PHYLOGROUP COLLECTION SENSITIVITY ANALYSIS v1\n"
    )
    f.write(
        "===================================================\n\n"
    )

    for pg in TARGET_PHYLOGROUPS:

        sub = [
            r for r in rows
            if r["Phylogroup"] == pg
        ]

        b = sum(
            r["Analysis_Group"] == G1
            for r in sub
        )

        c = sum(
            r["Analysis_Group"] == G0
            for r in sub
        )

        f.write(
            f"Phylogroup {pg}: "
            f"Bloodstream={b}; Carriage={c}\n"
        )

    f.write(
        "\nOnly phylogroups with >=5 isolates in each collection "
        "group were included.\n"
    )

    f.write(
        "These analyses are sensitivity analyses and do not remove "
        "all study-level or lineage-related confounding.\n"
    )


print("DONE")
print("Results:", OUTFILE)
print("Audit  :", AUDIT)
