#!/usr/bin/env python3

from pathlib import Path
import csv
import math
from statistics import median

ROOT = Path.home() / "THESIS_WGS"

MASTER = (
    ROOT
    / "28_integron_amr_mob_master_189"
    / "integron_amr_mob_master_189.tsv"
)

MAP = (
    ROOT
    / "32_bioproject_mapping_189"
    / "experiment_to_bioproject_189.tsv"
)

OUTDIR = ROOT / "33_bioproject_pairwise_sensitivity"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT = OUTDIR / "bioproject_pairwise_sensitivity_v1.tsv"


def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def avg_ranks(values):
    s = sorted(enumerate(values), key=lambda x: x[1])

    ranks = [0.0] * len(values)
    ties = []

    i = 0

    while i < len(s):
        j = i + 1

        while j < len(s) and s[j][1] == s[i][1]:
            j += 1

        r = ((i + 1) + j) / 2

        for k in range(i, j):
            ranks[s[k][0]] = r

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
        t**3 - t
        for t in ties
        if t > 1
    )

    varU = (
        n1 * n2 / 12
        * (
            (N + 1)
            - tie_term / (N * (N - 1))
        )
    )

    if varU <= 0:
        return U, 1.0, 0.0

    diff = U - meanU

    if diff > 0:
        diff -= 0.5
    elif diff < 0:
        diff += 0.5

    z = diff / math.sqrt(varU)

    p = 2 * (
        1 - normal_cdf(abs(z))
    )

    rbc = (
        2 * U / (n1 * n2)
        - 1
    )

    return U, p, rbc


def log_comb(n, k):
    if k < 0 or k > n:
        return float("-inf")

    return (
        math.lgamma(n + 1)
        - math.lgamma(k + 1)
        - math.lgamma(n - k + 1)
    )


def hypergeom(x, r1, r2, c1, total):
    return math.exp(
        log_comb(r1, x)
        + log_comb(r2, c1 - x)
        - log_comb(total, c1)
    )


def fisher(a, b, c, d):
    r1 = a + b
    r2 = c + d
    c1 = a + c
    total = r1 + r2

    lo = max(0, c1 - r2)
    hi = min(r1, c1)

    pobs = hypergeom(
        a, r1, r2, c1, total
    )

    p = 0.0

    for x in range(lo, hi + 1):
        px = hypergeom(
            x, r1, r2, c1, total
        )

        if px <= pobs + 1e-12:
            p += px

    return min(p, 1.0)


master = read_tsv(MASTER)
mapping = read_tsv(MAP)

bp_map = {
    r["Experiment_Accession"]: r["BioProject"]
    for r in mapping
}

for r in master:
    r["BioProject"] = bp_map[
        r["Experiment_Accession"]
    ]


CARRIAGE = "PRJDB18129"

BLOODSTREAM_PROJECTS = [
    "PRJDB18396",
    "PRJNA596854",
]

burden_vars = [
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
]

results = []


for bp in BLOODSTREAM_PROJECTS:

    xrows = [
        r for r in master
        if r["BioProject"] == bp
    ]

    yrows = [
        r for r in master
        if r["BioProject"] == CARRIAGE
    ]

    # binary integron positivity
    a = sum(
        r["Integron_Positive"] == "YES"
        for r in xrows
    )

    b = len(xrows) - a

    c = sum(
        r["Integron_Positive"] == "YES"
        for r in yrows
    )

    d = len(yrows) - c

    p = fisher(a, b, c, d)

    OR = (
        (a * d) / (b * c)
        if b > 0 and c > 0
        else float("inf")
    )

    results.append({
        "Bloodstream_BioProject": bp,
        "Comparator_BioProject": CARRIAGE,
        "Endpoint": "Integron positivity",
        "Endpoint_Type": "binary",
        "Bloodstream_Value":
            f"{a}/{len(xrows)} ({100*a/len(xrows):.1f}%)",
        "Carriage_Value":
            f"{c}/{len(yrows)} ({100*c/len(yrows):.1f}%)",
        "Effect_Size": f"OR={OR:.3f}",
        "P_value": f"{p:.6g}",
    })


    for var, label in burden_vars:

        x = [
            float(r[var])
            for r in xrows
        ]

        y = [
            float(r[var])
            for r in yrows
        ]

        U, p, rbc = mann_whitney(x, y)

        results.append({
            "Bloodstream_BioProject": bp,
            "Comparator_BioProject": CARRIAGE,
            "Endpoint": label,
            "Endpoint_Type": "burden",
            "Bloodstream_Value":
                f"median={median(x):.2f}",
            "Carriage_Value":
                f"median={median(y):.2f}",
            "Effect_Size":
                f"RBC={rbc:.3f}",
            "P_value":
                f"{p:.6g}",
        })


fields = [
    "Bloodstream_BioProject",
    "Comparator_BioProject",
    "Endpoint",
    "Endpoint_Type",
    "Bloodstream_Value",
    "Carriage_Value",
    "Effect_Size",
    "P_value",
]

with OUT.open(
    "w",
    encoding="utf-8",
    newline=""
) as f:

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )

    w.writeheader()
    w.writerows(results)


print("DONE")
print(OUT)
