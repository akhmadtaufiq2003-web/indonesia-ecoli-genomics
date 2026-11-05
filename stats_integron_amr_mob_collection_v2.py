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

OUTDIR = ROOT / "29_integron_amr_mob_stats_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

BINARY_OUT = OUTDIR / "collection_binary_comparisons_v2.tsv"
COUNT_OUT = OUTDIR / "collection_burden_comparisons_v2.tsv"
AUDIT_OUT = OUTDIR / "COLLECTION_STATS_AUDIT_v2.txt"

GROUP1 = "Bloodstream/invasive"
GROUP0 = "Intestinal carriage"


# ============================================================
# IO
# ============================================================

def read_tsv(path):
    with path.open(
        "r",
        encoding="utf-8",
        errors="replace",
        newline=""
    ) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields):
    with path.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


df = read_tsv(INFILE)

if len(df) != 189:
    raise SystemExit(
        f"Expected 189 isolates; found {len(df)}"
    )

groups = sorted(set(r["Analysis_Group"] for r in df))

if groups != sorted([GROUP1, GROUP0]):
    raise SystemExit(
        f"Unexpected groups: {groups}"
    )


# ============================================================
# Helpers
# ============================================================

def bh_adjust(pvalues):
    n = len(pvalues)

    order = sorted(
        range(n),
        key=lambda i: pvalues[i]
    )

    adjusted = [1.0] * n

    running = 1.0

    for pos in range(n - 1, -1, -1):
        i = order[pos]
        rank = pos + 1

        q = pvalues[i] * n / rank
        running = min(running, q)

        adjusted[i] = min(running, 1.0)

    return adjusted


def quantile_type7(values, p):
    vals = sorted(values)
    n = len(vals)

    if n == 0:
        return float("nan")

    if n == 1:
        return float(vals[0])

    h = (n - 1) * p
    lo = int(math.floor(h))
    hi = int(math.ceil(h))

    if lo == hi:
        return float(vals[lo])

    frac = h - lo

    return (
        vals[lo]
        + frac * (vals[hi] - vals[lo])
    )


# ============================================================
# Fisher exact test
# ============================================================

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


def fisher_exact_two_sided(a, b, c, d):
    row1 = a + b
    row2 = c + d

    col1 = a + c
    total = row1 + row2

    low = max(0, col1 - row2)
    high = min(row1, col1)

    p_obs = hypergeom_prob(
        a,
        row1,
        row2,
        col1,
        total
    )

    p = 0.0

    # Conventional two-sided Fisher:
    # sum tables with probability <= observed probability
    eps = 1e-12

    for x in range(low, high + 1):
        px = hypergeom_prob(
            x,
            row1,
            row2,
            col1,
            total
        )

        if px <= p_obs + eps:
            p += px

    return min(p, 1.0)


# ============================================================
# OR / RR
# ============================================================

def odds_ratio_ci(a, b, c, d):
    aa, bb, cc, dd = map(float, [a, b, c, d])

    if 0 in (aa, bb, cc, dd):
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5

    OR = (aa * dd) / (bb * cc)

    se = math.sqrt(
        1 / aa
        + 1 / bb
        + 1 / cc
        + 1 / dd
    )

    low = math.exp(
        math.log(OR) - 1.96 * se
    )

    high = math.exp(
        math.log(OR) + 1.96 * se
    )

    return OR, low, high


def risk_ratio_ci(a, b, c, d):
    aa, bb, cc, dd = map(float, [a, b, c, d])

    if aa == 0 or cc == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5

    n1 = aa + bb
    n0 = cc + dd

    risk1 = aa / n1
    risk0 = cc / n0

    RR = risk1 / risk0

    se = math.sqrt(
        (1 / aa) - (1 / n1)
        + (1 / cc) - (1 / n0)
    )

    low = math.exp(
        math.log(RR) - 1.96 * se
    )

    high = math.exp(
        math.log(RR) + 1.96 * se
    )

    return RR, low, high


# ============================================================
# Mann-Whitney U with tie correction
# ============================================================

def average_ranks(values):
    indexed = sorted(
        enumerate(values),
        key=lambda x: x[1]
    )

    ranks = [0.0] * len(values)
    tie_sizes = []

    i = 0

    while i < len(indexed):
        j = i + 1

        while (
            j < len(indexed)
            and indexed[j][1] == indexed[i][1]
        ):
            j += 1

        # ranks are 1-based
        avg_rank = (
            (i + 1) + j
        ) / 2.0

        for k in range(i, j):
            original_index = indexed[k][0]
            ranks[original_index] = avg_rank

        tie_sizes.append(j - i)
        i = j

    return ranks, tie_sizes


def normal_cdf(z):
    return 0.5 * (
        1.0 + math.erf(
            z / math.sqrt(2.0)
        )
    )


def mann_whitney(x, y):
    n1 = len(x)
    n2 = len(y)

    combined = list(x) + list(y)

    ranks, tie_sizes = average_ranks(
        combined
    )

    rank_sum_x = sum(
        ranks[:n1]
    )

    U1 = (
        rank_sum_x
        - n1 * (n1 + 1) / 2
    )

    U2 = n1 * n2 - U1

    mean_U = n1 * n2 / 2

    N = n1 + n2

    tie_term = sum(
        t**3 - t
        for t in tie_sizes
        if t > 1
    )

    if N <= 1:
        raise ValueError("Insufficient sample size")

    variance = (
        n1 * n2 / 12
        * (
            (N + 1)
            - tie_term / (N * (N - 1))
        )
    )

    if variance <= 0:
        p = 1.0
        z = 0.0

    else:
        sd = math.sqrt(variance)

        # continuity correction
        diff = U1 - mean_U

        if diff > 0:
            corrected = diff - 0.5
        elif diff < 0:
            corrected = diff + 0.5
        else:
            corrected = 0.0

        z = corrected / sd

        p = 2 * (
            1 - normal_cdf(abs(z))
        )

        p = min(max(p, 0.0), 1.0)

    rank_biserial = (
        2 * U1 / (n1 * n2)
        - 1
    )

    return U1, z, p, rank_biserial


# ============================================================
# Binary endpoints
# ============================================================

binary_vars = [
    (
        "Integron_Positive",
        "Any IntegronFinder structure"
    ),
    (
        "Has_Complete_Integron",
        "Complete integron"
    ),
    (
        "Has_Strict_Complete_Integron_ARG",
        ">=1 strict complete-integron ARG"
    ),
    (
        "Has_Strict_Plasmid_Associated_Integron_ARG",
        ">=1 strict plasmid-associated complete-integron ARG"
    ),
    (
        "Has_Strict_Chromosome_Associated_Integron_ARG",
        ">=1 strict chromosome-associated complete-integron ARG"
    ),
]

binary_results = []

for var, label in binary_vars:

    g1 = [
        r for r in df
        if r["Analysis_Group"] == GROUP1
    ]

    g0 = [
        r for r in df
        if r["Analysis_Group"] == GROUP0
    ]

    a = sum(
        r[var] == "YES"
        for r in g1
    )

    b = len(g1) - a

    c = sum(
        r[var] == "YES"
        for r in g0
    )

    d = len(g0) - c

    p = fisher_exact_two_sided(
        a, b, c, d
    )

    OR, OR_low, OR_high = odds_ratio_ci(
        a, b, c, d
    )

    RR, RR_low, RR_high = risk_ratio_ci(
        a, b, c, d
    )

    binary_results.append({
        "Endpoint": label,
        "Variable": var,

        "Bloodstream_positive_n": a,
        "Bloodstream_total_n": a + b,
        "Bloodstream_pct": f"{100*a/(a+b):.2f}",

        "Carriage_positive_n": c,
        "Carriage_total_n": c + d,
        "Carriage_pct": f"{100*c/(c+d):.2f}",

        "Odds_Ratio": f"{OR:.6g}",
        "OR_95CI_low": f"{OR_low:.6g}",
        "OR_95CI_high": f"{OR_high:.6g}",

        "Risk_Ratio": f"{RR:.6g}",
        "RR_95CI_low": f"{RR_low:.6g}",
        "RR_95CI_high": f"{RR_high:.6g}",

        "Fisher_p": p,
    })


binary_q = bh_adjust([
    r["Fisher_p"]
    for r in binary_results
])

for r, q in zip(
    binary_results,
    binary_q
):
    r["BH_FDR_q"] = q


# ============================================================
# Burden endpoints
# ============================================================

count_vars = [
    (
        "AMR_Hit_Count",
        "Total AMR hit burden"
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
        "Total IntegronFinder structure burden"
    ),
    (
        "Complete_Integron_Count",
        "Complete integron burden"
    ),
    (
        "Strict_Complete_Integron_ARG_Hits",
        "Strict complete-integron ARG burden"
    ),
    (
        "Strict_Complete_Integron_ARG_Plasmid",
        "Strict plasmid-associated complete-integron ARG burden"
    ),
    (
        "CALIN_Inside_ARG_Hits",
        "CALIN-associated ARG burden"
    ),
]

count_results = []

for var, label in count_vars:

    x = [
        float(r[var])
        for r in df
        if r["Analysis_Group"] == GROUP1
    ]

    y = [
        float(r[var])
        for r in df
        if r["Analysis_Group"] == GROUP0
    ]

    U, z, p, rbc = mann_whitney(
        x,
        y
    )

    count_results.append({
        "Endpoint": label,
        "Variable": var,

        "Bloodstream_n": len(x),
        "Bloodstream_median": f"{median(x):.3f}",
        "Bloodstream_Q1": f"{quantile_type7(x, 0.25):.3f}",
        "Bloodstream_Q3": f"{quantile_type7(x, 0.75):.3f}",

        "Carriage_n": len(y),
        "Carriage_median": f"{median(y):.3f}",
        "Carriage_Q1": f"{quantile_type7(y, 0.25):.3f}",
        "Carriage_Q3": f"{quantile_type7(y, 0.75):.3f}",

        "Mann_Whitney_U": f"{U:.3f}",
        "Z_tie_corrected": f"{z:.6g}",
        "Rank_Biserial_Correlation": f"{rbc:.6g}",
        "Mann_Whitney_p": p,
    })


count_q = bh_adjust([
    r["Mann_Whitney_p"]
    for r in count_results
])

for r, q in zip(
    count_results,
    count_q
):
    r["BH_FDR_q"] = q


# ============================================================
# Formatting
# ============================================================

for r in binary_results:
    r["Fisher_p"] = f"{r['Fisher_p']:.6g}"
    r["BH_FDR_q"] = f"{r['BH_FDR_q']:.6g}"

for r in count_results:
    r["Mann_Whitney_p"] = f"{r['Mann_Whitney_p']:.6g}"
    r["BH_FDR_q"] = f"{r['BH_FDR_q']:.6g}"


# ============================================================
# Output
# ============================================================

write_tsv(
    BINARY_OUT,
    binary_results,
    list(binary_results[0].keys())
)

write_tsv(
    COUNT_OUT,
    count_results,
    list(count_results[0].keys())
)


with AUDIT_OUT.open(
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "COLLECTION-LEVEL INTEGRON/AMR/MOB STATISTICS AUDIT v2\n"
    )
    f.write(
        "====================================================\n\n"
    )

    f.write(
        f"Input isolates: {len(df)}\n"
    )

    f.write(
        f"Bloodstream/invasive: "
        f"{sum(r['Analysis_Group'] == GROUP1 for r in df)}\n"
    )

    f.write(
        f"Intestinal carriage: "
        f"{sum(r['Analysis_Group'] == GROUP0 for r in df)}\n"
    )

    f.write(
        f"\nBinary endpoints tested: "
        f"{len(binary_results)}\n"
    )

    f.write(
        f"Burden endpoints tested: "
        f"{len(count_results)}\n"
    )

    f.write(
        "\nSTATISTICAL METHODS\n"
        "-------------------\n"
    )

    f.write(
        "Binary outcomes: two-sided Fisher exact test; "
        "OR and RR with approximate 95% confidence intervals.\n"
    )

    f.write(
        "Count outcomes: two-sided Mann-Whitney U test using "
        "normal approximation with continuity and tie correction; "
        "rank-biserial correlation reported as effect size.\n"
    )

    f.write(
        "Multiple testing: Benjamini-Hochberg FDR correction "
        "performed separately for binary and burden endpoint families.\n"
    )

    f.write(
        "\nIMPORTANT INTERPRETATION\n"
        "------------------------\n"
    )

    f.write(
        "These are unadjusted exploratory comparisons between collection groups.\n"
    )

    f.write(
        "Analysis_Group may be confounded by lineage, BioProject, "
        "sampling period, geography, and other study-level factors.\n"
    )

    f.write(
        "Statistical significance must not be interpreted as evidence "
        "that bloodstream origin causes higher integron or "
        "plasmid-associated ARG burden.\n"
    )


print("DONE")
print("Binary :", BINARY_OUT)
print("Burden :", COUNT_OUT)
print("Audit  :", AUDIT_OUT)
