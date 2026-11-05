#!/usr/bin/env python3

from pathlib import Path
import math

import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

ROOT = Path.home() / "THESIS_WGS"

INFILE = (
    ROOT
    / "28_integron_amr_mob_master_189"
    / "integron_amr_mob_master_189.tsv"
)

OUTDIR = ROOT / "29_integron_amr_mob_stats_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

BINARY_OUT = OUTDIR / "collection_binary_comparisons_v1.tsv"
COUNT_OUT = OUTDIR / "collection_burden_comparisons_v1.tsv"
AUDIT_OUT = OUTDIR / "COLLECTION_STATS_AUDIT_v1.txt"


df = pd.read_csv(INFILE, sep="\t", dtype=str)

if len(df) != 189:
    raise SystemExit(f"Expected 189 isolates; found {len(df)}")

GROUP1 = "Bloodstream/invasive"
GROUP0 = "Intestinal carriage"

if set(df["Analysis_Group"]) != {GROUP1, GROUP0}:
    raise SystemExit(
        f"Unexpected Analysis_Group values: {sorted(df['Analysis_Group'].unique())}"
    )


def bh_adjust(pvalues):
    """
    Benjamini-Hochberg FDR correction.
    """
    n = len(pvalues)

    order = sorted(range(n), key=lambda i: pvalues[i])
    adjusted = [None] * n

    running = 1.0

    for rank_index in range(n - 1, -1, -1):
        i = order[rank_index]
        rank = rank_index + 1

        value = pvalues[i] * n / rank
        running = min(running, value)

        adjusted[i] = min(running, 1.0)

    return adjusted


def safe_div(a, b):
    return a / b if b else float("nan")


def odds_ratio_ci(a, b, c, d):
    """
    Wald 95% CI for odds ratio.
    Continuity correction only if a zero cell occurs.
    """

    if 0 in (a, b, c, d):
        a += 0.5
        b += 0.5
        c += 0.5
        d += 0.5

    OR = (a * d) / (b * c)

    se = math.sqrt(
        1/a + 1/b + 1/c + 1/d
    )

    low = math.exp(math.log(OR) - 1.96 * se)
    high = math.exp(math.log(OR) + 1.96 * se)

    return OR, low, high


def risk_ratio_ci(a, b, c, d):
    """
    Approximate log-scale 95% CI for risk ratio.
    """

    if a == 0 or c == 0:
        a += 0.5
        b += 0.5
        c += 0.5
        d += 0.5

    n1 = a + b
    n0 = c + d

    p1 = a / n1
    p0 = c / n0

    RR = p1 / p0

    se = math.sqrt(
        (1/a) - (1/n1)
        + (1/c) - (1/n0)
    )

    low = math.exp(math.log(RR) - 1.96 * se)
    high = math.exp(math.log(RR) + 1.96 * se)

    return RR, low, high


# ============================================================
# BINARY ENDPOINTS
# ============================================================

binary_vars = {
    "Integron_Positive":
        "Any IntegronFinder structure",

    "Has_Complete_Integron":
        "Complete integron",

    "Has_Strict_Complete_Integron_ARG":
        ">=1 strict complete-integron ARG",

    "Has_Strict_Plasmid_Associated_Integron_ARG":
        ">=1 strict plasmid-associated complete-integron ARG",

    "Has_Strict_Chromosome_Associated_Integron_ARG":
        ">=1 strict chromosome-associated complete-integron ARG",
}


binary_results = []

for var, label in binary_vars.items():

    g1 = df[df["Analysis_Group"] == GROUP1][var]
    g0 = df[df["Analysis_Group"] == GROUP0][var]

    a = (g1 == "YES").sum()
    b = (g1 != "YES").sum()

    c = (g0 == "YES").sum()
    d = (g0 != "YES").sum()

    OR_fisher, p = fisher_exact(
        [[a, b], [c, d]],
        alternative="two-sided"
    )

    OR, OR_low, OR_high = odds_ratio_ci(a, b, c, d)
    RR, RR_low, RR_high = risk_ratio_ci(a, b, c, d)

    binary_results.append({
        "Endpoint": label,
        "Variable": var,

        "Bloodstream_positive_n": a,
        "Bloodstream_total_n": a + b,
        "Bloodstream_pct": 100 * a / (a + b),

        "Carriage_positive_n": c,
        "Carriage_total_n": c + d,
        "Carriage_pct": 100 * c / (c + d),

        "Odds_Ratio": OR,
        "OR_95CI_low": OR_low,
        "OR_95CI_high": OR_high,

        "Risk_Ratio": RR,
        "RR_95CI_low": RR_low,
        "RR_95CI_high": RR_high,

        "Fisher_p": p,
    })


binary_p = [r["Fisher_p"] for r in binary_results]
binary_adj = bh_adjust(binary_p)

for r, q in zip(binary_results, binary_adj):
    r["BH_FDR_q"] = q


# ============================================================
# COUNT / BURDEN ENDPOINTS
# ============================================================

count_vars = {
    "AMR_Hit_Count":
        "Total AMR hit burden",

    "Plasmid_Associated_ARG_Hits":
        "Plasmid-associated ARG burden",

    "Chromosome_Associated_ARG_Hits":
        "Chromosome-associated ARG burden",

    "Total_Integron_Structures":
        "Total IntegronFinder structure burden",

    "Complete_Integron_Count":
        "Complete integron burden",

    "Strict_Complete_Integron_ARG_Hits":
        "Strict complete-integron ARG burden",

    "Strict_Complete_Integron_ARG_Plasmid":
        "Strict plasmid-associated complete-integron ARG burden",

    "CALIN_Inside_ARG_Hits":
        "CALIN-associated ARG burden",
}


count_results = []

for var, label in count_vars.items():

    x = pd.to_numeric(
        df.loc[df["Analysis_Group"] == GROUP1, var],
        errors="raise"
    ).to_numpy()

    y = pd.to_numeric(
        df.loc[df["Analysis_Group"] == GROUP0, var],
        errors="raise"
    ).to_numpy()

    U, p = mannwhitneyu(
        x,
        y,
        alternative="two-sided",
        method="auto"
    )

    # Positive value = higher ranks in bloodstream group
    rank_biserial = (
        2 * U / (len(x) * len(y))
        - 1
    )

    q1_x = pd.Series(x).quantile(0.25)
    q3_x = pd.Series(x).quantile(0.75)

    q1_y = pd.Series(y).quantile(0.25)
    q3_y = pd.Series(y).quantile(0.75)

    count_results.append({
        "Endpoint": label,
        "Variable": var,

        "Bloodstream_n": len(x),
        "Bloodstream_median": float(pd.Series(x).median()),
        "Bloodstream_Q1": float(q1_x),
        "Bloodstream_Q3": float(q3_x),

        "Carriage_n": len(y),
        "Carriage_median": float(pd.Series(y).median()),
        "Carriage_Q1": float(q1_y),
        "Carriage_Q3": float(q3_y),

        "Mann_Whitney_U": float(U),
        "Rank_Biserial_Correlation": float(rank_biserial),
        "Mann_Whitney_p": float(p),
    })


count_p = [r["Mann_Whitney_p"] for r in count_results]
count_adj = bh_adjust(count_p)

for r, q in zip(count_results, count_adj):
    r["BH_FDR_q"] = q


# ============================================================
# OUTPUT
# ============================================================

binary_df = pd.DataFrame(binary_results)
count_df = pd.DataFrame(count_results)

binary_df.to_csv(
    BINARY_OUT,
    sep="\t",
    index=False,
    float_format="%.6g"
)

count_df.to_csv(
    COUNT_OUT,
    sep="\t",
    index=False,
    float_format="%.6g"
)


with AUDIT_OUT.open("w", encoding="utf-8") as f:

    f.write("COLLECTION-LEVEL INTEGRON/AMR/MOB STATISTICS AUDIT v1\n")
    f.write("====================================================\n\n")

    f.write(f"Input isolates: {len(df)}\n")
    f.write(
        f"Bloodstream/invasive: "
        f"{(df['Analysis_Group'] == GROUP1).sum()}\n"
    )
    f.write(
        f"Intestinal carriage: "
        f"{(df['Analysis_Group'] == GROUP0).sum()}\n"
    )

    f.write(
        f"\nBinary endpoints tested: "
        f"{len(binary_results)}\n"
    )

    f.write(
        f"Count/burden endpoints tested: "
        f"{len(count_results)}\n"
    )

    f.write("\nIMPORTANT INTERPRETATION\n")
    f.write("------------------------\n")
    f.write(
        "These are unadjusted exploratory comparisons between "
        "collection groups.\n"
    )
    f.write(
        "Analysis_Group is potentially confounded by lineage, "
        "BioProject, sampling period, geography, and other study-level "
        "factors.\n"
    )
    f.write(
        "Statistical significance must therefore not be interpreted "
        "as evidence that bloodstream origin causes higher integron "
        "or plasmid-associated ARG burden.\n"
    )
    f.write(
        "Adjusted and lineage-aware analyses should be considered "
        "before etiologic interpretation.\n"
    )


print("DONE")
print("Binary :", BINARY_OUT)
print("Burden :", COUNT_OUT)
print("Audit  :", AUDIT_OUT)
