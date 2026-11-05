#!/usr/bin/env python3

from pathlib import Path
import csv

ROOT = Path.home() / "THESIS_WGS"

POOLED_BIN = (
    ROOT
    / "29_integron_amr_mob_stats_189"
    / "collection_binary_comparisons_v2.tsv"
)

POOLED_BURDEN = (
    ROOT
    / "29_integron_amr_mob_stats_189"
    / "collection_burden_comparisons_v2.tsv"
)

PROJECT = (
    ROOT
    / "33_bioproject_pairwise_sensitivity"
    / "bioproject_pairwise_sensitivity_v1.tsv"
)

PHYLO = (
    ROOT
    / "31_phylogroup_sensitivity_189"
    / "within_phylogroup_sensitivity_v1.tsv"
)

OUTDIR = ROOT / "34_final_results_tables"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT = OUTDIR / "TABLE_FINAL_integron_amr_mobilome_results_v1.tsv"
AUDIT = OUTDIR / "TABLE_FINAL_AUDIT_v1.txt"


def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


binary = read_tsv(POOLED_BIN)
burden = read_tsv(POOLED_BURDEN)
project = read_tsv(PROJECT)
phylo = read_tsv(PHYLO)


# ============================================================
# Helpers
# ============================================================

def project_summary(endpoint):
    rows = [
        r for r in project
        if r["Endpoint"] == endpoint
    ]

    parts = []

    for r in rows:
        parts.append(
            f"{r['Bloodstream_BioProject']}: "
            f"{r['Bloodstream_Value']} vs "
            f"{r['Carriage_Value']}; "
            f"{r['Effect_Size']}; "
            f"p={r['P_value']}"
        )

    return " | ".join(parts)


def phylo_summary(endpoint):
    rows = [
        r for r in phylo
        if r["Endpoint"] == endpoint
    ]

    parts = []

    for r in rows:
        bld = (
            r.get("Bloodstream_value")
            or r.get("Bloodstream_Value")
            or ""
        )

        car = (
            r.get("Carriage_value")
            or r.get("Carriage_Value")
            or ""
        )

        parts.append(
            f"{r['Phylogroup']}: "
            f"{bld} vs "
            f"{car}; "
            f"{r['Effect_Size']}; "
            f"p={r['P_value']}"
        )

    return " | ".join(parts)


results = []


# ============================================================
# Binary pooled endpoints
# ============================================================

for r in binary:

    endpoint = r["Endpoint"]

    if endpoint == "Any IntegronFinder structure":
        project_ep = "Integron positivity"
        phylo_ep = "Any IntegronFinder structure"
        interpretation = (
            "Strong pooled difference, but heterogeneous across "
            "bloodstream BioProjects; exploratory between-cohort finding."
        )

    elif endpoint == "Complete integron":
        project_ep = None
        phylo_ep = None
        interpretation = (
            "No significant pooled difference after FDR correction."
        )

    elif endpoint == ">=1 strict complete-integron ARG":
        project_ep = None
        phylo_ep = None
        interpretation = (
            "No significant pooled difference after FDR correction; "
            "complete-integron-associated ARG enrichment is not robust."
        )

    elif endpoint == ">=1 strict plasmid-associated complete-integron ARG":
        project_ep = None
        phylo_ep = ">=1 strict plasmid-associated complete-integron ARG"
        interpretation = (
            "No significant pooled difference after FDR correction; "
            "lineage sensitivity inconsistent."
        )

    else:
        project_ep = None
        phylo_ep = None
        interpretation = (
            "No evidence of a robust between-cohort difference."
        )

    results.append({
        "Domain": "Binary prevalence",
        "Endpoint": endpoint,

        "Bloodstream": (
            f"{r['Bloodstream_positive_n']}/"
            f"{r['Bloodstream_total_n']} "
            f"({float(r['Bloodstream_pct']):.1f}%)"
        ),

        "Intestinal_carriage": (
            f"{r['Carriage_positive_n']}/"
            f"{r['Carriage_total_n']} "
            f"({float(r['Carriage_pct']):.1f}%)"
        ),

        "Effect_size": (
            f"OR={float(r['Odds_Ratio']):.2f} "
            f"(95% CI "
            f"{float(r['OR_95CI_low']):.2f}-"
            f"{float(r['OR_95CI_high']):.2f})"
        ),

        "P_value": r["Fisher_p"],
        "FDR_q": r["BH_FDR_q"],

        "BioProject_sensitivity": (
            project_summary(project_ep)
            if project_ep else "Not assessed"
        ),

        "Phylogroup_sensitivity": (
            phylo_summary(phylo_ep)
            if phylo_ep else "Not assessed"
        ),

        "Final_interpretation": interpretation,
    })


# ============================================================
# Burden endpoints
# ============================================================

for r in burden:

    endpoint = r["Endpoint"]

    bld = (
        f"{float(r['Bloodstream_median']):.1f} "
        f"({float(r['Bloodstream_Q1']):.1f}-"
        f"{float(r['Bloodstream_Q3']):.1f})"
    )

    car = (
        f"{float(r['Carriage_median']):.1f} "
        f"({float(r['Carriage_Q1']):.1f}-"
        f"{float(r['Carriage_Q3']):.1f})"
    )

    project_ep = None
    phylo_ep = None

    if endpoint == "Total AMR hit burden":
        project_ep = "Total AMR burden"
        phylo_ep = "Total AMR burden"
        interpretation = (
            "Higher pooled AMR burden in bloodstream/invasive cohort, "
            "but magnitude differs across BioProjects."
        )

    elif endpoint == "Plasmid-associated ARG burden":
        project_ep = "Plasmid-associated ARG burden"
        phylo_ep = "Plasmid-associated ARG burden"
        interpretation = (
            "Strongest pooled signal. Higher plasmid-associated ARG burden "
            "in bloodstream/invasive cohort; direction retained in A and B1, "
            "but not statistically replicated in both bloodstream BioProjects."
        )

    elif endpoint == "Chromosome-associated ARG burden":
        project_ep = "Chromosome-associated ARG burden"
        phylo_ep = "Chromosome-associated ARG burden"
        interpretation = (
            "No meaningful pooled or sensitivity-analysis difference; "
            "chromosome-associated ARG burden is comparatively stable."
        )

    elif endpoint == "Total IntegronFinder structure burden":
        phylo_ep = "IntegronFinder structure burden"
        interpretation = (
            "Higher pooled integron-structure burden; lineage sensitivity "
            "supports the same direction, but study-level confounding remains."
        )

    elif endpoint == "Complete integron burden":
        interpretation = (
            "No significant pooled difference after FDR correction."
        )

    elif endpoint == "Strict complete-integron ARG burden":
        interpretation = (
            "Weak pooled signal that does not remain significant after FDR."
        )

    elif endpoint == "Strict plasmid-associated complete-integron ARG burden":
        phylo_ep = (
            "Strict plasmid-associated complete-integron ARG burden"
        )
        interpretation = (
            "Weak pooled signal; heterogeneous across phylogroups and "
            "not suitable as a primary finding."
        )

    elif endpoint == "CALIN-associated ARG burden":
        interpretation = (
            "Higher pooled CALIN-associated ARG burden, but CALIN must be "
            "reported separately from complete integrons."
        )

    else:
        interpretation = ""

    results.append({
        "Domain": "Burden",
        "Endpoint": endpoint,

        "Bloodstream": bld,
        "Intestinal_carriage": car,

        "Effect_size": (
            f"RBC="
            f"{float(r['Rank_Biserial_Correlation']):.3f}"
        ),

        "P_value": r["Mann_Whitney_p"],
        "FDR_q": r["BH_FDR_q"],

        "BioProject_sensitivity": (
            project_summary(project_ep)
            if project_ep else "Not assessed"
        ),

        "Phylogroup_sensitivity": (
            phylo_summary(phylo_ep)
            if phylo_ep else "Not assessed"
        ),

        "Final_interpretation": interpretation,
    })


fields = [
    "Domain",
    "Endpoint",
    "Bloodstream",
    "Intestinal_carriage",
    "Effect_size",
    "P_value",
    "FDR_q",
    "BioProject_sensitivity",
    "Phylogroup_sensitivity",
    "Final_interpretation",
]

with OUT.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    w.writeheader()
    w.writerows(results)


with AUDIT.open("w", encoding="utf-8") as f:

    f.write("FINAL RESULTS TABLE AUDIT v1\n")
    f.write("============================\n\n")

    f.write(f"Final rows: {len(results)}\n")
    f.write(f"Binary rows: {len(binary)}\n")
    f.write(f"Burden rows: {len(burden)}\n\n")

    f.write(
        "Interpretive framework:\n"
        "1. Pooled bloodstream/invasive vs intestinal-carriage "
        "comparisons are exploratory between-cohort analyses.\n"
        "2. BioProject and Analysis_Group are completely aliased, "
        "so independent collection-source effects cannot be estimated.\n"
        "3. BioProject-stratified analyses assess consistency but do not "
        "remove study-level confounding.\n"
        "4. Phylogroup A/B1 analyses are lineage sensitivity analyses only.\n"
        "5. CALIN-associated ARGs are distinct from ARGs fully contained "
        "within complete integrons.\n"
    )


print("DONE")
print("Table:", OUT)
print("Audit:", AUDIT)
