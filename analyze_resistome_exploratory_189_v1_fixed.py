#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path.home() / "THESIS_WGS"

RES = ROOT / "23_resistome_189"
META = ROOT / "00_metadata" / "tree_annotation_189.tsv"

HITS = RES / "amrfinderplus_AMR_hits_189_v2.tsv"
SUMM = RES / "amrfinderplus_AMR_isolate_summary_189_v2.tsv"
PA = RES / "amrfinderplus_AMR_gene_presence_absence_189_v2.tsv"

OUT = RES / "exploratory_v1"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================
# Read
# ============================================================

hits = pd.read_csv(HITS, sep="\t", dtype=str, keep_default_na=False)
summ = pd.read_csv(SUMM, sep="\t", dtype=str, keep_default_na=False)
pa = pd.read_csv(PA, sep="\t", dtype=str, keep_default_na=False)
meta = pd.read_csv(META, sep="\t", dtype=str, keep_default_na=False)

# Normalize numeric summaries
for c in [
    "AMR_total_hits",
    "AMR_distinct_gene_count",
    "AMR_distinct_class_count",
    "AMR_distinct_subclass_count"
]:
    if c in summ.columns:
        summ[c] = pd.to_numeric(summ[c], errors="coerce")

# Ensure key metadata fields exist
if "Experiment_Accession" not in summ.columns:
    raise SystemExit("Missing Experiment_Accession in isolate summary.")

# Bring in Phylogroup/ST if needed or refresh them from tree metadata
meta_keep = [
    c for c in [
        "Experiment_Accession",
        "Analysis_Group",
        "Phylogroup",
        "ST",
        "Serotype"
    ] if c in meta.columns
]

summ2 = summ.drop(
    columns=[
        c for c in ["Analysis_Group", "Phylogroup", "ST", "Serotype"]
        if c in summ.columns
    ],
    errors="ignore"
).merge(
    meta[meta_keep],
    on="Experiment_Accession",
    how="left"
)


# Stable collection order for reporting
present_groups = [g for g in summ2["Analysis_Group"].dropna().astype(str).unique().tolist() if g != ""]

preferred_orders = [
    ["Bloodstream/invasive", "Intestinal carriage"],
    ["Bloodstream/Invasive", "Intestinal carriage"],
    ["Bloodstream", "Carriage"]
]

group_levels = None
for pref in preferred_orders:
    if all(g in present_groups for g in pref):
        group_levels = pref
        break

if group_levels is None:
    group_levels = sorted(present_groups)

# ============================================================
# Helpers
# ============================================================

def median_iqr(series):
    s = pd.to_numeric(series, errors="coerce").dropna()
    if len(s) == 0:
        return {
            "n": 0,
            "median": np.nan,
            "Q1": np.nan,
            "Q3": np.nan,
            "min": np.nan,
            "max": np.nan
        }
    return {
        "n": len(s),
        "median": float(s.median()),
        "Q1": float(s.quantile(0.25)),
        "Q3": float(s.quantile(0.75)),
        "min": float(s.min()),
        "max": float(s.max())
    }

def clean_token(x):
    return str(x).strip()

# ============================================================
# 1. Isolate-level burden summary
# ============================================================

burden_rows = []

for grp, sub in summ2.groupby("Analysis_Group", dropna=False):

    for metric in [
        "AMR_total_hits",
        "AMR_distinct_gene_count",
        "AMR_distinct_class_count",
        "AMR_distinct_subclass_count"
    ]:
        x = median_iqr(sub[metric])
        burden_rows.append({
            "Analysis_Group": grp,
            "Metric": metric,
            **x
        })

burden = pd.DataFrame(burden_rows)
burden.to_csv(
    OUT / "resistome_burden_by_collection.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 2. Top AMR genes overall and by collection
# ============================================================

gene_presence = (
    hits[["Experiment_Accession", "AMR_symbol"]]
    .assign(
        AMR_symbol=lambda d: d["AMR_symbol"].map(clean_token)
    )
)

gene_presence = gene_presence[
    (gene_presence["AMR_symbol"] != "") &
    (gene_presence["AMR_symbol"].str.upper() != "NA")
].drop_duplicates()

gene_presence = gene_presence.merge(
    summ2[["Experiment_Accession", "Analysis_Group", "Phylogroup", "ST"]],
    on="Experiment_Accession",
    how="left"
)

overall_gene = (
    gene_presence.groupby("AMR_symbol")["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_positive")
)

overall_gene["N"] = summ2["Experiment_Accession"].nunique()
overall_gene["prevalence"] = overall_gene["n_positive"] / overall_gene["N"]

overall_gene = overall_gene.sort_values(
    ["n_positive", "AMR_symbol"],
    ascending=[False, True]
)

overall_gene.to_csv(
    OUT / "AMR_gene_prevalence_overall.tsv",
    sep="\t",
    index=False
)

gene_by_group = (
    gene_presence.groupby(["Analysis_Group", "AMR_symbol"])["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_positive")
)

denom = (
    summ2.groupby("Analysis_Group")["Experiment_Accession"]
    .nunique()
    .reset_index(name="N")
)

gene_by_group = gene_by_group.merge(
    denom,
    on="Analysis_Group",
    how="left"
)

gene_by_group["prevalence"] = (
    gene_by_group["n_positive"] /
    gene_by_group["N"]
)

gene_by_group.to_csv(
    OUT / "AMR_gene_prevalence_by_collection.tsv",
    sep="\t",
    index=False
)

# Wide paired comparison table
gene_cmp = gene_by_group.pivot_table(
    index="AMR_symbol",
    columns="Analysis_Group",
    values=["n_positive", "N", "prevalence"],
    aggfunc="first"
)

gene_cmp.columns = [
    f"{a}__{b}" for a, b in gene_cmp.columns
]

gene_cmp = gene_cmp.reset_index()

# add overall prevalence
gene_cmp = gene_cmp.merge(
    overall_gene[["AMR_symbol", "n_positive", "N", "prevalence"]]
    .rename(columns={
        "n_positive": "overall_n_positive",
        "N": "overall_N",
        "prevalence": "overall_prevalence"
    }),
    on="AMR_symbol",
    how="left"
)

# Compute absolute prevalence difference if exactly 2 groups
groups = list(denom["Analysis_Group"])

if len(groups) == 2:
    g1, g2 = groups
    c1 = f"prevalence__{g1}"
    c2 = f"prevalence__{g2}"
    if c1 in gene_cmp.columns and c2 in gene_cmp.columns:
        gene_cmp["absolute_prevalence_difference"] = (
            gene_cmp[c1] - gene_cmp[c2]
        ).abs()

gene_cmp = gene_cmp.sort_values(
    ["overall_prevalence", "AMR_symbol"],
    ascending=[False, True]
)

gene_cmp.to_csv(
    OUT / "AMR_gene_collection_comparison.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 3. Class prevalence
# ============================================================

class_presence = (
    hits[["Experiment_Accession", "AMR_class"]]
    .assign(
        AMR_class=lambda d: d["AMR_class"].map(clean_token)
    )
)

class_presence = class_presence[
    (class_presence["AMR_class"] != "") &
    (class_presence["AMR_class"].str.upper() != "NA")
].drop_duplicates()

class_presence = class_presence.merge(
    summ2[["Experiment_Accession", "Analysis_Group"]],
    on="Experiment_Accession",
    how="left"
)

class_overall = (
    class_presence.groupby("AMR_class")["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_positive")
)

class_overall["N"] = summ2["Experiment_Accession"].nunique()
class_overall["prevalence"] = (
    class_overall["n_positive"] /
    class_overall["N"]
)

class_overall = class_overall.sort_values(
    ["n_positive", "AMR_class"],
    ascending=[False, True]
)

class_overall.to_csv(
    OUT / "AMR_class_prevalence_overall.tsv",
    sep="\t",
    index=False
)

class_group = (
    class_presence.groupby(["Analysis_Group", "AMR_class"])["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_positive")
    .merge(denom, on="Analysis_Group", how="left")
)

class_group["prevalence"] = (
    class_group["n_positive"] /
    class_group["N"]
)

class_group.to_csv(
    OUT / "AMR_class_prevalence_by_collection.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 4. Subclass prevalence
# ============================================================

subclass_presence = (
    hits[["Experiment_Accession", "AMR_subclass"]]
    .assign(
        AMR_subclass=lambda d: d["AMR_subclass"].map(clean_token)
    )
)

subclass_presence = subclass_presence[
    (subclass_presence["AMR_subclass"] != "") &
    (subclass_presence["AMR_subclass"].str.upper() != "NA")
].drop_duplicates()

subclass_presence = subclass_presence.merge(
    summ2[["Experiment_Accession", "Analysis_Group"]],
    on="Experiment_Accession",
    how="left"
)

subclass_overall = (
    subclass_presence.groupby("AMR_subclass")["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_positive")
)

subclass_overall["N"] = summ2["Experiment_Accession"].nunique()
subclass_overall["prevalence"] = (
    subclass_overall["n_positive"] /
    subclass_overall["N"]
)

subclass_overall = subclass_overall.sort_values(
    ["n_positive", "AMR_subclass"],
    ascending=[False, True]
)

subclass_overall.to_csv(
    OUT / "AMR_subclass_prevalence_overall.tsv",
    sep="\t",
    index=False
)

subclass_group = (
    subclass_presence.groupby(["Analysis_Group", "AMR_subclass"])["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_positive")
    .merge(denom, on="Analysis_Group", how="left")
)

subclass_group["prevalence"] = (
    subclass_group["n_positive"] /
    subclass_group["N"]
)

subclass_group.to_csv(
    OUT / "AMR_subclass_prevalence_by_collection.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 5. Phylogroup-level AMR burden
# ============================================================

phylo_burden_rows = []

for pg, sub in summ2.groupby("Phylogroup", dropna=False):

    for metric in [
        "AMR_total_hits",
        "AMR_distinct_gene_count",
        "AMR_distinct_class_count",
        "AMR_distinct_subclass_count"
    ]:
        x = median_iqr(sub[metric])
        phylo_burden_rows.append({
            "Phylogroup": pg,
            "Metric": metric,
            **x
        })

pd.DataFrame(phylo_burden_rows).to_csv(
    OUT / "resistome_burden_by_phylogroup.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 6. Top STs + AMR burden
# ============================================================

st_n = (
    summ2.groupby("ST")["Experiment_Accession"]
    .nunique()
    .reset_index(name="n_isolates")
)

top_sts = st_n[
    st_n["n_isolates"] >= 4
]["ST"].tolist()

st_burden_rows = []

for st, sub in summ2[summ2["ST"].isin(top_sts)].groupby("ST"):

    x = median_iqr(sub["AMR_distinct_gene_count"])

    st_burden_rows.append({
        "ST": st,
        "n_isolates": len(sub),
        "median_AMR_distinct_genes": x["median"],
        "Q1": x["Q1"],
        "Q3": x["Q3"],
        "min": x["min"],
        "max": x["max"]
    })

pd.DataFrame(st_burden_rows).sort_values(
    ["median_AMR_distinct_genes", "n_isolates"],
    ascending=[False, False]
).to_csv(
    OUT / "AMR_burden_major_STs.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 7. Within-phylogroup collection comparisons
# Descriptive only; require >=5 isolates from each collection.
# ============================================================

within_rows = []

for pg, sub in summ2.groupby("Phylogroup"):

    counts = (
        sub.groupby("Analysis_Group")["Experiment_Accession"]
        .nunique()
    )

    if len(counts) != 2:
        continue

    if counts.min() < 5:
        continue

    for grp, s2 in sub.groupby("Analysis_Group"):
        x = median_iqr(s2["AMR_distinct_gene_count"])
        within_rows.append({
            "Phylogroup": pg,
            "Analysis_Group": grp,
            "n": x["n"],
            "median_AMR_distinct_genes": x["median"],
            "Q1": x["Q1"],
            "Q3": x["Q3"],
            "min": x["min"],
            "max": x["max"]
        })

within = pd.DataFrame(within_rows)

within.to_csv(
    OUT / "within_phylogroup_AMR_burden_descriptive.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 8. Candidate genes for heatmap
#
# Rule:
# - prevalence >= 10% overall
# OR
# - absolute prevalence difference >= 20 percentage points
# This is a visualization-selection rule, not significance testing.
# ============================================================

gene_candidate = gene_cmp.copy()

if "absolute_prevalence_difference" not in gene_candidate.columns:
    gene_candidate["absolute_prevalence_difference"] = np.nan

gene_candidate["selected_for_heatmap"] = (
    (gene_candidate["overall_prevalence"] >= 0.10) |
    (gene_candidate["absolute_prevalence_difference"] >= 0.20)
)

gene_candidate = gene_candidate.sort_values(
    [
        "selected_for_heatmap",
        "overall_prevalence",
        "absolute_prevalence_difference"
    ],
    ascending=[False, False, False]
)

gene_candidate.to_csv(
    OUT / "AMR_heatmap_candidate_genes.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 9. Simple text report
# ============================================================

report = []

report.append("RESISTOME EXPLORATORY SUMMARY v1")
report.append("=" * 36)
report.append("")
report.append(f"Total isolates: {summ2['Experiment_Accession'].nunique()}")
report.append(f"Total consolidated AMR hit rows: {len(hits)}")
report.append(f"Distinct AMR symbols: {gene_presence['AMR_symbol'].nunique()}")
report.append(f"Distinct AMR classes: {class_presence['AMR_class'].nunique()}")
report.append(f"Distinct AMR subclasses: {subclass_presence['AMR_subclass'].nunique()}")
report.append("")

report.append("AMR distinct-gene burden by collection")
report.append("--------------------------------------")

for grp in group_levels:
    sub = summ2[summ2["Analysis_Group"] == grp]
    x = median_iqr(sub["AMR_distinct_gene_count"])
    report.append(
        f"{grp}: n={x['n']}; median={x['median']:.1f}; "
        f"IQR={x['Q1']:.1f}-{x['Q3']:.1f}; "
        f"range={x['min']:.0f}-{x['max']:.0f}"
    )

report.append("")
report.append("Top 20 AMR genes overall")
report.append("------------------------")

for _, r in overall_gene.head(20).iterrows():
    report.append(
        f"{r['AMR_symbol']}: {int(r['n_positive'])}/{int(r['N'])} "
        f"({100*r['prevalence']:.1f}%)"
    )

report.append("")
report.append("Top 15 AMR classes overall")
report.append("--------------------------")

for _, r in class_overall.head(15).iterrows():
    report.append(
        f"{r['AMR_class']}: {int(r['n_positive'])}/{int(r['N'])} "
        f"({100*r['prevalence']:.1f}%)"
    )

report.append("")
report.append("Heatmap candidate rule")
report.append("----------------------")
report.append(
    "Selected if overall prevalence >=10% OR absolute collection prevalence "
    "difference >=20 percentage points. This is for figure selection only."
)
report.append(
    f"Candidate genes selected: "
    f"{int(gene_candidate['selected_for_heatmap'].sum())}"
)
report.append("")
report.append("Interpretation warning")
report.append("----------------------")
report.append(
    "Clinical collection is strongly confounded with BioProject, sampling year, "
    "geography, and phylogenetic lineage. Collection-level differences must be "
    "interpreted descriptively and not as causal effects of bloodstream versus carriage."
)

(OUT / "RESISTOME_EXPLORATORY_SUMMARY_v1_fixed.txt").write_text(
    "\n".join(report) + "\n",
    encoding="utf-8"
)

print("DONE")
print("Output directory:", OUT)
for p in sorted(OUT.iterdir()):
    print(" -", p.name)
