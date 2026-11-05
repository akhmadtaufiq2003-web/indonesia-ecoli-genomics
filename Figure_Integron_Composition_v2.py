#!/usr/bin/env python3

from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================
# Paths
# ============================================================

ROOT = Path.home() / "THESIS_WGS"

MASTER = (
    ROOT
    / "28_integron_amr_mob_master_189"
    / "integron_amr_mob_master_189.tsv"
)

AMR_INT_MOB = (
    ROOT
    / "27_amr_integron_mob_189"
    / "amr_integron_mob_context_189.tsv"
)

BIN_STATS = (
    ROOT
    / "29_integron_amr_mob_stats_189"
    / "collection_binary_comparisons_v2.tsv"
)

BURDEN_STATS = (
    ROOT
    / "29_integron_amr_mob_stats_189"
    / "collection_burden_comparisons_v2.tsv"
)

OUTDIR = ROOT / "36_figures_integron_composition"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_PNG = OUTDIR / "Figure_Integron_Composition_v2.png"
OUT_SVG = OUTDIR / "Figure_Integron_Composition_v2.svg"
OUT_PDF = OUTDIR / "Figure_Integron_Composition_v2.pdf"
OUT_SUM = OUTDIR / "Figure_Integron_Composition_v2_summary.tsv"
OUT_AUDIT = OUTDIR / "Figure_Integron_Composition_v2_AUDIT.txt"

# ============================================================
# Settings
# ============================================================

GROUP_B = "Bloodstream/invasive"
GROUP_C = "Intestinal carriage"

COLOR_B = "#2F5597"   # blue
COLOR_C = "#D98C2B"   # orange

COLOR_PLASMID = "#7B61B8"
COLOR_CHROM = "#5A9E6F"

rng = np.random.default_rng(20261103)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.linewidth": 1.0,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

# ============================================================
# Helpers
# ============================================================

def require_columns(df, cols, label):
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise SystemExit(
            f"Missing required columns in {label}: {missing}\n"
            f"Available columns: {list(df.columns)}"
        )


def parse_bool_series(series):
    true_values = {
        "1", "true", "yes", "y", "present", "positive"
    }
    return (
        series.fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(true_values)
    )


def fmt_q(q):
    q = float(q)
    if q < 0.001:
        exp = int(np.floor(np.log10(q)))
        mant = q / (10 ** exp)
        return rf"$q$ = {mant:.2f} × 10$^{{{exp}}}$"
    return rf"$q$ = {q:.3f}"


def add_panel_letter(ax, letter):
    ax.text(
        -0.12,
        1.08,
        letter,
        transform=ax.transAxes,
        fontsize=15,
        fontweight="bold",
        ha="left",
        va="top"
    )


def median_iqr(x):
    x = np.asarray(x, dtype=float)
    return (
        float(np.median(x)),
        float(np.quantile(x, 0.25)),
        float(np.quantile(x, 0.75))
    )


def pretty_group(g):
    if g == GROUP_B:
        return "Bloodstream/\ninvasive"
    if g == GROUP_C:
        return "Intestinal\ncarriage"
    return g


# ============================================================
# Load data
# ============================================================

master = pd.read_csv(MASTER, sep="\t", dtype=str)
amr_int_mob = pd.read_csv(AMR_INT_MOB, sep="\t", dtype=str)
bin_stats = pd.read_csv(BIN_STATS, sep="\t", dtype=str)
burden_stats = pd.read_csv(BURDEN_STATS, sep="\t", dtype=str)

if len(master) != 189:
    raise SystemExit(f"Expected 189 rows in master table; found {len(master)}")

require_columns(
    master,
    [
        "Experiment_Accession",
        "Analysis_Group",
        "Integron_Positive",
        "Has_Complete_Integron",
        "Has_Strict_Complete_Integron_ARG",
        "Total_Integron_Structures",
        "Complete_Integron_Count",
    ],
    "master"
)

require_columns(
    amr_int_mob,
    [
        "Experiment_Accession",
        "Element_symbol",
        "Integron_Relation",
        "Structure_Type",
        "MOB_Location_Prediction",
    ],
    "amr_integron_mob_context"
)

# normalize master columns
master["Integron_Positive_bool"] = parse_bool_series(master["Integron_Positive"])
master["Has_Complete_Integron_bool"] = parse_bool_series(master["Has_Complete_Integron"])
master["Has_Strict_Complete_Integron_ARG_bool"] = parse_bool_series(master["Has_Strict_Complete_Integron_ARG"])

master["Total_Integron_Structures_num"] = pd.to_numeric(master["Total_Integron_Structures"], errors="raise")
master["Complete_Integron_Count_num"] = pd.to_numeric(master["Complete_Integron_Count"], errors="raise")

groups_found = set(master["Analysis_Group"].dropna().unique())
if groups_found != {GROUP_B, GROUP_C}:
    raise SystemExit(
        f"Unexpected Analysis_Group values: {sorted(groups_found)}"
    )

# map accession -> cohort
group_map = dict(zip(master["Experiment_Accession"], master["Analysis_Group"]))
amr_int_mob["Analysis_Group"] = amr_int_mob["Experiment_Accession"].map(group_map)

if amr_int_mob["Analysis_Group"].isna().any():
    bad = amr_int_mob.loc[amr_int_mob["Analysis_Group"].isna(), "Experiment_Accession"].unique()
    raise SystemExit(
        f"Some Experiment_Accession values in AMR/Integron/MOB file were not found in master table: {bad[:10]}"
    )

# stats lookup
bin_lookup = {row["Endpoint"]: row for _, row in bin_stats.iterrows()}
burden_lookup = {row["Endpoint"]: row for _, row in burden_stats.iterrows()}

# strict complete-integron ARG hits
strict = amr_int_mob.copy()

strict = strict[
    strict["Integron_Relation"].fillna("").str.strip().str.lower().eq("inside_structure")
    &
    strict["Structure_Type"].fillna("").str.strip().str.lower().eq("complete")
].copy()

strict["Element_symbol"] = strict["Element_symbol"].fillna("NA").astype(str)
strict["MOB_Location_Prediction"] = strict["MOB_Location_Prediction"].fillna("unknown").astype(str)

strict["Mobility_Simple"] = strict["MOB_Location_Prediction"].map({
    "predicted_plasmid_associated": "Plasmid-associated",
    "predicted_chromosome_associated": "Chromosome-associated",
}).fillna("Other/unknown")

# sanity check against known totals
strict_total = len(strict)
strict_plasmid = int((strict["Mobility_Simple"] == "Plasmid-associated").sum())
strict_chrom = int((strict["Mobility_Simple"] == "Chromosome-associated").sum())

# ============================================================
# Figure
# ============================================================

fig, axes = plt.subplots(2, 2, figsize=(12.6, 9.2))
axes = axes.flatten()

summary_rows = []

# ------------------------------------------------------------
# PANEL A - prevalence
# ------------------------------------------------------------

ax = axes[0]
add_panel_letter(ax, "A")

panelA = [
    {
        "label": "Any structure",
        "col": "Integron_Positive_bool",
        "stats_endpoint": "Any IntegronFinder structure",
    },
    {
        "label": "Complete\nintegron",
        "col": "Has_Complete_Integron_bool",
        "stats_endpoint": "Complete integron",
    },
    {
        "label": "≥1 strict\ncomplete-integron ARG",
        "col": "Has_Strict_Complete_Integron_ARG_bool",
        "stats_endpoint": ">=1 strict complete-integron ARG",
    },
]

x = np.arange(len(panelA))
width = 0.34

vals_b = []
vals_c = []

for item in panelA:
    b = master.loc[master["Analysis_Group"] == GROUP_B, item["col"]].mean() * 100
    c = master.loc[master["Analysis_Group"] == GROUP_C, item["col"]].mean() * 100
    vals_b.append(b)
    vals_c.append(c)

bars1 = ax.bar(
    x - width/2,
    vals_b,
    width=width,
    color=COLOR_B,
    alpha=0.90,
    label=GROUP_B,
    zorder=3
)

bars2 = ax.bar(
    x + width/2,
    vals_c,
    width=width,
    color=COLOR_C,
    alpha=0.90,
    label=GROUP_C,
    zorder=3
)

for bars in (bars1, bars2):
    for b in bars:
        h = b.get_height()
        ax.text(
            b.get_x() + b.get_width()/2,
            h + 1.6,
            f"{h:.1f}%",
            ha="center",
            va="bottom",
            fontsize=8.8
        )

for i, item in enumerate(panelA):
    sr = bin_lookup[item["stats_endpoint"]]
    qtxt = fmt_q(sr["BH_FDR_q"])
    ymax = max(vals_b[i], vals_c[i]) + 8.5
    ax.plot([i - width/2, i + width/2], [ymax, ymax], color="#444444", lw=1.0)
    ax.text(
        i,
        ymax + 2.0,
        qtxt,
        ha="center",
        va="bottom",
        fontsize=9.0
    )

    summary_rows.append({
        "Panel": "A",
        "Metric": item["stats_endpoint"],
        "Bloodstream_value": vals_b[i],
        "Carriage_value": vals_c[i],
        "Notes": "percentage"
    })

ax.set_title(
    "Prevalence of integron-related features",
    fontsize=12.5,
    fontweight="semibold",
    pad=12
)
ax.set_ylabel("Isolates positive (%)", fontsize=11)
ax.set_xticks(x, [i["label"] for i in panelA])
ax.set_ylim(0, max(max(vals_b), max(vals_c)) + 22)
ax.yaxis.grid(True, linewidth=0.7, alpha=0.20)
ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, loc="upper right", fontsize=9.2)

# ------------------------------------------------------------
# PANEL B - burden boxplots
# ------------------------------------------------------------

ax = axes[1]
add_panel_letter(ax, "B")

panelB = [
    {
        "label": "Total structures",
        "col": "Total_Integron_Structures_num",
        "stats_endpoint": "Total IntegronFinder structure burden",
    },
    {
        "label": "Complete integron\ncount",
        "col": "Complete_Integron_Count_num",
        "stats_endpoint": "Complete integron burden",
    },
]

positions = [1, 2, 4, 5]
data = []
box_colors = [COLOR_B, COLOR_C, COLOR_B, COLOR_C]
xtick_labels = ["Bloodstream", "Carriage", "Bloodstream", "Carriage"]

for item in panelB:
    xb = master.loc[master["Analysis_Group"] == GROUP_B, item["col"]].to_numpy(dtype=float)
    xc = master.loc[master["Analysis_Group"] == GROUP_C, item["col"]].to_numpy(dtype=float)
    data.extend([xb, xc])

# jitter points
for pos, vals, color in zip(positions, data, box_colors):
    jitter = rng.normal(0, 0.055, len(vals))
    ax.scatter(
        np.full(len(vals), pos) + jitter,
        vals,
        s=18,
        alpha=0.32,
        c=color,
        edgecolors="none",
        zorder=2
    )

bp = ax.boxplot(
    data,
    positions=positions,
    widths=0.52,
    patch_artist=True,
    showfliers=False,
    whis=1.5,
    medianprops={"color": "#111111", "linewidth": 2.0},
    boxprops={"linewidth": 1.3, "edgecolor": "#222222"},
    whiskerprops={"linewidth": 1.2, "color": "#333333"},
    capprops={"linewidth": 1.2, "color": "#333333"},
    zorder=3
)

for patch, color in zip(bp["boxes"], box_colors):
    patch.set_facecolor(color)
    patch.set_alpha(0.24)

ax.set_xticks(positions, xtick_labels, rotation=0)
ax.set_ylabel("Count per isolate", fontsize=11)
ax.set_title(
    "Integron burden per isolate",
    fontsize=12.5,
    fontweight="semibold",
    pad=12
)

# cluster labels
ax.text(1.5, -0.10, panelB[0]["label"], transform=ax.get_xaxis_transform(),
        ha="center", va="top", fontsize=10.2, fontweight="semibold", clip_on=False)
ax.text(4.5, -0.10, panelB[1]["label"], transform=ax.get_xaxis_transform(),
        ha="center", va="top", fontsize=10.2, fontweight="semibold", clip_on=False)

# q annotations
for idx, item in enumerate(panelB):
    sr = burden_lookup[item["stats_endpoint"]]
    qtxt = fmt_q(sr["BH_FDR_q"])

    pair_positions = positions[idx*2:(idx*2)+2]
    pair_data = data[idx*2:(idx*2)+2]
    ymax = max(np.max(pair_data[0]), np.max(pair_data[1]))
    yline = ymax + max(0.45, ymax * 0.10)

    # Lower the first q-value annotation to avoid crowding the panel title
    if idx == 0:
        yline -= 0.28

    ax.plot([pair_positions[0], pair_positions[1]], [yline, yline], color="#444444", lw=1.0)
    ax.text(
        np.mean(pair_positions),
        yline + max(0.12, ymax * 0.03),
        qtxt,
        ha="center",
        va="bottom",
        fontsize=9.0
    )

    med_b, q1_b, q3_b = median_iqr(pair_data[0])
    med_c, q1_c, q3_c = median_iqr(pair_data[1])

    summary_rows.extend([
        {
            "Panel": "B",
            "Metric": item["stats_endpoint"],
            "Bloodstream_value": med_b,
            "Carriage_value": med_c,
            "Notes": "median"
        },
        {
            "Panel": "B",
            "Metric": item["stats_endpoint"],
            "Bloodstream_value": f"{q1_b}-{q3_b}",
            "Carriage_value": f"{q1_c}-{q3_c}",
            "Notes": "IQR"
        }
    ])

ax.yaxis.grid(True, linewidth=0.7, alpha=0.20)
ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# add simple legend
from matplotlib.lines import Line2D
legend_elements = [
    Line2D([0], [0], marker='s', color='none', markerfacecolor=COLOR_B, markersize=10, alpha=0.5, label=GROUP_B),
    Line2D([0], [0], marker='s', color='none', markerfacecolor=COLOR_C, markersize=10, alpha=0.5, label=GROUP_C),
]
ax.legend(handles=legend_elements, frameon=False, loc="upper right", fontsize=9.2)

# ------------------------------------------------------------
# PANEL C - top strict complete-integron ARGs
# ------------------------------------------------------------

ax = axes[2]
add_panel_letter(ax, "C")

top_args = (
    strict["Element_symbol"]
    .value_counts()
    .head(10)
    .index
    .tolist()
)

if len(top_args) == 0:
    raise SystemExit("No strict complete-integron ARG hits found for panel C.")

top_df = (
    strict.loc[strict["Element_symbol"].isin(top_args), ["Element_symbol", "Analysis_Group"]]
    .groupby(["Element_symbol", "Analysis_Group"])
    .size()
    .unstack(fill_value=0)
)

# make sure both groups exist
for g in [GROUP_B, GROUP_C]:
    if g not in top_df.columns:
        top_df[g] = 0

top_df["Total"] = top_df[GROUP_B] + top_df[GROUP_C]
top_df = top_df.sort_values("Total", ascending=True)

y = np.arange(len(top_df))
h = 0.36

ax.barh(
    y - h/2,
    top_df[GROUP_B].to_numpy(),
    height=h,
    color=COLOR_B,
    alpha=0.90,
    label=GROUP_B,
    zorder=3
)

ax.barh(
    y + h/2,
    top_df[GROUP_C].to_numpy(),
    height=h,
    color=COLOR_C,
    alpha=0.90,
    label=GROUP_C,
    zorder=3
)

for yi, val in zip(y - h/2, top_df[GROUP_B].to_numpy()):
    ax.text(val + 0.45, yi, str(int(val)), va="center", fontsize=8.7)

for yi, val in zip(y + h/2, top_df[GROUP_C].to_numpy()):
    ax.text(val + 0.45, yi, str(int(val)), va="center", fontsize=8.7)

ax.set_yticks(y, top_df.index.tolist())
ax.set_xlabel("Strict complete-integron ARG hits", fontsize=11)
ax.set_title(
    "Top ARGs strictly contained in complete integrons",
    fontsize=12.5,
    fontweight="semibold",
    pad=12
)
ax.xaxis.grid(True, linewidth=0.7, alpha=0.20)
ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, loc="lower right", fontsize=9.2)

for arg, row in top_df.iterrows():
    summary_rows.append({
        "Panel": "C",
        "Metric": f"Top strict ARG: {arg}",
        "Bloodstream_value": int(row[GROUP_B]),
        "Carriage_value": int(row[GROUP_C]),
        "Notes": "count"
    })

# ------------------------------------------------------------
# PANEL D - mobility of strict complete-integron ARGs
# ------------------------------------------------------------

ax = axes[3]
add_panel_letter(ax, "D")

mob_plot_rows = []

for grp in [GROUP_B, GROUP_C]:
    sub = strict.loc[strict["Analysis_Group"] == grp]
    plasmid = int((sub["Mobility_Simple"] == "Plasmid-associated").sum())
    chrom = int((sub["Mobility_Simple"] == "Chromosome-associated").sum())
    mob_plot_rows.append({
        "Group": grp,
        "Plasmid-associated": plasmid,
        "Chromosome-associated": chrom
    })

mob_plot_rows.append({
    "Group": "Overall",
    "Plasmid-associated": strict_plasmid,
    "Chromosome-associated": strict_chrom
})

mob_df = pd.DataFrame(mob_plot_rows)

x = np.arange(len(mob_df))
pl = mob_df["Plasmid-associated"].to_numpy()
ch = mob_df["Chromosome-associated"].to_numpy()

ax.bar(
    x,
    pl,
    color=COLOR_PLASMID,
    alpha=0.92,
    label="Plasmid-associated",
    zorder=3
)
ax.bar(
    x,
    ch,
    bottom=pl,
    color=COLOR_CHROM,
    alpha=0.92,
    label="Chromosome-associated",
    zorder=3
)

totals = pl + ch

for i in range(len(mob_df)):
    total = totals[i]

    if total == 0:
        continue

    plasmid_pct = pl[i] / total * 100
    chromosome_pct = ch[i] / total * 100

    # Plasmid-associated label inside purple bar
    if pl[i] > 0:
        ax.text(
            i,
            pl[i] / 2,
            f"{int(pl[i])}\n({plasmid_pct:.1f}%)",
            ha="center",
            va="center",
            fontsize=8.5,
            color="white",
            fontweight="semibold",
            zorder=6
        )

    # Chromosome-associated label outside thin green segment
    if ch[i] > 0:
        ax.text(
            i,
            total + 1.0,
            f"{int(ch[i])} ({chromosome_pct:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=7.2,
            color="#356B4A",
            fontweight="semibold",
            zorder=7
        )

    # Total number of strict complete-integron ARG hits
    ax.text(
        i,
        total + 5.0,
        f"n = {int(total)}",
        ha="center",
        va="bottom",
        fontsize=8.5,
        color="#222222",
        zorder=7
    )

ax.set_ylim(0, max(totals) + 13)

ax.set_xticks(
    x,
    [pretty_group(g) if g != "Overall" else "Overall" for g in mob_df["Group"]]
)
ax.set_ylabel("Strict complete-integron ARG hits", fontsize=11)

# Extra headroom for n labels and legend
ax.set_ylim(0, max(totals) + 18)

ax.set_title(
    "Mobility context of strict complete-integron ARGs",
    fontsize=12.5,
    fontweight="semibold",
    pad=12
)
ax.yaxis.grid(True, linewidth=0.7, alpha=0.20)
ax.set_axisbelow(True)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.legend(frameon=False, loc="upper left", fontsize=9.2)

for _, row in mob_df.iterrows():
    summary_rows.append({
        "Panel": "D",
        "Metric": f"Mobility: {row['Group']}",
        "Bloodstream_value": row["Plasmid-associated"],
        "Carriage_value": row["Chromosome-associated"],
        "Notes": "plasmid-associated | chromosome-associated"
    })

# ============================================================
# Final layout
# ============================================================

fig.subplots_adjust(
    left=0.08,
    right=0.98,
    bottom=0.08,
    top=0.94,
    wspace=0.34,
    hspace=0.36
)

# overall figure note


# ============================================================
# Export
# ============================================================

fig.savefig(OUT_PNG, dpi=600, bbox_inches="tight")
fig.savefig(OUT_SVG, bbox_inches="tight")
fig.savefig(OUT_PDF, bbox_inches="tight")
plt.close(fig)

pd.DataFrame(summary_rows).to_csv(OUT_SUM, sep="\t", index=False)

with OUT_AUDIT.open("w", encoding="utf-8") as f:
    f.write("FIGURE INTEGRON COMPOSITION AUDIT v1\n")
    f.write("===================================\n\n")
    f.write(f"Master rows: {len(master)}\n")
    f.write(f"AMR-integron-MOB rows: {len(amr_int_mob)}\n")
    f.write(f"Strict complete-integron ARG hits: {strict_total}\n")
    f.write(f"Strict plasmid-associated hits: {strict_plasmid}\n")
    f.write(f"Strict chromosome-associated hits: {strict_chrom}\n\n")

    f.write("Panel A endpoints\n")
    f.write("-----------------\n")
    for item in panelA:
        f.write(f"{item['stats_endpoint']}\n")

    f.write("\nPanel B endpoints\n")
    f.write("-----------------\n")
    for item in panelB:
        f.write(f"{item['stats_endpoint']}\n")

    f.write("\nPanel C top ARGs\n")
    f.write("----------------\n")
    for arg in top_df.index.tolist():
        f.write(f"{arg}\n")

    f.write("\nInterpretation note\n")
    f.write("-------------------\n")
    f.write(
        "Mobility context is based on MOB-recon prediction and should be described as "
        "plasmid-associated or chromosome-associated, not definitive physical localization.\n"
    )

print("DONE")
print("PNG    :", OUT_PNG)
print("SVG    :", OUT_SVG)
print("PDF    :", OUT_PDF)
print("Summary:", OUT_SUM)
print("Audit  :", OUT_AUDIT)
