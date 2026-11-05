#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# PATHS
# ============================================================

ROOT = Path.home() / "THESIS_WGS"

MASTER = (
    ROOT
    / "28_integron_amr_mob_master_189"
    / "integron_amr_mob_master_189.tsv"
)

STATS = (
    ROOT
    / "29_integron_amr_mob_stats_189"
    / "collection_burden_comparisons_v2.tsv"
)

OUTDIR = (
    ROOT
    / "35_figures_integron_mobilome"
)

OUTDIR.mkdir(
    parents=True,
    exist_ok=True
)

OUT_PNG = (
    OUTDIR
    / "Figure_AMR_Mobilome_Burden_v2.png"
)

OUT_SVG = (
    OUTDIR
    / "Figure_AMR_Mobilome_Burden_v2.svg"
)

OUT_PDF = (
    OUTDIR
    / "Figure_AMR_Mobilome_Burden_v2.pdf"
)

OUT_SUM = (
    OUTDIR
    / "Figure_AMR_Mobilome_Burden_v2_summary.tsv"
)


# ============================================================
# GROUP DEFINITIONS
# ============================================================

GROUP_B = "Bloodstream/invasive"
GROUP_C = "Intestinal carriage"

COLOR_B = "#2F5597"
COLOR_C = "#D98C2B"

rng = np.random.default_rng(
    20261101
)


# ============================================================
# READ DATA
# ============================================================

df = pd.read_csv(
    MASTER,
    sep="\t"
)

stats = pd.read_csv(
    STATS,
    sep="\t"
)

if len(df) != 189:
    raise SystemExit(
        f"Expected 189 isolates; found {len(df)}"
    )

expected_groups = {
    GROUP_B,
    GROUP_C
}

observed_groups = set(
    df["Analysis_Group"]
)

if observed_groups != expected_groups:
    raise SystemExit(
        "Unexpected Analysis_Group values: "
        f"{sorted(observed_groups)}"
    )


# ============================================================
# STATS LOOKUP
# ============================================================

stats_lookup = {
    row["Endpoint"]: row
    for _, row in stats.iterrows()
}


# ============================================================
# PANEL DEFINITIONS
# ============================================================

panels = [
    {
        "letter": "A",
        "variable": "AMR_Hit_Count",
        "title": "Total AMR burden",
        "ylabel": "AMR hits per isolate",
        "stats_endpoint": "Total AMR hit burden",
    },
    {
        "letter": "B",
        "variable": "Plasmid_Associated_ARG_Hits",
        "title": "Plasmid-associated ARG burden",
        "ylabel": "Plasmid-associated ARG hits",
        "stats_endpoint": "Plasmid-associated ARG burden",
    },
    {
        "letter": "C",
        "variable": "Chromosome_Associated_ARG_Hits",
        "title": "Chromosome-associated ARG burden",
        "ylabel": "Chromosome-associated ARG hits",
        "stats_endpoint": "Chromosome-associated ARG burden",
    },
    {
        "letter": "D",
        "variable": "Total_Integron_Structures",
        "title": "IntegronFinder structure burden",
        "ylabel": "IntegronFinder structures per isolate",
        "stats_endpoint": "Total IntegronFinder structure burden",
    },
]


# ============================================================
# HELPERS
# ============================================================

def fmt_q(q):
    """
    Format FDR q-values for plotting.
    """
    q = float(q)

    if q < 0.001:
        exponent = int(
            np.floor(
                np.log10(q)
            )
        )

        mantissa = (
            q
            / (10 ** exponent)
        )

        return (
            rf"$q$ = {mantissa:.2f} "
            rf"× 10$^{{{exponent}}}$"
        )

    return rf"$q$ = {q:.3f}"


# ============================================================
# PANEL DRAWING FUNCTION
# ============================================================

def add_panel(ax, panel):

    variable = panel["variable"]

    bloodstream = pd.to_numeric(
        df.loc[
            df["Analysis_Group"] == GROUP_B,
            variable
        ],
        errors="raise"
    ).to_numpy()

    carriage = pd.to_numeric(
        df.loc[
            df["Analysis_Group"] == GROUP_C,
            variable
        ],
        errors="raise"
    ).to_numpy()

    if len(bloodstream) != 112:
        raise SystemExit(
            f"{variable}: expected 112 bloodstream isolates; "
            f"found {len(bloodstream)}"
        )

    if len(carriage) != 77:
        raise SystemExit(
            f"{variable}: expected 77 carriage isolates; "
            f"found {len(carriage)}"
        )

    data = [
        bloodstream,
        carriage
    ]

    positions = [
        1,
        2
    ]

    colors = [
        COLOR_B,
        COLOR_C
    ]


    # ========================================================
    # RAW DATA POINTS
    # ========================================================

    for position, values, color in zip(
        positions,
        data,
        colors
    ):

        jitter = rng.normal(
            loc=0,
            scale=0.055,
            size=len(values)
        )

        ax.scatter(
            np.full(
                len(values),
                position
            ) + jitter,
            values,
            s=22,
            alpha=0.34,
            color=color,
            edgecolors="none",
            zorder=2
        )


    # ========================================================
    # TUKEY BOXPLOT
    # ========================================================

    boxplot = ax.boxplot(
        data,
        positions=positions,
        widths=0.46,
        patch_artist=True,

        # conventional Tukey whiskers
        whis=1.5,

        # raw points are already plotted
        showfliers=False,

        medianprops={
            "color": "#111111",
            "linewidth": 2.2
        },

        boxprops={
            "linewidth": 1.4,
            "edgecolor": "#333333"
        },

        whiskerprops={
            "linewidth": 1.35,
            "color": "#333333"
        },

        capprops={
            "linewidth": 1.35,
            "color": "#333333"
        },

        zorder=3
    )

    for patch, color in zip(
        boxplot["boxes"],
        colors
    ):
        patch.set_facecolor(
            color
        )

        patch.set_alpha(
            0.24
        )


    # ========================================================
    # X AXIS
    # ========================================================

    ax.set_xticks(
        positions
    )

    ax.set_xticklabels(
        [
            "Bloodstream/\ninvasive",
            "Intestinal\ncarriage"
        ],
        fontsize=10
    )

    ax.tick_params(
        axis="x",
        pad=8
    )


    # ========================================================
    # SAMPLE SIZE LABELS
    # ========================================================

    # Deliberately placed below category labels.
    # clip_on=False prevents them being cut off.

    ax.text(
        1,
        -0.205,
        f"n = {len(bloodstream)}",
        transform=ax.get_xaxis_transform(),
        ha="center",
        va="top",
        fontsize=8.5,
        color="#555555",
        clip_on=False
    )

    ax.text(
        2,
        -0.205,
        f"n = {len(carriage)}",
        transform=ax.get_xaxis_transform(),
        ha="center",
        va="top",
        fontsize=8.5,
        color="#555555",
        clip_on=False
    )


    # ========================================================
    # Y AXIS
    # ========================================================

    ax.set_ylabel(
        panel["ylabel"],
        fontsize=11,
        labelpad=8
    )

    ax.tick_params(
        axis="y",
        labelsize=10
    )


    # ========================================================
    # TITLE
    # ========================================================

    ax.set_title(
        panel["title"],
        fontsize=12.5,
        fontweight="semibold",
        pad=18
    )


    # ========================================================
    # PANEL LETTER
    # ========================================================

    ax.text(
        -0.115,
        1.075,
        panel["letter"],
        transform=ax.transAxes,
        fontsize=15.5,
        fontweight="bold",
        ha="left",
        va="top",
        clip_on=False
    )


    # ========================================================
    # STATISTICAL ANNOTATION
    # ========================================================

    stats_row = stats_lookup[
        panel["stats_endpoint"]
    ]

    q_text = fmt_q(
        stats_row["BH_FDR_q"]
    )

    rbc = float(
        stats_row[
            "Rank_Biserial_Correlation"
        ]
    )

    annotation = (
        f"{q_text}\n"
        f"RBC = {rbc:.3f}"
    )

    # Bare annotation:
    # no bbox, no border, no background.

    ax.text(
        0.98,
        0.96,
        annotation,
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=9.5,
        color="#222222",
        linespacing=1.20,
        zorder=5
    )


    # ========================================================
    # GRID + SPINES
    # ========================================================

    ax.set_axisbelow(
        True
    )

    ax.yaxis.grid(
        True,
        linewidth=0.65,
        color="#BFBFBF",
        alpha=0.28
    )

    ax.xaxis.grid(
        False
    )

    ax.spines[
        "top"
    ].set_visible(
        False
    )

    ax.spines[
        "right"
    ].set_visible(
        False
    )

    ax.spines[
        "left"
    ].set_linewidth(
        1.0
    )

    ax.spines[
        "bottom"
    ].set_linewidth(
        1.0
    )


    # ========================================================
    # Y LIMIT WITH HEADROOM
    # ========================================================

    ymin, ymax = ax.get_ylim()

    if ymin > 0:
        ymin = 0

    y_range = (
        ymax - ymin
    )

    extra = max(
        y_range * 0.09,
        0.6
    )

    ax.set_ylim(
        ymin,
        ymax + extra
    )


    # ========================================================
    # SUMMARY OUTPUT
    # ========================================================

    return {
        "Panel":
            panel["letter"],

        "Endpoint":
            panel["title"],

        "Bloodstream_n":
            len(bloodstream),

        "Bloodstream_median":
            np.median(
                bloodstream
            ),

        "Bloodstream_Q1":
            np.quantile(
                bloodstream,
                0.25
            ),

        "Bloodstream_Q3":
            np.quantile(
                bloodstream,
                0.75
            ),

        "Carriage_n":
            len(carriage),

        "Carriage_median":
            np.median(
                carriage
            ),

        "Carriage_Q1":
            np.quantile(
                carriage,
                0.25
            ),

        "Carriage_Q3":
            np.quantile(
                carriage,
                0.75
            ),

        "RBC":
            rbc,

        "FDR_q":
            float(
                stats_row[
                    "BH_FDR_q"
                ]
            ),
    }


# ============================================================
# GLOBAL FIGURE STYLE
# ============================================================

plt.rcParams.update({

    "font.family":
        "DejaVu Sans",

    "axes.linewidth":
        1.0,

    "figure.facecolor":
        "white",

    "axes.facecolor":
        "white",

    "savefig.facecolor":
        "white",

    "pdf.fonttype":
        42,

    "ps.fonttype":
        42,

    "svg.fonttype":
        "none",
})


# ============================================================
# CREATE FIGURE
# ============================================================

fig, axes = plt.subplots(
    2,
    2,
    figsize=(
        11.2,
        9.0
    )
)

axes = axes.flatten()

summary_rows = []

for ax, panel in zip(
    axes,
    panels
):

    result = add_panel(
        ax,
        panel
    )

    summary_rows.append(
        result
    )


# ============================================================
# PANEL SPACING
# ============================================================

fig.subplots_adjust(

    # room for y labels
    left=0.10,

    right=0.98,

    # extra room for category + n labels
    bottom=0.12,

    top=0.94,

    # horizontal panel spacing
    wspace=0.30,

    # larger vertical spacing prevents
    # bottom labels of A/B colliding with C/D
    hspace=0.50
)


# ============================================================
# EXPORT
# ============================================================

fig.savefig(
    OUT_PNG,
    dpi=600,
    bbox_inches="tight",
    pad_inches=0.12
)

fig.savefig(
    OUT_SVG,
    bbox_inches="tight",
    pad_inches=0.12
)

fig.savefig(
    OUT_PDF,
    bbox_inches="tight",
    pad_inches=0.12
)

plt.close(
    fig
)


# ============================================================
# WRITE NUMERIC SUMMARY
# ============================================================

pd.DataFrame(
    summary_rows
).to_csv(
    OUT_SUM,
    sep="\t",
    index=False
)


# ============================================================
# REPORT
# ============================================================

print("DONE")
print(
    "PNG    :",
    OUT_PNG
)
print(
    "SVG    :",
    OUT_SVG
)
print(
    "PDF    :",
    OUT_PDF
)
print(
    "Summary:",
    OUT_SUM
)
