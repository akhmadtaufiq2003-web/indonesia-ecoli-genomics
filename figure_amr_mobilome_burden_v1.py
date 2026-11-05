#!/usr/bin/env python3

from pathlib import Path
import csv
import math
import random
from statistics import median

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

OUTDIR = ROOT / "35_figures_integron_mobilome"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTSVG = OUTDIR / "Figure_AMR_Mobilome_Burden_v1.svg"
OUTSUM = OUTDIR / "Figure_AMR_Mobilome_Burden_v1_summary.tsv"

G1 = "Bloodstream/invasive"
G0 = "Intestinal carriage"

random.seed(20261101)


# ============================================================
# Read TSV
# ============================================================

def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


master = read_tsv(MASTER)
stats = read_tsv(STATS)

if len(master) != 189:
    raise SystemExit(
        f"Expected 189 isolates; found {len(master)}"
    )


# ============================================================
# Panel definitions
# ============================================================

PANELS = [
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
        "ylabel": "Predicted plasmid-associated ARG hits",
        "stats_endpoint": "Plasmid-associated ARG burden",
    },
    {
        "letter": "C",
        "variable": "Chromosome_Associated_ARG_Hits",
        "title": "Chromosome-associated ARG burden",
        "ylabel": "Predicted chromosome-associated ARG hits",
        "stats_endpoint": "Chromosome-associated ARG burden",
    },
    {
        "letter": "D",
        "variable": "Total_Integron_Structures",
        "title": "IntegronFinder structure burden",
        "ylabel": "Integron-related structures per isolate",
        "stats_endpoint": "Total IntegronFinder structure burden",
    },
]


# ============================================================
# Helpers
# ============================================================

def quantile_type7(values, p):
    vals = sorted(values)
    n = len(vals)

    if n == 1:
        return float(vals[0])

    h = (n - 1) * p
    lo = math.floor(h)
    hi = math.ceil(h)

    if lo == hi:
        return float(vals[int(lo)])

    frac = h - lo

    return (
        vals[int(lo)]
        + frac * (
            vals[int(hi)]
            - vals[int(lo)]
        )
    )


def five_number(values):
    vals = sorted(values)

    return {
        "min": min(vals),
        "q1": quantile_type7(vals, 0.25),
        "median": median(vals),
        "q3": quantile_type7(vals, 0.75),
        "max": max(vals),
    }


def svg_escape(s):
    return (
        str(s)
        .replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
    )


def fmt_q(q):
    q = float(q)

    if q < 0.001:
        exponent = int(math.floor(math.log10(q)))
        mantissa = q / (10 ** exponent)

        return f"q = {mantissa:.2f} × 10^{exponent}"

    return f"q = {q:.3f}"


stats_lookup = {
    r["Endpoint"]: r
    for r in stats
}


# ============================================================
# Figure geometry
# ============================================================

WIDTH = 1500
HEIGHT = 1050

MARGIN_LEFT = 95
MARGIN_RIGHT = 45
MARGIN_TOP = 80
MARGIN_BOTTOM = 90

GAP_X = 90
GAP_Y = 100

PANEL_W = (
    WIDTH
    - MARGIN_LEFT
    - MARGIN_RIGHT
    - GAP_X
) / 2

PANEL_H = (
    HEIGHT
    - MARGIN_TOP
    - MARGIN_BOTTOM
    - GAP_Y
) / 2

BOX_HALF = 62
JITTER = 52


# ============================================================
# SVG primitives
# ============================================================

svg = []

svg.append(
    f'<svg xmlns="http://www.w3.org/2000/svg" '
    f'width="{WIDTH}" height="{HEIGHT}" '
    f'viewBox="0 0 {WIDTH} {HEIGHT}">'
)

svg.append(
    '<rect width="100%" height="100%" fill="white"/>'
)

svg.append("""
<style>
    text {
        font-family: Arial, Helvetica, sans-serif;
        fill: #111111;
    }

    .panel-letter {
        font-size: 30px;
        font-weight: bold;
    }

    .title {
        font-size: 23px;
        font-weight: normal;
    }

    .axis-label {
        font-size: 19px;
    }

    .tick {
        font-size: 16px;
    }

    .group-label {
        font-size: 17px;
    }

    .annotation {
        font-size: 17px;
    }

    .n-label {
        font-size: 15px;
        fill: #444444;
    }
</style>
""")


summary_rows = []


# ============================================================
# Draw panels
# ============================================================

for idx, panel in enumerate(PANELS):

    row = idx // 2
    col = idx % 2

    px = (
        MARGIN_LEFT
        + col * (PANEL_W + GAP_X)
    )

    py = (
        MARGIN_TOP
        + row * (PANEL_H + GAP_Y)
    )

    plot_left = px + 95
    plot_right = px + PANEL_W - 25

    plot_top = py + 70
    plot_bottom = py + PANEL_H - 85

    var = panel["variable"]

    vals_b = [
        float(r[var])
        for r in master
        if r["Analysis_Group"] == G1
    ]

    vals_c = [
        float(r[var])
        for r in master
        if r["Analysis_Group"] == G0
    ]

    if len(vals_b) != 112 or len(vals_c) != 77:
        raise SystemExit(
            f"Unexpected group size for {var}: "
            f"{len(vals_b)}, {len(vals_c)}"
        )

    all_vals = vals_b + vals_c

    ymax_raw = max(all_vals)

    if ymax_raw <= 5:
        step = 1
    elif ymax_raw <= 15:
        step = 2
    elif ymax_raw <= 30:
        step = 5
    else:
        step = 10

    ymax = (
        math.ceil(
            (ymax_raw * 1.18) / step
        )
        * step
    )

    if ymax == 0:
        ymax = 1

    def ycoord(v):
        frac = v / ymax

        return (
            plot_bottom
            - frac * (
                plot_bottom - plot_top
            )
        )

    x1 = (
        plot_left
        + (plot_right - plot_left) * 0.30
    )

    x2 = (
        plot_left
        + (plot_right - plot_left) * 0.72
    )

    # --------------------------------------------------------
    # Panel letter + title
    # --------------------------------------------------------

    svg.append(
        f'<text x="{px}" y="{py + 15}" '
        f'class="panel-letter">'
        f'{panel["letter"]}'
        f'</text>'
    )

    svg.append(
        f'<text x="{px + 45}" y="{py + 15}" '
        f'class="title">'
        f'{svg_escape(panel["title"])}'
        f'</text>'
    )

    # --------------------------------------------------------
    # Axes
    # --------------------------------------------------------

    svg.append(
        f'<line x1="{plot_left}" y1="{plot_top}" '
        f'x2="{plot_left}" y2="{plot_bottom}" '
        f'stroke="#111" stroke-width="1.6"/>'
    )

    svg.append(
        f'<line x1="{plot_left}" y1="{plot_bottom}" '
        f'x2="{plot_right}" y2="{plot_bottom}" '
        f'stroke="#111" stroke-width="1.6"/>'
    )

    tick_values = list(
        range(0, int(ymax) + 1, step)
    )

    for t in tick_values:

        yy = ycoord(t)

        svg.append(
            f'<line x1="{plot_left - 6}" y1="{yy}" '
            f'x2="{plot_left}" y2="{yy}" '
            f'stroke="#111" stroke-width="1.2"/>'
        )

        svg.append(
            f'<text x="{plot_left - 12}" y="{yy + 5}" '
            f'class="tick" text-anchor="end">'
            f'{t}'
            f'</text>'
        )

        if t > 0:
            svg.append(
                f'<line x1="{plot_left}" y1="{yy}" '
                f'x2="{plot_right}" y2="{yy}" '
                f'stroke="#dddddd" stroke-width="1"/>'
            )

    # --------------------------------------------------------
    # Jittered points
    # --------------------------------------------------------

    for v in vals_b:
        xx = x1 + random.uniform(-JITTER, JITTER)
        yy = ycoord(v)

        svg.append(
            f'<circle cx="{xx:.2f}" cy="{yy:.2f}" '
            f'r="3.4" fill="#4d4d4d" '
            f'fill-opacity="0.42"/>'
        )

    for v in vals_c:
        xx = x2 + random.uniform(-JITTER, JITTER)
        yy = ycoord(v)

        svg.append(
            f'<circle cx="{xx:.2f}" cy="{yy:.2f}" '
            f'r="3.4" fill="#a0a0a0" '
            f'fill-opacity="0.55"/>'
        )

    # --------------------------------------------------------
    # Boxplots
    # --------------------------------------------------------

    for xpos, values in [
        (x1, vals_b),
        (x2, vals_c),
    ]:

        s = five_number(values)

        q1y = ycoord(s["q1"])
        q3y = ycoord(s["q3"])
        medy = ycoord(s["median"])
        miny = ycoord(s["min"])
        maxy = ycoord(s["max"])

        # whisker
        svg.append(
            f'<line x1="{xpos}" y1="{maxy}" '
            f'x2="{xpos}" y2="{q3y}" '
            f'stroke="#111" stroke-width="2"/>'
        )

        svg.append(
            f'<line x1="{xpos}" y1="{q1y}" '
            f'x2="{xpos}" y2="{miny}" '
            f'stroke="#111" stroke-width="2"/>'
        )

        # caps
        svg.append(
            f'<line x1="{xpos - 25}" y1="{maxy}" '
            f'x2="{xpos + 25}" y2="{maxy}" '
            f'stroke="#111" stroke-width="2"/>'
        )

        svg.append(
            f'<line x1="{xpos - 25}" y1="{miny}" '
            f'x2="{xpos + 25}" y2="{miny}" '
            f'stroke="#111" stroke-width="2"/>'
        )

        # box
        svg.append(
            f'<rect x="{xpos - BOX_HALF}" '
            f'y="{q3y}" '
            f'width="{2 * BOX_HALF}" '
            f'height="{max(q1y - q3y, 1)}" '
            f'fill="white" '
            f'fill-opacity="0.82" '
            f'stroke="#111" stroke-width="2.2"/>'
        )

        # median
        svg.append(
            f'<line x1="{xpos - BOX_HALF}" '
            f'y1="{medy}" '
            f'x2="{xpos + BOX_HALF}" '
            f'y2="{medy}" '
            f'stroke="#111" stroke-width="3.2"/>'
        )

    # --------------------------------------------------------
    # Group labels
    # --------------------------------------------------------

    svg.append(
        f'<text x="{x1}" y="{plot_bottom + 33}" '
        f'class="group-label" text-anchor="middle">'
        f'Bloodstream/invasive'
        f'</text>'
    )

    svg.append(
        f'<text x="{x2}" y="{plot_bottom + 33}" '
        f'class="group-label" text-anchor="middle">'
        f'Intestinal carriage'
        f'</text>'
    )

    svg.append(
        f'<text x="{x1}" y="{plot_bottom + 55}" '
        f'class="n-label" text-anchor="middle">'
        f'n = 112'
        f'</text>'
    )

    svg.append(
        f'<text x="{x2}" y="{plot_bottom + 55}" '
        f'class="n-label" text-anchor="middle">'
        f'n = 77'
        f'</text>'
    )

    # --------------------------------------------------------
    # Y axis label
    # --------------------------------------------------------

    cy = (
        plot_top
        + (plot_bottom - plot_top) / 2
    )

    svg.append(
        f'<text x="{px + 15}" y="{cy}" '
        f'class="axis-label" '
        f'text-anchor="middle" '
        f'transform="rotate(-90 {px + 15} {cy})">'
        f'{svg_escape(panel["ylabel"])}'
        f'</text>'
    )

    # --------------------------------------------------------
    # Statistical annotation
    # --------------------------------------------------------

    sr = stats_lookup[
        panel["stats_endpoint"]
    ]

    qtxt = fmt_q(
        sr["BH_FDR_q"]
    )

    rbc = float(
        sr["Rank_Biserial_Correlation"]
    )

    annot = (
        f"{qtxt}; RBC = {rbc:.3f}"
    )

    svg.append(
        f'<text x="{(x1 + x2)/2}" '
        f'y="{plot_top + 7}" '
        f'class="annotation" '
        f'text-anchor="middle">'
        f'{svg_escape(annot)}'
        f'</text>'
    )

    # --------------------------------------------------------
    # Summary output
    # --------------------------------------------------------

    sb = five_number(vals_b)
    sc = five_number(vals_c)

    summary_rows.append({
        "Panel": panel["letter"],
        "Endpoint": panel["title"],
        "Bloodstream_n": len(vals_b),
        "Bloodstream_median": sb["median"],
        "Bloodstream_Q1": sb["q1"],
        "Bloodstream_Q3": sb["q3"],
        "Carriage_n": len(vals_c),
        "Carriage_median": sc["median"],
        "Carriage_Q1": sc["q1"],
        "Carriage_Q3": sc["q3"],
        "RBC": sr["Rank_Biserial_Correlation"],
        "FDR_q": sr["BH_FDR_q"],
    })


# ============================================================
# Footer note
# ============================================================

svg.append(
    f'<text x="{WIDTH/2}" y="{HEIGHT - 24}" '
    f'class="n-label" text-anchor="middle">'
    f'Boxes show median and interquartile range; points represent individual isolates.'
    f'</text>'
)

svg.append("</svg>")


# ============================================================
# Write SVG
# ============================================================

OUTSVG.write_text(
    "\n".join(svg),
    encoding="utf-8"
)


# ============================================================
# Write summary TSV
# ============================================================

fields = list(
    summary_rows[0].keys()
)

with OUTSUM.open(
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
    w.writerows(summary_rows)


print("DONE")
print("SVG    :", OUTSVG)
print("Summary:", OUTSUM)
