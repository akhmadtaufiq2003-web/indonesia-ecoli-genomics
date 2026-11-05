#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path.home() / "THESIS_WGS"
OUTDIR = ROOT / "37_figures_sensitivity"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_PNG = OUTDIR / "Supplementary_Figure_Sensitivity_v1.png"
OUT_SVG = OUTDIR / "Supplementary_Figure_Sensitivity_v1.svg"
OUT_PDF = OUTDIR / "Supplementary_Figure_Sensitivity_v1.pdf"
OUT_TSV = OUTDIR / "Supplementary_Figure_Sensitivity_v1_data.tsv"

BLUE = "#2F5597"
ORANGE = "#D98C2B"
GREY = "#6B6B6B"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
})

records = [
    {"Section":"BioProject","Comparison":"PRJDB18396 vs PRJDB18129","Endpoint":"Integron positivity","Metric":"OR","Effect":4.682,"P":5.33386e-06},
    {"Section":"BioProject","Comparison":"PRJNA596854 vs PRJDB18129","Endpoint":"Integron positivity","Metric":"OR","Effect":1.708,"P":0.324906},

    {"Section":"BioProject","Comparison":"PRJDB18396 vs PRJDB18129","Endpoint":"Total AMR burden","Metric":"RBC","Effect":0.451,"P":4.02844e-07},
    {"Section":"BioProject","Comparison":"PRJDB18396 vs PRJDB18129","Endpoint":"Plasmid-associated ARG burden","Metric":"RBC","Effect":0.485,"P":4.28602e-08},
    {"Section":"BioProject","Comparison":"PRJDB18396 vs PRJDB18129","Endpoint":"Chromosome-associated ARG burden","Metric":"RBC","Effect":0.013,"P":0.874211},
    {"Section":"BioProject","Comparison":"PRJNA596854 vs PRJDB18129","Endpoint":"Total AMR burden","Metric":"RBC","Effect":0.211,"P":0.13846},
    {"Section":"BioProject","Comparison":"PRJNA596854 vs PRJDB18129","Endpoint":"Plasmid-associated ARG burden","Metric":"RBC","Effect":0.140,"P":0.310061},
    {"Section":"BioProject","Comparison":"PRJNA596854 vs PRJDB18129","Endpoint":"Chromosome-associated ARG burden","Metric":"RBC","Effect":0.006,"P":0.965378},

    {"Section":"Phylogroup","Comparison":"Phylogroup A","Endpoint":"Integron positivity","Metric":"OR","Effect":7.661,"P":0.00773937},
    {"Section":"Phylogroup","Comparison":"Phylogroup B1","Endpoint":"Integron positivity","Metric":"OR","Effect":3.400,"P":0.195},
    {"Section":"Phylogroup","Comparison":"Phylogroup A","Endpoint":"Total AMR burden","Metric":"RBC","Effect":0.502,"P":0.00207348},
    {"Section":"Phylogroup","Comparison":"Phylogroup A","Endpoint":"Plasmid-associated ARG burden","Metric":"RBC","Effect":0.589,"P":0.000258897},
    {"Section":"Phylogroup","Comparison":"Phylogroup A","Endpoint":"Chromosome-associated ARG burden","Metric":"RBC","Effect":-0.123,"P":0.423767},
    {"Section":"Phylogroup","Comparison":"Phylogroup B1","Endpoint":"Total AMR burden","Metric":"RBC","Effect":0.439,"P":0.06194},
    {"Section":"Phylogroup","Comparison":"Phylogroup B1","Endpoint":"Plasmid-associated ARG burden","Metric":"RBC","Effect":0.423,"P":0.071912},
    {"Section":"Phylogroup","Comparison":"Phylogroup B1","Endpoint":"Chromosome-associated ARG burden","Metric":"RBC","Effect":-0.138,"P":0.541},
]

df = pd.DataFrame(records)
df.to_csv(OUT_TSV, sep="\t", index=False)

def fmt_p(p):
    if p < 0.001:
        e = int(np.floor(np.log10(p)))
        m = p / (10 ** e)
        return rf"$p$={m:.2f}×10$^{{{e}}}$"
    return rf"$p$={p:.3f}"

def panel_letter(ax, letter):
    ax.text(-0.12, 1.05, letter, transform=ax.transAxes,
            fontsize=15.5, fontweight="bold", ha="left", va="top")

def style(ax):
    ax.grid(axis="x", alpha=0.20, linewidth=0.7)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9.5)

fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
axA, axB, axC, axD = axes.flatten()

# A: BioProject OR
sub = df[(df.Section=="BioProject") & (df.Metric=="OR")].copy()
labels = ["PRJDB18396 vs\nPRJDB18129", "PRJNA596854 vs\nPRJDB18129"]
vals = sub["Effect"].to_numpy()
ps = sub["P"].to_numpy()
y = np.arange(len(vals))[::-1]

axA.scatter(vals, y, s=70, color=[BLUE, ORANGE], zorder=3)
axA.axvline(1, color=GREY, linestyle="--", linewidth=1)
for xi, yi, p in zip(vals, y, ps):
    axA.text(xi*1.05, yi, f"OR={xi:.2f}  {fmt_p(p)}", va="center", fontsize=9.2)

axA.set_xscale("log")
axA.set_yticks(y, labels)
axA.set_xlabel("Odds ratio for integron positivity", fontsize=10.5)
axA.set_title("BioProject-stratified integron positivity", fontsize=12.5, fontweight="semibold", pad=12)
axA.set_xlim(0.8, 10)
panel_letter(axA, "A")
style(axA)

# B: BioProject RBC
sub = df[(df.Section=="BioProject") & (df.Metric=="RBC")].copy()
endpoints = ["Total AMR burden", "Plasmid-associated ARG burden", "Chromosome-associated ARG burden"]
comparisons = ["PRJDB18396 vs PRJDB18129", "PRJNA596854 vs PRJDB18129"]
ybase = np.arange(len(endpoints))[::-1]
offset = 0.13

for j, comp in enumerate(comparisons):
    ss = sub[sub.Comparison==comp].set_index("Endpoint").loc[endpoints]
    yy = ybase + (offset if j==0 else -offset)
    color = BLUE if j==0 else ORANGE
    axB.scatter(ss["Effect"], yy, s=58, color=color, label=comp, zorder=3)
    for xi, yi, p in zip(ss["Effect"], yy, ss["P"]):
        axB.text(xi + 0.025, yi, f"{xi:.3f} ({fmt_p(p)})", va="center", fontsize=8.2)

axB.axvline(0, color=GREY, linestyle="--", linewidth=1)
axB.set_yticks(ybase, ["Total AMR", "Plasmid-associated ARG", "Chromosome-associated ARG"])
axB.set_xlabel("Rank-biserial correlation (RBC)", fontsize=10.5)
axB.set_title("BioProject-stratified burden effects", fontsize=12.5, fontweight="semibold", pad=12)
axB.set_xlim(-0.08, 0.75)
axB.legend(frameon=False, fontsize=8.4, loc="lower right")
panel_letter(axB, "B")
style(axB)

# C: Phylogroup OR
sub = df[(df.Section=="Phylogroup") & (df.Metric=="OR")].copy()
labels = ["Phylogroup A", "Phylogroup B1"]
vals = sub["Effect"].to_numpy()
ps = sub["P"].to_numpy()
y = np.arange(len(vals))[::-1]

axC.scatter(vals, y, s=70, color=[BLUE, ORANGE], zorder=3)
axC.axvline(1, color=GREY, linestyle="--", linewidth=1)
for xi, yi, p in zip(vals, y, ps):
    axC.text(xi*1.05, yi, f"OR={xi:.2f}  {fmt_p(p)}", va="center", fontsize=9.2)

axC.set_xscale("log")
axC.set_yticks(y, labels)
axC.set_xlabel("Odds ratio for integron positivity", fontsize=10.5)
axC.set_title("Within-phylogroup integron positivity", fontsize=12.5, fontweight="semibold", pad=12)
axC.set_xlim(0.8, 12)
panel_letter(axC, "C")
style(axC)

# D: Phylogroup RBC
sub = df[(df.Section=="Phylogroup") & (df.Metric=="RBC")].copy()
comparisons = ["Phylogroup A", "Phylogroup B1"]

for j, comp in enumerate(comparisons):
    ss = sub[sub.Comparison==comp].set_index("Endpoint").loc[endpoints]
    yy = ybase + (offset if j==0 else -offset)
    color = BLUE if j==0 else ORANGE
    axD.scatter(ss["Effect"], yy, s=58, color=color, label=comp, zorder=3)
    for xi, yi, p in zip(ss["Effect"], yy, ss["P"]):
        axD.text(xi + 0.025, yi, f"{xi:.3f} ({fmt_p(p)})", va="center", fontsize=8.2)

axD.axvline(0, color=GREY, linestyle="--", linewidth=1)
axD.set_yticks(ybase, ["Total AMR", "Plasmid-associated ARG", "Chromosome-associated ARG"])
axD.set_xlabel("Rank-biserial correlation (RBC)", fontsize=10.5)
axD.set_title("Within-phylogroup burden effects", fontsize=12.5, fontweight="semibold", pad=12)
axD.set_xlim(-0.25, 0.85)
axD.legend(frameon=False, fontsize=8.4, loc="lower right")
panel_letter(axD, "D")
style(axD)

fig.subplots_adjust(left=0.14, right=0.98, bottom=0.09, top=0.94, wspace=0.36, hspace=0.38)

fig.savefig(OUT_PNG, dpi=600, bbox_inches="tight", pad_inches=0.10)
fig.savefig(OUT_SVG, bbox_inches="tight", pad_inches=0.10)
fig.savefig(OUT_PDF, bbox_inches="tight", pad_inches=0.10)
plt.close(fig)

print("DONE")
print("PNG :", OUT_PNG)
print("SVG :", OUT_SVG)
print("PDF :", OUT_PDF)
print("DATA:", OUT_TSV)
