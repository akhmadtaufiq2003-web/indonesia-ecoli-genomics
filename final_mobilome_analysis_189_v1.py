#!/usr/bin/env python3
"""
Final publication-ready mobilome analysis for 189 E. coli isolates.

Purpose
-------
Build curated tables for the main mobilome figure and manuscript results:
A. Plasmid-associated ARG burden by collection
B. Major-ST plasmid ARG burden
C. Clinically relevant ARG localization profile
D. ARG–replicon co-localization matrix/edge table
E. ESBL / PMQR / colistin-focused summaries

Inputs
------
~/THESIS_WGS/24_mobilome_189/amr_mob_linkage_v2/amr_hits_with_mob_recon_context_189_v2.tsv
~/THESIS_WGS/24_mobilome_189/amr_mob_exploratory_v2/isolate_plasmid_ARG_burden.tsv
~/THESIS_WGS/24_mobilome_189/amr_mob_exploratory_v2/plasmid_ARG_replicon_associations.tsv

Outputs
-------
~/THESIS_WGS/24_mobilome_189/final_mobilome_analysis_v1/
    panelA_collection_burden.tsv
    panelB_major_ST_burden.tsv
    panelC_curated_ARG_localization.tsv
    panelD_ARG_replicon_edges.tsv
    panelD_ARG_replicon_matrix.tsv
    clinically_relevant_subset_summary.tsv
    isolate_curated_plasmid_ARG_burden.tsv
    FINAL_MOBILOME_ANALYSIS_SUMMARY_v1.txt

Interpretation
--------------
All outputs are descriptive. "Predicted plasmid-associated" means that an
AMRFinderPlus AMR hit maps to a contig classified as plasmid by MOB-recon.
With short-read assemblies, this is supportive in-silico evidence rather than
definitive physical plasmid localization.
"""

from pathlib import Path
import csv, re, math
from collections import Counter, defaultdict
from statistics import median

ROOT = Path.home() / "THESIS_WGS"

HITS = (
    ROOT / "24_mobilome_189" / "amr_mob_linkage_v2"
    / "amr_hits_with_mob_recon_context_189_v2.tsv"
)
ISO = (
    ROOT / "24_mobilome_189" / "amr_mob_exploratory_v2"
    / "isolate_plasmid_ARG_burden.tsv"
)
REP = (
    ROOT / "24_mobilome_189" / "amr_mob_exploratory_v2"
    / "plasmid_ARG_replicon_associations.tsv"
)

OUTDIR = ROOT / "24_mobilome_189" / "final_mobilome_analysis_v1"
OUTDIR.mkdir(parents=True, exist_ok=True)

# Curated clinically relevant determinants for the main mobilome figure.
CURATED_GENES = [
    # ESBL / beta-lactam
    "blaCTX-M-15", "blaCTX-M-27", "blaCTX-M-55",
    "blaTEM-1", "blaOXA-1", "blaCMY-2",
    # PMQR / quinolone
    "qnrS1", "aac(6')-Ib-cr5",
    # aminoglycoside
    "aac(3)-IId", "aph(3'')-Ib", "aph(6)-Id",
    "aadA1", "aadA2", "aadA5",
    # folate pathway
    "sul1", "sul2", "sul3", "dfrA14", "dfrA17",
    # tetracycline
    "tet(A)", "tet(B)",
    # macrolide/lincosamide
    "mph(A)", "lnu(F)",
    # other clinically important
    "fosA4", "mcr-1.1",
]

GENE_GROUP = {
    "blaCTX-M-15": "β-lactam",
    "blaCTX-M-27": "β-lactam",
    "blaCTX-M-55": "β-lactam",
    "blaTEM-1": "β-lactam",
    "blaOXA-1": "β-lactam",
    "blaCMY-2": "β-lactam",
    "qnrS1": "Quinolone",
    "aac(6')-Ib-cr5": "Quinolone",
    "aac(3)-IId": "Aminoglycoside",
    "aph(3'')-Ib": "Aminoglycoside",
    "aph(6)-Id": "Aminoglycoside",
    "aadA1": "Aminoglycoside",
    "aadA2": "Aminoglycoside",
    "aadA5": "Aminoglycoside",
    "sul1": "Folate pathway",
    "sul2": "Folate pathway",
    "sul3": "Folate pathway",
    "dfrA14": "Folate pathway",
    "dfrA17": "Folate pathway",
    "tet(A)": "Tetracycline",
    "tet(B)": "Tetracycline",
    "mph(A)": "Macrolide/Lincosamide",
    "lnu(F)": "Macrolide/Lincosamide",
    "fosA4": "Other",
    "mcr-1.1": "Other",
}

ESBL_SET = {"blaCTX-M-15", "blaCTX-M-27", "blaCTX-M-55"}
PMQR_SET = {"qnrS1", "aac(6')-Ib-cr5"}
COLISTIN_SET = {"mcr-1.1"}

MAJOR_ST_MIN_N = 4
EDGE_MIN_ASSOC = 2

def norm(s):
    return re.sub(r"[^a-z0-9]+", "_", str(s).strip().lower()).strip("_")

def first_col(fields, candidates):
    fmap = {norm(x): x for x in fields}
    for c in candidates:
        if norm(c) in fmap:
            return fmap[norm(c)]
    return None

def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        rows = list(r)
        return r.fieldnames or [], rows

def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def q1q3(vals):
    vals = sorted(vals)
    if not vals:
        return ("", "")
    def pct(p):
        if len(vals) == 1:
            return vals[0]
        k = (len(vals)-1) * p
        lo = math.floor(k)
        hi = math.ceil(k)
        if lo == hi:
            return vals[lo]
        return vals[lo] + (vals[hi]-vals[lo]) * (k-lo)
    return pct(0.25), pct(0.75)

def split_multi(v):
    s = str(v or "").strip()
    if not s or s in {"-", "NA", "N/A"}:
        return []
    return [x.strip() for x in re.split(r"[;,|]+", s) if x.strip() and x.strip() != "-"]

# ---------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------
hfields, hits = read_tsv(HITS)
ifields, iso = read_tsv(ISO)
rfields, rep_rows_in = read_tsv(REP)

acc_h = first_col(hfields, ["Experiment_Accession"])
gene_col = first_col(hfields, ["Element symbol", "AMR_symbol"])
loc_col = first_col(hfields, ["AMR_location_prediction"])
rep_col = first_col(hfields, ["MOB_rep_type(s)"])

acc_i = first_col(ifields, ["Experiment_Accession"])
group_col = first_col(ifields, ["Analysis_Group"])
phylo_col = first_col(ifields, ["Phylogroup"])
st_col = first_col(ifields, ["ST"])
plasmid_burden_col = first_col(ifields, ["n_distinct_plasmid_ARGs"])
chrom_burden_col = first_col(ifields, ["n_distinct_chromosome_ARGs"])

required = [
    acc_h, gene_col, loc_col,
    acc_i, group_col, phylo_col, st_col,
    plasmid_burden_col, chrom_burden_col
]
if any(x is None for x in required):
    raise SystemExit(
        "Missing required column.\n"
        f"HITS fields={hfields}\n"
        f"ISO fields={ifields}\n"
        f"Detected acc_h={acc_h}, gene={gene_col}, loc={loc_col}, "
        f"acc_i={acc_i}, group={group_col}, phylo={phylo_col}, st={st_col}, "
        f"plasmid_burden={plasmid_burden_col}, chrom_burden={chrom_burden_col}"
    )

# isolate lookup
iso_by_acc = {str(r[acc_i]).strip(): r for r in iso if str(r.get(acc_i,"")).strip()}
groups = sorted({str(r.get(group_col,"")).strip() for r in iso if str(r.get(group_col,"")).strip()})

# ---------------------------------------------------------------------
# Panel A: burden by collection
# ---------------------------------------------------------------------
panelA = []
for grp in groups:
    rr = [r for r in iso if str(r.get(group_col,"")).strip() == grp]
    pvals = [int(float(r[plasmid_burden_col])) for r in rr]
    cvals = [int(float(r[chrom_burden_col])) for r in rr]
    p1,p3 = q1q3(pvals)
    c1,c3 = q1q3(cvals)

    panelA.append({
        "Analysis_Group": grp,
        "n_isolates": len(rr),
        "median_plasmid_ARGs": median(pvals),
        "Q1_plasmid_ARGs": p1,
        "Q3_plasmid_ARGs": p3,
        "median_chromosome_ARGs": median(cvals),
        "Q1_chromosome_ARGs": c1,
        "Q3_chromosome_ARGs": c3,
        "n_with_any_plasmid_ARG": sum(v > 0 for v in pvals),
        "pct_with_any_plasmid_ARG": 100 * sum(v > 0 for v in pvals) / len(pvals),
    })

write_tsv(
    OUTDIR/"panelA_collection_burden.tsv",
    list(panelA[0].keys()),
    panelA
)

# ---------------------------------------------------------------------
# Panel B: burden by major ST
# ---------------------------------------------------------------------
st_bucket = defaultdict(list)
for r in iso:
    st = str(r.get(st_col,"")).strip()
    st_bucket[st].append(r)

panelB = []
for st, rr in sorted(st_bucket.items(), key=lambda x: (-len(x[1]), x[0])):
    if len(rr) < MAJOR_ST_MIN_N:
        continue

    pvals = [int(float(r[plasmid_burden_col])) for r in rr]
    q1,q3 = q1q3(pvals)
    groups_here = sorted({str(r.get(group_col,"")).strip() for r in rr})
    phylogroups = sorted({str(r.get(phylo_col,"")).strip() for r in rr})

    panelB.append({
        "ST": st,
        "n_isolates": len(rr),
        "Phylogroup(s)": ";".join(phylogroups),
        "Collection(s)": ";".join(groups_here),
        "median_plasmid_ARGs": median(pvals),
        "Q1_plasmid_ARGs": q1,
        "Q3_plasmid_ARGs": q3,
        "n_with_any_plasmid_ARG": sum(v > 0 for v in pvals),
        "pct_with_any_plasmid_ARG": 100 * sum(v > 0 for v in pvals) / len(pvals),
    })

write_tsv(
    OUTDIR/"panelB_major_ST_burden.tsv",
    list(panelB[0].keys()),
    panelB
)

# ---------------------------------------------------------------------
# Panel C: curated ARG localization
# ---------------------------------------------------------------------
gene_hits = defaultdict(list)
for r in hits:
    gene = str(r.get(gene_col,"")).strip()
    if gene:
        gene_hits[gene].append(r)

panelC = []
for gene in CURATED_GENES:
    rr = gene_hits.get(gene, [])
    if not rr:
        continue

    p = [r for r in rr if r.get(loc_col) == "predicted_plasmid_associated"]
    c = [r for r in rr if r.get(loc_col) == "predicted_chromosome_associated"]

    total_isolates = {str(r.get(acc_h,"")).strip() for r in rr}
    p_isolates = {str(r.get(acc_h,"")).strip() for r in p}
    c_isolates = {str(r.get(acc_h,"")).strip() for r in c}

    panelC.append({
        "ARG_group": GENE_GROUP.get(gene, "Other"),
        "AMR_gene": gene,
        "n_hits_total": len(rr),
        "n_isolates_total": len(total_isolates),
        "n_hits_plasmid_associated": len(p),
        "n_isolates_plasmid_associated": len(p_isolates),
        "n_hits_chromosome_associated": len(c),
        "n_isolates_chromosome_associated": len(c_isolates),
        "pct_hits_plasmid_associated": 100*len(p)/len(rr),
    })

write_tsv(
    OUTDIR/"panelC_curated_ARG_localization.tsv",
    [
        "ARG_group","AMR_gene","n_hits_total","n_isolates_total",
        "n_hits_plasmid_associated","n_isolates_plasmid_associated",
        "n_hits_chromosome_associated","n_isolates_chromosome_associated",
        "pct_hits_plasmid_associated"
    ],
    panelC
)

# ---------------------------------------------------------------------
# Panel D: curated ARG–replicon co-localization
# Use original hit-level table, so same-contig co-localization is explicit.
# ---------------------------------------------------------------------
edge_counts = Counter()

for r in hits:
    if r.get(loc_col) != "predicted_plasmid_associated":
        continue
    gene = str(r.get(gene_col,"")).strip()
    if gene not in CURATED_GENES:
        continue
    if not rep_col:
        continue

    reps = split_multi(r.get(rep_col,""))
    for rep in reps:
        edge_counts[(gene, rep)] += 1

edges = []
for (gene, rep), n in sorted(edge_counts.items(), key=lambda x: (-x[1], x[0][0], x[0][1])):
    if n < EDGE_MIN_ASSOC:
        continue
    edges.append({
        "ARG_group": GENE_GROUP.get(gene, "Other"),
        "AMR_gene": gene,
        "replicon_type": rep,
        "n_same_contig_associations": n,
    })

write_tsv(
    OUTDIR/"panelD_ARG_replicon_edges.tsv",
    ["ARG_group","AMR_gene","replicon_type","n_same_contig_associations"],
    edges
)

# matrix
matrix_reps = sorted({r["replicon_type"] for r in edges})
matrix_rows = []
for gene in [g for g in CURATED_GENES if any(e["AMR_gene"] == g for e in edges)]:
    row = {
        "ARG_group": GENE_GROUP.get(gene, "Other"),
        "AMR_gene": gene
    }
    for rep in matrix_reps:
        row[rep] = edge_counts.get((gene, rep), 0)
    matrix_rows.append(row)

write_tsv(
    OUTDIR/"panelD_ARG_replicon_matrix.tsv",
    ["ARG_group","AMR_gene"] + matrix_reps,
    matrix_rows
)

# ---------------------------------------------------------------------
# Clinically relevant subset summary
# ---------------------------------------------------------------------
subset_specs = [
    ("ESBL_CTX-M", ESBL_SET),
    ("PMQR", PMQR_SET),
    ("COLISTIN", COLISTIN_SET),
]

subset_rows = []
for label, geneset in subset_specs:
    rr = [r for r in hits if str(r.get(gene_col,"")).strip() in geneset]
    p = [r for r in rr if r.get(loc_col) == "predicted_plasmid_associated"]
    c = [r for r in rr if r.get(loc_col) == "predicted_chromosome_associated"]

    subset_rows.append({
        "subset": label,
        "genes": ";".join(sorted(geneset)),
        "n_hits_total": len(rr),
        "n_isolates_total": len({str(r.get(acc_h,"")).strip() for r in rr}),
        "n_hits_plasmid_associated": len(p),
        "n_isolates_plasmid_associated": len({str(r.get(acc_h,"")).strip() for r in p}),
        "n_hits_chromosome_associated": len(c),
        "n_isolates_chromosome_associated": len({str(r.get(acc_h,"")).strip() for r in c}),
        "pct_hits_plasmid_associated": 100*len(p)/len(rr) if rr else 0,
    })

write_tsv(
    OUTDIR/"clinically_relevant_subset_summary.tsv",
    list(subset_rows[0].keys()),
    subset_rows
)

# ---------------------------------------------------------------------
# Isolate-level curated plasmid ARG burden
# ---------------------------------------------------------------------
curated_by_iso = defaultdict(set)
for r in hits:
    if r.get(loc_col) != "predicted_plasmid_associated":
        continue
    gene = str(r.get(gene_col,"")).strip()
    if gene in CURATED_GENES:
        curated_by_iso[str(r.get(acc_h,"")).strip()].add(gene)

iso_curated = []
for acc, m in sorted(iso_by_acc.items()):
    gs = sorted(curated_by_iso.get(acc, set()))
    iso_curated.append({
        "Experiment_Accession": acc,
        "Analysis_Group": m.get(group_col,""),
        "Phylogroup": m.get(phylo_col,""),
        "ST": m.get(st_col,""),
        "n_curated_plasmid_ARGs": len(gs),
        "curated_plasmid_ARGs": ";".join(gs),
    })

write_tsv(
    OUTDIR/"isolate_curated_plasmid_ARG_burden.tsv",
    [
        "Experiment_Accession","Analysis_Group","Phylogroup","ST",
        "n_curated_plasmid_ARGs","curated_plasmid_ARGs"
    ],
    iso_curated
)

# ---------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------
with (OUTDIR/"FINAL_MOBILOME_ANALYSIS_SUMMARY_v1.txt").open("w", encoding="utf-8") as f:
    f.write("FINAL MOBILOME ANALYSIS SUMMARY v1\n")
    f.write("=================================\n\n")

    f.write("Panel A: collection-level plasmid ARG burden\n")
    f.write("-------------------------------------------\n")
    for r in panelA:
        f.write(
            f"{r['Analysis_Group']}: n={r['n_isolates']}; "
            f"median={r['median_plasmid_ARGs']} "
            f"(IQR {r['Q1_plasmid_ARGs']:.2f}-{r['Q3_plasmid_ARGs']:.2f}); "
            f"any plasmid ARG={r['n_with_any_plasmid_ARG']}/{r['n_isolates']} "
            f"({r['pct_with_any_plasmid_ARG']:.1f}%)\n"
        )

    f.write("\nPanel B: major STs (n>=4), ranked by median plasmid ARG burden\n")
    f.write("---------------------------------------------------------------\n")
    for r in sorted(panelB, key=lambda x: (-x["median_plasmid_ARGs"], -x["n_isolates"], x["ST"])):
        f.write(
            f"ST{r['ST']}: n={r['n_isolates']}; "
            f"median={r['median_plasmid_ARGs']} "
            f"(IQR {r['Q1_plasmid_ARGs']:.2f}-{r['Q3_plasmid_ARGs']:.2f}); "
            f"any={r['pct_with_any_plasmid_ARG']:.1f}%\n"
        )

    f.write("\nPanel C: curated ARG localization\n")
    f.write("--------------------------------\n")
    for r in sorted(panelC, key=lambda x: (-x["pct_hits_plasmid_associated"], -x["n_isolates_plasmid_associated"], x["AMR_gene"])):
        f.write(
            f"{r['AMR_gene']}: {r['n_isolates_plasmid_associated']} isolates; "
            f"{r['pct_hits_plasmid_associated']:.1f}% of hits predicted plasmid-associated\n"
        )

    f.write("\nPanel D: top curated ARG–replicon same-contig associations\n")
    f.write("---------------------------------------------------------\n")
    for r in edges[:25]:
        f.write(
            f"{r['AMR_gene']}\t{r['replicon_type']}\t"
            f"{r['n_same_contig_associations']}\n"
        )

    f.write("\nClinically relevant subsets\n")
    f.write("---------------------------\n")
    for r in subset_rows:
        f.write(
            f"{r['subset']}: {r['n_hits_total']} total hits; "
            f"{r['n_hits_plasmid_associated']} plasmid-associated "
            f"({r['pct_hits_plasmid_associated']:.1f}%); "
            f"{r['n_isolates_plasmid_associated']} isolates\n"
        )

    f.write("\nInterpretation caution\n")
    f.write("----------------------\n")
    f.write(
        "All comparisons are descriptive. Collection is confounded with BioProject, "
        "sampling year, geography, and population structure. Predicted plasmid "
        "association and ARG–replicon co-localization are inferred from short-read "
        "MOB-recon contig classifications and do not constitute direct physical "
        "validation of plasmid location or plasmid completeness.\n"
    )

print("DONE")
print("Output directory:", OUTDIR)
print("Summary:", OUTDIR/"FINAL_MOBILOME_ANALYSIS_SUMMARY_v1.txt")
