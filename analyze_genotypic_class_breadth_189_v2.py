#!/usr/bin/env python3
"""
Genotypic resistance-class breadth analysis for 189 E. coli isolates (v2).

Purpose
-------
Quantify the breadth of acquired resistance determinants across antimicrobial
classes without labeling isolates as MDR/XDR/PDR.

Primary outputs
---------------
~/THESIS_WGS/23_resistome_189/genotypic_class_breadth_v1/
    isolate_genotypic_class_breadth.tsv
    class_breadth_by_collection.tsv
    class_breadth_by_phylogroup.tsv
    class_breadth_major_STs.tsv
    class_prevalence_by_collection.tsv
    GENOTYPIC_CLASS_BREADTH_SUMMARY_v1.txt

Definition used
---------------
- For each isolate, count distinct antimicrobial classes represented by
  AMRFinderPlus AMR hits.
- Intrinsic/near-ubiquitous determinants previously excluded from the main
  resistome interpretation (acrF, emrD, blaEC, mdtM) are excluded here too.
- Thresholds of >=3, >=5, and >=7 distinct resistance classes are reported
  only as descriptive class-breadth categories.
- No MDR/XDR/PDR classification is attempted.

Inputs
------
~/THESIS_WGS/23_resistome_189/amrfinderplus_AMR_hits_189_v2.tsv
~/THESIS_WGS/00_metadata/final_cohort_189.tsv
~/THESIS_WGS/00_metadata/tree_annotation_189.tsv
"""

from pathlib import Path
import csv, math, re
from collections import defaultdict, Counter
from statistics import median

ROOT = Path.home() / "THESIS_WGS"

HITS = ROOT / "23_resistome_189" / "amrfinderplus_AMR_hits_189_v2.tsv"
COHORT = ROOT / "00_metadata" / "final_cohort_189.tsv"
ANNOT = ROOT / "00_metadata" / "tree_annotation_189.tsv"

OUTDIR = ROOT / "23_resistome_189" / "genotypic_class_breadth_v2"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_ISO = OUTDIR / "isolate_genotypic_class_breadth.tsv"
OUT_COLL = OUTDIR / "class_breadth_by_collection.tsv"
OUT_PHYLO = OUTDIR / "class_breadth_by_phylogroup.tsv"
OUT_ST = OUTDIR / "class_breadth_major_STs.tsv"
OUT_CLASS = OUTDIR / "class_prevalence_by_collection.tsv"
OUT_SUM = OUTDIR / "GENOTYPIC_CLASS_BREADTH_SUMMARY_v2.txt"

# Keep consistent with the main resistome interpretation.
EXCLUDE_GENES = {"acrF", "emrD", "blaEC", "mdtM"}

# Keep labels readable and biologically interpretable.
# AMRFinderPlus can contain detailed class names; these are collapsed only
# where the biological category is clearly the same.
CLASS_COLLAPSE = {
    "BETA-LACTAM": "β-lactam",
    "AMINOGLYCOSIDE": "Aminoglycoside",
    "SULFONAMIDE": "Sulfonamide",
    "TRIMETHOPRIM": "Trimethoprim",
    "TETRACYCLINE": "Tetracycline",
    "QUINOLONE": "Quinolone",
    "PHENICOL": "Phenicol",
    "FOSFOMYCIN": "Fosfomycin",
    "COLISTIN": "Colistin",
    "MACROLIDE": "Macrolide",
    "LINCOSAMIDE": "Lincosamide",
    "MACROLIDE/LINCOSAMIDE/STREPTOGRAMIN": "MLS",
}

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

def canonical_class(raw):
    s = str(raw or "").strip()
    if not s:
        return ""
    return CLASS_COLLAPSE.get(s, s.title())

# ---------------------------------------------------------------------
# Load
# ---------------------------------------------------------------------
hfields, hrows = read_tsv(HITS)
cfields, crows = read_tsv(COHORT)
afields, arows = read_tsv(ANNOT)

acc_h = first_col(hfields, ["Experiment_Accession"])
gene_col = first_col(hfields, ["Element symbol", "AMR_symbol"])
class_col = first_col(hfields, ["Class", "AMR_class"])

acc_c = first_col(cfields, ["Experiment_Accession"])
group_col = first_col(cfields, ["Analysis_Group"])
master_col = first_col(cfields, ["Master_ID"])

acc_a = first_col(afields, ["Experiment_Accession"])
phylo_col = first_col(afields, ["Phylogroup"])
st_col = first_col(afields, ["ST"])
sero_col = first_col(afields, ["Serotype"])

required = [acc_h, gene_col, class_col, acc_c, group_col, acc_a, phylo_col, st_col]
if any(x is None for x in required):
    raise SystemExit(
        "Missing required column.\n"
        f"HITS={hfields}\nCOHORT={cfields}\nANNOT={afields}\n"
        f"Detected: acc_h={acc_h}, gene={gene_col}, class={class_col}, "
        f"acc_c={acc_c}, group={group_col}, acc_a={acc_a}, "
        f"phylo={phylo_col}, st={st_col}"
    )

cohort = {
    str(r.get(acc_c, "")).strip(): r
    for r in crows if str(r.get(acc_c, "")).strip()
}
annot = {
    str(r.get(acc_a, "")).strip(): r
    for r in arows if str(r.get(acc_a, "")).strip()
}

accessions = sorted(set(cohort) | set(annot))

# ---------------------------------------------------------------------
# Filter and organize AMR hits
# ---------------------------------------------------------------------
hits_by_acc = defaultdict(list)
excluded_counter = Counter()

for r in hrows:
    acc = str(r.get(acc_h, "")).strip()
    gene = str(r.get(gene_col, "")).strip()
    if gene in EXCLUDE_GENES:
        excluded_counter[gene] += 1
        continue
    if not acc:
        continue
    hits_by_acc[acc].append(r)

# ---------------------------------------------------------------------
# Isolate-level table
# ---------------------------------------------------------------------
iso_rows = []

for acc in accessions:
    rr = hits_by_acc.get(acc, [])
    classes = sorted({
        canonical_class(r.get(class_col, ""))
        for r in rr if canonical_class(r.get(class_col, ""))
    })
    genes = sorted({
        str(r.get(gene_col, "")).strip()
        for r in rr if str(r.get(gene_col, "")).strip()
    })

    cr = cohort.get(acc, {})
    ar = annot.get(acc, {})

    nclass = len(classes)

    iso_rows.append({
        "Experiment_Accession": acc,
        "Master_ID": cr.get(master_col, "") if master_col else "",
        "Analysis_Group": cr.get(group_col, ""),
        "Phylogroup": ar.get(phylo_col, ""),
        "ST": ar.get(st_col, ""),
        "Serotype": ar.get(sero_col, "") if sero_col else "",
        "n_distinct_acquired_AMR_genes": len(genes),
        "n_distinct_resistance_classes": nclass,
        "resistance_classes": ";".join(classes),
        "ge3_classes": "YES" if nclass >= 3 else "NO",
        "ge5_classes": "YES" if nclass >= 5 else "NO",
        "ge7_classes": "YES" if nclass >= 7 else "NO",
    })

iso_fields = [
    "Experiment_Accession","Master_ID","Analysis_Group","Phylogroup","ST","Serotype",
    "n_distinct_acquired_AMR_genes","n_distinct_resistance_classes",
    "resistance_classes","ge3_classes","ge5_classes","ge7_classes"
]
write_tsv(OUT_ISO, iso_fields, iso_rows)

# ---------------------------------------------------------------------
# Summary helper
# ---------------------------------------------------------------------
def summarize(var, min_n=1):
    buckets = defaultdict(list)
    for r in iso_rows:
        key = str(r.get(var, "")).strip()
        buckets[key].append(r)

    out = []
    for key, rr in sorted(buckets.items(), key=lambda x: (-len(x[1]), x[0])):
        if len(rr) < min_n:
            continue
        vals = [int(r["n_distinct_resistance_classes"]) for r in rr]
        q1, q3 = q1q3(vals)
        out.append({
            var: key,
            "n_isolates": len(rr),
            "median_classes": median(vals),
            "Q1_classes": q1,
            "Q3_classes": q3,
            "n_ge3_classes": sum(v >= 3 for v in vals),
            "pct_ge3_classes": 100 * sum(v >= 3 for v in vals) / len(vals),
            "n_ge5_classes": sum(v >= 5 for v in vals),
            "pct_ge5_classes": 100 * sum(v >= 5 for v in vals) / len(vals),
            "n_ge7_classes": sum(v >= 7 for v in vals),
            "pct_ge7_classes": 100 * sum(v >= 7 for v in vals) / len(vals),
        })
    return out

coll_rows = summarize("Analysis_Group")
phylo_rows = summarize("Phylogroup")
st_rows = summarize("ST", min_n=4)

write_tsv(OUT_COLL, list(coll_rows[0].keys()), coll_rows)
write_tsv(OUT_PHYLO, list(phylo_rows[0].keys()), phylo_rows)
write_tsv(OUT_ST, list(st_rows[0].keys()), st_rows)

# ---------------------------------------------------------------------
# Class prevalence by collection
# ---------------------------------------------------------------------
classes_all = sorted({
    cls
    for r in iso_rows
    for cls in str(r["resistance_classes"]).split(";")
    if cls
})
groups = sorted({str(r["Analysis_Group"]).strip() for r in iso_rows if str(r["Analysis_Group"]).strip()})

class_prev_rows = []
for cls in classes_all:
    for grp in groups:
        members = [r for r in iso_rows if r["Analysis_Group"] == grp]
        pos = [
            r for r in members
            if cls in set(x for x in str(r["resistance_classes"]).split(";") if x)
        ]
        class_prev_rows.append({
            "Resistance_class": cls,
            "Analysis_Group": grp,
            "n_positive": len(pos),
            "n_total": len(members),
            "prevalence_percent": 100 * len(pos) / len(members) if members else 0,
        })

write_tsv(
    OUT_CLASS,
    ["Resistance_class","Analysis_Group","n_positive","n_total","prevalence_percent"],
    class_prev_rows
)

# ---------------------------------------------------------------------
# Summary text
# ---------------------------------------------------------------------
with OUT_SUM.open("w", encoding="utf-8") as f:
    f.write("GENOTYPIC RESISTANCE-CLASS BREADTH SUMMARY v2\n")
    f.write("===========================================\n\n")

    f.write(f"Final isolates: {len(iso_rows)}\n")
    f.write(
        "Excluded intrinsic/near-ubiquitous determinants: "
        + ", ".join(sorted(EXCLUDE_GENES))
        + "\n"
    )
    f.write(
        "Excluded hit counts: "
        + "; ".join(f"{g}={n}" for g,n in sorted(excluded_counter.items()))
        + "\n\n"
    )

    f.write("Collection-level breadth\n")
    f.write("------------------------\n")
    for r in coll_rows:
        f.write(
            f"{r['Analysis_Group']}: n={r['n_isolates']}; "
            f"median classes={r['median_classes']} "
            f"(IQR {r['Q1_classes']:.2f}-{r['Q3_classes']:.2f}); "
            f">=3 classes={r['n_ge3_classes']}/{r['n_isolates']} "
            f"({r['pct_ge3_classes']:.1f}%); "
            f">=5 classes={r['n_ge5_classes']}/{r['n_isolates']} "
            f"({r['pct_ge5_classes']:.1f}%); "
            f">=7 classes={r['n_ge7_classes']}/{r['n_isolates']} "
            f"({r['pct_ge7_classes']:.1f}%)\n"
        )

    f.write("\nPhylogroup-level breadth\n")
    f.write("------------------------\n")
    for r in phylo_rows:
        f.write(
            f"{r['Phylogroup']}: n={r['n_isolates']}; "
            f"median classes={r['median_classes']} "
            f"(IQR {r['Q1_classes']:.2f}-{r['Q3_classes']:.2f}); "
            f">=3={r['pct_ge3_classes']:.1f}%\n"
        )

    f.write("\nMajor STs (n>=4)\n")
    f.write("----------------\n")
    for r in sorted(st_rows, key=lambda x: (-x["median_classes"], -x["n_isolates"], x["ST"])):
        f.write(
            f"ST{r['ST']}: n={r['n_isolates']}; "
            f"median classes={r['median_classes']} "
            f"(IQR {r['Q1_classes']:.2f}-{r['Q3_classes']:.2f}); "
            f">=3={r['pct_ge3_classes']:.1f}%; "
            f">=5={r['pct_ge5_classes']:.1f}%\n"
        )

    f.write("\nMost prevalent resistance classes overall\n")
    f.write("-----------------------------------------\n")
    overall_counter = Counter()
    for r in iso_rows:
        for cls in set(x for x in str(r["resistance_classes"]).split(";") if x):
            overall_counter[cls] += 1

    for cls, n in overall_counter.most_common():
        f.write(f"{cls}\t{n}/{len(iso_rows)} ({100*n/len(iso_rows):.1f}%)\n")

    f.write("\nInterpretation note\n")
    f.write("-------------------\n")
    f.write(
        "The >=3-class threshold is a study-defined descriptive genomic breadth "
        "indicator (gMDR-like) and is NOT equivalent to standard phenotypic MDR. "
        "No XDR or PDR classification is attempted. All collection comparisons "
        "are descriptive because collection is confounded with BioProject, "
        "sampling year, geography, and population structure.\n"
    )

print("DONE")
print("Output directory:", OUTDIR)
print("Summary:", OUT_SUM)
