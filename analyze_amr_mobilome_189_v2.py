#!/usr/bin/env python3
"""
Exploratory AMR–mobilome analysis for 189 E. coli isolates, v2.

Fix relative to v1:
- final_cohort_189.tsv contains cohort/group metadata but not Phylogroup/ST.
- Phylogroup/ST are loaded from tree_annotation_189.tsv and merged by
  Experiment_Accession.

Inputs
------
~/THESIS_WGS/24_mobilome_189/amr_mob_linkage_v2/amr_hits_with_mob_recon_context_189_v2.tsv
~/THESIS_WGS/00_metadata/final_cohort_189.tsv
~/THESIS_WGS/00_metadata/tree_annotation_189.tsv

Outputs
-------
~/THESIS_WGS/24_mobilome_189/amr_mob_exploratory_v2/
"""

from pathlib import Path
import csv, re, math
from collections import Counter, defaultdict
from statistics import median

ROOT = Path.home() / "THESIS_WGS"
HITS = ROOT / "24_mobilome_189" / "amr_mob_linkage_v2" / "amr_hits_with_mob_recon_context_189_v2.tsv"
COHORT = ROOT / "00_metadata" / "final_cohort_189.tsv"
ANNOT = ROOT / "00_metadata" / "tree_annotation_189.tsv"
OUTDIR = ROOT / "24_mobilome_189" / "amr_mob_exploratory_v2"
OUTDIR.mkdir(parents=True, exist_ok=True)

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

def q1_q3(vals):
    vals = sorted(vals)
    if not vals:
        return ("", "")
    def percentile(p):
        if len(vals) == 1:
            return vals[0]
        k = (len(vals)-1)*p
        f = math.floor(k)
        c = math.ceil(k)
        if f == c:
            return vals[int(k)]
        return vals[f] + (vals[c]-vals[f])*(k-f)
    return percentile(0.25), percentile(0.75)

# ---------------- Load data ----------------
hfields, hits = read_tsv(HITS)
cfields, crows = read_tsv(COHORT)
afields, arows = read_tsv(ANNOT)

acc_h = first_col(hfields, ["Experiment_Accession","sample_id","Accession"])
gene_col = first_col(hfields, ["Element symbol","AMR_symbol","Gene","gene_symbol"])
class_col = first_col(hfields, ["Class","AMR_class","class"])
loc_col = first_col(hfields, ["AMR_location_prediction"])
rep_col = first_col(hfields, ["MOB_rep_type(s)"])

acc_c = first_col(cfields, ["Experiment_Accession","Experiment accession","Accession"])
group_col = first_col(cfields, ["Analysis_Group"])
master_col = first_col(cfields, ["Master_ID"])

acc_a = first_col(afields, ["Experiment_Accession","Experiment accession","Accession"])
phylo_col = first_col(afields, ["Phylogroup"])
st_col = first_col(afields, ["ST"])
serotype_col = first_col(afields, ["Serotype"])

required = [acc_h, gene_col, loc_col, acc_c, group_col, acc_a, phylo_col, st_col]
if any(x is None for x in required):
    raise SystemExit(
        "Missing required column.\n"
        f"HIT fields={hfields}\n"
        f"COHORT fields={cfields}\n"
        f"ANNOT fields={afields}\n"
        f"Detected: acc_h={acc_h}, gene={gene_col}, loc={loc_col}, "
        f"acc_c={acc_c}, group={group_col}, acc_a={acc_a}, "
        f"phylo={phylo_col}, st={st_col}"
    )

cohort = {}
for r in crows:
    acc = str(r.get(acc_c,"")).strip()
    if acc:
        cohort[acc] = r

annot = {}
for r in arows:
    acc = str(r.get(acc_a,"")).strip()
    if acc:
        annot[acc] = r

# Merge metadata
meta = {}
all_accs = sorted(set(cohort) | set(annot))
for acc in all_accs:
    cr = cohort.get(acc, {})
    ar = annot.get(acc, {})
    meta[acc] = {
        "Experiment_Accession": acc,
        "Master_ID": cr.get(master_col,"") if master_col else "",
        "Analysis_Group": cr.get(group_col,""),
        "Phylogroup": ar.get(phylo_col,""),
        "ST": ar.get(st_col,""),
        "Serotype": ar.get(serotype_col,"") if serotype_col else "",
    }

# ---------------- Isolate-level burden ----------------
by_iso = defaultdict(list)
for r in hits:
    acc = str(r.get(acc_h,"")).strip()
    by_iso[acc].append(r)

iso_rows = []
for acc in sorted(meta):
    rr = by_iso.get(acc, [])
    p = [x for x in rr if x.get(loc_col) == "predicted_plasmid_associated"]
    c = [x for x in rr if x.get(loc_col) == "predicted_chromosome_associated"]

    gp = sorted({str(x.get(gene_col,"")).strip() for x in p if str(x.get(gene_col,"")).strip()})
    gc = sorted({str(x.get(gene_col,"")).strip() for x in c if str(x.get(gene_col,"")).strip()})
    gall = sorted({str(x.get(gene_col,"")).strip() for x in rr if str(x.get(gene_col,"")).strip()})

    m = meta[acc]
    iso_rows.append({
        "Experiment_Accession": acc,
        "Master_ID": m["Master_ID"],
        "Analysis_Group": m["Analysis_Group"],
        "Phylogroup": m["Phylogroup"],
        "ST": m["ST"],
        "Serotype": m["Serotype"],
        "n_distinct_AMR_genes": len(gall),
        "n_distinct_plasmid_ARGs": len(gp),
        "n_distinct_chromosome_ARGs": len(gc),
        "plasmid_ARGs": ";".join(gp),
        "chromosome_ARGs": ";".join(gc),
    })

iso_fields = [
    "Experiment_Accession","Master_ID","Analysis_Group","Phylogroup","ST","Serotype",
    "n_distinct_AMR_genes","n_distinct_plasmid_ARGs","n_distinct_chromosome_ARGs",
    "plasmid_ARGs","chromosome_ARGs"
]
write_tsv(OUTDIR/"isolate_plasmid_ARG_burden.tsv", iso_fields, iso_rows)

def summarize_by(var, min_n=1):
    buckets = defaultdict(list)
    for r in iso_rows:
        buckets[str(r.get(var,"")).strip()].append(r)

    out = []
    for key, rr in sorted(buckets.items(), key=lambda x: (-len(x[1]), x[0])):
        if len(rr) < min_n:
            continue
        vals_p = [int(x["n_distinct_plasmid_ARGs"]) for x in rr]
        vals_c = [int(x["n_distinct_chromosome_ARGs"]) for x in rr]
        q1p,q3p = q1_q3(vals_p)
        q1c,q3c = q1_q3(vals_c)
        out.append({
            var: key,
            "n_isolates": len(rr),
            "median_distinct_plasmid_ARGs": median(vals_p),
            "IQR_plasmid_Q1": q1p,
            "IQR_plasmid_Q3": q3p,
            "median_distinct_chromosome_ARGs": median(vals_c),
            "IQR_chromosome_Q1": q1c,
            "IQR_chromosome_Q3": q3c,
            "n_isolates_with_any_plasmid_ARG": sum(v>0 for v in vals_p),
            "pct_isolates_with_any_plasmid_ARG": 100*sum(v>0 for v in vals_p)/len(vals_p),
        })
    return out

collection_rows = summarize_by("Analysis_Group")
phylo_rows = summarize_by("Phylogroup")
st_rows = summarize_by("ST", min_n=4)

for path, rows in [
    (OUTDIR/"amr_location_by_collection.tsv", collection_rows),
    (OUTDIR/"amr_location_by_phylogroup.tsv", phylo_rows),
    (OUTDIR/"amr_location_major_STs.tsv", st_rows),
]:
    if rows:
        write_tsv(path, list(rows[0].keys()), rows)

# ---------------- Gene-level localization ----------------
gene_bucket = defaultdict(list)
for r in hits:
    g = str(r.get(gene_col,"")).strip()
    if g:
        gene_bucket[g].append(r)

gene_rows = []
for gene, rr in sorted(gene_bucket.items()):
    p = [x for x in rr if x.get(loc_col)=="predicted_plasmid_associated"]
    c = [x for x in rr if x.get(loc_col)=="predicted_chromosome_associated"]
    n = len(rr)
    gene_rows.append({
        "AMR_gene": gene,
        "Class": rr[0].get(class_col,"") if class_col else "",
        "n_hits_total": n,
        "n_isolates_total": len({x.get(acc_h,"") for x in rr}),
        "n_hits_plasmid_associated": len(p),
        "n_isolates_plasmid_associated": len({x.get(acc_h,"") for x in p}),
        "n_hits_chromosome_associated": len(c),
        "n_isolates_chromosome_associated": len({x.get(acc_h,"") for x in c}),
        "pct_hits_plasmid_associated": 100*len(p)/n if n else 0,
    })

gene_fields = [
    "AMR_gene","Class","n_hits_total","n_isolates_total",
    "n_hits_plasmid_associated","n_isolates_plasmid_associated",
    "n_hits_chromosome_associated","n_isolates_chromosome_associated",
    "pct_hits_plasmid_associated"
]
write_tsv(OUTDIR/"amr_gene_location_summary.tsv", gene_fields, gene_rows)

# ---------------- Plasmid ARG prevalence by collection ----------------
groups = sorted({r["Analysis_Group"] for r in iso_rows if r["Analysis_Group"]})
prev_rows = []

for gene in sorted(gene_bucket):
    for grp in groups:
        members = {r["Experiment_Accession"] for r in iso_rows if r["Analysis_Group"]==grp}
        positives = {
            str(x.get(acc_h,"")).strip()
            for x in gene_bucket[gene]
            if x.get(loc_col)=="predicted_plasmid_associated"
            and str(x.get(acc_h,"")).strip() in members
        }
        prev_rows.append({
            "AMR_gene": gene,
            "Analysis_Group": grp,
            "n_positive": len(positives),
            "n_total": len(members),
            "prevalence_percent": 100*len(positives)/len(members) if members else 0,
        })

write_tsv(
    OUTDIR/"plasmid_ARG_prevalence_by_collection.tsv",
    ["AMR_gene","Analysis_Group","n_positive","n_total","prevalence_percent"],
    prev_rows
)

# ---------------- Plasmid-associated class prevalence ----------------
class_bucket = defaultdict(list)
for r in hits:
    if r.get(loc_col)=="predicted_plasmid_associated":
        cls = str(r.get(class_col,"")).strip() if class_col else ""
        if cls:
            class_bucket[cls].append(r)

class_rows = []
for cls, rr in sorted(class_bucket.items()):
    for grp in groups:
        members = {r["Experiment_Accession"] for r in iso_rows if r["Analysis_Group"]==grp}
        pos = {
            str(x.get(acc_h,"")).strip()
            for x in rr if str(x.get(acc_h,"")).strip() in members
        }
        class_rows.append({
            "AMR_class": cls,
            "Analysis_Group": grp,
            "n_positive_isolates": len(pos),
            "n_total": len(members),
            "prevalence_percent": 100*len(pos)/len(members) if members else 0,
        })

write_tsv(
    OUTDIR/"plasmid_ARG_class_by_collection.tsv",
    ["AMR_class","Analysis_Group","n_positive_isolates","n_total","prevalence_percent"],
    class_rows
)

# ---------------- ARG x replicon associations ----------------
rep_gene = Counter()
if rep_col:
    for r in hits:
        if r.get(loc_col)!="predicted_plasmid_associated":
            continue
        gene = str(r.get(gene_col,"")).strip()
        reps = str(r.get(rep_col,"")).strip()
        if not gene or not reps or reps in {"-","NA","N/A"}:
            continue
        for rep in [x.strip() for x in re.split(r"[;,|]+", reps) if x.strip() and x.strip() != "-"]:
            rep_gene[(gene,rep)] += 1

rep_rows = [
    {"AMR_gene":g,"replicon_type":rep,"n_hit_associations":n}
    for (g,rep),n in sorted(rep_gene.items(), key=lambda x:(-x[1],x[0][0],x[0][1]))
]
write_tsv(
    OUTDIR/"plasmid_ARG_replicon_associations.tsv",
    ["AMR_gene","replicon_type","n_hit_associations"],
    rep_rows
)

# ---------------- Summary ----------------
overall_p_hits = sum(r.get(loc_col)=="predicted_plasmid_associated" for r in hits)
overall_c_hits = sum(r.get(loc_col)=="predicted_chromosome_associated" for r in hits)
genes_p = {str(r.get(gene_col,"")).strip() for r in hits if r.get(loc_col)=="predicted_plasmid_associated" and str(r.get(gene_col,"")).strip()}
genes_c = {str(r.get(gene_col,"")).strip() for r in hits if r.get(loc_col)=="predicted_chromosome_associated" and str(r.get(gene_col,"")).strip()}

with (OUTDIR/"AMR_MOB_EXPLORATORY_SUMMARY_v2.txt").open("w", encoding="utf-8") as f:
    f.write("AMR–MOBILOME EXPLORATORY SUMMARY v2\n")
    f.write("=================================\n\n")
    f.write(f"Final isolates represented: {len(iso_rows)}\n")
    f.write(f"AMR hit rows: {len(hits)}\n")
    f.write(f"Predicted plasmid-associated AMR hits: {overall_p_hits}\n")
    f.write(f"Predicted chromosome-associated AMR hits: {overall_c_hits}\n")
    f.write(f"Distinct AMR genes with >=1 plasmid-associated hit: {len(genes_p)}\n")
    f.write(f"Distinct AMR genes with >=1 chromosome-associated hit: {len(genes_c)}\n\n")

    f.write("Plasmid ARG burden by collection\n")
    f.write("-------------------------------\n")
    for r in collection_rows:
        f.write(
            f"{r['Analysis_Group']}: n={r['n_isolates']}; "
            f"median plasmid ARGs={r['median_distinct_plasmid_ARGs']} "
            f"(IQR {r['IQR_plasmid_Q1']:.2f}-{r['IQR_plasmid_Q3']:.2f}); "
            f"with any plasmid ARG={r['n_isolates_with_any_plasmid_ARG']}/"
            f"{r['n_isolates']} ({r['pct_isolates_with_any_plasmid_ARG']:.1f}%)\n"
        )

    f.write("\nPlasmid ARG burden by phylogroup\n")
    f.write("--------------------------------\n")
    for r in phylo_rows:
        f.write(
            f"{r['Phylogroup']}: n={r['n_isolates']}; "
            f"median={r['median_distinct_plasmid_ARGs']} "
            f"(IQR {r['IQR_plasmid_Q1']:.2f}-{r['IQR_plasmid_Q3']:.2f})\n"
        )

    f.write("\nMajor STs (n>=4)\n")
    f.write("----------------\n")
    for r in st_rows:
        f.write(
            f"{r['ST']}: n={r['n_isolates']}; "
            f"median plasmid ARGs={r['median_distinct_plasmid_ARGs']} "
            f"(IQR {r['IQR_plasmid_Q1']:.2f}-{r['IQR_plasmid_Q3']:.2f}); "
            f"any plasmid ARG={r['pct_isolates_with_any_plasmid_ARG']:.1f}%\n"
        )

    f.write("\nTop plasmid-associated AMR genes by isolate prevalence\n")
    f.write("------------------------------------------------------\n")
    ranked = sorted(
        gene_rows,
        key=lambda r:(-r["n_isolates_plasmid_associated"], r["AMR_gene"])
    )[:20]
    for r in ranked:
        f.write(
            f"{r['AMR_gene']}\t"
            f"{r['n_isolates_plasmid_associated']} isolates\t"
            f"{r['pct_hits_plasmid_associated']:.1f}% of hits plasmid-associated\n"
        )

    f.write("\nTop ARG–replicon hit associations\n")
    f.write("--------------------------------\n")
    for r in rep_rows[:20]:
        f.write(f"{r['AMR_gene']}\t{r['replicon_type']}\t{r['n_hit_associations']}\n")

    f.write("\nInterpretation caution\n")
    f.write("----------------------\n")
    f.write(
        "All comparisons are descriptive. Collection is confounded with BioProject, "
        "sampling year, geography, and population structure. Plasmid association is "
        "predicted from short-read MOB-recon contig classification and is not direct "
        "physical validation of plasmid location.\n"
    )

print("DONE")
print("Output:", OUTDIR)
print("Summary:", OUTDIR/"AMR_MOB_EXPLORATORY_SUMMARY_v2.txt")
