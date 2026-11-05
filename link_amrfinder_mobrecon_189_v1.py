#!/usr/bin/env python3
"""
Join AMRFinderPlus AMR hits to MOB-recon contig classification for 189 E. coli isolates.

Inputs
------
~/THESIS_WGS/23_resistome_189/amrfinderplus_AMR_hits_189_v2.tsv
~/THESIS_WGS/24_mobilome_189/consolidated/mob_recon_contig_report_189.tsv

Outputs
-------
~/THESIS_WGS/24_mobilome_189/amr_mob_linkage/
    amr_hits_with_mob_recon_context_189.tsv
    amr_plasmid_associated_hits_189.tsv
    amr_chromosome_associated_hits_189.tsv
    amr_unmatched_contig_hits_189.tsv
    amr_mob_isolate_summary_189.tsv
    amr_mob_gene_summary_189.tsv
    amr_mob_linkage_audit.txt

Important interpretation
------------------------
A hit is called "predicted plasmid-associated" only when its AMRFinderPlus contig
matches a MOB-recon contig classified as plasmid. This is an in-silico prediction
from short-read assemblies and should not be described as definitive plasmid
localization.
"""

from pathlib import Path
import csv, re
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"
AMR = ROOT / "23_resistome_189" / "amrfinderplus_AMR_hits_189_v2.tsv"
MOB = ROOT / "24_mobilome_189" / "consolidated" / "mob_recon_contig_report_189.tsv"
OUTDIR = ROOT / "24_mobilome_189" / "amr_mob_linkage"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_ALL = OUTDIR / "amr_hits_with_mob_recon_context_189.tsv"
OUT_P = OUTDIR / "amr_plasmid_associated_hits_189.tsv"
OUT_C = OUTDIR / "amr_chromosome_associated_hits_189.tsv"
OUT_U = OUTDIR / "amr_unmatched_contig_hits_189.tsv"
OUT_ISO = OUTDIR / "amr_mob_isolate_summary_189.tsv"
OUT_GENE = OUTDIR / "amr_mob_gene_summary_189.tsv"
OUT_AUDIT = OUTDIR / "amr_mob_linkage_audit.txt"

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

def canon_contig(s):
    s = str(s or "").strip()
    if s.startswith(">"):
        s = s[1:]
    # AMRFinder and MOB-recon should normally share the same first-token contig ID.
    return s.split()[0] if s else ""

# ---------- read AMR ----------
amr_fields, amr_rows = read_tsv(AMR)
amr_acc = first_col(amr_fields, [
    "Experiment_Accession", "Experiment accession", "sample_id", "Sample", "Accession"
])
amr_contig = first_col(amr_fields, [
    "Contig id", "contig_id", "Contig", "contig"
])
amr_gene = first_col(amr_fields, [
    "Element symbol", "element_symbol", "Gene symbol", "gene_symbol", "Gene"
])
amr_class = first_col(amr_fields, ["Class", "class"])
amr_subclass = first_col(amr_fields, ["Subclass", "subclass"])

if not amr_acc or not amr_contig or not amr_gene:
    raise SystemExit(
        "Could not identify required AMRFinderPlus columns.\n"
        f"Fields: {amr_fields}\n"
        f"Detected accession={amr_acc}, contig={amr_contig}, gene={amr_gene}"
    )

# ---------- read MOB ----------
mob_fields, mob_rows = read_tsv(MOB)
mob_acc = first_col(mob_fields, ["Experiment_Accession", "sample_id", "Accession"])
mob_contig = first_col(mob_fields, ["contig_id", "contig"])
mob_molecule = first_col(mob_fields, ["molecule_type", "molecule"])
mob_rep = first_col(mob_fields, ["rep_type(s)", "rep_type", "replicon_type(s)"])
mob_relax = first_col(mob_fields, ["relaxase_type(s)", "relaxase_type"])
mob_mpf = first_col(mob_fields, ["mpf_type"])
mob_orit = first_col(mob_fields, ["orit_type(s)", "orit_type"])
mob_primary = first_col(mob_fields, ["primary_cluster_id", "primary_cluster"])
mob_secondary = first_col(mob_fields, ["secondary_cluster_id", "secondary_cluster"])
mob_pred = first_col(mob_fields, ["predicted_mobility", "mobility"])

if not mob_acc or not mob_contig or not mob_molecule:
    raise SystemExit(
        "Could not identify required MOB-recon columns.\n"
        f"Fields: {mob_fields}\n"
        f"Detected accession={mob_acc}, contig={mob_contig}, molecule={mob_molecule}"
    )

# index MOB by accession + contig
mob_index = {}
duplicate_keys = []
for r in mob_rows:
    key = (str(r.get(mob_acc,"")).strip(), canon_contig(r.get(mob_contig,"")))
    if not key[0] or not key[1]:
        continue
    if key in mob_index:
        duplicate_keys.append(key)
    else:
        mob_index[key] = r

# ---------- join ----------
extra_fields = [
    "MOB_match_status",
    "MOB_molecule_type",
    "MOB_rep_type(s)",
    "MOB_relaxase_type(s)",
    "MOB_mpf_type",
    "MOB_orit_type(s)",
    "MOB_predicted_mobility",
    "MOB_primary_cluster_id",
    "MOB_secondary_cluster_id",
    "AMR_location_prediction",
]
out_fields = amr_fields + [x for x in extra_fields if x not in amr_fields]

joined = []
matched = 0
unmatched = 0
loc_counts = Counter()

for r in amr_rows:
    acc = str(r.get(amr_acc,"")).strip()
    contig = canon_contig(r.get(amr_contig,""))
    mr = mob_index.get((acc, contig))

    out = dict(r)

    if mr is None:
        unmatched += 1
        location = "unmatched_contig"
        out.update({
            "MOB_match_status": "UNMATCHED",
            "MOB_molecule_type": "",
            "MOB_rep_type(s)": "",
            "MOB_relaxase_type(s)": "",
            "MOB_mpf_type": "",
            "MOB_orit_type(s)": "",
            "MOB_predicted_mobility": "",
            "MOB_primary_cluster_id": "",
            "MOB_secondary_cluster_id": "",
            "AMR_location_prediction": location,
        })
    else:
        matched += 1
        mol = str(mr.get(mob_molecule,"")).strip()
        low = mol.lower()
        if "plasmid" in low:
            location = "predicted_plasmid_associated"
        elif "chrom" in low:
            location = "predicted_chromosome_associated"
        else:
            location = "mob_recon_other_or_unclassified"

        out.update({
            "MOB_match_status": "MATCHED",
            "MOB_molecule_type": mol,
            "MOB_rep_type(s)": mr.get(mob_rep,"") if mob_rep else "",
            "MOB_relaxase_type(s)": mr.get(mob_relax,"") if mob_relax else "",
            "MOB_mpf_type": mr.get(mob_mpf,"") if mob_mpf else "",
            "MOB_orit_type(s)": mr.get(mob_orit,"") if mob_orit else "",
            "MOB_predicted_mobility": mr.get(mob_pred,"") if mob_pred else "",
            "MOB_primary_cluster_id": mr.get(mob_primary,"") if mob_primary else "",
            "MOB_secondary_cluster_id": mr.get(mob_secondary,"") if mob_secondary else "",
            "AMR_location_prediction": location,
        })

    loc_counts[location] += 1
    joined.append(out)

def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

write_rows(OUT_ALL, joined)
write_rows(OUT_P, [r for r in joined if r["AMR_location_prediction"]=="predicted_plasmid_associated"])
write_rows(OUT_C, [r for r in joined if r["AMR_location_prediction"]=="predicted_chromosome_associated"])
write_rows(OUT_U, [r for r in joined if r["AMR_location_prediction"]=="unmatched_contig"])

# ---------- isolate summaries ----------
by_iso = defaultdict(list)
for r in joined:
    by_iso[str(r.get(amr_acc,"")).strip()].append(r)

iso_fields = [
    "Experiment_Accession",
    "n_AMR_hits",
    "n_distinct_AMR_genes",
    "n_plasmid_associated_AMR_hits",
    "n_distinct_plasmid_associated_AMR_genes",
    "plasmid_associated_AMR_genes",
    "n_chromosome_associated_AMR_hits",
    "n_distinct_chromosome_associated_AMR_genes",
    "chromosome_associated_AMR_genes",
    "n_unmatched_AMR_hits",
]

iso_rows = []
for acc in sorted(by_iso):
    rr = by_iso[acc]
    genes_all = {str(x.get(amr_gene,"")).strip() for x in rr if str(x.get(amr_gene,"")).strip()}
    p = [x for x in rr if x["AMR_location_prediction"]=="predicted_plasmid_associated"]
    c = [x for x in rr if x["AMR_location_prediction"]=="predicted_chromosome_associated"]
    u = [x for x in rr if x["AMR_location_prediction"]=="unmatched_contig"]
    gp = sorted({str(x.get(amr_gene,"")).strip() for x in p if str(x.get(amr_gene,"")).strip()})
    gc = sorted({str(x.get(amr_gene,"")).strip() for x in c if str(x.get(amr_gene,"")).strip()})

    iso_rows.append({
        "Experiment_Accession": acc,
        "n_AMR_hits": len(rr),
        "n_distinct_AMR_genes": len(genes_all),
        "n_plasmid_associated_AMR_hits": len(p),
        "n_distinct_plasmid_associated_AMR_genes": len(gp),
        "plasmid_associated_AMR_genes": ";".join(gp),
        "n_chromosome_associated_AMR_hits": len(c),
        "n_distinct_chromosome_associated_AMR_genes": len(gc),
        "chromosome_associated_AMR_genes": ";".join(gc),
        "n_unmatched_AMR_hits": len(u),
    })

with OUT_ISO.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=iso_fields, delimiter="\t")
    w.writeheader()
    w.writerows(iso_rows)

# ---------- gene-level summary ----------
gene_rows = []
genes = sorted({str(r.get(amr_gene,"")).strip() for r in joined if str(r.get(amr_gene,"")).strip()})
for gene in genes:
    rr = [r for r in joined if str(r.get(amr_gene,"")).strip()==gene]
    isolates_total = {str(r.get(amr_acc,"")).strip() for r in rr}
    p = [r for r in rr if r["AMR_location_prediction"]=="predicted_plasmid_associated"]
    c = [r for r in rr if r["AMR_location_prediction"]=="predicted_chromosome_associated"]
    u = [r for r in rr if r["AMR_location_prediction"]=="unmatched_contig"]

    gene_rows.append({
        "AMR_gene": gene,
        "Class": rr[0].get(amr_class,"") if amr_class else "",
        "Subclass": rr[0].get(amr_subclass,"") if amr_subclass else "",
        "n_hits_total": len(rr),
        "n_isolates_total": len(isolates_total),
        "n_hits_predicted_plasmid_associated": len(p),
        "n_isolates_predicted_plasmid_associated": len({str(r.get(amr_acc,"")).strip() for r in p}),
        "n_hits_predicted_chromosome_associated": len(c),
        "n_isolates_predicted_chromosome_associated": len({str(r.get(amr_acc,"")).strip() for r in c}),
        "n_hits_unmatched": len(u),
    })

gene_fields = [
    "AMR_gene","Class","Subclass","n_hits_total","n_isolates_total",
    "n_hits_predicted_plasmid_associated","n_isolates_predicted_plasmid_associated",
    "n_hits_predicted_chromosome_associated","n_isolates_predicted_chromosome_associated",
    "n_hits_unmatched"
]
with OUT_GENE.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=gene_fields, delimiter="\t")
    w.writeheader()
    w.writerows(gene_rows)

# ---------- audit ----------
with OUT_AUDIT.open("w", encoding="utf-8") as f:
    f.write("AMRFINDERPLUS x MOB-RECON LINKAGE AUDIT\n")
    f.write("======================================\n\n")
    f.write(f"AMR hit rows input: {len(amr_rows)}\n")
    f.write(f"MOB contig rows input: {len(mob_rows)}\n")
    f.write(f"MOB unique accession+contig keys: {len(mob_index)}\n")
    f.write(f"MOB duplicate accession+contig keys: {len(duplicate_keys)}\n\n")
    f.write(f"AMR hits matched to MOB contigs: {matched}\n")
    f.write(f"AMR hits unmatched to MOB contigs: {unmatched}\n")
    pct = 100.0 * matched / len(amr_rows) if amr_rows else 0.0
    f.write(f"AMR hit contig-match rate: {pct:.2f}%\n\n")

    f.write("AMR location prediction counts\n")
    f.write("------------------------------\n")
    for k,n in loc_counts.most_common():
        f.write(f"{k}\t{n}\n")

    f.write("\nDistinct AMR genes by predicted location\n")
    f.write("----------------------------------------\n")
    for location in [
        "predicted_plasmid_associated",
        "predicted_chromosome_associated",
        "mob_recon_other_or_unclassified",
        "unmatched_contig"
    ]:
        gs = {str(r.get(amr_gene,"")).strip() for r in joined
              if r["AMR_location_prediction"]==location and str(r.get(amr_gene,"")).strip()}
        f.write(f"{location}\t{len(gs)}\n")

    f.write("\nInterpretation note\n")
    f.write("-------------------\n")
    f.write(
        "Predicted plasmid-associated indicates an AMRFinderPlus AMR hit located on "
        "a contig classified as plasmid by MOB-recon. With short-read assemblies, "
        "this is supportive in-silico evidence rather than definitive physical "
        "plasmid localization.\n"
    )

print("DONE")
print("Audit       :", OUT_AUDIT)
print("All hits    :", OUT_ALL)
print("Plasmid hits:", OUT_P)
print("Gene summary:", OUT_GENE)
print("Isolate summary:", OUT_ISO)
