#!/usr/bin/env python3
"""
AMRFinderPlus x MOB-recon contig linkage v2.

Key fix:
AMRFinderPlus/Bactopia contigs use IDs such as:
    gnl|Bactopia|SRX7435358_75
whereas MOB-recon rewrites FASTA headers sequentially as:
    SRX7435358_00075 ...

For Bactopia-derived AMR contigs, the numeric suffix is therefore converted
to MOB-recon's zero-padded 5-digit sequential contig identifier.

The script audits both direct and transformed matches and refuses to hide
unmatched records.
"""

from pathlib import Path
import csv, re
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"
AMR = ROOT / "23_resistome_189" / "amrfinderplus_AMR_hits_189_v2.tsv"
MOB = ROOT / "24_mobilome_189" / "consolidated" / "mob_recon_contig_report_189.tsv"
OUTDIR = ROOT / "24_mobilome_189" / "amr_mob_linkage_v2"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_ALL = OUTDIR / "amr_hits_with_mob_recon_context_189_v2.tsv"
OUT_P = OUTDIR / "amr_plasmid_associated_hits_189_v2.tsv"
OUT_C = OUTDIR / "amr_chromosome_associated_hits_189_v2.tsv"
OUT_U = OUTDIR / "amr_unmatched_contig_hits_189_v2.tsv"
OUT_ISO = OUTDIR / "amr_mob_isolate_summary_189_v2.tsv"
OUT_GENE = OUTDIR / "amr_mob_gene_summary_189_v2.tsv"
OUT_AUDIT = OUTDIR / "amr_mob_linkage_audit_v2.txt"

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

def first_token(s):
    s = str(s or "").strip()
    if s.startswith(">"):
        s = s[1:]
    return s.split()[0] if s else ""

def transform_bactopia_contig(acc, contig):
    """
    gnl|Bactopia|SRX7435358_75 -> SRX7435358_00075
    """
    s = first_token(contig)
    m = re.fullmatch(r"gnl\|Bactopia\|(.+)_([0-9]+)", s)
    if not m:
        return s, "unchanged"

    sample = m.group(1)
    idx = int(m.group(2))

    # Prefer the explicit accession from the AMR row to avoid accidental sample-name drift.
    target_acc = acc if acc else sample
    return f"{target_acc}_{idx:05d}", "bactopia_suffix_to_mobrecon_index"

# ---------- read AMR ----------
amr_fields, amr_rows = read_tsv(AMR)
amr_acc = first_col(amr_fields, ["Experiment_Accession","Experiment accession","sample_id","Sample","Accession"])
amr_contig = first_col(amr_fields, ["Contig id","contig_id","Contig","contig"])
amr_gene = first_col(amr_fields, ["Element symbol","element_symbol","Gene symbol","gene_symbol","Gene"])
amr_class = first_col(amr_fields, ["Class","class"])
amr_subclass = first_col(amr_fields, ["Subclass","subclass"])

if not amr_acc or not amr_contig or not amr_gene:
    raise SystemExit(f"Missing required AMR columns. Fields: {amr_fields}")

# ---------- read MOB ----------
mob_fields, mob_rows = read_tsv(MOB)
mob_acc = first_col(mob_fields, ["Experiment_Accession","sample_id","Accession"])
mob_contig = first_col(mob_fields, ["contig_id","contig"])
mob_molecule = first_col(mob_fields, ["molecule_type","molecule"])
mob_rep = first_col(mob_fields, ["rep_type(s)","rep_type","replicon_type(s)"])
mob_relax = first_col(mob_fields, ["relaxase_type(s)","relaxase_type"])
mob_mpf = first_col(mob_fields, ["mpf_type"])
mob_orit = first_col(mob_fields, ["orit_type(s)","orit_type"])
mob_primary = first_col(mob_fields, ["primary_cluster_id","primary_cluster"])
mob_secondary = first_col(mob_fields, ["secondary_cluster_id","secondary_cluster"])
mob_pred = first_col(mob_fields, ["predicted_mobility","mobility"])

if not mob_acc or not mob_contig or not mob_molecule:
    raise SystemExit(f"Missing required MOB columns. Fields: {mob_fields}")

mob_index = {}
dup_keys = []
for r in mob_rows:
    key = (str(r.get(mob_acc,"")).strip(), first_token(r.get(mob_contig,"")))
    if not key[0] or not key[1]:
        continue
    if key in mob_index:
        dup_keys.append(key)
    else:
        mob_index[key] = r

extra_fields = [
    "AMR_contig_original",
    "AMR_contig_mob_normalized",
    "contig_mapping_method",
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
match_method_counts = Counter()
loc_counts = Counter()

for r in amr_rows:
    acc = str(r.get(amr_acc,"")).strip()
    original = first_token(r.get(amr_contig,""))

    # Try direct first, then Bactopia->MOB transformed ID.
    direct_key = (acc, original)
    mr = mob_index.get(direct_key)
    method = "direct"

    normalized = original
    if mr is None:
        normalized, method = transform_bactopia_contig(acc, original)
        mr = mob_index.get((acc, normalized))

    out = dict(r)
    out["AMR_contig_original"] = original
    out["AMR_contig_mob_normalized"] = normalized
    out["contig_mapping_method"] = method

    if mr is None:
        out["MOB_match_status"] = "UNMATCHED"
        out["MOB_molecule_type"] = ""
        out["MOB_rep_type(s)"] = ""
        out["MOB_relaxase_type(s)"] = ""
        out["MOB_mpf_type"] = ""
        out["MOB_orit_type(s)"] = ""
        out["MOB_predicted_mobility"] = ""
        out["MOB_primary_cluster_id"] = ""
        out["MOB_secondary_cluster_id"] = ""
        location = "unmatched_contig"
    else:
        out["MOB_match_status"] = "MATCHED"
        out["MOB_molecule_type"] = mr.get(mob_molecule,"")
        out["MOB_rep_type(s)"] = mr.get(mob_rep,"") if mob_rep else ""
        out["MOB_relaxase_type(s)"] = mr.get(mob_relax,"") if mob_relax else ""
        out["MOB_mpf_type"] = mr.get(mob_mpf,"") if mob_mpf else ""
        out["MOB_orit_type(s)"] = mr.get(mob_orit,"") if mob_orit else ""
        out["MOB_predicted_mobility"] = mr.get(mob_pred,"") if mob_pred else ""
        out["MOB_primary_cluster_id"] = mr.get(mob_primary,"") if mob_primary else ""
        out["MOB_secondary_cluster_id"] = mr.get(mob_secondary,"") if mob_secondary else ""

        mol = str(mr.get(mob_molecule,"")).strip().lower()
        if "plasmid" in mol:
            location = "predicted_plasmid_associated"
        elif "chrom" in mol:
            location = "predicted_chromosome_associated"
        else:
            location = "mob_recon_other_or_unclassified"

    out["AMR_location_prediction"] = location
    joined.append(out)
    match_method_counts[method if mr is not None else "unmatched"] += 1
    loc_counts[location] += 1

def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=out_fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

write_rows(OUT_ALL, joined)
write_rows(OUT_P, [r for r in joined if r["AMR_location_prediction"]=="predicted_plasmid_associated"])
write_rows(OUT_C, [r for r in joined if r["AMR_location_prediction"]=="predicted_chromosome_associated"])
write_rows(OUT_U, [r for r in joined if r["AMR_location_prediction"]=="unmatched_contig"])

# isolate summary
by_iso = defaultdict(list)
for r in joined:
    by_iso[str(r.get(amr_acc,"")).strip()].append(r)

iso_fields = [
    "Experiment_Accession","n_AMR_hits","n_distinct_AMR_genes",
    "n_plasmid_associated_AMR_hits","n_distinct_plasmid_associated_AMR_genes",
    "plasmid_associated_AMR_genes",
    "n_chromosome_associated_AMR_hits","n_distinct_chromosome_associated_AMR_genes",
    "chromosome_associated_AMR_genes","n_unmatched_AMR_hits"
]
iso_rows = []

for acc in sorted(by_iso):
    rr = by_iso[acc]
    allgenes = {str(x.get(amr_gene,"")).strip() for x in rr if str(x.get(amr_gene,"")).strip()}
    p = [x for x in rr if x["AMR_location_prediction"]=="predicted_plasmid_associated"]
    c = [x for x in rr if x["AMR_location_prediction"]=="predicted_chromosome_associated"]
    u = [x for x in rr if x["AMR_location_prediction"]=="unmatched_contig"]
    gp = sorted({str(x.get(amr_gene,"")).strip() for x in p if str(x.get(amr_gene,"")).strip()})
    gc = sorted({str(x.get(amr_gene,"")).strip() for x in c if str(x.get(amr_gene,"")).strip()})

    iso_rows.append({
        "Experiment_Accession":acc,
        "n_AMR_hits":len(rr),
        "n_distinct_AMR_genes":len(allgenes),
        "n_plasmid_associated_AMR_hits":len(p),
        "n_distinct_plasmid_associated_AMR_genes":len(gp),
        "plasmid_associated_AMR_genes":";".join(gp),
        "n_chromosome_associated_AMR_hits":len(c),
        "n_distinct_chromosome_associated_AMR_genes":len(gc),
        "chromosome_associated_AMR_genes":";".join(gc),
        "n_unmatched_AMR_hits":len(u),
    })

with OUT_ISO.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=iso_fields, delimiter="\t")
    w.writeheader(); w.writerows(iso_rows)

# gene summary
gene_fields = [
    "AMR_gene","Class","Subclass","n_hits_total","n_isolates_total",
    "n_hits_predicted_plasmid_associated","n_isolates_predicted_plasmid_associated",
    "n_hits_predicted_chromosome_associated","n_isolates_predicted_chromosome_associated",
    "n_hits_unmatched"
]
gene_rows = []
genes = sorted({str(r.get(amr_gene,"")).strip() for r in joined if str(r.get(amr_gene,"")).strip()})

for gene in genes:
    rr = [r for r in joined if str(r.get(amr_gene,"")).strip()==gene]
    p = [r for r in rr if r["AMR_location_prediction"]=="predicted_plasmid_associated"]
    c = [r for r in rr if r["AMR_location_prediction"]=="predicted_chromosome_associated"]
    u = [r for r in rr if r["AMR_location_prediction"]=="unmatched_contig"]
    gene_rows.append({
        "AMR_gene":gene,
        "Class":rr[0].get(amr_class,"") if amr_class else "",
        "Subclass":rr[0].get(amr_subclass,"") if amr_subclass else "",
        "n_hits_total":len(rr),
        "n_isolates_total":len({str(r.get(amr_acc,"")).strip() for r in rr}),
        "n_hits_predicted_plasmid_associated":len(p),
        "n_isolates_predicted_plasmid_associated":len({str(r.get(amr_acc,"")).strip() for r in p}),
        "n_hits_predicted_chromosome_associated":len(c),
        "n_isolates_predicted_chromosome_associated":len({str(r.get(amr_acc,"")).strip() for r in c}),
        "n_hits_unmatched":len(u),
    })

with OUT_GENE.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=gene_fields, delimiter="\t")
    w.writeheader(); w.writerows(gene_rows)

# audit
matched = sum(r["MOB_match_status"]=="MATCHED" for r in joined)
unmatched = len(joined)-matched

with OUT_AUDIT.open("w", encoding="utf-8") as f:
    f.write("AMRFINDERPLUS x MOB-RECON LINKAGE AUDIT v2\n")
    f.write("=========================================\n\n")
    f.write(f"AMR hit rows input: {len(amr_rows)}\n")
    f.write(f"MOB contig rows input: {len(mob_rows)}\n")
    f.write(f"MOB unique accession+contig keys: {len(mob_index)}\n")
    f.write(f"MOB duplicate accession+contig keys: {len(dup_keys)}\n\n")
    f.write(f"AMR hits matched to MOB contigs: {matched}\n")
    f.write(f"AMR hits unmatched to MOB contigs: {unmatched}\n")
    f.write(f"AMR hit contig-match rate: {(100*matched/len(joined) if joined else 0):.2f}%\n\n")

    f.write("Contig mapping methods\n")
    f.write("----------------------\n")
    for k,n in match_method_counts.most_common():
        f.write(f"{k}\t{n}\n")

    f.write("\nAMR location prediction counts\n")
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

    if unmatched:
        f.write("\nFirst 20 unmatched examples\n")
        f.write("---------------------------\n")
        shown = 0
        for r in joined:
            if r["MOB_match_status"]=="UNMATCHED":
                f.write(
                    f"{r.get(amr_acc,'')}\t{r.get(amr_contig,'')}\t"
                    f"{r.get('AMR_contig_mob_normalized','')}\t"
                    f"{r.get(amr_gene,'')}\n"
                )
                shown += 1
                if shown >= 20:
                    break

    f.write("\nInterpretation note\n")
    f.write("-------------------\n")
    f.write(
        "Predicted plasmid-associated means that the AMRFinderPlus AMR hit maps "
        "to a contig classified as plasmid by MOB-recon. Because these are "
        "short-read assemblies, this should be interpreted as supportive "
        "in-silico evidence rather than definitive physical plasmid localization.\n"
    )

print("DONE")
print("Audit:", OUT_AUDIT)
