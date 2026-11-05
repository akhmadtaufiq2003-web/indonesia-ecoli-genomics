#!/usr/bin/env python3
from pathlib import Path
import csv, re
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"
META = ROOT / "00_metadata" / "final_cohort_189.tsv"
MOBDIR = ROOT / "24_mobilome_189" / "mob_recon"
OUTDIR = ROOT / "24_mobilome_189" / "consolidated"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_CONTIG = OUTDIR / "mob_recon_contig_report_189.tsv"
OUT_ISO = OUTDIR / "mob_recon_isolate_summary_189.tsv"
OUT_REP = OUTDIR / "mob_recon_replicon_long_189.tsv"
OUT_MOB = OUTDIR / "mob_recon_mobility_long_189.tsv"
OUT_SCHEMA = OUTDIR / "mob_recon_schema_audit.txt"
OUT_AUDIT = OUTDIR / "mob_recon_consolidation_audit.txt"

MISSING = {"", "-", "NA", "N/A", "None", "none", "nan", "NaN"}

def norm(s):
    return re.sub(r"[^a-z0-9]+", "_", str(s).strip().lower()).strip("_")

def read_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        rows = list(r)
        return r.fieldnames or [], rows

def first_col(fields, candidates):
    fmap = {norm(x): x for x in fields}
    for x in candidates:
        if norm(x) in fmap:
            return fmap[norm(x)]
    return None

def split_multi(v):
    if v is None:
        return []
    s = str(v).strip()
    if s in MISSING:
        return []
    return [x.strip() for x in re.split(r"[;,|]+", s) if x.strip() and x.strip() not in MISSING]

# metadata
mfields, mrows = read_tsv(META)
acc_col = first_col(mfields, ["Experiment_Accession","Experiment accession","Experiment","Accession"])
if not acc_col:
    raise SystemExit("No accession column found in final_cohort_189.tsv")

meta = {}
for r in mrows:
    acc = str(r.get(acc_col,"")).strip()
    if acc:
        meta[acc] = r

accessions = list(meta)
carry = [c for c in ["Master_ID","Analysis_Group","Phylogroup","ST","Serotype"] if c in mfields]

# parse reports
all_rows = []
schema_counter = Counter()
missing, empty = [], []
report_fields = {}

for acc in accessions:
    p = MOBDIR / acc / "contig_report.txt"
    if not p.exists():
        missing.append(acc)
        continue
    if p.stat().st_size == 0:
        empty.append(acc)
        continue
    fields, rows = read_tsv(p)
    report_fields[acc] = fields
    schema_counter[tuple(fields)] += 1
    for r in rows:
        out = {"Experiment_Accession": acc}
        for c in carry:
            out[c] = meta[acc].get(c,"")
        out.update(r)
        all_rows.append(out)

if not all_rows:
    raise SystemExit("No contig_report rows found.")

union = ["Experiment_Accession"] + carry
seen = set(union)
for acc in accessions:
    for c in report_fields.get(acc, []):
        if c not in seen:
            seen.add(c)
            union.append(c)

with OUT_CONTIG.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=union, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in all_rows:
        w.writerow({c:r.get(c,"") for c in union})

raw = [c for c in union if c not in ["Experiment_Accession"] + carry]
contig_col = first_col(raw, ["contig_id","contig","contig_name"])
molecule_col = first_col(raw, ["molecule_type","molecule","sequence_type"])
rep_col = first_col(raw, ["rep_type(s)","rep_type","replicon_type(s)","replicon_type"])
repacc_col = first_col(raw, ["rep_type_accession(s)","rep_type_accession","replicon_accession(s)","replicon_accession"])
relax_col = first_col(raw, ["relaxase_type(s)","relaxase_type"])
mpf_col = first_col(raw, ["mpf_type","mpf_type(s)"])
orit_col = first_col(raw, ["orit_type(s)","orit_type"])
mobility_col = first_col(raw, ["predicted_mobility","mobility","mobility_type"])
pcluster_col = first_col(raw, ["primary_cluster_id","primary_cluster"])
scluster_col = first_col(raw, ["secondary_cluster_id","secondary_cluster"])

rep_long, mob_long = [], []

for r in all_rows:
    acc = r["Experiment_Accession"]
    contig = r.get(contig_col,"") if contig_col else ""

    reps = split_multi(r.get(rep_col,"")) if rep_col else []
    racc = split_multi(r.get(repacc_col,"")) if repacc_col else []
    for i, rep in enumerate(reps):
        rep_long.append({
            "Experiment_Accession": acc,
            "contig_id": contig,
            "replicon_type": rep,
            "replicon_accession": racc[i] if i < len(racc) else ""
        })

    if mobility_col:
        for mob in split_multi(r.get(mobility_col,"")):
            mob_long.append({
                "Experiment_Accession": acc,
                "contig_id": contig,
                "predicted_mobility": mob
            })

with OUT_REP.open("w", encoding="utf-8", newline="") as f:
    fields = ["Experiment_Accession","contig_id","replicon_type","replicon_accession"]
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader(); w.writerows(rep_long)

with OUT_MOB.open("w", encoding="utf-8", newline="") as f:
    fields = ["Experiment_Accession","contig_id","predicted_mobility"]
    w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
    w.writeheader(); w.writerows(mob_long)

byacc = defaultdict(list)
for r in all_rows:
    byacc[r["Experiment_Accession"]].append(r)

iso_fields = ["Experiment_Accession"] + carry + [
    "contig_report_present","n_contig_report_rows","n_plasmid_fasta_files",
    "n_plasmid_classified_contigs","n_chromosome_classified_contigs",
    "n_unclassified_molecule_contigs","n_distinct_replicon_types","replicon_types",
    "n_distinct_mobility_types","mobility_types","n_distinct_relaxase_types",
    "relaxase_types","n_distinct_mpf_types","mpf_types","n_distinct_orit_types",
    "orit_types","n_primary_clusters","n_secondary_clusters"
]

iso_rows = []
for acc in accessions:
    rr = byacc.get(acc,[])
    pfastas = list((MOBDIR/acc).glob("plasmid_*.fasta"))

    mcnt = Counter()
    if molecule_col:
        for r in rr:
            v = str(r.get(molecule_col,"")).strip().lower()
            if "plasmid" in v:
                mcnt["plasmid"] += 1
            elif "chrom" in v:
                mcnt["chromosome"] += 1
            else:
                mcnt["unclassified"] += 1

    reps = sorted(set(x for r in rr for x in (split_multi(r.get(rep_col,"")) if rep_col else [])))
    mobs = sorted(set(x for r in rr for x in (split_multi(r.get(mobility_col,"")) if mobility_col else [])))
    relax = sorted(set(x for r in rr for x in (split_multi(r.get(relax_col,"")) if relax_col else [])))
    mpfs = sorted(set(x for r in rr for x in (split_multi(r.get(mpf_col,"")) if mpf_col else [])))
    orits = sorted(set(x for r in rr for x in (split_multi(r.get(orit_col,"")) if orit_col else [])))
    pclus = sorted(set(str(r.get(pcluster_col,"")).strip() for r in rr if pcluster_col and str(r.get(pcluster_col,"")).strip() not in MISSING))
    sclus = sorted(set(str(r.get(scluster_col,"")).strip() for r in rr if scluster_col and str(r.get(scluster_col,"")).strip() not in MISSING))

    out = {
        "Experiment_Accession": acc,
        "contig_report_present": int(bool(rr)),
        "n_contig_report_rows": len(rr),
        "n_plasmid_fasta_files": len(pfastas),
        "n_plasmid_classified_contigs": mcnt.get("plasmid",0) if molecule_col else "",
        "n_chromosome_classified_contigs": mcnt.get("chromosome",0) if molecule_col else "",
        "n_unclassified_molecule_contigs": mcnt.get("unclassified",0) if molecule_col else "",
        "n_distinct_replicon_types": len(reps),
        "replicon_types": ";".join(reps),
        "n_distinct_mobility_types": len(mobs),
        "mobility_types": ";".join(mobs),
        "n_distinct_relaxase_types": len(relax),
        "relaxase_types": ";".join(relax),
        "n_distinct_mpf_types": len(mpfs),
        "mpf_types": ";".join(mpfs),
        "n_distinct_orit_types": len(orits),
        "orit_types": ";".join(orits),
        "n_primary_clusters": len(pclus),
        "n_secondary_clusters": len(sclus),
    }
    for c in carry:
        out[c] = meta[acc].get(c,"")
    iso_rows.append(out)

with OUT_ISO.open("w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=iso_fields, delimiter="\t")
    w.writeheader(); w.writerows(iso_rows)

with OUT_SCHEMA.open("w", encoding="utf-8") as f:
    f.write("MOB-RECON SCHEMA AUDIT\n======================\n\n")
    f.write(f"Unique contig_report schemas: {len(schema_counter)}\n\n")
    for i,(schema,n) in enumerate(schema_counter.most_common(),1):
        f.write(f"Schema {i}: {n} isolate(s)\n")
        for c in schema:
            f.write(f"  - {c}\n")
        f.write("\n")
    f.write("Detected key columns\n--------------------\n")
    for k,v in {
        "contig":contig_col,"molecule_type":molecule_col,"replicon_type":rep_col,
        "replicon_accession":repacc_col,"relaxase_type":relax_col,"mpf_type":mpf_col,
        "orit_type":orit_col,"predicted_mobility":mobility_col,
        "primary_cluster":pcluster_col,"secondary_cluster":scluster_col
    }.items():
        f.write(f"{k}: {v}\n")

with OUT_AUDIT.open("w", encoding="utf-8") as f:
    f.write("MOB-RECON CONSOLIDATION AUDIT\n=============================\n\n")
    f.write(f"Final cohort isolates: {len(accessions)}\n")
    f.write(f"Isolates with non-empty contig_report.txt: {len(byacc)}\n")
    f.write(f"Missing contig reports: {len(missing)}\n")
    f.write(f"Empty contig reports: {len(empty)}\n")
    f.write(f"Consolidated contig rows: {len(all_rows)}\n")
    f.write(f"Replicon long rows: {len(rep_long)}\n")
    f.write(f"Mobility long rows: {len(mob_long)}\n\n")

    counts = [r["n_plasmid_fasta_files"] for r in iso_rows]
    f.write(f"Isolates with >=1 reconstructed plasmid FASTA: {sum(x>0 for x in counts)}\n")
    f.write(f"Isolates with 0 reconstructed plasmid FASTA: {sum(x==0 for x in counts)}\n")
    f.write(f"Total reconstructed plasmid FASTA files: {sum(counts)}\n\n")

    if rep_col:
        f.write("Top replicon types\n------------------\n")
        for rep,n in Counter(x["replicon_type"] for x in rep_long).most_common(20):
            f.write(f"{rep}\t{n}\n")
        f.write("\n")

    if mobility_col:
        f.write("Predicted mobility types\n------------------------\n")
        for mob,n in Counter(x["predicted_mobility"] for x in mob_long).most_common():
            f.write(f"{mob}\t{n}\n")

    if missing:
        f.write("\nMissing reports\n")
        for x in missing: f.write(x+"\n")
    if empty:
        f.write("\nEmpty reports\n")
        for x in empty: f.write(x+"\n")

print("DONE")
print("Main audit :", OUT_AUDIT)
print("Schema audit:", OUT_SCHEMA)
print("Isolate table:", OUT_ISO)
print("Contig table :", OUT_CONTIG)
