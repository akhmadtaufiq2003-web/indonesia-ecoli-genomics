#!/usr/bin/env python3
from pathlib import Path
import pandas as pd
import hashlib
import re

ROOT = Path.home() / "THESIS_WGS"
META = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUTDIR = ROOT / "23_resistome_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_HITS = OUTDIR / "amrfinderplus_AMR_hits_189.tsv"
OUT_PA = OUTDIR / "amrfinderplus_AMR_gene_presence_absence_189.tsv"
OUT_SUM = OUTDIR / "amrfinderplus_AMR_isolate_summary_189.tsv"
OUT_AUDIT = OUTDIR / "amrfinderplus_AMR_consolidation_audit.txt"
OUT_CAND = OUTDIR / "amrfinderplus_candidate_files.tsv"

def sha256(path, chunk=1024*1024):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()

def norm(s):
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())

def find_col(cols, options):
    nmap = {norm(c): c for c in cols}
    for opt in options:
        k = norm(opt)
        if k in nmap:
            return nmap[k]
    return None

meta = pd.read_csv(META, sep="\t", dtype=str)

acc_col = None
for c in ["Experiment_Accession", "Experiment accession", "Run", "Accession"]:
    if c in meta.columns:
        acc_col = c
        break
if acc_col is None:
    raise SystemExit("Could not find Experiment_Accession-like column in final cohort metadata.")

accessions = meta[acc_col].dropna().astype(str).tolist()

# Search broadly for AMRFinderPlus result-like TSV/TXT files and map them to cohort accessions.
candidates = []
for p in ROOT.rglob("*"):
    if not p.is_file():
        continue
    pathlow = str(p).lower()
    if "amrfinder" not in pathlow:
        continue
    if p.suffix.lower() not in {".tsv", ".txt"}:
        continue
    if OUTDIR in p.parents:
        continue

    matched_acc = None
    pstr = str(p)
    parts = set(p.parts)
    for acc in accessions:
        if acc in parts or acc in p.name or acc in pstr:
            matched_acc = acc
            break
    if matched_acc is None:
        continue

    try:
        stat = p.stat()
        candidates.append({
            "Experiment_Accession": matched_acc,
            "path": str(p),
            "size_bytes": stat.st_size,
            "mtime": stat.st_mtime,
        })
    except OSError:
        pass

cand = pd.DataFrame(candidates)
if cand.empty:
    raise SystemExit("No AMRFinderPlus TSV/TXT candidates found.")

hashes = []
for p in cand["path"]:
    try:
        hashes.append(sha256(Path(p)))
    except Exception:
        hashes.append("")
cand["sha256"] = hashes
cand.to_csv(OUT_CAND, sep="\t", index=False)

selected_rows = []
all_hits = []
missing = []
parse_errors = []
conflicting = []

for acc in accessions:
    sub = cand[cand["Experiment_Accession"] == acc].copy()
    if sub.empty:
        missing.append(acc)
        continue

    sub["main_amrfinder"] = sub["path"].str.contains(r"/main/.+amrfinder|/main/amrfinder", regex=True)
    sub = sub.sort_values(["main_amrfinder", "size_bytes", "mtime"], ascending=[False, False, False])

    nonempty_hash = [x for x in sub["sha256"].tolist() if x]
    if len(set(nonempty_hash)) > 1:
        conflicting.append(acc)

    chosen = None
    chosen_df = None

    for _, row in sub.iterrows():
        p = Path(row["path"])
        try:
            df = pd.read_csv(p, sep="\t", dtype=str, comment="#")
            if df.shape[1] < 3:
                continue
            gene_col = find_col(df.columns, ["Gene symbol", "Gene", "Symbol"])
            type_col = find_col(df.columns, ["Element type", "Type"])
            if gene_col is None or type_col is None:
                continue
            chosen = row
            chosen_df = df
            break
        except Exception:
            continue

    if chosen is None:
        parse_errors.append(acc)
        continue

    selected_rows.append({
        "Experiment_Accession": acc,
        "selected_path": chosen["path"],
        "size_bytes": chosen["size_bytes"],
        "sha256": chosen["sha256"],
    })

    type_col = find_col(chosen_df.columns, ["Element type", "Type"])
    element = chosen_df[type_col].fillna("").astype(str).str.upper().str.strip()
    amr = chosen_df[element.eq("AMR")].copy()

    if amr.empty:
        continue

    amr.insert(0, "Experiment_Accession", acc)
    all_hits.append(amr)

selected = pd.DataFrame(selected_rows)

if all_hits:
    hits = pd.concat(all_hits, ignore_index=True)
else:
    hits = pd.DataFrame(columns=["Experiment_Accession"])

hits.to_csv(OUT_HITS, sep="\t", index=False)

if not hits.empty:
    gene_col = find_col(hits.columns, ["Gene symbol", "Gene", "Symbol"])
    class_col = find_col(hits.columns, ["Class", "Drug class"])
    subclass_col = find_col(hits.columns, ["Subclass", "Drug subclass"])
    method_col = find_col(hits.columns, ["Method"])
else:
    gene_col = class_col = subclass_col = method_col = None

if gene_col and not hits.empty:
    h2 = hits.copy()
    h2[gene_col] = h2[gene_col].fillna("").astype(str).str.strip()
    h2 = h2[h2[gene_col] != ""]
    pa = (
        h2.assign(present=1)
          .drop_duplicates(["Experiment_Accession", gene_col])
          .pivot(index="Experiment_Accession", columns=gene_col, values="present")
          .fillna(0)
          .astype(int)
    )
else:
    pa = pd.DataFrame(index=accessions)

pa = pa.reindex(accessions, fill_value=0)
pa.index.name = "Experiment_Accession"
pa.reset_index().to_csv(OUT_PA, sep="\t", index=False)

summary_rows = []
for acc in accessions:
    sub = hits[hits["Experiment_Accession"] == acc] if not hits.empty else pd.DataFrame()

    genes = []
    classes = []
    subclasses = []
    methods = []

    if not sub.empty and gene_col:
        genes = sorted(set(x for x in sub[gene_col].fillna("").astype(str).str.strip() if x))
    if not sub.empty and class_col:
        classes = sorted(set(x for x in sub[class_col].fillna("").astype(str).str.strip() if x))
    if not sub.empty and subclass_col:
        subclasses = sorted(set(x for x in sub[subclass_col].fillna("").astype(str).str.strip() if x))
    if not sub.empty and method_col:
        methods = sorted(set(x for x in sub[method_col].fillna("").astype(str).str.strip() if x))

    summary_rows.append({
        "Experiment_Accession": acc,
        "AMR_total_hits": len(sub),
        "AMR_distinct_gene_count": len(genes),
        "AMR_distinct_class_count": len(classes),
        "AMR_distinct_subclass_count": len(subclasses),
        "AMR_genes": ";".join(genes),
        "AMR_classes": ";".join(classes),
        "AMR_subclasses": ";".join(subclasses),
        "AMR_methods": ";".join(methods),
    })

summary = pd.DataFrame(summary_rows)
meta_keep = [acc_col] + [c for c in ["Master_ID", "Analysis_Group", "Phylogroup", "ST", "Serotype"] if c in meta.columns]
summary = meta[meta_keep].merge(summary, left_on=acc_col, right_on="Experiment_Accession", how="left")
if acc_col != "Experiment_Accession":
    summary = summary.drop(columns=[acc_col])
summary.to_csv(OUT_SUM, sep="\t", index=False)

with OUT_AUDIT.open("w", encoding="utf-8") as f:
    f.write("AMRFinderPlus AMR consolidation audit\n")
    f.write("=====================================\n\n")
    f.write(f"Final cohort isolates: {len(accessions)}\n")
    f.write(f"Candidate AMRFinderPlus files: {len(cand)}\n")
    f.write(f"Isolates with selected result file: {len(selected)}\n")
    f.write(f"Missing isolates: {len(missing)}\n")
    f.write(f"Parse-error isolates: {len(parse_errors)}\n")
    f.write(f"Isolates with >1 distinct candidate content: {len(conflicting)}\n")
    f.write(f"Consolidated AMR hit rows: {len(hits)}\n")
    if gene_col and not hits.empty:
        f.write(f"Distinct AMR gene symbols: {hits[gene_col].dropna().astype(str).nunique()}\n")
    if class_col and not hits.empty:
        f.write(f"Distinct AMR classes: {hits[class_col].dropna().astype(str).nunique()}\n")

    f.write("\nSelection rule:\n")
    f.write("Prefer files under a main/amrfinderplus path, then the largest/latest parseable candidate.\n")
    f.write("Only rows with Element type == AMR are retained; VIRULENCE rows are excluded.\n")

    if missing:
        f.write("\nMissing accessions:\n" + "\n".join(missing) + "\n")
    if parse_errors:
        f.write("\nParse-error accessions:\n" + "\n".join(parse_errors) + "\n")
    if conflicting:
        f.write("\nAccessions with multiple distinct candidate contents:\n" + "\n".join(conflicting) + "\n")

print("DONE")
print("Hits   :", OUT_HITS)
print("P/A    :", OUT_PA)
print("Summary:", OUT_SUM)
print("Audit  :", OUT_AUDIT)
print("Files  :", OUT_CAND)
