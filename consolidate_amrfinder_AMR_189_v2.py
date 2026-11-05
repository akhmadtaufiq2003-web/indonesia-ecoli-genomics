#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import hashlib
import re

ROOT = Path.home() / "THESIS_WGS"

META = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUTDIR = ROOT / "23_resistome_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_HITS = OUTDIR / "amrfinderplus_AMR_hits_189_v2.tsv"
OUT_PA = OUTDIR / "amrfinderplus_AMR_gene_presence_absence_189_v2.tsv"
OUT_SUM = OUTDIR / "amrfinderplus_AMR_isolate_summary_189_v2.tsv"
OUT_AUDIT = OUTDIR / "amrfinderplus_AMR_consolidation_audit_v2.txt"
OUT_SELECTED = OUTDIR / "amrfinderplus_selected_files_189_v2.tsv"

def sha256(path, chunk=1024 * 1024):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()

def normalize_col(x):
    return re.sub(r"[^a-z0-9]+", "", str(x).lower())

def resolve_col(columns, candidates):
    cmap = {normalize_col(c): c for c in columns}
    for cand in candidates:
        k = normalize_col(cand)
        if k in cmap:
            return cmap[k]
    return None

meta = pd.read_csv(META, sep="\t", dtype=str)

acc_col = resolve_col(
    meta.columns,
    ["Experiment_Accession", "Experiment accession", "Experiment", "Accession"]
)
if acc_col is None:
    raise SystemExit("ERROR: Could not resolve accession column in final_cohort_189.tsv")

accessions = meta[acc_col].dropna().astype(str).tolist()

# ------------------------------------------------------------
# Find one AMRFinderPlus TSV/TXT candidate per accession
# ------------------------------------------------------------

candidate_rows = []

for p in ROOT.rglob("*"):
    if not p.is_file():
        continue

    low = str(p).lower()

    if "amrfinder" not in low:
        continue

    if p.suffix.lower() not in {".tsv", ".txt"}:
        continue

    # Avoid parsing our own consolidated output files
    if OUTDIR in p.parents:
        continue

    matched_acc = None
    for acc in accessions:
        if acc in p.parts or acc in p.name:
            matched_acc = acc
            break

    if matched_acc is None:
        continue

    try:
        st = p.stat()
        candidate_rows.append({
            "Experiment_Accession": matched_acc,
            "path": str(p),
            "size_bytes": st.st_size,
            "mtime": st.st_mtime
        })
    except OSError:
        pass

cand = pd.DataFrame(candidate_rows)

if cand.empty:
    raise SystemExit("ERROR: No AMRFinderPlus candidate files found.")

# ------------------------------------------------------------
# Parse and select files
# Exact Bactopia/AMRFinderPlus columns observed:
# Name, Protein id, Contig id, Start, Stop, Strand,
# Element symbol, Element name, Scope, Type, Subtype,
# Class, Subclass, Method, ...
# ------------------------------------------------------------

selected_rows = []
all_amr = []
missing = []
parse_errors = []
format_errors = []
conflicting = []

for acc in accessions:

    sub = cand[cand["Experiment_Accession"] == acc].copy()

    if sub.empty:
        missing.append(acc)
        continue

    sub["main_bonus"] = sub["path"].str.contains(
        r"/main/.*/amrfinder|/main/amrfinder",
        case=False,
        regex=True
    )

    sub = sub.sort_values(
        ["main_bonus", "size_bytes", "mtime"],
        ascending=[False, False, False]
    )

    # Hash all candidates for the isolate to detect genuinely different copies
    hashes = []
    for p in sub["path"]:
        try:
            hashes.append(sha256(Path(p)))
        except Exception:
            hashes.append("")

    sub["sha256"] = hashes

    nonempty_hashes = [h for h in hashes if h]
    if len(set(nonempty_hashes)) > 1:
        conflicting.append(acc)

    chosen = None
    chosen_df = None
    resolved = None

    for _, row in sub.iterrows():

        p = Path(row["path"])

        try:
            df = pd.read_csv(
                p,
                sep="\t",
                dtype=str,
                keep_default_na=False
            )
        except Exception:
            continue

        # Resolve exact/compatible columns
        symbol_col = resolve_col(
            df.columns,
            ["Element symbol", "Gene symbol", "Gene", "Symbol"]
        )
        type_col = resolve_col(
            df.columns,
            ["Type", "Element type"]
        )
        name_col = resolve_col(
            df.columns,
            ["Element name", "Sequence name"]
        )
        class_col = resolve_col(
            df.columns,
            ["Class", "Drug class"]
        )
        subclass_col = resolve_col(
            df.columns,
            ["Subclass", "Drug subclass"]
        )
        method_col = resolve_col(
            df.columns,
            ["Method"]
        )
        scope_col = resolve_col(
            df.columns,
            ["Scope"]
        )

        if symbol_col is None or type_col is None:
            continue

        chosen = row
        chosen_df = df
        resolved = {
            "symbol_col": symbol_col,
            "type_col": type_col,
            "name_col": name_col,
            "class_col": class_col,
            "subclass_col": subclass_col,
            "method_col": method_col,
            "scope_col": scope_col
        }
        break

    if chosen is None:
        parse_errors.append(acc)
        continue

    # Keep only AMR rows
    type_series = (
        chosen_df[resolved["type_col"]]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    amr = chosen_df[type_series.eq("AMR")].copy()

    # Add provenance and normalized columns
    amr.insert(0, "Experiment_Accession", acc)

    amr["AMR_symbol"] = (
        amr[resolved["symbol_col"]]
        .astype(str)
        .str.strip()
    )

    if resolved["name_col"] is not None:
        amr["AMR_name"] = (
            amr[resolved["name_col"]]
            .astype(str)
            .str.strip()
        )
    else:
        amr["AMR_name"] = ""

    if resolved["class_col"] is not None:
        amr["AMR_class"] = (
            amr[resolved["class_col"]]
            .astype(str)
            .str.strip()
        )
    else:
        amr["AMR_class"] = ""

    if resolved["subclass_col"] is not None:
        amr["AMR_subclass"] = (
            amr[resolved["subclass_col"]]
            .astype(str)
            .str.strip()
        )
    else:
        amr["AMR_subclass"] = ""

    if resolved["method_col"] is not None:
        amr["AMR_method"] = (
            amr[resolved["method_col"]]
            .astype(str)
            .str.strip()
        )
    else:
        amr["AMR_method"] = ""

    if resolved["scope_col"] is not None:
        amr["AMR_scope"] = (
            amr[resolved["scope_col"]]
            .astype(str)
            .str.strip()
        )
    else:
        amr["AMR_scope"] = ""

    all_amr.append(amr)

    selected_rows.append({
        "Experiment_Accession": acc,
        "selected_path": chosen["path"],
        "size_bytes": chosen["size_bytes"],
        "sha256": chosen["sha256"],
        "symbol_column": resolved["symbol_col"],
        "type_column": resolved["type_col"],
        "class_column": resolved["class_col"] or "",
        "subclass_column": resolved["subclass_col"] or "",
        "method_column": resolved["method_col"] or "",
        "AMR_rows": len(amr)
    })

selected = pd.DataFrame(selected_rows)
selected.to_csv(OUT_SELECTED, sep="\t", index=False)

if all_amr:
    hits = pd.concat(all_amr, ignore_index=True)
else:
    hits = pd.DataFrame(
        columns=[
            "Experiment_Accession",
            "AMR_symbol",
            "AMR_name",
            "AMR_class",
            "AMR_subclass",
            "AMR_method",
            "AMR_scope"
        ]
    )

hits.to_csv(OUT_HITS, sep="\t", index=False)

# ------------------------------------------------------------
# Presence/absence matrix
# ------------------------------------------------------------

if not hits.empty:

    h = hits.copy()

    h["AMR_symbol"] = (
        h["AMR_symbol"]
        .astype(str)
        .str.strip()
    )

    h = h[
        (h["AMR_symbol"] != "") &
        (h["AMR_symbol"].str.upper() != "NA")
    ].copy()

    pa = (
        h.assign(present=1)
         .drop_duplicates(
             ["Experiment_Accession", "AMR_symbol"]
         )
         .pivot(
             index="Experiment_Accession",
             columns="AMR_symbol",
             values="present"
         )
         .fillna(0)
         .astype(int)
    )

else:
    pa = pd.DataFrame(index=accessions)

pa = pa.reindex(accessions, fill_value=0)
pa.index.name = "Experiment_Accession"
pa.reset_index().to_csv(OUT_PA, sep="\t", index=False)

# ------------------------------------------------------------
# Per-isolate summary
# ------------------------------------------------------------

summary_rows = []

for acc in accessions:

    sub = hits[
        hits["Experiment_Accession"] == acc
    ] if not hits.empty else pd.DataFrame()

    genes = sorted(set(
        x for x in sub.get(
            "AMR_symbol",
            pd.Series(dtype=str)
        ).astype(str).str.strip()
        if x and x.upper() != "NA"
    ))

    classes = sorted(set(
        x for x in sub.get(
            "AMR_class",
            pd.Series(dtype=str)
        ).astype(str).str.strip()
        if x and x.upper() != "NA"
    ))

    subclasses = sorted(set(
        x for x in sub.get(
            "AMR_subclass",
            pd.Series(dtype=str)
        ).astype(str).str.strip()
        if x and x.upper() != "NA"
    ))

    methods = sorted(set(
        x for x in sub.get(
            "AMR_method",
            pd.Series(dtype=str)
        ).astype(str).str.strip()
        if x and x.upper() != "NA"
    ))

    summary_rows.append({
        "Experiment_Accession": acc,
        "AMR_total_hits": len(sub),
        "AMR_distinct_gene_count": len(genes),
        "AMR_distinct_class_count": len(classes),
        "AMR_distinct_subclass_count": len(subclasses),
        "AMR_genes": ";".join(genes),
        "AMR_classes": ";".join(classes),
        "AMR_subclasses": ";".join(subclasses),
        "AMR_methods": ";".join(methods)
    })

summary = pd.DataFrame(summary_rows)

meta_keep = [acc_col]

for c in [
    "Master_ID",
    "Analysis_Group",
    "Phylogroup",
    "ST",
    "Serotype"
]:
    if c in meta.columns:
        meta_keep.append(c)

summary = meta[meta_keep].merge(
    summary,
    left_on=acc_col,
    right_on="Experiment_Accession",
    how="left"
)

if acc_col != "Experiment_Accession":
    summary = summary.drop(columns=[acc_col])

summary.to_csv(
    OUT_SUM,
    sep="\t",
    index=False
)

# ------------------------------------------------------------
# Audit report
# ------------------------------------------------------------

with OUT_AUDIT.open("w", encoding="utf-8") as f:

    f.write("AMRFinderPlus AMR consolidation audit v2\n")
    f.write("========================================\n\n")

    f.write(f"Final cohort isolates: {len(accessions)}\n")
    f.write(f"Candidate AMRFinderPlus files: {len(cand)}\n")
    f.write(f"Isolates with selected result file: {len(selected)}\n")
    f.write(f"Missing isolates: {len(missing)}\n")
    f.write(f"Parse-error isolates: {len(parse_errors)}\n")
    f.write(f"Isolates with >1 distinct candidate content: {len(conflicting)}\n")
    f.write(f"Consolidated AMR hit rows: {len(hits)}\n")

    if not hits.empty:
        f.write(
            "Distinct AMR symbols: "
            f"{hits['AMR_symbol'].replace('', pd.NA).dropna().nunique()}\n"
        )

        f.write(
            "Distinct AMR classes: "
            f"{hits['AMR_class'].replace('', pd.NA).dropna().nunique()}\n"
        )

        f.write(
            "Distinct AMR subclasses: "
            f"{hits['AMR_subclass'].replace('', pd.NA).dropna().nunique()}\n"
        )

    f.write("\nObserved AMRFinderPlus/Bactopia schema:\n")
    f.write("Element symbol = resistance determinant symbol\n")
    f.write("Type = top-level element category (AMR, VIRULENCE, STRESS, etc.)\n")
    f.write("Only Type == AMR rows retained.\n")

    if missing:
        f.write("\nMissing accessions:\n")
        f.write("\n".join(missing) + "\n")

    if parse_errors:
        f.write("\nParse-error accessions:\n")
        f.write("\n".join(parse_errors) + "\n")

    if conflicting:
        f.write("\nAccessions with multiple distinct candidate contents:\n")
        f.write("\n".join(conflicting) + "\n")

print("DONE")
print("Hits    :", OUT_HITS)
print("P/A     :", OUT_PA)
print("Summary :", OUT_SUM)
print("Audit   :", OUT_AUDIT)
print("Selected:", OUT_SELECTED)
