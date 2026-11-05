#!/usr/bin/env python3
from pathlib import Path
import csv
import re

ROOT = Path.home() / "THESIS_WGS"
INDIR = ROOT / "21_virulome_189"
MATRIX = INDIR / "virulence_gene_presence_absence_189.tsv"
META = ROOT / "00_metadata" / "tree_annotation_189.tsv"
ECT = ROOT / "00_metadata" / "ectyper_189_summary.tsv"
OUT = INDIR / "virulence_molecular_criteria_189.tsv"
AUDIT = INDIR / "virulence_marker_scheme_audit.txt"

def read_tsv(path):
    with path.open("r", encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())

def match_columns(columns, aliases, prefix=False):
    hits = []
    for c in columns:
        nc = norm(c)
        for a in aliases:
            na = norm(a)
            if (prefix and nc.startswith(na)) or (not prefix and nc == na):
                hits.append(c)
                break
    return sorted(set(hits))

def present(row, cols):
    return any(str(row.get(c, "0")).strip() in {"1", "TRUE", "True", "true"} for c in cols)

def main():
    matrix = read_tsv(MATRIX)
    meta = {r["Experiment_Accession"]: r for r in read_tsv(META)}
    ect = {r["Experiment_Accession"]: r for r in read_tsv(ECT)} if ECT.exists() else {}
    if len(matrix) != 189:
        print(f"WARNING: matrix has {len(matrix)} rows, expected 189")

    gene_cols = [c for c in matrix[0].keys() if c != "Experiment_Accession"]

    # Marker mappings. Prefix matching is used only for operon-family aliases where
    # AMRFinderPlus may report individual gene symbols.
    marker_map = {
        "papA_or_papC": match_columns(gene_cols, ["papA", "papC"]),
        "sfa_or_focDE": sorted(set(
            match_columns(gene_cols, ["sfa"], prefix=True) +
            match_columns(gene_cols, ["foc"], prefix=True)
        )),
        "afa_or_draBC": sorted(set(
            match_columns(gene_cols, ["afa"], prefix=True) +
            match_columns(gene_cols, ["dra"], prefix=True)
        )),
        "iutA": match_columns(gene_cols, ["iutA"]),
        "kpsMII": sorted(set(
            match_columns(gene_cols, ["kpsMII", "kpsMTII", "kpsM2"]) +
            [c for c in gene_cols if norm(c) in {"kpsmii","kpsmtii","kpsm2"}]
        )),
        "chuA": match_columns(gene_cols, ["chuA"]),
        "fyuA": match_columns(gene_cols, ["fyuA"]),
        "vat": match_columns(gene_cols, ["vat", "vactox"]),
        "yfcV": match_columns(gene_cols, ["yfcV"]),
        "hlyF": match_columns(gene_cols, ["hlyF"]),
        "iss": match_columns(gene_cols, ["iss"]),
        "iroN": match_columns(gene_cols, ["iroN"]),
        "ompT": match_columns(gene_cols, ["ompT"]),
        "ibeA": match_columns(gene_cols, ["ibeA"]),
    }

    expec_groups = ["papA_or_papC", "sfa_or_focDE", "afa_or_draBC", "iutA", "kpsMII"]
    upec_markers = ["chuA", "fyuA", "vat", "yfcV"]
    apec_markers = ["iutA", "hlyF", "iss", "iroN", "ompT"]

    expec_complete = all(len(marker_map[x]) > 0 for x in expec_groups)
    upec_complete = all(len(marker_map[x]) > 0 for x in upec_markers)
    apec_complete = all(len(marker_map[x]) > 0 for x in apec_markers)

    out_rows = []
    for r in matrix:
        acc = r["Experiment_Accession"]

        vals = {m: int(present(r, cols)) for m, cols in marker_map.items()}

        expec_score = sum(vals[x] for x in expec_groups)
        upec_score = sum(vals[x] for x in upec_markers)
        apec_score = sum(vals[x] for x in apec_markers)

        row = {
            "Experiment_Accession": acc,
            "Analysis_Group": meta.get(acc, {}).get("Analysis_Group", ""),
            "Phylogroup": meta.get(acc, {}).get("Phylogroup", ""),
            "ST": meta.get(acc, {}).get("ST", ""),
            "ExPEC_JJ_score_0to5": expec_score,
            "ExPEC_JJ_status": ("Positive" if expec_score >= 2 else "Negative") if expec_complete else "Not_assessable_incomplete_marker_set",
            "UPEC_HM_score_0to4": upec_score,
            "UPEC_HM_status": ("Positive" if upec_score >= 2 else "Negative") if upec_complete else "Not_assessable_incomplete_marker_set",
            "APEC_ColV_score_0to5": apec_score,
            "APEC_ColV_complete5": ("Yes" if apec_score == 5 else "No") if apec_complete else "Not_assessable_incomplete_marker_set",
            "ibeA_present": vals["ibeA"],
            "ECTyper_Pathotype": ect.get(acc, {}).get("Pathotype", ""),
            "ECTyper_StxSubtypes": ect.get(acc, {}).get("StxSubtypes", ""),
        }
        for m in expec_groups + upec_markers + apec_markers:
            row[m + "_present"] = vals[m]
        out_rows.append(row)

    fields = list(out_rows[0].keys())
    with OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    lines = []
    lines.append("VIRULENCE MARKER-SCHEME AUDIT")
    lines.append("=" * 72)
    lines.append(f"Matrix isolates: {len(matrix)}")
    lines.append(f"Distinct matrix gene symbols: {len(gene_cols)}")
    lines.append("")
    lines.append("MARKER -> MATCHED AMRFinderPlus SYMBOL COLUMNS")
    lines.append("-" * 72)
    for m, cols in marker_map.items():
        lines.append(f"{m}: {', '.join(cols) if cols else '[NOT FOUND]'}")
    lines.append("")
    lines.append("SCHEME COMPLETENESS")
    lines.append("-" * 72)
    lines.append(f"ExPEC_JJ complete marker coverage: {expec_complete}")
    lines.append(f"UPEC_HM complete marker coverage: {upec_complete}")
    lines.append(f"APEC/ColV five-marker coverage: {apec_complete}")
    lines.append("")
    lines.append("IMPORTANT")
    lines.append("-" * 72)
    lines.append("A 'Not_assessable_incomplete_marker_set' result is NOT a negative.")
    lines.append("It means AMRFinderPlus does not expose all markers required by that published scheme.")
    lines.append("For human isolates, APEC/ColV markers are reported as an associated repertoire/score, not as an APEC diagnosis.")
    lines.append("UPEC_HM positivity is a molecular signature and should not be equated with a clinical UPEC diagnosis in non-urinary isolates.")
    AUDIT.write_text("\n".join(lines) + "\n", encoding="utf-8")

    print("DONE")
    print(f"Output: {OUT}")
    print(f"Audit : {AUDIT}")
    print("")
    print("Please upload BOTH files.")

if __name__ == "__main__":
    main()
