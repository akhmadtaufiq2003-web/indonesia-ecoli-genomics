#!/usr/bin/env python3
from pathlib import Path
import csv
import os
import re

ROOT = Path.home() / "THESIS_WGS"
OUT_DIR = ROOT / "00_metadata"
OUT_TSV = OUT_DIR / "THESIS_WGS_data_inventory.tsv"
OUT_SUMMARY = OUT_DIR / "THESIS_WGS_data_inventory_summary.txt"

CATEGORY_RULES = [
    ("Cohort / metadata", [
        r"metadata", r"manifest", r"cohort", r"annotation", r"accession"
    ]),
    ("QC / assembly", [
        r"qc", r"quality", r"assembly", r"assembl", r"quast", r"fastp",
        r"checkm", r"coverage", r"depth", r"contig", r"n50", r"genome.?size"
    ]),
    ("Phylogroup / typing", [
        r"clermont", r"phylogroup", r"mlst", r"serotype", r"ectyper", r"st\d"
    ]),
    ("AMR / ARG", [
        r"amr", r"arg", r"abricate", r"amrfinder", r"resfinder", r"card",
        r"resistance", r"resistome"
    ]),
    ("Plasmid", [
        r"plasmid", r"plasmidfinder", r"mob.?suite", r"replicon"
    ]),
    ("Integron / MGE", [
        r"integron", r"integrase", r"intfinder", r"mobile.?element",
        r"mge", r"transposon", r"insertion.?sequence"
    ]),
    ("Pangenome", [
        r"panaroo", r"pangenome", r"gene_presence_absence", r"core.?genome",
        r"roary"
    ]),
    ("Phylogeny", [
        r"treefile", r"\.tree$", r"\.nwk$", r"\.newick$", r"iqtree",
        r"phylogen", r"bootstrap", r"contree"
    ]),
    ("Virulence", [
        r"virulence", r"vfdb", r"virulencefinder"
    ]),
]

DATA_EXTS = {
    ".tsv", ".csv", ".txt", ".tab", ".xlsx", ".xls",
    ".json", ".yaml", ".yml", ".nwk", ".tree", ".treefile",
    ".iqtree", ".log", ".stats", ".report"
}

def classify(path_str):
    s = path_str.lower()
    hits = []
    for category, patterns in CATEGORY_RULES:
        if any(re.search(p, s) for p in patterns):
            hits.append(category)
    return "; ".join(hits) if hits else "Other"

def sniff_delimited(path):
    """Return basic metadata for TSV/CSV/TXT-like files without loading everything."""
    ext = path.suffix.lower()
    if ext not in {".tsv", ".csv", ".txt", ".tab"}:
        return "", "", ""

    try:
        with path.open("r", encoding="utf-8", errors="replace") as f:
            first = f.readline().rstrip("\n\r")
            if not first:
                return "", "", ""
            if "\t" in first:
                delim = "\t"
            elif "," in first:
                delim = ","
            else:
                delim = None

            cols = first.split(delim) if delim else [first]
            col_preview = " | ".join(cols[:12])

            # Count lines efficiently, capped only by actual file size.
            row_count = 0
            for _ in f:
                row_count += 1
            # If first line is header, row_count approximates data rows.
            return str(len(cols)), str(row_count), col_preview
    except Exception:
        return "", "", ""

def main():
    if not ROOT.exists():
        raise SystemExit(f"ERROR: {ROOT} does not exist")

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    records = []
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue

        rel = p.relative_to(ROOT)
        category = classify(str(rel))
        ext = p.suffix.lower()

        # Keep all recognized data/result formats and all files in clearly relevant categories.
        if ext not in DATA_EXTS and category == "Other":
            continue

        try:
            size = p.stat().st_size
        except OSError:
            size = 0

        ncols, nrows, header = sniff_delimited(p)

        records.append({
            "Category": category,
            "Relative_path": str(rel),
            "Filename": p.name,
            "Extension": ext,
            "Size_MB": f"{size / (1024**2):.3f}",
            "Detected_columns": ncols,
            "Approx_data_rows": nrows,
            "Header_preview": header,
        })

    records.sort(key=lambda r: (r["Category"], r["Relative_path"]))

    with OUT_TSV.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=[
                "Category", "Relative_path", "Filename", "Extension",
                "Size_MB", "Detected_columns", "Approx_data_rows",
                "Header_preview"
            ],
            delimiter="\t"
        )
        w.writeheader()
        w.writerows(records)

    # Summary by category
    counts = {}
    for r in records:
        for c in r["Category"].split("; "):
            counts[c] = counts.get(c, 0) + 1

    priority = [
        "Cohort / metadata", "QC / assembly", "Phylogroup / typing",
        "AMR / ARG", "Plasmid", "Integron / MGE", "Pangenome",
        "Phylogeny", "Virulence", "Other"
    ]

    with OUT_SUMMARY.open("w", encoding="utf-8") as f:
        f.write("THESIS_WGS DATA INVENTORY SUMMARY\n")
        f.write("=" * 40 + "\n\n")
        f.write(f"Root: {ROOT}\n")
        f.write(f"Candidate result/data files indexed: {len(records)}\n\n")

        f.write("FILES BY CATEGORY\n")
        f.write("-" * 40 + "\n")
        for c in priority:
            if c in counts:
                f.write(f"{c}: {counts[c]}\n")

        f.write("\nHIGH-PRIORITY CANDIDATES\n")
        f.write("-" * 40 + "\n")
        for category in priority[:-1]:
            subset = [r for r in records if category in r["Category"]]
            if not subset:
                continue
            f.write(f"\n[{category}]\n")
            for r in subset[:25]:
                rows = f", rows≈{r['Approx_data_rows']}" if r["Approx_data_rows"] else ""
                f.write(f"- {r['Relative_path']}{rows}\n")

    print("\nDONE")
    print(f"Inventory TSV : {OUT_TSV}")
    print(f"Summary TXT   : {OUT_SUMMARY}")
    print(f"Files indexed : {len(records)}")
    print("\nNext:")
    print("1) Upload BOTH output files here.")
    print("2) I will classify each dataset as:")
    print("   READY FOR MAIN FIGURE / READY FOR TABLE / SUPPLEMENTARY / NEEDS ANALYSIS / REDUNDANT")

if __name__ == "__main__":
    main()
