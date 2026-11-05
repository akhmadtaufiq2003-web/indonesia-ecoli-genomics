#!/usr/bin/env python3
from pathlib import Path
import csv
import sys
import re

RUN_DIR = Path.home() / "THESIS_WGS/19_pangenome_189/bactopia-runs/pangenome-20261007-212807"
PANAROO = RUN_DIR / "panaroo"
META = Path.home() / "THESIS_WGS/00_metadata/tree_annotation_189.tsv"
OUT = Path.home() / "THESIS_WGS/00_metadata/PANAROO_ACCESSORY_AUDIT.txt"

CANDIDATES = [
    "gene_presence_absence.Rtab",
    "gene_presence_absence.csv",
    "summary_statistics.txt",
    "core-genome.treefile",
    "core_gene_alignment.aln",
    "combined_DNA_CDS.fasta",
    "combined_protein_CDS.fasta",
    "final_graph.gml",
]

def read_meta_ids(path):
    ids = {"Experiment_Accession": set(), "Master_ID": set()}
    with path.open("r", encoding="utf-8", errors="replace") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            for k in ids:
                v = (row.get(k) or "").strip()
                if v:
                    ids[k].add(v)
    return ids

def normalize_sample(x):
    x = x.strip()
    x = Path(x).name
    x = re.sub(r"\.(fa|fna|fasta|fas|gbk|gbff|gff|gff3)(\.gz)?$", "", x, flags=re.I)
    return x

def inspect_rtab(path, meta):
    with path.open("r", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n\r").split("\t")
        samples = [normalize_sample(x) for x in header[1:]]
        nrows = sum(1 for _ in f)

    matches = []
    for s in samples:
        hit = None
        if s in meta["Experiment_Accession"]:
            hit = "Experiment_Accession"
        elif s in meta["Master_ID"]:
            hit = "Master_ID"
        else:
            # permissive embedded-ID check
            for acc in meta["Experiment_Accession"]:
                if acc in s:
                    hit = "Experiment_Accession_embedded"
                    break
            if not hit:
                for mid in meta["Master_ID"]:
                    if mid in s:
                        hit = "Master_ID_embedded"
                        break
        matches.append((s, hit or "UNMATCHED"))

    return nrows, samples, matches

def main():
    if not PANAROO.exists():
        raise SystemExit(f"Panaroo directory not found: {PANAROO}")
    if not META.exists():
        raise SystemExit(f"Metadata file not found: {META}")

    meta = read_meta_ids(META)
    lines = []
    lines.append("PANAROO / ACCESSORY-GENOME AUDIT")
    lines.append("=" * 60)
    lines.append(f"Bactopia run : {RUN_DIR}")
    lines.append(f"Panaroo dir  : {PANAROO}")
    lines.append(f"Metadata   : {META}")
    lines.append("")

    lines.append("EXPECTED / USEFUL FILES")
    lines.append("-" * 60)
    found = {}
    for name in CANDIDATES:
        p = PANAROO / name
        found[name] = p.exists()
        if p.exists():
            lines.append(f"[FOUND]   {name}   ({p.stat().st_size/1024/1024:.2f} MB)")
        else:
            lines.append(f"[MISSING] {name}")

    lines.append("")
    lines.append("TOP-LEVEL FILES")
    lines.append("-" * 60)
    for p in sorted(PANAROO.iterdir()):
        if p.is_file():
            lines.append(f"{p.name}\t{p.stat().st_size/1024/1024:.2f} MB")

    rtab = PANAROO / "gene_presence_absence.Rtab"
    if rtab.exists():
        n_genes, samples, matches = inspect_rtab(rtab, meta)
        lines.append("")
        lines.append("GENE PRESENCE/ABSENCE MATRIX")
        lines.append("-" * 60)
        lines.append(f"Gene rows            : {n_genes}")
        lines.append(f"Sample columns       : {len(samples)}")
        lines.append(f"Metadata final cohort: {len(meta['Experiment_Accession'])} accessions")
        unmatched = [s for s,h in matches if h == "UNMATCHED"]
        lines.append(f"Matched sample names : {len(samples)-len(unmatched)}/{len(samples)}")
        lines.append(f"Unmatched            : {len(unmatched)}")
        if unmatched:
            lines.append("")
            lines.append("UNMATCHED SAMPLE HEADERS (first 30)")
            for s in unmatched[:30]:
                lines.append(f"- {s}")
        lines.append("")
        lines.append("FIRST 20 SAMPLE HEADERS")
        for s,h in matches[:20]:
            lines.append(f"- {s}\t[{h}]")

    summary = PANAROO / "summary_statistics.txt"
    if summary.exists():
        lines.append("")
        lines.append("PANAROO SUMMARY STATISTICS")
        lines.append("-" * 60)
        try:
            lines.extend(summary.read_text(encoding="utf-8", errors="replace").splitlines()[:50])
        except Exception as e:
            lines.append(f"Could not read summary_statistics.txt: {e}")

    lines.append("")
    lines.append("NEXT ANALYSIS PLAN")
    lines.append("-" * 60)
    lines.append("1. Freeze sample-name mapping between Panaroo matrix and 189-isolate metadata.")
    lines.append("2. Recompute gene prevalence across 189 genomes.")
    lines.append("3. Define accessory genes as prevalence <95%.")
    lines.append("4. Compute Jaccard distances on accessory-gene presence/absence.")
    lines.append("5. Classical PCoA from Jaccard distances.")
    lines.append("6. Visualize the SAME PCoA coordinates by Clinical group and Phylogroup.")
    lines.append("7. PERMANOVA + PERMDISP, interpreted as collection/lineage structure, not causal clinical effect.")
    lines.append("8. Generate pangenome accumulation/core-decay only after validating matrix and sample mapping.")

    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Audit written to: {OUT}")
    print("")
    print("Please upload this file here:")
    print(OUT)

if __name__ == "__main__":
    main()
