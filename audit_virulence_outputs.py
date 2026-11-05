#!/usr/bin/env python3
from pathlib import Path
import csv
import re

ROOT = Path.home() / "THESIS_WGS"
OUT = ROOT / "00_metadata" / "VIRULENCE_OUTPUT_AUDIT.txt"

PATTERNS = [
    re.compile(r"virulence", re.I),
    re.compile(r"vfdb", re.I),
    re.compile(r"abricate", re.I),
    re.compile(r"virulencefinder", re.I),
]

KEEP_EXT = {
    ".tsv", ".csv", ".txt", ".tab", ".json", ".log",
    ".xlsx", ".xls", ".fasta", ".fa", ".fna", ".gff", ".gz"
}

def is_candidate(p: Path):
    s = str(p).lower()
    return any(rx.search(s) for rx in PATTERNS)

def preview_table(p: Path):
    if p.suffix.lower() not in {".tsv", ".csv", ".txt", ".tab"}:
        return "", "", ""
    try:
        with p.open("r", encoding="utf-8", errors="replace") as f:
            first = f.readline().rstrip("\r\n")
            if not first:
                return "", "", ""
            delim = "\t" if "\t" in first else ("," if "," in first else None)
            cols = first.split(delim) if delim else [first]
            n = 0
            for _ in f:
                n += 1
            return str(len(cols)), str(n), " | ".join(cols[:16])
    except Exception:
        return "", "", ""

def main():
    candidates = []
    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        if not is_candidate(p):
            continue
        if p.suffix.lower() not in KEEP_EXT and not p.name.lower().endswith(".tsv.gz"):
            continue
        try:
            size = p.stat().st_size
        except OSError:
            size = 0
        ncols, nrows, header = preview_table(p)
        candidates.append((str(p.relative_to(ROOT)), size, ncols, nrows, header))

    candidates.sort(key=lambda x: x[0])

    lines = []
    lines.append("VIRULENCE / PATHOTYPE OUTPUT AUDIT")
    lines.append("=" * 70)
    lines.append(f"Root: {ROOT}")
    lines.append(f"Candidate files found: {len(candidates)}")
    lines.append("")
    lines.append("CANDIDATE FILES")
    lines.append("-" * 70)

    for rel, size, ncols, nrows, header in candidates:
        lines.append(f"{rel}")
        lines.append(f"  size={size/1024/1024:.3f} MB" +
                     (f", cols={ncols}" if ncols else "") +
                     (f", rows≈{nrows}" if nrows else ""))
        if header:
            lines.append(f"  header: {header}")

    lines.append("")
    lines.append("WHAT WE NEED NEXT")
    lines.append("-" * 70)
    lines.append("1. A gene-level virulence hit table for all 189 final isolates.")
    lines.append("2. Prefer columns such as isolate/accession, gene/symbol, database, identity, coverage.")
    lines.append("3. If only per-isolate files exist, consolidate them after confirming format.")
    lines.append("4. Then classify markers conservatively as:")
    lines.append("   - molecular ExPEC criteria")
    lines.append("   - UPEC-associated markers")
    lines.append("   - APEC/ColV-associated markers")
    lines.append("   - NMEC-associated markers")
    lines.append("   - diarrheagenic E. coli markers (where supported)")
    lines.append("5. Do not label human isolates 'APEC' or 'UPEC' from gene presence alone.")

    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Audit written to: {OUT}")
    print("Upload this file here after running.")

if __name__ == "__main__":
    main()
