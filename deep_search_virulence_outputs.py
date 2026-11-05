#!/usr/bin/env python3
from pathlib import Path
import re

ROOT = Path.home() / "THESIS_WGS"
OUT = ROOT / "00_metadata" / "VIRULENCE_DEEP_SEARCH.txt"

# Search both filenames and text content of likely tabular/log outputs.
NAME_PATTERNS = [
    r"virulence", r"vfdb", r"abricate", r"virulencefinder",
    r"pathotype", r"hit", r"gene", r"amrfinder"
]
CONTENT_PATTERNS = [
    r"Virulence_Hit_Count",
    r"\bVFDB\b",
    r"\bvirulence\b",
    r"\bgene\b.*\bidentity\b",
    r"\bcoverage\b",
    r"\bhit\b",
    r"\bpathotype\b",
]
TEXT_EXTS = {
    ".tsv", ".csv", ".txt", ".tab", ".log", ".json",
    ".yaml", ".yml", ".report", ".out"
}

name_rx = [re.compile(p, re.I) for p in NAME_PATTERNS]
content_rx = [re.compile(p, re.I) for p in CONTENT_PATTERNS]

def interesting_name(p: Path):
    s = str(p)
    return any(rx.search(s) for rx in name_rx)

def scan_text_file(p: Path, max_lines=120):
    hits = []
    try:
        with p.open("r", encoding="utf-8", errors="replace") as f:
            for i, line in enumerate(f, start=1):
                if i > max_lines:
                    break
                for rx in content_rx:
                    if rx.search(line):
                        hits.append((i, line.rstrip("\n\r")[:500]))
                        break
    except Exception:
        pass
    return hits

def main():
    if not ROOT.exists():
        raise SystemExit(f"Missing root: {ROOT}")

    filename_hits = []
    content_hits = []

    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue

        # Filename/path hits
        if interesting_name(p):
            try:
                size = p.stat().st_size
            except OSError:
                size = 0
            filename_hits.append((str(p.relative_to(ROOT)), size))

        # Content hits for likely text files only, skip huge files
        if p.suffix.lower() in TEXT_EXTS:
            try:
                size = p.stat().st_size
            except OSError:
                continue
            if size > 50 * 1024 * 1024:
                continue
            hits = scan_text_file(p)
            if hits:
                content_hits.append((str(p.relative_to(ROOT)), size, hits))

    filename_hits.sort()
    content_hits.sort()

    lines = []
    lines.append("DEEP SEARCH FOR VIRULENCE GENE-LEVEL OUTPUTS")
    lines.append("=" * 72)
    lines.append(f"Root: {ROOT}")
    lines.append("")
    lines.append(f"Filename/path hits: {len(filename_hits)}")
    lines.append(f"Content hits      : {len(content_hits)}")
    lines.append("")

    lines.append("A. FILENAME / PATH HITS")
    lines.append("-" * 72)
    for rel, size in filename_hits[:1000]:
        lines.append(f"{rel}\t{size/1024/1024:.3f} MB")

    lines.append("")
    lines.append("B. CONTENT HITS (first 120 lines scanned per file)")
    lines.append("-" * 72)
    for rel, size, hits in content_hits[:500]:
        lines.append(f"\nFILE: {rel} ({size/1024/1024:.3f} MB)")
        for ln, txt in hits[:20]:
            lines.append(f"  L{ln}: {txt}")

    lines.append("")
    lines.append("C. PRIORITY INTERPRETATION")
    lines.append("-" * 72)
    lines.append("Look first for:")
    lines.append("1. Files containing 'Virulence_Hit_Count' to trace how the QC summary was generated.")
    lines.append("2. Tables with isolate/sample + gene/symbol + identity + coverage.")
    lines.append("3. Per-isolate VFDB/virulence screening outputs that can be consolidated across 189 isolates.")
    lines.append("4. If no gene-level outputs are recoverable, rerun virulence screening consistently on the 189 final assemblies.")

    OUT.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Deep search written to: {OUT}")
    print("Upload this file here after running.")

if __name__ == "__main__":
    main()
