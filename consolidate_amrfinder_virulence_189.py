#!/usr/bin/env python3
from pathlib import Path
import csv
import hashlib
from collections import defaultdict

ROOT = Path.home() / "THESIS_WGS"
COHORT = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUTDIR = ROOT / "21_virulome_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_LONG = OUTDIR / "virulence_hits_189.tsv"
OUT_SUMMARY = OUTDIR / "virulence_summary_189.tsv"
OUT_AUDIT = OUTDIR / "virulence_consolidation_audit.txt"
OUT_MATRIX = OUTDIR / "virulence_gene_presence_absence_189.tsv"

def md5(path):
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def read_final_accessions():
    accs = []
    with COHORT.open("r", encoding="utf-8", errors="replace") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            acc = (row.get("Experiment_Accession") or "").strip()
            status = (row.get("Final_Analysis_Status") or row.get("Analysis_Status") or "").strip()
            # final_cohort_189 should already be filtered, so keep all nonblank accessions
            if acc:
                accs.append(acc)
    return accs

def discover_per_isolate_files(accessions):
    wanted = set(accessions)
    found = defaultdict(list)

    # Canonical Bactopia per-isolate pattern only.
    for p in ROOT.rglob("*.tsv"):
        parts = p.parts
        if "bactopia" not in parts or "tools" not in parts or "amrfinderplus" not in parts:
            continue
        stem = p.stem
        if stem in wanted and p.name == f"{stem}.tsv":
            found[stem].append(p)

    return found

def choose_file(paths):
    """Prefer non-work per-isolate Bactopia output. If duplicates exist and identical, pick shortest path."""
    if not paths:
        return None, [], False

    hashes = defaultdict(list)
    for p in paths:
        try:
            hashes[md5(p)].append(p)
        except Exception:
            pass

    conflicting = len(hashes) > 1

    # Prefer paths not under work/ and shortest/most direct path.
    ranked = sorted(
        paths,
        key=lambda p: (
            1 if "/work/" in str(p) else 0,
            len(str(p)),
            str(p)
        )
    )
    return ranked[0], paths, conflicting

def is_virulence(row):
    vals = [
        row.get("Type", ""),
        row.get("Subtype", ""),
        row.get("Class", ""),
        row.get("Scope", "")
    ]
    return any(str(v).strip().upper() == "VIRULENCE" for v in vals)

def main():
    accessions = read_final_accessions()
    if len(accessions) != 189:
        print(f"WARNING: expected 189 accessions, found {len(accessions)} in {COHORT}")

    discovered = discover_per_isolate_files(accessions)

    audit_lines = []
    audit_lines.append("VIRULENCE CONSOLIDATION AUDIT")
    audit_lines.append("=" * 72)
    audit_lines.append(f"Final cohort accessions: {len(accessions)}")
    audit_lines.append("")

    selected = {}
    missing = []
    conflicts = []

    for acc in accessions:
        paths = discovered.get(acc, [])
        chosen, all_paths, conflicting = choose_file(paths)
        if chosen is None:
            missing.append(acc)
            continue
        selected[acc] = chosen
        if conflicting:
            conflicts.append(acc)
        if len(all_paths) > 1:
            audit_lines.append(f"{acc}: {len(all_paths)} candidate files; selected {chosen}")
            for p in all_paths:
                audit_lines.append(f"  - {p}")

    all_rows = []
    by_acc_symbols = {}
    by_acc_hits = {}

    required_header_seen = None

    for acc in accessions:
        p = selected.get(acc)
        if p is None:
            by_acc_symbols[acc] = set()
            by_acc_hits[acc] = 0
            continue

        with p.open("r", encoding="utf-8", errors="replace") as f:
            r = csv.DictReader(f, delimiter="\t")
            if required_header_seen is None:
                required_header_seen = r.fieldnames or []

            vir_rows = []
            symbols = set()

            for row in r:
                if not is_virulence(row):
                    continue
                row["Source_File"] = str(p)
                row["Experiment_Accession"] = acc
                vir_rows.append(row)

                sym = (row.get("Element symbol") or "").strip()
                if sym and sym.upper() != "NA":
                    symbols.add(sym)

            all_rows.extend(vir_rows)
            by_acc_symbols[acc] = symbols
            by_acc_hits[acc] = len(vir_rows)

    # Long table
    fieldnames = []
    for row in all_rows:
        for k in row.keys():
            if k not in fieldnames:
                fieldnames.append(k)

    with OUT_LONG.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(all_rows)

    # Per-isolate summary
    with OUT_SUMMARY.open("w", newline="", encoding="utf-8") as f:
        fields = ["Experiment_Accession", "Virulence_Hit_Count", "Virulence_Distinct_Symbol_Count", "Virulence_Symbols"]
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for acc in accessions:
            syms = sorted(by_acc_symbols.get(acc, set()))
            w.writerow({
                "Experiment_Accession": acc,
                "Virulence_Hit_Count": by_acc_hits.get(acc, 0),
                "Virulence_Distinct_Symbol_Count": len(syms),
                "Virulence_Symbols": ";".join(syms)
            })

    # Presence/absence matrix
    all_symbols = sorted(set().union(*by_acc_symbols.values())) if by_acc_symbols else []
    with OUT_MATRIX.open("w", newline="", encoding="utf-8") as f:
        fields = ["Experiment_Accession"] + all_symbols
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for acc in accessions:
            present = by_acc_symbols.get(acc, set())
            row = {"Experiment_Accession": acc}
            row.update({sym: 1 if sym in present else 0 for sym in all_symbols})
            w.writerow(row)

    audit_lines.append("")
    audit_lines.append("SUMMARY")
    audit_lines.append("-" * 72)
    audit_lines.append(f"Per-isolate AMRFinderPlus files selected: {len(selected)}/{len(accessions)}")
    audit_lines.append(f"Missing accessions: {len(missing)}")
    audit_lines.append(f"Accessions with conflicting duplicate file contents: {len(conflicts)}")
    audit_lines.append(f"Virulence rows consolidated: {len(all_rows)}")
    audit_lines.append(f"Distinct virulence symbols: {len(all_symbols)}")
    audit_lines.append("")
    audit_lines.append("MISSING ACCESSIONS")
    audit_lines.append("-" * 72)
    audit_lines.extend(f"- {x}" for x in missing)
    audit_lines.append("")
    audit_lines.append("CONFLICTING DUPLICATES")
    audit_lines.append("-" * 72)
    audit_lines.extend(f"- {x}" for x in conflicts)
    audit_lines.append("")
    audit_lines.append("OUTPUTS")
    audit_lines.append("-" * 72)
    audit_lines.append(str(OUT_LONG))
    audit_lines.append(str(OUT_SUMMARY))
    audit_lines.append(str(OUT_MATRIX))

    OUT_AUDIT.write_text("\n".join(audit_lines) + "\n", encoding="utf-8")

    print("DONE")
    print(f"Selected isolate files : {len(selected)}/{len(accessions)}")
    print(f"Missing accessions     : {len(missing)}")
    print(f"Conflicting duplicates : {len(conflicts)}")
    print(f"Virulence hit rows     : {len(all_rows)}")
    print(f"Distinct symbols       : {len(all_symbols)}")
    print("")
    print("Upload these first:")
    print(OUT_AUDIT)
    print(OUT_SUMMARY)

if __name__ == "__main__":
    main()
