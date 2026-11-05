#!/usr/bin/env python3
from pathlib import Path
import csv
from collections import defaultdict

ROOT = Path.home() / "THESIS_WGS"
COHORT = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUTDIR = ROOT / "22_virulencefinder_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

AUDIT = OUTDIR / "assembly_fasta_audit_189.txt"
MANIFEST = OUTDIR / "assembly_manifest_189.tsv"

FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fsa")

def read_accessions():
    with COHORT.open("r", encoding="utf-8", errors="replace") as f:
        r = csv.DictReader(f, delimiter="\t")
        out = []
        for row in r:
            acc = (row.get("Experiment_Accession") or "").strip()
            if acc:
                out.append(acc)
    return out

def discover(accessions):
    wanted = set(accessions)
    found = defaultdict(list)

    for p in ROOT.rglob("*"):
        if not p.is_file():
            continue
        if p.suffix.lower() not in FASTA_SUFFIXES:
            continue

        s = str(p)
        name = p.name

        # We only want files clearly tied to one final accession.
        matched = [acc for acc in wanted if acc in name or f"/{acc}/" in s]
        if not matched:
            continue

        for acc in matched:
            found[acc].append(p)

    return found

def score_path(p: Path, acc: str):
    s = str(p).lower()
    name = p.name.lower()

    score = 0

    # Strong preferences for final Bactopia assembly locations/names.
    if "/bactopia/" in s:
        score += 20
    if f"/{acc.lower()}/" in s:
        score += 20
    if "/main/assembler/" in s:
        score += 20
    if "assembly" in name or "contigs" in name:
        score += 10
    if name.startswith(acc.lower()):
        score += 10

    # Penalize intermediate/work/staging/reference-like files.
    if "/work/" in s:
        score -= 40
    if "/staging/" in s:
        score -= 30
    if "reference" in name:
        score -= 20
    if "plasmid" in name:
        score -= 15
    if "protein" in name or name.endswith(".faa"):
        score -= 100

    # Prefer larger assemblies if all else equal.
    try:
        score += min(p.stat().st_size / 1_000_000, 10)
    except OSError:
        pass

    return score

def choose(paths, acc):
    ranked = sorted(paths, key=lambda p: (score_path(p, acc), -len(str(p))), reverse=True)
    return ranked[0] if ranked else None, ranked

def main():
    accessions = read_accessions()
    found = discover(accessions)

    rows = []
    missing = []
    ambiguous = []

    audit = []
    audit.append("FINAL-ASSEMBLY FASTA AUDIT FOR VIRULENCEFINDER")
    audit.append("=" * 78)
    audit.append(f"Final cohort accessions: {len(accessions)}")
    audit.append("")

    for acc in accessions:
        candidates = found.get(acc, [])
        chosen, ranked = choose(candidates, acc)

        if chosen is None:
            missing.append(acc)
            rows.append({
                "Experiment_Accession": acc,
                "Assembly_FASTA": "",
                "Candidate_Count": 0,
                "Selection_Status": "MISSING"
            })
            continue

        if len(candidates) > 1:
            ambiguous.append(acc)

        rows.append({
            "Experiment_Accession": acc,
            "Assembly_FASTA": str(chosen),
            "Candidate_Count": len(candidates),
            "Selection_Status": "SELECTED"
        })

        if len(candidates) > 1:
            audit.append(f"{acc}: {len(candidates)} candidate FASTAs")
            audit.append(f"  SELECTED: {chosen}")
            for p in ranked[:10]:
                audit.append(f"  score={score_path(p, acc):.2f}  {p}")
            audit.append("")

    with MANIFEST.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["Experiment_Accession", "Assembly_FASTA", "Candidate_Count", "Selection_Status"],
            delimiter="\t"
        )
        w.writeheader()
        w.writerows(rows)

    audit.append("")
    audit.append("SUMMARY")
    audit.append("-" * 78)
    audit.append(f"Selected assemblies: {len(accessions) - len(missing)}/{len(accessions)}")
    audit.append(f"Missing assemblies : {len(missing)}")
    audit.append(f"Accessions with >1 candidate FASTA: {len(ambiguous)}")
    audit.append("")
    audit.append("MISSING ACCESSIONS")
    audit.append("-" * 78)
    audit.extend(f"- {x}" for x in missing)
    audit.append("")
    audit.append("OUTPUT MANIFEST")
    audit.append("-" * 78)
    audit.append(str(MANIFEST))

    AUDIT.write_text("\n".join(audit) + "\n", encoding="utf-8")

    print("DONE")
    print(f"Selected assemblies: {len(accessions) - len(missing)}/{len(accessions)}")
    print(f"Missing assemblies : {len(missing)}")
    print(f"Ambiguous (>1 candidate): {len(ambiguous)}")
    print("")
    print("Upload these two files:")
    print(AUDIT)
    print(MANIFEST)

if __name__ == "__main__":
    main()
