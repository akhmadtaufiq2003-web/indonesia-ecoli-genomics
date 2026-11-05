#!/usr/bin/env python3
from pathlib import Path
import csv
import re
from collections import defaultdict

ROOT = Path.home() / "THESIS_WGS"
COHORT = ROOT / "00_metadata" / "final_cohort_189.tsv"
OUTDIR = ROOT / "22_virulencefinder_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

AUDIT = OUTDIR / "assembly_fasta_audit_189_v2.txt"
MANIFEST = OUTDIR / "assembly_manifest_189_v2.tsv"

ACC_RX = re.compile(r"(?:SRX|DRX)\d+", re.I)

def read_accessions():
    with COHORT.open("r", encoding="utf-8", errors="replace") as f:
        r = csv.DictReader(f, delimiter="\t")
        return [(row.get("Experiment_Accession") or "").strip()
                for row in r if (row.get("Experiment_Accession") or "").strip()]

def looks_like_fasta_path(p: Path):
    n = p.name.lower()
    return (
        n.endswith(".fna") or n.endswith(".fa") or n.endswith(".fasta") or
        n.endswith(".fna.gz") or n.endswith(".fa.gz") or n.endswith(".fasta.gz") or
        n.endswith(".fsa") or n.endswith(".fsa.gz")
    )

def discover(accessions):
    wanted = set(accessions)
    found = defaultdict(list)

    for p in ROOT.rglob("*"):
        if not p.is_file() or not looks_like_fasta_path(p):
            continue
        hits = {m.upper() for m in ACC_RX.findall(str(p))}
        for acc in hits & wanted:
            found[acc].append(p)

    return found

def score_path(p: Path, acc: str):
    s = str(p).lower()
    n = p.name.lower()
    score = 0.0

    # Strong positive evidence for final Bactopia assembly.
    if "/bactopia/" in s:
        score += 20
    if f"/{acc.lower()}/" in s:
        score += 15
    if "/main/assembler/" in s:
        score += 40
    if "/assembler/" in s:
        score += 20
    if "assembly" in n:
        score += 25
    if "contig" in n:
        score += 20
    if n.startswith(acc.lower()):
        score += 10

    # Common genomic nucleotide assembly extensions.
    if n.endswith(".fna.gz") or n.endswith(".fna"):
        score += 12
    elif n.endswith(".fasta.gz") or n.endswith(".fasta"):
        score += 8
    elif n.endswith(".fa.gz") or n.endswith(".fa"):
        score += 5

    # Penalize intermediate or non-primary sequences.
    for bad, penalty in [
        ("/work/", -60),
        ("/staging/", -50),
        ("/tmp/", -40),
        ("reference", -30),
        ("plasmid", -20),
        ("genes", -15),
        ("cds", -15),
    ]:
        if bad in s or bad in n:
            score += penalty

    # Prefer plausible whole-genome assembly size.
    try:
        mb = p.stat().st_size / 1_000_000
        if 0.5 <= mb <= 15:
            score += 5
    except OSError:
        pass

    return score

def choose(paths, acc):
    ranked = sorted(paths, key=lambda p: (score_path(p, acc), -len(str(p))), reverse=True)
    return (ranked[0] if ranked else None), ranked

def main():
    accessions = read_accessions()
    found = discover(accessions)

    rows, missing, multi = [], [], []
    audit = [
        "FINAL-ASSEMBLY FASTA AUDIT FOR VIRULENCEFINDER — V2",
        "=" * 82,
        f"Final cohort accessions: {len(accessions)}",
        "Recognized FASTA extensions include compressed .fna.gz/.fa.gz/.fasta.gz.",
        ""
    ]

    for acc in accessions:
        candidates = found.get(acc, [])
        chosen, ranked = choose(candidates, acc)

        if not chosen:
            missing.append(acc)
            rows.append({
                "Experiment_Accession": acc,
                "Assembly_FASTA": "",
                "Candidate_Count": 0,
                "Selected_Score": "",
                "Selection_Status": "MISSING"
            })
            continue

        if len(candidates) > 1:
            multi.append(acc)

        rows.append({
            "Experiment_Accession": acc,
            "Assembly_FASTA": str(chosen),
            "Candidate_Count": len(candidates),
            "Selected_Score": f"{score_path(chosen, acc):.2f}",
            "Selection_Status": "SELECTED"
        })

        if len(candidates) > 1:
            audit.append(f"{acc}: {len(candidates)} candidate FASTAs")
            audit.append(f"  SELECTED [{score_path(chosen, acc):.2f}]: {chosen}")
            for p in ranked[:12]:
                audit.append(f"  score={score_path(p, acc):7.2f}  {p}")
            audit.append("")

    with MANIFEST.open("w", newline="", encoding="utf-8") as f:
        fields = ["Experiment_Accession","Assembly_FASTA","Candidate_Count","Selected_Score","Selection_Status"]
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    audit += [
        "",
        "SUMMARY",
        "-" * 82,
        f"Selected assemblies: {len(accessions)-len(missing)}/{len(accessions)}",
        f"Missing assemblies : {len(missing)}",
        f"Accessions with >1 candidate FASTA: {len(multi)}",
        "",
        "MISSING ACCESSIONS",
        "-" * 82,
    ]
    audit += [f"- {x}" for x in missing]
    audit += [
        "",
        "OUTPUT MANIFEST",
        "-" * 82,
        str(MANIFEST)
    ]

    AUDIT.write_text("\n".join(audit) + "\n", encoding="utf-8")

    print("DONE")
    print(f"Selected assemblies: {len(accessions)-len(missing)}/{len(accessions)}")
    print(f"Missing assemblies : {len(missing)}")
    print(f"Ambiguous (>1 candidate): {len(multi)}")
    print("")
    print("Upload:")
    print(AUDIT)
    print(MANIFEST)

if __name__ == "__main__":
    main()
