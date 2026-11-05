#!/usr/bin/env python3
from pathlib import Path
import csv
import json
import re
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"
BASE = ROOT / "22_virulencefinder_189"
RESULTS_ROOT = BASE / "batch_results"
META = ROOT / "00_metadata" / "tree_annotation_189.tsv"
OUTDIR = BASE / "consolidated"
OUTDIR.mkdir(parents=True, exist_ok=True)

HITS_OUT = OUTDIR / "virulencefinder_hits_189.tsv"
MATRIX_OUT = OUTDIR / "virulencefinder_gene_presence_absence_189.tsv"
CLASS_OUT = OUTDIR / "virulence_molecular_classification_189.tsv"
AUDIT_OUT = OUTDIR / "virulence_marker_coverage_audit.txt"
SUMMARY_OUT = OUTDIR / "virulence_classification_summary.tsv"

def read_tsv(path):
    with path.open("r", encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def load_meta():
    rows = read_tsv(META)
    return {r["Experiment_Accession"]: r for r in rows}

def parse_data_json(path, accession):
    data = json.loads(path.read_text(encoding="utf-8", errors="replace"))
    root = data.get("virulencefinder", {})
    res = root.get("results", {})
    hits = []
    for species_name, species_block in res.items():
        for db_name, db_block in species_block.items():
            for hit_id, h in db_block.items():
                gene = str(h.get("virulence_gene", "")).strip()
                if not gene:
                    continue
                hits.append({
                    "Experiment_Accession": accession,
                    "Database": db_name,
                    "Virulence_Gene": gene,
                    "Identity_pct": h.get("identity", ""),
                    "Coverage_pct": h.get("coverage", ""),
                    "Contig": h.get("contig_name", ""),
                    "Positions_in_contig": h.get("positions_in_contig", ""),
                    "Accession": h.get("accession", ""),
                    "Protein_Function": str(h.get("protein_function", "")).strip(),
                    "Hit_ID": h.get("hit_id", hit_id),
                })
    return hits

def gene_norm(g):
    return re.sub(r"[^a-z0-9]", "", g.lower())

def has_exact(gene_set, gene):
    ng = gene_norm(gene)
    return any(gene_norm(x) == ng for x in gene_set)

def has_prefix(gene_set, prefix):
    np = gene_norm(prefix)
    return any(gene_norm(x).startswith(np) for x in gene_set)

def has_any_exact(gene_set, genes):
    return any(has_exact(gene_set, g) for g in genes)

def has_any_prefix(gene_set, prefixes):
    return any(has_prefix(gene_set, p) for p in prefixes)

def marker_calls(gene_set):
    # Published scheme components
    pap = int(has_any_exact(gene_set, ["papA", "papC"]) or has_any_prefix(gene_set, ["papA", "papC"]))
    sfa_foc = int(has_any_prefix(gene_set, ["sfa", "foc"]))
    afa_dra = int(has_any_prefix(gene_set, ["afa", "dra"]))
    iutA = int(has_exact(gene_set, "iutA"))
    kpsMII = int(has_any_prefix(gene_set, ["kpsMII", "kpsMTII", "kpsM2"]))

    chuA = int(has_exact(gene_set, "chuA"))
    fyuA = int(has_exact(gene_set, "fyuA"))
    vat = int(has_exact(gene_set, "vat"))
    yfcV = int(has_exact(gene_set, "yfcV"))

    hlyF = int(has_exact(gene_set, "hlyF"))
    iss = int(has_exact(gene_set, "iss"))
    iroN = int(has_exact(gene_set, "iroN"))
    ompT = int(has_exact(gene_set, "ompT"))

    ibeA = int(has_exact(gene_set, "ibeA"))
    kpsMII_K1 = int(has_any_prefix(gene_set, ["kpsMII_K1", "kpsMIIK1"]))

    return {
        "papA_or_papC": pap,
        "sfa_or_foc": sfa_foc,
        "afa_or_dra": afa_dra,
        "iutA": iutA,
        "kpsMII": kpsMII,
        "chuA": chuA,
        "fyuA": fyuA,
        "vat": vat,
        "yfcV": yfcV,
        "hlyF": hlyF,
        "iss": iss,
        "iroN": iroN,
        "ompT": ompT,
        "ibeA": ibeA,
        "kpsMII_K1": kpsMII_K1,
    }

def main():
    meta = load_meta()
    accessions = list(meta.keys())

    all_hits = []
    missing = []
    parse_errors = []

    for acc in accessions:
        j = RESULTS_ROOT / acc / "data.json"
        if not j.exists():
            missing.append(acc)
            continue
        try:
            all_hits.extend(parse_data_json(j, acc))
        except Exception as e:
            parse_errors.append((acc, repr(e)))

    # Write consolidated hit table.
    hit_fields = [
        "Experiment_Accession","Database","Virulence_Gene","Identity_pct","Coverage_pct",
        "Contig","Positions_in_contig","Accession","Protein_Function","Hit_ID"
    ]
    with HITS_OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=hit_fields, delimiter="\t")
        w.writeheader()
        w.writerows(all_hits)

    # Gene universe and per-isolate gene sets.
    genes_by_acc = defaultdict(set)
    for h in all_hits:
        genes_by_acc[h["Experiment_Accession"]].add(h["Virulence_Gene"])

    gene_universe = sorted({g for s in genes_by_acc.values() for g in s}, key=lambda x: x.lower())

    # Binary matrix.
    with MATRIX_OUT.open("w", newline="", encoding="utf-8") as f:
        fields = ["Experiment_Accession"] + gene_universe
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for acc in accessions:
            gs = genes_by_acc.get(acc, set())
            row = {"Experiment_Accession": acc}
            row.update({g: int(g in gs) for g in gene_universe})
            w.writerow(row)

    # Classification.
    class_rows = []
    all_marker_presence = Counter()

    for acc in accessions:
        gs = genes_by_acc.get(acc, set())
        m = marker_calls(gs)
        all_marker_presence.update({k: v for k, v in m.items() if v})

        expec_score = m["papA_or_papC"] + m["sfa_or_foc"] + m["afa_or_dra"] + m["iutA"] + m["kpsMII"]
        upec_score = m["chuA"] + m["fyuA"] + m["vat"] + m["yfcV"]
        colv_score = m["iutA"] + m["hlyF"] + m["iss"] + m["iroN"] + m["ompT"]

        row = {
            "Experiment_Accession": acc,
            "Analysis_Group": meta.get(acc, {}).get("Analysis_Group", ""),
            "Phylogroup": meta.get(acc, {}).get("Phylogroup", ""),
            "ST": meta.get(acc, {}).get("ST", ""),
            "VirulenceFinder_distinct_gene_count": len(gs),

            "ExPEC_JJ_score_0to5": expec_score,
            "ExPEC_JJ_status": "Positive" if expec_score >= 2 else "Negative",

            "UPEC_HM_score_0to4": upec_score,
            "UPEC_HM_status": "Positive" if upec_score >= 2 else "Negative",

            "APEC_ColV_score_0to5": colv_score,
            "APEC_ColV_complete5": "Yes" if colv_score == 5 else "No",

            # Descriptive NMEC-associated markers only; not a categorical diagnosis.
            "NMEC_ibeA_present": m["ibeA"],
            "NMEC_K1_capsule_marker_present": m["kpsMII_K1"],
            "NMEC_associated_marker_count_0to2": m["ibeA"] + m["kpsMII_K1"],
        }
        for k, v in m.items():
            row[k + "_present"] = v
        class_rows.append(row)

    class_fields = list(class_rows[0].keys())
    with CLASS_OUT.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=class_fields, delimiter="\t")
        w.writeheader()
        w.writerows(class_rows)

    # Summary by overall + clinical group.
    def summarize(rows, label):
        n = len(rows)
        expec = sum(r["ExPEC_JJ_status"] == "Positive" for r in rows)
        upec = sum(r["UPEC_HM_status"] == "Positive" for r in rows)
        colv5 = sum(r["APEC_ColV_complete5"] == "Yes" for r in rows)
        ibeA = sum(int(r["NMEC_ibeA_present"]) for r in rows)
        k1 = sum(int(r["NMEC_K1_capsule_marker_present"]) for r in rows)
        return {
            "Group": label,
            "N": n,
            "ExPEC_JJ_positive_n": expec,
            "ExPEC_JJ_positive_pct": round(100*expec/n, 2) if n else "",
            "UPEC_HM_positive_n": upec,
            "UPEC_HM_positive_pct": round(100*upec/n, 2) if n else "",
            "APEC_ColV_complete5_n": colv5,
            "APEC_ColV_complete5_pct": round(100*colv5/n, 2) if n else "",
            "ibeA_positive_n": ibeA,
            "ibeA_positive_pct": round(100*ibeA/n, 2) if n else "",
            "kpsMII_K1_positive_n": k1,
            "kpsMII_K1_positive_pct": round(100*k1/n, 2) if n else "",
        }

    summary_rows = [summarize(class_rows, "Overall")]
    groups = sorted({r["Analysis_Group"] for r in class_rows if r["Analysis_Group"]})
    for g in groups:
        summary_rows.append(summarize([r for r in class_rows if r["Analysis_Group"] == g], g))

    with SUMMARY_OUT.open("w", newline="", encoding="utf-8") as f:
        fields = list(summary_rows[0].keys())
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(summary_rows)

    # Audit marker coverage.
    marker_labels = [
        "papA_or_papC","sfa_or_foc","afa_or_dra","iutA","kpsMII",
        "chuA","fyuA","vat","yfcV",
        "hlyF","iss","iroN","ompT",
        "ibeA","kpsMII_K1"
    ]

    audit = []
    audit.append("VIRULENCEFINDER CONSOLIDATION AND MARKER-COVERAGE AUDIT")
    audit.append("=" * 78)
    audit.append(f"Metadata isolates: {len(accessions)}")
    audit.append(f"data.json parsed successfully: {len(accessions) - len(missing) - len(parse_errors)}")
    audit.append(f"Missing data.json: {len(missing)}")
    audit.append(f"Parse errors: {len(parse_errors)}")
    audit.append(f"Consolidated hit rows: {len(all_hits)}")
    audit.append(f"Distinct reported virulence gene symbols: {len(gene_universe)}")
    audit.append("")
    audit.append("MARKER DETECTION ACROSS 189 ISOLATES")
    audit.append("-" * 78)
    for m in marker_labels:
        audit.append(f"{m}: {all_marker_presence[m]}/189 isolates")
    audit.append("")
    audit.append("SCHEME ASSAYABILITY")
    audit.append("-" * 78)
    audit.append("ExPEC_JJ: assessable from VirulenceFinder output (all five marker groups searched by family/alias rules)")
    audit.append("UPEC_HM: assessable from VirulenceFinder output (chuA, fyuA, vat, yfcV)")
    audit.append("APEC/ColV five-marker repertoire: assessable from VirulenceFinder output (iutA, hlyF, iss, iroN, ompT)")
    audit.append("NMEC: descriptive only (ibeA and K1-associated kpsMII_K1 marker); no categorical NMEC diagnosis assigned")
    audit.append("")
    audit.append("IMPORTANT INTERPRETATION")
    audit.append("-" * 78)
    audit.append("ExPEC_JJ positivity is a molecular criterion, not proof of clinical syndrome.")
    audit.append("UPEC_HM positivity is reported as a UPEC-associated molecular signature, not a clinical UPEC diagnosis.")
    audit.append("APEC/ColV results are reported as an associated five-marker repertoire/score in these human isolates, not as APEC.")
    audit.append("NMEC markers are descriptive only because clinical neonatal meningitis context is absent.")
    audit.append("")
    audit.append("MISSING ACCESSIONS")
    audit.append("-" * 78)
    audit.extend(missing or ["[none]"])
    audit.append("")
    audit.append("PARSE ERRORS")
    audit.append("-" * 78)
    audit.extend([f"{a}: {e}" for a,e in parse_errors] or ["[none]"])
    audit.append("")
    audit.append("OUTPUTS")
    audit.append("-" * 78)
    for p in [HITS_OUT, MATRIX_OUT, CLASS_OUT, SUMMARY_OUT]:
        audit.append(str(p))

    AUDIT_OUT.write_text("\n".join(audit) + "\n", encoding="utf-8")

    print("DONE")
    print(f"Parsed isolates: {len(accessions) - len(missing) - len(parse_errors)}/{len(accessions)}")
    print(f"Hit rows: {len(all_hits)}")
    print(f"Distinct genes: {len(gene_universe)}")
    print("")
    print("Upload these FIRST:")
    print(AUDIT_OUT)
    print(SUMMARY_OUT)
    print(CLASS_OUT)

if __name__ == "__main__":
    main()
