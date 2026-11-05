#!/usr/bin/env python3

from pathlib import Path
import csv

ROOT = Path.home() / "THESIS_WGS"
INROOT = ROOT / "25_integronfinder_189" / "batch_v1"
OUTDIR = ROOT / "25_integronfinder_189" / "consolidated"

OUTDIR.mkdir(parents=True, exist_ok=True)

ELEMENTS_OUT = OUTDIR / "integron_elements_189.tsv"
STRUCTURES_OUT = OUTDIR / "integron_structures_189.tsv"
ISOLATES_OUT = OUTDIR / "integron_isolate_summary_189.tsv"
AUDIT_OUT = OUTDIR / "integron_consolidation_audit.txt"


def read_tsv_noncomment(path):
    rows = []
    header = None

    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")

            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")

            if header is None:
                header = parts
                continue

            row = dict(zip(header, parts))
            rows.append(row)

    return rows


element_rows = []
structure_rows = []
isolate_rows = []

missing_integrons = []
missing_summary = []
parse_errors = []

accession_dirs = sorted(
    p for p in INROOT.iterdir()
    if p.is_dir()
    and (p.name.startswith("SRX") or p.name.startswith("DRX") or p.name.startswith("ERX"))
)

for sample_dir in accession_dirs:
    acc = sample_dir.name

    result_dir = sample_dir / f"Results_Integron_Finder_{acc}"
    summary_file = result_dir / f"{acc}.summary"
    integrons_file = result_dir / f"{acc}.integrons"

    if not summary_file.exists():
        missing_summary.append(acc)
        continue

    if not integrons_file.exists():
        missing_integrons.append(acc)
        continue

    try:
        summary_rows = read_tsv_noncomment(summary_file)

        calin_count = sum(int(r.get("CALIN", "0")) for r in summary_rows)
        complete_count = sum(int(r.get("complete", "0")) for r in summary_rows)
        in0_count = sum(int(r.get("In0", "0")) for r in summary_rows)

        total_structures = calin_count + complete_count + in0_count

        integron_text = integrons_file.read_text(
            encoding="utf-8",
            errors="replace"
        )

        if "# No Integron found" in integron_text:
            integ_rows = []
        else:
            integ_rows = read_tsv_noncomment(integrons_file)

        isolate_rows.append({
            "Experiment_Accession": acc,
            "CALIN_Count": calin_count,
            "Complete_Count": complete_count,
            "In0_Count": in0_count,
            "Total_Structures": total_structures,
            "Integron_Positive": "YES" if total_structures > 0 else "NO",
        })

        grouped = {}

        for row in integ_rows:
            row2 = {
                "Experiment_Accession": acc,
                **row
            }

            element_rows.append(row2)

            key = (
                acc,
                row.get("ID_replicon", ""),
                row.get("ID_integron", ""),
                row.get("type", ""),
            )

            grouped.setdefault(key, []).append(row)

        for (sample, replicon, integron_id, integ_type), rows in grouped.items():

            positions = []

            for r in rows:
                try:
                    positions.append(int(float(r["pos_beg"])))
                    positions.append(int(float(r["pos_end"])))
                except Exception:
                    pass

            n_attc = sum(
                1 for r in rows
                if r.get("type_elt", "").lower() == "attc"
            )

            n_inti = sum(
                1 for r in rows
                if r.get("annotation", "") == "intI"
            )

            n_protein = sum(
                1 for r in rows
                if r.get("type_elt", "").lower() == "protein"
            )

            structure_rows.append({
                "Experiment_Accession": sample,
                "ID_replicon": replicon,
                "ID_integron": integron_id,
                "Structure_Type": integ_type,
                "Start": min(positions) if positions else "",
                "End": max(positions) if positions else "",
                "Span_bp": (
                    max(positions) - min(positions) + 1
                    if positions else ""
                ),
                "attC_Count": n_attc,
                "intI_Count": n_inti,
                "Protein_Count": n_protein,
                "Element_Count": len(rows),
                "Structure_UID": (
                    f"{sample}|{replicon}|{integron_id}|{integ_type}"
                ),
            })

    except Exception as e:
        parse_errors.append((acc, repr(e)))


def write_tsv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore"
        )
        writer.writeheader()
        writer.writerows(rows)


element_fields = [
    "Experiment_Accession",
    "ID_integron",
    "ID_replicon",
    "element",
    "pos_beg",
    "pos_end",
    "strand",
    "evalue",
    "type_elt",
    "annotation",
    "model",
    "type",
    "default",
    "distance_2attC",
    "considered_topology",
]

structure_fields = [
    "Experiment_Accession",
    "ID_replicon",
    "ID_integron",
    "Structure_Type",
    "Start",
    "End",
    "Span_bp",
    "attC_Count",
    "intI_Count",
    "Protein_Count",
    "Element_Count",
    "Structure_UID",
]

isolate_fields = [
    "Experiment_Accession",
    "CALIN_Count",
    "Complete_Count",
    "In0_Count",
    "Total_Structures",
    "Integron_Positive",
]

write_tsv(ELEMENTS_OUT, element_rows, element_fields)
write_tsv(STRUCTURES_OUT, structure_rows, structure_fields)
write_tsv(ISOLATES_OUT, isolate_rows, isolate_fields)


with AUDIT_OUT.open("w", encoding="utf-8") as f:
    f.write("INTEGRONFINDER CONSOLIDATION AUDIT\n")
    f.write("=================================\n\n")

    f.write(f"Input isolate directories: {len(accession_dirs)}\n")
    f.write(f"Parsed isolate summaries: {len(isolate_rows)}\n")
    f.write(f"Element rows: {len(element_rows)}\n")
    f.write(f"Structure rows: {len(structure_rows)}\n")

    positive = sum(
        1 for r in isolate_rows
        if r["Integron_Positive"] == "YES"
    )

    f.write(f"Integron-positive isolates: {positive}\n")
    f.write(
        f"Integron-negative isolates: "
        f"{len(isolate_rows) - positive}\n"
    )

    f.write(
        f"Total CALIN: "
        f"{sum(r['CALIN_Count'] for r in isolate_rows)}\n"
    )
    f.write(
        f"Total complete: "
        f"{sum(r['Complete_Count'] for r in isolate_rows)}\n"
    )
    f.write(
        f"Total In0: "
        f"{sum(r['In0_Count'] for r in isolate_rows)}\n"
    )

    f.write(f"\nMissing summary files: {len(missing_summary)}\n")
    for x in missing_summary:
        f.write(f"  {x}\n")

    f.write(f"\nMissing integrons files: {len(missing_integrons)}\n")
    for x in missing_integrons:
        f.write(f"  {x}\n")

    f.write(f"\nParse errors: {len(parse_errors)}\n")
    for acc, err in parse_errors:
        f.write(f"  {acc}\t{err}\n")


print("DONE")
print("Elements  :", ELEMENTS_OUT)
print("Structures:", STRUCTURES_OUT)
print("Isolates  :", ISOLATES_OUT)
print("Audit     :", AUDIT_OUT)
