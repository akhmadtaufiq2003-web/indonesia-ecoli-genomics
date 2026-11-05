import csv
import re
from pathlib import Path
from collections import defaultdict
from openpyxl import load_workbook, Workbook

ROOT = Path.home() / "THESIS_WGS"
META = ROOT / "00_metadata" / "WGS_EC_frozen_metadata_v2.xlsx"

OUT_TSV = ROOT / "00_metadata" / "master_qc_illumina.tsv"
OUT_XLSX = ROOT / "00_metadata" / "master_qc_illumina.xlsx"

SOURCE_COLUMN = (
    "Data Source(Accession No.;Sequencing Platform;"
    "Sequencing Library;Insert Size;Experiment;Status)"
)

EXP_RE = re.compile(r"^(SRX|ERX|DRX)\d+$")


def sheet_records(wb, sheet):
    rows = wb[sheet].iter_rows(values_only=True)
    headers = next(rows)
    for vals in rows:
        yield dict(zip(headers, vals))


def read_tsv(path):
    if not path or not path.exists():
        return []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def first_row(path):
    rows = read_tsv(path)
    return rows[0] if rows else {}


def clean_float(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def clean_int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


# ============================================================
# 1. READ METADATA + PLATFORM/EXPERIMENT MAPPING
# ============================================================

wb = load_workbook(META, read_only=True, data_only=True)

platform_by_biosample = defaultdict(set)
experiment_by_biosample = defaultdict(set)

for row in sheet_records(wb, "Enterobase"):
    biosample = str(row.get("Sample ID") or "").strip()
    source = str(row.get(SOURCE_COLUMN) or "").strip()

    if not biosample or not source:
        continue

    parts = source.split(";")

    if len(parts) >= 2:
        platform = parts[1].strip().upper()
        if platform:
            platform_by_biosample[biosample].add(platform)

    if len(parts) >= 5:
        experiment = parts[4].strip()
        if EXP_RE.fullmatch(experiment):
            experiment_by_biosample[biosample].add(experiment)


primary = []

for row in sheet_records(wb, "MASTER_METADATA"):
    if not (
        row.get("Final_Dataset_Status") == "Include"
        and row.get("Metadata_Eligibility") == "Eligible"
        and row.get("WGS_QC_Readiness") == "Ready"
    ):
        continue

    master_id = str(row.get("Master_ID") or "").strip()
    biosample = str(row.get("BioSample") or "").strip()

    platforms = sorted(platform_by_biosample.get(biosample, set()))

    # Primary analytical cohort = Illumina only
    if platforms != ["ILLUMINA"]:
        continue

    experiments = sorted(experiment_by_biosample.get(biosample, set()))

    experiment = experiments[0] if len(experiments) == 1 else ""

    primary.append({
        "Master_ID": master_id,
        "BioSample": biosample,
        "Experiment_Accession": experiment,
        "Analysis_Group": str(row.get("Analysis_Group") or "").strip(),
        "Platform": "ILLUMINA",
    })

wb.close()


# ============================================================
# 2. FIND BACTOPIA OUTPUT DIRECTORY FOR EACH EXPERIMENT
# ============================================================

def find_sample_dir(experiment):
    if not experiment:
        return None

    candidates = []

    for p in ROOT.glob(f"*/bactopia/{experiment}"):
        if p.is_dir():
            candidates.append(p)

    # Prefer normal batch directories over validation directories
    candidates.sort(
        key=lambda p: (
            "validation" in str(p).lower(),
            str(p)
        )
    )

    return candidates[0] if candidates else None


# ============================================================
# 3. COLLECT QC
# ============================================================

results = []

for sample in primary:
    master_id = sample["Master_ID"]
    exp = sample["Experiment_Accession"]
    sample_dir = find_sample_dir(exp)

    out = dict(sample)

    out.update({
        "Source_Directory": "",
        "Genome_Size_bp": "",
        "Total_Contigs": "",
        "N50_bp": "",
        "L50": "",
        "Max_Contig_bp": "",
        "Completeness_pct": "",
        "Contamination_pct": "",
        "MLST_Scheme": "",
        "ST": "",
        "MLST_Status": "",
        "AMRFinder_Total_Hits": "",
        "AMR_Hit_Count": "",
        "AMR_Distinct_Symbol_Count": "",
        "AMR_Symbols": "",
        "Virulence_Hit_Count": "",
        "CheckM2_QC": "",
        "Assembly_Review": "",
        "Overall_QC_Flag": "",
    })

    flags = []

    if sample_dir is None:
        flags.append("OUTPUT_NOT_FOUND")
        out["Overall_QC_Flag"] = ";".join(flags)
        results.append(out)
        continue

    out["Source_Directory"] = str(sample_dir.parent.parent)

    assembler = first_row(
        sample_dir / "main" / "assembler" / f"{exp}.tsv"
    )

    checkm2 = first_row(
        sample_dir / "tools" / "checkm2" / f"{exp}.tsv"
    )

    mlst = first_row(
        sample_dir / "tools" / "mlst" / f"{exp}.tsv"
    )

    amr_rows = read_tsv(
        sample_dir / "tools" / "amrfinderplus" / f"{exp}.tsv"
    )

    # Assembly metrics
    genome_size = clean_int(
        assembler.get("total_contig_length")
    )
    total_contigs = clean_int(
        assembler.get("total_contig")
    )
    n50 = clean_int(
        assembler.get("n50_contig_length")
    )
    l50 = clean_int(
        assembler.get("l50_contig_count")
    )
    max_contig = clean_int(
        assembler.get("max_contig_length")
    )

    out["Genome_Size_bp"] = genome_size if genome_size is not None else ""
    out["Total_Contigs"] = total_contigs if total_contigs is not None else ""
    out["N50_bp"] = n50 if n50 is not None else ""
    out["L50"] = l50 if l50 is not None else ""
    out["Max_Contig_bp"] = max_contig if max_contig is not None else ""

    # CheckM2
    completeness = clean_float(checkm2.get("Completeness"))
    contamination = clean_float(checkm2.get("Contamination"))

    out["Completeness_pct"] = (
        completeness if completeness is not None else ""
    )
    out["Contamination_pct"] = (
        contamination if contamination is not None else ""
    )

    if completeness is None or contamination is None:
        out["CheckM2_QC"] = "MISSING"
        flags.append("CHECKM2_MISSING")
    elif completeness >= 95 and contamination <= 5:
        out["CheckM2_QC"] = "PASS"
    else:
        out["CheckM2_QC"] = "REVIEW"
        if completeness < 95:
            flags.append("LOW_COMPLETENESS")
        if contamination > 5:
            flags.append("HIGH_CONTAMINATION")

    # Assembly review only — not automatic exclusion
    assembly_flags = []

    if total_contigs is None:
        assembly_flags.append("ASSEMBLY_METRICS_MISSING")
    else:
        if total_contigs > 500:
            assembly_flags.append("HIGH_FRAGMENTATION")

    if n50 is not None and n50 < 20000:
        assembly_flags.append("LOW_N50")

    out["Assembly_Review"] = (
        ";".join(assembly_flags) if assembly_flags else "OK"
    )

    if assembly_flags:
        flags.extend(assembly_flags)

    # MLST
    out["MLST_Scheme"] = mlst.get("SCHEME", "")
    out["ST"] = mlst.get("ST", "")
    out["MLST_Status"] = mlst.get("STATUS", "")

    if not mlst:
        flags.append("MLST_MISSING")

    # AMRFinder
    out["AMRFinder_Total_Hits"] = len(amr_rows)

    amr_hits = [
        r for r in amr_rows
        if str(r.get("Type", "")).strip().upper() == "AMR"
    ]

    vir_hits = [
        r for r in amr_rows
        if str(r.get("Type", "")).strip().upper() == "VIRULENCE"
    ]

    symbols = sorted({
        str(r.get("Element symbol", "")).strip()
        for r in amr_hits
        if str(r.get("Element symbol", "")).strip()
    })

    out["AMR_Hit_Count"] = len(amr_hits)
    out["AMR_Distinct_Symbol_Count"] = len(symbols)
    out["AMR_Symbols"] = ";".join(symbols)
    out["Virulence_Hit_Count"] = len(vir_hits)

    if not amr_rows:
        flags.append("AMRFINDER_EMPTY_OR_MISSING")

    out["Overall_QC_Flag"] = (
        ";".join(dict.fromkeys(flags)) if flags else "PASS"
    )

    results.append(out)


# ============================================================
# 4. SORT BY ECI NUMBER
# ============================================================

def master_num(x):
    m = re.search(r"(\d+)$", x["Master_ID"])
    return int(m.group(1)) if m else 999999

results.sort(key=master_num)


# ============================================================
# 5. WRITE TSV
# ============================================================

fields = list(results[0].keys())

with OUT_TSV.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(
        fh,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(results)


# ============================================================
# 6. WRITE XLSX
# ============================================================

wb_out = Workbook()
ws = wb_out.active
ws.title = "MASTER_QC"

ws.append(fields)

for row in results:
    ws.append([row[f] for f in fields])

ws.freeze_panes = "A2"
ws.auto_filter.ref = ws.dimensions

for col in ws.columns:
    letter = col[0].column_letter
    width = min(
        max(len(str(cell.value or "")) for cell in col) + 2,
        45
    )
    ws.column_dimensions[letter].width = max(width, 10)

wb_out.save(OUT_XLSX)


# ============================================================
# 7. SUMMARY
# ============================================================

found = sum(
    1 for x in results
    if x["Source_Directory"]
)

missing = [
    x for x in results
    if not x["Source_Directory"]
]

checkm2_pass = sum(
    1 for x in results
    if x["CheckM2_QC"] == "PASS"
)

overall_pass = sum(
    1 for x in results
    if x["Overall_QC_Flag"] == "PASS"
)

print("========================================")
print("MASTER QC BUILD COMPLETE")
print("========================================")
print(f"Expected Illumina cohort : {len(results)}")
print(f"Outputs found            : {found}")
print(f"Outputs missing          : {len(missing)}")
print(f"CheckM2 PASS             : {checkm2_pass}")
print(f"Overall unflagged        : {overall_pass}")
print()
print(f"TSV  : {OUT_TSV}")
print(f"XLSX : {OUT_XLSX}")

if missing:
    print()
    print("=== MISSING OUTPUTS ===")
    for x in missing:
        print(
            x["Master_ID"],
            x["BioSample"],
            x["Experiment_Accession"]
        )
