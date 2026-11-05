import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path
from openpyxl import load_workbook

ROOT = Path.home() / "THESIS_WGS"
METADATA = ROOT / "00_metadata" / "WGS_EC_frozen_metadata_v2.xlsx"

SOURCE_COLUMN = (
    "Data Source(Accession No.;Sequencing Platform;"
    "Sequencing Library;Insert Size;Experiment;Status)"
)

EXPERIMENT_PATTERN = re.compile(r"^(SRX|ERX|DRX)\d+$")

def records(wb, sheet):
    rows = wb[sheet].iter_rows(values_only=True)
    headers = next(rows)
    for values in rows:
        yield dict(zip(headers, values))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--batch", required=True)
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--count", type=int, default=15)
    args = parser.parse_args()

    outdir = ROOT / args.batch

    if outdir.exists() and any(outdir.iterdir()):
        parser.error(f"Output directory is not empty: {outdir}")

    wb = load_workbook(METADATA, read_only=True, data_only=True)

    experiments = defaultdict(set)
    platforms = defaultdict(set)

    for row in records(wb, "Enterobase"):
        biosample = str(row.get("Sample ID") or "").strip()
        source = str(row.get(SOURCE_COLUMN) or "").strip()

        if not biosample or not source:
            continue

        parts = source.split(";")

        if len(parts) >= 2:
            platform = parts[1].strip().upper()
            if platform:
                platforms[biosample].add(platform)

        if len(parts) >= 5:
            experiment = parts[4].strip()
            if EXPERIMENT_PATTERN.fullmatch(experiment):
                experiments[biosample].add(experiment)

    selected = []
    skipped_platform = []

    for row in records(wb, "MASTER_METADATA"):
        master_id = str(row.get("Master_ID") or "").strip()
        match = re.fullmatch(r"ECI_(\d+)", master_id)

        if not match:
            continue

        number = int(match.group(1))

        if number < args.start:
            continue

        if not (
            row.get("Final_Dataset_Status") == "Include"
            and row.get("Metadata_Eligibility") == "Eligible"
            and row.get("WGS_QC_Readiness") == "Ready"
        ):
            continue

        biosample = str(row.get("BioSample") or "").strip()

        sample_platforms = sorted(platforms.get(biosample, set()))

        if sample_platforms != ["ILLUMINA"]:
            skipped_platform.append(
                (master_id, biosample, "|".join(sample_platforms) or "UNKNOWN")
            )
            continue

        matches = sorted(experiments.get(biosample, set()))

        if len(matches) != 1:
            print(
                f"SKIP {master_id}: expected 1 Experiment accession; "
                f"found {matches}"
            )
            continue

        selected.append({
            "Master_ID": master_id,
            "BioSample": biosample,
            "Run_Accession": str(row.get("Run_Accession(s)") or "").strip(),
            "Experiment_Accession": matches[0],
            "Analysis_Group": str(row.get("Analysis_Group") or ""),
            "Platform": "ILLUMINA",
            "Number": number,
        })

    selected.sort(key=lambda x: x["Number"])
    selected = selected[:args.count]

    wb.close()

    if len(selected) < args.count:
        print(
            f"Only {len(selected)} eligible Illumina samples found "
            f"from ECI_{args.start:03d} onward."
        )
        raise SystemExit(1)

    outdir.mkdir(parents=True, exist_ok=True)

    with (outdir / "accessions.txt").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "runtype", "species", "genome_size"])

        for s in selected:
            writer.writerow([
                s["Experiment_Accession"],
                "illumina",
                "Escherichia coli",
                5000000
            ])

    fields = [
        "Master_ID",
        "BioSample",
        "Run_Accession",
        "Experiment_Accession",
        "Analysis_Group",
        "Platform",
    ]

    with (outdir / "accession_mapping.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n"
        )
        writer.writeheader()

        for s in selected:
            writer.writerow({k: s[k] for k in fields})

    print(f"Batch prepared: {outdir}")
    print(f"Samples: {len(selected)}")
    print("Primary cohort: ILLUMINA only")

    for s in selected:
        print(
            f"{s['Master_ID']}  "
            f"{s['BioSample']}  "
            f"{s['Experiment_Accession']}  "
            f"{s['Analysis_Group']}"
        )

    if skipped_platform:
        print("\nNon-Illumina samples skipped:")
        for x in skipped_platform:
            print(" ", *x)

if __name__ == "__main__":
    main()
