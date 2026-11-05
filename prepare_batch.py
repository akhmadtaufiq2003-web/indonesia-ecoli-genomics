import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

from openpyxl import load_workbook


DATA_ROOT = Path.home() / "THESIS_WGS"
METADATA = DATA_ROOT / "00_metadata" / "WGS_EC_frozen_metadata_v2.xlsx"

SOURCE_COLUMN = (
    "Data Source(Accession No.;Sequencing Platform;"
    "Sequencing Library;Insert Size;Experiment;Status)"
)

EXPERIMENT_PATTERN = re.compile(r"^(SRX|ERX|DRX)\d+$")


def read_records(workbook, sheet_name):
    rows = workbook[sheet_name].iter_rows(values_only=True)
    headers = next(rows)

    for values in rows:
        yield dict(zip(headers, values))


def main():
    parser = argparse.ArgumentParser(
        description="Prepare a Bactopia accession file from frozen metadata."
    )
    parser.add_argument("--batch", required=True, help="Batch directory name")
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--count", type=int, default=5)
    args = parser.parse_args()

    if args.start < 1 or args.count < 1:
        parser.error("--start and --count must be positive integers")

    output_dir = DATA_ROOT / args.batch

    if output_dir.exists() and any(output_dir.iterdir()):
        parser.error(
            f"Output directory is not empty: {output_dir}. "
            "Choose a new batch directory to avoid overwriting existing results."
        )

    wb = load_workbook(METADATA, read_only=True, data_only=True)

    experiments = defaultdict(set)

    for row in read_records(wb, "Enterobase"):
        biosample = str(row.get("Sample ID") or "").strip()
        source = str(row.get(SOURCE_COLUMN) or "")

        parts = source.split(";")

        if biosample and len(parts) >= 5:
            experiment = parts[4].strip()

            if EXPERIMENT_PATTERN.fullmatch(experiment):
                experiments[biosample].add(experiment)

    selected = []
    issues = []

    first_id = args.start
    last_id = args.start + args.count - 1

    for row in read_records(wb, "MASTER_METADATA"):
        master_id = str(row.get("Master_ID") or "").strip()
        match = re.fullmatch(r"ECI_(\d+)", master_id)

        if not match:
            continue

        number = int(match.group(1))

        if not first_id <= number <= last_id:
            continue

        if not (
            row.get("Final_Dataset_Status") == "Include"
            and row.get("Metadata_Eligibility") == "Eligible"
            and row.get("WGS_QC_Readiness") == "Ready"
        ):
            issues.append((master_id, "Metadata status is not eligible/ready"))
            continue

        biosample = str(row.get("BioSample") or "").strip()
        matches = sorted(experiments.get(biosample, set()))

        if len(matches) != 1:
            issues.append(
                (master_id, f"Expected 1 Experiment accession; found {matches}")
            )
            continue

        selected.append({
            "Master_ID": master_id,
            "BioSample": biosample,
            "Run_Accession": str(row.get("Run_Accession(s)") or "").strip(),
            "Experiment_Accession": matches[0],
            "Analysis_Group": str(row.get("Analysis_Group") or ""),
        })

    wb.close()

    if issues or len(selected) != args.count:
        print("Batch preparation stopped. No output files were written.")

        for master_id, reason in issues:
            print(f"  {master_id}: {reason}")

        if len(selected) != args.count:
            print(f"Expected {args.count} samples; found {len(selected)}.")

        raise SystemExit(1)

    output_dir.mkdir(parents=True, exist_ok=True)

    accession_file = output_dir / "accessions.txt"
    mapping_file = output_dir / "accession_mapping.tsv"

    with accession_file.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["accession", "runtype", "species", "genome_size"])

        for sample in selected:
            writer.writerow([
                sample["Experiment_Accession"],
                "illumina",
                "Escherichia coli",
                5000000,
            ])

    with mapping_file.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "Master_ID",
                "BioSample",
                "Run_Accession",
                "Experiment_Accession",
                "Analysis_Group",
            ],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(selected)

    print(f"Batch prepared: {output_dir}")
    print(f"Samples: {len(selected)}")
    print(f"Accession file: {accession_file}")
    print(f"Mapping file: {mapping_file}")

    for sample in selected:
        print(
            f"{sample['Master_ID']}  "
            f"{sample['BioSample']}  "
            f"{sample['Experiment_Accession']}"
        )


if __name__ == "__main__":
    main()
