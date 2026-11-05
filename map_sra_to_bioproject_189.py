#!/usr/bin/env python3

from pathlib import Path
import csv
import time
import urllib.parse
import urllib.request
import urllib.error
import xml.etree.ElementTree as ET

ROOT = Path.home() / "THESIS_WGS"

INFILE = ROOT / "00_metadata" / "final_cohort_189.tsv"

OUTDIR = ROOT / "32_bioproject_mapping_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTFILE = OUTDIR / "experiment_to_bioproject_189.tsv"
AUDIT = OUTDIR / "BIOPROJECT_MAPPING_AUDIT_v1.txt"

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

REQUEST_DELAY = 0.8
MAX_RETRIES = 6


def get(url):
    delay = 2.0

    for attempt in range(1, MAX_RETRIES + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={
                    "User-Agent": "THESIS-WGS/1.0"
                }
            )

            with urllib.request.urlopen(
                req,
                timeout=60
            ) as r:
                data = r.read()

            time.sleep(REQUEST_DELAY)
            return data

        except urllib.error.HTTPError as e:
            if e.code == 429:
                print(
                    f"[429] Rate limited; "
                    f"retry {attempt}/{MAX_RETRIES} "
                    f"after {delay:.1f}s"
                )
                time.sleep(delay)
                delay *= 2
                continue

            raise

        except Exception as e:
            if attempt == MAX_RETRIES:
                raise

            print(
                f"[WARN] {type(e).__name__}: {e}; "
                f"retry {attempt}/{MAX_RETRIES} "
                f"after {delay:.1f}s"
            )

            time.sleep(delay)
            delay *= 2

    raise RuntimeError("Request failed after retries")


def esearch_experiment(acc):
    q = urllib.parse.urlencode({
        "db": "sra",
        "term": f"{acc}[All Fields]",
        "retmode": "xml"
    })

    xml = get(BASE + "esearch.fcgi?" + q)
    root = ET.fromstring(xml)

    return [
        x.text
        for x in root.findall(".//Id")
        if x.text
    ]


def efetch_record(uid):
    q = urllib.parse.urlencode({
        "db": "sra",
        "id": uid,
        "retmode": "xml"
    })

    xml = get(BASE + "efetch.fcgi?" + q)

    return ET.fromstring(xml)


def extract_study_bioproject(root):
    study = root.find(".//STUDY_REF")

    study_acc = ""
    if study is not None:
        study_acc = study.attrib.get(
            "accession",
            ""
        )

    bioprojects = []

    for xid in root.findall(".//EXTERNAL_ID"):
        ns = (
            xid.attrib.get("namespace", "")
            or ""
        ).strip()

        value = (
            xid.text
            or ""
        ).strip()

        if (
            ns.lower() == "bioproject"
            and value
        ):
            bioprojects.append(value)

    # preserve order, remove duplicates
    seen = set()
    unique_bp = []

    for bp in bioprojects:
        if bp not in seen:
            seen.add(bp)
            unique_bp.append(bp)

    return study_acc, unique_bp


with INFILE.open(
    "r",
    encoding="utf-8",
    newline=""
) as f:
    rows = list(
        csv.DictReader(
            f,
            delimiter="\t"
        )
    )

if len(rows) != 189:
    raise SystemExit(
        f"Expected 189 isolates; found {len(rows)}"
    )


results = []

for i, row in enumerate(rows, start=1):
    acc = row["Experiment_Accession"]

    print(
        f"[{i:03d}/189] {acc}",
        flush=True
    )

    out = {
        "Master_ID": row.get("Master_ID", ""),
        "BioSample": row.get("BioSample", ""),
        "Experiment_Accession": acc,
        "Analysis_Group": row.get(
            "Analysis_Group",
            ""
        ),
        "SRA_UID": "",
        "SRA_Study": "",
        "BioProject": "",
        "Mapping_Status": "",
    }

    try:
        ids = esearch_experiment(acc)

        if not ids:
            out["Mapping_Status"] = "NOT_FOUND"
            results.append(out)
            continue

        uid = ids[0]
        out["SRA_UID"] = uid

        root = efetch_record(uid)

        study_acc, bioprojects = (
            extract_study_bioproject(root)
        )

        out["SRA_Study"] = study_acc

        if len(bioprojects) == 1:
            out["BioProject"] = bioprojects[0]
            out["Mapping_Status"] = "OK"

        elif len(bioprojects) > 1:
            out["BioProject"] = ";".join(
                bioprojects
            )
            out["Mapping_Status"] = (
                "MULTIPLE_BIOPROJECTS"
            )

        else:
            out["Mapping_Status"] = (
                "NO_BIOPROJECT"
            )

    except Exception as e:
        out["Mapping_Status"] = (
            f"ERROR:{type(e).__name__}"
        )

        print(
            f"  ERROR {acc}: {e}",
            flush=True
        )

    results.append(out)


fields = [
    "Master_ID",
    "BioSample",
    "Experiment_Accession",
    "Analysis_Group",
    "SRA_UID",
    "SRA_Study",
    "BioProject",
    "Mapping_Status",
]

with OUTFILE.open(
    "w",
    encoding="utf-8",
    newline=""
) as f:
    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t",
        lineterminator="\n"
    )
    w.writeheader()
    w.writerows(results)


status_counts = {}

for r in results:
    status_counts[
        r["Mapping_Status"]
    ] = (
        status_counts.get(
            r["Mapping_Status"],
            0
        )
        + 1
    )


with AUDIT.open(
    "w",
    encoding="utf-8"
) as f:

    f.write(
        "SRA EXPERIMENT -> BIOPROJECT MAPPING AUDIT v1\n"
    )
    f.write(
        "============================================\n\n"
    )

    f.write(
        f"Input isolates: {len(rows)}\n"
    )

    f.write(
        f"Output rows: {len(results)}\n\n"
    )

    f.write(
        "Mapping status\n"
        "--------------\n"
    )

    for k, v in sorted(
        status_counts.items()
    ):
        f.write(
            f"{k}\t{v}\n"
        )

    unique_studies = sorted(
        set(
            r["SRA_Study"]
            for r in results
            if r["SRA_Study"]
        )
    )

    unique_bp = sorted(
        set(
            r["BioProject"]
            for r in results
            if r["BioProject"]
        )
    )

    f.write(
        f"\nDistinct SRA Studies: "
        f"{len(unique_studies)}\n"
    )

    f.write(
        f"Distinct BioProjects: "
        f"{len(unique_bp)}\n"
    )

    f.write(
        "\nSRA Studies\n"
        "-----------\n"
    )

    for x in unique_studies:
        f.write(
            f"{x}\n"
        )

    f.write(
        "\nBioProjects\n"
        "-----------\n"
    )

    for x in unique_bp:
        f.write(
            f"{x}\n"
        )


print("DONE")
print("Mapping:", OUTFILE)
print("Audit  :", AUDIT)
