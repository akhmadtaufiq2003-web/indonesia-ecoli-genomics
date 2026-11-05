#!/usr/bin/env python3

from pathlib import Path
import csv
from collections import Counter, defaultdict

ROOT = Path.home() / "THESIS_WGS"

AMR_INT = (
    ROOT
    / "26_amr_integron_linkage_189"
    / "amr_integron_linkage_189.tsv"
)

AMR_MOB = (
    ROOT
    / "24_mobilome_189"
    / "amr_mob_linkage_v2"
    / "amr_hits_with_mob_recon_context_189_v2.tsv"
)

OUTDIR = ROOT / "27_amr_integron_mob_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUT_LINK = OUTDIR / "amr_integron_mob_context_189.tsv"
OUT_SUMMARY = OUTDIR / "amr_integron_mob_isolate_summary_189.tsv"
OUT_AUDIT = OUTDIR / "AMR_INTEGRON_MOB_AUDIT_v1.txt"


def read_tsv(path):
    with path.open("r", encoding="utf-8", errors="replace", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=fields,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)


if not AMR_INT.exists():
    raise SystemExit(f"Missing file: {AMR_INT}")

if not AMR_MOB.exists():
    raise SystemExit(f"Missing file: {AMR_MOB}")


integron_rows = read_tsv(AMR_INT)
mob_rows = read_tsv(AMR_MOB)

if len(integron_rows) != 2042:
    raise SystemExit(
        f"Expected 2042 AMR-integron rows; found {len(integron_rows)}"
    )

if len(mob_rows) != 2042:
    raise SystemExit(
        f"Expected 2042 AMR-MOB rows; found {len(mob_rows)}"
    )


# ------------------------------------------------------------
# Build robust AMR keys
# ------------------------------------------------------------

def norm(v):
    return (v or "").strip()


def make_key(row):
    acc = norm(
        row.get("Experiment_Accession")
        or row.get("Name")
    )

    gene = norm(
        row.get("Element_symbol")
        or row.get("Element symbol")
        or row.get("AMR_symbol")
    )

    contig = norm(
        row.get("Normalized_Contig")
        or row.get("AMR_contig_mob_normalized")
        or row.get("Normalized_contig")
        or row.get("AMR_Contig_Normalized")
        or row.get("Contig_Normalized")
        or row.get("Contig id")
    )

    start = norm(
        row.get("AMR_Start")
        or row.get("Start")
    )

    stop = norm(
        row.get("AMR_Stop")
        or row.get("Stop")
    )

    return (acc, gene, contig, start, stop)


# inspect possible location columns in MOB file
mob_fields = set(mob_rows[0].keys()) if mob_rows else set()

candidate_location_cols = [
    "AMR_Location_Prediction",
    "Predicted_Location",
    "predicted_location",
    "Location_Prediction",
    "AMR_location_prediction",
]

location_col = None

for c in candidate_location_cols:
    if c in mob_fields:
        location_col = c
        break

if location_col is None:
    # fallback: search for a column containing both location/prediction concepts
    for c in mob_fields:
        cl = c.lower()
        if "location" in cl and ("predict" in cl or "amr" in cl):
            location_col = c
            break

if location_col is None:
    print("Available MOB columns:")
    for c in sorted(mob_fields):
        print(" ", c)
    raise SystemExit(
        "Could not identify MOB-recon AMR location prediction column."
    )


mob_index = defaultdict(list)

for row in mob_rows:
    mob_index[make_key(row)].append(row)


joined = []
unmatched = []
ambiguous = []

for r in integron_rows:
    key = make_key(r)
    hits = mob_index.get(key, [])

    if len(hits) == 0:
        unmatched.append(key)
        continue

    if len(hits) > 1:
        ambiguous.append((key, len(hits)))

    m = hits[0]

    out = dict(r)

    out["MOB_Location_Prediction"] = norm(m.get(location_col))

    # copy useful MOB-recon context if present
    optional_cols = [
        "molecule_type",
        "primary_cluster_id",
        "secondary_cluster_id",
        "rep_type(s)",
        "rep_type_accession(s)",
        "relaxase_type(s)",
        "mpf_type",
        "predicted_mobility",
    ]

    for c in optional_cols:
        if c in m:
            out[f"MOB_{c}"] = norm(m.get(c))

    # strict interpretation flag
    if (
        out.get("Integron_Relation") == "inside_structure"
        and out.get("Structure_Type") == "complete"
    ):
        out["Strict_Complete_Integron_ARG"] = "YES"
    else:
        out["Strict_Complete_Integron_ARG"] = "NO"

    joined.append(out)


if unmatched:
    print("ERROR: unmatched AMR rows:", len(unmatched))
    for x in unmatched[:20]:
        print(" ", x)
    raise SystemExit(1)


# ------------------------------------------------------------
# Isolate summary
# ------------------------------------------------------------

by_acc = defaultdict(list)

for r in joined:
    by_acc[r["Experiment_Accession"]].append(r)

summary_rows = []

for acc, rows in sorted(by_acc.items()):

    strict = [
        r for r in rows
        if r["Strict_Complete_Integron_ARG"] == "YES"
    ]

    strict_plasmid = [
        r for r in strict
        if r["MOB_Location_Prediction"] == "predicted_plasmid_associated"
    ]

    strict_chr = [
        r for r in strict
        if r["MOB_Location_Prediction"] == "predicted_chromosome_associated"
    ]

    calin_inside = [
        r for r in rows
        if (
            r["Integron_Relation"] == "inside_structure"
            and r["Structure_Type"] == "CALIN"
        )
    ]

    boundary = [
        r for r in rows
        if r["Integron_Relation"] == "overlaps_structure_boundary"
    ]

    summary_rows.append({
        "Experiment_Accession": acc,
        "AMR_Hit_Count": len(rows),
        "Strict_Complete_Integron_ARG_Hits": len(strict),
        "Strict_Complete_Integron_ARG_Plasmid": len(strict_plasmid),
        "Strict_Complete_Integron_ARG_Chromosome": len(strict_chr),
        "CALIN_Inside_ARG_Hits": len(calin_inside),
        "Boundary_Overlap_ARG_Hits": len(boundary),
        "Has_Strict_Complete_Integron_ARG": "YES" if strict else "NO",
        "Has_Strict_Complete_Integron_ARG_Plasmid": (
            "YES" if strict_plasmid else "NO"
        ),
    })


# ------------------------------------------------------------
# Write
# ------------------------------------------------------------

fields = list(joined[0].keys())

write_tsv(
    OUT_LINK,
    joined,
    fields
)

summary_fields = [
    "Experiment_Accession",
    "AMR_Hit_Count",
    "Strict_Complete_Integron_ARG_Hits",
    "Strict_Complete_Integron_ARG_Plasmid",
    "Strict_Complete_Integron_ARG_Chromosome",
    "CALIN_Inside_ARG_Hits",
    "Boundary_Overlap_ARG_Hits",
    "Has_Strict_Complete_Integron_ARG",
    "Has_Strict_Complete_Integron_ARG_Plasmid",
]

write_tsv(
    OUT_SUMMARY,
    summary_rows,
    summary_fields
)


# ------------------------------------------------------------
# Audit
# ------------------------------------------------------------

strict_rows = [
    r for r in joined
    if r["Strict_Complete_Integron_ARG"] == "YES"
]

strict_loc = Counter(
    r["MOB_Location_Prediction"]
    for r in strict_rows
)

strict_genes = Counter(
    r["Element_symbol"]
    for r in strict_rows
)

plasmid_strict_genes = Counter(
    r["Element_symbol"]
    for r in strict_rows
    if r["MOB_Location_Prediction"] == "predicted_plasmid_associated"
)

chr_strict_genes = Counter(
    r["Element_symbol"]
    for r in strict_rows
    if r["MOB_Location_Prediction"] == "predicted_chromosome_associated"
)

strict_isolates = {
    r["Experiment_Accession"]
    for r in strict_rows
}

strict_plasmid_isolates = {
    r["Experiment_Accession"]
    for r in strict_rows
    if r["MOB_Location_Prediction"] == "predicted_plasmid_associated"
}

strict_chr_isolates = {
    r["Experiment_Accession"]
    for r in strict_rows
    if r["MOB_Location_Prediction"] == "predicted_chromosome_associated"
}


with OUT_AUDIT.open("w", encoding="utf-8") as f:

    f.write("AMR x INTEGRONFINDER x MOB-RECON AUDIT v1\n")
    f.write("========================================\n\n")

    f.write(f"AMR-integron rows input: {len(integron_rows)}\n")
    f.write(f"AMR-MOB rows input: {len(mob_rows)}\n")
    f.write(f"Joined rows: {len(joined)}\n")
    f.write(f"Unmatched rows: {len(unmatched)}\n")
    f.write(f"Ambiguous duplicate matches: {len(ambiguous)}\n")
    f.write(f"MOB location column used: {location_col}\n\n")

    f.write("Strict complete-integron ARG hits\n")
    f.write("---------------------------------\n")
    f.write(f"Total strict hits: {len(strict_rows)}\n")
    f.write(f"Isolates with >=1 strict hit: {len(strict_isolates)}\n")

    for loc, n in sorted(strict_loc.items()):
        f.write(f"{loc}\t{n}\n")

    f.write(
        f"Isolates with >=1 strict plasmid-associated hit: "
        f"{len(strict_plasmid_isolates)}\n"
    )

    f.write(
        f"Isolates with >=1 strict chromosome-associated hit: "
        f"{len(strict_chr_isolates)}\n"
    )

    f.write("\nTop strict complete-integron ARGs\n")
    f.write("---------------------------------\n")
    for gene, n in strict_genes.most_common(25):
        f.write(f"{gene}\t{n}\n")

    f.write("\nTop plasmid-associated strict ARGs\n")
    f.write("----------------------------------\n")
    for gene, n in plasmid_strict_genes.most_common(25):
        f.write(f"{gene}\t{n}\n")

    f.write("\nTop chromosome-associated strict ARGs\n")
    f.write("-------------------------------------\n")
    for gene, n in chr_strict_genes.most_common(25):
        f.write(f"{gene}\t{n}\n")

    f.write("\nInterpretation\n")
    f.write("--------------\n")
    f.write(
        "Strict complete-integron ARG = AMRFinderPlus AMR interval fully "
        "contained within an IntegronFinder structure classified as complete.\n"
    )
    f.write(
        "MOB-recon location is a short-read in-silico prediction and should "
        "be described as plasmid-associated or chromosome-associated, not "
        "as definitive physical localization.\n"
    )


print("DONE")
print("Linkage :", OUT_LINK)
print("Summary :", OUT_SUMMARY)
print("Audit   :", OUT_AUDIT)
