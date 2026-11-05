#!/usr/bin/env python3

from pathlib import Path
import csv
import re
from collections import defaultdict, Counter

ROOT = Path.home() / "THESIS_WGS"

INTEGRON_DIR = ROOT / "25_integronfinder_189" / "consolidated"
STRUCT_FILE = INTEGRON_DIR / "integron_structures_189.tsv"
ISOLATE_FILE = INTEGRON_DIR / "integron_isolate_summary_189.tsv"

OUTDIR = ROOT / "26_amr_integron_linkage_189"
OUTDIR.mkdir(parents=True, exist_ok=True)

LINK_OUT = OUTDIR / "amr_integron_linkage_189.tsv"
SUMMARY_OUT = OUTDIR / "amr_integron_isolate_summary_189.tsv"
AUDIT_OUT = OUTDIR / "AMR_INTEGRON_LINKAGE_AUDIT_v1.txt"


# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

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


def normalize_contig(acc, raw):
    """
    Convert Bactopia AMRFinderPlus contig IDs such as:
      gnl|Bactopia|SRX7435361_8
    into IntegronFinder-style:
      SRX7435361_00008

    Already-normalized IDs are retained.
    """
    raw = (raw or "").strip()

    # Remove MOB/FASTA descriptions if somehow present
    raw = raw.split()[0]

    # Bactopia AMRFinderPlus form
    m = re.search(
        r"gnl\|Bactopia\|(?:[^|]*?)?([SED]RX\d+)_(\d+)$",
        raw
    )

    if m:
        accession = m.group(1)
        number = int(m.group(2))
        return f"{accession}_{number:05d}"

    # Simpler ACC_number form
    m = re.fullmatch(r"([SED]RX\d+)_(\d+)", raw)

    if m:
        accession = m.group(1)
        number = int(m.group(2))
        return f"{accession}_{number:05d}"

    # Fallback using supplied accession if suffix is recoverable
    m = re.search(r"_(\d+)$", raw)

    if m and acc:
        return f"{acc}_{int(m.group(1)):05d}"

    return raw


def as_int(value):
    try:
        return int(float(value))
    except Exception:
        return None


# ------------------------------------------------------------
# Load consolidated AMRFinderPlus AMR file
# ------------------------------------------------------------

AMR_FILE = (
    ROOT
    / "23_resistome_189"
    / "amrfinderplus_AMR_hits_189_v2.tsv"
)

if not AMR_FILE.exists():
    raise SystemExit(f"AMR file not found: {AMR_FILE}")

with AMR_FILE.open(
    "r",
    encoding="utf-8",
    errors="replace",
    newline=""
) as f:
    reader = csv.DictReader(f, delimiter="\t")
    amr_rows = [
        r for r in reader
        if (r.get("Type") or "").strip().upper() == "AMR"
    ]

if len(amr_rows) != 2042:
    raise SystemExit(
        f"Expected 2042 AMR rows; found {len(amr_rows)} in {AMR_FILE}"
    )

print("AMR file:")
print(AMR_FILE)
print("AMR rows:", len(amr_rows))


# ------------------------------------------------------------
# Load IntegronFinder structures
# ------------------------------------------------------------

structures = read_tsv(STRUCT_FILE)
isolate_integron = read_tsv(ISOLATE_FILE)

if len(isolate_integron) != 189:
    raise SystemExit(
        f"Expected 189 IntegronFinder isolate summaries; "
        f"found {len(isolate_integron)}"
    )

if len(structures) != 209:
    raise SystemExit(
        f"Expected 209 IntegronFinder structures; found {len(structures)}"
    )


structures_by_key = defaultdict(list)

for s in structures:
    acc = s["Experiment_Accession"].strip()
    contig = normalize_contig(acc, s["ID_replicon"])

    start = as_int(s["Start"])
    end = as_int(s["End"])

    if start is None or end is None:
        continue

    lo = min(start, end)
    hi = max(start, end)

    s2 = dict(s)
    s2["_contig"] = contig
    s2["_start"] = lo
    s2["_end"] = hi

    structures_by_key[(acc, contig)].append(s2)


integron_positive = {
    r["Experiment_Accession"]
    for r in isolate_integron
    if r["Integron_Positive"] == "YES"
}


# ------------------------------------------------------------
# Link every AMR hit
# ------------------------------------------------------------

linked_rows = []

unparseable_coords = 0
unparseable_contigs = 0

for i, r in enumerate(amr_rows, 1):

    acc = (
        (r.get("Experiment_Accession") or "").strip()
        or (r.get("Name") or "").strip()
    )

    raw_contig = (r.get("Contig id") or "").strip()
    contig = normalize_contig(acc, raw_contig)

    start = as_int(r.get("Start"))
    stop = as_int(r.get("Stop"))

    if not contig:
        unparseable_contigs += 1

    if start is None or stop is None:
        unparseable_coords += 1

    lo = min(start, stop) if start is not None and stop is not None else None
    hi = max(start, stop) if start is not None and stop is not None else None

    candidates_struct = structures_by_key.get((acc, contig), [])

    best = None
    best_priority = -1
    best_distance = None

    for s in candidates_struct:

        s_lo = s["_start"]
        s_hi = s["_end"]

        full_inside = (
            lo is not None and
            hi is not None and
            lo >= s_lo and
            hi <= s_hi
        )

        overlap = (
            lo is not None and
            hi is not None and
            hi >= s_lo and
            lo <= s_hi
        )

        if full_inside:
            priority = 3
            distance = 0

        elif overlap:
            priority = 2
            distance = 0

        else:
            priority = 1

            if hi is not None and hi < s_lo:
                distance = s_lo - hi

            elif lo is not None and lo > s_hi:
                distance = lo - s_hi

            else:
                distance = None

        if (
            priority > best_priority
            or (
                priority == best_priority
                and distance is not None
                and (
                    best_distance is None
                    or distance < best_distance
                )
            )
        ):
            best = s
            best_priority = priority
            best_distance = distance


    if best_priority == 3:
        relation = "inside_structure"

    elif best_priority == 2:
        relation = "overlaps_structure_boundary"

    elif best_priority == 1:
        relation = "same_contig_outside_structure"

    else:
        relation = "no_integron_structure_on_contig"


    if best is not None:
        structure_type = best["Structure_Type"]
        structure_uid = best["Structure_UID"]
        structure_start = best["_start"]
        structure_end = best["_end"]
        distance = best_distance

    else:
        structure_type = ""
        structure_uid = ""
        structure_start = ""
        structure_end = ""
        distance = ""


    linked_rows.append({
        "AMR_Hit_ID": f"AMR_{i:05d}",
        "Experiment_Accession": acc,
        "Element_symbol": r.get("Element symbol", ""),
        "Element_name": r.get("Element name", ""),
        "Class": r.get("Class", ""),
        "Subclass": r.get("Subclass", ""),
        "Method": r.get("Method", ""),
        "AMR_Contig_Raw": raw_contig,
        "Normalized_Contig": contig,
        "AMR_Start": lo if lo is not None else "",
        "AMR_Stop": hi if hi is not None else "",
        "Integron_Relation": relation,
        "Structure_Type": structure_type,
        "Structure_UID": structure_uid,
        "Structure_Start": structure_start,
        "Structure_End": structure_end,
        "Distance_to_Structure_bp": distance,
        "Isolate_Integron_Positive": (
            "YES" if acc in integron_positive else "NO"
        ),
    })


# ------------------------------------------------------------
# Per-isolate summary
# ------------------------------------------------------------

by_isolate = defaultdict(list)

for r in linked_rows:
    by_isolate[r["Experiment_Accession"]].append(r)


all_accessions = sorted(
    set(by_isolate) |
    {r["Experiment_Accession"] for r in isolate_integron}
)

summary_rows = []

for acc in all_accessions:

    rows = by_isolate.get(acc, [])

    inside = [
        r for r in rows
        if r["Integron_Relation"] == "inside_structure"
    ]

    boundary = [
        r for r in rows
        if r["Integron_Relation"] == "overlaps_structure_boundary"
    ]

    same_contig = [
        r for r in rows
        if r["Integron_Relation"] == "same_contig_outside_structure"
    ]

    complete_inside = [
        r for r in inside
        if r["Structure_Type"] == "complete"
    ]

    calin_inside = [
        r for r in inside
        if r["Structure_Type"] == "CALIN"
    ]

    in0_inside = [
        r for r in inside
        if r["Structure_Type"] == "In0"
    ]

    summary_rows.append({
        "Experiment_Accession": acc,
        "AMR_Hit_Count": len(rows),
        "ARG_Inside_Any_Structure": len(inside),
        "ARG_Inside_Complete": len(complete_inside),
        "ARG_Inside_CALIN": len(calin_inside),
        "ARG_Inside_In0": len(in0_inside),
        "ARG_Boundary_Overlap": len(boundary),
        "ARG_Same_Contig_Outside": len(same_contig),
        "Distinct_ARG_Inside_Any_Structure": len({
            r["Element_symbol"] for r in inside
        }),
        "Integron_Positive": "YES" if acc in integron_positive else "NO",
    })


# ------------------------------------------------------------
# Write outputs
# ------------------------------------------------------------

link_fields = [
    "AMR_Hit_ID",
    "Experiment_Accession",
    "Element_symbol",
    "Element_name",
    "Class",
    "Subclass",
    "Method",
    "AMR_Contig_Raw",
    "Normalized_Contig",
    "AMR_Start",
    "AMR_Stop",
    "Integron_Relation",
    "Structure_Type",
    "Structure_UID",
    "Structure_Start",
    "Structure_End",
    "Distance_to_Structure_bp",
    "Isolate_Integron_Positive",
]

summary_fields = [
    "Experiment_Accession",
    "AMR_Hit_Count",
    "ARG_Inside_Any_Structure",
    "ARG_Inside_Complete",
    "ARG_Inside_CALIN",
    "ARG_Inside_In0",
    "ARG_Boundary_Overlap",
    "ARG_Same_Contig_Outside",
    "Distinct_ARG_Inside_Any_Structure",
    "Integron_Positive",
]

write_tsv(LINK_OUT, linked_rows, link_fields)
write_tsv(SUMMARY_OUT, summary_rows, summary_fields)


# ------------------------------------------------------------
# Audit
# ------------------------------------------------------------

relation_counts = Counter(
    r["Integron_Relation"] for r in linked_rows
)

type_inside_counts = Counter(
    r["Structure_Type"]
    for r in linked_rows
    if r["Integron_Relation"] == "inside_structure"
)

inside_symbols = Counter(
    r["Element_symbol"]
    for r in linked_rows
    if r["Integron_Relation"] == "inside_structure"
)

inside_isolates = {
    r["Experiment_Accession"]
    for r in linked_rows
    if r["Integron_Relation"] == "inside_structure"
}

complete_inside_isolates = {
    r["Experiment_Accession"]
    for r in linked_rows
    if (
        r["Integron_Relation"] == "inside_structure"
        and r["Structure_Type"] == "complete"
    )
}


with AUDIT_OUT.open("w", encoding="utf-8") as f:

    f.write("AMRFINDERPLUS x INTEGRONFINDER LINKAGE AUDIT v1\n")
    f.write("==============================================\n\n")

    f.write(f"AMR source file: {AMR_FILE}\n")
    f.write(f"AMR hit rows input: {len(amr_rows)}\n")
    f.write(f"Integron structures input: {len(structures)}\n")
    f.write(f"Integron-positive isolates: {len(integron_positive)}\n")
    f.write(f"Unparseable AMR contigs: {unparseable_contigs}\n")
    f.write(f"Unparseable AMR coordinates: {unparseable_coords}\n\n")

    f.write("ARG-integron spatial relationship\n")
    f.write("--------------------------------\n")

    for k in [
        "inside_structure",
        "overlaps_structure_boundary",
        "same_contig_outside_structure",
        "no_integron_structure_on_contig",
    ]:
        f.write(f"{k}\t{relation_counts.get(k, 0)}\n")

    f.write("\nInside-structure ARG hits by structure type\n")
    f.write("------------------------------------------\n")

    for k in ["complete", "CALIN", "In0"]:
        f.write(f"{k}\t{type_inside_counts.get(k, 0)}\n")

    f.write(
        f"\nIsolates with >=1 ARG inside any "
        f"IntegronFinder structure: {len(inside_isolates)}\n"
    )

    f.write(
        f"Isolates with >=1 ARG inside a complete integron: "
        f"{len(complete_inside_isolates)}\n"
    )

    f.write(
        f"Distinct ARG symbols inside any structure: "
        f"{len(inside_symbols)}\n"
    )

    f.write("\nTop ARG symbols inside structures\n")
    f.write("---------------------------------\n")

    for gene, n in inside_symbols.most_common(25):
        f.write(f"{gene}\t{n}\n")

    f.write("\nInterpretation\n")
    f.write("--------------\n")
    f.write(
        "inside_structure = AMRFinderPlus interval is fully contained "
        "within the IntegronFinder structure coordinates.\n"
    )
    f.write(
        "overlaps_structure_boundary = partial coordinate overlap only.\n"
    )
    f.write(
        "same_contig_outside_structure = ARG and IntegronFinder structure "
        "share a contig but their coordinates do not overlap.\n"
    )
    f.write(
        "CALIN and In0 are retained as separate IntegronFinder categories "
        "and must not automatically be interpreted as complete integrons.\n"
    )


print()
print("DONE")
print("Linkage :", LINK_OUT)
print("Summary :", SUMMARY_OUT)
print("Audit   :", AUDIT_OUT)
