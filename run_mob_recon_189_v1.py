#!/usr/bin/env python3
"""
Batch MOB-recon runner for the final 189-isolate E. coli cohort.

Input manifest:
  ~/THESIS_WGS/22_virulencefinder_189/assembly_manifest_189_v2.tsv

Expected manifest columns:
  - an accession-like column (Experiment_Accession preferred)
  - an assembly-path-like column containing the selected FASTA path

Outputs:
  ~/THESIS_WGS/24_mobilome_189/mob_recon/
      <ACCESSION>/
          contig_report.txt
          mobtyper_results.txt
          chromosome.fasta
          plasmid_*.fasta   (when reconstructed)
          mge.report.txt    (when produced)
  ~/THESIS_WGS/24_mobilome_189/logs/
  ~/THESIS_WGS/24_mobilome_189/mob_recon_status_189.tsv
  ~/THESIS_WGS/24_mobilome_189/mob_recon_run_metadata.txt

Features:
  - resume-safe
  - supports .fna.gz / .fa.gz / .fasta.gz by temporary decompression
  - parallel across isolates
  - per-isolate logs
  - cleans temporary FASTA
  - uses only the Python standard library
"""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile
import time
import traceback

ROOT = Path.home() / "THESIS_WGS"
DEFAULT_MANIFEST = (
    ROOT / "22_virulencefinder_189" / "assembly_manifest_189_v2.tsv"
)
BASE_OUT = ROOT / "24_mobilome_189"
RESULTS_DIR = BASE_OUT / "mob_recon"
LOG_DIR = BASE_OUT / "logs"
TMP_DIR = BASE_OUT / "tmp"
STATUS_FILE = BASE_OUT / "mob_recon_status_189.tsv"
META_FILE = BASE_OUT / "mob_recon_run_metadata.txt"

ACCESSION_CANDIDATES = [
    "Experiment_Accession",
    "Experiment accession",
    "experiment_accession",
    "Accession",
    "accession",
    "sample",
    "Sample",
]

PATH_CANDIDATES = [
    "selected_path",
    "selected_assembly_path",
    "assembly_path",
    "Assembly_Path",
    "fasta_path",
    "FASTA_Path",
    "path",
    "Path",
]

STATUS_FIELDS = [
    "Experiment_Accession",
    "status",
    "elapsed_seconds",
    "assembly_path",
    "output_dir",
    "log_file",
    "message",
]


def parse_args():
    p = argparse.ArgumentParser(
        description="Run MOB-recon on the final 189 E. coli assemblies."
    )
    p.add_argument(
        "--manifest",
        default=str(DEFAULT_MANIFEST),
        help="Assembly manifest TSV."
    )
    p.add_argument(
        "--workers",
        type=int,
        default=2,
        help="Number of isolates processed concurrently (default: 2)."
    )
    p.add_argument(
        "--threads-per-sample",
        type=int,
        default=2,
        help="Threads passed to each mob_recon process (default: 2)."
    )
    p.add_argument(
        "--mob-recon",
        default="mob_recon",
        help="mob_recon executable (default: mob_recon)."
    )
    p.add_argument(
        "--force-rerun",
        action="store_true",
        help="Re-run even isolates with apparently complete output."
    )
    return p.parse_args()


def resolve_column(fieldnames, candidates):
    for c in candidates:
        if c in fieldnames:
            return c
    lower = {str(c).lower(): c for c in fieldnames}
    for c in candidates:
        if c.lower() in lower:
            return lower[c.lower()]
    return None


def resolve_path_column(fieldnames, rows):
    col = resolve_column(fieldnames, PATH_CANDIDATES)
    if col:
        return col

    # Fallback: choose a column whose values commonly look like FASTA paths.
    best = None
    best_score = -1
    for colname in fieldnames:
        score = 0
        for row in rows[:25]:
            v = str(row.get(colname, "")).strip().lower()
            if any(
                v.endswith(ext)
                for ext in (
                    ".fna", ".fa", ".fasta",
                    ".fna.gz", ".fa.gz", ".fasta.gz"
                )
            ):
                score += 1
        if score > best_score:
            best = colname
            best_score = score

    if best_score <= 0:
        return None
    return best


def load_manifest(path):
    path = Path(path).expanduser()
    if not path.exists():
        raise FileNotFoundError(f"Manifest not found: {path}")

    with path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        rows = list(reader)
        fields = reader.fieldnames or []

    acc_col = resolve_column(fields, ACCESSION_CANDIDATES)
    path_col = resolve_path_column(fields, rows)

    if not acc_col:
        raise RuntimeError(
            "Could not identify accession column. "
            f"Columns found: {fields}"
        )
    if not path_col:
        raise RuntimeError(
            "Could not identify assembly-path column. "
            f"Columns found: {fields}"
        )

    jobs = []
    seen = set()

    for row in rows:
        acc = str(row.get(acc_col, "")).strip()
        asm = str(row.get(path_col, "")).strip()

        if not acc or not asm:
            continue
        if acc in seen:
            raise RuntimeError(f"Duplicate accession in manifest: {acc}")

        seen.add(acc)
        jobs.append(
            {
                "Experiment_Accession": acc,
                "assembly_path": str(Path(asm).expanduser()),
            }
        )

    return jobs, acc_col, path_col


def output_complete(sample_out):
    """Conservative completion check."""
    required = [
        sample_out / "contig_report.txt",
        sample_out / "mobtyper_results.txt",
    ]
    return all(p.exists() and p.stat().st_size > 0 for p in required)


def prepare_fasta(src, accession, work_dir):
    """
    Return (input_fasta, cleanup_needed).
    Compressed assemblies are decompressed into per-sample temp space.
    Plain FASTA files are used directly.
    """
    src = Path(src)
    if not src.exists():
        raise FileNotFoundError(f"Assembly not found: {src}")

    low = src.name.lower()
    if low.endswith(".gz"):
        work_dir.mkdir(parents=True, exist_ok=True)
        dst = work_dir / f"{accession}.fna"

        with gzip.open(src, "rb") as fin, dst.open("wb") as fout:
            shutil.copyfileobj(fin, fout)

        if dst.stat().st_size == 0:
            raise RuntimeError(f"Decompressed FASTA is empty: {src}")

        return dst, True

    return src, False


def run_one(job, mob_recon, threads_per_sample, force_rerun):
    acc = job["Experiment_Accession"]
    assembly = Path(job["assembly_path"])

    sample_out = RESULTS_DIR / acc
    log_file = LOG_DIR / f"{acc}.mob_recon.log"
    sample_tmp = TMP_DIR / acc

    start = time.time()

    base_record = {
        "Experiment_Accession": acc,
        "assembly_path": str(assembly),
        "output_dir": str(sample_out),
        "log_file": str(log_file),
    }

    if output_complete(sample_out) and not force_rerun:
        return {
            **base_record,
            "status": "SKIPPED_COMPLETE",
            "elapsed_seconds": round(time.time() - start, 2),
            "message": "Existing complete MOB-recon output detected.",
        }

    if not assembly.exists():
        return {
            **base_record,
            "status": "FAILED",
            "elapsed_seconds": round(time.time() - start, 2),
            "message": f"Assembly missing: {assembly}",
        }

    # Remove incomplete output before retrying.
    if sample_out.exists():
        shutil.rmtree(sample_out)

    if sample_tmp.exists():
        shutil.rmtree(sample_tmp)

    LOG_DIR.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    cleanup_needed = False
    fasta = None

    try:
        fasta, cleanup_needed = prepare_fasta(
            assembly,
            acc,
            sample_tmp,
        )

        cmd = [
            mob_recon,
            "--infile", str(fasta),
            "--outdir", str(sample_out),
            "--num_threads", str(threads_per_sample),
            "--sample_id", acc,
        ]

        with log_file.open("w", encoding="utf-8") as log:
            log.write("COMMAND:\n")
            log.write(" ".join(cmd) + "\n\n")
            log.flush()

            proc = subprocess.run(
                cmd,
                stdout=log,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )

        elapsed = round(time.time() - start, 2)

        if proc.returncode != 0:
            return {
                **base_record,
                "status": "FAILED",
                "elapsed_seconds": elapsed,
                "message": f"mob_recon exited with code {proc.returncode}",
            }

        if not output_complete(sample_out):
            return {
                **base_record,
                "status": "FAILED_INCOMPLETE_OUTPUT",
                "elapsed_seconds": elapsed,
                "message": (
                    "mob_recon returned 0 but expected "
                    "contig_report.txt and/or mobtyper_results.txt "
                    "were absent/empty."
                ),
            }

        plasmids = list(sample_out.glob("plasmid_*.fasta"))

        return {
            **base_record,
            "status": "SUCCESS",
            "elapsed_seconds": elapsed,
            "message": f"Complete; reconstructed plasmid FASTA files: {len(plasmids)}",
        }

    except Exception as e:
        with log_file.open("a", encoding="utf-8") as log:
            log.write("\nPYTHON RUNNER EXCEPTION:\n")
            traceback.print_exc(file=log)

        return {
            **base_record,
            "status": "FAILED",
            "elapsed_seconds": round(time.time() - start, 2),
            "message": f"{type(e).__name__}: {e}",
        }

    finally:
        # Clean only our decompressed/temp workspace.
        if sample_tmp.exists():
            shutil.rmtree(sample_tmp, ignore_errors=True)


def write_status(records):
    tmp = STATUS_FILE.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=STATUS_FIELDS,
            delimiter="\t",
            extrasaction="ignore",
        )
        w.writeheader()
        for r in sorted(
            records,
            key=lambda x: x["Experiment_Accession"]
        ):
            w.writerow(r)

    tmp.replace(STATUS_FILE)


def get_version(exe):
    for args in ([exe, "--version"], [exe, "-V"]):
        try:
            p = subprocess.run(
                args,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                timeout=20,
            )
            if p.stdout.strip():
                return p.stdout.strip().splitlines()[0]
        except Exception:
            pass
    return "unknown"


def main():
    args = parse_args()

    if args.workers < 1:
        raise SystemExit("--workers must be >=1")
    if args.threads_per_sample < 1:
        raise SystemExit("--threads-per-sample must be >=1")

    exe = shutil.which(args.mob_recon)
    if exe is None:
        raise SystemExit(
            "ERROR: mob_recon is not available in PATH.\n"
            "Activate the MOB-suite environment first."
        )

    jobs, acc_col, path_col = load_manifest(args.manifest)

    BASE_OUT.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    LOG_DIR.mkdir(parents=True, exist_ok=True)
    TMP_DIR.mkdir(parents=True, exist_ok=True)

    version = get_version(args.mob_recon)

    with META_FILE.open("w", encoding="utf-8") as f:
        f.write("MOB-recon batch run metadata\n")
        f.write("============================\n\n")
        f.write(f"Timestamp: {datetime.now().isoformat()}\n")
        f.write(f"Manifest: {Path(args.manifest).expanduser()}\n")
        f.write(f"Manifest accession column: {acc_col}\n")
        f.write(f"Manifest assembly column: {path_col}\n")
        f.write(f"Jobs loaded: {len(jobs)}\n")
        f.write(f"Workers: {args.workers}\n")
        f.write(f"Threads per sample: {args.threads_per_sample}\n")
        f.write(f"MOB-recon executable: {exe}\n")
        f.write(f"MOB-recon version: {version}\n")
        f.write(f"Force rerun: {args.force_rerun}\n")

    if len(jobs) != 189:
        print(
            f"WARNING: manifest contains {len(jobs)} jobs, expected 189.",
            file=sys.stderr,
        )

    print(f"MOB-recon executable : {exe}")
    print(f"MOB-recon version    : {version}")
    print(f"Jobs                 : {len(jobs)}")
    print(f"Workers              : {args.workers}")
    print(f"Threads/sample       : {args.threads_per_sample}")
    print(f"Results              : {RESULTS_DIR}")
    print()

    records = []

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {
            pool.submit(
                run_one,
                job,
                args.mob_recon,
                args.threads_per_sample,
                args.force_rerun,
            ): job["Experiment_Accession"]
            for job in jobs
        }

        done = 0

        for fut in as_completed(futures):
            acc = futures[fut]

            try:
                rec = fut.result()
            except Exception as e:
                rec = {
                    "Experiment_Accession": acc,
                    "status": "FAILED_RUNNER",
                    "elapsed_seconds": "",
                    "assembly_path": "",
                    "output_dir": str(RESULTS_DIR / acc),
                    "log_file": str(LOG_DIR / f"{acc}.mob_recon.log"),
                    "message": f"{type(e).__name__}: {e}",
                }

            records.append(rec)
            done += 1

            write_status(records)

            print(
                f"[{done:3d}/{len(jobs)}] "
                f"{acc}: {rec['status']} "
                f"({rec['elapsed_seconds']} s)"
            )

    # Final ordered status.
    write_status(records)

    counts = Counter(r["status"] for r in records)

    print("\nFINAL STATUS")
    print("============")
    for k in sorted(counts):
        print(f"{k}: {counts[k]}")

    print(f"\nStatus table: {STATUS_FILE}")
    print(f"Run metadata: {META_FILE}")

    bad = [
        r for r in records
        if r["status"] not in {"SUCCESS", "SKIPPED_COMPLETE"}
    ]

    if bad:
        print(
            f"\nWARNING: {len(bad)} isolate(s) were not successful. "
            "Inspect their logs and re-run the same command; successful "
            "isolates will be skipped automatically."
        )
        sys.exit(2)


if __name__ == "__main__":
    from collections import Counter
    main()
