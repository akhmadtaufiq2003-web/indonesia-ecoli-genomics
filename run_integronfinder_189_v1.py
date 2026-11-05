#!/usr/bin/env python3
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv, gzip, shutil, subprocess, time, traceback

ROOT = Path.home() / "THESIS_WGS"
MANIFEST = ROOT / "22_virulencefinder_189" / "assembly_manifest_189_v2.tsv"
OUTROOT = ROOT / "25_integronfinder_189" / "batch_v1"
LOGDIR = OUTROOT / "logs"
TMPDIR = OUTROOT / "temp"
STATUS_TSV = OUTROOT / "integronfinder_status_189_v1.tsv"
AUDIT_TXT = OUTROOT / "INTEGRONFINDER_BATCH_AUDIT_v1.txt"

INTEGRON_FINDER = shutil.which("integron_finder")
MAX_WORKERS = 2
CPU_PER_JOB = 4

OUTROOT.mkdir(parents=True, exist_ok=True)
LOGDIR.mkdir(parents=True, exist_ok=True)
TMPDIR.mkdir(parents=True, exist_ok=True)

if INTEGRON_FINDER is None:
    raise SystemExit("integron_finder not found in PATH. Run: conda activate integronfinder")

def read_manifest():
    with MANIFEST.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        rows = list(r)

    required = {"Experiment_Accession", "Assembly_FASTA"}
    if not required.issubset(r.fieldnames or []):
        raise SystemExit(f"Manifest missing required columns: {sorted(required)}")

    selected = []
    for row in rows:
        status = row.get("Selection_Status", "").strip()
        if status and status.upper() != "SELECTED":
            continue

        acc = row["Experiment_Accession"].strip()
        fasta = row["Assembly_FASTA"].strip()

        if acc and fasta:
            selected.append((acc, Path(fasta).expanduser()))

    return selected

def expected_paths(acc):
    sample_root = OUTROOT / acc
    result_dir = sample_root / f"Results_Integron_Finder_{acc}"
    summary = result_dir / f"{acc}.summary"
    integrons = result_dir / f"{acc}.integrons"
    return sample_root, result_dir, summary, integrons

def is_complete(acc):
    _, _, summary, integrons = expected_paths(acc)
    return (
        summary.exists() and summary.stat().st_size > 0 and
        integrons.exists() and integrons.stat().st_size > 0
    )

def prepare_fasta(acc, source):
    if not source.exists():
        raise FileNotFoundError(f"Assembly not found: {source}")

    tmp = TMPDIR / f"{acc}.fna"

    if source.suffix == ".gz":
        with gzip.open(source, "rb") as src, tmp.open("wb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        shutil.copy2(source, tmp)

    if tmp.stat().st_size == 0:
        raise RuntimeError(f"Temporary FASTA is empty: {tmp}")

    return tmp

def run_one(acc, source):
    start = time.time()
    sample_root, result_dir, summary, integrons = expected_paths(acc)
    log_path = LOGDIR / f"{acc}.runner.log"

    if is_complete(acc):
        return {
            "Experiment_Accession": acc,
            "Assembly_FASTA": str(source),
            "Status": "SKIPPED_COMPLETE",
            "Return_Code": 0,
            "Runtime_seconds": 0,
            "Summary_File": str(summary),
            "Integrons_File": str(integrons),
            "Runner_Log": str(log_path),
            "Message": "Existing complete output detected",
        }

    sample_root.mkdir(parents=True, exist_ok=True)
    tmp = None

    try:
        tmp = prepare_fasta(acc, source)

        cmd = [
            INTEGRON_FINDER,
            "--local-max",
            "--cpu", str(CPU_PER_JOB),
            "--gbk",
            "--outdir", str(sample_root),
            str(tmp),
        ]

        with log_path.open("w", encoding="utf-8") as log:
            log.write("COMMAND:\n" + " ".join(cmd) + "\n\n")
            log.flush()

            proc = subprocess.run(
                cmd,
                stdout=log,
                stderr=subprocess.STDOUT,
                text=True,
                check=False,
            )

        runtime = round(time.time() - start, 2)
        ok = is_complete(acc)

        status = "COMPLETE" if proc.returncode == 0 and ok else "FAILED"
        msg = "OK" if status == "COMPLETE" else (
            f"return code={proc.returncode}; expected outputs present={ok}"
        )

        return {
            "Experiment_Accession": acc,
            "Assembly_FASTA": str(source),
            "Status": status,
            "Return_Code": proc.returncode,
            "Runtime_seconds": runtime,
            "Summary_File": str(summary),
            "Integrons_File": str(integrons),
            "Runner_Log": str(log_path),
            "Message": msg,
        }

    except Exception as e:
        runtime = round(time.time() - start, 2)

        with log_path.open("a", encoding="utf-8") as log:
            log.write("\nRUNNER EXCEPTION:\n")
            log.write(traceback.format_exc())

        return {
            "Experiment_Accession": acc,
            "Assembly_FASTA": str(source),
            "Status": "FAILED",
            "Return_Code": "",
            "Runtime_seconds": runtime,
            "Summary_File": str(summary),
            "Integrons_File": str(integrons),
            "Runner_Log": str(log_path),
            "Message": repr(e),
        }

    finally:
        if tmp is not None and tmp.exists():
            try:
                tmp.unlink()
            except Exception:
                pass

def write_status(rows):
    fields = [
        "Experiment_Accession",
        "Assembly_FASTA",
        "Status",
        "Return_Code",
        "Runtime_seconds",
        "Summary_File",
        "Integrons_File",
        "Runner_Log",
        "Message",
    ]

    with STATUS_TSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda r: r["Experiment_Accession"]))

def main():
    samples = read_manifest()

    print(f"IntegronFinder: {INTEGRON_FINDER}")
    print(f"Selected assemblies: {len(samples)}")
    print(f"Concurrency: {MAX_WORKERS} isolate(s) x {CPU_PER_JOB} CPU")
    print(f"Output: {OUTROOT}")
    print()

    results = []

    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futures = {
            ex.submit(run_one, acc, fasta): acc
            for acc, fasta in samples
        }

        for i, fut in enumerate(as_completed(futures), 1):
            row = fut.result()
            results.append(row)

            print(
                f"[{i:03d}/{len(samples):03d}] "
                f"{row['Experiment_Accession']}: "
                f"{row['Status']} ({row['Runtime_seconds']} s)",
                flush=True
            )

            write_status(results)

    write_status(results)

    counts = {}
    for r in results:
        counts[r["Status"]] = counts.get(r["Status"], 0) + 1

    completed = sum(1 for acc, _ in samples if is_complete(acc))
    failed = [r for r in results if r["Status"] == "FAILED"]

    with AUDIT_TXT.open("w", encoding="utf-8") as f:
        f.write("INTEGRONFINDER BATCH AUDIT v1\n")
        f.write("=============================\n\n")
        f.write(f"Selected assemblies: {len(samples)}\n")
        f.write(f"IntegronFinder: {INTEGRON_FINDER}\n")
        f.write(f"Concurrency: {MAX_WORKERS} x {CPU_PER_JOB} CPU\n\n")

        f.write("Run status counts\n")
        f.write("-----------------\n")
        for k in sorted(counts):
            f.write(f"{k}\t{counts[k]}\n")

        f.write("\nCompletion audit\n")
        f.write("----------------\n")
        f.write(f"Non-empty .summary + .integrons: {completed}/{len(samples)}\n")
        f.write(f"Failed this invocation: {len(failed)}\n")

        if failed:
            f.write("\nFailures\n")
            f.write("--------\n")
            for r in failed:
                f.write(
                    f"{r['Experiment_Accession']}\t"
                    f"{r['Message']}\t"
                    f"{r['Runner_Log']}\n"
                )

    print()
    print("DONE")
    print("Status:", STATUS_TSV)
    print("Audit :", AUDIT_TXT)

if __name__ == "__main__":
    main()
