#!/usr/bin/env python3
from pathlib import Path
import argparse, csv, gzip, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = Path.home() / "THESIS_WGS"
MANIFEST = ROOT / "22_virulencefinder_189" / "assembly_manifest_189_v2.tsv"
VF_SCRIPT = ROOT / "tools" / "virulencefinder" / "virulencefinder.py"
VF_DB = ROOT / "tools" / "virulencefinder_db"
OUTROOT = ROOT / "22_virulencefinder_189" / "batch_results"
LOGDIR = ROOT / "22_virulencefinder_189" / "logs"
TMPROOT = ROOT / "22_virulencefinder_189" / "tmp_inputs"
SUMMARY = ROOT / "22_virulencefinder_189" / "virulencefinder_batch_status_189.tsv"
RUNINFO = ROOT / "22_virulencefinder_189" / "virulencefinder_run_info.txt"

DB_NAME = "virulence_ecoli"
MIN_COV = "0.6"
MIN_ID = "0.9"

def read_manifest():
    with MANIFEST.open("r", encoding="utf-8", errors="replace") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != 189:
        raise SystemExit(f"ERROR: manifest has {len(rows)} rows; expected 189")
    return rows

def decompress(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    if str(src).lower().endswith(".gz"):
        with gzip.open(src, "rb") as fin, dst.open("wb") as fout:
            shutil.copyfileobj(fin, fout, length=1024*1024)
    else:
        shutil.copy2(src, dst)

def output_ok(outdir):
    tsv = outdir / "results_tab.tsv"
    js = outdir / "data.json"
    return tsv.exists() and tsv.stat().st_size > 0 and js.exists() and js.stat().st_size > 0

def run_one(row, force=False):
    acc = row["Experiment_Accession"].strip()
    src = Path(row["Assembly_FASTA"].strip())
    outdir = OUTROOT / acc
    logfile = LOGDIR / f"{acc}.log"
    tmpdir = TMPROOT / acc
    plain = tmpdir / f"{acc}.fna"
    start = time.time()

    if not src.exists():
        return {"Experiment_Accession": acc, "Status": "MISSING_INPUT", "Return_Code": "",
                "Runtime_sec": "0", "Results_Tab": "", "Log": str(logfile)}

    if output_ok(outdir) and not force:
        return {"Experiment_Accession": acc, "Status": "SKIPPED_EXISTING", "Return_Code": "0",
                "Runtime_sec": "0", "Results_Tab": str(outdir/"results_tab.tsv"), "Log": str(logfile)}

    if force and outdir.exists():
        shutil.rmtree(outdir, ignore_errors=True)
    outdir.mkdir(parents=True, exist_ok=True)
    tmpdir.mkdir(parents=True, exist_ok=True)
    logfile.parent.mkdir(parents=True, exist_ok=True)

    try:
        decompress(src, plain)
        with plain.open("rt", encoding="utf-8", errors="replace") as f:
            first = f.readline()
        if not first.startswith(">"):
            raise RuntimeError("decompressed input does not start with '>'")

        cmd = [sys.executable, str(VF_SCRIPT),
               "-i", str(plain),
               "-o", str(outdir),
               "-p", str(VF_DB),
               "-d", DB_NAME,
               "-l", MIN_COV,
               "-t", MIN_ID,
               "-x"]

        with logfile.open("w", encoding="utf-8") as log:
            log.write("COMMAND:\n" + " ".join(cmd) + "\n\n")
            proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, text=True)

        status = "SUCCESS" if proc.returncode == 0 and output_ok(outdir) else "FAILED"
        return {"Experiment_Accession": acc, "Status": status, "Return_Code": str(proc.returncode),
                "Runtime_sec": f"{time.time()-start:.1f}",
                "Results_Tab": str(outdir/"results_tab.tsv") if (outdir/"results_tab.tsv").exists() else "",
                "Log": str(logfile)}
    except Exception as e:
        with logfile.open("a", encoding="utf-8") as log:
            log.write(f"\nPYTHON_WRAPPER_ERROR: {type(e).__name__}: {e}\n")
        return {"Experiment_Accession": acc, "Status": "FAILED_WRAPPER", "Return_Code": "",
                "Runtime_sec": f"{time.time()-start:.1f}", "Results_Tab": "", "Log": str(logfile)}
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

def write_summary(rows):
    fields = ["Experiment_Accession","Status","Return_Code","Runtime_sec","Results_Tab","Log"]
    with SUMMARY.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(sorted(rows, key=lambda x: x["Experiment_Accession"]))

def safe_cmd(cmd):
    try:
        return subprocess.check_output(cmd, text=True, stderr=subprocess.STDOUT).strip()
    except Exception as e:
        return f"[unavailable: {e}]"

def write_run_info(workers):
    db_version = ""
    v = VF_DB / "VERSION"
    if v.exists():
        db_version = v.read_text(encoding="utf-8", errors="replace").strip()
    txt = f"""VIRULENCEFINDER BATCH RUN INFO
============================================================
Python executable: {sys.executable}
Python version: {sys.version.split()[0]}
VirulenceFinder script: {VF_SCRIPT}
VirulenceFinder git commit: {safe_cmd(["git","-C",str(VF_SCRIPT.parent),"rev-parse","HEAD"])}
Database path: {VF_DB}
Database VERSION: {db_version}
Database git commit: {safe_cmd(["git","-C",str(VF_DB),"rev-parse","HEAD"])}
Database selected: {DB_NAME}
Minimum coverage: {MIN_COV}
Minimum identity: {MIN_ID}
Extended output: yes
Parallel workers: {workers}
Manifest: {MANIFEST}
"""
    RUNINFO.write_text(txt, encoding="utf-8")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    for p in [OUTROOT, LOGDIR, TMPROOT]:
        p.mkdir(parents=True, exist_ok=True)

    if not VF_SCRIPT.exists():
        raise SystemExit(f"ERROR: VirulenceFinder script not found: {VF_SCRIPT}")
    if not (VF_DB/"config").exists():
        raise SystemExit(f"ERROR: VirulenceFinder database not found: {VF_DB}")

    rows = read_manifest()
    write_run_info(args.workers)
    results = []

    print(f"Starting VirulenceFinder for {len(rows)} isolates with {args.workers} workers...")
    print(f"Python: {sys.executable}")
    print(f"Output: {OUTROOT}\n")

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(run_one, r, args.force): r["Experiment_Accession"] for r in rows}
        done = 0
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            done += 1
            print(f"[{done:3d}/189] {res['Experiment_Accession']}: {res['Status']} ({res['Runtime_sec']} s)")
            write_summary(results)

    write_summary(results)
    counts = {}
    for r in results:
        counts[r["Status"]] = counts.get(r["Status"], 0) + 1

    print("\nDONE")
    for k in sorted(counts):
        print(f"{k}: {counts[k]}")
    print(f"\nStatus table: {SUMMARY}")
    print(f"Run info    : {RUNINFO}")

if __name__ == "__main__":
    main()
