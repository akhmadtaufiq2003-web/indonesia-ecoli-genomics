# THESIS_WGS-scripts

Version-controlled analysis scripts for a thesis whole-genome sequencing (WGS) workflow on a curated collection of **189 *Escherichia coli* isolates**.

This repository contains the executable scripts used to prepare batches, run WGS analyses, audit intermediate outputs, consolidate results, perform downstream statistical analyses, and generate thesis figures. Large sequencing data, databases, workflow outputs, logs, and credentials are intentionally excluded.

## Project layout

The scripts are designed to run within the main project directory:

```text
~/THESIS_WGS/
├── 00_scripts/          # this Git repository
├── 00_metadata/         # cohort and annotation metadata
├── 00_databases/        # local reference databases
├── ...                  # numbered analysis/output directories
└── ...
```

Most scripts use `~/THESIS_WGS` as the project root and expect the corresponding metadata or upstream analysis outputs to exist at fixed paths.

## Main workflow components

The repository includes scripts for batch preparation and cloud execution, Bactopia-based processing, assembly and QC verification, CheckM2, AMR characterization, MLST and lineage summaries, virulence profiling, MOB-suite/MOB-recon analyses, IntegronFinder, AMR-mobilome linkage, pangenome/accessory-genome analyses, statistical analyses, sensitivity analyses, and thesis figure generation.

## Example batch execution

```bash
cd ~/THESIS_WGS/00_scripts
./run_batch_cloud.sh <BATCH_DIRECTORY>
```

The cloud runner uses Bactopia/Nextflow, verifies required assembly and AMRFinderPlus outputs, and performs CheckM2 quality assessment.

## Environment

Core tools represented in the workflow include Python 3, R, Bash, Nextflow, Bactopia 4.1.0, CheckM2, AMRFinderPlus, IntegronFinder, and MOB-suite/MOB-recon. Additional scripts may require other tools used elsewhere in the thesis workflow.

## Versioning convention

Several scripts retain explicit suffixes such as `_v1`, `_v2`, or `_fixed`. These names preserve the chronological development and audit trail of the analysis. Do not assume that the numerically highest file is automatically appropriate for every analysis without checking its purpose and inputs.

## Reproducibility notes

Many scripts contain project-specific paths relative to `Path.home() / "THESIS_WGS"`. This repository should therefore be treated primarily as the computational record of the thesis workflow rather than a general-purpose software package.

Before rerunning an analysis, inspect the script header, expected inputs, output directory, software environment, and cohort definition.

## Git workflow on the Google Cloud VM

```bash
cd ~/THESIS_WGS/00_scripts
git status
git diff
git add .
git commit -m "Describe the analysis change"
git push
```

Inspect `git status` and the diff before each commit to avoid accidentally tracking generated data or sensitive files.

## Repository status

Private research repository for thesis development and computational provenance.
