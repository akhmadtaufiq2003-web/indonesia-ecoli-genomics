#!/usr/bin/env bash
set -Eeuo pipefail

ROOT="$HOME/THESIS_WGS"
PIPELINE="$HOME/miniforge3/envs/bactopia/share/bactopia-4.1.0"
CHECKM2_DB="$ROOT/00_databases/checkm2"

if [[ $# -ne 1 ]]; then
    echo "Usage: bash run_batch.sh BATCH_DIRECTORY"
    exit 1
fi

BATCH_NAME="$1"

if [[ ! "$BATCH_NAME" =~ ^[A-Za-z0-9_-]+$ ]]; then
    echo "ERROR: Invalid batch directory name: $BATCH_NAME"
    exit 1
fi

BATCH="$ROOT/$BATCH_NAME"
ACCESSIONS="$BATCH/accessions.txt"
MAPPING="$BATCH/accession_mapping.tsv"
CONFIG="$BATCH/nextflow.config"

if [[ ! -s "$ACCESSIONS" || ! -s "$MAPPING" ]]; then
    echo "ERROR: Batch input files are missing."
    exit 1
fi

if [[ ! -d "$CHECKM2_DB" ]]; then
    echo "ERROR: CheckM2 database directory not found."
    exit 1
fi

mkdir -p "$BATCH/logs"

cat > "$CONFIG" <<'EOF'
process {
    executor = 'local'
    maxForks = 1
}

executor {
    queueSize = 1
}
EOF

cd "$BATCH"

echo "========================================"
echo "BATCH: $BATCH_NAME"
echo "START: $(date -Is)"
echo "========================================"

echo
echo "=== STAGE 1: BACTOPIA ==="

nextflow run \
    "$PIPELINE/main.nf" \
    -resume \
    -c "$CONFIG" \
    -w "$BATCH/work" \
    -profile standard \
    --accessions "$ACCESSIONS" \
    --genome_size 5000000 \
    --max_downloads 1 \
    --max_cpus 4 \
    --max_memory '8 GB' \
    --outdir "$BATCH/bactopia" \
    2>&1 | tee "$BATCH/logs/bactopia.log"

echo
echo "=== STAGE 2: VERIFY REQUIRED OUTPUTS ==="

while IFS=$'\t' read -r master_id biosample run accession group; do
    if [[ "$master_id" == "Master_ID" ]]; then
        continue
    fi

    assembly="$BATCH/bactopia/$accession/main/assembler/$accession.tsv"
    fasta="$BATCH/bactopia/$accession/main/assembler/$accession.fna.gz"
    amr="$BATCH/bactopia/$accession/tools/amrfinderplus/$accession.tsv"

    for file in "$assembly" "$fasta" "$amr"; do
        if [[ ! -s "$file" ]]; then
            echo "ERROR: Missing or empty output for $master_id: $file"
            exit 1
        fi
    done

    echo "OK: $master_id ($accession)"
done < "$MAPPING"

echo
echo "=== STAGE 3: CHECKM2 ==="

nextflow run \
    "$PIPELINE/workflows/bactopia-tools/checkm2/main.nf" \
    -resume \
    -c "$CONFIG" \
    -w "$BATCH/work_checkm2" \
    -profile standard \
    --bactopia "$BATCH/bactopia" \
    --checkm2_db "$CHECKM2_DB" \
    --checkm2_lowmem \
    --max_cpus 4 \
    --max_memory '8 GB' \
    --outdir "$BATCH/bactopia" \
    2>&1 | tee "$BATCH/logs/checkm2.log"

echo
echo "=== STAGE 4: VERIFY CHECKM2 OUTPUTS ==="

while IFS=$'\t' read -r master_id biosample run accession group; do
    if [[ "$master_id" == "Master_ID" ]]; then
        continue
    fi

    qc="$BATCH/bactopia/$accession/tools/checkm2/$accession.tsv"

    if [[ ! -s "$qc" ]]; then
        echo "ERROR: Missing or empty CheckM2 output: $qc"
        exit 1
    fi

    echo "OK: $master_id ($accession)"
done < "$MAPPING"

echo
echo "========================================"
echo "BATCH COMPLETED: $BATCH_NAME"
echo "FINISHED: $(date -Is)"
echo "========================================"
