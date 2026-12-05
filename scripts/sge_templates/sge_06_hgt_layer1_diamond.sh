#!/bin/bash
#$ -cwd
#$ -j y
#$ -N hgt_l1_dmd
#$ -pe smp 2
#$ -l h_vmem=14G
#$ -S /bin/bash
#$ -t 1-16

set -euo pipefail

WORK_DIR="${WORK_DIR:-results}/hgt_layer1"
DB="${EGGNOG_DMND:-eggnog_db/eggnog_proteins.dmnd}"

IDX=$(printf "%02d" "${SGE_TASK_ID}")
INPUT_FILE="${WORK_DIR}/l1_chunk_${IDX}.faa"
OUT_TSV="${WORK_DIR}/l1_chunk_${IDX}_hits.tsv"

if [[ -s "$OUT_TSV" ]]; then
    echo "Already completed: $OUT_TSV"
    exit 0
fi

echo "[$(date)] Running DIAMOND Layer 1 chunk ${IDX} on $(hostname)"
diamond blastp \
    --query "$INPUT_FILE" \
    --db "$DB" \
    --out "$OUT_TSV" \
    --outfmt 6 qseqid sseqid pident length qcovhsp scovhsp evalue bitscore \
    --evalue 1e-5 \
    --max-target-seqs 50 \
    --threads 2 \
    --block-size 1.0 \
    --index-chunks 4 \
    --quiet

echo "[$(date)] Done Layer 1 chunk ${IDX}: $(wc -l < "$OUT_TSV") hits"
