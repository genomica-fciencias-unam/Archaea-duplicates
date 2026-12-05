#!/bin/bash
#$ -cwd
#$ -j y
#$ -N tnp_bac_uncap
#$ -pe smp 4
#$ -l h_vmem=16G
#$ -S /bin/bash

set -euo pipefail

ARCHAEA_DATA_DIR="${ARCHAEA_DATA_DIR:-data}"
ISRA_BASE="$ARCHAEA_DATA_DIR"
WORK_DIR="${WORK_DIR:-results}/tnp_crossdomain"
EGGNOG_DB="${EGGNOG_DMND:-eggnog_db/eggnog_proteins.dmnd}"
QUERY_TNP="${ISRA_BASE}/MMseqs_Analysis/resultados/Tnps/base_datos_tnp.faa"

mkdir -p "$WORK_DIR"
OUT_TSV="${WORK_DIR}/tnp2086_vs_eggnog5090_uncapped.tsv"

echo "[$(date)] Running UNCAPPED DIAMOND (--max-target-seqs 0) of 2,086 Tnp families vs eggNOG v5 (5,090 species reps) on $(hostname)"
diamond blastp \
    --query "$QUERY_TNP" \
    --db "$EGGNOG_DB" \
    --out "$OUT_TSV" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp \
    --id 40 \
    --evalue 1e-10 \
    --query-cover 70 \
    --subject-cover 70 \
    --max-target-seqs 0 \
    --threads 4 \
    --block-size 2.0 \
    --index-chunks 2 \
    --quiet

echo "[$(date)] Done uncapped Tnp cross-domain search: $(wc -l < "$OUT_TSV") total hits"
