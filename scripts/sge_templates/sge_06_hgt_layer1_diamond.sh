#!/bin/bash
#$ -cwd
#$ -j y
#$ -N hgt_l1_dmd
#$ -pe smp 2
#$ -l h_vmem=14G
#$ -S /bin/bash
#$ -t 1-16

# ==============================================================================
# sge_06_hgt_layer1_diamond.sh — Búsqueda DIAMOND Capa 1 de HGT contra eggNOG v5
# ==============================================================================
# Clase / Cómputo HPC (Ruta B — Capa 1 de xenología):
#   Este arreglo SGE de 16 tareas alinea las ~75,246 proteínas seleccionadas por
#   el script 04 (todas las multicopia + 50 controles de copia única por especie
#   en el panel balanceado de ~200 especies de Option 3) contra los 21.8 millones
#   de proteínas de eggNOG v5 (`eggnog_proteins.dmnd`).
#
# Criterios y parámetros de DIAMOND:
#   - `--evalue 1e-5`: umbral estándar de homología significativa.
#   - `--max-target-seqs 50`: retenemos los 50 mejores hits por proteína para que,
#     después de excluir el propio género y la propia familia arqueal en el
#     script 09, todavía nos queden hits tanto del ingroup arqueal lejano como
#     de outgroups (Bacteria/Eukaryota/otros filos) para calcular `h_U` y `AI`.
#   - `--outfmt 6 qseqid sseqid pident length qcovhsp scovhsp evalue bitscore`:
#     guardamos explícitamente `qcovhsp` porque el script 09 filtra `qcov >= 50%`.
#   - `--block-size 1.0 --index-chunks 4`: mantiene el consumo de RAM por debajo
#     de 14 GB por nodo SGE.
#
# Archivos de entrada (generados por `04_prep_eggnog_and_layer2.py`):
#   - `${WORK_DIR}/hgt_layer1/l1_chunk_{01..16}.faa`
#   - `${EGGNOG_DMND}` (`eggnog_proteins.dmnd` de eggNOG v5).
#
# Archivos de salida (consumidos por `09_analyze_hgt_layer1.py`):
#   - `${WORK_DIR}/hgt_layer1/l1_chunk_{01..16}_hits.tsv`
#
# Uso en clúster SGE:
#   qsub -v WORK_DIR=results,EGGNOG_DMND=eggnog_db/eggnog_proteins.dmnd scripts/sge_templates/sge_06_hgt_layer1_diamond.sh
# ==============================================================================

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

TMP_OUT=$(mktemp "${OUT_TSV}.XXXXXX")
trap 'rm -f -- "$TMP_OUT"' EXIT

echo "[$(date)] Running DIAMOND Layer 1 chunk ${IDX} on $(hostname)"
diamond blastp \
    --query "$INPUT_FILE" \
    --db "$DB" \
    --out "$TMP_OUT" \
    --outfmt 6 qseqid sseqid pident length qcovhsp scovhsp evalue bitscore \
    --evalue 1e-5 \
    --max-target-seqs 50 \
    --threads 2 \
    --block-size 1.0 \
    --index-chunks 4 \
    --quiet

mv -f -- "$TMP_OUT" "$OUT_TSV"
echo "[$(date)] Done Layer 1 chunk ${IDX}: $(wc -l < "$OUT_TSV") hits"
