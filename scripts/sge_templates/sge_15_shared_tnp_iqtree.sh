#!/bin/bash
#$ -cwd
#$ -j y
#$ -N tnp_hgt_tree
#$ -pe smp 2
#$ -l h_vmem=10G
#$ -S /bin/bash
#$ -t 1-12

# ==============================================================================
# sge_15_shared_tnp_iqtree.sh — 12 árboles ML (Archaea+Bacteria) de Tnp compartidas
# ==============================================================================
# Clase / Cómputo HPC (Ruta C — Prueba filogenética de HGT inter-dominio):
#   Este arreglo SGE (`-t 1-12`, una tarea por cada una de las Top 12 familias
#   de transposasas compartidas entre Archaea y Bacteria) alinea y reconstruye
#   el árbol ML de cada familia combinada (<= 60 Archaea + <= 60 Bacteria) que
#   preparó el script 15.
#
# Pipeline filogenético y parámetros:
#   - `mafft --auto` -> `trimal -automated1` (con fallback seguro si queda vacío)
#   - `iqtree -m LG+G -B 1000`: máxima verosimilitud + 1,000 réplicas de UFBoot.
#
# Archivos de entrada (generados por `15_prep_shared_tnp_trees.py`):
#   - `${WORK_DIR}/tnp_shared_hgt_trees/top12_manifest.tsv`
#   - `${WORK_DIR}/tnp_shared_hgt_trees/<tnp_id>_combined.faa`
#
# Archivos de salida (consumidos por `15b_analyze_shared_tnp_trees.py`):
#   - `${WORK_DIR}/tnp_shared_hgt_trees/trees/<tnp_id>.treefile`
#
# Uso en clúster SGE:
#   qsub -v WORK_DIR=results,ARCHAEA_ENV=archaea-duplicates scripts/sge_templates/sge_15_shared_tnp_iqtree.sh
# ==============================================================================

set -euo pipefail

WORK_DIR="${WORK_DIR:-results}/tnp_shared_hgt_trees"
MANIFEST="${WORK_DIR}/top12_manifest.tsv"
OUT_DIR="${WORK_DIR}/trees"
mkdir -p "$OUT_DIR"

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "${ARCHAEA_ENV:-archaea-duplicates}"

LINE_NUM=$(( SGE_TASK_ID + 1 ))
IFS=$'\t' read -r idx tnp_id faa_path < <(sed -n "${LINE_NUM}p" "$MANIFEST" | tr -d '\r')

ALN="${OUT_DIR}/${tnp_id}.aln.faa"
TRIM="${OUT_DIR}/${tnp_id}.trim.faa"

echo "[$(date)] Building Archaea+Bacteria ML tree for ${tnp_id} on $(hostname)"
mafft --auto --quiet --thread 2 "$faa_path" > "$ALN"
trimal -in "$ALN" -out "$TRIM" -automated1 || cp "$ALN" "$TRIM"
[[ ! -s "$TRIM" ]] && cp "$ALN" "$TRIM"

iqtree -s "$TRIM" -m LG+G -B 1000 -T 2 --prefix "${OUT_DIR}/${tnp_id}" --quiet -redo
rm -f "$ALN" "${OUT_DIR}/${tnp_id}.bionj" "${OUT_DIR}/${tnp_id}.ckp.gz" "${OUT_DIR}/${tnp_id}.mldist" "${OUT_DIR}/${tnp_id}.splits.nex"
echo "[$(date)] Done ${tnp_id}"
