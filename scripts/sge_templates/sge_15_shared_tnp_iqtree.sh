#!/bin/bash
#$ -cwd
#$ -j y
#$ -N tnp_hgt_tree
#$ -pe smp 2
#$ -l h_vmem=10G
#$ -S /bin/bash
#$ -t 1-12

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
