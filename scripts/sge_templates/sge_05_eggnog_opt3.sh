#!/bin/bash
#$ -cwd
#$ -j y
#$ -N eggnog_opt3
#$ -pe smp 2
#$ -l h_vmem=14G
#$ -S /bin/bash
#$ -t 1-16

set -euo pipefail

WORK_DIR="${WORK_DIR:-results}/eggnog_opt3"
EGGNOG_DB="${EGGNOG_DB_DIR:-eggnog_db}"
CONDA_ENV="${EGGNOG_ENV:-eggnog_env}"

IDX=$(printf "%02d" "${SGE_TASK_ID}")
INPUT_FILE="${WORK_DIR}/egg_chunk_${IDX}.faa"
OUT_PREFIX="egg_chunk_${IDX}"

# Skip if already completed
if [[ -s "${WORK_DIR}/${OUT_PREFIX}.emapper.annotations" ]]; then
    echo "Already completed: ${OUT_PREFIX}.emapper.annotations"
    exit 0
fi

# Per-task temp directory
TMP_BASE="/tmp/${USER}.${JOB_ID}.${SGE_TASK_ID}"
mkdir -p "$TMP_BASE" || TMP_BASE="${WORK_DIR}/tmp_${JOB_ID}_${SGE_TASK_ID}"
mkdir -p "$TMP_BASE"
export TMPDIR="$TMP_BASE" TMP="$TMP_BASE" TEMP="$TMP_BASE"

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "$CONDA_ENV"

echo "[$(date)] Running eggNOG-mapper chunk ${IDX} on $(hostname)"
emapper.py \
    -i "$INPUT_FILE" \
    -o "$OUT_PREFIX" \
    --output_dir "$WORK_DIR" \
    --temp_dir "$TMP_BASE" \
    --cpu 2 \
    --data_dir "$EGGNOG_DB" \
    -m diamond \
    --override

rm -rf "$TMP_BASE"
echo "[$(date)] Done chunk ${IDX}"
