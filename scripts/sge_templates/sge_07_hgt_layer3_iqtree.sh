#!/bin/bash
#$ -cwd
#$ -j y
#$ -N hgt_l3_tree
#$ -pe smp 2
#$ -l h_vmem=10G
#$ -S /bin/bash
#$ -t 1-30

set -euo pipefail

WORK_DIR="${WORK_DIR:-results}/hgt_layer3_trees"
MANIFEST="${WORK_DIR}/selected_300_families.tsv"
OUT_DIR="${WORK_DIR}/trees"
mkdir -p "$OUT_DIR"

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "${ARCHAEA_ENV:-archaea-duplicates}"

# Each task processes 10 families: lines (task-1)*10+2 .. task*10+1
START_LINE=$(( (SGE_TASK_ID - 1) * 10 + 2 ))
END_LINE=$(( SGE_TASK_ID * 10 + 1 ))

echo "[$(date)] Task ${SGE_TASK_ID} on $(hostname): lines ${START_LINE}-${END_LINE}"

sed -n "${START_LINE},${END_LINE}p" "$MANIFEST" | tr -d '\r' | while IFS=$'\t' read -r fam_idx rep stratum n_prots n_sp n_dup faa_path; do
    [[ -z "${fam_idx:-}" ]] && continue
    PREFIX=$(printf "fam_%03d_%s" "$fam_idx" "$rep")
    TREEFILE="${OUT_DIR}/${PREFIX}.treefile"
    if [[ -s "$TREEFILE" ]]; then
        echo "  Skip existing $PREFIX"
        continue
    fi
    ALN="${OUT_DIR}/${PREFIX}.aln.faa"
    TRIM="${OUT_DIR}/${PREFIX}.trim.faa"
    mafft --auto --quiet --thread 2 "$faa_path" > "$ALN"
    trimal -in "$ALN" -out "$TRIM" -automated1 || cp "$ALN" "$TRIM"
    # Fallback if trimal emptied alignment
    if [[ ! -s "$TRIM" ]]; then
        cp "$ALN" "$TRIM"
    fi
    iqtree -s "$TRIM" -m LG+G -B 1000 -T 2 --prefix "${OUT_DIR}/${PREFIX}" --quiet -redo || true
    rm -f "$ALN" "${OUT_DIR}/${PREFIX}.bionj" "${OUT_DIR}/${PREFIX}.ckp.gz" "${OUT_DIR}/${PREFIX}.mldist" "${OUT_DIR}/${PREFIX}.splits.nex"
    echo "  Done $PREFIX (n=${n_prots})"
done

echo "[$(date)] Task ${SGE_TASK_ID} finished."
