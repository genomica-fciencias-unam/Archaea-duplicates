#!/bin/bash
#$ -cwd
#$ -j y
#$ -N hgt_l3_tree
#$ -pe smp 2
#$ -l h_vmem=10G
#$ -S /bin/bash
#$ -t 1-30

# ==============================================================================
# sge_07_hgt_layer3_iqtree.sh — 300 árboles ML (MAFFT + trimAl + IQ-TREE 3)
# ==============================================================================
# Clase / Cómputo HPC (Ruta B — Capa 3 de validación filogenética):
#   Construye los 300 árboles de máxima verosimilitud (100 familias `40_only`,
#   100 `70_tier` y 100 `90_tier`, todas no-transposasa) seleccionados en el
#   script 04. Repartimos las 300 familias en 30 tareas SGE (`-t 1-30`) de 10
#   familias cada una para mantener colas cortas y equilibradas.
#
# Criterios y pipeline filogenético por familia:
#   1. `mafft --auto`: alineamiento múltiple de aminoácidos.
#   2. `trimal -automated1`: recorte automático de columnas mal alineadas o con
#      exceso de gaps; si `trimal` llegara a vaciar un alineamiento muy divergente,
#      hacemos fallback seguro al alineamiento sin recortar.
#   3. `iqtree -m LG+G -B 1000`: reconstrucción ML bajo el modelo empírico LG
#      con heterogeneidad de tasas Gamma (`+G`) y 1,000 réplicas de ultrafast
#      bootstrap (`UFBoot`). El script 10 exige `UFBoot >= 80%` para xenología.
#   4. Limpieza de archivos auxiliares (`.bionj`, `.ckp.gz`, `.mldist`, `.splits.nex`)
#      conservando los `.treefile` y `.iqtree` para ahorrar espacio en disco.
#
# Archivos de entrada (generados por `04_prep_eggnog_and_layer2.py`):
#   - `${WORK_DIR}/hgt_layer3_trees/selected_300_families.tsv`
#   - `${WORK_DIR}/hgt_layer3_trees/fam_001..300_*.faa`
#
# Archivos de salida (consumidos por `10_analyze_hgt_layer3_trees.py`):
#   - `${WORK_DIR}/hgt_layer3_trees/trees/fam_{001..300}_*.treefile`
#
# Uso en clúster SGE:
#   qsub -v WORK_DIR=results,ARCHAEA_ENV=archaea-duplicates scripts/sge_templates/sge_07_hgt_layer3_iqtree.sh
# ==============================================================================

set -euo pipefail

WORK_DIR="${WORK_DIR:-results}/hgt_layer3_trees"
MANIFEST="${WORK_DIR}/selected_300_families.tsv"
OUT_DIR="${WORK_DIR}/trees"
mkdir -p "$OUT_DIR"

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "${ARCHAEA_ENV:-archaea-duplicates}"

# Reparto de trabajo: cada tarea procesa 10 filas del manifiesto (saltando encabezado)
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
    # Respaldo de seguridad si trimAl devuelve archivo vacío
    if [[ ! -s "$TRIM" ]]; then
        cp "$ALN" "$TRIM"
    fi
    iqtree -s "$TRIM" -m LG+G -B 1000 -T 2 --prefix "${OUT_DIR}/${PREFIX}" --quiet -redo
    if [[ ! -s "$TREEFILE" ]]; then
        echo "IQ-TREE did not produce $TREEFILE" >&2
        exit 1
    fi
    rm -f "$ALN" "${OUT_DIR}/${PREFIX}.bionj" "${OUT_DIR}/${PREFIX}.ckp.gz" "${OUT_DIR}/${PREFIX}.mldist" "${OUT_DIR}/${PREFIX}.splits.nex"
    echo "  Done $PREFIX (n=${n_prots})"
done

echo "[$(date)] Task ${SGE_TASK_ID} finished."
