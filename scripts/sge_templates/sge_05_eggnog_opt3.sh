#!/bin/bash
#$ -cwd
#$ -j y
#$ -N eggnog_opt3
#$ -pe smp 2
#$ -l h_vmem=14G
#$ -S /bin/bash
#$ -t 1-16

# ==============================================================================
# sge_05_eggnog_opt3.sh — Anotación funcional paralela con eggNOG-mapper (SGE)
# ==============================================================================
# Clase / Cómputo de alto rendimiento (Ruta B):
#   Este arreglo de trabajos (`-t 1-16`, 16 tareas en paralelo) anota los ~140k
#   representantes de clústeres globales al 40% preparados por el script 04
#   (todos los clústeres con >= 2 proteínas en Option 3 + 20,000 huérfanos de
#   control). Dividir en 16 bloques con 2 hilos y 14 GB cada uno permite
#   terminar en pocos minutos sin saturar memoria ni almacenamiento compartido.
#
# Criterios y parámetros clave:
#   - `-m diamond`: búsqueda rápida contra la base eggNOG v5 con umbrales por
#     defecto de eggNOG-mapper v2.1.3 (asignación de ortólogos, COG, Pfam, KO).
#   - Directorio temporal local (`/tmp/...`) por tarea para evitar cuello de
#     botella de I/O en el sistema de archivos de red, limpiado al terminar.
#   - Idempotencia: si el `.emapper.annotations` del bloque ya existe y no está
#     vacío, la tarea termina sin recalcular (útil al relanzar nodos caídos).
#
# Archivos de entrada (generados por `04_prep_eggnog_and_layer2.py`):
#   - `${WORK_DIR}/eggnog_opt3/egg_chunk_{01..16}.faa`
#   - `${EGGNOG_DB_DIR}` (base local de eggNOG-mapper).
#
# Archivos de salida (consumidos por `08_analyze_eggnog_enrichment.py`):
#   - `${WORK_DIR}/eggnog_opt3/egg_chunk_{01..16}.emapper.annotations`
#
# Uso en clúster SGE:
#   qsub -v WORK_DIR=results,EGGNOG_DB_DIR=eggnog_db,EGGNOG_ENV=eggnog_env scripts/sge_templates/sge_05_eggnog_opt3.sh
# ==============================================================================

set -euo pipefail

WORK_DIR="${WORK_DIR:-results}/eggnog_opt3"
EGGNOG_DB="${EGGNOG_DB_DIR:-eggnog_db}"
CONDA_ENV="${EGGNOG_ENV:-eggnog_env}"

IDX=$(printf "%02d" "${SGE_TASK_ID}")
INPUT_FILE="${WORK_DIR}/egg_chunk_${IDX}.faa"
OUT_PREFIX="egg_chunk_${IDX}"

# Evitamos reprocesar bloques que ya terminaron en corridas previas
if [[ -s "${WORK_DIR}/${OUT_PREFIX}.emapper.annotations" ]]; then
    echo "Already completed: ${OUT_PREFIX}.emapper.annotations"
    exit 0
fi

# Directorio temporal aislado por tarea (evita colisiones en /tmp del nodo)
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
