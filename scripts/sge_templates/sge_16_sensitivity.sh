#!/bin/bash
#$ -cwd
#$ -j y
#$ -N sens_30_95
#$ -pe smp 2
#$ -l h_vmem=8G
#$ -S /bin/bash
#$ -t 1-16

# ==============================================================================
# sge_16_sensitivity.sh — Barrido paralelo MMseqs2 (30%–95%) sobre 241 especies
# ==============================================================================
# Clase / Cómputo HPC (Ruta A — Sensibilidad de umbrales de identidad):
#   Lanza el modo `--mode sensitivity` de `16_run_threshold_sensitivity_and_ds.py`
#   como arreglo de 16 tareas SGE (`-t 1-16`). Cada tarea procesa ~15 genomas
#   del panel taxonómicamente balanceado (241 especies cubriendo las 23 clases
#   GTDB) a través de los 8 umbrales (30%, 40%, 50%, 60%, 70%, 80%, 90%, 95%)
#   con `mmseqs easy-cluster -c 0.7 --cov-mode 0`.
#
# Archivos de entrada:
#   - `${WORK_DIR}/master_archaea_metrics.tsv`
#   - `${ARCHAEA_DATA_DIR}/Genomas_ref_Archaea/GenomasCompletos/prodigal_results/<GCF>_proteins_named.faa.gz`
#
# Archivos de salida:
#   - `${WORK_DIR}/threshold_sensitivity/sens_chunk_{01..16}.tsv`
#
# Uso en clúster SGE:
#   qsub -v SCRIPTS=scripts,ARCHAEA_DATA_DIR=data,WORK_DIR=results,ARCHAEA_ENV=archaea-duplicates scripts/sge_templates/sge_16_sensitivity.sh
# ==============================================================================

set -euo pipefail

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "${ARCHAEA_ENV:-archaea-duplicates}"

python3 "${SCRIPTS:-scripts}/16_run_threshold_sensitivity_and_ds.py" \
    --mode sensitivity \
    --isra-base "${ARCHAEA_DATA_DIR:-data}" \
    --work-dir "${WORK_DIR:-results}" \
    --task-id "${SGE_TASK_ID}" \
    --n-tasks 16
