#!/bin/bash
#$ -cwd
#$ -j y
#$ -N sens_30_95
#$ -pe smp 2
#$ -l h_vmem=8G
#$ -S /bin/bash
#$ -t 1-16

set -euo pipefail

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "${ARCHAEA_ENV:-archaea-duplicates}"

python3 "${SCRIPTS:-scripts}/16_run_threshold_sensitivity_and_ds.py" \
    --mode sensitivity \
    --isra-base "${ARCHAEA_DATA_DIR:-data}" \
    --work-dir "${WORK_DIR:-results}" \
    --task-id "${SGE_TASK_ID}" \
    --n-tasks 16
