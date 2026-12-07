#!/bin/bash
#$ -cwd
#$ -j y
#$ -N postproc_all
#$ -pe smp 2
#$ -l h_vmem=16G
#$ -S /bin/bash

# ==============================================================================
# sge_99_postprocess.sh — Orquestador de post-procesamiento (pasos 08, 09, 10, 12, 13)
# ==============================================================================
# Clase / Integración final de los trabajos paralelos en HPC:
#   Una vez que terminan los cuatro trabajos pesados en paralelo de SGE
#   (`sge_05` eggNOG-mapper, `sge_06` DIAMOND Capa 1, `sge_07` 300 árboles ML y
#   `sge_11` transposasas sin tope), este script maestro encadena en orden
#   reproducible los cinco análisis integradores (`set -euo pipefail` detiene
#   la ejecución de inmediato si cualquier paso falla):
#     [1/5] `08_analyze_eggnog_enrichment.py` -> tablas Fisher+BH-FDR + MGE curados.
#     [2/5] `09_analyze_hgt_layer1.py`        -> scores `h_U`/`AI` Capa 1.
#     [3/5] `10_analyze_hgt_layer3_trees.py`  -> pares parálogos vs. xenólogos ML.
#     [4/5] `12_analyze_tnp_crossdomain.py`   -> prevalencias normalizadas + matriz.
#     [5/5] `13_permanova_betadisper.R`       -> PCoA, PERMANOVA y betadisper.
#
# Tip de clúster SGE:
#   Puedes enviarlo con `-hold_jid eggnog_opt3,hgt_l1_dmd,hgt_l3_tree,tnp_bac_uncap`
#   para que arranque automáticamente en cuanto concluyan las 4 colas previas.
#
# Archivos de entrada y salida:
#   Lee todas las salidas intermedias en `${WORK_DIR}` y escribe las tablas
#   resumen definitivas en `functional_enrichment/`, `hgt_results/` y
#   `tnp_crossdomain/`.
#
# Uso en clúster SGE:
#   qsub -v SCRIPTS=scripts,ARCHAEA_DATA_DIR=data,WORK_DIR=results,EGGNOG_TAXA_DB=eggnog_db/eggnog.taxa.db scripts/sge_templates/sge_99_postprocess.sh
# ==============================================================================

set -euo pipefail

SCRIPTS="${SCRIPTS:-scripts}"
WORK="${WORK_DIR:-results}"
ISRA="${ARCHAEA_DATA_DIR:-data}"
TAXA_DB="${EGGNOG_TAXA_DB:-eggnog_db/eggnog.taxa.db}"

source "${CONDA_SH:-$(conda info --base)/etc/profile.d/conda.sh}"
conda activate "${ARCHAEA_ENV:-archaea-duplicates}"

echo "================ [1/5] eggNOG Enrichment + Pfam MGE ================"
python3 "${SCRIPTS}/08_analyze_eggnog_enrichment.py" "$WORK"

echo "================ [2/5] HGT Layer 1 (DIAMOND Clade-Exclusion) ================"
python3 "${SCRIPTS}/09_analyze_hgt_layer1.py" "$WORK" "$TAXA_DB"

echo "================ [3/5] HGT Layer 3 (300 IQ-TREE 3 ML Trees) ================"
python3 "${SCRIPTS}/10_analyze_hgt_layer3_trees.py" "$WORK"

echo "================ [4/5] Cross-Domain Uncapped Tnp Comparison ================"
python3 "${SCRIPTS}/12_analyze_tnp_crossdomain.py" "$ISRA" "$WORK" "$TAXA_DB"

echo "================ [5/5] PERMANOVA + betadisper (R) ================"
Rscript "${SCRIPTS}/13_permanova_betadisper.R" \
    "${WORK}/tnp_crossdomain/domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv" \
    "${WORK}/tnp_crossdomain"

echo "ALL POST-PROCESSING ANALYSES COMPLETED SUCCESSFULLY AT $(date)."
