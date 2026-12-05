#!/bin/bash
#$ -cwd
#$ -j y
#$ -N postproc_all
#$ -pe smp 2
#$ -l h_vmem=16G
#$ -S /bin/bash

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
