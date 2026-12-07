#!/bin/bash
#$ -cwd
#$ -j y
#$ -N tnp_bac_uncap
#$ -pe smp 4
#$ -l h_vmem=16G
#$ -S /bin/bash

# ==============================================================================
# sge_11_tnp_bacteria_uncapped.sh — Búsqueda SIN TOPE de 2,086 Tnp vs. eggNOG v5
# ==============================================================================
# Clase / Cómputo HPC (Ruta C — Eliminación del sesgo `--max-target-seqs`):
#   Ojo con esta bandera, porque es el corazón metodológico de la Ruta C:
#   por defecto DIAMOND/BLAST solo reportan los primeros 25 o 500 hits por
#   consulta. Si una familia de transposasa existe en 2,000 especies bacterianas,
#   el tope por defecto la trunca artificialmente y arruina cualquier cálculo de
#   prevalencia o perfil de comunidad (PCoA/PERMANOVA).
#   Aquí corremos `diamond blastp` con `--max-target-seqs 0` (sin límite de
#   hits) de las 2,086 familias semilla de transposasas contra eggNOG v5 (5,090
#   genomas representativos de especie, incluyendo 4,445 especies de Bacteria).
#
# Criterios estrictos de alineamiento (homólogos completos, no dominios cortos):
#   - `--id 40`: >= 40% de identidad de aminoácidos.
#   - `--evalue 1e-10`: umbral muy estricto de significancia.
#   - `--query-cover 70 --subject-cover 70`: >= 70% de cobertura bidireccional.
#   - `--max-target-seqs 0`: recupera el 100% de las coincidencias sin truncar.
#
# Archivos de entrada:
#   - `${ARCHAEA_DATA_DIR}/MMseqs_Analysis/resultados/Tnps/base_datos_tnp.faa`
#   - `${EGGNOG_DMND}` (`eggnog_proteins.dmnd`).
#
# Archivos de salida (consumidos por los scripts 12 y 15):
#   - `${WORK_DIR}/tnp_crossdomain/tnp2086_vs_eggnog5090_uncapped.tsv`
#
# Uso en clúster SGE:
#   qsub -v ARCHAEA_DATA_DIR=data,WORK_DIR=results,EGGNOG_DMND=eggnog_db/eggnog_proteins.dmnd scripts/sge_templates/sge_11_tnp_bacteria_uncapped.sh
# ==============================================================================

set -euo pipefail

ARCHAEA_DATA_DIR="${ARCHAEA_DATA_DIR:-data}"
ISRA_BASE="$ARCHAEA_DATA_DIR"
WORK_DIR="${WORK_DIR:-results}/tnp_crossdomain"
EGGNOG_DB="${EGGNOG_DMND:-eggnog_db/eggnog_proteins.dmnd}"
QUERY_TNP="${ISRA_BASE}/MMseqs_Analysis/resultados/Tnps/base_datos_tnp.faa"

mkdir -p "$WORK_DIR"
OUT_TSV="${WORK_DIR}/tnp2086_vs_eggnog5090_uncapped.tsv"

echo "[$(date)] Running UNCAPPED DIAMOND (--max-target-seqs 0) of 2,086 Tnp families vs eggNOG v5 (5,090 species reps) on $(hostname)"
diamond blastp \
    --query "$QUERY_TNP" \
    --db "$EGGNOG_DB" \
    --out "$OUT_TSV" \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp \
    --id 40 \
    --evalue 1e-10 \
    --query-cover 70 \
    --subject-cover 70 \
    --max-target-seqs 0 \
    --threads 4 \
    --block-size 2.0 \
    --index-chunks 2 \
    --quiet

echo "[$(date)] Done uncapped Tnp cross-domain search: $(wc -l < "$OUT_TSV") total hits"
