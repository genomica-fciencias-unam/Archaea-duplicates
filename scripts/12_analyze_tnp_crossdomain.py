#!/usr/bin/env python3
"""
================================================================================
12_analyze_tnp_crossdomain.py — Prevalencia normalizada de transposasas (Arc vs. Bac)
================================================================================
Clase / Ruta C (Comparación inter-dominio de transposasas sin sesgo de muestreo):
  Si buscamos nuestras 2,086 familias de referencia de transposasas contra
  RefSeq completo dejando el tope por defecto de DIAMOND (`--max-target-seqs 25`
  o `500`), pasan dos problemas graves: (1) las bacterias sobremuestreadas como
  *E. coli* saturan el límite de hits y ocultan la verdadera prevalencia
  taxonómica, y (2) los accesos `WP_` no redundantes colapsan cientos de
  genomas en un solo hit.

  Aquí resolvemos ambos problemas usando la búsqueda **sin tope**
  (`--max-target-seqs 0`, generada por `sge_11_tnp_bacteria_uncapped.sh`) contra
  los proteomas dereplicados por especie de eggNOG v5 (`4,445` especies de
  Bacteria), en igualdad de condiciones frente a nuestras `978` especies
  dereplicadas de Archaea (Option 3).

Criterios de selección y decisiones metodológicas:
  1. Filtros estrictos de homología aplicados previamente en `sge_11`:
     `--id 40 --evalue 1e-10 --query-cover 70 --subject-cover 70 --max-target-seqs 0`
     (cobertura bidireccional >= 70% para evitar coincidencias solo por un
     dominio HTH corto).
  2. Asignación única 1-a-1 (`best_per_bac_prot`):
     Igual que en Archaea (`BestHit`), cada proteína bacteriana se asigna a una
     sola familia de transposasa (mayor `bitscore`, desempate por `pident`),
     evitando conteos inflados cuando dos familias cercanas alinean al mismo gen.
  3. Denominadores normalizados por dominio:
     - Archaea: `n_arc_total = 978` especies Option 3.
     - Bacteria: `N_BAC_EGGNOG5 = 4,445` especies representativas en eggNOG v5.0
       (Huerta-Cepas et al. 2019).
     Así comparamos `% de especies` y razón de prevalencia normalizada
     (`prev_A / prev_B`), junto con `log2(OR)` (corrección Haldane-Anscombe +0.5)
     y prueba exacta de Fisher de dos colas con BH-FDR.
  4. Clasificación exhaustiva de las 2,086 familias semilla:
     `Shared_Arc_Bac` (presente en ambos dominios), `Archaea_only`,
     `Bacteria_only` o `No_Hit_in_Set` (no supera el corte estricto bidireccional).

Archivos de entrada (Inputs):
  - `<work_dir>/master_archaea_metrics.tsv` (las 978 especies Option 3).
  - `<isra_base>/MMseqs_Analysis/resultados/Tnps/base_datos_tnp.faa` (2,086 semillas).
  - `<isra_base>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
  - `<work_dir>/tnp_crossdomain/tnp2086_vs_eggnog5090_uncapped.tsv` (de `sge_11`).
  - `<eggnog_taxa_db>`: base SQLite `eggnog.taxa.db` (filtra `superkingdom == Bacteria`).

Archivos de salida (Outputs en `<work_dir>/tnp_crossdomain/`):
  - `tnp2086_crossdomain_normalized_summary.tsv`: tabla normalizada de las 2,086
    familias con conteos y porcentajes en Archaea/Bacteria, razón normalizada,
    `log2_or_A_vs_B`, `fisher_p`, `fisher_fdr` e identidades máximas a semilla.
  - `domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv`: matriz compacta de conteos
    (genomas con >= 1 transposasa x familias activas) con columnas `Genome_ID`,
    `Domain` y `Phylum`, lista para entrar directo a PCoA/PERMANOVA/betadisper
    en R (`13_permanova_betadisper.R`).

Uso:
  python3 scripts/12_analyze_tnp_crossdomain.py <isra_base> <work_dir> <eggnog_taxa_db>
================================================================================
"""

import csv
import math
import os
import sqlite3
import sys
from collections import Counter, defaultdict
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

ISRA_BASE = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("ARCHAEA_DATA_DIR", "data")
WORK_DIR  = sys.argv[2] if len(sys.argv) >= 3 else os.environ.get("WORK_DIR", "results")
TAXA_DB   = sys.argv[3] if len(sys.argv) >= 4 else os.environ.get("EGGNOG_TAXA_DB", "eggnog_db/eggnog.taxa.db")

OUT_DIR   = os.path.join(WORK_DIR, "tnp_crossdomain")
os.makedirs(OUT_DIR, exist_ok=True)

MASTER_TSV = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
ARC_TNP    = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")
BAC_UNCAP  = os.path.join(OUT_DIR, "tnp2086_vs_eggnog5090_uncapped.tsv")
TNP_FAA    = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/base_datos_tnp.faa")

# ------------------------------------------------------------------------------
# PASO 1: Cargar los 2,086 identificadores de familias semilla de transposasas
# ------------------------------------------------------------------------------
all_tnps = []
with open(TNP_FAA) as f:
    for line in f:
        if line.startswith(">"):
            all_tnps.append(line[1:].strip().split()[0])
print(f"[1] Total Tnp seed families: {len(all_tnps)}")

# ------------------------------------------------------------------------------
# PASO 2: Cargar las 978 especies Option 3 de Archaea y contabilizar sus
# familias de transposasas a partir de `TodoArchaea_vs_Tnps_BestHit.tsv`
# ------------------------------------------------------------------------------
opt3_meta = {}
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["in_opt3_main"] == "TRUE":
            opt3_meta[r["GCF_ID"]] = r
opt3_set = set(opt3_meta.keys())
n_arc_total = len(opt3_set)

# Conteo único por proteína arqueal dentro de las 978 especies Option 3
arc_fam_genomes = defaultdict(set)
arc_genome_fam_counts = defaultdict(Counter)
arc_fam_max_pident = defaultdict(float)
with open(ARC_TNP) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        pid, fam, pident = parts[0], parts[1], float(parts[2])
        gcf = "_".join(pid.split("_")[:2])
        if gcf in opt3_set:
            arc_fam_genomes[fam].add(gcf)
            arc_genome_fam_counts[gcf][fam] += 1
            if pident > arc_fam_max_pident[fam]:
                arc_fam_max_pident[fam] = pident

print(f"[2] Option 3 Archaea ({n_arc_total} species): {len(arc_fam_genomes)} Tnp families detected across {len(arc_genome_fam_counts)} genomes")

# ------------------------------------------------------------------------------
# PASO 3: Cargar dominio y filo NCBI desde `eggnog.taxa.db` (resolviendo `merged`)
# ------------------------------------------------------------------------------
conn = sqlite3.connect(TAXA_DB)
cur = conn.cursor()
tax_info = {}
for taxid, parent, spname, common, rank, track in cur.execute("SELECT taxid, parent, spname, common, rank, track FROM species"):
    tax_info[int(taxid)] = (rank, spname, [int(x) for x in track.split(",") if x.isdigit()] if track else [int(taxid)])
merged = {int(old): int(new) for old, new in cur.execute("SELECT taxid_old, taxid_new FROM merged")}
conn.close()

rank_cache = {}
def get_dom_phy(tid):
    tid = merged.get(tid, tid)
    if tid in rank_cache:
        return rank_cache[tid]
    info = tax_info.get(tid)
    if not info:
        rank_cache[tid] = ("", "")
        return ("", "")
    dom = phy = ""
    for anc in info[2]:
        ai = tax_info.get(anc)
        if ai:
            if ai[0] == "superkingdom": dom = ai[1]
            elif ai[0] == "phylum": phy = ai[1]
    rank_cache[tid] = (dom, phy)
    return (dom, phy)

# Total oficial de especies representativas de Bacteria en eggNOG v5.0 (Huerta-Cepas et al. 2019)
N_BAC_EGGNOG5 = 4445

# ------------------------------------------------------------------------------
# PASO 4: Parsear la búsqueda DIAMOND sin tope (`sge_11`) reteniendo estrictamente
# 1 mejor familia de transposasa por proteína bacteriana (`sseqid`)
# ------------------------------------------------------------------------------
best_per_bac_prot = {}  # sseqid -> (fam, bitscore, pident, taxid)
with open(BAC_UNCAP) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        fam, sseqid, pident, bits = parts[0], parts[1], float(parts[2]), float(parts[11])
        tid_str = sseqid.split(".", 1)[0]
        if not tid_str.isdigit():
            continue
        dom, phy = get_dom_phy(int(tid_str))
        if dom != "Bacteria":
            continue
        prev = best_per_bac_prot.get(sseqid)
        if prev is None or bits > prev[1] or (bits == prev[1] and pident > prev[2]):
            best_per_bac_prot[sseqid] = (fam, bits, pident, int(tid_str))

bac_fam_genomes = defaultdict(set)
bac_genome_fam_counts = defaultdict(Counter)
bac_fam_max_pident = defaultdict(float)
for sseqid, (fam, bits, pident, tid) in best_per_bac_prot.items():
    bac_fam_genomes[fam].add(tid)
    bac_genome_fam_counts[tid][fam] += 1
    if pident > bac_fam_max_pident[fam]:
        bac_fam_max_pident[fam] = pident

print(f"[3] eggNOG v5 Bacteria ({N_BAC_EGGNOG5} species reps): {len(best_per_bac_prot)} unique Tnp proteins across {len(bac_genome_fam_counts)} genomes and {len(bac_fam_genomes)} Tnp families")

# ------------------------------------------------------------------------------
# PASO 5: Clasificar las 2,086 familias, calcular prevalencias normalizadas y
# correr Fisher exacto de dos colas + BH-FDR (Archaea vs. Bacteria)
# ------------------------------------------------------------------------------
cls_counts = Counter()
rows = []
for fam in all_tnps:
    na = len(arc_fam_genomes.get(fam, ()))
    nb = len(bac_fam_genomes.get(fam, ()))
    if na > 0 and nb > 0:
        cat = "Shared_Arc_Bac"
    elif na > 0:
        cat = "Archaea_only"
    elif nb > 0:
        cat = "Bacteria_only"
    else:
        cat = "No_Hit_in_Set"
    cls_counts[cat] += 1

    prev_a = 100.0 * na / n_arc_total
    prev_b = 100.0 * nb / N_BAC_EGGNOG5
    norm_ratio = (prev_a / prev_b) if prev_b > 0 else (float("inf") if prev_a > 0 else 0.0)
    odds, p_two = fisher_exact([[na, nb], [n_arc_total - na, N_BAC_EGGNOG5 - nb]], alternative="two-sided")
    or_corr = ((na + 0.5) * (N_BAC_EGGNOG5 - nb + 0.5)) / ((nb + 0.5) * (n_arc_total - na + 0.5))
    rows.append({
        "tnp_id": fam.replace("seq_", "tnp_"),
        "raw_id": fam,
        "classification": cat,
        "archaea_n": na,
        "archaea_pct": round(prev_a, 3),
        "bacteria_n": nb,
        "bacteria_pct": round(prev_b, 3),
        "normalized_ratio_A_over_B": round(norm_ratio, 3) if math.isfinite(norm_ratio) else "Inf",
        "log2_or_A_vs_B": round(math.log2(or_corr), 3),
        "fisher_p": p_two,
        "max_pident_arc_to_ref": round(arc_fam_max_pident.get(fam, 0.0), 1),
        "max_pident_bac_to_ref": round(bac_fam_max_pident.get(fam, 0.0), 1),
    })

fdrs = multipletests([r["fisher_p"] for r in rows], method="fdr_bh")[1]
for r, fd in zip(rows, fdrs):
    r["fisher_fdr"] = fd

out_all = os.path.join(OUT_DIR, "tnp2086_crossdomain_normalized_summary.tsv")
rows_sorted = sorted(rows, key=lambda r: -(r["archaea_n"] + r["bacteria_n"]))
with open(out_all, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows_sorted[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(rows_sorted)

print("\n=== TNP FAMILY CLASSIFICATION (UNCAPPED, 978 Opt3 Archaea vs 4,445 eggNOG v5 Bacteria) ===")
for k, v in cls_counts.most_common():
    print(f"  {k:18s}: {v}")

shared_top = sorted([r for r in rows if r["classification"] == "Shared_Arc_Bac"], key=lambda r: -r["archaea_n"])[:20]
print("\n=== REVISED NORMALIZED TABLE 4: TOP 20 SHARED TNP FAMILIES ===")
for r in shared_top:
    print(f"  {r['tnp_id']:10s} | Arc={r['archaea_n']:3d} ({r['archaea_pct']:5.2f}%) | Bac={r['bacteria_n']:4d} ({r['bacteria_pct']:5.2f}%) | NormRatio={str(r['normalized_ratio_A_over_B']):>6s} | log2OR={r['log2_or_A_vs_B']:+6.2f} | FDR={r['fisher_fdr']:.2e}")

# ------------------------------------------------------------------------------
# PASO 6: Exportar la matriz de conteos (solo genomas con >= 1 transposasa y
# familias activas) para la ordenación PCoA + PERMANOVA + betadisper en R
# ------------------------------------------------------------------------------
active_fams = sorted(f for f in all_tnps if len(arc_fam_genomes.get(f, ())) + len(bac_fam_genomes.get(f, ())) > 0)
mat_path = os.path.join(OUT_DIR, "domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv")
with open(mat_path, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Genome_ID", "Domain", "Phylum"] + active_fams)
    for gcf, cnts in sorted(arc_genome_fam_counts.items()):
        if sum(cnts.values()) > 0:
            w.writerow([gcf, "Archaea", opt3_meta[gcf]["phylum"]] + [cnts.get(fam, 0) for fam in active_fams])
    for tid, cnts in sorted(bac_genome_fam_counts.items()):
        if sum(cnts.values()) > 0:
            _, phy = get_dom_phy(tid)
            w.writerow([f"TAX_{tid}", "Bacteria", phy or "Unclassified"] + [cnts.get(fam, 0) for fam in active_fams])
print(f"\nSaved domain Tnp count matrix for PCoA/PERMANOVA/betadisper -> {mat_path}")
