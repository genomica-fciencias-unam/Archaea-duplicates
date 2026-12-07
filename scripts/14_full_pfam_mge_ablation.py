#!/usr/bin/env python3
"""
================================================================================
14_full_pfam_mge_ablation.py — Ablación completa de MGE curados (Pfam + TnCentral)
================================================================================
Clase / Ruta B (¿Qué queda de los duplicados y outliers cuando quitamos TODOS
los elementos móviles?):
  En los scripts 01 y 02 ya hicimos una primera prueba quitando solo las
  transposasas detectadas por búsqueda contra TnCentral (`14,570` proteínas).
  Pero un crítico atento nos preguntaría enseguida: "¿y qué hay de las
  integrasas, recombinasas, relaxasas, sistemas conjugativos y proteínas fágicas
  que no están en TnCentral?"

  Aquí hacemos la prueba de ablación definitiva usando el catálogo completo de
  MGE curados por Pfam + COG X + TnCentral generado por el script 08
  (`curated_mge_global40_reps.tsv`: 2,931 familias globales, que expanden a
  57,037 proteínas en las 978 especies Option 3). Recalculamos genoma por genoma
  cuántos duplicados (`N` y `N-1`) sobreviven al eliminar ese repertorio móvil
  ampliado en 40%, 70% y 90% de identidad.

Criterios de selección y decisiones metodológicas:
  - Definición de proteína MGE curada (`mge_prots`): unión exacta de:
      (a) todas las proteínas Option 3 pertenecientes a cualquiera de las
          familias marcadas `is_mge_curated == TRUE` en `curated_mge_global40_reps.tsv`,
      (b) todas las proteínas Option 3 con mejor hit en `TodoArchaea_vs_Tnps_BestHit.tsv`.
  - Recálculo estricto por clúster intragenómico:
      Si un clúster tenía tamaño `sz` y `nm` proteínas MGE, tras la ablación su
      tamaño pasa a `sz_no = sz - nm`. Solo se cuenta como familia duplicada
      no-MGE si `sz_no >= 2` (aportando `sz_no` al proteoma multicopia y
      `sz_no - 1` copias en exceso).

Archivos de entrada (Inputs):
  - `<work_dir>/master_archaea_metrics.tsv` (lista de las 978 especies Option 3).
  - `<work_dir>/functional_enrichment/curated_mge_global40_reps.tsv` (del script 08).
  - `<isra_base>/MMseqs_Analysis/global/Archaea_global_id04_cluster.tsv`
  - `<isra_base>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
  - `<isra_base>/MMseqs_Analysis/individual/id{40,70,90}/<GCF>_proteins_named_mmid{40,70,90}_cluster.tsv`

Archivos de salida (Outputs):
  - `<work_dir>/functional_enrichment/opt3_full_pfam_mge_ablation_metrics.tsv`
      Una fila por especie (978 filas) con `total_proteome`, `mge_total`,
      `nomge_proteome`, y para 40%/70%/90%: `ex`, `mc`, `mge_in_mc`,
      `mge_frac_mc` (% del proteoma multicopia que es MGE curado), `nomge_ex`
      y `nomge_mc` (usado directamente para re-ajustar NB-GLMM y graficar Fig. 3c).

Uso:
  python3 scripts/14_full_pfam_mge_ablation.py <isra_base> <work_dir>
================================================================================
"""

import csv
import os
import sys
from collections import defaultdict

ISRA_BASE = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("ARCHAEA_DATA_DIR", "data")
WORK_DIR  = sys.argv[2] if len(sys.argv) >= 3 else os.environ.get("WORK_DIR", "results")

MASTER_TSV = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
GLOBAL_TSV = os.path.join(ISRA_BASE, "MMseqs_Analysis/global/Archaea_global_id04_cluster.tsv")
MMSEQS_IND = os.path.join(ISRA_BASE, "MMseqs_Analysis/individual")
MGE_REPS   = os.path.join(WORK_DIR, "functional_enrichment/curated_mge_global40_reps.tsv")
TNP_BEST   = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")
OUT_TSV    = os.path.join(WORK_DIR, "functional_enrichment/opt3_full_pfam_mge_ablation_metrics.tsv")

# ------------------------------------------------------------------------------
# PASO 1: Cargar las 978 especies principales (Option 3)
# ------------------------------------------------------------------------------
opt3_rows = {}
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["in_opt3_main"] == "TRUE":
            opt3_rows[r["GCF_ID"]] = r
opt3_set = set(opt3_rows.keys())

# ------------------------------------------------------------------------------
# PASO 2: Cargar los representantes globales al 40% anotados como MGE curados
# ------------------------------------------------------------------------------
mge_rep_set = set()
with open(MGE_REPS) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["is_mge_curated"] == "TRUE":
            mge_rep_set.add(r["global_rep_id"])
print(f"[1] Loaded {len(mge_rep_set)} curated Pfam-MGE global 40% cluster representatives")

# ------------------------------------------------------------------------------
# PASO 3: Expandir a nivel proteína (unión de miembros de clústeres MGE curados
# en Archaea_global_id04_cluster.tsv + hits directos de TnCentral BestHit)
# ------------------------------------------------------------------------------
mge_prots = set()
with open(GLOBAL_TSV) as f:
    for line in f:
        rep, mem = line.rstrip("\n").split("\t")[:2]
        if rep in mge_rep_set:
            if "_".join(mem.split("_")[:2]) in opt3_set:
                mge_prots.add(mem)
with open(TNP_BEST) as f:
    for line in f:
        pid = line.split("\t", 1)[0]
        if "_".join(pid.split("_")[:2]) in opt3_set:
            mge_prots.add(pid)
print(f"[2] Total curated MGE proteins across 978 Option 3 species: {len(mge_prots)}")

# ------------------------------------------------------------------------------
# PASO 4: Recalcular por genoma y por umbral (40/70/90%) los conteos multicopia
# y en exceso CON y SIN el repertorio completo de MGE curados
# ------------------------------------------------------------------------------
out_rows = []
for gcf in sorted(opt3_set):
    meta = opt3_rows[gcf]
    row = {
        "GCF_ID": gcf, "phylum": meta["phylum"], "class": meta["class"],
        "species": meta["species"], "ncbi_assembly_level": meta["ncbi_assembly_level"],
        "in_closed_only": meta["in_closed_only"],
    }
    for th in ("40", "70", "90"):
        path = os.path.join(MMSEQS_IND, f"id{th}", f"{gcf}_proteins_named_mmid{th}_cluster.tsv")
        cls = defaultdict(list)
        tot = 0
        mge_tot = 0
        with open(path) as f:
            for line in f:
                rep, mem = line.rstrip("\n").split("\t")[:2]
                cls[rep].append(mem)
                tot += 1
                if mem in mge_prots:
                    mge_tot += 1
        mc_all = ex_all = mge_in_mc = mc_nomge = ex_nomge = 0
        for rep, mems in cls.items():
            sz = len(mems)
            nm = sum(1 for m in mems if m in mge_prots)
            if sz >= 2:
                mc_all += sz
                ex_all += (sz - 1)
                mge_in_mc += nm
            sz_no = sz - nm
            if sz_no >= 2:
                mc_nomge += sz_no
                ex_nomge += (sz_no - 1)
        if th == "40":
            row["total_proteome"] = tot
            row["mge_total"] = mge_tot
            row["nomge_proteome"] = tot - mge_tot
        row[f"ex{th}"] = ex_all
        row[f"mc{th}"] = mc_all
        row[f"mge_in_mc{th}"] = mge_in_mc
        row[f"mge_frac_mc{th}"] = round(100.0 * mge_in_mc / mc_all, 3) if mc_all else 0.0
        row[f"nomge_ex{th}"] = ex_nomge
        row[f"nomge_mc{th}"] = mc_nomge
    out_rows.append(row)

with open(OUT_TSV, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(out_rows)
print(f"[3] Saved full curated Pfam-MGE ablation table -> {OUT_TSV}")
