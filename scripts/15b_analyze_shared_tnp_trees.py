#!/usr/bin/env python3
"""
================================================================================
15b_analyze_shared_tnp_trees.py — Veredictos filogenéticos de HGT en 12 Tnp
================================================================================
Clase / Ruta C (Evaluación de biparticiones sin depender de la raíz):
  Aquí cerramos la Ruta C evaluando los 12 árboles ML (Archaea + Bacteria,
  IQ-TREE 3 `LG+G`, 1,000 réplicas de UFBoot) producidos por
  `sge_15_shared_tnp_iqtree.sh`.

  Fíjense en un detalle filogenético muy fino que enseñamos en clase: los
  árboles de familias de transposasas compartidas entre dominios no tienen un
  grupo externo obvio. Por eso NO dependemos de una raíz arbitraria: evaluamos
  **biparticiones** (ambos lados de cada rama interna con soporte UFBoot >= 80%).
  Si existe una sola bipartición soportada que separa limpiamente el 100% de
  las hojas `ARC_` del 100% de las hojas `BAC_`, los dominios son monofiléticos
  (homología ancestral segregada). Si por el contrario existen múltiples clados
  mixtos fuertemente soportados (`na > 0`, `nb > 0`, `ra > 0`, `rb > 0`) o
  identidades directas inter-dominio `>= 70%`, hay evidencia sólida de HGT
  inter-dominio.

Criterios de selección y reglas de veredicto:
  - Soporte mínimo de rama interna: `UFBoot >= 80.0%`.
  - `domain_monophyletic`: TRUE si alguna rama soportada divide exactamente
    todas las `ARC_` de todas las `BAC_`.
  - `mixed_clades_80`: conteo de ramas internas con `UFBoot >= 80%` donde ambos
    lados de la bipartición contienen mezcla de Archaea y Bacteria (evidencia
    de anidamiento / entrelazamiento inter-dominio).
  - Regla de decisión final (`verdict`):
      1. `Domain_Segregated_Ancient_Homology`: `domain_monophyletic == True` y
         `max_cross_domain_pident < 65%`.
      2. `Interdomain_HGT_Supported`: `max_cross_domain_pident >= 70%` O
         (`not domain_monophyletic` y `mixed_clades_80 >= 2`).
      3. `Mixed_or_Moderate_Divergence`: casos intermedios.

Archivos de entrada (Inputs en `<work_dir>/tnp_shared_hgt_trees/`):
  - `top12_shared_tnp_crossdomain_identity.tsv` (generado por el script 15).
  - `trees/*.treefile` (los 12 árboles ML generados por `sge_15_shared_tnp_iqtree.sh`).

Archivos de salida (Outputs en `<work_dir>/tnp_shared_hgt_trees/`):
  - `top12_shared_tnp_hgt_phylogeny_verdicts.tsv`
      Tabla final con `tnp_id`, número de hojas `tree_arc`/`tree_bac`,
      identidad máxima/mediana Arc-vs-Bac, conteo >=70%, monofilia de dominios,
      número de clados mixtos con UFBoot >= 80% y el `verdict` (usado en Fig. 5b).

Uso:
  python3 scripts/15b_analyze_shared_tnp_trees.py <work_dir>
================================================================================
"""

import csv
import glob
import os
import sys
from collections import Counter
import treeswift

WORK_DIR = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("WORK_DIR", "results")
BASE_DIR = os.path.join(WORK_DIR, "tnp_shared_hgt_trees")
TREE_DIR = os.path.join(BASE_DIR, "trees")

# ------------------------------------------------------------------------------
# PASO 1: Cargar las identidades directas Arc-vs-Bac calculadas en el script 15
# ------------------------------------------------------------------------------
id_map = {}
with open(os.path.join(BASE_DIR, "top12_shared_tnp_crossdomain_identity.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        id_map[r["tnp_id"]] = r

def parse_sup(lbl):
    if not lbl: return None
    try: return float(lbl.split("/")[0])
    except: return None

# ------------------------------------------------------------------------------
# PASO 2: Recorrer cada árbol ML, evaluar biparticiones soportadas (UFBoot >= 80%)
# sin asumir enraizamiento y asignar el veredicto filogenético de HGT
# ------------------------------------------------------------------------------
rows = []
tree_files = sorted(glob.glob(os.path.join(TREE_DIR, "*.treefile")))
if not tree_files:
    sys.exit(f"No IQ-TREE outputs found in {TREE_DIR}")

for tf in tree_files:
    tnp_id = os.path.basename(tf).replace(".treefile", "")
    t = treeswift.read_tree_newick(tf)
    # Evaluamos ambos lados de cada bipartición interna (robusto a árboles sin raíz)
    all_leaves = [lf.label for lf in t.traverse_leaves() if lf.label]
    tot_arc = sum(l.startswith("ARC_") for l in all_leaves)
    tot_bac = sum(l.startswith("BAC_") for l in all_leaves)

    # Verificamos si existe una separación limpia entre dominios o clados mixtos soportados
    mixed_clades_80 = 0
    arc_in_bac_events = 0
    bac_in_arc_events = 0
    domain_monophyletic = False

    for node in t.traverse_preorder():
        if node.is_leaf() or node.is_root():
            continue
        sup = parse_sup(node.label)
        if sup is None or sup < 80.0:
            continue
        sub_leaves = [lf.label for lf in node.traverse_leaves() if lf.label]
        na = sum(l.startswith("ARC_") for l in sub_leaves)
        nb = sum(l.startswith("BAC_") for l in sub_leaves)
        ra = tot_arc - na
        rb = tot_bac - nb
        # ¿Esta rama separa limpiamente el 100% de Archaea del 100% de Bacteria?
        if (na == tot_arc and nb == 0) or (nb == tot_bac and na == 0):
            domain_monophyletic = True
        # Clado mixto soportado: ambos lados de la bipartición mezclan Archaea y Bacteria
        if na > 0 and nb > 0 and ra > 0 and rb > 0:
            mixed_clades_80 += 1
            if na <= nb and ra > 0 and nb >= 2:
                arc_in_bac_events += 1
            if nb <= na and rb > 0 and na >= 2:
                bac_in_arc_events += 1

    if tnp_id not in id_map:
        raise ValueError(f"No cross-domain identity summary for tree {tf}")
    im = id_map[tnp_id]
    max_id = float(im["max_cross_domain_pident"])
    if domain_monophyletic and max_id < 65:
        verdict = "Domain_Segregated_Ancient_Homology"
    elif max_id >= 70 or (not domain_monophyletic and mixed_clades_80 >= 2):
        verdict = "Interdomain_HGT_Supported"
    else:
        verdict = "Mixed_or_Moderate_Divergence"

    rows.append({
        "tnp_id": tnp_id,
        "tree_arc": tot_arc, "tree_bac": tot_bac,
        "max_cross_id": max_id, "med_cross_id": im.get("med_cross_domain_pident", ""),
        "n_arc_ge70_to_bac": im.get("n_arc_prots_ge70_to_bac", 0),
        "domain_monophyletic_ufboot80": "TRUE" if domain_monophyletic else "FALSE",
        "supported_mixed_clades_ufboot80": mixed_clades_80,
        "verdict": verdict
    })
    print(f"  {tnp_id:10s} | Arc={tot_arc:2d}, Bac={tot_bac:2d} | max_id={max_id:5.1f}% (>=70%:{im['n_arc_prots_ge70_to_bac']:>3s}) | mono_domains={str(domain_monophyletic):5s} | mixed_UFBoot80={mixed_clades_80:2d} | {verdict}")

out_tsv = os.path.join(BASE_DIR, "top12_shared_tnp_hgt_phylogeny_verdicts.tsv")
if rows:
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
print(f"\nSaved shared Tnp HGT verdicts -> {out_tsv}")
