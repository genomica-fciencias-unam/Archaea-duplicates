#!/usr/bin/env python3
"""
================================================================================
10_analyze_hgt_layer3_trees.py — Capa 3 de HGT: Validación filogenética (IQ-TREE 3)
================================================================================
Clase / Ruta B (La prueba de oro: topología de árboles génicos ML):
  Las búsquedas por similitud (Capa 1) y la señal composicional (Capa 2) son
  muy rápidas y cubren decenas de miles de genes, pero el estándar de oro para
  distinguir parálogos (duplicación endógena) de xenólogos (adquisición por HGT)
  es la topología de árboles filogenéticos de máxima verosimilitud (ML).

  Aquí implementamos el criterio topológico operacional de Treangen & Rocha
  (2011, PLoS Genet 7:e1001284) sobre los 300 árboles ML de familias multicopia
  no-transposasa construidos con MAFFT + trimAl + IQ-TREE 3 (`LG+G`, 1,000
  réplicas de UFBoot) mediante `sge_07_hgt_layer3_iqtree.sh`.

Criterios de selección y clasificación topológica por par intragenómico (A1, A2):
  En cada árbol enraizado por punto medio (`midpoint_root`), evaluamos hasta 15
  pares intragenómicos no ordenados por genoma y familia (el tope de 15 evita
  que una sola familia gigante domine el conteo global). Para cada par (A1, A2)
  del genoma A calculamos su ancestro común más reciente (MRCA):
    1. `Paralog_Monophyletic_Species`: el clado MRCA contiene exclusivamente
       hojas del mismo genoma A (duplicación específica de especie / in-parálogo).
    2. `Paralog_Lineage_Coherent`: todas las hojas del MRCA pertenecen al mismo
       género, familia u orden GTDB que A (duplicación coherente con el linaje).
    3. `Xenolog_Supported_HGT`: A1 y A2 NO caen dentro del mismo linaje de A Y
       al menos una copia está anidada dentro de un clado donador fuertemente
       soportado (`UFBoot >= 80%`) que contiene `>= 2` hojas ajenas al genoma A,
       todas (100%) de una clase GTDB distinta a la de A y taxonómicamente
       homogéneas (`>= 80%` de una misma clase donadora dominante).
    4. `Paralog_Same_Class`: no cumple xenología soportada y todas las hojas
       del MRCA siguen perteneciendo a la misma clase GTDB de A.
    5. `Deep_or_Ambiguous`: el MRCA abarca múltiples clases sin soporte fuerte
       de anidamiento xenólogo (`UFBoot < 80%` o duplicación ancestral profunda).

Archivos de entrada (Inputs):
  - `<work_dir>/master_archaea_metrics.tsv` (taxonomía GTDB de cada GCF_ID).
  - `<work_dir>/hgt_layer3_trees/selected_300_families.tsv` (manifiesto de estratos).
  - `<work_dir>/hgt_layer3_trees/trees/*.treefile` (árboles ML de IQ-TREE 3).

Archivos de salida (Outputs en `<work_dir>/hgt_results/`):
  - `layer3_iqtree_paralog_vs_xenolog_pairs.tsv`
      Una fila por par intragenómico evaluado: `family`, `stratum` (`40_only`,
      `70_tier`, `90_tier`), `GCF_ID`, `class`, `copy1`, `copy2`,
      `n_mrca_species`, `call` y `inferred_donor_class`. En consola también se
      imprime la razón resuelta `Xenolog / (Paralog + Xenolog)` por estrato.

Uso:
  python3 scripts/10_analyze_hgt_layer3_trees.py <work_dir>
================================================================================
"""

import csv
import glob
import os
import sys
from collections import Counter, defaultdict
from Bio import Phylo

WORK_DIR = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("WORK_DIR", "results")
TREE_DIR = os.path.join(WORK_DIR, "hgt_layer3_trees/trees")
MANIFEST = os.path.join(WORK_DIR, "hgt_layer3_trees/selected_300_families.tsv")
MASTER   = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
OUT_DIR  = os.path.join(WORK_DIR, "hgt_results")
os.makedirs(OUT_DIR, exist_ok=True)

# ------------------------------------------------------------------------------
# PASO 1: Cargar la taxonomía GTDB y el manifiesto de las 300 familias
# ------------------------------------------------------------------------------
tax = {}
with open(MASTER) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        tax[r["GCF_ID"]] = {
            "phylum": r["phylum"], "class": r["class"], "order": r["order"],
            "family": r["family"], "genus": r["genus"], "species": r["species"]
        }

# Manifiesto con el estrato de origen (`40_only`, `70_tier`, `90_tier`) de cada árbol
manifest = {}
with open(MANIFEST) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        prefix = f"fam_{int(r['fam_idx']):03d}_{r['global_rep_id']}"
        manifest[prefix] = r

def midpoint_root_with_support(tree):
    # Bootstrap support belongs to an edge (a split), not to its child node.
    # Keep the same support when the midpoint root reverses an edge.
    tips = frozenset(leaf.name for leaf in tree.get_terminals())
    support_by_side = {}
    for clade in tree.get_nonterminals():
        if clade is tree.root:
            continue
        support = clade.confidence
        if support is None and clade.name:
            try:
                support = float(clade.name.split("/")[0])
            except ValueError:
                continue
        if support is not None:
            side = frozenset(leaf.name for leaf in clade.get_terminals())
            support_by_side[side] = support
            support_by_side[tips - side] = support

    tree.root_at_midpoint()
    for clade in tree.get_nonterminals():
        side = frozenset(leaf.name for leaf in clade.get_terminals())
        clade.confidence = support_by_side.get(side)


def is_nested_in_foreign_clade(leaf, parents, focal_gcf, focal_class, min_boot=80.0):
    """
    Sube desde `leaf_node` hacia la raíz buscando un ancestro con UFBoot >= 80%
    cuyas otras hojas (excluyendo `focal_gcf`) sean >= 2, pertenezcan 100% a
    clases GTDB distintas de `focal_class` y tengan homogeneidad >= 80% en una
    clase donadora dominante (anidamiento filogenético fuerte en clado foráneo).
    """
    curr = parents.get(leaf)
    while curr in parents:
        sup = curr.confidence
        if sup is not None and sup >= min_boot:
            other_classes = []
            for lf in curr.get_terminals():
                g = "_".join(lf.name.split("_")[:2])
                if g == focal_gcf:
                    continue
                c = tax.get(g, {}).get("class", "")
                if c:
                    other_classes.append(c)
            if len(other_classes) >= 2 and all(c != focal_class for c in other_classes):
                # Exigimos clado donador homogéneo (>=80% de una misma clase foránea)
                dom_cls, cnt = Counter(other_classes).most_common(1)[0]
                if cnt / len(other_classes) >= 0.8:
                    return True, dom_cls, sup
        curr = parents[curr]
    return False, None, None

# ------------------------------------------------------------------------------
# PASO 2: Recorrer cada árbol ML terminado, enraizar en punto medio y clasificar
# cada par intragenómico (tope de 15 pares por genoma y familia)
# ------------------------------------------------------------------------------
tree_files = sorted(glob.glob(os.path.join(TREE_DIR, "*.treefile")))
print(f"[1] Found {len(tree_files)} completed IQ-TREE 3 trees")

pair_rows = []
tier_counts = defaultdict(Counter)
fam_evaluated = 0

for tf in tree_files:
    prefix = os.path.basename(tf).replace(".treefile", "")
    minfo = manifest.get(prefix)
    if not minfo:
        continue
    stratum = minfo["tier_stratum"]
    tree = Phylo.read(tf, "newick")
    # Match TreeSwift’s right-to-left traversal before applying the 15-pair cap.
    leaves = list(reversed(tree.get_terminals()))
    try:
        midpoint_root_with_support(tree)
    except (ValueError, TypeError, UnboundLocalError) as exc:
        raise ValueError(f"Cannot midpoint-root tree {tf}: {exc}") from exc

    fam_evaluated += 1
    parents = {child: parent for parent in tree.find_clades() for child in parent.clades}
    by_gcf = defaultdict(list)
    for lf in leaves:
        if lf.name:
            g = "_".join(lf.name.split("_")[:2])
            by_gcf[g].append(lf)

    for gcf, lnodes in by_gcf.items():
        if len(lnodes) < 2 or gcf not in tax:
            continue
        t_g = tax[gcf]
        # Evaluate all unordered pairs in this genome (cap at 15 pairs per genome per family to prevent one huge family dominating)
        pairs_here = []
        for i in range(len(lnodes)):
            for j in range(i + 1, len(lnodes)):
                pairs_here.append((lnodes[i], lnodes[j]))
        for n1, n2 in pairs_here[:15]:
            mrca = tree.common_ancestor(n1, n2)
            mrca_leaves = [lf.name for lf in mrca.get_terminals() if lf.name]
            mrca_gcfs = {"_".join(l.split("_")[:2]) for l in mrca_leaves}
            mrca_genera  = {tax[g]["genus"]  for g in mrca_gcfs if g in tax}
            mrca_families = {tax[g]["family"] for g in mrca_gcfs if g in tax}
            mrca_orders  = {tax[g]["order"]  for g in mrca_gcfs if g in tax}
            mrca_classes = {tax[g]["class"]  for g in mrca_gcfs if g in tax}

            # 1) Strict monophyletic/sister in-paralog (same genome, genus, family, or order)
            if len(mrca_gcfs) == 1:
                call = "Paralog_Monophyletic_Species"
                donor = ""
            elif len(mrca_genera) == 1 or len(mrca_families) == 1 or len(mrca_orders) == 1:
                call = "Paralog_Lineage_Coherent"
                donor = ""
            else:
                # Check if either copy is nested in a strongly supported foreign class clade
                f1, d1, s1 = is_nested_in_foreign_clade(n1, parents, gcf, t_g["class"], min_boot=80.0)
                f2, d2, s2 = is_nested_in_foreign_clade(n2, parents, gcf, t_g["class"], min_boot=80.0)
                if f1 or f2:
                    call = "Xenolog_Supported_HGT"
                    donor = d1 if f1 else d2
                elif len(mrca_classes) == 1:
                    call = "Paralog_Same_Class"
                    donor = ""
                else:
                    call = "Deep_or_Ambiguous"
                    donor = ""

            tier_counts[stratum][call] += 1
            tier_counts["ALL"][call] += 1
            pair_rows.append({
                "family": prefix, "stratum": stratum, "GCF_ID": gcf,
                "class": t_g["class"], "copy1": n1.name, "copy2": n2.name,
                "n_mrca_species": len(mrca_gcfs), "call": call, "inferred_donor_class": donor
            })

out_pairs = os.path.join(OUT_DIR, "layer3_iqtree_paralog_vs_xenolog_pairs.tsv")
if pair_rows:
    with open(out_pairs, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

print(f"\n=== PHASE 4 LAYER 3: PHYLOGENETIC PARALOG vs XENOLOG SUMMARY ({fam_evaluated} ML trees, {len(pair_rows)} pairs) ===")
for st in ["40_only", "70_tier", "90_tier", "ALL"]:
    c = tier_counts[st]
    tot = sum(c.values())
    if tot == 0:
        continue
    par_strict = c["Paralog_Monophyletic_Species"] + c["Paralog_Lineage_Coherent"]
    par_cls    = par_strict + c["Paralog_Same_Class"]
    xen        = c["Xenolog_Supported_HGT"]
    amb        = c["Deep_or_Ambiguous"]
    # Among resolved pairs (par_cls + xen):
    res = par_cls + xen
    print(f"  {st:8s} | pairs={tot:5d} | Paralog(strict)={100*par_strict/tot:5.1f}% | Paralog(class)={100*par_cls/tot:5.1f}% | Xenolog(UFBoot>=80)={100*xen/tot:5.1f}% | Deep/Ambig={100*amb/tot:5.1f}% || Resolved Xenolog/(Par+Xen)={100*xen/res if res else 0:5.1f}%")
