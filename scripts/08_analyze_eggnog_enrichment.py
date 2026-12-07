#!/usr/bin/env python3
"""
================================================================================
08_analyze_eggnog_enrichment.py — Enriquecimiento funcional y catálogo curado MGE
================================================================================
Clase / Ruta B (Anotación funcional con fondo completo y pruebas de Fisher):
  Un error muy frecuente en genómica comparativa es reportar solo el porcentaje
  de categorías COG o Pfam entre genes duplicados ("el 15% son categoría K") sin
  comparar contra el fondo del proteoma en copia única. Además, en bases como
  COG/eggNOG muchas transposasas caen revueltas dentro de L (replicación y
  reparación) o K (transcripción), y por otro lado los reguladores
  transcripcionales HTH genéricos a veces se confunden con dominios HTH de
  transposasas si se usan filtros laxos.

  Este script resuelve ambos problemas de raíz:
    1. Integra los 16 bloques anotados por eggNOG-mapper (`sge_05_eggnog_opt3.sh`)
       con los conteos por clúster global al 40% de las 978 especies Option 3.
    2. Aplica un lexicón curado de dominios Pfam (`PFAM_TNP_RE` y
       `PFAM_STRICT_TNP_RE`) que separa limpiamente los Elementos Genéticos
       Móviles (`MGE_curated`: transposasas, elementos IS, integrasas,
       recombinasas, relaxasas/T4SS y proteínas fágicas) EXCLUYENDO a propósito
       los reguladores transcripcionales HTH genéricos y las proteínas de
       partición plasmídica (ParA/ParB).
    3. Corre pruebas exactas de Fisher (una cola enriquecida, una cola
       empobrecida y dos colas) con corrección BH-FDR y log2(Odds Ratio) con
       corrección de Haldane-Anscombe (+0.5) comparando cuatro estratos de
       duplicación (`dup40`, `dup70`, `dup90` y `outlier_dup`) contra el fondo
       en copia única (`singlecopy`) en tres niveles: COG, Pfam y KEGG KO.
    4. Exporta el catálogo completo de representantes globales MGE curados para
       que el script `14_full_pfam_mge_ablation.py` realice la ablación completa.

Criterios de selección y decisiones metodológicas:
  - Universo de evaluación: todos los clústeres globales al 40% con >= 2
    proteínas en Option 3 (los sin hit en eggNOG se contabilizan explícitamente
    como `Unannotated` para no inflar artificialmente los porcentajes anotados)
    más los huérfanos muestreados que recibieron anotación.
  - Umbrales mínimos de conteo en el grupo de prueba (`min_fg`) para evitar
    dominios rarísimos con Odds Ratios ruidosos: `min_fg = 5` en COG, y
    `min_fg = 20` en Pfam y KEGG KO.
  - Consolidación de Pfam de transposasas: todos los dominios estrictos de
    transposasas (`PFAM_STRICT_TNP_RE`) se consolidan en la etiqueta única
    `Transposase_IS_consolidated` para evitar listas redundantes (DDE_Tnp_1,
    DDE_Tnp_4, rve, etc.) en la Figura 3b.

Archivos de entrada (Inputs en `<work_dir>/eggnog_opt3/`):
  - `opt3_global40_cluster_summary.tsv` (generado por el script 04).
  - `egg_chunk_01..16.emapper.annotations` (generados por `sge_05_eggnog_opt3.sh`).

Archivos de salida (Outputs en `<work_dir>/functional_enrichment/`):
  - 12 tablas de enriquecimiento:
      `enrichment_{dup40,dup70,dup90,outlier_dup}_vs_singlecopy_{COG,PFAM,KO}.tsv`
      Columnas: `category`, `fg_count`, `bg_count`, `fg_pct`, `bg_pct`,
      `odds_ratio`, `log2_or`, `p_enriched`, `p_depleted`, `p_twosided`,
      `fdr_enriched`, `fdr_twosided`.
  - `curated_mge_global40_reps.tsv`: catálogo de los representantes globales al
    40% clasificados como MGE curados (`is_mge_curated`, `is_strict_tnp`, COG,
    Pfams y descripción), insumo directo del script 14.

Uso:
  python3 scripts/08_analyze_eggnog_enrichment.py <work_dir>
================================================================================
"""

import csv
import glob
import math
import os
import re
import sys
from collections import Counter, defaultdict
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

WORK_DIR   = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("WORK_DIR", "results")
EGGNOG_DIR = os.path.join(WORK_DIR, "eggnog_opt3")
OUT_DIR    = os.path.join(WORK_DIR, "functional_enrichment")
os.makedirs(OUT_DIR, exist_ok=True)

# ------------------------------------------------------------------------------
# Lexicón curado de dominios Pfam de elementos móviles (MGE):
# Ojo: deliberadamente EXCLUYE reguladores transcripcionales HTH genéricos
# (como HTH_1, HTH_3, ArsR, MarR) y proteínas de mantenimiento/partición
# plasmídica (ParA/ParB), para que `MGE_curated` capture estrictamente
# transposasas, elementos IS, integrasas, recombinasas, sistemas conjugativos y fagos.
# ------------------------------------------------------------------------------
PFAM_TNP_RE = re.compile(
    r"^(DDE_Tnp.*|DDE_[0-9]+|Transposase.*|.*_Tnp(_.*)?|Tnp[A-Z0-9_]*|"
    r"HTH_Tnp.*|HTH_OrfB.*|OrfB_IS605|OrfB_Zn_ribbon|DEDD_Tnp.*|Y1_Tnp|"
    r"IstB_IS21|DUF772|DUF4096|DUF4158|DUF3501|rve|rve_[0-9]+|Phage_integrase|"
    r"Phage_int_SAM.*|Int_C.*|Recombinase|Resolvase|Mu_transposase|IS[0-9]+.*|"
    r"Relaxase|Mob_Pre|MobA_MobL|MobC|T4SS.*|VirB.*|Tra[A-Z0-9_]+|Phage_.*)$",
    re.IGNORECASE,
)

# Subconjunto más estricto (solo transposasas/IS) para consolidar la Figura 3b
PFAM_STRICT_TNP_RE = re.compile(
    r"^(DDE_Tnp.*|DDE_[0-9]+|Transposase.*|.*_Tnp(_.*)?|Tnp[A-Z0-9_]*|"
    r"HTH_Tnp.*|HTH_OrfB.*|OrfB_IS605|OrfB_Zn_ribbon|DEDD_Tnp.*|Y1_Tnp|"
    r"IstB_IS21|rve|rve_[0-9]+|Mu_transposase|IS[0-9]+.*)$",
    re.IGNORECASE,
)

def classify_mge_pfam(pfams_str, cog_cat, has_tnp_hit):
    pfams = [p.strip() for p in pfams_str.split(",") if p.strip() and p.strip() != "-"]
    is_strict_tnp = has_tnp_hit or any(PFAM_STRICT_TNP_RE.match(p) for p in pfams)
    is_mge = is_strict_tnp or ("X" in cog_cat) or any(PFAM_TNP_RE.match(p) for p in pfams)
    return is_mge, is_strict_tnp, pfams

# ------------------------------------------------------------------------------
# PASO 1: Cargar el resumen de clústeres globales al 40% en las 978 especies
# ------------------------------------------------------------------------------
cluster_info = {}
with open(os.path.join(EGGNOG_DIR, "opt3_global40_cluster_summary.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        cluster_info[r["global_rep_id"]] = {
            "total": int(r["opt3_total_prots"]),
            "n_sp": int(r["opt3_n_species"]),
            "sc": int(r["opt3_singlecopy_prots"]),
            "dup40": int(r["opt3_dup40_prots"]),
            "dup70": int(r["opt3_dup70_prots"]),
            "dup90": int(r["opt3_dup90_prots"]),
            "out_dup": int(r["opt3_outlier_dup_prots"]),
            "tnp_hits": int(r["opt3_tnp_prots"]),
        }
print(f"[1] Loaded {len(cluster_info)} Option 3 global 40% clusters")

# ------------------------------------------------------------------------------
# PASO 2: Leer los 16 archivos `.emapper.annotations` (columnas clave: 6=COG,
# 7=descripción, 8=nombre preferido, 11=KEGG_ko, 20=PFAMs)
# ------------------------------------------------------------------------------
annots = {}
chunk_files = sorted(glob.glob(os.path.join(EGGNOG_DIR, "egg_chunk_*.emapper.annotations")))
print(f"[2] Reading {len(chunk_files)} eggNOG-mapper annotation files...")
for cf in chunk_files:
    with open(cf) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 21:
                continue
            q = parts[0]
            annots[q] = {
                "cog": parts[6],
                "desc": parts[7],
                "pref": parts[8],
                "ko": parts[11],
                "pfams": parts[20],
            }
print(f"    Loaded {len(annots)} annotated cluster representatives")

# ------------------------------------------------------------------------------
# PASO 3: Función de prueba exacta de Fisher + corrección BH-FDR
# Construye tablas 2x2 [[a, b], [c, d]] comparando cada categoría en el estrato
# duplicado (foreground) contra copia única (background). Usamos corrección de
# Haldane-Anscombe (+0.5) en `log2_or` para evitar log(0) o infinitos.
# ------------------------------------------------------------------------------
def run_enrichment_table(cat_counts_fg, cat_counts_bg, total_fg, total_bg, min_fg=5):
    rows = []
    for cat, a in cat_counts_fg.items():
        if a < min_fg:
            continue
        b = cat_counts_bg.get(cat, 0)
        c = max(total_fg - a, 0)
        d = max(total_bg - b, 0)
        odds, p_two = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        _, p_enr    = fisher_exact([[a, b], [c, d]], alternative="greater")
        _, p_dep    = fisher_exact([[a, b], [c, d]], alternative="less")
        # Haldane-Anscombe corrected log2(OR) for stability
        or_corr = ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
        rows.append({
            "category": cat,
            "fg_count": a,
            "bg_count": b,
            "fg_pct": round(100.0 * a / total_fg, 3) if total_fg else 0,
            "bg_pct": round(100.0 * b / total_bg, 3) if total_bg else 0,
            "odds_ratio": round(odds, 4) if math.isfinite(odds) else 9999.0,
            "log2_or": round(math.log2(or_corr), 4),
            "p_enriched": p_enr,
            "p_depleted": p_dep,
            "p_twosided": p_two,
        })
    if not rows:
        return rows
    p_enrs = [r["p_enriched"] for r in rows]
    p_twos = [r["p_twosided"] for r in rows]
    fdr_enr = multipletests(p_enrs, method="fdr_bh")[1]
    fdr_two = multipletests(p_twos, method="fdr_bh")[1]
    for r, fe, ft in zip(rows, fdr_enr, fdr_two):
        r["fdr_enriched"] = fe
        r["fdr_twosided"] = ft
    rows.sort(key=lambda r: (r["fdr_enriched"], -r["log2_or"]))
    return rows

# Accumulators for COG (protein-weighted and cluster-level), Pfam (consolidated Tnp), and KO
for tier_name, fg_key in [("dup40", "dup40"), ("dup70", "dup70"), ("dup90", "dup90"), ("outlier_dup", "out_dup")]:
    cog_fg, cog_bg = Counter(), Counter()
    pf_fg, pf_bg = Counter(), Counter()
    ko_fg, ko_bg = Counter(), Counter()
    tot_fg = tot_bg = 0

    for rep, info in cluster_info.items():
        # Only include clusters present in our annotated universe (all >=2-prot clusters + sampled orphans)
        # Note: unannotated clusters with no eggNOG hit still belong to "Unannotated/Unclassified" if queried!
        # Here we restrict to annotated clusters OR track Unannotated explicitly for >=2-prot clusters.
        if info["total"] < 2 and rep not in annots:
            continue
        w_fg = info[fg_key]
        w_bg = info["sc"]
        tot_fg += w_fg
        tot_bg += w_bg

        an = annots.get(rep)
        if an is None:
            cog_fg["Unannotated"] += w_fg
            cog_bg["Unannotated"] += w_bg
            continue

        is_mge, is_tnp, pfams = classify_mge_pfam(an["pfams"], an["cog"], info["tnp_hits"] > 0)
        if is_mge:
            cog_fg["MGE_curated"] += w_fg
            cog_bg["MGE_curated"] += w_bg
        else:
            cog_raw = an["cog"]
            if not cog_raw or cog_raw == "-":
                cog_fg["S_or_Unclassified"] += w_fg
                cog_bg["S_or_Unclassified"] += w_bg
            else:
                for ch in cog_raw:
                    if ch.isalpha():
                        cog_fg[ch] += w_fg
                        cog_bg[ch] += w_bg

        # Consolidated Pfam: collapse all strict transposase Pfams into single "Transposase_IS_consolidated"
        if is_tnp:
            pf_fg["Transposase_IS_consolidated"] += w_fg
            pf_bg["Transposase_IS_consolidated"] += w_bg
        else:
            for p in set(pfams):
                pf_fg[p] += w_fg
                pf_bg[p] += w_bg

        # KEGG KOs
        kos = [k.replace("ko:", "").strip() for k in an["ko"].split(",") if k.strip() and k.strip() != "-"]
        for k in set(kos):
            ko_fg[k] += w_fg
            ko_bg[k] += w_bg

    for level_lbl, fg_c, bg_c, min_c in [
        ("COG", cog_fg, cog_bg, 5),
        ("PFAM", pf_fg, pf_bg, 20),
        ("KO", ko_fg, ko_bg, 20),
    ]:
        tbl = run_enrichment_table(fg_c, bg_c, tot_fg, tot_bg, min_fg=min_c)
        out_p = os.path.join(OUT_DIR, f"enrichment_{tier_name}_vs_singlecopy_{level_lbl}.tsv")
        if tbl:
            with open(out_p, "w", newline="") as out:
                w = csv.DictWriter(out, fieldnames=list(tbl[0].keys()), delimiter="\t")
                w.writeheader()
                w.writerows(tbl)
        if level_lbl == "COG":
            print(f"\n=== COG ENRICHMENT: {tier_name} (n={tot_fg}) vs Single-Copy (n={tot_bg}) ===")
            for r in tbl[:12]:
                print(f"  {r['category']:18s} | fg={r['fg_pct']:6.2f}% vs bg={r['bg_pct']:6.2f}% | log2OR={r['log2_or']:+6.2f} | FDR={r['fdr_enriched']:.2e}")

# Save curated MGE cluster IDs list for full MGE ablation test in R
mge_reps_out = os.path.join(OUT_DIR, "curated_mge_global40_reps.tsv")
with open(mge_reps_out, "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["global_rep_id", "is_mge_curated", "is_strict_tnp", "cog", "pfams", "desc"])
    for rep, an in annots.items():
        info = cluster_info.get(rep, {"tnp_hits": 0})
        is_mge, is_tnp, _ = classify_mge_pfam(an["pfams"], an["cog"], info["tnp_hits"] > 0)
        if is_mge:
            w.writerow([rep, "TRUE", "TRUE" if is_tnp else "FALSE", an["cog"], an["pfams"], an["desc"]])
print(f"\nSaved curated MGE cluster list -> {mge_reps_out}")
