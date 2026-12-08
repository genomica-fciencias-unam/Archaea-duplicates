#!/usr/bin/env python3
"""
================================================================================
18_species_pangenomes.py — Pangenomas intra-especie (Top 10 especies, 304 genomas)
================================================================================
Clase / Ruta A (Validación intra-especie y partición Core vs. Accesorio):
  En la Etapa 1 dereplicamos los 1,829 genomas a 1 representante por especie
  GTDB para hacer estadística filogenética limpia. Aquí nos hacemos dos
  preguntas complementarias usando precisamente las cepas múltiples que
  quedaron dentro de las especies mejor muestreadas:
    1. ¿Qué tan estable es la fracción de duplicados (40%, 70%, 90%) entre
       distintas cepas de una misma especie? Si el coeficiente de variación (CV)
       es bajo al 40%, confirmamos que elegir 1 representante captura bien la
       arquitectura genómica de la especie; si es mayor al 90%, refleja
       expansiones recientes específicas de cepa.
    2. ¿Dónde viven los genes duplicados dentro del pangenoma de la especie:
       en el genoma núcleo (Core) o en el genoma accesorio (Shell + Cloud)?
       Si los duplicados recientes (>=90% no-transposasa) se concentran de
       forma abrumadora en el genoma accesorio/nube, eso respalda que nacen por
       dinámica móvil/HGT y sufren alto recambio poblacional.

Criterios de selección y decisiones metodológicas:
  1. Selección de especies:
     Se toman las 10 especies GTDB con mayor número de genomas en nuestra tabla
     maestra (>= 13 cepas por especie; 304 genomas en total).
  2. Construcción del pangenoma por especie:
     `mmseqs easy-cluster --min-seq-id 0.50 -c 0.7 --cov-mode 0`
     (50% de identidad y 70% de cobertura bidireccional para agrupar familias
     de ortólogos intra-especie sin colapsar superfamilias lejanas).
  3. Definición de compartimentos del pangenoma (por fracción de cepas `occ`):
     - `Core`: presente en >= 95% de las cepas de la especie.
     - `Shell`: presente en >= 15% y < 95% de las cepas.
     - `Cloud`: presente en < 15% de las cepas.
     El pangenoma accesorio es la unión `Shell + Cloud` (< 95% de las cepas).
  4. Prueba estadística formal (Fisher exacto de una cola):
     Para cada especie comparamos proteínas duplicadas al >=90% EXCLUYENDO
     transposasas (`Dup90`) contra proteínas en copia única (`SingleCopy`),
     probando enriquecimiento en el compartimento accesorio (`alternative="greater"`).
     Excluir transposasas evita que el enriquecimiento sea trivialmente un
     efecto de elementos IS.

Archivos de entrada (Inputs):
  - `<work_dir>/master_archaea_metrics.tsv` (para elegir el Top 10 y calcular CV).
  - `<isra_base>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
  - `<isra_base>/MMseqs_Analysis/individual/id{40,70,90}/<GCF>_proteins_named_mmid{40,70,90}_cluster.tsv`
  - `<isra_base>/Genomas_ref_Archaea/GenomasCompletos/prodigal_results/<GCF>_proteins_named.faa.gz`

Archivos de salida (Outputs en `<work_dir>/pangenomes_top10/`):
  - `top10_species_pangenome_summary.tsv`
      Una fila por especie del Top 10 con: `n_strains`, mediana/DE/CV de
      duplicación al 40% y 90%, tamaño de pangenoma (`core/shell/cloud_fams`),
      % accesorio y % nube para cada categoría (`SingleCopy`, `Dup40_only`,
      `Dup70_only`, `Dup90`, `Tnp`), y el Odds Ratio + p-valor de Fisher.

Uso:
  python3 scripts/18_species_pangenomes.py <isra_base> <work_dir>
================================================================================
"""

import csv
import gzip
import os
import statistics
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from scipy.stats import fisher_exact

ISRA_BASE = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("ARCHAEA_DATA_DIR", "data")
WORK_DIR  = sys.argv[2] if len(sys.argv) >= 3 else os.environ.get("WORK_DIR", "results")

MASTER_TSV = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
MMSEQS_IND = os.path.join(ISRA_BASE, "MMseqs_Analysis/individual")
PRODIGAL   = os.path.join(ISRA_BASE, "Genomas_ref_Archaea/GenomasCompletos/prodigal_results")
TNP_BEST   = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")

OUT_DIR = os.path.join(WORK_DIR, "pangenomes_top10")
os.makedirs(OUT_DIR, exist_ok=True)

# ------------------------------------------------------------------------------
# PASO 1: Identificar las 10 especies GTDB con más genomas muestreados
# ------------------------------------------------------------------------------
sp_genomes = defaultdict(list)
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["species"] and r["species"] != "":
            sp_genomes[r["species"]].append(r)

multistrain_species = [(sp, rows) for sp, rows in sp_genomes.items() if len(rows) >= 2]
top10 = sorted(multistrain_species, key=lambda kv: -len(kv[1]))[:10]
if not top10:
    sys.exit("Pangenome analysis requires at least one species with two or more strains.")
print(f"[1] Top 10 well-sampled GTDB species (total {sum(len(v) for _, v in top10)} genomes):")
for sp, lst in top10:
    print(f"    {sp:32s}: n={len(lst)} ({lst[0]['class']})")

# Cargamos las transposasas presentes en los 304 genomas del Top 10 para
# analizarlas como categoría aparte (sin contaminar Dup90 no-transposasa).
top10_gcfs = {r["GCF_ID"] for _, lst in top10 for r in lst}
tnp_prots = set()
with open(TNP_BEST) as f:
    for line in f:
        pid = line.split("\t", 1)[0]
        if "_".join(pid.split("_")[:2]) in top10_gcfs:
            tnp_prots.add(pid)

# ------------------------------------------------------------------------------
# PASO 2: Para cada especie del Top 10:
#   a) Calculamos dispersión (mediana, DE, CV) de la duplicación entre cepas.
#   b) Asignamos a cada proteína su nivel más alto de duplicación intragenómica.
#   c) Corremos MMseqs2 (50% id, 70% cov) sobre todas las cepas para armar el
#      pangenoma y particionar en Core (>=95%), Shell (15-95%) y Cloud (<15%).
#   d) Probamos enriquecimiento en Accesorio (Shell+Cloud) con Fisher exacto.
# ------------------------------------------------------------------------------
summary_rows = []
for sp, lst in top10:
    n_strains = len(lst)
    gcfs = [r["GCF_ID"] for r in lst]

    # Estabilidad intra-especie de la fracción de copias en exceso (N-1 %)
    p40 = [float(r["pct_ex40"]) for r in lst]
    p70 = [float(r["pct_ex70"]) for r in lst]
    p90 = [float(r["pct_ex90"]) for r in lst]
    cv40 = (statistics.stdev(p40) / statistics.mean(p40)) if statistics.mean(p40) > 0 else 0
    cv90 = (statistics.stdev(p90) / statistics.mean(p90)) if statistics.mean(p90) > 0 else 0

    # Mapa proteína -> estrato máximo intragenómico (0=copia única, 40, 70, 90)
    prot_tier = {}
    for gcf in gcfs:
        for tval, tstr in ((40, "40"), (70, "70"), (90, "90")):
            p = os.path.join(MMSEQS_IND, f"id{tstr}", f"{gcf}_proteins_named_mmid{tstr}_cluster.tsv")
            cls = defaultdict(list)
            with open(p) as f:
                for line in f:
                    rep, mem = line.rstrip("\n").split("\t")[:2]
                    cls[rep].append(mem)
            for rep, mems in cls.items():
                if len(mems) >= 2:
                    for m in mems:
                        prot_tier[m] = tval
                elif tval == 40:
                    for m in mems:
                        prot_tier[m] = 0

    # Agrupamiento pangenómico por especie en carpeta temporal (se borra al terminar)
    with tempfile.TemporaryDirectory() as tmpd:
        all_faa = os.path.join(tmpd, "all.faa")
        with open(all_faa, "w") as out:
            for gcf in gcfs:
                faa_gz = os.path.join(PRODIGAL, f"{gcf}_proteins_named.faa.gz")
                with gzip.open(faa_gz, "rt") as fin:
                    out.write(fin.read())
        pref = os.path.join(tmpd, "pan")
        subtmp = os.path.join(tmpd, "mmtmp")
        os.makedirs(subtmp, exist_ok=True)
        subprocess.run([
            "mmseqs", "easy-cluster", all_faa, pref, subtmp,
            "--min-seq-id", "0.50", "-c", "0.7", "--cov-mode", "0", "--threads", "4"
        ], stdout=subprocess.DEVNULL, check=True)

        pan_clusters = defaultdict(list)
        with open(pref + "_cluster.tsv") as f:
            for line in f:
                rep, mem = line.rstrip("\n").split("\t")[:2]
                pan_clusters[rep].append(mem)

    # Partición del pangenoma: calculamos en qué fracción de cepas aparece cada familia
    tier_comp = defaultdict(Counter)  # estrato -> Counter({'Core', 'Shell', 'Cloud'})
    pan_size = len(pan_clusters)
    if not pan_size:
        raise ValueError(f"MMseqs2 returned no pangenome clusters for {sp}")
    n_core_cl = n_shell_cl = n_cloud_cl = 0
    for rep, mems in pan_clusters.items():
        occ = len({"_".join(m.split("_")[:2]) for m in mems}) / n_strains
        if occ >= 0.95:
            comp = "Core"
            n_core_cl += 1
        elif occ >= 0.15:
            comp = "Shell"
            n_shell_cl += 1
        else:
            comp = "Cloud"
            n_cloud_cl += 1
        for m in mems:
            if m in tnp_prots:
                tier_comp["Tnp"][comp] += 1
            else:
                t = prot_tier.get(m, 0)
                if t == 0: tier_comp["SingleCopy"][comp] += 1
                elif t == 40: tier_comp["Dup40_only"][comp] += 1
                elif t == 70: tier_comp["Dup70_only"][comp] += 1
                elif t == 90: tier_comp["Dup90"][comp] += 1

    def acc_pct(k):
        c = tier_comp[k]
        tot = sum(c.values())
        return round(100.0 * (c["Shell"] + c["Cloud"]) / tot, 2) if tot else 0.0

    def cloud_pct(k):
        c = tier_comp[k]
        tot = sum(c.values())
        return round(100.0 * c["Cloud"] / tot, 2) if tot else 0.0

    # Prueba de Fisher de una cola: ¿están los duplicados >=90% (sin Tnp)
    # enriquecidos en el genoma accesorio (Shell+Cloud) respecto a copia única?
    sc_acc = tier_comp["SingleCopy"]["Shell"] + tier_comp["SingleCopy"]["Cloud"]
    sc_cor = tier_comp["SingleCopy"]["Core"]
    d90_acc = tier_comp["Dup90"]["Shell"] + tier_comp["Dup90"]["Cloud"]
    d90_cor = tier_comp["Dup90"]["Core"]
    or_90, p_90 = fisher_exact([[d90_acc, d90_cor], [sc_acc, sc_cor]], alternative="greater")

    row = {
        "species": sp, "class": lst[0]["class"], "n_strains": n_strains,
        "med_pct_ex40": round(statistics.median(p40), 2), "sd_pct_ex40": round(statistics.stdev(p40), 2), "cv_ex40": round(cv40, 3),
        "med_pct_ex90": round(statistics.median(p90), 2), "sd_pct_ex90": round(statistics.stdev(p90), 2), "cv_ex90": round(cv90, 3),
        "pangenome_families": pan_size, "core_fams": n_core_cl, "shell_fams": n_shell_cl, "cloud_fams": n_cloud_cl,
        "sc_accessory_pct": acc_pct("SingleCopy"),
        "dup40_accessory_pct": acc_pct("Dup40_only"),
        "dup70_accessory_pct": acc_pct("Dup70_only"),
        "dup90_accessory_pct": acc_pct("Dup90"),
        "tnp_accessory_pct": acc_pct("Tnp"),
        "sc_cloud_pct": cloud_pct("SingleCopy"),
        "dup90_cloud_pct": cloud_pct("Dup90"),
        "tnp_cloud_pct": cloud_pct("Tnp"),
        "dup90_vs_sc_acc_OR": round(or_90, 2),
        "dup90_vs_sc_acc_p": p_90
    }
    summary_rows.append(row)
    print(f"  {sp:28s} (n={n_strains:2d}) | dup40={row['med_pct_ex40']:4.1f}±{row['sd_pct_ex40']:3.1f}% (CV={row['cv_ex40']:.2f}) | Accessory%: SC={row['sc_accessory_pct']:4.1f}% -> Dup40={row['dup40_accessory_pct']:4.1f}% -> Dup70={row['dup70_accessory_pct']:4.1f}% -> Dup90={row['dup90_accessory_pct']:4.1f}% (OR={row['dup90_vs_sc_acc_OR']}x, p={row['dup90_vs_sc_acc_p']:.1e}) | Tnp={row['tnp_accessory_pct']:4.1f}%")

out_tsv = os.path.join(OUT_DIR, "top10_species_pangenome_summary.tsv")
with open(out_tsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(summary_rows)
print(f"\nSaved pangenome summary -> {out_tsv}")
