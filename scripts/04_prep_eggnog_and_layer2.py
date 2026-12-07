#!/usr/bin/env python3
"""
================================================================================
04_prep_eggnog_and_layer2.py — Preparación de eggNOG-mapper y las 3 capas de HGT
================================================================================
Clase / Ruta B (Arquitectura funcional y parálogos vs. xenólogos):
  Cuando detectamos dos copias parecidas de un gen en el mismo genoma de una
  arquea, hay dos explicaciones evolutivas muy distintas:
    - Parálogos verdaderos: nacieron por duplicación endógena dentro del linaje.
    - Xenólogos: al menos una copia llegó por transferencia horizontal (HGT) o
      viajando de "aventón" (hitchhiking) junto a transposasas / elementos
      móviles (MGE).

  Este script hace todo el trabajo pesado de preparación sobre las 978 especies
  Option 3 en una sola pasada eficiente por los proteomas de Prodigal:
    1. Asigna a cada una de las 2,939,253 proteínas su estrato más alto de
       duplicación intragenómica (`0` = copia única, `40`, `70`, `90`).
    2. Ejecuta directamente la **Capa 2 de HGT (señal composicional y contexto
       genómico)** sobre TODAS las proteínas no-transposasa: desviación de GC
       (`|Delta GC|` respecto a la mediana de genes copia única del hospedero) y
       distancia mínima en ORFs hasta la transposasa más cercana en el mismo
       cóntigo (`<= 5 ORFs`, `<= 10 ORFs`).
    3. Selecciona un panel balanceado de especies para la **Capa 1 de HGT**
       (DIAMOND con exclusión de clado contra eggNOG v5) y divide los FASTAs en
       16 bloques para paralelizar en SGE (`sge_06_hgt_layer1_diamond.sh`).
    4. Mapea las proteínas de Option 3 sobre los clústeres globales al 40%,
       selecciona los representantes a anotar con eggNOG-mapper (16 bloques para
       `sge_05_eggnog_opt3.sh`) para poder hacer pruebas formales de Fisher con
       fondo completo del proteoma.
    5. Selecciona 300 familias multicopia no-transposasa estratificadas (100 por
       estrato) y genera sus FASTAs para la **Capa 3 de HGT** (árboles ML en
       IQ-TREE 3 vía `sge_07_hgt_layer3_iqtree.sh`).

Criterios de selección y decisiones metodológicas:
  - Capa 2 (evitando circularidad): se excluyen las propias transposasas al
    calcular `|Delta GC|` y la fracción de genes a `<= 5 ORFs` de una transposasa
    (obviamente una transposasa estaría a distancia 0 de sí misma).
  - Capa 1 (panel taxonómicamente balanceado): incluye el 100% de las especies
    outlier del NB-GLMM (BH-FDR < 0.05) más hasta 15 especies por cada una de
    las 23 clases GTDB (priorizando genomas cerrados) para evitar que
    Halobacteria opaque al resto; por cada especie se extraen TODAS sus proteínas
    multicopia (>= 40%) más 50 proteínas de copia única al azar como control.
  - Universo eggNOG-mapper: se seleccionan TODOS los clústeres globales al 40%
    con >= 2 proteínas en Option 3 (cubren ~94% de todo el proteoma, incluyendo
    el 100% de las familias duplicadas y el fondo conservado de copia única) más
    una muestra aleatoria de 20,000 huérfanos (singletons) para no sesgar el fondo.
  - Capa 3 (300 árboles filogenéticos ML): familias estrictamente no-transposasa
    (`g_tnp == 0`), presentes en `10 <= opt3_n_species <= 120` y con
    `12 <= opt3_total_prots <= 180` (tamaño ideal para alineamientos limpios y
    filogenia informativa), estratificadas en 100 familias `40_only`
    (`dup40 >= 4`), 100 `70_tier` (`dup70 >= 2`) y 100 `90_tier` (`dup90 >= 2`).

Archivos de entrada (Inputs):
  - `<work_dir>/master_archaea_metrics.tsv`
  - `<work_dir>/stats_results/opt3_nb_outliers_all_vs_notnp.tsv` (lista de outliers)
  - `<isra_base>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
  - `<isra_base>/MMseqs_Analysis/individual/id{40,70,90}/<GCF>_proteins_named_mmid{40,70,90}_cluster.tsv`
  - `<isra_base>/MMseqs_Analysis/global/Archaea_global_id04_{cluster.tsv,rep_seq.fasta}`
  - `<isra_base>/Genomas_ref_Archaea/GenomasCompletos/prodigal_results/<GCF>_proteins_named.faa.gz`

Archivos de salida (Outputs en `<work_dir>`):
  - `hgt_layer2/layer2_compositional_context_by_genome.tsv`: resumen por genoma
    de `med_host_gc`, `|Delta GC|` y % a `<= 5 ORFs` de transposasa por estrato.
  - `hgt_layer1/layer1_query_metadata.tsv` + `l1_chunk_01..16.faa`: metadatos y
    FASTA en 16 partes para DIAMOND Capa 1.
  - `eggnog_opt3/opt3_global40_cluster_summary.tsv` + `egg_chunk_01..16.faa`:
    conteos por clúster global al 40% y representantes en 16 partes para eggNOG.
  - `hgt_layer3_trees/selected_300_families.tsv` + `fam_001..300_*.faa`:
    manifiesto y secuencias miembro de las 300 familias para IQ-TREE 3.

Uso:
  python3 scripts/04_prep_eggnog_and_layer2.py <isra_base> <work_dir>
================================================================================
"""

import csv
import glob
import gzip
import os
import random
import statistics
import sys
from collections import Counter, defaultdict

random.seed(42)

ISRA_BASE = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("ARCHAEA_DATA_DIR", "data")
WORK_DIR  = sys.argv[2] if len(sys.argv) >= 3 else os.environ.get("WORK_DIR", "results")

MASTER_TSV = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
MMSEQS_IND = os.path.join(ISRA_BASE, "MMseqs_Analysis/individual")
GLOBAL_TSV = os.path.join(ISRA_BASE, "MMseqs_Analysis/global/Archaea_global_id04_cluster.tsv")
GLOBAL_REP = os.path.join(ISRA_BASE, "MMseqs_Analysis/global/Archaea_global_id04_rep_seq.fasta")
PRODIGAL   = os.path.join(ISRA_BASE, "Genomas_ref_Archaea/GenomasCompletos/prodigal_results")
GENOMES    = os.path.join(ISRA_BASE, "Genomas_ref_Archaea/GenomasCompletos")
TNP_BEST   = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")

EGGNOG_DIR = os.path.join(WORK_DIR, "eggnog_opt3")
HGT_L1_DIR = os.path.join(WORK_DIR, "hgt_layer1")
HGT_L2_DIR = os.path.join(WORK_DIR, "hgt_layer2")
HGT_L3_DIR = os.path.join(WORK_DIR, "hgt_layer3_trees")
for d in (EGGNOG_DIR, HGT_L1_DIR, HGT_L2_DIR, HGT_L3_DIR):
    os.makedirs(d, exist_ok=True)

# ------------------------------------------------------------------------------
# PASO 1: Cargar las 978 especies principales (Option 3)
# ------------------------------------------------------------------------------
opt3_meta = {}
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["in_opt3_main"] == "TRUE":
            opt3_meta[r["GCF_ID"]] = r
opt3_gcfs = sorted(opt3_meta.keys())
opt3_set = set(opt3_gcfs)
print(f"[1] Loaded {len(opt3_gcfs)} Option 3 species")

# ------------------------------------------------------------------------------
# PASO 2: Cargar las proteínas con mejor hit a transposasas dentro de Option 3
# ------------------------------------------------------------------------------
tnp_prots = set()
with open(TNP_BEST) as f:
    for line in f:
        pid = line.split("\t", 1)[0]
        if "_".join(pid.split("_")[:2]) in opt3_set:
            tnp_prots.add(pid)
print(f"[2] Loaded {len(tnp_prots)} transposase proteins in Option 3 species")

# ------------------------------------------------------------------------------
# PASO 3: Mapear cada proteína de las 978 especies a su nivel máximo de
# duplicación intragenómica (`0` = copia única, `40`, `70`, `90`).
# Como recorremos en orden 40 -> 70 -> 90, cualquier proteína que sea multicopia
# en un umbral superior sobrescribe su etiqueta con el umbral más estricto.
# ------------------------------------------------------------------------------
prot_tier = {}       # pid -> 0, 40, 70, 90
prot_ind40_rep = {}  # pid -> representante intragenómico al 40% (solo multicopia)
prot_ind90_rep = {}  # pid -> representante intragenómico al 90% (solo multicopia)

for gcf in opt3_gcfs:
    for th_val, th_str in ((40, "40"), (70, "70"), (90, "90")):
        path = os.path.join(MMSEQS_IND, f"id{th_str}", f"{gcf}_proteins_named_mmid{th_str}_cluster.tsv")
        cls = defaultdict(list)
        with open(path) as f:
            for line in f:
                rep, mem = line.rstrip("\n").split("\t")[:2]
                cls[rep].append(mem)
        for rep, mems in cls.items():
            if len(mems) >= 2:
                for m in mems:
                    prot_tier[m] = th_val
                    if th_val == 40:
                        prot_ind40_rep[m] = rep
                    elif th_val == 90:
                        prot_ind90_rep[m] = rep
            elif th_val == 40:
                for m in mems:
                    prot_tier[m] = 0

tier_counts = Counter(prot_tier.values())
print(f"[3] Option 3 proteins by highest intragenomic duplication tier: {dict(sorted(tier_counts.items()))}")

# ------------------------------------------------------------------------------
# PASO 4: Capa 2 de HGT (|Delta GC| y distancia en ORFs a transposasa) +
# selección del conjunto balanceado de secuencias para la Capa 1 (DIAMOND).
# Ojo: en la Capa 2 acumulamos estadísticas solo sobre proteínas NO-transposasa
# para eliminar cualquier circularidad, y usamos búsqueda binaria (`bisect`)
# sobre las posiciones de transposasas de cada cóntigo para hacerlo muy rápido.
# ------------------------------------------------------------------------------
print("[4] Computing Phase 4 Layer 2 (Delta GC, distance to Tnp, replicon) across 978 species...")
# Acumuladores por genoma y globales por estrato (evitamos guardar 2.9M filas en RAM)
l2_genome_rows = []
# Estadísticas globales por estrato (estrictamente proteínas NO-transposasa)
pooled_dgc = defaultdict(list)
pooled_dist_orf = defaultdict(list)
pooled_near_tnp5 = Counter()   # a <= 5 ORFs de la transposasa más cercana
pooled_near_tnp10 = Counter()  # a <= 10 ORFs de la transposasa más cercana
pooled_total_nontnp = Counter()

# Conteo total de proteínas multicopia al 40% en las 978 especies
n_mc40_total = sum(v for k, v in tier_counts.items() if k >= 40)
print(f"    Total multicopy40 proteins in 978 species: {n_mc40_total}")

# Diseño del muestreo para la Capa 1 (DIAMOND vs. eggNOG v5 de 21.8M proteínas):
# incluimos TODAS las proteínas multicopia de los outliers NB-GLMM + todas las
# multicopia de hasta 15 especies por cada una de las 23 clases GTDB + 50
# controles de copia única al azar por especie (así mantenemos pares completos).

# Cargamos los outliers NB-GLMM (BH-FDR < 0.05) para cubrirlos al 100% en Capa 1
outlier_gcfs = set()
nb_out_file = os.path.join(WORK_DIR, "stats_results/opt3_nb_outliers_all_vs_notnp.tsv")
if os.path.exists(nb_out_file):
    with open(nb_out_file) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["protein_set"] == "all_proteins_Nm1" and r["is_nb_outlier_fdr05"] == "TRUE":
                outlier_gcfs.add(r["GCF_ID"])
print(f"    Loaded {len(outlier_gcfs)} NB-GLMM FDR outlier species for exhaustive Layer 1 coverage")

# Seleccionamos ~200 especies taxonómicamente balanceadas (23 clases + todos los outliers)
by_class = defaultdict(list)
for g in opt3_gcfs:
    by_class[opt3_meta[g]["class"]].append(g)
l1_species = set(outlier_gcfs)
for cls, glist in sorted(by_class.items()):
    # Hasta 15 especies por clase (priorizando genomas cerrados) para no sobrerrepresentar Halobacteria
    glist_sorted = sorted(glist, key=lambda x: (opt3_meta[x]["in_closed_only"] != "TRUE", x))
    for g in glist_sorted[:15]:
        l1_species.add(g)
print(f"    Selected {len(l1_species)} taxonomically balanced species (all 23 classes + all FDR outliers) for exhaustive Layer 1 DIAMOND HGT")

l1_selected_prots = set()
for p, t in prot_tier.items():
    g = "_".join(p.split("_")[:2])
    if g in l1_species:
        if t >= 40:
            l1_selected_prots.add(p)
# Agregamos 50 proteínas de copia única al azar por cada especie de Capa 1 como control negativo
sc_by_sp = defaultdict(list)
for p, t in prot_tier.items():
    if t == 0:
        g = "_".join(p.split("_")[:2])
        if g in l1_species:
            sc_by_sp[g].append(p)
for g, plist in sc_by_sp.items():
    for p in random.sample(plist, min(50, len(plist))):
        l1_selected_prots.add(p)
print(f"    Total proteins for Layer 1 DIAMOND clade-exclusion (multicopy + single-copy controls): {len(l1_selected_prots)}")

# Escribimos metadatos y 16 bloques FASTA de Capa 1 mientras escaneamos Prodigal para Capa 2
l1_meta_out = open(os.path.join(HGT_L1_DIR, "layer1_query_metadata.tsv"), "w", newline="")
l1_meta_w = csv.writer(l1_meta_out, delimiter="\t")
l1_meta_w.writerow(["protein_id", "GCF_ID", "phylum", "class", "order", "family", "genus", "species",
                    "dup_tier", "ind40_rep", "ind90_rep", "is_tnp", "gc_cont", "delta_gc", "min_orf_dist_to_tnp"])

# Dividimos los queries de Capa 1 en 16 bloques round-robin para balancear carga en SGE
N_L1_CHUNKS = 16
l1_chunk_files = [open(os.path.join(HGT_L1_DIR, f"l1_chunk_{i+1:02d}.faa"), "w") for i in range(N_L1_CHUNKS)]
l1_written = 0

for gcf in opt3_gcfs:
    faa_path = os.path.join(PRODIGAL, f"{gcf}_proteins_named.faa.gz")
    if not os.path.exists(faa_path):
        continue
    # Parse all proteins of this genome: pid, contig, orf_idx, gc, seq (only keep seq if needed for L1)
    prots_in_genome = []
    contig_orfs = defaultdict(list)  # contig -> list of (orf_num, pid, is_tnp)
    curr_pid = None
    curr_seq = []
    need_seq = False
    l1_seqs_here = {}

    with gzip.open(faa_path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if curr_pid is not None and need_seq:
                    l1_seqs_here[curr_pid] = "".join(curr_seq)
                parts = line[1:].strip().split()
                pid = parts[0]
                contig_token = parts[1]
                contig_acc, orf_str = contig_token.rsplit("_", 1)
                try: orf_num = int(orf_str)
                except: orf_num = 0
                gc = None
                for tok in parts:
                    if "gc_cont=" in tok:
                        try: gc = float(tok.split("gc_cont=")[1].split(";")[0])
                        except: gc = None
                is_t = pid in tnp_prots
                prots_in_genome.append((pid, contig_acc, orf_num, gc, is_t))
                contig_orfs[contig_acc].append((orf_num, pid, is_t))
                curr_pid = pid
                need_seq = (pid in l1_selected_prots)
                curr_seq = []
            else:
                if need_seq:
                    curr_seq.append(line.strip())
        if curr_pid is not None and need_seq:
            l1_seqs_here[curr_pid] = "".join(curr_seq)

    # Host median GC across single-copy non-Tnp genes
    sc_gcs = [gc for pid, _, _, gc, is_t in prots_in_genome if gc is not None and not is_t and prot_tier.get(pid, 0) == 0]
    if not sc_gcs:
        sc_gcs = [gc for _, _, _, gc, _ in prots_in_genome if gc is not None]
    med_gc = statistics.median(sc_gcs) if sc_gcs else 0.5

    # Compute min ORF distance to nearest Tnp on same contig
    min_dist_tnp = {}
    for contig, items in contig_orfs.items():
        tnp_positions = sorted(orf_num for orf_num, pid, is_t in items if is_t)
        if not tnp_positions:
            continue
        import bisect
        for orf_num, pid, is_t in items:
            if is_t:
                min_dist_tnp[pid] = 0
            else:
                idx = bisect.bisect_left(tnp_positions, orf_num)
                dists = []
                if idx < len(tnp_positions):
                    dists.append(abs(tnp_positions[idx] - orf_num))
                if idx > 0:
                    dists.append(abs(tnp_positions[idx - 1] - orf_num))
                if dists:
                    min_dist_tnp[pid] = min(dists)

    # Accumulate per-genome and pooled Layer 2 stats (non-Tnp only!)
    g_dgc = defaultdict(list)
    g_near5 = Counter()
    g_tot = Counter()
    m_row = opt3_meta[gcf]
    for pid, contig_acc, orf_num, gc, is_t in prots_in_genome:
        t = prot_tier.get(pid, 0)
        dgc = abs(gc - med_gc) if gc is not None else None
        dt = min_dist_tnp.get(pid, None)
        if not is_t:
            g_tot[t] += 1
            pooled_total_nontnp[t] += 1
            if dgc is not None:
                g_dgc[t].append(dgc)
                pooled_dgc[t].append(dgc)
            if dt is not None:
                pooled_dist_orf[t].append(dt)
                if dt <= 5:
                    g_near5[t] += 1
                    pooled_near_tnp5[t] += 1
                if dt <= 10:
                    pooled_near_tnp10[t] += 1
        if pid in l1_seqs_here:
            l1_meta_w.writerow([
                pid, gcf, m_row["phylum"], m_row["class"], m_row["order"], m_row["family"], m_row["genus"], m_row["species"],
                t, prot_ind40_rep.get(pid, ""), prot_ind90_rep.get(pid, ""), "TRUE" if is_t else "FALSE",
                f"{gc:.4f}" if gc is not None else "",
                f"{dgc:.4f}" if dgc is not None else "",
                dt if dt is not None else ""
            ])
            cf = l1_chunk_files[l1_written % N_L1_CHUNKS]
            cf.write(f">{pid}\n{l1_seqs_here[pid]}\n")
            l1_written += 1

    # Per-genome Layer 2 summary row
    def med_or_na(lst):
        return round(statistics.median(lst), 5) if lst else ""
    dgc_sc = g_dgc[0]
    dgc_dup40 = g_dgc[40] + g_dgc[70] + g_dgc[90]
    dgc_dup90 = g_dgc[90]
    tot_dup40 = g_tot[40] + g_tot[70] + g_tot[90]
    near5_dup40 = g_near5[40] + g_near5[70] + g_near5[90]
    l2_genome_rows.append({
        "GCF_ID": gcf, "class": m_row["class"], "in_closed_only": m_row["in_closed_only"],
        "med_host_gc": round(med_gc, 4),
        "dgc_med_singlecopy": med_or_na(dgc_sc),
        "dgc_med_dup40plus": med_or_na(dgc_dup40),
        "dgc_med_dup90": med_or_na(dgc_dup90),
        "pct_sc_near_tnp5": round(100.0 * g_near5[0] / g_tot[0], 3) if g_tot[0] else "",
        "pct_dup40_near_tnp5": round(100.0 * near5_dup40 / tot_dup40, 3) if tot_dup40 else "",
        "pct_dup90_near_tnp5": round(100.0 * g_near5[90] / g_tot[90], 3) if g_tot[90] else ""
    })

l1_meta_out.close()
for cf in l1_chunk_files:
    cf.close()
print(f"    Wrote {l1_written} Layer 1 query proteins across {N_L1_CHUNKS} chunks in {HGT_L1_DIR}")

# Save Layer 2 per-genome summary and print pooled summary
l2_out = os.path.join(HGT_L2_DIR, "layer2_compositional_context_by_genome.tsv")
with open(l2_out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(l2_genome_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(l2_genome_rows)

print("\n=== PHASE 4 LAYER 2 SUMMARY (non-Tnp proteins across 978 Option 3 species) ===")
for t_lbl, t_keys in [("Single-copy", [0]), ("Dup 40-only", [40]), ("Dup 70-only", [70]), ("Dup 90%", [90]), ("All Dup 40%+", [40, 70, 90])]:
    dgcs = [v for k in t_keys for v in pooled_dgc[k]]
    n_tot = sum(pooled_total_nontnp[k] for k in t_keys)
    n5 = sum(pooled_near_tnp5[k] for k in t_keys)
    n10 = sum(pooled_near_tnp10[k] for k in t_keys)
    print(f"  {t_lbl:14s}: n={n_tot:7d} | med |dGC|={statistics.median(dgcs):.4f} (mean {statistics.mean(dgcs):.4f}) | <=5 ORFs of Tnp: {100*n5/n_tot:.2f}% | <=10 ORFs of Tnp: {100*n10/n_tot:.2f}%")

# ------------------------------------------------------------------------------
# PASO 5: Mapear todas las proteínas de Option 3 sobre los clústeres globales al
# 40% para preparar la anotación funcional con eggNOG-mapper (16 bloques SGE).
# ¿Por qué anotamos representantes de clústeres globales y no 2.9 millones de
# proteínas una por una? Porque dentro de un clúster al 40% (70% cov) comparten
# arquitectura de dominios/COG; así cubrimos 94.2% del proteoma anotando solo
# ~120 mil representantes (+ 20 mil huérfanos muestreados para el fondo).
# ------------------------------------------------------------------------------
print("\n[5] Mapping 978 Option 3 species onto Global 40% clusters...")
# Por cada representante global registramos: total de proteínas Option 3, número
# de especies, copia única, dup40/70/90, duplicados en outliers y hits a Tnp.
g_total = Counter()
g_genomes = defaultdict(set)
g_sc = Counter()
g_dup40 = Counter()
g_dup70 = Counter()
g_dup90 = Counter()
g_out_dup = Counter()
g_tnp = Counter()
g_members_sample = defaultdict(list)  # reserva auxiliar para familias de Capa 3

with open(GLOBAL_TSV) as f:
    for line in f:
        rep, mem = line.rstrip("\n").split("\t")[:2]
        gcf = "_".join(mem.split("_")[:2])
        if gcf not in opt3_set:
            continue
        t = prot_tier.get(mem, 0)
        g_total[rep] += 1
        g_genomes[rep].add(gcf)
        if t == 0:
            g_sc[rep] += 1
        else:
            g_dup40[rep] += 1
            if t >= 70:
                g_dup70[rep] += 1
            if t >= 90:
                g_dup90[rep] += 1
            if gcf in outlier_gcfs:
                g_out_dup[rep] += 1
        if mem in tnp_prots:
            g_tnp[rep] += 1

print(f"    Unique global 40% clusters present in 978 Option 3 species: {len(g_total)}")
# Distinguimos clústeres multi-proteína (>=2 proteínas) vs. huérfanos de 1 sola proteína
n_single_prot_clusters = sum(1 for v in g_total.values() if v == 1)
n_multi_prot_clusters = sum(1 for v in g_total.values() if v >= 2)
print(f"    Global 40% clusters with >=2 Option 3 proteins (shared or duplicated): {n_multi_prot_clusters}")
print(f"    Global 40% clusters with exactly 1 Option 3 protein (orphan singletons): {n_single_prot_clusters}")

# Guardamos la tabla resumen de todos los clústeres globales al 40% en Option 3
g_summary_path = os.path.join(EGGNOG_DIR, "opt3_global40_cluster_summary.tsv")
with open(g_summary_path, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["global_rep_id", "opt3_total_prots", "opt3_n_species", "opt3_singlecopy_prots",
                "opt3_dup40_prots", "opt3_dup70_prots", "opt3_dup90_prots",
                "opt3_outlier_dup_prots", "opt3_tnp_prots"])
    for rep, tot in g_total.most_common():
        w.writerow([rep, tot, len(g_genomes[rep]), g_sc[rep], g_dup40[rep], g_dup70[rep], g_dup90[rep], g_out_dup[rep], g_tnp[rep]])
print(f"    Saved global cluster summary -> {g_summary_path}")

# Seleccionamos TODOS los clústeres con >=2 proteínas + 20,000 huérfanos al azar
cov_prots = sum(v for v in g_total.values() if v >= 2)
all_prots = sum(g_total.values())
print(f"    Clusters with >=2 Option 3 proteins cover {cov_prots}/{all_prots} ({100*cov_prots/all_prots:.1f}%) of all Option 3 proteins!")
target_reps = {rep for rep, tot in g_total.items() if tot >= 2}
# Muestra aleatoria de 20,000 huérfanos para incluir singletons específicos de especie en el fondo
orphans = [rep for rep, tot in g_total.items() if tot == 1]
orphan_sample = set(random.sample(orphans, min(20000, len(orphans))))
annotate_reps = target_reps | orphan_sample
print(f"    Total representatives selected for eggNOG-mapper annotation: {len(annotate_reps)} ({len(target_reps)} multi-protein + {len(orphan_sample)} sampled orphans)")

N_EGG_CHUNKS = 16
egg_chunks = [open(os.path.join(EGGNOG_DIR, f"egg_chunk_{i+1:02d}.faa"), "w") for i in range(N_EGG_CHUNKS)]
written_egg = 0
with open(GLOBAL_REP) as f:
    keep = False
    curr_hdr = ""
    seq_buf = []
    for line in f:
        if line.startswith(">"):
            if keep:
                cf = egg_chunks[written_egg % N_EGG_CHUNKS]
                cf.write(curr_hdr + "".join(seq_buf))
                written_egg += 1
            rid = line[1:].strip().split()[0]
            keep = (rid in annotate_reps)
            curr_hdr = line
            seq_buf = []
        else:
            if keep:
                seq_buf.append(line)
    if keep:
        cf = egg_chunks[written_egg % N_EGG_CHUNKS]
        cf.write(curr_hdr + "".join(seq_buf))
        written_egg += 1
for cf in egg_chunks:
    cf.close()
print(f"    Wrote {written_egg} representatives across {N_EGG_CHUNKS} chunks in {EGGNOG_DIR}")

# ------------------------------------------------------------------------------
# PASO 6: Selección estratificada de 300 familias no-transposasa para la Capa 3
# (árboles ML en IQ-TREE 3: prueba filogenética de parálogos vs. xenólogos).
# Criterios: sin transposasas (`g_tnp == 0`), 10-120 especies, 12-180 proteínas
# y duplicados intragenómicos reales: 100 de 40%-only, 100 de 70% y 100 de 90%.
# ------------------------------------------------------------------------------
cand_40only, cand_70, cand_90 = [], [], []
for rep, tot in g_total.items():
    nsp = len(g_genomes[rep])
    if g_tnp[rep] > 0:
        continue
    if not (10 <= nsp <= 120 and 12 <= tot <= 180):
        continue
    if g_dup90[rep] >= 2:
        cand_90.append(rep)
    elif g_dup70[rep] >= 2:
        cand_70.append(rep)
    elif g_dup40[rep] >= 4:
        cand_40only.append(rep)

print(f"\n[6] Layer 3 IQ-TREE candidate families (non-Tnp, 10-120 species, 12-180 prots): 40-only={len(cand_40only)}, 70%={len(cand_70)}, 90%={len(cand_90)}")
sel_40 = random.sample(cand_40only, min(100, len(cand_40only)))
sel_70 = random.sample(cand_70, min(100, len(cand_70)))
sel_90 = random.sample(cand_90, min(100, len(cand_90)))
sel_trees = {r: "40_only" for r in sel_40}
sel_trees.update({r: "70_tier" for r in sel_70})
sel_trees.update({r: "90_tier" for r in sel_90})
print(f"    Selected {len(sel_trees)} stratified families for IQ-TREE 3 phylogenetic paralog/xenolog test")

# Map member proteins -> selected family
mem_to_fam = {}
with open(GLOBAL_TSV) as f:
    for line in f:
        rep, mem = line.rstrip("\n").split("\t")[:2]
        if rep in sel_trees:
            gcf = "_".join(mem.split("_")[:2])
            if gcf in opt3_set:
                mem_to_fam[mem] = rep

# Extract sequences for the 300 selected families by scanning only needed GCFs
fam_seqs = defaultdict(list)
needed_gcfs = {"_".join(m.split("_")[:2]) for m in mem_to_fam}
for gcf in sorted(needed_gcfs):
    faa_path = os.path.join(PRODIGAL, f"{gcf}_proteins_named.faa.gz")
    if not os.path.exists(faa_path):
        continue
    curr_pid = None
    seq_buf = []
    with gzip.open(faa_path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if curr_pid in mem_to_fam:
                    fam_seqs[mem_to_fam[curr_pid]].append((curr_pid, "".join(seq_buf)))
                curr_pid = line[1:].strip().split()[0]
                seq_buf = []
            else:
                if curr_pid in mem_to_fam:
                    seq_buf.append(line.strip())
        if curr_pid in mem_to_fam:
            fam_seqs[mem_to_fam[curr_pid]].append((curr_pid, "".join(seq_buf)))

fam_list_path = os.path.join(HGT_L3_DIR, "selected_300_families.tsv")
with open(fam_list_path, "w", newline="") as out_f:
    w = csv.writer(out_f, delimiter="\t")
    w.writerow(["fam_idx", "global_rep_id", "tier_stratum", "n_prots", "n_species", "n_dup_species", "faa_path"])
    for idx, (rep, stratum) in enumerate(sorted(sel_trees.items()), 1):
        seqs = fam_seqs[rep]
        sp_counts = Counter("_".join(p.split("_")[:2]) for p, _ in seqs)
        n_dup_sp = sum(1 for v in sp_counts.values() if v >= 2)
        faa_out = os.path.join(HGT_L3_DIR, f"fam_{idx:03d}_{rep}.faa")
        with open(faa_out, "w") as ff:
            for pid, seq in seqs:
                ff.write(f">{pid}\n{seq}\n")
        w.writerow([idx, rep, stratum, len(seqs), len(sp_counts), n_dup_sp, faa_out])
print(f"    Wrote {len(sel_trees)} family FASTAs and manifest -> {fam_list_path}")
print("\nPREP SCRIPT COMPLETED SUCCESSFULLY.")
