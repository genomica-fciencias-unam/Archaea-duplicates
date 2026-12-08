#!/usr/bin/env python3
"""
================================================================================
01_build_master_dataset.py — Construcción de la tabla maestra y árboles podados
================================================================================
Clase / Etapa 1 del flujo de trabajo:
  En genómica comparativa el primer problema serio siempre es el sesgo de
  muestreo y la heterogeneidad en la calidad de los ensamblajes. Partimos de
  1,829 genomas de Archaea de RefSeq, pero ahí hay muchas cepas repetidas de la
  misma especie (p. ej. decenas de Haloferax o Sulfolobus) y borradores
  incompletos. Si metemos todo directo a una regresión, violamos independencia y
  mezclamos artefactos de ensamblaje con biología real.

  Este script es el punto de partida de todo el repositorio: integra la taxonomía
  y filogenia de GTDB v232, aplica una dereplicación jerárquica por especie,
  poda el árbol filogenético ar53, cuantifica duplicaciones intragenómicas a
  tres umbrales de identidad (40%, 70%, 90%) con y sin transposasas, calcula el
  Índice de Persistencia (PI) y separa cromosoma vs. plásmido en genomas cerrados.

Criterios de selección y decisiones metodológicas:
  1. Dereplicación a 1 representante por especie GTDB (1,048 especies totales):
     Cuando una especie tiene múltiples genomas, se elige el mejor siguiendo este
     orden estricto de desempate:
       a) Nivel de ensamblaje NCBI: Complete Genome (3) > Chromosome (2) >
          Scaffold (1) > Contig (0).
       b) Si es el representante oficial de GTDB (`gtdb_representative == 't'`).
       c) Puntaje de calidad CheckM2: `completeness - 5 * contamination`.
       d) Mayor contig N50 (`n50_contigs`), y por último orden lexicográfico de GCF.
  2. Definición de tres conjuntos de datos anidados (para evaluar robustez):
       - `in_gtdb_1048`: las 1,048 especies GTDB completas.
       - `in_opt3_main` ("Option 3", conjunto principal, n = 978 especies):
         incluye TODOS los genomas cerrados (`Complete Genome` o `Chromosome`,
         n = 460) más borradores de alta calidad con CheckM2 completeness >= 90%
         y contamination <= 5% (n = 518). Así evitamos perder linajes profundos
         sin genoma cerrado, pero eliminamos borradores fragmentados/contaminados.
       - `in_closed_only` (n = 460 especies): subconjunto estricto de genomas
         cerrados donde podemos distinguir cromosoma y plásmidos sin ambigüedad.
  3. Dos métricas complementarias de duplicación por clúster MMseqs2 (tamaño N >= 2):
       - Proteoma multicopia total (`mc`, suma de N): todas las proteínas que
         pertenecen a alguna familia con >= 2 copias en el genoma.
       - Copias duplicadas en exceso (`ex`, suma de N - 1): cuenta estrictamente
         los eventos de duplicación adicionales por encima de la copia ancestral.
         Reportamos ambas porque `N` refleja la fracción del proteoma en familias
         multicopia y `N - 1` mide el exceso neto de copias para los modelos.
  4. Índice de Persistencia (PI):
       PI = 100 * (duplicados al 90%) / (duplicados al 40%).
       Mide qué proporción del acervo duplicado total corresponde a copias muy
       recientes o altamente conservadas (>=90% de identidad).
  5. Separación cromosoma vs. plásmido (en los 460 genomas cerrados):
       Clasifica cada cóntigo leyendo el encabezado del FASTA genómico (`.fna`):
       si contiene "plasmid" o "extrachromosom" es plásmido; de lo contrario,
       cromosoma.

Archivos de entrada (Inputs):
  - `<ARCHAEA_DATA_DIR>/MMseqs_Analysis/lista_limpia1829_ids.txt`
      Lista curada de los 1,829 accesos `GCF_*`.
  - `<GTDB_DIR>/ar53_metadata.tsv.gz` y `<GTDB_DIR>/ar53.tree.gz`
      Metadatos taxonómicos/CheckM2 y árbol filogenético ar53 de GTDB v232.
  - `<ARCHAEA_DATA_DIR>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
      Mejor hit por proteína arqueal contra la base de 2,086 familias de transposasas.
  - `<ARCHAEA_DATA_DIR>/MMseqs_Analysis/individual/id{40,70,90}/<GCF>_proteins_named_mmid{40,70,90}_cluster.tsv`
      Clústeres intragenómicos de MMseqs2 (`-c 0.7 --cov-mode 0`) a 40%, 70% y 90%.
  - `<ARCHAEA_DATA_DIR>/Genomas_ref_Archaea/GenomasCompletos/<GCF>*.fna*`
      Ensamblajes genómicos (encabezados de replicones para genomas cerrados).
  - `<ARCHAEA_DATA_DIR>/Genomas_ref_Archaea/GenomasCompletos/prodigal_results/<GCF>_proteins_named.faa.gz`
      Proteomas renombrados (vía `header_fasta.pl`) para mapear proteína -> cóntigo.

Archivos de salida (Outputs en `<WORK_DIR>`):
  - `ar53_pruned_1048.nwk`, `ar53_pruned_opt3.nwk`, `ar53_pruned_closed.nwk`
      Árboles filogenéticos podados a las hojas de cada subconjunto y renombrados
      con el `GCF_ID` para entrar directo a PGLS en R (`02_phylo_stats_and_outliers.R`).
  - `master_archaea_metrics.tsv`
      Tabla maestra con 1,829 filas (una por genoma) y 68 columnas: indicadores
      lógicos de pertenencia a cada subconjunto, taxonomía GTDB, CheckM2, conteos/porcentajes
      de duplicados (`N` y `N-1`) a 40%/70%/90% con y sin transposasas, PI, y
      desglose cromosoma vs. plásmido.

Uso:
  ARCHAEA_DATA_DIR=data GTDB_DIR=gtdb WORK_DIR=results python3 scripts/01_build_master_dataset.py
================================================================================
"""
import os
import csv, glob, gzip, os, statistics
from collections import Counter, defaultdict
import treeswift

# Rutas configurables por variables de entorno (nunca hardcodeamos rutas absolutas
# para que el pipeline sea portable entre Linux, macOS y clústeres HPC).
BASE_ISRA = os.environ.get("ARCHAEA_DATA_DIR", "data")
MMSEQS_IND = f'{BASE_ISRA}/MMseqs_Analysis/individual'
PRODIGAL_DIR = f'{BASE_ISRA}/Genomas_ref_Archaea/GenomasCompletos/prodigal_results'
GENOMES_DIR = f'{BASE_ISRA}/Genomas_ref_Archaea/GenomasCompletos'
TNP_BEST = f'{BASE_ISRA}/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv'
LISTA_1829 = f'{BASE_ISRA}/MMseqs_Analysis/lista_limpia1829_ids.txt'

GTDB_DIR = os.environ.get("GTDB_DIR", "gtdb")
WORK_DIR = os.environ.get("WORK_DIR", "results")
os.makedirs(WORK_DIR, exist_ok=True)

# ------------------------------------------------------------------------------
# PASO 1: Cargar la lista curada de 1,829 genomas de Archaea (accesos GCF_*)
# ------------------------------------------------------------------------------
gcf_ids = [l.strip() for l in open(LISTA_1829) if l.strip()]
gcf_set = set(gcf_ids)
print(f'[1] Loaded {len(gcf_ids)} GCF IDs')

# ------------------------------------------------------------------------------
# PASO 2: Emparejar nuestros GCF_ID con la tabla de metadatos de GTDB v232
# Ojo: GTDB guarda los accesos con prefijo "RS_" o "GB_" y versión ".1"/".2".
# Aquí normalizamos quitando prefijo y versión para cruzar exactamente con gcf_set.
# ------------------------------------------------------------------------------
gtdb_matched = {}
with gzip.open(f'{GTDB_DIR}/ar53_metadata.tsv.gz', 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        clean = r['accession'].replace('RS_', '').replace('GB_', '').split('.')[0]
        if clean in gcf_set:
            gtdb_matched[clean] = r
print(f'[2] Matched {len(gtdb_matched)}/{len(gcf_ids)} in GTDB v232')

# ------------------------------------------------------------------------------
# PASO 3: Dereplicación taxonómica (1 representante por especie GTDB) y armado
# de los tres conjuntos de trabajo: 1,048 totales, Option 3 (978) y cerrados (460).
# Fíjense en la tupla de `rank_key`: Python compara tuplas elemento por elemento,
# así garantizamos prioridad estricta a Complete Genome > Chromosome > Scaffold > Contig.
# ------------------------------------------------------------------------------
level_rank = {'Complete Genome': 3, 'Chromosome': 2, 'Scaffold': 1, 'Contig': 0}
sp_groups = defaultdict(list)
for gcf, r in gtdb_matched.items():
    sp_groups[r['gtdb_genome_representative']].append((gcf, r))

selected_sp = {}
for sp_rep, lst in sp_groups.items():
    def rank_key(item):
        gcf, r = item
        lvl = level_rank.get(r.get('ncbi_assembly_level', ''), -1)
        is_rep = 1 if r.get('gtdb_representative') == 't' else 0
        try: comp = float(r.get('checkm2_completeness') or 0)
        except: comp = 0.0
        try: cont = float(r.get('checkm2_contamination') or 100)
        except: cont = 100.0
        try: n50 = float(r.get('n50_contigs') or 0)
        except: n50 = 0.0
        return (lvl, is_rep, comp - 5.0 * cont, n50, gcf)
    best_gcf, best_r = max(lst, key=rank_key)
    selected_sp[sp_rep] = (best_gcf, best_r)

sel_gcfs_1048 = {v[0] for v in selected_sp.values()}
opt3_gcfs = set()
closed_gcfs = set()
for sp_rep, (gcf, r) in selected_sp.items():
    lvl = r.get('ncbi_assembly_level', '')
    comp = float(r.get('checkm2_completeness') or 0)
    cont = float(r.get('checkm2_contamination') or 100)
    is_closed = lvl in ('Complete Genome', 'Chromosome')
    if is_closed:
        # Los genomas cerrados entran siempre tanto en closed_only como en opt3_main
        closed_gcfs.add(gcf)
        opt3_gcfs.add(gcf)
    elif comp >= 90.0 and cont <= 5.0:
        # Los borradores solo entran a Option 3 si pasan el estándar MIMAG de alta calidad
        opt3_gcfs.add(gcf)

print(f'[3] Species reps: 1048 total | Option 3 main: {len(opt3_gcfs)} | Closed-only: {len(closed_gcfs)}')

# Auditoría taxonómica: verificamos cuántos filos y clases sobreviven al filtro Option 3
# (en nuestros datos se conservan 17/17 filos y 23/24 clases).
opt3_phyla = Counter(selected_sp[gtdb_matched[g]['gtdb_genome_representative']][1]['gtdb_taxonomy'].split(';')[1] for g in opt3_gcfs)
opt3_classes = Counter(selected_sp[gtdb_matched[g]['gtdb_genome_representative']][1]['gtdb_taxonomy'].split(';')[2] for g in opt3_gcfs)
all_phyla = Counter(v[1]['gtdb_taxonomy'].split(';')[1] for v in selected_sp.values())
all_classes = Counter(v[1]['gtdb_taxonomy'].split(';')[2] for v in selected_sp.values())
print(f'    Option 3 phyla: {len(opt3_phyla)}/{len(all_phyla)} (lost: {[p for p in all_phyla if opt3_phyla[p]==0]})')
print(f'    Option 3 classes: {len(opt3_classes)}/{len(all_classes)} (lost: {[(c, all_classes[c]) for c in all_classes if opt3_classes[c]==0]})')

# ------------------------------------------------------------------------------
# PASO 4: Podar la filogenia GTDB ar53 para cada subconjunto (1048, opt3, closed)
# Como en el árbol ar53 las hojas llevan el acceso representante de GTDB, las
# renombramos al `GCF_ID` de nuestra tabla para que `phylolm` en R haga match 1:1.
# ------------------------------------------------------------------------------
with gzip.open(f'{GTDB_DIR}/ar53.tree.gz', 'rt') as f:
    tree_raw = f.read()

for label, gcf_subset in [('1048', sel_gcfs_1048), ('opt3', opt3_gcfs), ('closed', closed_gcfs)]:
    tree = treeswift.read_tree_newick(tree_raw)
    sp_to_gcf = {gtdb_matched[g]['gtdb_genome_representative']: g for g in gcf_subset}
    pruned = tree.extract_tree_with(set(sp_to_gcf.keys()))
    pruned.rename_nodes(sp_to_gcf)
    out_nwk = f'{WORK_DIR}/ar53_pruned_{label}.nwk'
    pruned.write_tree_newick(out_nwk)
    print(f'    Saved tree {out_nwk}: {pruned.num_nodes(internal=False)} tips')

# ------------------------------------------------------------------------------
# PASO 5: Cargar las proteínas arqueales con mejor hit a transposasas (TnCentral)
# Ojo: usamos el archivo BestHit (1 hit por proteína) para no contar doble una
# misma proteína cuando alinea contra varias familias de transposasas.
# ------------------------------------------------------------------------------
tnp_prots = set()
tnp_family_by_prot = {}
with open(TNP_BEST) as f:
    for line in f:
        parts = line.rstrip('\n').split('\t')
        if len(parts) >= 2:
            tnp_prots.add(parts[0])
            tnp_family_by_prot[parts[0]] = parts[1]
print(f'[4] Loaded {len(tnp_prots)} archaeal transposase proteins from TodoArchaea_vs_Tnps_BestHit.tsv')

# ------------------------------------------------------------------------------
# PASO 6: Parsear los clústeres intragenómicos de MMseqs2 (id40, id70, id90)
# para los 1,829 genomas.
# Por cada clúster calculamos:
#   - Todas las proteínas: `n_multicopy` (N), `n_excess` (N-1), `n_families`.
#   - Excluyendo transposasas (`non_tnp_*`): restamos primero las transposasas
#     del tamaño del clúster y recalculamos si siguen quedando >= 2 copias.
#     Esto permite hacer la prueba de ablación de transposasas directamente.
# ------------------------------------------------------------------------------
def parse_cluster_tsv(path, tnp_set):
    clusters = defaultdict(list)
    total = 0
    with open(path) as f:
        for line in f:
            rep, mem = line.rstrip('\n').split('\t')[:2]
            clusters[rep].append(mem)
            total += 1
    if not total:
        raise ValueError(f"Empty MMseqs2 cluster file: {path}")
    n_multicopy = 0
    n_excess = 0
    n_singletons = 0
    n_families = 0
    tnp_in_multicopy = 0
    tnp_total = 0
    # Contadores después de excluir proteínas anotadas como transposasas
    non_tnp_multicopy = 0
    non_tnp_excess = 0
    non_tnp_families = 0
    for rep, members in clusters.items():
        sz = len(members)
        tnps_here = sum(1 for m in members if m in tnp_set)
        tnp_total += tnps_here
        if sz >= 2:
            n_multicopy += sz
            n_excess += (sz - 1)
            n_families += 1
            tnp_in_multicopy += tnps_here
        else:
            n_singletons += 1
        # Tamaño del clúster tras sustraer transposasas (si baja a 1, deja de ser duplicado)
        non_tnp_sz = sz - tnps_here
        if non_tnp_sz >= 2:
            non_tnp_multicopy += non_tnp_sz
            non_tnp_excess += (non_tnp_sz - 1)
            non_tnp_families += 1
    return {
        'total': total, 'n_multicopy': n_multicopy, 'n_excess': n_excess,
        'n_singletons': n_singletons, 'n_families': n_families,
        'tnp_total': tnp_total, 'tnp_in_multicopy': tnp_in_multicopy,
        'non_tnp_total': total - tnp_total,
        'non_tnp_multicopy': non_tnp_multicopy, 'non_tnp_excess': non_tnp_excess,
        'non_tnp_families': non_tnp_families,
        'clusters': clusters
    }

metrics_by_gcf = {}
for gcf in gcf_ids:
    res = {}
    for th in ('40', '70', '90'):
        p = f'{MMSEQS_IND}/id{th}/{gcf}_proteins_named_mmid{th}_cluster.tsv'
        res[th] = parse_cluster_tsv(p, tnp_prots)
    metrics_by_gcf[gcf] = res
print(f'[5] Parsed all 1,829 x 3 individual MMseqs2 clustering files')

# Auditoría en consola: imprimimos medianas, cuartiles, ceros y máximos tanto
# para N (proteoma multicopia) como para N-1 (copias en exceso) sobre los 1,829 genomas.
print('\n=== AUDIT CHECK vs. ORIGINAL PREPRINT TABLE 1 (all 1,829 genomes) ===')
for th in ('40', '70', '90'):
    pct_N = sorted([100.0 * metrics_by_gcf[g][th]['n_multicopy'] / metrics_by_gcf[g][th]['total'] for g in gcf_ids])
    pct_Nm1 = sorted([100.0 * metrics_by_gcf[g][th]['n_excess'] / metrics_by_gcf[g][th]['total'] for g in gcf_ids])
    zeros = sum(metrics_by_gcf[g][th]['n_multicopy'] == 0 for g in gcf_ids)
    le10_N = sum(metrics_by_gcf[g][th]['n_multicopy'] <= 10 for g in gcf_ids)
    le10_Nm1 = sum(metrics_by_gcf[g][th]['n_excess'] <= 10 for g in gcf_ids)
    mean_N = statistics.mean([metrics_by_gcf[g][th]['n_multicopy'] for g in gcf_ids])
    mean_Nm1 = statistics.mean([metrics_by_gcf[g][th]['n_excess'] for g in gcf_ids])
    max_N = max(metrics_by_gcf[g][th]['n_multicopy'] for g in gcf_ids)
    max_Nm1 = max(metrics_by_gcf[g][th]['n_excess'] for g in gcf_ids)
    n = len(pct_N)
    print(f'  id{th}% [all N]:   med={statistics.median(pct_N):.2f}% (Q1={pct_N[n//4]:.2f}, Q3={pct_N[3*n//4]:.2f}, max={max(pct_N):.2f}%) | zeros={zeros} | <=10:{le10_N} | mean={mean_N:.1f} | max={max_N}')
    print(f'  id{th}% [N-1]:     med={statistics.median(pct_Nm1):.2f}% (Q1={pct_Nm1[n//4]:.2f}, Q3={pct_Nm1[3*n//4]:.2f}, max={max(pct_Nm1):.2f}%) | zeros={zeros} | <=10:{le10_Nm1} | mean={mean_Nm1:.1f} | max={max_Nm1}')

# ------------------------------------------------------------------------------
# PASO 7: Estratificación cromosoma vs. plásmido en los 460 genomas cerrados
# ¿Por qué solo en cerrados? Porque en ensamblajes de contigs/scaffolds no
# podemos asegurar si un fragmento corto es plásmido o pedazo de cromosoma.
# Aquí cruzamos los encabezados del `.fna` (donde NCBI etiqueta explícitamente
# los plásmidos) con los encabezados del `.faa.gz` (donde Prodigal guarda
# `contig_#orf`) para asignar cada proteína y cada copia duplicada a su replicón.
# ------------------------------------------------------------------------------
print('\n[6] Computing Chromosome vs. Plasmid stratification for closed species reps...')
replicon_stats = {}
for gcf in sorted(closed_gcfs):
    fna_files = glob.glob(f'{GENOMES_DIR}/{gcf}*.fna*')
    faa_file = f'{PRODIGAL_DIR}/{gcf}_proteins_named.faa.gz'
    if not fna_files or not os.path.exists(faa_file):
        continue
    # Mapeo acceso de cóntigo -> 'chromosome' o 'plasmid'
    contig_type = {}
    fn = fna_files[0]
    op = gzip.open if fn.endswith('.gz') else open
    with op(fn, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                acc = line[1:].split()[0]
                low = line.lower()
                if 'plasmid' in low or 'extrachromosom' in low:
                    contig_type[acc] = 'plasmid'
                else:
                    contig_type[acc] = 'chromosome'
    # Mapeo ID de proteína -> replicón (el segundo token de Prodigal es p. ej. NC_002607.1_1)
    prot_type = {}
    with gzip.open(faa_file, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                parts = line[1:].strip().split()
                pid = parts[0]
                # Quitamos el último "_<orf>" para recuperar el acceso exacto del replicón
                contig_acc = parts[1].rsplit('_', 1)[0]
                prot_type[pid] = contig_type.get(contig_acc, 'chromosome')
    has_plasmid = any(v == 'plasmid' for v in contig_type.values())
    n_chr_prots = sum(1 for v in prot_type.values() if v == 'chromosome')
    n_pls_prots = sum(1 for v in prot_type.values() if v == 'plasmid')
    chr_tnp = sum(1 for p, t in prot_type.items() if t == 'chromosome' and p in tnp_prots)
    pls_tnp = sum(1 for p, t in prot_type.items() if t == 'plasmid' and p in tnp_prots)
    rstat = {
        'has_plasmid': 'TRUE' if has_plasmid else 'FALSE',
        'n_plasmids': sum(1 for v in contig_type.values() if v == 'plasmid'),
        'chr_proteome': n_chr_prots, 'pls_proteome': n_pls_prots,
        'chr_tnp': chr_tnp, 'pls_tnp': pls_tnp
    }
    for th in ('40', '70', '90'):
        cls = metrics_by_gcf[gcf][th]['clusters']
        chr_mc = pls_mc = chr_ex = pls_ex = 0
        for rep, mems in cls.items():
            if len(mems) >= 2:
                # Contamos cuántas proteínas del clúster multicopia residen en cromosoma vs. plásmido
                c_m = sum(1 for m in mems if prot_type.get(m, 'chromosome') == 'chromosome')
                p_m = sum(1 for m in mems if prot_type.get(m, 'chromosome') == 'plasmid')
                chr_mc += c_m
                pls_mc += p_m
                # Copias en exceso estrictamente intra-cromosoma e intra-plásmido
                if c_m >= 2: chr_ex += (c_m - 1)
                if p_m >= 2: pls_ex += (p_m - 1)
        rstat[f'chr_mc_{th}'] = chr_mc
        rstat[f'pls_mc_{th}'] = pls_mc
        rstat[f'chr_ex_{th}'] = chr_ex
        rstat[f'pls_ex_{th}'] = pls_ex
    replicon_stats[gcf] = rstat

print(f'    Stratified {len(replicon_stats)} closed genomes ({sum(v["has_plasmid"]=="TRUE" for v in replicon_stats.values())} harbor plasmids)')

# ------------------------------------------------------------------------------
# PASO 8: Escribir la tabla maestra `master_archaea_metrics.tsv` (68 columnas)
# Esta tabla alimenta todos los scripts estadísticos, funcionales, de HGT y figuras.
# ------------------------------------------------------------------------------
out_tsv = f'{WORK_DIR}/master_archaea_metrics.tsv'
cols = [
    'GCF_ID', 'in_gtdb_1048', 'in_opt3_main', 'in_closed_only',
    'gtdb_accession', 'gtdb_species_rep', 'is_gtdb_rep', 'ncbi_assembly_level',
    'phylum', 'class', 'order', 'family', 'genus', 'species',
    'checkm2_completeness', 'checkm2_contamination', 'genome_size_bp', 'contig_count', 'gc_pct',
    'total_proteome', 'tnp_total', 'tnp_pct_proteome', 'non_tnp_proteome',
    'mc40', 'ex40', 'fam40', 'pct_mc40', 'pct_ex40', 'tnp_in_mc40', 'tnp_frac_mc40', 'non_tnp_mc40', 'non_tnp_ex40', 'non_tnp_pct_mc40',
    'mc70', 'ex70', 'fam70', 'pct_mc70', 'pct_ex70', 'tnp_in_mc70', 'tnp_frac_mc70', 'non_tnp_mc70', 'non_tnp_ex70', 'non_tnp_pct_mc70',
    'mc90', 'ex90', 'fam90', 'pct_mc90', 'pct_ex90', 'tnp_in_mc90', 'tnp_frac_mc90', 'non_tnp_mc90', 'non_tnp_ex90', 'non_tnp_pct_mc90',
    'pi_mc', 'pi_ex', 'non_tnp_pi_mc',
    'has_plasmid', 'n_plasmids', 'chr_proteome', 'pls_proteome', 'chr_tnp', 'pls_tnp',
    'chr_mc_40', 'pls_mc_40', 'chr_mc_70', 'pls_mc_70', 'chr_mc_90', 'pls_mc_90'
]
with open(out_tsv, 'w', newline='') as f:
    w = csv.writer(f, delimiter='\t')
    w.writerow(cols)
    for gcf in gcf_ids:
        r = gtdb_matched.get(gcf)
        tax = r['gtdb_taxonomy'].split(';') if r else ['']*7
        m40, m70, m90 = metrics_by_gcf[gcf]['40'], metrics_by_gcf[gcf]['70'], metrics_by_gcf[gcf]['90']
        tot = m40['total']
        tnp_tot = m40['tnp_total']
        nt_tot = m40['non_tnp_total']
        # Índice de Persistencia (PI): proporción de duplicados al 90% respecto al 40%
        pi_mc = (100.0 * m90['n_multicopy'] / m40['n_multicopy']) if m40['n_multicopy'] > 0 else 0.0
        pi_ex = (100.0 * m90['n_excess'] / m40['n_excess']) if m40['n_excess'] > 0 else 0.0
        nt_pi = (100.0 * m90['non_tnp_multicopy'] / m40['non_tnp_multicopy']) if m40['non_tnp_multicopy'] > 0 else 0.0
        rs = replicon_stats.get(gcf, {})
        row = [
            gcf,
            'TRUE' if gcf in sel_gcfs_1048 else 'FALSE',
            'TRUE' if gcf in opt3_gcfs else 'FALSE',
            'TRUE' if gcf in closed_gcfs else 'FALSE',
            r['accession'] if r else 'UNMATCHED',
            r['gtdb_genome_representative'] if r else '',
            r['gtdb_representative'] if r else '',
            r.get('ncbi_assembly_level', '') if r else '',
            tax[1], tax[2], tax[3], tax[4], tax[5], tax[6],
            r.get('checkm2_completeness', '') if r else '',
            r.get('checkm2_contamination', '') if r else '',
            r.get('genome_size', '') if r else '',
            r.get('contig_count', '') if r else '',
            r.get('gc_percentage', '') if r else '',
            tot, tnp_tot, round(100.0 * tnp_tot / tot, 4) if tot else 0, nt_tot
        ]
        for m in (m40, m70, m90):
            row.extend([
                m['n_multicopy'], m['n_excess'], m['n_families'],
                round(100.0 * m['n_multicopy'] / tot, 4) if tot else 0,
                round(100.0 * m['n_excess'] / tot, 4) if tot else 0,
                m['tnp_in_multicopy'],
                round(100.0 * m['tnp_in_multicopy'] / m['n_multicopy'], 4) if m['n_multicopy'] else 0,
                m['non_tnp_multicopy'], m['non_tnp_excess'],
                round(100.0 * m['non_tnp_multicopy'] / nt_tot, 4) if nt_tot else 0
            ])
        row.extend([
            round(pi_mc, 4), round(pi_ex, 4), round(nt_pi, 4),
            rs.get('has_plasmid', ''), rs.get('n_plasmids', ''),
            rs.get('chr_proteome', ''), rs.get('pls_proteome', ''),
            rs.get('chr_tnp', ''), rs.get('pls_tnp', ''),
            rs.get('chr_mc_40', ''), rs.get('pls_mc_40', ''),
            rs.get('chr_mc_70', ''), rs.get('pls_mc_70', ''),
            rs.get('chr_mc_90', ''), rs.get('pls_mc_90', '')
        ])
        w.writerow(row)
print(f'[7] Saved master table -> {out_tsv}')
