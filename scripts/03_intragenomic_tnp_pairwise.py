#!/usr/bin/env python3
"""
================================================================================
03_intragenomic_tnp_pairwise.py — Identidad por pares intragenómica de transposasas
================================================================================
Clase / Objetivo:
  Cuando queremos saber si una familia de transposasas sufrió un estallido
  reciente de transposición dentro de un genoma, hay una trampa metodológica
  clásica que debemos evitar: NO podemos usar la identidad contra la secuencia
  de referencia de la base de datos externa (TnCentral) como sinónimo de edad
  de duplicación. Dos copias idénticas al 100% entre sí dentro del mismo genoma
  pueden tener solo 65% de identidad contra una referencia bacteriana distante.

  En este script resolvemos eso directamente: tomamos todas las copias de
  transposasas de un genoma focal, corremos un alineamiento todo-contra-todo
  (all-vs-all) con DIAMOND dentro del mismo genoma y calculamos la identidad de
  aminoácidos real por pares, separando comparaciones cromosoma-cromosoma,
  plásmido-plásmido y cromosoma-plásmido.

Criterios de selección y decisiones metodológicas:
  1. Selección de transposasas por proteína única (`BestHit`):
     Usamos `TodoArchaea_vs_Tnps_BestHit.tsv` (1 asignación única por proteína)
     y en paralelo contamos los hits crudos de `TodoArchaea_vs_Tnps.tsv` para
     dejar explícita la diferencia entre número de alineamientos y número real
     de proteínas transposasas distintas.
  2. Solo familias multicopia (`Total_Copies >= 2`):
     Una transposasa en copia única no forma pares intragenómicos.
  3. Alineamiento all-vs-all sin tope y máxima sensibilidad:
     `diamond blastp --ultra-sensitive --max-target-seqs 0 --evalue 1e-5`
     Fíjense en `--max-target-seqs 0`: si una familia tiene 40 copias en el
     genoma y dejamos el límite por defecto de DIAMOND (25 hits), ¡perderíamos
     pares reales! Al quitar el tope garantizamos evaluar todos los pares
     posibles `n*(n-1)/2` y nos quedamos con el mejor HSP por par no ordenado.
  4. Estratificación por replicón (cromosoma vs. plásmido):
     Leyendo el encabezado del `.fna` genómico etiquetamos cada copia como
     `chromosome` o `plasmid`, lo que permite detectar saltos recientes entre
     plásmidos y cromosoma (`Chr_Pls_Mean`).

Archivos de entrada (Inputs):
  - `<ARCHAEA_DATA_DIR>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
      Mejor hit de transposasa por proteína arqueal.
  - `<ARCHAEA_DATA_DIR>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps.tsv`
      Tabla cruda completa de hits (opcional; usada solo para auditoría en consola).
  - `<ARCHAEA_DATA_DIR>/Genomas_ref_Archaea/GenomasCompletos/<GCF>*.fna*`
      Ensamblajes genómicos para mapear cóntigos a cromosoma o plásmido.
  - `<ARCHAEA_DATA_DIR>/Genomas_ref_Archaea/GenomasCompletos/prodigal_results/<GCF>_proteins_named.faa.gz`
      Secuencias proteicas renombradas de cada genoma focal.

Archivos de salida (Outputs en `<out_dir>`):
  - `table3_intragenomic_pairwise_<GCF>_<Nombre>.tsv` (un TSV por genoma focal)
      Contiene por cada familia de transposasa multicopia: número de copias
      totales, en cromosoma y en plásmido; pares alineados vs. posibles;
      media, DE y mediana de identidad intragenómica global, Chr-Chr, Pls-Pls,
      Chr-Pls; y en las últimas dos columnas la identidad contra la referencia
      (`Ref_Identity_Mean/SD`) justamente para contrastar ambas métricas.

Uso:
  python3 scripts/03_intragenomic_tnp_pairwise.py <isra_base_dir> <out_dir>
================================================================================
"""

import csv
import glob
import gzip
import os
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict

ISRA_BASE = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("ARCHAEA_DATA_DIR", "data")
OUT_DIR   = sys.argv[2] if len(sys.argv) >= 3 else "work/tnp_pairwise"
os.makedirs(OUT_DIR, exist_ok=True)

TNP_BEST = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")
TNP_RAW  = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps.tsv")
PRODIGAL = os.path.join(ISRA_BASE, "Genomas_ref_Archaea/GenomasCompletos/prodigal_results")
GENOMES  = os.path.join(ISRA_BASE, "Genomas_ref_Archaea/GenomasCompletos")

# Genomas focales de estudio de caso (alta carga de transposasas multicopia)
FOCAL = {
    "GCF_003634715": "Haloarcula_quadrata_DSM11927",
    "GCF_020386975": "Thermococcus_bergensis_T7324",
}

# ------------------------------------------------------------------------------
# Función auxiliar: construye el diccionario de secuencias y el mapa proteína ->
# replicón ('chromosome' o 'plasmid') a partir del .fna y el .faa.gz de Prodigal.
# ------------------------------------------------------------------------------
def load_replicon_map(gcf):
    fna_files = glob.glob(os.path.join(GENOMES, f"{gcf}*.fna*"))
    contig_type = {}
    if fna_files:
        fn = fna_files[0]
        op = gzip.open if fn.endswith(".gz") else open
        with op(fn, "rt") as f:
            for line in f:
                if line.startswith(">"):
                    acc = line[1:].split()[0]
                    low = line.lower()
                    contig_type[acc] = "plasmid" if ("plasmid" in low or "extrachromosom" in low) else "chromosome"
    faa_path = os.path.join(PRODIGAL, f"{gcf}_proteins_named.faa.gz")
    prot_seq = {}
    prot_rep = {}
    curr_id = None
    chunks = []
    with gzip.open(faa_path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if curr_id is not None:
                    prot_seq[curr_id] = "".join(chunks)
                parts = line[1:].strip().split()
                curr_id = parts[0]
                contig_acc = parts[1].rsplit("_", 1)[0]
                prot_rep[curr_id] = contig_type.get(contig_acc, "chromosome")
                chunks = []
            else:
                chunks.append(line.strip())
        if curr_id is not None:
            prot_seq[curr_id] = "".join(chunks)
    return prot_seq, prot_rep

# ------------------------------------------------------------------------------
# PASO 1: Cargar las proteínas transposasas (BestHit) y el conteo crudo de hits
# para los genomas focales. El prefijo GCF_XXXXXXXXX se extrae de los primeros
# dos tokens separados por "_" del identificador renombrado.
# ------------------------------------------------------------------------------
best_hits = defaultdict(list)
with open(TNP_BEST) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        pid = parts[0]
        gcf = "_".join(pid.split("_")[:2])
        if gcf in FOCAL:
            best_hits[gcf].append((pid, parts[1], float(parts[2]), float(parts[11])))

raw_counts = defaultdict(int)
if os.path.exists(TNP_RAW):
    with open(TNP_RAW) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            gcf = "_".join(parts[0].split("_")[:2])
            if gcf in FOCAL:
                raw_counts[gcf] += 1

# ------------------------------------------------------------------------------
# PASO 2: Para cada genoma focal, correr DIAMOND all-vs-all en un directorio
# temporal y resumir identidades por pares dentro y entre replicones.
# ------------------------------------------------------------------------------
for gcf, name in FOCAL.items():
    print(f"\n=== {name} ({gcf}) ===")
    prot_seq, prot_rep = load_replicon_map(gcf)
    hits = best_hits[gcf]
    print(f"Total raw DIAMOND hits: {raw_counts[gcf]} | Distinct proteins (BestHit): {len(hits)}")
    by_fam = defaultdict(list)
    for pid, fam, pident_ref, bits in hits:
        by_fam[fam].append((pid, pident_ref, prot_rep.get(pid, "chromosome")))

    # Creamos una base DIAMOND temporal solo con las transposasas de este genoma
    # y corremos blastp all-vs-all con --ultra-sensitive y --max-target-seqs 0
    with tempfile.TemporaryDirectory() as tmpd:
        faa = os.path.join(tmpd, f"{gcf}_tnps.faa")
        db  = os.path.join(tmpd, f"{gcf}_tnps")
        tsv = os.path.join(tmpd, f"{gcf}_allvsall.tsv")
        with open(faa, "w") as out:
            for pid, fam, _, _ in hits:
                if pid in prot_seq:
                    out.write(f">{pid}\n{prot_seq[pid]}\n")
        subprocess.run(["diamond", "makedb", "--in", faa, "--db", db, "--quiet"], check=True)
        subprocess.run([
            "diamond", "blastp", "--db", db, "--query", faa, "--out", tsv,
            "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "evalue", "bitscore",
            "--ultra-sensitive", "--max-target-seqs", "0", "--evalue", "1e-5", "--quiet"
        ], check=True)
        # Guardamos la mayor identidad (mejor HSP) por cada par no ordenado (p1 < p2),
        # descartando auto-alineamientos (q == s).
        pair_id = {}
        with open(tsv) as f:
            for line in f:
                q, s, pident, qcov, scov, ev, bs = line.rstrip("\n").split("\t")
                if q == s:
                    continue
                key = tuple(sorted((q, s)))
                val = float(pident)
                if key not in pair_id or val > pair_id[key]:
                    pair_id[key] = val

    # PASO 3: Agregar estadísticas por familia (ordenadas de mayor a menor copias)
    # separando pares Chr-Chr, Pls-Pls y Chr-Pls.
    out_table = os.path.join(OUT_DIR, f"table3_intragenomic_pairwise_{gcf}_{name}.tsv")
    rows = []
    for fam, items in sorted(by_fam.items(), key=lambda kv: -len(kv[1])):
        n_tot = len(items)
        if n_tot < 2:
            continue
        chr_ids = [p for p, _, rep in items if rep == "chromosome"]
        pls_ids = [p for p, _, rep in items if rep == "plasmid"]
        ref_ids = [r for _, r, _ in items]

        all_pairs, chr_pairs, pls_pairs, cross_pairs = [], [], [], []
        pids = [p for p, _, _ in items]
        rep_of = {p: rep for p, _, rep in items}
        for i in range(len(pids)):
            for j in range(i + 1, len(pids)):
                key = tuple(sorted((pids[i], pids[j])))
                if key in pair_id:
                    v = pair_id[key]
                    all_pairs.append(v)
                    r1, r2 = rep_of[pids[i]], rep_of[pids[j]]
                    if r1 == "chromosome" and r2 == "chromosome":
                        chr_pairs.append(v)
                    elif r1 == "plasmid" and r2 == "plasmid":
                        pls_pairs.append(v)
                    else:
                        cross_pairs.append(v)

        def fmt(vals):
            if not vals:
                return ("NA", "NA", "NA")
            m = statistics.mean(vals)
            sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
            med = statistics.median(vals)
            return (round(m, 2), round(sd, 2), round(med, 2))

        am, asd, amed = fmt(all_pairs)
        cm, csd, _    = fmt(chr_pairs)
        pm, psd, _    = fmt(pls_pairs)
        xm, xsd, _    = fmt(cross_pairs)
        rm, rsd, _    = fmt(ref_ids)
        rows.append({
            "Tnp_Family": fam.replace("seq_", "tnp_"),
            "Total_Copies": n_tot,
            "Chr_Copies": len(chr_ids),
            "Pls_Copies": len(pls_ids),
            "Aligned_Pairs": len(all_pairs),
            "Total_Possible_Pairs": n_tot * (n_tot - 1) // 2,
            "Intra_Pairwise_Mean": am, "Intra_Pairwise_SD": asd, "Intra_Pairwise_Median": amed,
            "Chr_Chr_Mean": cm, "Chr_Chr_SD": csd,
            "Pls_Pls_Mean": pm, "Pls_Pls_SD": psd,
            "Chr_Pls_Mean": xm, "Chr_Pls_SD": xsd,
            "Ref_Identity_Mean": rm, "Ref_Identity_SD": rsd
        })

    # Guardamos la tabla final e imprimimos el Top 10 en pantalla para inspección rápida
    with open(out_table, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Saved {len(rows)} multicopy Tnp families -> {out_table}")
    for r in rows[:10]:
        print(f"  {r['Tnp_Family']:10s} n={r['Total_Copies']:3d} (chr={r['Chr_Copies']:2d}, pls={r['Pls_Copies']:2d}) | INTRA-GENOMIC id={r['Intra_Pairwise_Mean']}% (med {r['Intra_Pairwise_Median']}%, SD {r['Intra_Pairwise_SD']}) vs REF id={r['Ref_Identity_Mean']}% (SD {r['Ref_Identity_SD']})")