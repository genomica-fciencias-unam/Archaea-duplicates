#!/usr/bin/env python3
"""
================================================================================
15_prep_shared_tnp_trees.py — Identidad directa Arc-vs-Bac y FASTAs de 12 Tnp
================================================================================
Clase / Ruta C (¿Las transposasas compartidas son HGT inter-dominio o solo
homología antigua?):
  Que una familia de transposasas aparezca tanto en Archaea como en Bacteria
  al 40% de identidad NO prueba por sí solo transferencia horizontal reciente;
  podría tratarse de una superfamilia antiquísima presente desde antes de la
  separación de los dominios. Para distinguir ambos escenarios necesitamos dos
  evidencias directas sobre las 12 familias compartidas más prevalentes:
    1. La identidad directa de aminoácidos **Archaea contra Bacteria** (no
       contra la semilla de TnCentral): si encontramos copias arqueales con
       70%–85% de identidad frente a copias bacterianas, la hipótesis de
       divergencia desde LUCA queda descartada.
    2. Árboles filogenéticos ML mixtos (Archaea + Bacteria) con IQ-TREE 3 para
       verificar si hay anidamiento inter-dominio soportado (`UFBoot >= 80%`).

  Este script extrae todas las secuencias arqueales (Option 3) y bacterianas
  (eggNOG v5, vía `diamond getseq` en un solo flujo rápido), mide las
  identidades directas Arc-vs-Bac con DIAMOND `--ultra-sensitive` y construye
  12 FASTAs balanceados listos para `sge_15_shared_tnp_iqtree.sh`.

Criterios de selección y decisiones metodológicas:
  1. Top 12 familias compartidas (`TOP12_RAW`): las 12 familias `Shared_Arc_Bac`
     con mayor presencia en las 978 especies arqueales Option 3.
  2. Identidad directa Arc-vs-Bac:
     `diamond blastp --ultra-sensitive --max-target-seqs 50 --evalue 1e-5`
     filtrando hits con cobertura sobre la consulta `qcovhsp >= 50.0%`. Se
     reporta el máximo, percentil 95, mediana y conteos de proteínas arqueales
     con `>= 70%` y `>= 80%` de identidad frente a Bacteria.
  3. Muestreo balanceado para cada árbol ML (`*_combined.faa`):
     Se toma 1 secuencia por especie (hasta 60 Archaea + hasta 60 Bacteria =
     máximo 120 hojas por árbol, tamaño óptimo para alineamiento limpio y
     filogenia resolutiva). Cuando hay > 60 especies de Archaea, incluimos las
     20 con mayor identidad hacia Bacteria (para maximizar el poder de detectar
     HGT real si existe) más 40 elegidas al azar (semilla 42). Los encabezados
     llevan prefijo explícito `>ARC_` o `>BAC_` para el análisis de clados en 15b.

Archivos de entrada (Inputs):
  - `<work_dir>/master_archaea_metrics.tsv`
  - `<eggnog_taxa_db>`: `eggnog.taxa.db` (filtra `superkingdom == Bacteria`).
  - `<eggnog_dmnd>`: `eggnog_proteins.dmnd` (para extraer secuencias bacterianas).
  - `<isra_base>/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv`
  - `<work_dir>/tnp_crossdomain/tnp2086_vs_eggnog5090_uncapped.tsv` (de `sge_11`).
  - `<isra_base>/Genomas_ref_Archaea/GenomasCompletos/prodigal_results/<GCF>_proteins_named.faa.gz`

Archivos de salida (Outputs en `<work_dir>/tnp_shared_hgt_trees/`):
  - `<tnp_id>_all_{arc,bac}.faa` y `<tnp_id>_arc_vs_bac.tsv`: secuencias completas
    y alineamientos DIAMOND Arc-vs-Bac por familia.
  - `<tnp_id>_combined.faa`: FASTAs balanceados (<=60 ARC + <=60 BAC) para IQ-TREE.
  - `top12_shared_tnp_crossdomain_identity.tsv`: resumen de identidades directas
    inter-dominio (máximo, p95, mediana, conteos >=70% y >=80%).
  - `top12_manifest.tsv`: manifiesto consumido por `sge_15_shared_tnp_iqtree.sh`.

Uso:
  python3 scripts/15_prep_shared_tnp_trees.py <isra_base> <work_dir> <eggnog_dmnd> <eggnog_taxa_db>
================================================================================
"""

import csv
import gzip
import os
import random
import sqlite3
import statistics
import subprocess
import sys
from collections import defaultdict

random.seed(42)

ISRA_BASE = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("ARCHAEA_DATA_DIR", "data")
WORK_DIR  = sys.argv[2] if len(sys.argv) >= 3 else os.environ.get("WORK_DIR", "results")
EGG_DMND  = sys.argv[3] if len(sys.argv) >= 4 else os.environ.get("EGGNOG_DMND", "eggnog_db/eggnog_proteins.dmnd")
TAXA_DB   = sys.argv[4] if len(sys.argv) >= 5 else os.environ.get("EGGNOG_TAXA_DB", "eggnog_db/eggnog.taxa.db")

OUT_DIR = os.path.join(WORK_DIR, "tnp_shared_hgt_trees")
os.makedirs(OUT_DIR, exist_ok=True)

TOP12_RAW = [
    "seq_3057", "seq_6437", "seq_5643", "seq_3922", "seq_3016", "seq_3399",
    "seq_3702", "seq_9874", "seq_9862", "seq_8744", "seq_2183", "seq_9425"
]
TOP12_SET = set(TOP12_RAW)

MASTER_TSV = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
ARC_TNP    = os.path.join(ISRA_BASE, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")
BAC_UNCAP  = os.path.join(WORK_DIR, "tnp_crossdomain/tnp2086_vs_eggnog5090_uncapped.tsv")
PRODIGAL   = os.path.join(ISRA_BASE, "Genomas_ref_Archaea/GenomasCompletos/prodigal_results")

# ------------------------------------------------------------------------------
# PASO 1: Cargar las 978 especies Option 3 de Archaea
# ------------------------------------------------------------------------------
opt3_meta = {}
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["in_opt3_main"] == "TRUE":
            opt3_meta[r["GCF_ID"]] = r
opt3_set = set(opt3_meta.keys())

# ------------------------------------------------------------------------------
# PASO 2: Cargar la taxonomía NCBI (`eggnog.taxa.db`) para filtrar estrictamente
# proteínas pertenecientes al superreino Bacteria
# ------------------------------------------------------------------------------
conn = sqlite3.connect(TAXA_DB)
cur = conn.cursor()
tax_info = {}
for taxid, parent, spname, common, rank, track in cur.execute("SELECT taxid, parent, spname, common, rank, track FROM species"):
    tax_info[int(taxid)] = (rank, spname, [int(x) for x in track.split(",") if x.isdigit()] if track else [int(taxid)])
merged = {int(old): int(new) for old, new in cur.execute("SELECT taxid_old, taxid_new FROM merged")}
conn.close()

def is_bacteria(tid):
    tid = merged.get(tid, tid)
    info = tax_info.get(tid)
    if not info:
        return False
    for anc in info[2]:
        ai = tax_info.get(anc)
        if ai and ai[0] == "superkingdom":
            return ai[1] == "Bacteria"
    return False

# ------------------------------------------------------------------------------
# PASO 3: Recolectar todas las proteínas arqueales (Option 3) de las Top 12
# familias compartidas y extraer sus secuencias desde Prodigal
# ------------------------------------------------------------------------------
arc_by_fam = defaultdict(list)  # fam -> lista de (pid, gcf)
needed_arc_pids = set()
needed_gcfs = set()
with open(ARC_TNP) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        pid, fam = parts[0], parts[1]
        if fam not in TOP12_SET:
            continue
        gcf = "_".join(pid.split("_")[:2])
        if gcf in opt3_set:
            arc_by_fam[fam].append((pid, gcf))
            needed_arc_pids.add(pid)
            needed_gcfs.add(gcf)

print(f"[1] Found {len(needed_arc_pids)} Archaeal Tnp proteins across {len(needed_gcfs)} Option 3 species for top 12 families")

# Extract Archaeal sequences from Prodigal FAA files
arc_seqs = {}
for gcf in sorted(needed_gcfs):
    faa = os.path.join(PRODIGAL, f"{gcf}_proteins_named.faa.gz")
    if not os.path.exists(faa):
        continue
    curr = None
    buf = []
    with gzip.open(faa, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if curr in needed_arc_pids:
                    arc_seqs[curr] = "".join(buf)
                curr = line[1:].strip().split()[0]
                buf = []
            else:
                if curr in needed_arc_pids:
                    buf.append(line.strip())
        if curr in needed_arc_pids:
            arc_seqs[curr] = "".join(buf)

# ------------------------------------------------------------------------------
# PASO 4: Identificar las proteínas bacterianas (mejor familia por proteína) y
# extraerlas en una sola lectura en flujo con `diamond getseq` (truco clave para
# no descomprimir ni indexar manualmente los 21.8M de proteínas de eggNOG v5)
# ------------------------------------------------------------------------------
best_bac = {}
with open(BAC_UNCAP) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        fam, sseqid, pident, bits = parts[0], parts[1], float(parts[2]), float(parts[11])
        tid_str = sseqid.split(".", 1)[0]
        if not tid_str.isdigit():
            continue
        prev = best_bac.get(sseqid)
        if prev is None or bits > prev[1]:
            best_bac[sseqid] = (fam, bits, int(tid_str))

bac_by_fam = defaultdict(list)
needed_bac_ids = set()
for sseqid, (fam, bits, tid) in best_bac.items():
    if fam in TOP12_SET and is_bacteria(tid):
        bac_by_fam[fam].append((sseqid, tid))
        needed_bac_ids.add(sseqid)

print(f"[2] Found {len(needed_bac_ids)} Bacterial Tnp proteins in eggNOG v5 for top 12 families; streaming diamond getseq...")

# Stream diamond getseq ONCE to extract only needed_bac_ids
bac_seqs = {}
proc = subprocess.Popen(["diamond", "getseq", "--db", EGG_DMND], stdout=subprocess.PIPE, text=True)
curr = None
keep = False
buf = []
for line in proc.stdout:
    if line.startswith(">"):
        if keep and curr is not None:
            bac_seqs[curr] = "".join(buf)
        curr = line[1:].strip().split()[0]
        keep = (curr in needed_bac_ids)
        buf = []
    elif keep:
        buf.append(line.strip())
if keep and curr is not None:
    bac_seqs[curr] = "".join(buf)
returncode = proc.wait()
if returncode:
    raise subprocess.CalledProcessError(returncode, proc.args)
print(f"    Extracted {len(bac_seqs)}/{len(needed_bac_ids)} Bacterial protein sequences")

# ------------------------------------------------------------------------------
# PASO 5: Para cada una de las 12 familias compartidas:
#   (a) Correr DIAMOND ultra-sensible Archaea-vs-Bacteria para medir la
#       identidad directa inter-dominio (filtrando qcovhsp >= 50%).
#   (b) Armar el FASTA balanceado (hasta 60 Archaea + 60 Bacteria) para IQ-TREE 3.
# ------------------------------------------------------------------------------
summary_rows = []
manifest_rows = []
for idx, fam in enumerate(TOP12_RAW, 1):
    tnp_lbl = fam.replace("seq_", "tnp_")
    arc_list = [(p, g) for p, g in arc_by_fam[fam] if p in arc_seqs]
    bac_list = [(p, t) for p, t in bac_by_fam[fam] if p in bac_seqs]

    # Write full Arc & Bac FASTAs for exact cross-domain identity check
    arc_faa = os.path.join(OUT_DIR, f"{tnp_lbl}_all_arc.faa")
    bac_faa = os.path.join(OUT_DIR, f"{tnp_lbl}_all_bac.faa")
    with open(arc_faa, "w") as out:
        for p, g in arc_list:
            out.write(f">ARC__{p}\n{arc_seqs[p]}\n")
    with open(bac_faa, "w") as out:
        for p, t in bac_list:
            out.write(f">BAC__{p}\n{bac_seqs[p]}\n")

    bac_db = os.path.join(OUT_DIR, f"{tnp_lbl}_bacdb")
    cross_tsv = os.path.join(OUT_DIR, f"{tnp_lbl}_arc_vs_bac.tsv")
    subprocess.run(["diamond", "makedb", "--in", bac_faa, "--db", bac_db, "--quiet"], check=True)
    subprocess.run([
        "diamond", "blastp", "--query", arc_faa, "--db", bac_db, "--out", cross_tsv,
        "--outfmt", "6", "qseqid", "sseqid", "pident", "qcovhsp", "scovhsp", "evalue", "bitscore",
        "--ultra-sensitive", "--max-target-seqs", "50", "--evalue", "1e-5", "--quiet"
    ], check=True)
    os.remove(bac_db + ".dmnd")

    # Best cross-domain identity per Archaeal protein (requiring >=50% coverage)
    best_cross_per_arc = {}
    with open(cross_tsv) as f:
        for line in f:
            q, s, pident, qcov, scov, ev, bs = line.rstrip("\n").split("\t")
            if float(qcov) >= 50.0:
                val = float(pident)
                if q not in best_cross_per_arc or val > best_cross_per_arc[q]:
                    best_cross_per_arc[q] = val
    vals = sorted(best_cross_per_arc.values())
    max_id = round(max(vals), 2) if vals else 0.0
    p95_id = round(vals[int(0.95 * (len(vals) - 1))], 2) if vals else 0.0
    med_id = round(statistics.median(vals), 2) if vals else 0.0
    n_ge70 = sum(v >= 70.0 for v in vals)
    n_ge80 = sum(v >= 80.0 for v in vals)

    # Balanced tree FASTA: 1 rep per species up to 60 Archaea + 60 Bacteria
    arc_by_sp = {}
    for p, g in arc_list:
        if g not in arc_by_sp:
            arc_by_sp[g] = p
    bac_by_sp = {}
    for p, t in bac_list:
        if t not in bac_by_sp:
            bac_by_sp[t] = p

    sel_arc = list(arc_by_sp.items())
    if len(sel_arc) > 60:
        # Always include highest-cross-domain-identity Archaea + random sample
        sel_arc.sort(key=lambda kv: -best_cross_per_arc.get(f"ARC__{kv[1]}", 0.0))
        sel_arc = sel_arc[:20] + random.sample(sel_arc[20:], 40)
    sel_bac = list(bac_by_sp.items())
    if len(sel_bac) > 60:
        sel_bac = random.sample(sel_bac, 60)

    tree_faa = os.path.join(OUT_DIR, f"{tnp_lbl}_combined.faa")
    with open(tree_faa, "w") as out:
        for g, p in sel_arc:
            out.write(f">ARC_{p}\n{arc_seqs[p]}\n")
        for t, p in sel_bac:
            safe_p = p.replace(":", "_").replace("|", "_")
            out.write(f">BAC_{safe_p}\n{bac_seqs[p]}\n")

    summary_rows.append({
        "tnp_id": tnp_lbl,
        "n_arc_prots": len(arc_list), "n_arc_species": len(arc_by_sp),
        "n_bac_prots": len(bac_list), "n_bac_species": len(bac_by_sp),
        "max_cross_domain_pident": max_id,
        "p95_cross_domain_pident": p95_id,
        "med_cross_domain_pident": med_id,
        "n_arc_prots_ge70_to_bac": n_ge70,
        "n_arc_prots_ge80_to_bac": n_ge80,
        "tree_n_arc": len(sel_arc), "tree_n_bac": len(sel_bac),
    })
    manifest_rows.append((idx, tnp_lbl, tree_faa))
    print(f"  {tnp_lbl:10s} | Arc={len(arc_by_sp):3d} sp, Bac={len(bac_by_sp):4d} sp | Cross-domain max={max_id:5.1f}%, p95={p95_id:5.1f}%, med={med_id:5.1f}% | >=70%: {n_ge70}, >=80%: {n_ge80}")

with open(os.path.join(OUT_DIR, "top12_shared_tnp_crossdomain_identity.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(summary_rows)

with open(os.path.join(OUT_DIR, "top12_manifest.tsv"), "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["idx", "tnp_id", "faa_path"])
    for r in manifest_rows:
        w.writerow(r)

print("\n[3] Prepared all 12 shared Tnp cross-domain alignments for IQ-TREE 3.")
