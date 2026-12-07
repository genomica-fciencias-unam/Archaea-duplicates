#!/usr/bin/env python3
"""
================================================================================
09_analyze_hgt_layer1.py — Capa 1 de HGT: Alien Index y h_U con exclusión de clado
================================================================================
Clase / Ruta B (¿Qué fracción de los duplicados arqueales tiene firma de HGT?):
  En la Capa 1 usamos similitud de secuencia contra el universo taxonómico
  completo de eggNOG v5 (21.8 millones de proteínas en 5,090 genomas
  representativos de Archaea, Bacteria y Eukaryota).
  Pero ojo con el error clásico de mirar solo el "mejor hit": el mejor hit de
  una proteína de *Haloferax* casi siempre será otra especie de *Haloferax* o de
  la misma familia, aunque el gen haya llegado ayer de una bacteria! Por eso
  aplicamos **exclusión de clado cercano** (mismo género o misma familia):
  comparamos el mejor hit arqueal *fuera de la propia familia* (ingroup) contra
  el mejor hit en otro dominio (Bacteria/Eukaryota) o en otro filo arqueal
  (outgroup).

Criterios de selección y decisiones metodológicas:
  1. Puente limpio GTDB -> NCBI (`gcf_ncbi`):
     Como nuestra tabla maestra usa taxonomía GTDB y `eggnog.taxa.db` usa
     taxonomía NCBI, en una primera pasada inferimos el filo, clase, familia y
     género NCBI de cada genoma consultando los mejores hits de sus 50 genes
     control de copia única. Así la exclusión de clado propio no falla por
     cambios de nomenclatura entre GTDB y NCBI.
  2. Filtro de alineamiento por hit:
     Se exigen hits con cobertura sobre la consulta `qcovhsp >= 50.0%` para
     evitar falsos positivos por dominios cortos promiscuos.
  3. Índices cuantitativos estándar (Gladyshev / HGTector):
     - Índice HGT basado en bitscore: `h_U = B_out - B_in`
     - Alien Index basado en E-value: `AI = ln(E_in + 1e-200) - ln(E_out + 1e-200)`
  4. Reglas de clasificación por proteína:
     - `Putative_Interdomain_HGT`: mejor hit Bacteria/Eukaryota con
       `bitscore >= 50`, `h_U >= 30` y `AI > 0`.
     - `Putative_Interphylum_HGT`: no cumple inter-dominio, pero el mejor hit
       en otro filo arqueal tiene `bitscore >= 50`, `h_U >= 30` y `AI > 0`.
     - `Native_Archaeal_Ingroup`: mejor hit ingroup arqueal con `bitscore >= 50`.
     - `No_NonSelf_Hit` / `Weak_or_Unclassified`: sin hits fuera del clado o
       bitscore < 50 (se excluyen del denominador al calcular tasas de HGT).
  5. Prueba de asimetría intragenómica (por clúster al 40%):
     Para cada familia multicopia no-transposasa con >= 2 copias evaluables,
     clasificamos si TODAS las copias son nativas (`All_Native_Putative_Paralog`),
     TODAS son foráneas (`All_Foreign_HGT_Family`) o si coexisten copias nativas
     y foráneas (`Mixed_Asymmetric_Xenolog_Paralog`).

Archivos de entrada (Inputs):
  - `<eggnog_taxa_db>`: base SQLite `eggnog.taxa.db` (tablas `species` y `merged`).
  - `<work_dir>/hgt_layer1/layer1_query_metadata.tsv` (del script 04).
  - `<work_dir>/hgt_layer1/l1_chunk_01..16_hits.tsv` (salidas de DIAMOND de
    `sge_06_hgt_layer1_diamond.sh`).

Archivos de salida (Outputs en `<work_dir>/hgt_results/`):
  - `layer1_protein_hgt_scores.tsv`: tabla proteína por proteína con sus
    bitscores (`best_in_bits`, `best_bac_bits`, `best_out_arc_bits`), `h_U`,
    `AI`, `delta_gc`, `min_orf_dist_to_tnp` y `hgt_class`.
  - `layer1_summary_by_tier.tsv`: tasas porcentuales de HGT inter-dominio,
    cualquier HGT y origen nativo arqueal para cada estrato (Single-copy,
    Dup 40-only, Dup 70-only, Dup 90% y All Dup 40%+), usadas en la Fig. 4a.

Uso:
  python3 scripts/09_analyze_hgt_layer1.py <work_dir> <eggnog_taxa_db>
================================================================================
"""

import csv
import glob
import math
import os
import sqlite3
import statistics
import sys
from collections import Counter, defaultdict

WORK_DIR = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("WORK_DIR", "results")
TAXA_DB  = sys.argv[2] if len(sys.argv) >= 3 else os.environ.get("EGGNOG_TAXA_DB", "eggnog_db/eggnog.taxa.db")

HGT_L1_DIR = os.path.join(WORK_DIR, "hgt_layer1")
OUT_DIR    = os.path.join(WORK_DIR, "hgt_results")
os.makedirs(OUT_DIR, exist_ok=True)

# ------------------------------------------------------------------------------
# PASO 1: Cargar la jerarquía taxonómica NCBI desde `eggnog.taxa.db`
# Incluye el mapa de `merged` para resolver taxids obsoletos sin perder hits.
# ------------------------------------------------------------------------------
print("[1] Loading NCBI taxonomy hierarchy from eggnog.taxa.db...")
conn = sqlite3.connect(TAXA_DB)
cur = conn.cursor()
tax_info = {}  # taxid -> (parent, rank, name, track_list)
for taxid, parent, spname, common, rank, track in cur.execute("SELECT taxid, parent, spname, common, rank, track FROM species"):
    tax_info[int(taxid)] = (rank, spname, [int(x) for x in track.split(",") if x.isdigit()] if track else [int(taxid)])
merged = {int(old): int(new) for old, new in cur.execute("SELECT taxid_old, taxid_new FROM merged")}
conn.close()

rank_cache = {}
def get_ranks(tid):
    tid = merged.get(tid, tid)
    if tid in rank_cache:
        return rank_cache[tid]
    info = tax_info.get(tid)
    if not info:
        rank_cache[tid] = {}
        return {}
    res = {}
    for anc in info[2]:
        ai = tax_info.get(anc)
        if ai and ai[0] in ("superkingdom", "phylum", "class", "order", "family", "genus"):
            res[ai[0]] = ai[1]
    rank_cache[tid] = res
    return res

# ------------------------------------------------------------------------------
# PASO 2: Cargar metadatos de las proteínas consulta y limpiar nombres GTDB
# ------------------------------------------------------------------------------
qmeta = {}
with open(os.path.join(HGT_L1_DIR, "layer1_query_metadata.tsv")) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        # Limpiamos prefijos GTDB (g__, f__, c__) y sufijos de partición (_A, _B)
        g_clean = r["genus"].replace("g__", "").split("_")[0]
        f_clean = r["family"].replace("f__", "").split("_")[0]
        c_clean = r["class"].replace("c__", "").split("_")[0]
        r["g_clean"] = g_clean
        r["f_clean"] = f_clean
        r["c_clean"] = c_clean
        qmeta[r["protein_id"]] = r
print(f"[2] Loaded metadata for {len(qmeta)} Layer 1 query proteins")

# ------------------------------------------------------------------------------
# PASO 3 (Primera pasada): Inferir el clado NCBI nativo de cada genoma a partir
# de los mejores hits arqueales de sus genes control de copia única (`dup_tier == "0"`).
# Truco clave: esto crea un puente exacto entre GTDB y la taxonomía NCBI de eggNOG.
# ------------------------------------------------------------------------------
hit_files = sorted(glob.glob(os.path.join(HGT_L1_DIR, "l1_chunk_*_hits.tsv")))
print(f"[3] Scanning {len(hit_files)} DIAMOND Layer 1 hit files...")

# DIAMOND escribe todos los hits de una misma consulta de forma contigua, así
# que podemos procesarlos en flujo (streaming) sin saturar la memoria RAM.
gcf_ncbi_votes = defaultdict(lambda: defaultdict(Counter))

for hf in hit_files:
    seen_q = set()
    with open(hf) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            q = parts[0]
            if q in seen_q:
                continue
            seen_q.add(q)
            m = qmeta.get(q)
            if not m or m["dup_tier"] != "0":
                continue
            tid_str = parts[1].split(".", 1)[0]
            if not tid_str.isdigit():
                continue
            rk = get_ranks(int(tid_str))
            if rk.get("superkingdom") == "Archaea":
                gcf = m["GCF_ID"]
                for k in ("phylum", "class", "order", "family", "genus"):
                    if k in rk:
                        gcf_ncbi_votes[gcf][k][rk[k]] += 1

gcf_ncbi = {}
for gcf in {m["GCF_ID"] for m in qmeta.values()}:
    gcf_ncbi[gcf] = {}
    for k in ("phylum", "class", "order", "family", "genus"):
        if gcf_ncbi_votes[gcf][k]:
            gcf_ncbi[gcf][k] = gcf_ncbi_votes[gcf][k].most_common(1)[0][0]
print(f"    Mapped {len(gcf_ncbi)} query genomes to NCBI clades in eggNOG v5")

# ------------------------------------------------------------------------------
# PASO 4 (Segunda pasada): Calcular h_U y Alien Index (AI) excluyendo el propio
# género y la propia familia arqueal, y resumir por estrato + asimetría por clúster.
# ------------------------------------------------------------------------------
def score_query(q, hits):
    m = qmeta.get(q)
    if not m:
        return None
    gcf = m["GCF_ID"]
    self_tax = gcf_ncbi.get(gcf, {})
    self_genus  = self_tax.get("genus") or m["g_clean"]
    self_family = self_tax.get("family") or m["f_clean"]
    self_phylum = self_tax.get("phylum")

    best_in_bits = 0.0
    best_in_eval = 1.0
    best_bac_bits = 0.0
    best_bac_eval = 1.0
    best_out_arc_bits = 0.0
    best_out_arc_eval = 1.0
    best_out_domain = "None"
    n_nonself = 0

    for sid, pident, qcov, scov, ev, bits in hits:
        if qcov < 50.0:
            continue
        tid_str = sid.split(".", 1)[0]
        if not tid_str.isdigit():
            continue
        rk = get_ranks(int(tid_str))
        dom = rk.get("superkingdom", "")
        if not dom:
            continue
        # Exclude close/self clade (same genus or same family within Archaea)
        if dom == "Archaea":
            h_gen = rk.get("genus", "")
            h_fam = rk.get("family", "")
            if (self_genus and h_gen == self_genus) or (self_family and h_fam == self_family):
                continue
            n_nonself += 1
            h_phy = rk.get("phylum", "")
            if self_phylum and h_phy and h_phy != self_phylum:
                if bits > best_out_arc_bits:
                    best_out_arc_bits = bits
                    best_out_arc_eval = ev
            else:
                if bits > best_in_bits:
                    best_in_bits = bits
                    best_in_eval = ev
        elif dom in ("Bacteria", "Eukaryota"):
            n_nonself += 1
            if bits > best_bac_bits:
                best_bac_bits = bits
                best_bac_eval = ev
                best_out_domain = dom

    # Compute Inter-domain HGT (Bacteria/Euk vs non-self ingroup Archaea)
    # and Any-outgroup HGT (Bacteria/Euk OR different Archaeal phylum vs ingroup Archaea)
    best_any_out_bits = max(best_bac_bits, best_out_arc_bits)
    best_any_out_eval = best_bac_eval if best_bac_bits >= best_out_arc_bits else best_out_arc_eval

    hU_interdomain = best_bac_bits - best_in_bits
    hU_any_out     = best_any_out_bits - best_in_bits
    ai_interdomain = math.log(best_in_eval + 1e-200) - math.log(best_bac_eval + 1e-200)
    ai_any_out     = math.log(best_in_eval + 1e-200) - math.log(best_any_out_eval + 1e-200)

    # Classification thresholds (standard HGTector / Gladyshev criteria: h_U >= 30 & AI > 0 & out_bits >= 50)
    if n_nonself == 0:
        cls = "No_NonSelf_Hit"
    elif best_bac_bits >= 50 and hU_interdomain >= 30 and ai_interdomain > 0:
        cls = "Putative_Interdomain_HGT"
    elif best_out_arc_bits >= 50 and (best_out_arc_bits - best_in_bits) >= 30 and (math.log(best_in_eval + 1e-200) - math.log(best_out_arc_eval + 1e-200)) > 0:
        cls = "Putative_Interphylum_HGT"
    elif best_in_bits >= 50:
        cls = "Native_Archaeal_Ingroup"
    else:
        cls = "Weak_or_Unclassified"

    return {
        "protein_id": q, "GCF_ID": gcf, "phylum": m["phylum"], "class": m["class"],
        "dup_tier": m["dup_tier"], "ind40_rep": m["ind40_rep"], "ind90_rep": m["ind90_rep"],
        "is_tnp": m["is_tnp"], "delta_gc": m["delta_gc"], "min_orf_dist_to_tnp": m["min_orf_dist_to_tnp"],
        "best_in_bits": round(best_in_bits, 1), "best_bac_bits": round(best_bac_bits, 1),
        "best_out_arc_bits": round(best_out_arc_bits, 1),
        "hU_interdomain": round(hU_interdomain, 1), "hU_any_out": round(hU_any_out, 1),
        "AI_interdomain": round(ai_interdomain, 2), "AI_any_out": round(ai_any_out, 2),
        "hgt_class": cls
    }

prot_results = {}
for hf in hit_files:
    curr_q = None
    buf = []
    with open(hf) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            q = parts[0]
            if q != curr_q:
                if curr_q is not None:
                    r = score_query(curr_q, buf)
                    if r:
                        prot_results[curr_q] = r
                curr_q = q
                buf = []
            buf.append((parts[1], float(parts[2]), float(parts[4]), float(parts[5]), float(parts[6]), float(parts[7])))
        if curr_q is not None:
            r = score_query(curr_q, buf)
            if r:
                prot_results[curr_q] = r

# Include queries with zero DIAMOND hits at all
for q, m in qmeta.items():
    if q not in prot_results:
        prot_results[q] = score_query(q, [])

# Save per-protein Layer 1 table
out_prot = os.path.join(OUT_DIR, "layer1_protein_hgt_scores.tsv")
with open(out_prot, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(next(iter(prot_results.values())).keys()), delimiter="\t")
    w.writeheader()
    w.writerows(prot_results.values())
print(f"[4] Saved per-protein Layer 1 scores -> {out_prot}")

# Print summary by duplication tier (non-Tnp proteins only, among proteins WITH non-self hits)
print("\n=== PHASE 4 LAYER 1: PUTATIVE XENOLOG RATES BY TIER (non-Tnp proteins with non-self hits) ===")
tier_rows = []
for lbl, tiers in [("Single-copy ctrl", {"0"}), ("Dup 40-only", {"40"}), ("Dup 70-only", {"70"}), ("Dup 90%", {"90"}), ("All Dup 40%+", {"40","70","90"})]:
    sub = [r for r in prot_results.values() if r["is_tnp"] == "FALSE" and r["dup_tier"] in tiers]
    with_hit = [r for r in sub if r["hgt_class"] not in ("No_NonSelf_Hit", "Weak_or_Unclassified")]
    n_tot = len(sub)
    n_eval = len(with_hit)
    n_inter = sum(r["hgt_class"] == "Putative_Interdomain_HGT" for r in with_hit)
    n_phy   = sum(r["hgt_class"] == "Putative_Interphylum_HGT" for r in with_hit)
    n_nat   = sum(r["hgt_class"] == "Native_Archaeal_Ingroup" for r in with_hit)
    pct_inter = 100.0 * n_inter / n_eval if n_eval else 0
    pct_any   = 100.0 * (n_inter + n_phy) / n_eval if n_eval else 0
    pct_nat   = 100.0 * n_nat / n_eval if n_eval else 0
    print(f"  {lbl:17s} | total={n_tot:5d} | eval={n_eval:5d} | Interdomain HGT={pct_inter:5.2f}% | Any HGT(Dom+Phy)={pct_any:5.2f}% | Native Archaea={pct_nat:5.2f}%")
    tier_rows.append({"tier": lbl, "n_total": n_tot, "n_evaluated": n_eval, "n_interdomain_hgt": n_inter, "n_interphylum_hgt": n_phy, "n_native": n_nat, "pct_interdomain_hgt": round(pct_inter, 2), "pct_any_hgt": round(pct_any, 2), "pct_native": round(pct_nat, 2)})

with open(os.path.join(OUT_DIR, "layer1_summary_by_tier.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(tier_rows[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(tier_rows)

# Within-genome cluster asymmetry test (Paralog vs Xenolog inside each intragenomic 40% family!)
clusters_40 = defaultdict(list)
for r in prot_results.values():
    if r["is_tnp"] == "FALSE" and r["ind40_rep"]:
        clusters_40[(r["GCF_ID"], r["ind40_rep"])].append(r)

asym_counts = Counter()
for key, mems in clusters_40.items():
    eval_mems = [r for r in mems if r["hgt_class"] not in ("No_NonSelf_Hit", "Weak_or_Unclassified")]
    if len(eval_mems) < 2:
        continue
    n_hgt = sum(r["hgt_class"] in ("Putative_Interdomain_HGT", "Putative_Interphylum_HGT") for r in eval_mems)
    if n_hgt == 0:
        asym_counts["All_Native_Putative_Paralog"] += 1
    elif n_hgt == len(eval_mems):
        asym_counts["All_Foreign_HGT_Family"] += 1
    else:
        asym_counts["Mixed_Asymmetric_Xenolog_Paralog"] += 1

tot_cl = sum(asym_counts.values())
print(f"\n=== WITHIN-GENOME MULTICOPY CLUSTER CLASSIFICATION (n={tot_cl} evaluated non-Tnp families) ===")
for k, v in asym_counts.most_common():
    print(f"  {k:36s}: {v:5d} ({100.0*v/tot_cl:5.2f}%)")
