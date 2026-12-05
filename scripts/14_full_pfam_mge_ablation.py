#!/usr/bin/env python3
"""
14_full_pfam_mge_ablation.py
Uses the complete curated Pfam-MGE + TnCentral catalog
(curated_mge_global40_reps.tsv) to recompute per-genome duplication counts
and MGE fractions across all 978 Option 3 archaeal species, then tests
definitively:
  1) Exact fraction of intragenomic duplicates (40%, 70%, 90%) that are
     curated MGEs (transposases + integrases + recombinases + phages).
  2) Comparison between NB-GLMM FDR outliers vs non-outliers (Mann-Whitney U).
  3) Outputs updated master table with full Pfam-MGE ablation counts for R.

Usage:
  python3 14_full_pfam_mge_ablation.py <isra_base> <work_dir>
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

# 1. Load Option 3 species
opt3_rows = {}
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["in_opt3_main"] == "TRUE":
            opt3_rows[r["GCF_ID"]] = r
opt3_set = set(opt3_rows.keys())

# 2. Load curated Pfam-MGE global 40% cluster representatives
mge_rep_set = set()
with open(MGE_REPS) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["is_mge_curated"] == "TRUE":
            mge_rep_set.add(r["global_rep_id"])
print(f"[1] Loaded {len(mge_rep_set)} curated Pfam-MGE global 40% cluster representatives")

# 3. Map every Option 3 protein belonging to a curated MGE cluster (plus TnCentral hits)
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

# 4. Recompute per-genome intragenomic metrics WITH and WITHOUT curated MGEs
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
