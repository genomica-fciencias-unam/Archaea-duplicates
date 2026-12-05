#!/usr/bin/env python3
"""
18_species_pangenomes.py
Point 3B: Complementary within-species pangenome analysis on the top 10
well-sampled GTDB archaeal species (>=13 genomes each, 304 genomes total):
  1) Quantifies within-species stability (median, IQR, CV) of intragenomic
     duplication fraction (40%, 70%, 90%) across strains -> validates selecting
     1 representative genome per species.
  2) Builds a per-species pangenome via MMseqs2 (50% id, 70% bidirectional cov),
     partitioning orthologous clusters into Core (>=95% strains), Shell (15-95%),
     and Cloud (<15%).
  3) Maps each protein's intragenomic duplication tier (single-copy, 40%-only,
     70%-only, 90%, and transposase) onto Core / Shell / Cloud and runs
     Fisher's exact tests showing whether 90% duplicates & transposases reside
     predominantly in the accessory/cloud pangenome.

Usage:
  python3 18_species_pangenomes.py <isra_base> <work_dir>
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

# 1. Find top 10 most-sampled GTDB species in our 1,812 GTDB-matched genomes
sp_genomes = defaultdict(list)
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["species"] and r["species"] != "":
            sp_genomes[r["species"]].append(r)

top10 = sorted(sp_genomes.items(), key=lambda kv: -len(kv[1]))[:10]
print(f"[1] Top 10 well-sampled GTDB species (total {sum(len(v) for _, v in top10)} genomes):")
for sp, lst in top10:
    print(f"    {sp:32s}: n={len(lst)} ({lst[0]['class']})")

# Load Tnp proteins
top10_gcfs = {r["GCF_ID"] for _, lst in top10 for r in lst}
tnp_prots = set()
with open(TNP_BEST) as f:
    for line in f:
        pid = line.split("\t", 1)[0]
        if "_".join(pid.split("_")[:2]) in top10_gcfs:
            tnp_prots.add(pid)

summary_rows = []
for sp, lst in top10:
    n_strains = len(lst)
    gcfs = [r["GCF_ID"] for r in lst]

    # Within-species stability of intragenomic duplication (N-1 %)
    p40 = [float(r["pct_ex40"]) for r in lst]
    p70 = [float(r["pct_ex70"]) for r in lst]
    p90 = [float(r["pct_ex90"]) for r in lst]
    cv40 = (statistics.stdev(p40) / statistics.mean(p40)) if statistics.mean(p40) > 0 else 0
    cv90 = (statistics.stdev(p90) / statistics.mean(p90)) if statistics.mean(p90) > 0 else 0

    # Load per-protein intragenomic tier for these strains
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

    # Build species pangenome via MMseqs2 (50% identity, 70% bidirectional coverage)
    with tempfile.TemporaryDirectory() as tmpd:
        all_faa = os.path.join(tmpd, "all.faa")
        with open(all_faa, "w") as out:
            for gcf in gcfs:
                faa_gz = os.path.join(PRODIGAL, f"{gcf}_proteins_named.faa.gz")
                if os.path.exists(faa_gz):
                    with gzip.open(faa_gz, "rt") as fin:
                        out.write(fin.read())
        pref = os.path.join(tmpd, "pan")
        subtmp = os.path.join(tmpd, "mmtmp")
        os.makedirs(subtmp, exist_ok=True)
        subprocess.run([
            "mmseqs", "easy-cluster", all_faa, pref, subtmp,
            "--min-seq-id", "0.50", "-c", "0.7", "--cov-mode", "0", "--threads", "4"
        ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

        pan_clusters = defaultdict(list)
        with open(pref + "_cluster.tsv") as f:
            for line in f:
                rep, mem = line.rstrip("\n").split("\t")[:2]
                pan_clusters[rep].append(mem)

    # Partition pangenome clusters into Core (>=95% strains), Shell (15-95%), Cloud (<15%)
    tier_comp = defaultdict(Counter)  # tier -> Counter({'Core', 'Shell', 'Cloud'})
    pan_size = len(pan_clusters)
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

    # Fisher test: Accessory (Shell+Cloud) enrichment in Dup90 (non-Tnp) vs SingleCopy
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
