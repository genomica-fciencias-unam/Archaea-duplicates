#!/usr/bin/env python3
"""
08_analyze_eggnog_enrichment.py
Parses all 16 eggNOG-mapper chunks for the 978 Option 3 archaeal species,
applies a strictly curated Pfam-domain MGE classifier (excluding generic HTH
transcriptional regulators and plasmid partition proteins), and performs formal
one-sided Fisher's exact tests with Benjamini-Hochberg FDR correction comparing
intragenomic duplicated families (40%, 70%, 90%, and NB-GLMM FDR outliers)
against the single-copy proteome background across:
  1) COG functional categories (separating curated Mobile Elements cleanly)
  2) Consolidated Pfam domains / families
  3) KEGG Orthologs (KOs)

Also computes per-genome curated MGE fraction (Pfam-MGE union TnCentral hits)
to support the full MGE ablation test.

Usage:
  python3 08_analyze_eggnog_enrichment.py <work_dir>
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

# Curated, specific transposase / IS / integrase / mobile-element Pfam regex
# Deliberately EXCLUDES generic HTH_* regulators and plasmid maintenance/partition (ParA/ParB)
PFAM_TNP_RE = re.compile(
    r"^(DDE_Tnp.*|DDE_[0-9]+|Transposase.*|.*_Tnp(_.*)?|Tnp[A-Z0-9_]*|"
    r"HTH_Tnp.*|HTH_OrfB.*|OrfB_IS605|OrfB_Zn_ribbon|DEDD_Tnp.*|Y1_Tnp|"
    r"IstB_IS21|DUF772|DUF4096|DUF4158|DUF3501|rve|rve_[0-9]+|Phage_integrase|"
    r"Phage_int_SAM.*|Int_C.*|Recombinase|Resolvase|Mu_transposase|IS[0-9]+.*|"
    r"Relaxase|Mob_Pre|MobA_MobL|MobC|T4SS.*|VirB.*|Tra[A-Z0-9_]+|Phage_.*)$",
    re.IGNORECASE,
)

# Narrower transposase-only Pfam regex for consolidating redundant Fig 3b labels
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

# 1. Load global cluster summary for the 978 Option 3 species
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

# 2. Load all eggNOG-mapper annotation chunks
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

# 3. Assign clean functional categories to every annotated cluster
# Count weighted by protein counts (single-copy vs dup40 vs dup70 vs dup90 vs outlier_dup)
# AND also at the cluster level (cluster has >=1 dup vs cluster is strictly single-copy across all 978 species)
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
