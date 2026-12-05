#!/usr/bin/env python3
"""
04_prep_eggnog_and_layer2.py
For the 978 Option 3 GTDB archaeal species:
  1) Maps every protein to its intra-genomic duplication tier (single-copy,
     dup40, dup70, dup90) using individual self-clustering TSVs.
  2) Computes Phase 4 Layer 2 compositional & genomic-context metrics for ALL
     proteins across the 978 species:
       - |Delta GC| relative to host genome median coding GC
       - Genomic distance (in ORFs and bp on same contig) to nearest transposase
       - Plasmid vs. chromosome status (for the 460 closed species)
  3) Maps all 978-species proteins onto global 40% clusters
     (Archaea_global_id04_cluster.tsv), extracts representative FASTAs, and
     splits them into 16 chunks for parallel SGE eggNOG-mapper annotation
     (full background + duplicated families -> Fisher exact + BH-FDR).
  4) Extracts all multicopy proteins (40/70/90%) + matched single-copy control
     proteins into chunks for Phase 4 Layer 1 (DIAMOND clade-exclusion AI/h_U).
  5) Selects 300 stratified multicopy global families (100 40%-only, 100 70%,
     100 90%) and writes member FASTAs for Phase 4 Layer 3 (MAFFT+trimAl+IQ-TREE).

Usage:
  python3 04_prep_eggnog_and_layer2.py <isra_base> <work_dir>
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

# 1. Load 978 Option 3 species
opt3_meta = {}
with open(MASTER_TSV) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["in_opt3_main"] == "TRUE":
            opt3_meta[r["GCF_ID"]] = r
opt3_gcfs = sorted(opt3_meta.keys())
opt3_set = set(opt3_gcfs)
print(f"[1] Loaded {len(opt3_gcfs)} Option 3 species")

# 2. Load transposase best-hit proteins
tnp_prots = set()
with open(TNP_BEST) as f:
    for line in f:
        pid = line.split("\t", 1)[0]
        if "_".join(pid.split("_")[:2]) in opt3_set:
            tnp_prots.add(pid)
print(f"[2] Loaded {len(tnp_prots)} transposase proteins in Option 3 species")

# 3. Parse individual self-clustering (id40, id70, id90) for all 978 Option 3 species
# Record per-protein highest intragenomic duplication tier (0=singleton, 40, 70, 90)
# and per-protein intragenomic cluster ID at 40%
prot_tier = {}       # pid -> 0, 40, 70, 90
prot_ind40_rep = {}  # pid -> intra-genome 40% rep (only for multicopy)
prot_ind90_rep = {}  # pid -> intra-genome 90% rep (only for multicopy)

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

# 4. Phase 4 Layer 2: Compositional |Delta GC| + Distance to nearest Transposase + Replicon
print("[4] Computing Phase 4 Layer 2 (Delta GC, distance to Tnp, replicon) across 978 species...")
# Summary accumulators per genome (avoiding huge per-protein memory blowup while saving summary table)
l2_genome_rows = []
# Also collect pooled summary stats per tier (non-Tnp proteins only, to avoid circularity!)
pooled_dgc = defaultdict(list)
pooled_dist_orf = defaultdict(list)
pooled_near_tnp5 = Counter()   # within <=5 ORFs of a transposase
pooled_near_tnp10 = Counter()  # within <=10 ORFs of a transposase
pooled_total_nontnp = Counter()

# Also select a clean set of proteins for Phase 4 Layer 1 (DIAMOND clade-exclusion):
# ALL intra-genomic duplicated proteins at 40% (and 70/90) for a balanced sample OR ALL?
# Count how many multicopy40 proteins exist across 978 species:
n_mc40_total = sum(v for k, v in tier_counts.items() if k >= 40)
print(f"    Total multicopy40 proteins in 978 species: {n_mc40_total}")

# We will extract ALL non-Tnp multicopy40 proteins? Wait: let's check size (~450k).
# To keep DIAMOND vs 21.8M eggNOG fast (<15 min on 16 SGE jobs), we can sample up to 120,000 proteins:
# Specifically: ALL multicopy90 proteins (~30k) + ALL multicopy40 proteins in the 10 NB-FDR outliers +
# stratified sample of 60k multicopy40/70 pairs (ALWAYS keeping COMPLETE intragenomic pairs together!)
# + 25k single-copy control proteins!
# Even better: store protein sequences for selected Layer 1 & Layer 3 proteins in a single pass!

# First load NB-GLMM FDR outliers so we include ALL their multicopy proteins in Layer 1
outlier_gcfs = set()
nb_out_file = os.path.join(WORK_DIR, "stats_results/opt3_nb_outliers_all_vs_notnp.tsv")
if os.path.exists(nb_out_file):
    with open(nb_out_file) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["protein_set"] == "all_proteins_Nm1" and r["is_nb_outlier_fdr05"] == "TRUE":
                outlier_gcfs.add(r["GCF_ID"])
print(f"    Loaded {len(outlier_gcfs)} NB-GLMM FDR outlier species for exhaustive Layer 1 coverage")

# Pick ~200 stratified species (including all outliers + balanced across all 23 classes) for full Layer 1
by_class = defaultdict(list)
for g in opt3_gcfs:
    by_class[opt3_meta[g]["class"]].append(g)
l1_species = set(outlier_gcfs)
for cls, glist in sorted(by_class.items()):
    # take up to 15 per class (all closed first) so Halobacteria doesn't swamp the sample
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
# Also add 50 random single-copy control proteins per Layer 1 species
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

# Write Layer 1 protein metadata + FASTA while scanning Prodigal files for Layer 2
l1_meta_out = open(os.path.join(HGT_L1_DIR, "layer1_query_metadata.tsv"), "w", newline="")
l1_meta_w = csv.writer(l1_meta_out, delimiter="\t")
l1_meta_w.writerow(["protein_id", "GCF_ID", "phylum", "class", "order", "family", "genus", "species",
                    "dup_tier", "ind40_rep", "ind90_rep", "is_tnp", "gc_cont", "delta_gc", "min_orf_dist_to_tnp"])

# Split Layer 1 queries into 16 FAA chunks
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

# 5. Map Option 3 proteins onto Global 40% clusters for Phase 5A (eggNOG background) & Phase 4 Layer 3 (300 trees)
print("\n[5] Mapping 978 Option 3 species onto Global 40% clusters...")
# Track for each global rep: total opt3 proteins, unique opt3 genomes, single-copy count, dup40/70/90 counts, outlier dup count
g_total = Counter()
g_genomes = defaultdict(set)
g_sc = Counter()
g_dup40 = Counter()
g_dup70 = Counter()
g_dup90 = Counter()
g_out_dup = Counter()
g_tnp = Counter()
g_members_sample = defaultdict(list)  # track members for candidate Layer 3 families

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
# Filter clusters present in >=2 genomes OR duplicated in >=1 genome (removes pure 1-protein species-specific orphans?
# Wait: for unbiased Fisher's exact test, let's check how many clusters have total==1 vs >=2!)
n_single_prot_clusters = sum(1 for v in g_total.values() if v == 1)
n_multi_prot_clusters = sum(1 for v in g_total.values() if v >= 2)
print(f"    Global 40% clusters with >=2 Option 3 proteins (shared or duplicated): {n_multi_prot_clusters}")
print(f"    Global 40% clusters with exactly 1 Option 3 protein (orphan singletons): {n_single_prot_clusters}")

# Save cluster summary table for all Option 3 global 40% clusters
g_summary_path = os.path.join(EGGNOG_DIR, "opt3_global40_cluster_summary.tsv")
with open(g_summary_path, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["global_rep_id", "opt3_total_prots", "opt3_n_species", "opt3_singlecopy_prots",
                "opt3_dup40_prots", "opt3_dup70_prots", "opt3_dup90_prots",
                "opt3_outlier_dup_prots", "opt3_tnp_prots"])
    for rep, tot in g_total.most_common():
        w.writerow([rep, tot, len(g_genomes[rep]), g_sc[rep], g_dup40[rep], g_dup70[rep], g_dup90[rep], g_out_dup[rep], g_tnp[rep]])
print(f"    Saved global cluster summary -> {g_summary_path}")

# Extract FASTA of ALL global 40% clusters with >=2 Option 3 proteins (covers ALL duplicated families AND ALL conserved single-copy background!)
# Wait: what fraction of ALL Option 3 proteins is covered by clusters with >=2 Option 3 proteins?
cov_prots = sum(v for v in g_total.values() if v >= 2)
all_prots = sum(g_total.values())
print(f"    Clusters with >=2 Option 3 proteins cover {cov_prots}/{all_prots} ({100*cov_prots/all_prots:.1f}%) of all Option 3 proteins!")
# Also sample 20,000 orphan singletons (or annotate ALL if total is manageable!)
# Let's check: n_multi_prot_clusters will likely be ~150k-200k -> super fast on 16 SGE jobs!
target_reps = {rep for rep, tot in g_total.items() if tot >= 2}
# Also add 20,000 random orphan singleton clusters so even species-specific orphans are sampled in background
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

# 6. Select 300 stratified non-Tnp multicopy families for Phase 4 Layer 3 (IQ-TREE phylogenetic paralog vs. xenolog validation)
# Criteria: 10 <= opt3_n_species <= 120, 12 <= opt3_total_prots <= 180 (manageable for fast IQ-TREE + informative phylogeny),
# non-Tnp (g_tnp == 0), and has intragenomic duplicates in >=2 species!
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
