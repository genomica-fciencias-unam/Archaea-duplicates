#!/usr/bin/env python3
"""
16_run_threshold_sensitivity_and_ds.py
Point 3A (& R2-1):
  Part 1: Runs MMseqs2 intragenomic self-clustering across 8 sequence-identity
          thresholds (30%, 40%, 50%, 60%, 70%, 80%, 90%, 95%) on a
          taxonomically balanced 200-species subset of Option 3 (all 23 GTDB
          classes) to test sensitivity of duplication metrics and scaling.
  Part 2: Computes Nei-Gojobori (1986) synonymous (dS) and nonsynonymous (dN)
          divergence with Jukes-Cantor correction on codon-aligned intragenomic
          paralog pairs at 90%-100% aa identity vs 70%-89% aa identity across
          60 closed representative species (using Prodigal nucleotide CDS).

Can run as an SGE task array (--mode sensitivity --task-id K --n-tasks 16)
or (--mode ds) or (--mode summarize).
"""

import argparse
import csv
import glob
import gzip
import math
import os
import random
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from Bio import Align
from Bio.Data import CodonTable

random.seed(42)

# Standard bacterial/archaeal genetic code (table 11)
CODON_TABLE = CodonTable.unambiguous_dna_by_id[11].forward_table
STOP_CODONS = set(CodonTable.unambiguous_dna_by_id[11].stop_codons)
BASES = ("A", "C", "G", "T")

# Precompute Nei-Gojobori (1986) synonymous sites & pairwise syn/nonsyn differences
def precompute_ng86():
    syn_sites = {}
    for c, aa in CODON_TABLE.items():
        s = 0.0
        for pos in range(3):
            syn_mut = 0
            for b in BASES:
                if b == c[pos]:
                    continue
                nc = c[:pos] + b + c[pos + 1:]
                if nc in CODON_TABLE and CODON_TABLE[nc] == aa:
                    syn_mut += 1
            s += syn_mut / 3.0
        syn_sites[c] = s

    def codon_diff(c1, c2):
        if c1 == c2:
            return (0.0, 0.0)
        diffs = [i for i in range(3) if c1[i] != c2[i]]
        if len(diffs) == 1:
            return (1.0, 0.0) if CODON_TABLE[c1] == CODON_TABLE[c2] else (0.0, 1.0)
        elif len(diffs) == 2:
            i, j = diffs
            # Two shortest pathways
            sd = nd = 0.0
            valid = 0
            for inter in (c1[:i] + c2[i] + c1[i + 1:], c1[:j] + c2[j] + c1[j + 1:]):
                if inter in STOP_CODONS or inter not in CODON_TABLE:
                    continue
                valid += 1
                sd += (1.0 if CODON_TABLE[c1] == CODON_TABLE[inter] else 0.0) + (1.0 if CODON_TABLE[inter] == CODON_TABLE[c2] else 0.0)
                nd += (0.0 if CODON_TABLE[c1] == CODON_TABLE[inter] else 1.0) + (0.0 if CODON_TABLE[inter] == CODON_TABLE[c2] else 1.0)
            return (sd / valid, nd / valid) if valid > 0 else (0.0, 2.0)
        else:
            # 6 pathways for 3 differences
            import itertools
            sd = nd = 0.0
            valid = 0
            for perm in itertools.permutations((0, 1, 2)):
                m1 = list(c1); m1[perm[0]] = c2[perm[0]]; m1 = "".join(m1)
                m2 = list(m1); m2[perm[1]] = c2[perm[1]]; m2 = "".join(m2)
                if m1 not in CODON_TABLE or m2 not in CODON_TABLE:
                    continue
                valid += 1
                for a, b in ((c1, m1), (m1, m2), (m2, c2)):
                    if CODON_TABLE[a] == CODON_TABLE[b]:
                        sd += 1.0
                    else:
                        nd += 1.0
            return (sd / valid, nd / valid) if valid > 0 else (0.0, 3.0)

    return syn_sites, codon_diff

def calc_ng86(cds1, cds2, prot1, prot2, aligner, syn_sites, codon_diff):
    aln = aligner.align(prot1, prot2)[0]
    a1, a2 = aln[0], aln[1]
    # Walk aligned proteins and map to codons
    i1 = i2 = 0
    S = N = Sd = Nd = 0.0
    n_codons = 0
    n_aa_match = 0
    for ch1, ch2 in zip(a1, a2):
        if ch1 != "-" and ch2 != "-":
            c1 = cds1[3 * i1: 3 * i1 + 3].upper()
            c2 = cds2[3 * i2: 3 * i2 + 3].upper()
            if ch1 == ch2:
                n_aa_match += 1
            if len(c1) == 3 and len(c2) == 3 and c1 in CODON_TABLE and c2 in CODON_TABLE:
                S += 0.5 * (syn_sites[c1] + syn_sites[c2])
                N += 3.0 - 0.5 * (syn_sites[c1] + syn_sites[c2])
                sd, nd = codon_diff(c1, c2)
                Sd += sd
                Nd += nd
                n_codons += 1
        if ch1 != "-": i1 += 1
        if ch2 != "-": i2 += 1
    if n_codons < 50 or S < 10 or N < 20:
        return None
    aa_id = 100.0 * n_aa_match / n_codons
    pS = Sd / S
    pN = Nd / N
    dS = -0.75 * math.log(1.0 - (4.0 / 3.0) * pS) if pS < 0.74 else float("inf")
    dN = -0.75 * math.log(1.0 - (4.0 / 3.0) * pN) if pN < 0.74 else float("inf")
    omega = (dN / dS) if (math.isfinite(dS) and math.isfinite(dN) and dS > 0.005) else None
    return (aa_id, n_codons, pS, pN, dS, dN, omega)

def select_200_balanced(master_tsv):
    by_class = defaultdict(list)
    meta = {}
    with open(master_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["in_opt3_main"] == "TRUE":
                meta[r["GCF_ID"]] = r
                by_class[r["class"]].append(r["GCF_ID"])
    sel = []
    # Up to 16 per class (closed first), capping Halobacteria at 40 -> ~200 balanced species
    for cls, glist in sorted(by_class.items()):
        glist.sort(key=lambda g: (meta[g]["in_closed_only"] != "TRUE", g))
        cap = 40 if cls == "c__Halobacteria" else 18
        sel.extend(glist[:cap])
    return sorted(sel), meta

def run_sensitivity_task(args):
    sel, meta = select_200_balanced(os.path.join(args.work_dir, "master_archaea_metrics.tsv"))
    out_dir = os.path.join(args.work_dir, "threshold_sensitivity")
    os.makedirs(out_dir, exist_ok=True)
    my_gcfs = [g for i, g in enumerate(sel) if (i % args.n_tasks) == (args.task_id - 1)]
    thresholds = [0.30, 0.40, 0.50, 0.60, 0.70, 0.80, 0.90, 0.95]
    prodigal_dir = os.path.join(args.isra_base, "Genomas_ref_Archaea/GenomasCompletos/prodigal_results")

    out_tsv = os.path.join(out_dir, f"sens_chunk_{args.task_id:02d}.tsv")
    rows = []
    with tempfile.TemporaryDirectory() as tmpd:
        for gcf in my_gcfs:
            faa_gz = os.path.join(prodigal_dir, f"{gcf}_proteins_named.faa.gz")
            if not os.path.exists(faa_gz):
                continue
            faa = os.path.join(tmpd, f"{gcf}.faa")
            with gzip.open(faa_gz, "rt") as fin, open(faa, "w") as fout:
                fout.write(fin.read())
            for th in thresholds:
                pref = os.path.join(tmpd, f"{gcf}_id{int(th*100)}")
                subtmp = os.path.join(tmpd, "mmtmp")
                os.makedirs(subtmp, exist_ok=True)
                subprocess.run([
                    "mmseqs", "easy-cluster", faa, pref, subtmp,
                    "--min-seq-id", f"{th:.2f}", "-c", "0.7", "--cov-mode", "0", "--threads", "2"
                ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
                cls = defaultdict(int)
                tot = 0
                with open(pref + "_cluster.tsv") as cf:
                    for line in cf:
                        rep = line.split("\t", 1)[0]
                        cls[rep] += 1
                        tot += 1
                mc = sum(v for v in cls.values() if v >= 2)
                ex = sum(v - 1 for v in cls.values() if v >= 2)
                rows.append({
                    "GCF_ID": gcf, "class": meta[gcf]["class"], "threshold": int(th * 100),
                    "total_proteome": tot, "mc_N": mc, "ex_Nm1": ex,
                    "pct_N": round(100.0 * mc / tot, 4) if tot else 0.0,
                    "pct_Nm1": round(100.0 * ex / tot, 4) if tot else 0.0
                })
                for ext in ("_cluster.tsv", "_rep_seq.fasta", "_all_seqs.fasta"):
                    p = pref + ext
                    if os.path.exists(p): os.remove(p)
            os.remove(faa)
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"Task {args.task_id}: finished {len(my_gcfs)} genomes x 8 thresholds -> {out_tsv}")

def run_ds_analysis(args):
    sel, meta = select_200_balanced(os.path.join(args.work_dir, "master_archaea_metrics.tsv"))
    # Pick 60 closed species spanning all major classes
    closed_by_cls = defaultdict(list)
    for g in sel:
        if meta[g]["in_closed_only"] == "TRUE":
            closed_by_cls[meta[g]["class"]].append(g)
    ds_gcfs = []
    for cls, glist in sorted(closed_by_cls.items()):
        ds_gcfs.extend(glist[:6])
    ds_gcfs = sorted(ds_gcfs)[:60]
    print(f"[dS] Selected {len(ds_gcfs)} closed species across {len(closed_by_cls)} classes")

    prodigal_dir = os.path.join(args.isra_base, "Genomas_ref_Archaea/GenomasCompletos/prodigal_results")
    mmseqs_ind   = os.path.join(args.isra_base, "MMseqs_Analysis/individual")
    tnp_best     = os.path.join(args.isra_base, "MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv")
    tnp_prots = set()
    with open(tnp_best) as f:
        for line in f:
            tnp_prots.add(line.split("\t", 1)[0])

    syn_sites, codon_diff = precompute_ng86()
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    out_dir = os.path.join(args.work_dir, "threshold_sensitivity")
    os.makedirs(out_dir, exist_ok=True)
    pair_rows = []

    for gcf in ds_gcfs:
        faa_gz = os.path.join(prodigal_dir, f"{gcf}_proteins_named.faa.gz")
        fna_matches = glob.glob(os.path.join(prodigal_dir, f"{gcf}*_genes.fna"))
        if not os.path.exists(faa_gz) or not fna_matches:
            continue
        # Load protein seqs AND mapping from original contig_orf -> named pid
        prot_seqs = {}
        orig_to_pid = {}
        curr = None
        buf = []
        with gzip.open(faa_gz, "rt") as f:
            for line in f:
                if line.startswith(">"):
                    if curr is not None:
                        prot_seqs[curr] = "".join(buf).rstrip("*")
                    toks = line[1:].strip().split()
                    curr = toks[0]
                    if len(toks) >= 2:
                        orig_to_pid[toks[1]] = curr
                    buf = []
                else:
                    buf.append(line.strip())
            if curr is not None:
                prot_seqs[curr] = "".join(buf).rstrip("*")

        # Load nucleotide CDS mapped by orig_to_pid
        cds_seqs = {}
        curr = None
        buf = []
        with open(fna_matches[0]) as f:
            for line in f:
                if line.startswith(">"):
                    if curr is not None and curr in orig_to_pid:
                        cds_seqs[orig_to_pid[curr]] = "".join(buf)
                    curr = line[1:].strip().split()[0]
                    buf = []
                else:
                    buf.append(line.strip())
            if curr is not None and curr in orig_to_pid:
                cds_seqs[orig_to_pid[curr]] = "".join(buf)

        # Load id90 and id70 intragenomic clusters; pick up to 25 pairs from id90 and 25 pairs from id70-only per genome
        cls90 = defaultdict(list)
        with open(os.path.join(mmseqs_ind, "id90", f"{gcf}_proteins_named_mmid90_cluster.tsv")) as f:
            for line in f:
                r, m = line.rstrip("\n").split("\t")[:2]
                cls90[r].append(m)
        cls70 = defaultdict(list)
        with open(os.path.join(mmseqs_ind, "id70", f"{gcf}_proteins_named_mmid70_cluster.tsv")) as f:
            for line in f:
                r, m = line.rstrip("\n").split("\t")[:2]
                cls70[r].append(m)

        # Map each protein to its id90 cluster so id70-only pairs aren't in the same id90 cluster
        p_to_90 = {}
        for r, ms in cls90.items():
            for m in ms:
                p_to_90[m] = r

        pairs_90 = []
        for r, ms in cls90.items():
            if len(ms) >= 2:
                pairs_90.append((ms[0], ms[1]))
        pairs_70only = []
        for r, ms in cls70.items():
            if len(ms) >= 2:
                # Find a pair from different id90 clusters
                found = False
                for i in range(len(ms)):
                    for j in range(i + 1, len(ms)):
                        if p_to_90.get(ms[i]) != p_to_90.get(ms[j]):
                            pairs_70only.append((ms[i], ms[j]))
                            found = True
                            break
                    if found:
                        break

        for tier_lbl, plist in (("90_pct", pairs_90[:30]), ("70_89_pct", pairs_70only[:30])):
            for p1, p2 in plist:
                if p1 not in cds_seqs or p2 not in cds_seqs or p1 not in prot_seqs or p2 not in prot_seqs:
                    continue
                res = calc_ng86(cds_seqs[p1], cds_seqs[p2], prot_seqs[p1], prot_seqs[p2], aligner, syn_sites, codon_diff)
                if res is None:
                    continue
                aa_id, n_cod, pS, pN, dS, dN, omega = res
                pair_rows.append({
                    "GCF_ID": gcf, "class": meta[gcf]["class"], "tier": tier_lbl,
                    "p1": p1, "p2": p2, "is_tnp": "TRUE" if (p1 in tnp_prots or p2 in tnp_prots) else "FALSE",
                    "aa_identity": round(aa_id, 2), "n_codons": n_cod,
                    "pS": round(pS, 4), "pN": round(pN, 4),
                    "dS": round(dS, 4) if math.isfinite(dS) else "SATURATED",
                    "dN": round(dN, 4) if math.isfinite(dN) else "SATURATED",
                    "dN_dS": round(omega, 4) if omega is not None else "NA"
                })

    out_ds = os.path.join(out_dir, "paralog_pairs_dS_dN_60species.tsv")
    with open(out_ds, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(pair_rows)

    print(f"\n=== dS / dN SUMMARY ({len(pair_rows)} codon-aligned paralog pairs across {len(ds_gcfs)} closed species) ===")
    for tier_lbl in ("90_pct", "70_89_pct"):
        for tnp_lbl, tnp_val in (("All", None), ("Non-Tnp", "FALSE"), ("Tnp", "TRUE")):
            sub = [r for r in pair_rows if r["tier"] == tier_lbl and (tnp_val is None or r["is_tnp"] == tnp_val)]
            if not sub: continue
            ds_fin = [float(r["dS"]) for r in sub if r["dS"] != "SATURATED"]
            sat = sum(r["dS"] == "SATURATED" or float(r["dS"]) > 1.0 for r in sub)
            low_ds = sum(r["dS"] != "SATURATED" and float(r["dS"]) < 0.1 for r in sub)
            om = [float(r["dN_dS"]) for r in sub if r["dN_dS"] != "NA"]
            med_ds = f"{statistics.median(ds_fin):.3f}" if ds_fin else "NA"
            med_om = f"{statistics.median(om):.3f}" if om else "NA"
            print(f"  {tier_lbl:10s} [{tnp_lbl:7s}] n={len(sub):4d} | med aa_id={statistics.median([r['aa_identity'] for r in sub]):5.1f}% | med finite dS={med_ds:>6s} | dS<0.1 (very recent)={100*low_ds/len(sub):5.1f}% | dS>1/sat={100*sat/len(sub):5.1f}% | med dN/dS={med_om}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["sensitivity", "ds"], required=True)
    ap.add_argument("--isra-base", default=os.environ.get("ARCHAEA_DATA_DIR", "data"))
    ap.add_argument("--work-dir", default=os.environ.get("WORK_DIR", "results"))
    ap.add_argument("--task-id", type=int, default=1)
    ap.add_argument("--n-tasks", type=int, default=16)
    a = ap.parse_args()
    if a.mode == "sensitivity":
        run_sensitivity_task(a)
    else:
        run_ds_analysis(a)
