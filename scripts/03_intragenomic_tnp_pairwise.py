#!/usr/bin/env python3
"""
03_intragenomic_tnp_pairwise.py
Computes true intra-genomic pairwise amino-acid sequence identity among
transposase copies within focal genomes (Haloarcula quadrata GCF_003634715
and Thermococcus bergensis GCF_020386975), stratified by replicon
(chromosome vs. plasmid), to replace identity-to-reference in Table 3 and
Fig. 4c-d (Referee 1 Major Comment 7 & Numerical Inconsistencies).

Usage:
  python3 03_intragenomic_tnp_pairwise.py <isra_base_dir> <out_dir>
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

FOCAL = {
    "GCF_003634715": "Haloarcula_quadrata_DSM11927",
    "GCF_020386975": "Thermococcus_bergensis_T7324",
}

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

# Load best-hit and raw hit counts for focal genomes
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

for gcf, name in FOCAL.items():
    print(f"\n=== {name} ({gcf}) ===")
    prot_seq, prot_rep = load_replicon_map(gcf)
    hits = best_hits[gcf]
    print(f"Total raw DIAMOND hits: {raw_counts[gcf]} | Distinct proteins (BestHit): {len(hits)}")
    by_fam = defaultdict(list)
    for pid, fam, pident_ref, bits in hits:
        by_fam[fam].append((pid, pident_ref, prot_rep.get(pid, "chromosome")))

    # Write focal Tnp FAA and run all-vs-all DIAMOND blastp (uncapped, ultra-sensitive)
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
        # Keep best HSP per unordered pair (p1 < p2)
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

    with open(out_table, "w", newline="") as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print(f"Saved {len(rows)} multicopy Tnp families -> {out_table}")
    for r in rows[:10]:
        print(f"  {r['Tnp_Family']:10s} n={r['Total_Copies']:3d} (chr={r['Chr_Copies']:2d}, pls={r['Pls_Copies']:2d}) | INTRA-GENOMIC id={r['Intra_Pairwise_Mean']}% (med {r['Intra_Pairwise_Median']}%, SD {r['Intra_Pairwise_SD']}) vs REF id={r['Ref_Identity_Mean']}% (SD {r['Ref_Identity_SD']})")