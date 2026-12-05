#!/usr/bin/env python3
import os
import csv, glob, gzip, os, statistics
from collections import Counter, defaultdict
import treeswift

BASE_ISRA = os.environ.get("ARCHAEA_DATA_DIR", "data")
MMSEQS_IND = f'{BASE_ISRA}/MMseqs_Analysis/individual'
PRODIGAL_DIR = f'{BASE_ISRA}/Genomas_ref_Archaea/GenomasCompletos/prodigal_results'
GENOMES_DIR = f'{BASE_ISRA}/Genomas_ref_Archaea/GenomasCompletos'
TNP_BEST = f'{BASE_ISRA}/MMseqs_Analysis/resultados/Tnps/TodoArchaea_vs_Tnps_BestHit.tsv'
LISTA_1829 = f'{BASE_ISRA}/MMseqs_Analysis/lista_limpia1829_ids.txt'

GTDB_DIR = os.environ.get("GTDB_DIR", "gtdb")
WORK_DIR = os.environ.get("WORK_DIR", "results")
os.makedirs(WORK_DIR, exist_ok=True)

# 1. Load 1829 GCF IDs
gcf_ids = [l.strip() for l in open(LISTA_1829) if l.strip()]
gcf_set = set(gcf_ids)
print(f'[1] Loaded {len(gcf_ids)} GCF IDs')

# 2. Load GTDB v232 metadata
gtdb_matched = {}
with gzip.open(f'{GTDB_DIR}/ar53_metadata.tsv.gz', 'rt') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        clean = r['accession'].replace('RS_', '').replace('GB_', '').split('.')[0]
        if clean in gcf_set:
            gtdb_matched[clean] = r
print(f'[2] Matched {len(gtdb_matched)}/{len(gcf_ids)} in GTDB v232')

# 3. Select 1 representative per GTDB species prioritizing Complete Genome > Chromosome > Scaffold > Contig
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
        closed_gcfs.add(gcf)
        opt3_gcfs.add(gcf)
    elif comp >= 90.0 and cont <= 5.0:
        opt3_gcfs.add(gcf)

print(f'[3] Species reps: 1048 total | Option 3 main: {len(opt3_gcfs)} | Closed-only: {len(closed_gcfs)}')

# Check phyla/classes preserved in Option 3
opt3_phyla = Counter(selected_sp[gtdb_matched[g]['gtdb_genome_representative']][1]['gtdb_taxonomy'].split(';')[1] for g in opt3_gcfs)
opt3_classes = Counter(selected_sp[gtdb_matched[g]['gtdb_genome_representative']][1]['gtdb_taxonomy'].split(';')[2] for g in opt3_gcfs)
all_phyla = Counter(v[1]['gtdb_taxonomy'].split(';')[1] for v in selected_sp.values())
all_classes = Counter(v[1]['gtdb_taxonomy'].split(';')[2] for v in selected_sp.values())
print(f'    Option 3 phyla: {len(opt3_phyla)}/{len(all_phyla)} (lost: {[p for p in all_phyla if opt3_phyla[p]==0]})')
print(f'    Option 3 classes: {len(opt3_classes)}/{len(all_classes)} (lost: {[(c, all_classes[c]) for c in all_classes if opt3_classes[c]==0]})')

# 4. Prune ar53.tree for 1048, Option 3, and Closed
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

# 5. Load transposase best-hit proteins
tnp_prots = set()
tnp_family_by_prot = {}
with open(TNP_BEST) as f:
    for line in f:
        parts = line.rstrip('\n').split('\t')
        if len(parts) >= 2:
            tnp_prots.add(parts[0])
            tnp_family_by_prot[parts[0]] = parts[1]
print(f'[4] Loaded {len(tnp_prots)} archaeal transposase proteins from TodoArchaea_vs_Tnps_BestHit.tsv')

# 6. Parse individual MMseqs2 cluster TSVs for all 1,829 genomes (id40, id70, id90)
def parse_cluster_tsv(path, tnp_set):
    clusters = defaultdict(list)
    total = 0
    with open(path) as f:
        for line in f:
            rep, mem = line.rstrip('\n').split('\t')[:2]
            clusters[rep].append(mem)
            total += 1
    n_multicopy = 0
    n_excess = 0
    n_singletons = 0
    n_families = 0
    tnp_in_multicopy = 0
    tnp_total = 0
    # After removing Tnp proteins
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
        # Non-Tnp cluster size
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

# Verify against original Table 1 on all 1,829 genomes!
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

# 7. Chromosome vs. Plasmid stratification for ALL closed genomes (Complete Genome + Chromosome)
print('\n[6] Computing Chromosome vs. Plasmid stratification for closed species reps...')
replicon_stats = {}
for gcf in sorted(closed_gcfs):
    fna_files = glob.glob(f'{GENOMES_DIR}/{gcf}*.fna*')
    faa_file = f'{PRODIGAL_DIR}/{gcf}_proteins_named.faa.gz'
    if not fna_files or not os.path.exists(faa_file):
        continue
    # Map contig accession -> chromosome / plasmid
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
    # Map protein ID -> chromosome / plasmid
    prot_type = {}
    with gzip.open(faa_file, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                parts = line[1:].strip().split()
                pid = parts[0]
                # second token is e.g. NC_002607.1_1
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
                # count proteins in multicopy clusters (overall genome cluster) by replicon
                c_m = sum(1 for m in mems if prot_type.get(m, 'chromosome') == 'chromosome')
                p_m = sum(1 for m in mems if prot_type.get(m, 'chromosome') == 'plasmid')
                chr_mc += c_m
                pls_mc += p_m
                # strictly within-chromosome and within-plasmid excess copies
                if c_m >= 2: chr_ex += (c_m - 1)
                if p_m >= 2: pls_ex += (p_m - 1)
        rstat[f'chr_mc_{th}'] = chr_mc
        rstat[f'pls_mc_{th}'] = pls_mc
        rstat[f'chr_ex_{th}'] = chr_ex
        rstat[f'pls_ex_{th}'] = pls_ex
    replicon_stats[gcf] = rstat

print(f'    Stratified {len(replicon_stats)} closed genomes ({sum(v["has_plasmid"]=="TRUE" for v in replicon_stats.values())} harbor plasmids)')

# 8. Write master TSV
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
