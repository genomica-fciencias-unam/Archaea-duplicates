#!/usr/bin/env python3
"""
10_analyze_hgt_layer3_trees.py
Phase 4 Layer 3: Phylogenetic paralog vs. xenolog quantification across
300 stratified non-transposase archaeal multicopy families (IQ-TREE 3 ML trees
with 1,000 UFBoot replicates), implementing the operational topological
criterion of Treangen & Rocha (2011, PLoS Genet 7:e1001284).

For every intragenomic pair of co-homologs (A1, A2) in genome A within a
midpoint-rooted gene tree:
  1) In-Paralog (Duplication): the MRCA clade of (A1, A2) is phylogenetically
     coherent within A's taxonomic lineage (all leaves in MRCA belong to the
     same GTDB order or class as A, OR A1 and A2 are sister/monophyletic).
  2) Xenolog (Inter-class / Inter-phylum HGT): A1 and A2 do NOT cluster within
     A's lineage AND at least one copy (A1 or A2) is nested inside a strongly
     supported clade (UFBoot >= 80%) whose other members belong strictly to a
     DIFFERENT GTDB class/phylum (foreign donor clade), while the other copy
     remains in a different clade.
  3) Ambiguous / Ancient / Low-support: does not meet strict Paralog or
     high-support Xenolog criteria (e.g., low UFBoot < 80% or ancient deep
     duplication predating class divergence).

Usage:
  python3 10_analyze_hgt_layer3_trees.py <work_dir>
"""

import csv
import glob
import os
import sys
from collections import Counter, defaultdict
import treeswift

WORK_DIR = sys.argv[1] if len(sys.argv) >= 2 else os.environ.get("WORK_DIR", "results")
TREE_DIR = os.path.join(WORK_DIR, "hgt_layer3_trees/trees")
MANIFEST = os.path.join(WORK_DIR, "hgt_layer3_trees/selected_300_families.tsv")
MASTER   = os.path.join(WORK_DIR, "master_archaea_metrics.tsv")
OUT_DIR  = os.path.join(WORK_DIR, "hgt_results")
os.makedirs(OUT_DIR, exist_ok=True)

# 1. Load GTDB taxonomy for all Option 3 species
tax = {}
with open(MASTER) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        tax[r["GCF_ID"]] = {
            "phylum": r["phylum"], "class": r["class"], "order": r["order"],
            "family": r["family"], "genus": r["genus"], "species": r["species"]
        }

# Load manifest
manifest = {}
with open(MANIFEST) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        prefix = f"fam_{int(r['fam_idx']):03d}_{r['global_rep_id']}"
        manifest[prefix] = r

def parse_support(label):
    if not label:
        return None
    try:
        return float(label.split("/")[0])
    except:
        return None

def is_nested_in_foreign_clade(leaf_node, focal_gcf, focal_class, min_boot=80.0):
    """
    Walk up from leaf_node; check if there is an ancestor with UFBoot >= min_boot
    whose OTHER leaves (excluding focal_gcf) consist of >=2 leaves and are 100%
    from a DIFFERENT GTDB class (strong phylogenetic nesting in a foreign clade).
    """
    curr = leaf_node.parent
    while curr is not None and curr.parent is not None:
        sup = parse_support(curr.label)
        if sup is not None and sup >= min_boot:
            other_classes = []
            for lf in curr.traverse_leaves():
                g = "_".join(lf.label.split("_")[:2])
                if g == focal_gcf:
                    continue
                c = tax.get(g, {}).get("class", "")
                if c:
                    other_classes.append(c)
            if len(other_classes) >= 2 and all(c != focal_class for c in other_classes):
                # Require donor clade homogeneity (dominant foreign class >= 80%)
                dom_cls, cnt = Counter(other_classes).most_common(1)[0]
                if cnt / len(other_classes) >= 0.8:
                    return True, dom_cls, sup
        curr = curr.parent
    return False, None, None

tree_files = sorted(glob.glob(os.path.join(TREE_DIR, "*.treefile")))
print(f"[1] Found {len(tree_files)} completed IQ-TREE 3 trees")

pair_rows = []
tier_counts = defaultdict(Counter)
fam_evaluated = 0

for tf in tree_files:
    prefix = os.path.basename(tf).replace(".treefile", "")
    minfo = manifest.get(prefix)
    if not minfo:
        continue
    stratum = minfo["tier_stratum"]
    try:
        tree = treeswift.read_tree_newick(tf)
        # Midpoint root
        tree.reroot(tree.root)
        try:
            tree.reroot(tree.midpoint_root())
        except Exception:
            pass
    except Exception as e:
        continue

    fam_evaluated += 1
    leaves = list(tree.traverse_leaves())
    by_gcf = defaultdict(list)
    for lf in leaves:
        if lf.label:
            g = "_".join(lf.label.split("_")[:2])
            by_gcf[g].append(lf)

    for gcf, lnodes in by_gcf.items():
        if len(lnodes) < 2 or gcf not in tax:
            continue
        t_g = tax[gcf]
        # Evaluate all unordered pairs in this genome (cap at 15 pairs per genome per family to prevent one huge family dominating)
        pairs_here = []
        for i in range(len(lnodes)):
            for j in range(i + 1, len(lnodes)):
                pairs_here.append((lnodes[i], lnodes[j]))
        for n1, n2 in pairs_here[:15]:
            mrca = tree.mrca({n1.label, n2.label})
            mrca_leaves = [lf.label for lf in mrca.traverse_leaves() if lf.label]
            mrca_gcfs = {"_".join(l.split("_")[:2]) for l in mrca_leaves}
            mrca_genera  = {tax[g]["genus"]  for g in mrca_gcfs if g in tax}
            mrca_families = {tax[g]["family"] for g in mrca_gcfs if g in tax}
            mrca_orders  = {tax[g]["order"]  for g in mrca_gcfs if g in tax}
            mrca_classes = {tax[g]["class"]  for g in mrca_gcfs if g in tax}

            # 1) Strict monophyletic/sister in-paralog (same genome, genus, family, or order)
            if len(mrca_gcfs) == 1:
                call = "Paralog_Monophyletic_Species"
                donor = ""
            elif len(mrca_genera) == 1 or len(mrca_families) == 1 or len(mrca_orders) == 1:
                call = "Paralog_Lineage_Coherent"
                donor = ""
            else:
                # Check if either copy is nested in a strongly supported foreign class clade
                f1, d1, s1 = is_nested_in_foreign_clade(n1, gcf, t_g["class"], min_boot=80.0)
                f2, d2, s2 = is_nested_in_foreign_clade(n2, gcf, t_g["class"], min_boot=80.0)
                if f1 or f2:
                    call = "Xenolog_Supported_HGT"
                    donor = d1 if f1 else d2
                elif len(mrca_classes) == 1:
                    call = "Paralog_Same_Class"
                    donor = ""
                else:
                    call = "Deep_or_Ambiguous"
                    donor = ""

            tier_counts[stratum][call] += 1
            tier_counts["ALL"][call] += 1
            pair_rows.append({
                "family": prefix, "stratum": stratum, "GCF_ID": gcf,
                "class": t_g["class"], "copy1": n1.label, "copy2": n2.label,
                "n_mrca_species": len(mrca_gcfs), "call": call, "inferred_donor_class": donor
            })

out_pairs = os.path.join(OUT_DIR, "layer3_iqtree_paralog_vs_xenolog_pairs.tsv")
if pair_rows:
    with open(out_pairs, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

print(f"\n=== PHASE 4 LAYER 3: PHYLOGENETIC PARALOG vs XENOLOG SUMMARY ({fam_evaluated} ML trees, {len(pair_rows)} pairs) ===")
for st in ["40_only", "70_tier", "90_tier", "ALL"]:
    c = tier_counts[st]
    tot = sum(c.values())
    if tot == 0:
        continue
    par_strict = c["Paralog_Monophyletic_Species"] + c["Paralog_Lineage_Coherent"]
    par_cls    = par_strict + c["Paralog_Same_Class"]
    xen        = c["Xenolog_Supported_HGT"]
    amb        = c["Deep_or_Ambiguous"]
    # Among resolved pairs (par_cls + xen):
    res = par_cls + xen
    print(f"  {st:8s} | pairs={tot:5d} | Paralog(strict)={100*par_strict/tot:5.1f}% | Paralog(class)={100*par_cls/tot:5.1f}% | Xenolog(UFBoot>=80)={100*xen/tot:5.1f}% | Deep/Ambig={100*amb/tot:5.1f}% || Resolved Xenolog/(Par+Xen)={100*xen/res if res else 0:5.1f}%")
