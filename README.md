# Exploring Protein Duplication Across Archaeal Genomes

Reproducible bioinformatics pipeline, curated summary datasets, supplementary tables, and figure-rendering scripts accompanying:



## Methodological Workflow Overview

![Methodological Workflow](docs/Workflow_Methodological.png)

*High-resolution versions: [PNG (300 DPI)](docs/Workflow_Methodological.png) · [PDF (vector)](docs/Workflow_Methodological.pdf) · [SVG](docs/Workflow_Methodological.svg)*

### Strict Separation of Clustering Tracks (Zero Orthology Leakage)

To ensure that intergenomic orthology and strain redundancy never inflate intragenomic duplication metrics, the pipeline separates analyses into **three independent tracks**:

1. **Stage 1 — Genome Curation & GTDB v232 Dereplication:**  
   All `1,829` initial NCBI RefSeq archaeal assemblies (`582` Complete Genomes, `19` Chromosome, `430` Scaffold, and `781` Contig among `1,812` GTDB-matched assemblies; `17` low-quality drafts excluded from GTDB) were predicted with **Prodigal v2.6.3** (including chromosomes, plasmids, and megaplasmids), standardized with [`scripts/utils/header_fasta.pl`](scripts/utils/header_fasta.pl), and dereplicated to **one representative per GTDB v232 species** prioritizing complete assemblies (**primary dataset: `n = 978` species**, comprising `460` closed genomes + `518` high-quality drafts with CheckM2 completeness ≥ 90% and contamination ≤ 5%, spanning `12` phyla and `23` classes and encoding **`2,939,253` total proteins**). Sensitivity analyses additionally evaluate closed genomes only (`n = 460`), all mapped GTDB species (`n = 1,048`), five **`TreeCluster`** (`max_clade`) phylogenetic dereplication cutoffs (`t = 0.05–0.30`; `n = 554 → 146`), and **within-species pangenomes** for the 10 most densely sampled archaeal species (`304` genomes).
2. **Track A — Per-Genome Individual MMseqs2 Self-Clustering (Intragenomic Homologs):**  
   Every proteome is clustered **independently against itself** (`mmseqs easy-cluster --min-seq-id {0.4,0.7,0.9} -c 0.7 --cov-mode 0`; plus 8-threshold sensitivity `30%–95%` on `241` taxonomically balanced species). All intragenomic metrics (Tables 1–2, Figs. 1–2, PGLS, NB-GLMM, Persistence Index, and chromosome-vs-plasmid comparisons) derive **exclusively from Track A**:
   - **Excess duplicate copies (primary scaling & outlier metric):** `Σ (N_i − 1)` across clusters with `N_i ≥ 2`
   - **Total multicopy proteome fraction:** `Σ N_i` across clusters with `N_i ≥ 2`
   - **Persistence Index:** PI = 100 × *N*<sub>90%</sub> / *N*<sub>40%</sub> (reported with 1,000-replicate bootstrap 95% CIs)
3. **Track B — Global All-Proteome Clustering (Cross-Genome Function, MGE Ablation & Xenology):**  
   Pooling the `978` proteomes at 40% identity (`-c 0.7 --cov-mode 0`) is used **exclusively** for cross-genome family mapping, full-background `eggNOG-mapper` annotation (`119,992` cluster representatives covering `2,769,105` proteins, or `94.2%` of the `2.94M` total proteome), two-sided Fisher's exact + BH-FDR enrichment using a **curated Pfam-MGE lexicon** (excluding generic HTH regulators and plasmid-partition proteins), full curated Pfam-MGE ablation (`57,037` MGE proteins across `2,931` families; Fig. 3), and four-pronged paralog-vs-xenolog testing: clade-exclusion DIAMOND Alien Index (*h*<sub>U</sub>; `75,246` proteins across `197` species), genome-wide |ΔGC| and transposase proximity across all `2,924,683` non-transposase proteins (`2,939,253 − 14,570` transposase best-hits), `300` `IQ-TREE 3` gene trees (`2,775` pairs), codon-aligned Nei–Gojobori *d*<sub>S</sub>/*d*<sub>N</sub> (`1,556` pairs in `60` closed species), and top-10 species pangenomes (Fig. 4).
4. **Track C — Uncapped Cross-Domain Transposases & True Intragenomic Pairwise Identities:**  
   All `2,086` non-redundant TnCentral/ISfinder reference families (`10,657` seeds clustered at 40% identity) are searched with **uncapped DIAMOND** (`--max-target-seqs 0 --id 40 --query-cover 70 --subject-cover 70`, best hit per unique protein) across `978` Archaea and `4,445` eggNOG v5 bacterial species representatives, followed by domain-normalized prevalence testing (Table 3), Bray–Curtis PCoA + PERMANOVA + `betadisper()`, `IQ-TREE 3` maximum-likelihood phylogenies (`LG+G`, 1,000 UFBoot replicates) for the 12 most prevalent shared families (**8/12** HGT-supported), and **true intragenomic pairwise identities** across chromosomes and annotated plasmids in closed genomes (Table 4; Fig. 5).

---

## Software Versions & Key Parameters

| Step | Software & Version | Exact Parameters / Thresholds |
|---|---|---|
| ORF prediction | Prodigal `v2.6.3` | Default archaeal/bacterial translation table (`-p single`); includes chromosomes & plasmids |
| Header standardization | `scripts/utils/header_fasta.pl` | Assigns unique `>GCF_ORF#` identifiers per proteome |
| Taxonomy & species tree | GTDB `v232` (`ar53`) | `ar53_metadata.tsv.gz`, `ar53.tree.gz`; 1 rep/species (`Complete > Chr > Scaf > Contig`) |
| Phylogenetic dereplication | TreeCluster `v1.0.5` | `--method max_clade`, `-t 0.05, 0.10, 0.15, 0.20, 0.30` |
| Intragenomic & global clustering | MMseqs2 `v15-6f452` | `easy-cluster --min-seq-id {0.4,0.7,0.9} -c 0.7 --cov-mode 0` (cluster-mode `0`, `-s 4.0`) |
| Functional annotation | eggNOG-mapper `v2.1.3` | `-m diamond`, eggNOG `v5.0` DB, default seed-ortholog cutoffs (`--evalue 0.001 --score 60 --pident 40 --query_cover 20 --subject_cover 20`) |
| Transposase & HGT searches | DIAMOND `v2.0.15` | Transposases: `--max-target-seqs 0 --id 40 --query-cover 70 --subject-cover 70`; Layer 1 HGT: `--max-target-seqs 100 --evalue 1e-5` |
| Alignment & ML phylogenies | MAFFT `v7.505`, trimAl, IQ-TREE `v3.1.4` | `mafft --auto`, `trimal -automated1`, `iqtree -m LG+G -B 1000` |
| Comparative statistics | R `v4.3.3` (`phylolm`, `glmmTMB`, `vegan`, `diptest`, `mclust`) | PGLS (Pagel's λ), NB-GLMM (`log(proteome) + (1\|class)`), BH-FDR `< 0.05` (500 null sims), Fisher's exact + BH-FDR, PERMANOVA + `betadisper()` |

---

## Quick Start: Reproduce All Figures Directly

The 41 published summary tables (`~4.5 MB` total) are tracked directly in [`results/`](results/) and compiled into [`supplementary_tables/Supplementary_Tables_S1-S17.xlsx`](supplementary_tables/Supplementary_Tables_S1-S17.xlsx).

All large intermediate datasets and phylogenetic archives (`pbzip2`-compressed `.tar.bz2` bundles)—including the cross-domain transposase count matrix required to render **Figure 5**, all **300** Layer 3 `IQ-TREE 3` phylogenies, the **12** shared transposase trees, `eggNOG-mapper` annotations, DIAMOND Layer 1 hits, sensitivity chunks, GTDB pruned species trees, and MMseqs2 cluster tables—are archived on **Figshare**:
- **Intermediate Data & Phylogenetic Archive (Supplementary Dataset 1):** https://doi.org/10.6084/m9.figshare.33301875
- **Genome Accessions & GTDB v232 Metadata (Supplementary Dataset 2):** https://doi.org/10.6084/m9.figshare.33411325

```bash
# 1. Create and activate the reproducible Conda/Mamba environment
mamba env create -f environment.yml
conda activate archaea-duplicates

# 2. (Optional, for Figure 5 and full downstream re-execution) Unpack the Figshare pbzip2 bundles into results/
#    Download from https://doi.org/10.6084/m9.figshare.33301875
tar --use-compress-program=pbzip2 -xf 03_tnp_crossdomain_matrices_and_hits.tar.bz2 -C results/

# 3. Regenerate Figs. 1–4 and S1 (plus Fig. 5 when the Figshare cross-domain matrix is extracted into results/)
Rscript scripts/20_generate_revised_figures.R results figures

# 4. (Optional, requires Inkscape for PNG and PDF) Regenerate the methodological workflow diagram (docs/Workflow_Methodological.*)
python3 scripts/21_generate_workflow_figure.py docs
```

---

## Pipeline Execution (From Prepared Inputs & Databases)

Figure 5 requires `results/tnp_crossdomain/domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv`, which is distributed in `03_tnp_crossdomain_matrices_and_hits.tar.bz2` on [Figshare](https://doi.org/10.6084/m9.figshare.33301875) (or regenerated by script 12 from the raw inputs and DIAMOND output). The render script warns and skips Figure 5 when the matrix is absent; the published Figure 5 is always available in `figures/`.

Start with the prepared Prodigal proteomes, individual and global MMseqs2 clusters, and transposase hit table referenced in the scripts. The threshold sweep writes `sens_chunk_*.tsv`, and `scripts/17_summarize_threshold_sensitivity_pgls.R` consolidates those chunks and fits the per-threshold PGLS summary (`results/threshold_sensitivity/sensitivity_30_95_pgls_summary.tsv`).

All scripts accept CLI arguments or environment variables—zero user-specific absolute paths are hardcoded.

```bash
# Configure paths to your local raw data and reference databases
export ARCHAEA_DATA_DIR="/path/to/raw_archaea_proteomes_and_mmseqs"
export GTDB_DIR="/path/to/gtdb_r232"
export EGGNOG_DB_DIR="/path/to/eggnog_db"
export EGGNOG_DMND="${EGGNOG_DB_DIR}/eggnog_proteins.dmnd"
export EGGNOG_TAXA_DB="${EGGNOG_DB_DIR}/eggnog.taxa.db"
export WORK_DIR="results"

# Stage 1 & Track A: Master dataset, GTDB v232 dereplication, TreeCluster, PGLS, NB-GLMM & Replicons
python3 scripts/01_build_master_dataset.py
Rscript scripts/02_phylo_stats_and_outliers.R "$WORK_DIR"

# Track A/C: True intragenomic pairwise transposase identities (Table 4, Fig. 5c-d)
python3 scripts/03_intragenomic_tnp_pairwise.py "$ARCHAEA_DATA_DIR" "$WORK_DIR"

# Track B: Prepare eggNOG chunks, Layer 2 compositional/Tnp-proximity stats, and Layer 1/3 inputs
python3 scripts/04_prep_eggnog_and_layer2.py "$ARCHAEA_DATA_DIR" "$WORK_DIR"
# Submit cluster array jobs (or run locally) from scripts/sge_templates/:
#   sge_05_eggnog_opt3.sh, sge_06_hgt_layer1_diamond.sh, sge_07_hgt_layer3_iqtree.sh

# Track B post-processing: Formal Fisher/BH-FDR enrichment, curated Pfam-MGE ablation & HGT layers
python3 scripts/08_analyze_eggnog_enrichment.py "$WORK_DIR"
python3 scripts/14_full_pfam_mge_ablation.py "$ARCHAEA_DATA_DIR" "$WORK_DIR"
python3 scripts/09_analyze_hgt_layer1.py "$WORK_DIR" "$EGGNOG_TAXA_DB"
python3 scripts/10_analyze_hgt_layer3_trees.py "$WORK_DIR"

# Track A/B controls: 30%-95% threshold sensitivity, dS/dN (60 closed spp.), & Top-10 pangenomes
python3 scripts/16_run_threshold_sensitivity_and_ds.py --mode sensitivity --isra-base "$ARCHAEA_DATA_DIR" --work-dir "$WORK_DIR"
Rscript scripts/17_summarize_threshold_sensitivity_pgls.R "$WORK_DIR"
python3 scripts/16_run_threshold_sensitivity_and_ds.py --mode ds --isra-base "$ARCHAEA_DATA_DIR" --work-dir "$WORK_DIR"
python3 scripts/18_species_pangenomes.py "$ARCHAEA_DATA_DIR" "$WORK_DIR"

# Track C: Uncapped cross-domain DIAMOND search, PERMANOVA/betadisper & Top-12 shared Tnp ML trees
#   Submit sge_11_tnp_bacteria_uncapped.sh, then:
python3 scripts/12_analyze_tnp_crossdomain.py "$ARCHAEA_DATA_DIR" "$WORK_DIR" "$EGGNOG_TAXA_DB"
Rscript scripts/13_permanova_betadisper.R "$WORK_DIR/tnp_crossdomain/domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv" "$WORK_DIR/tnp_crossdomain"
python3 scripts/15_prep_shared_tnp_trees.py "$ARCHAEA_DATA_DIR" "$WORK_DIR" "$EGGNOG_DMND" "$EGGNOG_TAXA_DB"
#   Submit sge_15_shared_tnp_iqtree.sh, then:
python3 scripts/15b_analyze_shared_tnp_trees.py "$WORK_DIR"

# Render all publication figures
Rscript scripts/20_generate_revised_figures.R "$WORK_DIR" figures
```

---

## HPC Parallelization & Performance Optimizations (SGE)

To process `2.94M` archaeal proteins across `978` species against the `21.8M`-protein eggNOG v5 database and reconstruct hundreds of ML phylogenies within practical cluster wall-times, the heavy steps in [`scripts/sge_templates/`](scripts/sge_templates/) implement six complementary optimizations (detailed in Spanish in [`docs/SGE_Parallelization_and_Optimizations.md`](docs/SGE_Parallelization_and_Optimizations.md)):

1. **Cluster-representative pre-reduction (~20× speedup):** Annotating `eggNOG-mapper` on global 40% cluster representatives (`≥ 2` proteins + `20,000` sampled orphans ≈ `140k` sequences) instead of all `2.94M` proteins preserves `94.2%` proteome coverage while cutting compute by ~20-fold.
2. **SGE task arrays (`-t 1-N`) with load balancing:** Round-robin chunking (`written % 16`) in `04_prep_eggnog_and_layer2.py` (`sge_05`, `sge_06`), modulo genome sharding in `16_run_threshold_sensitivity_and_ds.py` (`sge_16`, `16` tasks across `241 × 8 = 1,928` MMseqs2 runs), batched 10-family phylogenetic tasks (`sge_07`, `30` tasks × `10` IQ-TREE 3 trees), and 1-task-per-family arrays (`sge_15`, `12` tasks) eliminate straggler tasks and maximize cluster backfilling (`2` cores, `8–14 GB` RAM per task).
3. **DIAMOND memory tuning:** Explicit `--block-size` and `--index-chunks` settings (`1.0`/`4` in `sge_06`; `2.0`/`2` in `sge_11`) keep peak RAM strictly within node `h_vmem` limits even under uncapped `--max-target-seqs 0` searches.
4. **Local `/tmp` I/O isolation & aggressive cleanup:** Per-task local scratch directories (`/tmp/${USER}.${JOB_ID}.${SGE_TASK_ID}`) in `sge_05` prevent NFS contention, while `sge_07`/`sge_15` remove bulky intermediate alignment/checkpoint files immediately after each `.treefile` finishes.
5. **Idempotent restartability & streaming:** Output existence checks (`[[ -s ... ]]`) in `sge_05`, `sge_06`, and `sge_07` skip completed chunks/trees on resubmit; single-pass Prodigal scanning with binary search (`bisect`), query-by-query DIAMOND streaming (`09`), and single-pass `diamond getseq` piping (`15`) keep Python memory flat.
6. **Dependency-chained post-processing:** [`sge_99_postprocess.sh`](scripts/sge_templates/sge_99_postprocess.sh) runs `08 → 09 → 10 → 12 → 13` automatically via `qsub -hold_jid eggnog_opt3,hgt_l1_dmd,hgt_l3_tree,tnp_bac_uncap`.

---

## Repository Contents & Table Mapping

| Path | Description | Study Link |
|---|---|---|
| `docs/Workflow_Methodological.*` | Complete methodological workflow diagram (PNG, PDF, SVG) | Methods overview |
| `docs/SGE_Parallelization_and_Optimizations.md` | Detailed Spanish guide to SGE parallelization, chunking, RAM tuning & I/O optimizations | HPC / Reproducibility |
| `scripts/utils/header_fasta.pl` | Perl FASTA header standardization utility | Methods (ORF standardization) |
| `supplementary_tables/Supplementary_Tables_S1-S17.xlsx` | Consolidated 42-sheet workbook (`Index` + all 41 data tables) | Supplementary Tables S1–S17 |
| `results/master_archaea_metrics.tsv` | Per-genome GTDB v232, assembly, duplication & replicon master table | Table 1, Table S1 |
| `results/stats_results/` | PGLS scaling, multimodality tests, NB-GLMM FDR outliers, Persistence Index CIs, Chr vs. Plasmid | Figs. 1–2, Fig. S1, Tables 1–2, Tables S2, S4–S6 |
| `results/threshold_sensitivity/` | 30%–95% PGLS sensitivity curve (`n = 241`) & Nei–Gojobori *d*<sub>S</sub>/*d*<sub>N</sub> (`1,556` pairs, `60` closed spp.) | Fig. 1c, Fig. 4b, Tables S3, S12 |
| `results/functional_enrichment/` | Formal COG/Pfam/KO Fisher + BH-FDR tables & full curated Pfam-MGE ablation | Fig. 3, Tables S7–S9 |
| `results/hgt_results/` | Paralog vs. xenolog Layer 1 (DIAMOND), Layer 2 (&#124;ΔGC&#124; / Tnp dist.), Layer 3 (`300` ML trees) | Fig. 4a, Tables S10–S11 |
| `results/pangenomes_top10/` | Within-species Core vs. Accessory pangenomes (top 10 species, `304` genomes) | Fig. 4c, Table S13 |
| `results/tnp_crossdomain/` | Uncapped 978 Archaea vs. 4,445 Bacteria Tnp prevalence, PERMANOVA & `betadisper()` | Fig. 5a, Table 3, Tables S14–S15 |
| `results/tnp_shared_hgt_trees/` | Top 12 shared Tnp cross-domain max identity & `12/12` IQ-TREE 3 HGT classifications | Fig. 5b, Table 3, Table S16 |
| `results/tnp_pairwise/` | True intragenomic pairwise Tnp identities (closed *N. gelatinilyticum*, *H. morrhuae*, *T. bergensis*) | Fig. 5c–d, Table 4, Table S17 |
| `figures/` | Publication-ready figures (`Fig1`–`Fig5`, `FigS1`) in PNG (300 DPI), PDF, and SVG | Main & Supplementary Figures |

---

## License

Released under the [MIT License](LICENSE).
