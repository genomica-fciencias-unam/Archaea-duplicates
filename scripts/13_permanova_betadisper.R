#!/usr/bin/env Rscript
# 13_permanova_betadisper.R
# Runs Bray-Curtis PCoA, PERMANOVA (adonis2, 999 permutations), and homogeneity
# of multivariate dispersion (PERMDISP / betadisper + permutest) on the clean,
# uncapped, dereplicated Option 3 Archaea vs. eggNOG v5 Bacteria Tnp matrix.

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
})

args <- commandArgs(trailingOnly = TRUE)
mat_file <- if (length(args) >= 1) args[1] else "work/tnp_crossdomain/domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv"
out_dir  <- if (length(args) >= 2) args[2] else dirname(mat_file)

set.seed(42)
df <- read_tsv(mat_file, show_col_types = FALSE)
meta <- df %>% dplyr::select(Genome_ID, Domain, Phylum)
mat  <- df %>% dplyr::select(-Genome_ID, -Domain, -Phylum) %>% as.matrix()
rownames(mat) <- meta$Genome_ID

# 1. Domain comparison: Archaea vs Bacteria (relative abundances)
rel_mat <- decostand(mat, method = "total")
cat("Total genomes with >=1 Tnp:", nrow(rel_mat),
    "| Archaea:", sum(meta$Domain == "Archaea"),
    "| Bacteria:", sum(meta$Domain == "Bacteria"),
    "| Active Tnp families:", ncol(rel_mat), "\n")

bray_dom <- vegdist(rel_mat, method = "bray")
pcoa_dom <- cmdscale(bray_dom, k = 2, eig = TRUE)
pos_eig  <- pcoa_dom$eig[pcoa_dom$eig > 0]
var_exp  <- round(100 * pcoa_dom$eig[1:2] / sum(pos_eig), 2)
cat("Domain PCoA variance explained: Axis 1 =", var_exp[1], "%, Axis 2 =", var_exp[2], "%\n")

perm_dom <- adonis2(bray_dom ~ Domain, data = meta, permutations = 999)
cat("\n=== PERMANOVA: Archaea vs Bacteria ===\n")
print(perm_dom)

disp_dom <- betadisper(bray_dom, meta$Domain)
disp_test_dom <- permutest(disp_dom, permutations = 999)
cat("\n=== PERMDISP (betadisper): Archaea vs Bacteria ===\n")
print(disp_test_dom)
cat("Mean distance to centroid:", paste(names(disp_dom$group.distances), round(disp_dom$group.distances, 4), sep = "=", collapse = ", "), "\n")

# 2. Within-Archaea phylum comparison (for phyla with >= 5 genomes with >=1 Tnp)
arc_idx <- which(meta$Domain == "Archaea")
meta_arc <- meta[arc_idx, ]
phy_counts <- table(meta_arc$Phylum)
keep_phy <- names(phy_counts[phy_counts >= 5])
arc_keep <- which(meta$Domain == "Archaea" & meta$Phylum %in% keep_phy)
meta_ak  <- meta[arc_keep, ]
rel_ak   <- rel_mat[arc_keep, , drop = FALSE]
rel_ak   <- rel_ak[, colSums(rel_ak) > 0, drop = FALSE]

bray_phy <- vegdist(rel_ak, method = "bray")
perm_phy <- adonis2(bray_phy ~ Phylum, data = meta_ak, permutations = 999)
disp_phy <- betadisper(bray_phy, meta_ak$Phylum)
disp_test_phy <- permutest(disp_phy, permutations = 999)

cat("\n=== PERMANOVA: Within Archaea by GTDB Phylum (phyla with n>=5, total n=", nrow(meta_ak), ") ===\n", sep = "")
print(perm_phy)
cat("\n=== PERMDISP (betadisper): Within Archaea by GTDB Phylum ===\n")
print(disp_test_phy)

# Save summary table
res_tbl <- tibble(
  comparison = c("Domain_Archaea_vs_Bacteria", "Archaea_GTDB_Phyla_n5plus"),
  n_genomes = c(nrow(meta), nrow(meta_ak)),
  n_archaea = c(sum(meta$Domain == "Archaea"), nrow(meta_ak)),
  n_bacteria = c(sum(meta$Domain == "Bacteria"), 0),
  permanova_R2 = c(round(perm_dom$R2[1], 5), round(perm_phy$R2[1], 5)),
  permanova_F  = c(round(perm_dom$F[1], 3), round(perm_phy$F[1], 3)),
  permanova_p  = c(perm_dom$`Pr(>F)`[1], perm_phy$`Pr(>F)`[1]),
  betadisper_F = c(round(disp_test_dom$tab$F[1], 3), round(disp_test_phy$tab$F[1], 3)),
  betadisper_p = c(disp_test_dom$tab$`Pr(>F)`[1], disp_test_phy$tab$`Pr(>F)`[1]),
  pcoa1_pct = c(var_exp[1], NA),
  pcoa2_pct = c(var_exp[2], NA)
)
write_tsv(res_tbl, file.path(out_dir, "permanova_betadisper_summary.tsv"))
cat("\nSaved summary ->", file.path(out_dir, "permanova_betadisper_summary.tsv"), "\n")
