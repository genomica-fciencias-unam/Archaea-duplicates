#!/usr/bin/env Rscript
# ==============================================================================
# 13_permanova_betadisper.R — PCoA Bray-Curtis, PERMANOVA y PERMDISP (betadisper)
# ==============================================================================
# Clase / Ruta C (Estadística multivariada de comunidades de transposasas):
#   Cuando queremos probar si los repertorios de transposasas difieren entre
#   Archaea y Bacteria —o entre filos dentro de Archaea— el paquete `vegan` nos
#   da una herramienta clásica de ecología de comunidades: PERMANOVA (`adonis2`).
#   Pero ¡ojo con la trampa más común en ecología microbiana y genómica!:
#   un p-valor significativo en PERMANOVA puede deberse a diferencias reales en
#   la posición del centroide O a diferencias en la dispersión (varianza
#   multivariada) entre grupos. Por eso SIEMPRE debemos acompañar `adonis2()`
#   con una prueba de homogeneidad de dispersiones (`betadisper()` + `permutest()`)
#   y reportar ambos estadísticos (R^2 de PERMANOVA y F de betadisper).
#
# Criterios de selección y decisiones metodológicas:
#   1. Estandarización por abundancia relativa (`decostand(..., method = "total")`):
#      Normaliza cada genoma a proporciones que suman 1 para que un genoma con
#      200 transposasas no domine la distancia por puro volumen absoluto frente
#      a uno con 5 transposasas.
#   2. Disimilitud de Bray-Curtis (`vegdist(..., method = "bray")`) y PCoA
#      (`cmdscale(..., k = 2, eig = TRUE)`): la varianza explicada de los ejes
#      PCoA1/PCoA2 se calcula sobre la suma de eigenvalores positivos.
#   3. Comparación 1 (Inter-dominio): todos los genomas portadores de >= 1
#      transposasa (Archaea Option 3 vs. Bacteria eggNOG v5), 999 permutaciones.
#   4. Comparación 2 (Intra-Archaea por filo GTDB): se retienen únicamente filos
#      con `n >= 5` genomas portadores de transposasas (para que las pruebas de
#      centroide y dispersión sean estadísticamente estables) y se eliminan
#      familias con suma 0 en ese subconjunto.
#
# Archivos de entrada (Inputs):
#   - `<mat_file>`: `domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv` (del script 12).
#
# Archivos de salida (Outputs en `<out_dir>`):
#   - `permanova_betadisper_summary.tsv`: tabla resumen con número de genomas,
#     `permanova_R2`, `permanova_F`, `permanova_p`, `betadisper_F`,
#     `betadisper_p` y % de varianza explicada de PCoA1/PCoA2.
#
# Uso:
#   Rscript scripts/13_permanova_betadisper.R <matriz_conteos.tsv> <out_dir>
# ==============================================================================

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

# ------------------------------------------------------------------------------
# PASO 1: Comparación inter-dominio (Archaea vs. Bacteria) sobre perfiles de
# abundancia relativa con Bray-Curtis, PCoA, PERMANOVA y betadisper (999 perm.)
# ------------------------------------------------------------------------------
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

# ------------------------------------------------------------------------------
# PASO 2: Comparación intra-Archaea por filo GTDB (solo filos con n >= 5 genomas)
# ------------------------------------------------------------------------------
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

# ------------------------------------------------------------------------------
# PASO 3: Exportar tabla resumen con todos los estadísticos multivariados
# ------------------------------------------------------------------------------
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
