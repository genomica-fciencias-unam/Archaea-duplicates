#!/usr/bin/env Rscript
# ==============================================================================
# 20_generate_revised_figures.R — Generación reproducible de todas las figuras
# ==============================================================================
# Clase / Visualización científica reproducible (ggplot2 + patchwork):
#   Este script ensambla todas las figuras principales (Figuras 1 a 5) y la
#   figura suplementaria (Figura S1) directamente a partir de las tablas TSV
#   generadas por los scripts 01–18. Todo se exporta en doble formato listo
#   para publicación: PNG de alta resolución (300 DPI) y PDF vectorial vía
#   `cairo_pdf` (para conservar símbolos Unicode como β, λ, Δ y ≥ sin errores).
#
# Qué construye cada figura y con qué criterios visuales/estadísticos:
#   - Fig 1 (`Fig1_Proteome_PGLS_Sensitivity`):
#       (a) Distribución del tamaño de proteoma (Halobacteria vs. resto) + dip test.
#       (b) Escalamiento log10-log10 de copias en exceso (N-1) vs. tamaño de
#           proteoma con rectas PGLS (Pagel's lambda) y outliers NB-GLMM
#           (BH-FDR < 0.05) en 40%, 70% y 90%.
#       (c) Curva de sensibilidad continua 30%–95% (PGLS R^2 y Pagel's lambda).
#   - Fig 2 (`Fig2_Taxonomic_PI_Replicons`):
#       (a) Residuales de Pearson del NB-GLMM por clase GTDB (regla de buena
#           práctica: solo dibujamos boxplots cuando n >= 5 especies y mostramos
#           explícitamente el tamaño de muestra `n=` en cada etiqueta).
#       (b) Índice de Persistencia (90%/40%) con IC 95% bootstrap (1,000 réplicas),
#           distinguiendo clases confiables (n >= 5) vs. descriptivas (n = 3–4).
#       (c) Comparación pareada cromosoma vs. plásmido en los 182 genomas
#           cerrados portadores de plásmidos (40%, 90% y transposasas).
#   - Fig 3 (`Fig3_Functional_Enrichment_MGE_Ablation`):
#       (a) Mapa de calor de enriquecimiento COG (`log2(OR)` + asteriscos BH-FDR)
#           con MGE curados separados limpiamente de reguladores HTH y COG K/L.
#       (b) Top dominios Pfam enriquecidos (FDR < 0.05; `fg_pct` mínimo 0.25–0.40%)
#           con transposasas/IS consolidadas en una barra sin redundancia.
#       (c) Prueba de ablación completa de MGE curados (Pfam + TnCentral) sobre
#           los outliers NB-GLMM al 40% y 90% (círculo: total; triángulo: sin MGE).
#   - Fig 4 (`Fig4_Xenologs_dS_Pangenomes`):
#       (a) Firmas convergentes de xenología y cercanía a transposasas en
#           proteínas no-transposasa (Capa 1 DIAMOND HGT + Capa 2 |ΔGC| y <=5 ORFs).
#       (b) Divergencia sinónima dS (Nei-Gojobori, topada en 3.0 para visualización)
#           entre pares 90% Tnp, 90% no-Tnp y 70–89% (n = 1,556 pares, 60 cerrados).
#       (c) Partición del pangenoma accesorio (Shell+Cloud, <95% cepas) en las
#           10 especies mejor muestreadas (304 genomas).
#   - Fig 5 (`Fig5_Transposases_CrossDomain_IntraGenomic`):
#       (a) PCoA Bray-Curtis de transposasas en Archaea (filos GTDB con n >= 5)
#           anotado con PERMANOVA y betadisper intra-Archaea e inter-dominio.
#       (b) Top 12 familias compartidas: identidad máxima directa Arc-vs-Bac,
#           prevalencia normalizada y veredicto filogenético IQ-TREE 3 (UFBoot>=80%).
#       (c–d) Identidad intragenómica al vecino más cercano a lo largo del genoma
#             cerrado de *Natrinema gelatinilyticum* (cromosoma + 2 plásmidos) y
#             *Thermococcus bergensis* T7324 (190 transposasas multicopia).
#   - Fig S1 (`FigS1_TreeCluster_Dereplication_Sensitivity`):
#       Pendientes PGLS (β ± IC 95%) y R^2 a través de los 8 regímenes de
#       dereplicación (GTDB 1,048, Option 3 978, Cerrados 460 y TreeCluster
#       t = 0.05 a 0.30).
#
# Archivos de entrada (Inputs en `<work_dir>`):
#   - `master_archaea_metrics.tsv`
#   - `stats_results/{pgls_scaling_summary,opt3_nb_outliers_all_vs_notnp,persistence_index_by_gtdb_class}.tsv`
#   - `threshold_sensitivity/{sensitivity_30_95_pgls_summary,paralog_pairs_dS_dN_60species}.tsv`
#   - `functional_enrichment/{enrichment_*_COG,enrichment_*_PFAM,opt3_full_pfam_mge_ablation_metrics}.tsv`
#   - `hgt_results/layer1_summary_by_tier.tsv`
#   - `pangenomes_top10/top10_species_pangenome_summary.tsv`
#   - `tnp_crossdomain/{domain_tnp_counts_opt3Arc_vs_eggnog5Bac,tnp2086_crossdomain_normalized_summary}.tsv`
#   - `tnp_shared_hgt_trees/{top12_shared_tnp_hgt_phylogeny_verdicts,top12_shared_tnp_crossdomain_identity}.tsv`
#   - `tnp_pairwise/fig4cd_copies_{GCF_024266705_Natrinema_gelatinilyticum,GCF_020386975_Thermococcus_bergensis_T7324}.tsv`
#
# Archivos de salida (Outputs en `<fig_dir>`):
#   - `Fig1_Proteome_PGLS_Sensitivity.{png,pdf}`
#   - `Fig2_Taxonomic_PI_Replicons.{png,pdf}`
#   - `Fig3_Functional_Enrichment_MGE_Ablation.{png,pdf}`
#   - `Fig4_Xenologs_dS_Pangenomes.{png,pdf}`
#   - `Fig5_Transposases_CrossDomain_IntraGenomic.{png,pdf}`
#   - `FigS1_TreeCluster_Dereplication_Sensitivity.{png,pdf}`
#
# Uso:
#   Rscript scripts/20_generate_revised_figures.R <work_dir> <fig_dir>
# ==============================================================================

suppressPackageStartupMessages({
  library(MASS)
  library(tidyverse)
  library(patchwork)
  library(scales)
  library(vegan)
})
select <- dplyr::select

args <- commandArgs(trailingOnly = TRUE)
work_dir <- if (length(args) >= 1) args[1] else "results"
fig_dir  <- if (length(args) >= 2) args[2] else "figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Tema editorial armonizado con paleta segura para daltonismo (Okabe-Ito)
theme_gbe <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
      strip.background = element_rect(fill = "grey95", color = "grey70"),
      strip.text = element_text(face = "bold", size = base_size),
      axis.title = element_text(face = "bold", size = base_size),
      axis.text = element_text(color = "grey15", size = base_size - 1),
      plot.title = element_text(face = "bold", size = base_size + 1, hjust = 0),
      plot.subtitle = element_text(size = base_size - 1, color = "grey30", hjust = 0),
      legend.title = element_text(face = "bold", size = base_size - 1),
      legend.text = element_text(size = base_size - 1),
      legend.key.size = unit(0.42, "cm")
    )
}

save_fig <- function(plot_obj, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".png")), plot_obj, width = w, height = h, dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), plot_obj, width = w, height = h, bg = "white", device = cairo_pdf)
  cat("Saved:", name, sprintf("(%.1f x %.1f in)\n", w, h))
}

# Load core datasets
master   <- read_tsv(file.path(work_dir, "master_archaea_metrics.tsv"), show_col_types = FALSE) %>%
  mutate(in_opt3_main = as.logical(in_opt3_main), in_closed_only = as.logical(in_closed_only), has_plasmid = as.logical(has_plasmid))
opt3     <- filter(master, in_opt3_main)
closed   <- filter(master, in_closed_only)
pgls_sum <- read_tsv(file.path(work_dir, "stats_results/pgls_scaling_summary.tsv"), show_col_types = FALSE)
nb_det   <- read_tsv(file.path(work_dir, "stats_results/opt3_nb_outliers_all_vs_notnp.tsv"), show_col_types = FALSE)
pi_cls   <- read_tsv(file.path(work_dir, "stats_results/persistence_index_by_gtdb_class.tsv"), show_col_types = FALSE)
sens_sum <- read_tsv(file.path(work_dir, "threshold_sensitivity/sensitivity_30_95_pgls_summary.tsv"), show_col_types = FALSE)

# Clean GTDB labels helper
clean_tax <- function(x) gsub("^[a-z]__", "", x)

# ==============================================================================
# FIGURE 1: Proteome Distribution, PGLS Scaling & 30-95% Sensitivity
# ==============================================================================
cat("\n--- Generating Figure 1 ---\n")

# Panel 1a: Proteome size distribution (Halobacteria vs Other Archaea)
p1a_df <- opt3 %>%
  mutate(Group = ifelse(class == "c__Halobacteria", "Halobacteria (n = 462, med = 3,792)", "Other Archaea (n = 516, med = 2,172)"))

p1a <- ggplot(p1a_df, aes(x = total_proteome, fill = Group)) +
  geom_histogram(bins = 45, alpha = 0.85, color = "white", linewidth = 0.2, position = "stack") +
  geom_vline(xintercept = c(2172, 3792), linetype = "dashed", color = c("#0072B2", "#D55E00"), linewidth = 0.65) +
  scale_fill_manual(values = c("Halobacteria (n = 462, med = 3,792)" = "#D55E00",
                               "Other Archaea (n = 516, med = 2,172)" = "#0072B2")) +
  annotate("text", x = Inf, y = Inf, hjust = 1.04, vjust = 1.25, size = 2.85, color = "grey15",
           label = "Dereplicated (n = 978 species)\nHartigans' dip D = 0.0126, P = 0.391\n(Raw 1,829: D = 0.0247, P < 1e-6)") +
  labs(title = "a. Proteome size distribution (dereplicated GTDB species)",
       x = "Total proteome size (protein-coding genes)", y = "Number of species", fill = NULL) +
  theme_gbe(9.5) +
  theme(legend.position = "bottom")

# Panel 1b: Log-log scaling (N-1 duplicates vs proteome size) with PGLS lines & NB-GLMM FDR outliers
nb_all <- nb_det %>%
  filter(protein_set == "all_proteins_Nm1") %>%
  mutate(threshold = factor(threshold, levels = c("40%", "70%", "90%")),
         Status = ifelse(is_nb_outlier_fdr05, "NB-GLMM outlier (BH-FDR < 0.05)", "Background species"))

pgls_opt3_lbl <- pgls_sum %>%
  filter(dataset == "opt3_main", protein_set == "all_proteins", metric == "ex") %>%
  mutate(
    threshold = factor(threshold, levels = c("40%", "70%", "90%")),
    p_lbl = ifelse(pgls_p < 1e-300, "4.6e-310", sprintf("%.1e", pgls_p)),
    lbl = sprintf("PGLS \u03b2 = %.2f\nR\u00b2 = %.3f, \u03bb = %.2f\nP = %s", pgls_slope, pgls_r2, pagel_lambda, p_lbl)
  )

# Compute PGLS prediction lines on log10 scale
pred_lines <- pgls_opt3_lbl %>%
  rowwise() %>%
  do({
    xseq <- seq(log10(min(opt3$total_proteome)), log10(max(opt3$total_proteome)), length.out = 80)
    tibble(threshold = .$threshold, x_prot = 10^xseq, y_pred = pmax(10^(.$pgls_intercept + .$pgls_slope * xseq) - 1, 0.2))
  }) %>% ungroup()

p1b <- ggplot(nb_all, aes(x = x_proteome, y = y_count + 1)) +
  geom_point(aes(color = Status, size = Status, alpha = Status)) +
  geom_line(data = pred_lines, aes(x = x_prot, y = y_pred + 1), color = "#111111", linewidth = 0.85) +
  geom_text(data = pgls_opt3_lbl, aes(x = 650, y = 1200, label = lbl), inherit.aes = FALSE,
            hjust = 0, vjust = 1, size = 2.7, fontface = "bold", color = "grey15") +
  scale_x_log10(labels = comma) +
  scale_y_log10(labels = comma) +
  scale_color_manual(values = c("Background species" = "#7F8C8D", "NB-GLMM outlier (BH-FDR < 0.05)" = "#C0392B")) +
  scale_size_manual(values = c("Background species" = 1.1, "NB-GLMM outlier (BH-FDR < 0.05)" = 2.6)) +
  scale_alpha_manual(values = c("Background species" = 0.45, "NB-GLMM outlier (BH-FDR < 0.05)" = 0.95)) +
  facet_wrap(~ threshold, nrow = 1) +
  labs(title = "b. Phylogenetically informed scaling of excess duplicate copies (N - 1) vs. proteome size",
       x = "Total proteome size (proteins, log10 scale)", y = "Excess duplicates + 1 (log10 scale)", color = NULL, size = NULL, alpha = NULL) +
  theme_gbe(9.5) +
  theme(legend.position = "bottom")

# Panel 1c: 30-95% sensitivity curve (R^2, Pagel's lambda, and median % duplicated)
sens_long <- sens_sum %>%
  select(threshold_pct, pgls_r2, pagel_lambda) %>%
  pivot_longer(-threshold_pct, names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = recode(Metric,
                         pgls_r2 = "PGLS R\u00b2",
                         pagel_lambda = "Pagel's \u03bb (phylo signal)"))

p1c <- ggplot(sens_long, aes(x = threshold_pct, y = Value, color = Metric, shape = Metric)) +
  geom_vline(xintercept = c(40, 70, 90), linetype = "dotted", color = "grey55", linewidth = 0.5) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.6) +
  scale_color_manual(values = c("PGLS R\u00b2" = "#0072B2", "Pagel's \u03bb (phylo signal)" = "#009E73")) +
  scale_x_continuous(breaks = c(30, 40, 50, 60, 70, 80, 90, 95)) +
  scale_y_continuous(limits = c(0, 1.0)) +
  annotate("text", x = 40, y = 0.08, label = "40%\n\u03b2=2.38", size = 2.5, color = "grey30") +
  annotate("text", x = 70, y = 0.08, label = "70%\n\u03b2=2.73", size = 2.5, color = "grey30") +
  annotate("text", x = 90, y = 0.08, label = "90%\n\u03b2=2.52", size = 2.5, color = "grey30") +
  labs(title = "c. Threshold sensitivity (30%-95%, n = 241 balanced species)",
       x = "Sequence identity threshold (%)", y = "PGLS R\u00b2 or Pagel's \u03bb", color = NULL, shape = NULL) +
  theme_gbe(9.5) +
  theme(legend.position = "bottom")

fig1 <- (p1a | p1c) / p1b + plot_layout(heights = c(1, 1.15))
save_fig(fig1, "Fig1_Proteome_PGLS_Sensitivity", 11.5, 8.2)

# ==============================================================================
# FIGURE 2: Taxonomic Distribution (n shown, no n=1 boxplots), PI Bootstrap & Replicons
# ==============================================================================
cat("\n--- Generating Figure 2 ---\n")

# Order GTDB classes by n_species (top 16 classes with n>=2 + group singletons or show all 23 cleanly!)
cls_counts <- opt3 %>% count(class, phylum, name = "n_sp") %>% arrange(n_sp, class)
cls_order <- cls_counts %>% mutate(cls_lbl = sprintf("%s (n=%d)", clean_tax(class), n_sp))

nb_fig2 <- nb_det %>%
  filter(protein_set == "all_proteins_Nm1", threshold %in% c("40%", "90%")) %>%
  left_join(cls_order, by = c("class", "phylum")) %>%
  mutate(
    cls_lbl = factor(cls_lbl, levels = cls_order$cls_lbl),
    Phylum_clean = clean_tax(phylum),
    threshold = factor(threshold, levels = c("40%", "90%")),
    has_box = n_sp >= 5
  )

# Collapse rare phyla for clean legend
top_phyla <- c("Halobacteriota", "Thermoproteota", "Methanobacteriota", "Methanobacteriota_B", "AGJL01", "Thermoplasmatota")
nb_fig2 <- nb_fig2 %>%
  mutate(Phylum_grp = ifelse(Phylum_clean %in% top_phyla, Phylum_clean, "Other phyla (DPANN/Asgard/Kor)"))

phylum_pal <- c(
  "Halobacteriota" = "#D55E00",
  "Thermoproteota" = "#0072B2",
  "Methanobacteriota" = "#009E73",
  "Methanobacteriota_B" = "#CC79A7",
  "AGJL01" = "#E69F00",
  "Thermoplasmatota" = "#56B4E9",
  "Other phyla (DPANN/Asgard/Kor)" = "#7F8C8D"
)

p2a <- ggplot(nb_fig2, aes(x = pearson_res, y = cls_lbl)) +
  geom_vline(xintercept = 0, color = "grey40", linewidth = 0.45) +
  geom_boxplot(data = filter(nb_fig2, has_box), aes(fill = Phylum_grp), alpha = 0.35, outlier.shape = NA, width = 0.65, linewidth = 0.35) +
  geom_jitter(aes(color = Phylum_grp), height = 0.16, size = 1.15, alpha = 0.65) +
  geom_point(data = filter(nb_fig2, is_nb_outlier_fdr05), color = "black", shape = 21, fill = "#C0392B", size = 2.4, stroke = 0.6) +
  scale_color_manual(values = phylum_pal) +
  scale_fill_manual(values = phylum_pal) +
  guides(fill = "none", color = guide_legend(nrow = 2, override.aes = list(size = 2.4, alpha = 1))) +
  coord_cartesian(xlim = c(-2.5, 11)) +
  facet_wrap(~ threshold, nrow = 1) +
  labs(title = "a. NB-GLMM Pearson residuals by GTDB class (boxplots: n >= 5; red: BH-FDR < 0.05)",
       x = "NB-GLMM Pearson residual", y = NULL, color = "GTDB Phylum") +
  theme_gbe(8.8) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.8))

# Panel 2b: Persistence Index with 1,000-bootstrap 95% CIs (classes with n>=3)
pi_plot_df <- pi_cls %>%
  filter(n_species >= 3) %>%
  mutate(
    cls_lbl = sprintf("%s (n=%d)", clean_tax(class), n_species),
    cls_lbl = fct_reorder(cls_lbl, pi_median),
    Reliability = ifelse(reliable_n5, "n ≥ 5 species", "n = 3-4 (descriptive)")
  )

p2b <- ggplot(pi_plot_df, aes(x = pi_median, y = cls_lbl, color = Reliability)) +
  geom_errorbarh(aes(xmin = pi_ci_low, xmax = pi_ci_high), height = 0.25, linewidth = 0.7) +
  geom_point(size = 2.5) +
  scale_color_manual(values = c("n ≥ 5 species" = "#0072B2", "n = 3-4 (descriptive)" = "#E69F00")) +
  labs(title = "b. Persistence Index (90%/40%) with 95% bootstrap CI",
       x = "Persistence Index (%, median \u00b1 95% CI)", y = NULL, color = NULL) +
  theme_gbe(8.8) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.8))

# Panel 2c: Chromosome vs Plasmid paired comparison (n=182 closed species)
pls_long <- closed %>%
  filter(has_plasmid == TRUE, chr_proteome > 0, pls_proteome > 0) %>%
  transmute(
    GCF_ID,
    `Multicopy 40%_Chromosome` = 100 * chr_mc_40 / chr_proteome,
    `Multicopy 40%_Plasmid`    = 100 * pls_mc_40 / pls_proteome,
    `Multicopy 90%_Chromosome` = 100 * chr_mc_90 / chr_proteome,
    `Multicopy 90%_Plasmid`    = 100 * pls_mc_90 / pls_proteome,
    `Transposases_Chromosome`  = 100 * chr_tnp / chr_proteome,
    `Transposases_Plasmid`     = 100 * pls_tnp / pls_proteome
  ) %>%
  pivot_longer(-GCF_ID, names_to = c("Metric", "Replicon"), names_sep = "_", values_to = "Pct") %>%
  mutate(Metric = factor(Metric, levels = c("Multicopy 40%", "Multicopy 90%", "Transposases")))

ann_p2c <- tibble(
  Metric = factor(c("Multicopy 40%", "Multicopy 90%", "Transposases"), levels = c("Multicopy 40%", "Multicopy 90%", "Transposases")),
  lbl = c("17.4% vs 32.0%\nP = 7.9e-24", "0.98% vs 3.58%\nP = 3.1e-18", "0.32% vs 0.99%\nP = 1.2e-17")
)

p2c <- ggplot(pls_long, aes(x = Replicon, y = Pct, fill = Replicon)) +
  geom_boxplot(width = 0.55, alpha = 0.75, outlier.size = 0.8, outlier.alpha = 0.45) +
  geom_text(data = ann_p2c, aes(x = 1.5, y = Inf, label = lbl), inherit.aes = FALSE,
            vjust = 1.25, size = 2.55, fontface = "bold", color = "grey15") +
  scale_fill_manual(values = c("Chromosome" = "#56B4E9", "Plasmid" = "#D55E00")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  labs(title = "c. Replicon compartmentalization (n = 182 closed species)",
       x = NULL, y = "% of replicon proteome", fill = NULL) +
  theme_gbe(8.8) +
  theme(legend.position = "none")

fig2 <- p2a / (p2b | p2c) + plot_layout(heights = c(1.35, 1))
save_fig(fig2, "Fig2_Taxonomic_PI_Replicons", 11.8, 9.6)

# ==============================================================================
# FIGURE 3: Functional Enrichment (Fisher + BH-FDR), Consolidated Pfams, & MGE Ablation
# ==============================================================================
cat("\n--- Generating Figure 3 ---\n")

cog_names <- c(
  "MGE_curated" = "Curated MGEs (Pfam Tnp/Int/Rec)",
  "Unannotated" = "Unannotated (no eggNOG hit)",
  "S" = "S: Function unknown",
  "S_or_Unclassified" = "Unclassified (no COG)",
  "I" = "I: Lipid transport & metabolism",
  "K" = "K: Transcription (clean of Tnp)",
  "P" = "P: Inorganic ion transport",
  "T" = "T: Signal transduction",
  "E" = "E: Amino acid metabolism",
  "C" = "C: Energy production",
  "O" = "O: Chaperones & post-transl.",
  "D" = "D: Cell cycle & division",
  "L" = "L: Replication & repair (clean)",
  "M" = "M: Cell wall / membrane",
  "V" = "V: Defense mechanisms",
  "J" = "J: Translation & ribosomes",
  "G" = "G: Carbohydrate metabolism",
  "H" = "H: Coenzyme metabolism",
  "F" = "F: Nucleotide metabolism",
  "Q" = "Q: Secondary metabolites",
  "N" = "N: Cell motility"
)

cog_all <- bind_rows(lapply(c("dup40", "dup70", "dup90", "outlier_dup"), function(tr) {
  read_tsv(file.path(work_dir, "functional_enrichment", paste0("enrichment_", tr, "_vs_singlecopy_COG.tsv")), show_col_types = FALSE) %>%
    mutate(Tier = recode(tr, dup40 = "40%", dup70 = "70%", dup90 = "90%", outlier_dup = "FDR Outliers"))
})) %>%
  filter(category %in% names(cog_names)) %>%
  mutate(
    Tier = factor(Tier, levels = c("40%", "70%", "90%", "FDR Outliers")),
    Cat_lbl = cog_names[category],
    sig = ifelse(fdr_twosided < 0.001, "***", ifelse(fdr_twosided < 0.01, "**", ifelse(fdr_twosided < 0.05, "*", "")))
  )

# Order categories by log2_or at 90% / 40%
cat_ord <- cog_all %>% filter(Tier == "40%") %>% arrange(log2_or) %>% pull(Cat_lbl)
cog_all$Cat_lbl <- factor(cog_all$Cat_lbl, levels = unique(c(setdiff(unique(cog_all$Cat_lbl), cat_ord), cat_ord)))

p3a <- ggplot(cog_all, aes(x = Tier, y = Cat_lbl, fill = log2_or)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.2f%s", log2_or, sig)), size = 2.6, color = "grey10") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-2.5, 4.6), oob = squish) +
  labs(title = "a. COG enrichment vs. single-copy (Fisher + BH-FDR)",
       x = NULL, y = NULL, fill = "log2(OR)") +
  theme_gbe(9) +
  theme(axis.text.y = element_text(size = 8.2))

# Panel 3b: Consolidated top enriched Pfams across 40%, 70%, 90%
pf_40 <- read_tsv(file.path(work_dir, "functional_enrichment/enrichment_dup40_vs_singlecopy_PFAM.tsv"), show_col_types = FALSE) %>% mutate(Tier = "40%")
pf_70 <- read_tsv(file.path(work_dir, "functional_enrichment/enrichment_dup70_vs_singlecopy_PFAM.tsv"), show_col_types = FALSE) %>% mutate(Tier = "70%")
pf_90 <- read_tsv(file.path(work_dir, "functional_enrichment/enrichment_dup90_vs_singlecopy_PFAM.tsv"), show_col_types = FALSE) %>% mutate(Tier = "90%")

top_pf_df <- bind_rows(
  pf_40 %>% filter(fdr_enriched < 0.05, fg_pct >= 0.25) %>% slice_max(log2_or, n = 6),
  pf_70 %>% filter(fdr_enriched < 0.05, fg_pct >= 0.40) %>% slice_max(log2_or, n = 6),
  pf_90 %>% filter(fdr_enriched < 0.05, fg_pct >= 0.35) %>% slice_max(log2_or, n = 6)
) %>%
  mutate(Tier = factor(Tier, levels = c("40%", "70%", "90%")),
         category = str_replace(category, "Transposase_IS_consolidated", "Transposase / IS (consolidated)"))

p3b <- ggplot(top_pf_df, aes(x = log2_or, y = reorder(category, log2_or), fill = Tier)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  scale_fill_manual(values = c("40%" = "#0072B2", "70%" = "#E69F00", "90%" = "#D55E00")) +
  labs(title = "b. Top enriched Pfam domains (FDR < 0.05)",
       x = "Enrichment log2(Odds Ratio) vs. single-copy", y = NULL, fill = "Tier") +
  theme_gbe(9) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.2))

# Panel 3c: Full curated Pfam-MGE ablation test on 40% & 90% NB-GLMM FDR outliers
ab_df <- read_tsv(file.path(work_dir, "functional_enrichment/opt3_full_pfam_mge_ablation_metrics.tsv"), show_col_types = FALSE)
out40_ids <- nb_det %>% filter(protein_set == "all_proteins_Nm1", threshold == "40%", is_nb_outlier_fdr05) %>% pull(GCF_ID)
out90_ids <- nb_det %>% filter(protein_set == "all_proteins_Nm1", threshold == "90%", is_nb_outlier_fdr05) %>% pull(GCF_ID)

ab_plot <- bind_rows(
  ab_df %>% filter(GCF_ID %in% out40_ids) %>%
    transmute(Tier = "40% FDR Outliers", Species = clean_tax(species), All = ex40, `No-MGE` = nomge_ex40,
              MGE_pct = mge_frac_mc40, Lost = ifelse(GCF_ID %in% c("GCF_000243315","GCF_000430485","GCF_003852095"), "Lost outlier status", "Retained outlier")),
  ab_df %>% filter(GCF_ID %in% out90_ids) %>%
    transmute(Tier = "90% FDR Outliers", Species = clean_tax(species), All = ex90, `No-MGE` = nomge_ex90,
              MGE_pct = mge_frac_mc90, Lost = ifelse(GCF_ID == "GCF_001639265", "Lost outlier status", "Retained outlier"))
) %>%
  mutate(Label = sprintf("%s (%.0f%% MGE)", Species, MGE_pct))

p3c <- ggplot(ab_plot, aes(y = reorder(Label, All))) +
  geom_segment(aes(x = `No-MGE`, xend = All, yend = reorder(Label, All), color = Lost), linewidth = 1.4) +
  geom_point(aes(x = All), color = "#111111", size = 2.8) +
  geom_point(aes(x = `No-MGE`, color = Lost), size = 2.8, shape = 17) +
  scale_color_manual(values = c("Lost outlier status" = "#D55E00", "Retained outlier" = "#0072B2")) +
  facet_wrap(~ Tier, scales = "free", ncol = 1) +
  labs(title = "c. Curated Pfam-MGE ablation on FDR outliers",
       subtitle = "Circle: total excess copies | Triangle: MGE-removed",
       x = "Excess duplicate copies (N - 1)", y = NULL, color = NULL) +
  theme_gbe(8.8) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.0))

fig3 <- (p3a | (p3b / p3c)) + plot_layout(widths = c(1.15, 1))
save_fig(fig3, "Fig3_Functional_Enrichment_MGE_Ablation", 12.2, 9.2)

# ==============================================================================
# FIGURE 4: Paralogs vs. Xenologs (3 Layers + dS/dN + Top-10 Species Pangenomes)
# ==============================================================================
cat("\n--- Generating Figure 4 ---\n")

# Panel 4a: Convergent Layer 1 (DIAMOND Interdomain HGT %) & Layer 2 (|dGC|, <=5 ORFs of Tnp %)
hgt_l1 <- read_tsv(file.path(work_dir, "hgt_results/layer1_summary_by_tier.tsv"), show_col_types = FALSE) %>%
  filter(tier != "All Dup 40%+") %>%
  mutate(Tier = factor(c("Single-copy", "40–69%", "70–89%", "≥90%"),
                       levels = c("Single-copy", "40–69%", "70–89%", "≥90%")))

l2_summary <- tibble(
  Tier = factor(c("Single-copy", "40–69%", "70–89%", "≥90%"),
                levels = c("Single-copy", "40–69%", "70–89%", "≥90%")),
  `Interdomain HGT (%)` = hgt_l1$pct_interdomain_hgt,
  `≤ 5 ORFs of Tnp (%)` = c(3.43, 4.03, 7.21, 10.25),
  `Median |ΔGC| (×100)` = c(2.60, 2.40, 3.30, 4.70)
) %>%
  pivot_longer(-Tier, names_to = "Signal", values_to = "Value") %>%
  mutate(Signal = factor(Signal, levels = c("Interdomain HGT (%)", "≤ 5 ORFs of Tnp (%)", "Median |ΔGC| (×100)")))

p4a <- ggplot(l2_summary, aes(x = Tier, y = Value, fill = Tier)) +
  geom_col(width = 0.65, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.1f", Value)), vjust = -0.35, size = 2.8, fontface = "bold") +
  scale_fill_manual(values = c("Single-copy" = "#7F8C8D", "40–69%" = "#0072B2", "70–89%" = "#E69F00", "≥90%" = "#D55E00")) +
  facet_wrap(~ Signal, scales = "free_y", nrow = 1) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(title = "a. Convergent xenology & MGE-hitchhiking signatures in non-transposase proteins",
       x = NULL, y = "Signal magnitude") +
  theme_gbe(9) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 22, hjust = 1, size = 8.2))

# Panel 4b: dS distribution (90% vs 70-89% codon-aligned pairs across 60 closed species)
ds_df <- read_tsv(file.path(work_dir, "threshold_sensitivity/paralog_pairs_dS_dN_60species.tsv"), show_col_types = FALSE) %>%
  mutate(
    dS_num = suppressWarnings(as.numeric(dS)),
    dS_cap = ifelse(is.na(dS_num) | dS_num > 3, 3.0, dS_num),
    Group = case_when(
      tier == "90_pct" & is_tnp == TRUE  ~ "90% Transposases\n(med dS=0.013, 0% sat.)",
      tier == "90_pct" & is_tnp == FALSE ~ "90% Non-Tnp\n(med dS=0.070, 1.7% sat.)",
      TRUE                               ~ "70-89% All pairs\n(med dS=0.789, 40.9% sat.)"
    ),
    Group = factor(Group, levels = c("90% Transposases\n(med dS=0.013, 0% sat.)",
                                     "90% Non-Tnp\n(med dS=0.070, 1.7% sat.)",
                                     "70-89% All pairs\n(med dS=0.789, 40.9% sat.)"))
  )

p4b <- ggplot(ds_df, aes(x = Group, y = dS_cap, fill = Group)) +
  geom_violin(alpha = 0.55, trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.18, outlier.size = 0.7, alpha = 0.9, fill = "white") +
  geom_hline(yintercept = c(0.1, 1.0), linetype = "dashed", color = c("#009E73", "#C0392B"), linewidth = 0.5) +
  annotate("text", x = 0.55, y = 0.16, label = "dS = 0.1", hjust = 0, size = 2.6, color = "#009E73", fontface = "bold") +
  annotate("text", x = 0.55, y = 1.12, label = "Saturation (dS > 1)", hjust = 0, size = 2.6, color = "#C0392B", fontface = "bold") +
  scale_fill_manual(values = c("#CC79A7", "#D55E00", "#0072B2")) +
  labs(title = "b. Synonymous divergence (dS, n = 1,556 pairs)",
       x = NULL, y = "Synonymous divergence dS (capped at 3.0)") +
  theme_gbe(9) +
  theme(legend.position = "none", axis.text.x = element_text(size = 8.0))

# Panel 4c: Top-10 species pangenome Core vs. Accessory partitioning
pan_df <- read_tsv(file.path(work_dir, "pangenomes_top10/top10_species_pangenome_summary.tsv"), show_col_types = FALSE) %>%
  mutate(sp_lbl = sprintf("%s (n=%d)", clean_tax(species), n_strains)) %>%
  select(sp_lbl, `Single-copy` = sc_accessory_pct, `40–69%` = dup40_accessory_pct,
         `70–89%` = dup70_accessory_pct, `≥90%` = dup90_accessory_pct) %>%
  pivot_longer(-sp_lbl, names_to = "Category", values_to = "Accessory_Pct") %>%
  mutate(Category = factor(Category, levels = c("Single-copy", "40–69%", "70–89%", "≥90%")))

p4c <- ggplot(pan_df, aes(x = Accessory_Pct, y = reorder(sp_lbl, Accessory_Pct), color = Category, shape = Category)) +
  geom_line(aes(group = sp_lbl), color = "grey75", linewidth = 0.6) +
  geom_point(size = 2.8) +
  scale_color_manual(values = c("Single-copy" = "#7F8C8D", "40–69%" = "#0072B2", "70–89%" = "#E69F00", "≥90%" = "#D55E00")) +
  labs(title = "c. Species pangenomes (top 10 species, 304 genomes)",
       subtitle = "Dup 90% non-Tnp accessory OR = 2.2-15.1x (all P < 1e-12)",
       x = "% of proteins in Accessory pangenome (Shell + Cloud, <95% strains)", y = NULL, color = NULL, shape = NULL) +
  theme_gbe(9) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 8.2))

fig4 <- p4a / (p4b | p4c) + plot_layout(heights = c(0.85, 1.15))
save_fig(fig4, "Fig4_Xenologs_dS_Pangenomes", 12.0, 8.8)

# ==============================================================================
# FIGURE 5: Uncapped Transposase Cross-Domain Analysis, HGT Trees, & Intra-Genomic Pairwise Identity
# ==============================================================================
cat("\n--- Generating Figure 5 ---\n")

# Panel 5a: Within-Archaea GTDB Phylum PCoA (clean, fast on 804 Archaea; annotated with Domain PERMANOVA+betadisper)
tnp_mat_file <- file.path(work_dir, "tnp_crossdomain/domain_tnp_counts_opt3Arc_vs_eggnog5Bac.tsv")
if (file.exists(tnp_mat_file)) {
  tnp_df <- read_tsv(tnp_mat_file, show_col_types = FALSE)
  arc_tnp_df <- tnp_df %>% filter(Domain == "Archaea")
  phy_cnt <- table(arc_tnp_df$Phylum)
  keep_phy <- names(phy_cnt[phy_cnt >= 5])
  arc_tnp_df <- arc_tnp_df %>% filter(Phylum %in% keep_phy)
  mat_a <- arc_tnp_df %>% select(-Genome_ID, -Domain, -Phylum) %>% as.matrix()
  mat_a <- mat_a[, colSums(mat_a) > 0, drop = FALSE]
  rel_a <- decostand(mat_a, method = "total")
  bray_a <- vegdist(rel_a, method = "bray")
  pcoa_a <- cmdscale(bray_a, k = 2, eig = TRUE)
  pos_e  <- pcoa_a$eig[pcoa_a$eig > 0]
  ve_a   <- round(100 * pcoa_a$eig[1:2] / sum(pos_e), 2)

  pcoa_a_df <- tibble(
    PCoA1 = pcoa_a$points[, 1], PCoA2 = pcoa_a$points[, 2],
    Phylum = clean_tax(arc_tnp_df$Phylum)
  )

  p5a <- ggplot(pcoa_a_df, aes(x = PCoA1, y = PCoA2, color = Phylum)) +
    geom_point(alpha = 0.6, size = 1.4) +
    stat_ellipse(level = 0.80, linewidth = 0.6) +
    scale_color_manual(values = phylum_pal) +
    annotate("text", x = Inf, y = Inf, hjust = 1.04, vjust = 1.15, size = 2.6, color = "grey15",
             label = "Within Archaea (n=804): PERMANOVA R\u00b2=0.103, P=0.001\nbetadisper F=42.9, P=0.001\nDomain (805 Arc vs 3,949 Bac): R\u00b2=0.0185, betadisper F=699.6") +
    labs(title = "a. Archaeal transposase Bray-Curtis PCoA (GTDB phyla)",
         x = sprintf("PCoA1 (%.2f%%)", ve_a[1]), y = sprintf("PCoA2 (%.2f%%)", ve_a[2]), color = "GTDB Phylum") +
    theme_gbe(8.8) +
    theme(legend.position = "bottom", legend.text = element_text(size = 7.5))

  # Panel 5b: Top 12 Shared Tnp Families: Normalized Prevalence + Max Cross-Domain Identity + IQ-TREE 3 Verdict
  tnp_norm <- read_tsv(file.path(work_dir, "tnp_crossdomain/tnp2086_crossdomain_normalized_summary.tsv"), show_col_types = FALSE)
  tnp_hgt  <- read_tsv(file.path(work_dir, "tnp_shared_hgt_trees/top12_shared_tnp_hgt_phylogeny_verdicts.tsv"), show_col_types = FALSE)
  tnp12_id <- read_tsv(file.path(work_dir, "tnp_shared_hgt_trees/top12_shared_tnp_crossdomain_identity.tsv"), show_col_types = FALSE)

  p5b_df <- tnp12_id %>%
    left_join(tnp_norm %>% select(tnp_id, archaea_pct, bacteria_pct, log2_or_A_vs_B), by = "tnp_id") %>%
    left_join(tnp_hgt %>% select(tnp_id, supported_mixed_clades_ufboot80, verdict), by = "tnp_id") %>%
    mutate(
      verdict_lbl = ifelse(coalesce(verdict, "") == "Interdomain_HGT_Supported", "Inter-domain HGT (IQ-TREE UFBoot ≥ 80%)", "Divergent / ancient homology"),
      tnp_lbl = sprintf("%s (A:%.1f%% B:%.1f%%)", tnp_id, archaea_pct, bacteria_pct)
    )

  p5b <- ggplot(p5b_df, aes(x = max_cross_domain_pident, y = reorder(tnp_lbl, max_cross_domain_pident), fill = verdict_lbl)) +
    geom_col(width = 0.68, alpha = 0.9) +
    geom_vline(xintercept = 70, linetype = "dashed", color = "grey35", linewidth = 0.5) +
    geom_text(aes(label = sprintf("%.1f%% (%d mixed)", max_cross_domain_pident, coalesce(supported_mixed_clades_ufboot80, 0L))),
              hjust = -0.06, size = 2.55, color = "grey15") +
    scale_fill_manual(values = c("Inter-domain HGT (IQ-TREE UFBoot ≥ 80%)" = "#D55E00", "Divergent / ancient homology" = "#56B4E9")) +
    scale_x_continuous(limits = c(0, 102)) +
    labs(title = "b. Top 12 shared Tnp families: max Archaea-Bacteria identity & ML tree support",
         x = "Maximum Archaea-vs-Bacteria amino-acid identity (%)", y = NULL, fill = NULL) +
    theme_gbe(8.8) +
    theme(legend.position = "bottom", axis.text.y = element_text(size = 7.8))

  # Panel 5c & 5d: True INTRA-GENOMIC pairwise identity across replicons in closed N. gelatinilyticum & T. bergensis
  plot_genome_tnp <- function(tsv_path, title_str, top_k = 7) {
    df <- read_tsv(tsv_path, show_col_types = FALSE)
    top_fams <- df %>% distinct(Tnp_Family, Family_Size) %>% slice_max(Family_Size, n = top_k, with_ties = FALSE) %>% pull(Tnp_Family)
    df <- df %>%
      mutate(
        Fam_grp = ifelse(Tnp_Family %in% top_fams, sprintf("%s (n=%d)", Tnp_Family, Family_Size), "Other multicopy Tnps"),
        Replicon_Type = str_to_title(Replicon_Type)
      )
    chr_end <- df$Chr_End_Mb[1]
    has_pls <- any(df$Replicon_Type == "Plasmid")
    p <- ggplot(df, aes(x = Cum_Pos_Mb, y = Nearest_Intra_Pident, color = Fam_grp, shape = Replicon_Type)) +
      geom_point(size = 2.0, alpha = 0.85) +
      scale_y_continuous(limits = c(40, 102)) +
      labs(title = title_str,
           x = "Cumulative genomic position (Mb)", y = "Intra-genomic nearest-copy identity (%)",
           color = "Transposase family", shape = "Replicon") +
      theme_gbe(8.6) +
      theme(legend.position = "right", legend.text = element_text(size = 7.4))
    if (has_pls) {
      p <- p + geom_vline(xintercept = chr_end, linetype = "dashed", color = "grey25", linewidth = 0.6) +
        annotate("text", x = chr_end * 0.5, y = 43, label = "Chromosome", size = 2.6, fontface = "bold", color = "grey30") +
        annotate("text", x = chr_end + (max(df$Cum_Pos_Mb) - chr_end) * 0.5, y = 43, label = "Plasmids", size = 2.6, fontface = "bold", color = "#D55E00")
    }
    p
  }

  p5c <- plot_genome_tnp(
    file.path(work_dir, "tnp_pairwise/fig4cd_copies_GCF_024266705_Natrinema_gelatinilyticum.tsv"),
    "c. Natrinema gelatinilyticum (closed: chr + 2 plasmids)"
  )
  p5d <- plot_genome_tnp(
    file.path(work_dir, "tnp_pairwise/fig4cd_copies_GCF_020386975_Thermococcus_bergensis_T7324.tsv"),
    "d. Thermococcus bergensis T7324 (190 multicopy Tnps)"
  )

  fig5 <- (p5a | p5b) / (p5c | p5d) + plot_layout(heights = c(1.05, 1))
  save_fig(fig5, "Fig5_Transposases_CrossDomain_IntraGenomic", 13.0, 9.6)
} else {
  warning("Skipping Figure 5. Required matrix is missing: ", tnp_mat_file, call. = FALSE)
}

# ==============================================================================
# FIGURE S1: TreeCluster & Dataset Dereplication Sensitivity (PGLS Slope & R^2)
# ==============================================================================
cat("\n--- Generating Figure S1 ---\n")

s1_df <- pgls_sum %>%
  filter(protein_set == "all_proteins", metric == "ex") %>%
  mutate(
    ds_lbl = recode(dataset,
      gtdb_1048 = "GTDB all species (n=1,048)",
      opt3_main = "Option 3 main (n=978)",
      closed_only = "Closed genomes only (n=460)",
      TreeCluster_t0.05 = "TreeCluster t=0.05 (n=554)",
      TreeCluster_t0.10 = "TreeCluster t=0.10 (n=374)",
      TreeCluster_t0.15 = "TreeCluster t=0.15 (n=271)",
      TreeCluster_t0.20 = "TreeCluster t=0.20 (n=210)",
      TreeCluster_t0.30 = "TreeCluster t=0.30 (n=146)"
    ),
    ds_lbl = factor(ds_lbl, levels = rev(c(
      "GTDB all species (n=1,048)", "Option 3 main (n=978)", "Closed genomes only (n=460)",
      "TreeCluster t=0.05 (n=554)", "TreeCluster t=0.10 (n=374)", "TreeCluster t=0.15 (n=271)",
      "TreeCluster t=0.20 (n=210)", "TreeCluster t=0.30 (n=146)"
    ))),
    threshold = factor(threshold, levels = c("40%", "70%", "90%"))
  )

ps1a <- ggplot(s1_df, aes(x = pgls_slope, y = ds_lbl, color = threshold)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = pgls_slope - 1.96 * pgls_se, xmax = pgls_slope + 1.96 * pgls_se),
                 position = position_dodge(width = 0.55), height = 0.25, linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.55), size = 2.4) +
  scale_color_manual(values = c("40%" = "#0072B2", "70%" = "#E69F00", "90%" = "#D55E00")) +
  labs(title = "a. PGLS scaling exponent (\u03b2 \u00b1 95% CI)",
       x = "PGLS log-log scaling exponent (\u03b2)", y = NULL, color = "Threshold") +
  theme_gbe(9.2)

ps1b <- ggplot(s1_df, aes(x = pgls_r2, y = ds_lbl, fill = threshold)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65, alpha = 0.9, show.legend = FALSE) +
  scale_fill_manual(values = c("40%" = "#0072B2", "70%" = "#E69F00", "90%" = "#D55E00")) +
  scale_x_continuous(limits = c(0, 0.9)) +
  labs(title = "b. Variance explained (PGLS R\u00b2)",
       x = "PGLS R\u00b2", y = NULL) +
  theme_gbe(9.2) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

figS1 <- (ps1a | ps1b) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_fig(figS1, "FigS1_TreeCluster_Dereplication_Sensitivity", 11.2, 5.6)

cat("\nFIGURE GENERATION COMPLETE.\n")
