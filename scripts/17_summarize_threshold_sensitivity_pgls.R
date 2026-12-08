#!/usr/bin/env Rscript
# ==============================================================================
# 17_summarize_threshold_sensitivity_pgls.R — Consolidación y PGLS del barrido
# de umbrales de identidad (30%–95%)
# ==============================================================================
# Clase / Ruta A (Control de sensibilidad al umbral de clustering):
#   El script `16_run_threshold_sensitivity_and_ds.py --mode sensitivity` genera
#   uno o varios lotes `sens_chunk_*.tsv` con los conteos de duplicación (N y
#   N-1) por genoma en los 8 umbrales de identidad de MMseqs2 (30%, 40%, 50%,
#   60%, 70%, 80%, 90% y 95%). Este script reconstruye la tabla consolidada
#   `sensitivity_200sp_30_95_all.tsv` y ajusta un modelo PGLS con Pagel's lambda
#   (`log10(ex_Nm1 + 1) ~ log10(total_proteome)`) sobre el árbol GTDB podado
#   (`ar53_pruned_opt3.nwk`) en cada umbral para producir el resumen publicado
#   `sensitivity_30_95_pgls_summary.tsv` (Tabla S3 y Fig. 1d).
#
# Archivos de entrada (Inputs en `<work_dir>`):
#   - `<work_dir>/threshold_sensitivity/sens_chunk_*.tsv`
#   - `<work_dir>/ar53_pruned_opt3.nwk` (o ruta pasada como 2.º argumento)
#
# Archivos de salida (Outputs en `<work_dir>/threshold_sensitivity/`):
#   - `sensitivity_200sp_30_95_all.tsv`: lotes concatenados por genoma y umbral.
#   - `sensitivity_30_95_pgls_summary.tsv`: medianas (% N-1, % N), % ceros,
#     pendiente PGLS, valor P, R^2 y lambda de Pagel por umbral.
#
# Uso:
#   Rscript scripts/17_summarize_threshold_sensitivity_pgls.R [work_dir] [tree_nwk]
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(phylolm)
})

args <- commandArgs(trailingOnly = TRUE)
work_dir <- if (length(args) >= 1) args[1] else Sys.getenv("WORK_DIR", unset = "results")
tree_path <- if (length(args) >= 2) args[2] else file.path(work_dir, "ar53_pruned_opt3.nwk")

ts_dir <- file.path(work_dir, "threshold_sensitivity")
chunk_files <- sort(list.files(ts_dir, pattern = "^sens_chunk_.*\\.tsv$", full.names = TRUE))
if (length(chunk_files) == 0) {
  stop("No sensitivity chunk files (sens_chunk_*.tsv) found in: ", ts_dir, call. = FALSE)
}
if (!file.exists(tree_path)) {
  stop("GTDB pruned phylogeny not found: ", tree_path, call. = FALSE)
}

# ------------------------------------------------------------------------------
# PASO 1: Consolidar todos los lotes `sens_chunk_*.tsv`
# ------------------------------------------------------------------------------
df <- bind_rows(lapply(chunk_files, read_tsv, show_col_types = FALSE))
if (nrow(df) == 0) {
  stop("Sensitivity chunk files contain zero rows in: ", ts_dir, call. = FALSE)
}

all_out <- file.path(ts_dir, "sensitivity_200sp_30_95_all.tsv")
write_tsv(df, all_out)
cat(sprintf("[1] Consolidated %d chunk(s) -> %s (%d rows, %d genomes)\n",
            length(chunk_files), all_out, nrow(df), n_distinct(df$GCF_ID)))

# ------------------------------------------------------------------------------
# PASO 2: Ajustar PGLS (Pagel's lambda, fallback BM) en cada umbral 30%–95%
# ------------------------------------------------------------------------------
tr <- read.tree(tree_path)
tr$root.edge <- NULL

res <- bind_rows(lapply(sort(unique(df$threshold)), function(th) {
  d <- df %>% filter(threshold == th) %>% as.data.frame()
  common <- intersect(d$GCF_ID, tr$tip.label)
  if (length(common) < 4) {
    stop("Fewer than 4 genomes overlap the phylogeny at threshold ", th, call. = FALSE)
  }
  t_sub <- keep.tip(tr, common)
  t_sub$root.edge <- NULL
  if (any(t_sub$edge.length <= 0)) {
    t_sub$edge.length[t_sub$edge.length <= 0] <- 1e-6
  }
  rownames(d) <- d$GCF_ID
  d <- d[t_sub$tip.label, ]
  d$log_y <- log10(d$ex_Nm1 + 1)
  d$log_x <- log10(d$total_proteome)

  fit <- tryCatch(
    phylolm(log_y ~ log_x, data = d, phy = t_sub, model = "lambda"),
    error = function(e) phylolm(log_y ~ log_x, data = d, phy = t_sub, model = "BM")
  )
  sm <- summary(fit)$coefficients
  tibble(
    threshold_pct = th,
    n             = nrow(d),
    med_pct_Nm1   = round(median(d$pct_Nm1), 2),
    med_pct_N     = round(median(d$pct_N), 2),
    pct_zeros     = round(100 * mean(d$ex_Nm1 == 0), 1),
    pgls_slope    = round(sm[2, 1], 3),
    pgls_p        = sm[2, 4],
    pgls_r2       = round(fit$r.squared, 4),
    pagel_lambda  = round(if (!is.null(fit$optpar)) fit$optpar else 1.0, 3)
  )
}))

sum_out <- file.path(ts_dir, "sensitivity_30_95_pgls_summary.tsv")
write_tsv(res, sum_out)
cat(sprintf("[2] Saved PGLS threshold sensitivity summary -> %s\n", sum_out))
print(res, width = Inf)
