#!/usr/bin/env Rscript
# ==============================================================================
# 02_phylo_stats_and_outliers.R
# Phylogenetically informed scaling models (PGLS, NB-GLMM), BH-FDR outlier
# detection, TreeCluster sensitivity, multimodality tests, Persistence Index
# bootstrap CIs, replicon stratification, and transposase ablation test.
#
# Usage:
#   Rscript 02_phylo_stats_and_outliers.R <work_dir> <treecluster_dir> <out_dir>
# ==============================================================================

suppressPackageStartupMessages({
  library(MASS)
  library(tidyverse)
  library(ape)
  library(phylolm)
  library(glmmTMB)
  library(DHARMa)
  library(diptest)
  library(mclust)
})
select <- dplyr::select

args <- commandArgs(trailingOnly = TRUE)
work_dir <- if (length(args) >= 1) args[1] else "work"
tc_dir   <- if (length(args) >= 2) args[2] else work_dir
out_dir  <- if (length(args) >= 3) args[3] else file.path(work_dir, "stats_results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(42)

# 1. Load master metrics table
master <- read_tsv(file.path(work_dir, "master_archaea_metrics.tsv"), show_col_types = FALSE) %>%
  mutate(
    in_gtdb_1048   = as.logical(in_gtdb_1048),
    in_opt3_main   = as.logical(in_opt3_main),
    in_closed_only = as.logical(in_closed_only),
    has_plasmid    = as.logical(has_plasmid)
  )

cat("Loaded master table:", nrow(master), "genomes\n")

# Helper: summary table across datasets (Table 1 & 2 equivalent)
summarize_dataset <- function(df, label) {
  bind_rows(lapply(c("40", "70", "90"), function(th) {
    mc_col  <- paste0("mc", th)
    ex_col  <- paste0("ex", th)
    pmc_col <- paste0("pct_mc", th)
    pex_col <- paste0("pct_ex", th)
    tnp_col <- paste0("tnp_frac_mc", th)
    tibble(
      dataset = label,
      n_genomes = nrow(df),
      threshold = paste0(th, "%"),
      med_pct_N = round(median(df[[pmc_col]], na.rm = TRUE), 2),
      q1_pct_N  = round(quantile(df[[pmc_col]], 0.25, na.rm = TRUE), 2),
      q3_pct_N  = round(quantile(df[[pmc_col]], 0.75, na.rm = TRUE), 2),
      max_pct_N = round(max(df[[pmc_col]], na.rm = TRUE), 2),
      med_pct_Nm1 = round(median(df[[pex_col]], na.rm = TRUE), 2),
      q1_pct_Nm1  = round(quantile(df[[pex_col]], 0.25, na.rm = TRUE), 2),
      q3_pct_Nm1  = round(quantile(df[[pex_col]], 0.75, na.rm = TRUE), 2),
      max_pct_Nm1 = round(max(df[[pex_col]], na.rm = TRUE), 2),
      zeros = sum(df[[mc_col]] == 0, na.rm = TRUE),
      pct_zeros = round(100 * mean(df[[mc_col]] == 0, na.rm = TRUE), 2),
      le10_N = sum(df[[mc_col]] <= 10, na.rm = TRUE),
      pct_le10_N = round(100 * mean(df[[mc_col]] <= 10, na.rm = TRUE), 1),
      mean_N = round(mean(df[[mc_col]], na.rm = TRUE), 1),
      max_N  = max(df[[mc_col]], na.rm = TRUE),
      med_tnp_frac_of_dups = round(median(df[[tnp_col]][df[[mc_col]] > 0], na.rm = TRUE), 2)
    )
  }))
}

summary_tables <- bind_rows(
  summarize_dataset(master, "all_1829"),
  summarize_dataset(filter(master, in_gtdb_1048), "gtdb_1048"),
  summarize_dataset(filter(master, in_opt3_main), "opt3_main"),
  summarize_dataset(filter(master, in_closed_only), "closed_only")
)
write_tsv(summary_tables, file.path(out_dir, "table1_2_summary_by_dataset.tsv"))
cat("\n=== SUMMARY TABLE (N in multicopy clusters & N-1 excess) ===\n")
print(summary_tables %>% select(dataset, n_genomes, threshold, med_pct_N, max_pct_N, med_pct_Nm1, zeros, pct_le10_N, med_tnp_frac_of_dups), n = 20)

# 2. Multimodality tests on proteome size (Fig. 1a - R2 Minor 4 & )
run_multimodality <- function(vec, label) {
  dip <- dip.test(vec)
  mc  <- Mclust(vec, G = 1:5, verbose = FALSE)
  bic_1 <- mc$BIC[1, "V"]
  if (is.na(bic_1)) bic_1 <- mc$BIC[1, "E"]
  tibble(
    subset = label,
    n = length(vec),
    median_prot = round(median(vec), 1),
    dip_D = round(unname(dip$statistic), 5),
    dip_p = dip$p.value,
    mclust_best_G = mc$G,
    mclust_model = mc$modelName,
    mclust_means = paste(round(sort(mc$parameters$mean), 0), collapse = "; ")
  )
}

opt3 <- filter(master, in_opt3_main)
closed <- filter(master, in_closed_only)
gtdb1048 <- filter(master, in_gtdb_1048)

multimod_res <- bind_rows(
  run_multimodality(master$total_proteome, "all_1829"),
  run_multimodality(gtdb1048$total_proteome, "gtdb_1048"),
  run_multimodality(opt3$total_proteome, "opt3_main"),
  run_multimodality(closed$total_proteome, "closed_only"),
  run_multimodality(filter(opt3, class != "c__Halobacteria")$total_proteome, "opt3_no_Halobacteria"),
  run_multimodality(filter(opt3, class == "c__Halobacteria")$total_proteome, "opt3_Halobacteria_only")
)
write_tsv(multimod_res, file.path(out_dir, "multimodality_tests.tsv"))
cat("\n=== MULTIMODALITY TESTS (Hartigans' dip + Mclust) ===\n")
print(multimod_res, width = Inf)

# 3. Phylogenetically informed PGLS (phylolm lambda) across datasets & TreeCluster thresholds
fit_pgls_block <- function(df, tree, dataset_label, y_prefix = "mc", x_col = "total_proteome", model_tag = "all_proteins") {
  common <- intersect(df$GCF_ID, tree$tip.label)
  tr <- keep.tip(tree, common)
  tr$root.edge <- NULL
  # Ensure non-zero branch lengths if any exact zero terminal branches
  if (any(tr$edge.length <= 0)) {
    tr$edge.length[tr$edge.length <= 0] <- 1e-6
  }
  d <- df %>% filter(GCF_ID %in% common) %>% as.data.frame()
  rownames(d) <- d$GCF_ID
  d <- d[tr$tip.label, ]

  res_list <- list()
  resid_list <- list()
  for (th in c("40", "70", "90")) {
    y_col <- paste0(y_prefix, th)
    d$log_y <- log10(d[[y_col]] + 1)
    d$log_x <- log10(d[[x_col]])
    # Fit Pagel's lambda PGLS
    fit <- tryCatch(
      phylolm(log_y ~ log_x, data = d, phy = tr, model = "lambda"),
      error = function(e) phylolm(log_y ~ log_x, data = d, phy = tr, model = "BM")
    )
    sm <- summary(fit)
    coef_tbl <- sm$coefficients
    # Also OLS on same log-log data for direct comparison
    fit_ols <- lm(log_y ~ log_x, data = d)
    ols_r2 <- summary(fit_ols)$r.squared
    ols_slope <- coef(fit_ols)[2]

    # Phylogenetically whitened standardized residuals via Cholesky of lambda-scaled VCV
    lam <- if (!is.null(fit$optpar)) fit$optpar else 1.0
    V <- vcv(tr)
    # Apply Pagel's lambda scaling to off-diagonals
    V_lam <- V * lam
    diag(V_lam) <- diag(V)
    L <- chol(V_lam) # upper triangular: t(L) %*% L = V_lam
    raw_res <- residuals(fit)
    # Whitened residuals: t(L)^-1 %*% raw_res
    w_res <- as.numeric(backsolve(L, raw_res, transpose = TRUE))
    # Standardize whitened residuals using robust MAD or SD
    z_phylo <- as.numeric(scale(w_res))
    p_upper <- pnorm(z_phylo, lower.tail = FALSE)
    fdr_upper <- p.adjust(p_upper, method = "BH")

    res_list[[th]] <- tibble(
      dataset = dataset_label,
      protein_set = model_tag,
      metric = y_prefix,
      threshold = paste0(th, "%"),
      n = nrow(d),
      pgls_intercept = round(coef_tbl[1, 1], 4),
      pgls_slope = round(coef_tbl[2, 1], 4),
      pgls_se = round(coef_tbl[2, 2], 4),
      pgls_t = round(coef_tbl[2, 3], 2),
      pgls_p = coef_tbl[2, 4],
      pgls_r2 = round(fit$r.squared, 4),
      pgls_adj_r2 = round(fit$adj.r.squared, 4),
      pagel_lambda = round(lam, 4),
      ols_loglog_slope = round(unname(ols_slope), 4),
      ols_loglog_r2 = round(ols_r2, 4),
      n_pgls_fdr05_outliers = sum(fdr_upper < 0.05),
      n_pgls_z2_outliers = sum(z_phylo > 2.0)
    )
    resid_list[[th]] <- tibble(
      GCF_ID = rownames(d),
      dataset = dataset_label,
      protein_set = model_tag,
      threshold = paste0(th, "%"),
      y_count = d[[y_col]],
      x_proteome = d[[x_col]],
      pgls_raw_resid = as.numeric(raw_res),
      pgls_z_phylo = z_phylo,
      pgls_p_upper = p_upper,
      pgls_fdr_upper = fdr_upper
    )
  }
  list(summary = bind_rows(res_list), residuals = bind_rows(resid_list))
}

tree_opt3   <- read.tree(file.path(work_dir, "ar53_pruned_opt3.nwk"))
tree_closed <- read.tree(file.path(work_dir, "ar53_pruned_closed.nwk"))
tree_1048   <- read.tree(file.path(work_dir, "ar53_pruned_1048.nwk"))

pgls_opt3_ex     <- fit_pgls_block(opt3, tree_opt3, "opt3_main", "ex", "total_proteome", "all_proteins")
pgls_opt3_ex_nt  <- fit_pgls_block(opt3, tree_opt3, "opt3_main", "non_tnp_ex", "non_tnp_proteome", "no_tnp")
pgls_opt3_mc     <- fit_pgls_block(opt3, tree_opt3, "opt3_main", "mc", "total_proteome", "all_proteins")
pgls_opt3_nontnp <- fit_pgls_block(opt3, tree_opt3, "opt3_main", "non_tnp_mc", "non_tnp_proteome", "no_tnp")
pgls_closed_ex   <- fit_pgls_block(closed, tree_closed, "closed_only", "ex", "total_proteome", "all_proteins")
pgls_closed_nt   <- fit_pgls_block(closed, tree_closed, "closed_only", "non_tnp_ex", "non_tnp_proteome", "no_tnp")
pgls_1048_ex     <- fit_pgls_block(gtdb1048, tree_1048, "gtdb_1048", "ex", "total_proteome", "all_proteins")

# TreeCluster sensitivity on opt3 tree (pick 1 best representative per cluster)
tc_results <- list()
level_rank <- c("Complete Genome" = 3, "Chromosome" = 2, "Scaffold" = 1, "Contig" = 0)
for (t_str in c("0.05", "0.10", "0.15", "0.20", "0.30")) {
  tc_file <- file.path(tc_dir, paste0("treecluster_opt3_max_t", t_str, ".tsv"))
  if (file.exists(tc_file)) {
    tc_df <- read_tsv(tc_file, show_col_types = FALSE)
    colnames(tc_df) <- c("GCF_ID", "ClusterNumber")
    # Singletons have ClusterNumber == -1 -> assign unique cluster IDs
    tc_df <- tc_df %>%
      mutate(cl_id = ifelse(ClusterNumber == -1, paste0("S_", row_number()), paste0("C_", ClusterNumber))) %>%
      inner_join(opt3, by = "GCF_ID") %>%
      mutate(lvl_r = coalesce(level_rank[ncbi_assembly_level], -1),
             qual = coalesce(checkm2_completeness, 0) - 5 * coalesce(checkm2_contamination, 100)) %>%
      group_by(cl_id) %>%
      arrange(desc(lvl_r), desc(is_gtdb_rep == "t"), desc(qual), GCF_ID) %>%
      slice(1) %>%
      ungroup()
    tc_fit <- fit_pgls_block(tc_df, tree_opt3, paste0("TreeCluster_t", t_str), "ex", "total_proteome", "all_proteins")
    tc_results[[t_str]] <- tc_fit$summary
  }
}

pgls_all_summary <- bind_rows(
  pgls_opt3_ex$summary,
  pgls_opt3_ex_nt$summary,
  pgls_opt3_mc$summary,
  pgls_opt3_nontnp$summary,
  pgls_closed_ex$summary,
  pgls_closed_nt$summary,
  pgls_1048_ex$summary,
  bind_rows(tc_results)
)
write_tsv(pgls_all_summary, file.path(out_dir, "pgls_scaling_summary.tsv"))
cat("\n=== PGLS SCALING SUMMARY (log10(dups+1) ~ log10(proteome)) ===\n")
print(pgls_all_summary %>% select(dataset, protein_set, metric, threshold, n, pgls_slope, pgls_p, pgls_r2, pagel_lambda, n_pgls_fdr05_outliers), n = 40)

# 4. Negative Binomial GLMM (glmmTMB) with taxonomic random effects + DHARMa diagnostics + BH-FDR outliers
fit_nb_block <- function(df, dataset_label, y_prefix = "mc", x_col = "total_proteome", model_tag = "all_proteins") {
  nb_summaries <- list()
  nb_outliers  <- list()
  for (th in c("40", "70", "90")) {
    y_col <- paste0(y_prefix, th)
    d <- df %>%
      mutate(y = .data[[y_col]], x = .data[[x_col]], log_x = log(x), class_f = factor(class))

    # Fit NB-GLMM with log(proteome) covariate (allows superlinear/sublinear scaling) and class random intercept
    # Also compare with ZINB at 90%
    m_nb <- glmmTMB(y ~ log_x + (1 | class_f), family = nbinom2, data = d)
    m_zi <- tryCatch(
      glmmTMB(y ~ log_x + (1 | class_f), ziformula = ~1, family = nbinom2, data = d),
      error = function(e) NULL
    )
    aic_nb <- AIC(m_nb)
    aic_zi <- if (!is.null(m_zi)) AIC(m_zi) else NA_real_
    use_zi <- (!is.null(m_zi) && !is.na(aic_zi) && (aic_zi < aic_nb - 2) && th == "90")
    m_best <- if (use_zi) m_zi else m_nb

    # Extract conditional mu & dispersion theta for exact upper-tail NB p-values
    mu_hat <- predict(m_best, type = "response")
    theta  <- sigma(m_best) # for nbinom2 in glmmTMB, sigma() returns the dispersion parameter theta
    # Parametric bootstrap diagnostics (500 simulations) for dispersion, zero-inflation & FPR validation
    n_obs <- nrow(d)
    p_zero_str <- if (use_zi) plogis(fixef(m_best)$zi[1]) else 0
    mu_cond <- if (use_zi) mu_hat / (1 - p_zero_str) else mu_hat
    sim_mat <- replicate(500, {
      y_sim <- rnbinom(n_obs, mu = mu_cond, size = theta)
      if (use_zi) y_sim[runif(n_obs) < p_zero_str] <- 0L
      y_sim
    })
    obs_zeros <- sum(d$y == 0)
    sim_zeros <- colSums(sim_mat == 0)
    zi_p <- mean(abs(sim_zeros - mean(sim_zeros)) >= abs(obs_zeros - mean(sim_zeros)))
    obs_disp <- sum((d$y - mu_hat)^2 / pmax(mu_hat + mu_hat^2 / theta, 1e-6)) / n_obs
    sim_disp <- apply(sim_mat, 2, function(ys) sum((ys - mu_hat)^2 / pmax(mu_hat + mu_hat^2 / theta, 1e-6)) / n_obs)
    disp_p <- mean(abs(sim_disp - mean(sim_disp)) >= abs(obs_disp - mean(sim_disp)))

    # Upper-tail probability P(Y >= y | mu, theta)
    if (use_zi) {
      p_upper <- ifelse(d$y == 0, 1.0, (1 - p_zero_str) * pnbinom(d$y - 1, mu = mu_cond, size = theta, lower.tail = FALSE))
    } else {
      p_upper <- ifelse(d$y == 0, 1.0, pnbinom(d$y - 1, mu = mu_hat, size = theta, lower.tail = FALSE))
    }
    fdr_upper <- p.adjust(p_upper, method = "BH")
    pearson_res <- residuals(m_best, type = "pearson")

    # Validate empirical false-positive outlier rate under null simulation (BH-FDR < 0.05)
    sim_fpr_counts <- apply(sim_mat[, 1:100], 2, function(ys) {
      ps <- if (use_zi) {
        ifelse(ys == 0, 1.0, (1 - p_zero_str) * pnbinom(ys - 1, mu = mu_cond, size = theta, lower.tail = FALSE))
      } else {
        ifelse(ys == 0, 1.0, pnbinom(ys - 1, mu = mu_hat, size = theta, lower.tail = FALSE))
      }
      sum(p.adjust(ps, method = "BH") < 0.05)
    })

    # Also compare to naive OLS rstandard() > 2 on raw counts for audit
    m_ols <- lm(y ~ x, data = d)
    z_ols <- rstandard(m_ols)

    cf <- summary(m_best)$coefficients$cond
    nb_summaries[[th]] <- tibble(
      dataset = dataset_label,
      protein_set = model_tag,
      threshold = paste0(th, "%"),
      n = nrow(d),
      model_used = if (use_zi) "ZINB-GLMM" else "NB-GLMM",
      aic_nb = round(aic_nb, 1),
      aic_zi = round(aic_zi, 1),
      slope_log_prot = round(cf["log_x", "Estimate"], 4),
      se_log_prot = round(cf["log_x", "Std. Error"], 4),
      p_log_prot = cf["log_x", "Pr(>|z|)"],
      theta_disp = round(theta, 3),
      sim_disp_p = round(disp_p, 4),
      sim_zi_p = round(zi_p, 4),
      sim_null_mean_fdr05 = round(mean(sim_fpr_counts), 2),
      n_nb_fdr05_outliers = sum(fdr_upper < 0.05),
      n_nb_fdr01_outliers = sum(fdr_upper < 0.01),
      n_naive_ols_z2 = sum(z_ols > 2.0)
    )
    nb_outliers[[th]] <- tibble(
      GCF_ID = d$GCF_ID,
      species = d$species,
      phylum = d$phylum,
      class = d$class,
      ncbi_assembly_level = d$ncbi_assembly_level,
      dataset = dataset_label,
      protein_set = model_tag,
      threshold = paste0(th, "%"),
      y_count = d$y,
      x_proteome = d$x,
      mu_hat = round(mu_hat, 2),
      fold_over_expected = round(d$y / pmax(mu_hat, 1e-6), 2),
      pearson_res = round(pearson_res, 3),
      nb_p_upper = p_upper,
      nb_fdr_upper = fdr_upper,
      is_nb_outlier_fdr05 = fdr_upper < 0.05,
      naive_ols_z = round(z_ols, 3),
      is_naive_ols_z2 = z_ols > 2.0,
      tnp_total = d$tnp_total,
      tnp_frac_mc = d[[paste0("tnp_frac_mc", th)]]
    )
  }
  list(summary = bind_rows(nb_summaries), details = bind_rows(nb_outliers))
}

# Run NB-GLMM on BOTH excess copies (N-1, matching original Table 1/2) AND total multicopy proteins (N)
nb_opt3_all   <- fit_nb_block(opt3, "opt3_main", "ex", "total_proteome", "all_proteins_Nm1")
nb_opt3_notnp <- fit_nb_block(opt3, "opt3_main", "non_tnp_ex", "non_tnp_proteome", "no_tnp_Nm1")
nb_opt3_mc    <- fit_nb_block(opt3, "opt3_main", "mc", "total_proteome", "all_proteins_N")
nb_closed_all <- fit_nb_block(closed, "closed_only", "ex", "total_proteome", "all_proteins_Nm1")
nb_closed_nt  <- fit_nb_block(closed, "closed_only", "non_tnp_ex", "non_tnp_proteome", "no_tnp_Nm1")

nb_summary_all <- bind_rows(nb_opt3_all$summary, nb_opt3_notnp$summary, nb_opt3_mc$summary, nb_closed_all$summary, nb_closed_nt$summary)
write_tsv(nb_summary_all, file.path(out_dir, "nb_glmm_summary.tsv"))
write_tsv(bind_rows(nb_opt3_all$details, nb_opt3_notnp$details), file.path(out_dir, "opt3_nb_outliers_all_vs_notnp.tsv"))
write_tsv(bind_rows(pgls_opt3_mc$residuals, pgls_opt3_nontnp$residuals), file.path(out_dir, "opt3_pgls_residuals_all_vs_notnp.tsv"))

cat("\n=== NB-GLMM SUMMARY & DHARMa DIAGNOSTICS ===\n")
print(nb_summary_all, width = Inf)

# 5. Direct Test of MGE/Transposase Contribution to Outlier Status
cat("\n=== TRANSPOSASE CONTRIBUTION TO OUTLIER STATUS (opt3_main) ===\n")
ablation_summary <- bind_rows(lapply(c("40%", "70%", "90%"), function(th_lbl) {
  d_all <- nb_opt3_all$details %>% filter(threshold == th_lbl)
  d_nt  <- nb_opt3_notnp$details %>% filter(threshold == th_lbl) %>%
    select(GCF_ID, is_nb_outlier_notnp = is_nb_outlier_fdr05, fold_notnp = fold_over_expected)
  m <- inner_join(d_all, d_nt, by = "GCF_ID")
  out_tnp <- m$tnp_frac_mc[m$is_nb_outlier_fdr05]
  bg_tnp  <- m$tnp_frac_mc[!m$is_nb_outlier_fdr05 & m$y_count > 0]
  wt <- if (length(out_tnp) >= 2 && length(bg_tnp) >= 2) wilcox.test(out_tnp, bg_tnp) else list(p.value = NA)
  n_out_all <- sum(m$is_nb_outlier_fdr05)
  n_retain  <- sum(m$is_nb_outlier_fdr05 & m$is_nb_outlier_notnp)
  n_lost    <- sum(m$is_nb_outlier_fdr05 & !m$is_nb_outlier_notnp)
  n_new     <- sum(!m$is_nb_outlier_fdr05 & m$is_nb_outlier_notnp)
  tibble(
    threshold = th_lbl,
    n_outliers_all = n_out_all,
    med_tnp_pct_outliers = round(median(out_tnp, na.rm = TRUE), 2),
    med_tnp_pct_non_outliers = round(median(bg_tnp, na.rm = TRUE), 2),
    wilcox_p = wt$p.value,
    outliers_lost_after_tnp_removal = n_lost,
    pct_outliers_driven_by_tnp = ifelse(n_out_all > 0, round(100 * n_lost / n_out_all, 1), NA),
    outliers_retained_non_tnp = n_retain,
    new_outliers_after_tnp_removal = n_new
  )
}))
write_tsv(ablation_summary, file.path(out_dir, "mge_ablation_outliers_summary.tsv"))
print(ablation_summary, width = Inf)

# 6. Persistence Index (PI) per GTDB class with 1,000-bootstrap 95% CIs
boot_median_ci <- function(x, B = 1000) {
  x <- x[!is.na(x)]
  if (length(x) < 2) return(c(med = ifelse(length(x) == 1, x, NA), lo = NA, hi = NA))
  meds <- replicate(B, median(sample(x, length(x), replace = TRUE)))
  c(med = median(x), lo = unname(quantile(meds, 0.025)), hi = unname(quantile(meds, 0.975)))
}

pi_by_class <- opt3 %>%
  group_by(phylum, class) %>%
  summarise(
    n_species = n(),
    n_closed = sum(in_closed_only),
    med_proteome = round(median(total_proteome), 0),
    med_pct_mc40 = round(median(pct_mc40), 2),
    med_pct_mc90 = round(median(pct_mc90), 2),
    pi_boot = list(boot_median_ci(pi_mc, 1000)),
    med_tnp_frac90 = round(median(tnp_frac_mc90[mc90 > 0], na.rm = TRUE), 2),
    .groups = "drop"
  ) %>%
  mutate(
    pi_median = round(sapply(pi_boot, `[`, "med"), 2),
    pi_ci_low = round(sapply(pi_boot, `[`, "lo"), 2),
    pi_ci_high = round(sapply(pi_boot, `[`, "hi"), 2),
    reliable_n5 = n_species >= 5
  ) %>%
  select(-pi_boot) %>%
  arrange(desc(n_species))

write_tsv(pi_by_class, file.path(out_dir, "persistence_index_by_gtdb_class.tsv"))
cat("\n=== PERSISTENCE INDEX BY GTDB CLASS (top 15 by n_species) ===\n")
print(head(pi_by_class, 15), width = Inf)

# 7. Chromosome vs. Plasmid stratification (R1 Minor) on closed genomes with plasmids
pls_df <- closed %>%
  filter(has_plasmid == TRUE, chr_proteome > 0, pls_proteome > 0) %>%
  mutate(
    chr_pct_mc40 = 100 * chr_mc_40 / chr_proteome,
    pls_pct_mc40 = 100 * pls_mc_40 / pls_proteome,
    chr_pct_mc90 = 100 * chr_mc_90 / chr_proteome,
    pls_pct_mc90 = 100 * pls_mc_90 / pls_proteome,
    chr_pct_tnp  = 100 * chr_tnp / chr_proteome,
    pls_pct_tnp  = 100 * pls_tnp / pls_proteome
  )

replicon_summary <- tibble(
  metric = c("Multicopy 40% (%)", "Multicopy 90% (%)", "Transposases (%)"),
  n_genomes_with_plasmids = nrow(pls_df),
  chr_median = c(round(median(pls_df$chr_pct_mc40), 2), round(median(pls_df$chr_pct_mc90), 2), round(median(pls_df$chr_pct_tnp), 2)),
  pls_median = c(round(median(pls_df$pls_pct_mc40), 2), round(median(pls_df$pls_pct_mc90), 2), round(median(pls_df$pls_pct_tnp), 2)),
  paired_wilcox_p = c(
    wilcox.test(pls_df$pls_pct_mc40, pls_df$chr_pct_mc40, paired = TRUE)$p.value,
    wilcox.test(pls_df$pls_pct_mc90, pls_df$chr_pct_mc90, paired = TRUE)$p.value,
    wilcox.test(pls_df$pls_pct_tnp,  pls_df$chr_pct_tnp,  paired = TRUE)$p.value
  )
)
write_tsv(replicon_summary, file.path(out_dir, "chromosome_vs_plasmid_summary.tsv"))
cat("\n=== CHROMOSOME VS. PLASMID STRATIFICATION (closed species reps with plasmids) ===\n")
print(replicon_summary, width = Inf)

cat("\nALL ANALYSES COMPLETED SUCCESSFULLY.\n")
