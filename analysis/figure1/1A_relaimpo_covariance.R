#!/usr/bin/env Rscript
# =============================================================================
# Figure 1A — Multivariable covariance analysis
# Relative contributions of FOXA1, AR, ERG, MYC to SRG cumulative expression
# across primary PC, mCRPC, and NEPC transcriptomes
#
# Method: Generalized linear model + relaimpo::calc.relimp (LMG method)
#         with 1,000 bootstrap iterations
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
  library(ggplot2); library(relaimpo); library(caret)
})
source("scripts/utils.R")
cfg <- load_config()

# ---------------------------------------------------------------------------
# 1. Load expression data
# ---------------------------------------------------------------------------
message("Loading expression data...")

# TCGA primary PCs (409 samples, TPM from TCGA Level 3)
tcga_tpm <- read_csv("data/raw/rnaseq/TCGA_PRAD/TCGA_PRAD_TPM.csv",
                     show_col_types = FALSE)
rownames_col <- colnames(tcga_tpm)[1]
tcga_tpm <- column_to_rownames(tcga_tpm, var = rownames_col)

# SU2C mCRPC (118 samples)
su2c_expr <- read_tsv(
  Sys.glob("data/raw/rnaseq/SU2C_mCRPC/*/data_mrna_seq_rpkm.txt")[1],
  show_col_types = FALSE) %>%
  column_to_rownames("Hugo_Symbol")

# NEPC (15 samples, Beltran et al.)
nepc_expr <- read_tsv(
  Sys.glob("data/raw/rnaseq/NEPC/*/data_mrna_seq_rpkm.txt")[1],
  show_col_types = FALSE) %>%
  column_to_rownames("Hugo_Symbol")

# ---------------------------------------------------------------------------
# 2. Load splicing-related genes (SRGs) — 148 genes
# KEGG spliceosome (128) + RNAcompete RBPs (66), deduplicated
# ---------------------------------------------------------------------------
srg_list <- read_lines("data/raw/mendeley/SRG_list_148genes.txt")

# TFs of interest
TFs <- c("FOXA1", "AR", "ERG", "MYC")

# ---------------------------------------------------------------------------
# 3. For each dataset: compute cumulative SRG expression and run relaimpo
# ---------------------------------------------------------------------------
datasets <- list(
  primary_PC = tcga_tpm,
  mCRPC      = su2c_expr,
  NEPC       = nepc_expr
)

results_list <- lapply(names(datasets), function(dset) {
  expr <- datasets[[dset]]
  message("Processing: ", dset)

  # Keep only genes present in dataset
  srg_present <- intersect(srg_list, rownames(expr))
  tf_present  <- intersect(TFs, rownames(expr))
  message("  SRGs found: ", length(srg_present),
          "  TFs found: ", length(tf_present))

  # Transpose: samples x genes (TPM)
  expr_t <- t(expr[c(srg_present, tf_present), , drop = FALSE])
  expr_t <- as.data.frame(expr_t)

  # Convert TPM → scaled TPM (as in paper: scaled estimate starting from 20,531 genes)
  # Paper uses "scaled estimate expression values" from Cereda et al. 2016
  # Approximate: use log1p + rank normalization across samples
  expr_t <- apply(expr_t, 2, function(x) {
    rank(x, na.last = "keep", ties.method = "average") / sum(!is.na(x))
  }) %>% as.data.frame()

  # Cumulative SRG expression: sum of normalized TPM across SRGs
  cum_srg <- rowSums(expr_t[, srg_present], na.rm = TRUE)

  # TF predictors
  tf_mat <- expr_t[, tf_present, drop = FALSE]

  # Normalize predictors: Yeo-Johnson + centering + scaling
  tf_norm <- preprocess_relaimpo(tf_mat)

  # GLM
  df <- data.frame(y = cum_srg, tf_norm)
  frm <- as.formula(paste("y ~", paste(tf_present, collapse = " + ")))
  fit <- glm(frm, data = df, family = gaussian())

  # Relative importance (LMG), bootstrap 1000x
  ri <- calc.relimp(fit, type = "lmg", rela = FALSE,
                    b = 1000, booteval = TRUE)

  # Standardized beta coefficients from GLM
  beta_std <- coef(fit)[-1]

  data.frame(
    dataset  = dset,
    TF       = names(ri@lmg),
    lmg      = ri@lmg,
    lmg_lower = ri@lmg.lower[1, ],
    lmg_upper = ri@lmg.upper[1, ],
    beta_std = beta_std[names(ri@lmg)],
    stringsAsFactors = FALSE
  )
})

results <- bind_rows(results_list)
write_tsv(results, "data/processed/figure1/1A_relaimpo_results.tsv")

# ---------------------------------------------------------------------------
# 4. Plot — Figure 1A
# Bar plots: positive/negative contribution to R² (%)
# Color: standardized beta coefficient
# ---------------------------------------------------------------------------
results$dataset <- factor(results$dataset,
                          levels = c("primary_PC", "mCRPC", "NEPC"))
results$TF      <- factor(results$TF, levels = TFs)

# Assign sign based on beta coefficient
results$contribution_pct <- results$lmg * 100
results$signed_contrib   <- results$contribution_pct * sign(results$beta_std)
results$direction        <- ifelse(results$beta_std >= 0, "Positive", "Negative")

p1a <- ggplot(results, aes(x = TF, y = signed_contrib, fill = beta_std)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3, width = 0.7) +
  geom_errorbar(aes(ymin = -lmg_lower * 100, ymax = lmg_upper * 100),
                width = 0.2, linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#D6604D",
                       midpoint = 0,
                       name = "Standardized β") +
  facet_wrap(~ dataset, scales = "free_x",
             labeller = labeller(dataset = c(
               primary_PC = "primary PC",
               mCRPC      = "mCRPC",
               NEPC       = "NEPC"))) +
  scale_y_continuous(limits = c(-80, 80),
                     labels = abs,
                     breaks = seq(-80, 80, 20)) +
  labs(x = NULL,
       y = "Contribution to R² (%)",
       title = "Figure 1A: TF contribution to SRG expression") +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  annotate("text", x = 0.5, y = 70, label = "Positive", size = 2.5, hjust = 0) +
  annotate("text", x = 0.5, y = -70, label = "Negative", size = 2.5, hjust = 0) +
  theme_cell_reports()

dir.create("data/processed/figure1", showWarnings = FALSE, recursive = TRUE)
save_figure(p1a, "figure1/1A_relaimpo_covariance", width = 6, height = 3.5)
message("Figure 1A saved.")
