#!/usr/bin/env Rscript
# =============================================================================
# Figure 2A — Phase space diagram
# Mean (μ) vs SD (σ) of PSI for FOXA1-regulated exon trajectories
# Across 384 primary PC tumors (Kahles et al. 2018)
#
# Points: green = FOXA1 highly expressing, gray = remaining tumors
# Arrows: Δμ (mean change) and Δσ (SD change) between the two groups
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
  library(ggplot2); library(ggforce)
})
source("scripts/utils.R")

# ---------------------------------------------------------------------------
# 1. Load PSI matrix (primary PC cassette exons, PanCanAtlas)
# ---------------------------------------------------------------------------
message("Loading PSI matrix...")
psi_mat <- read_tsv(
  "data/processed/splicing/primary_PC/PRAD_CE_PSI_matrix.tsv.gz",
  show_col_types = FALSE) %>%
  column_to_rownames("event_id") %>%
  as.matrix()

# Load TCGA clinical + FOXA1 expression
tcga_tpm <- read_csv("data/raw/rnaseq/TCGA_PRAD/TCGA_PRAD_TPM.csv",
                     show_col_types = FALSE) %>%
  column_to_rownames(colnames(.)[1])

# Align samples
common_samples <- intersect(colnames(psi_mat), colnames(tcga_tpm))
psi_mat   <- psi_mat[, common_samples]
foxa1_tpm <- as.numeric(tcga_tpm["FOXA1", common_samples])

message("PSI matrix: ", nrow(psi_mat), " events x ", ncol(psi_mat), " samples")

# ---------------------------------------------------------------------------
# 2. Stratify by FOXA1 expression (≥75th percentile = high)
# ---------------------------------------------------------------------------
foxa1_thresh  <- quantile(foxa1_tpm, 0.75, na.rm = TRUE)
high_idx      <- which(foxa1_tpm >= foxa1_thresh)
low_idx       <- which(foxa1_tpm <  foxa1_thresh)

# Compute per-exon μ and σ in each group
mu_high <- rowMeans(psi_mat[, high_idx], na.rm = TRUE)
mu_low  <- rowMeans(psi_mat[, low_idx],  na.rm = TRUE)
sd_high <- apply(psi_mat[, high_idx], 1, sd, na.rm = TRUE)
sd_low  <- apply(psi_mat[, low_idx],  1, sd, na.rm = TRUE)

exon_stats <- data.frame(
  event_id = rownames(psi_mat),
  mu_primary    = rowMeans(psi_mat, na.rm = TRUE),
  sd_primary    = apply(psi_mat, 1, sd, na.rm = TRUE),
  mu_high = mu_high, mu_low = mu_low,
  sd_high = sd_high, sd_low = sd_low,
  delta_mu = mu_high - mu_low,   # Δμ(Ψ)
  delta_sd = sd_high - sd_low    # Δσ(Ψ)
)

write_tsv(exon_stats, "data/processed/figure2/2A_exon_phase_stats.tsv")

# ---------------------------------------------------------------------------
# 3. Load FOXA1-regulated exons (7,121 significant exons from bootstrap)
# These were identified by paper's bootstrap analysis — load from Mendeley
# ---------------------------------------------------------------------------
foxa1_reg_exons <- read_lines(
  "data/raw/mendeley/FOXA1_regulated_exons_primary_PC.txt")
foxa1_unreg_exons <- setdiff(rownames(psi_mat), foxa1_reg_exons)

exon_stats$foxa1_regulated <- exon_stats$event_id %in% foxa1_reg_exons
exon_stats$delta_direction  <- case_when(
  exon_stats$delta_mu > 0 ~ "Positive",
  exon_stats$delta_mu < 0 ~ "Negative",
  TRUE                    ~ "Neutral"
)

# ---------------------------------------------------------------------------
# 4. Phase space diagram (Figure 2A schematic)
# X-axis: μ(Ψ)_primary PC (0 to 1)
# Y-axis: σ(Ψ)_primary PC (0 to 0.5)
# Regions: Exclusion (0-0.15), Mixed (0.15-0.85), Inclusion (0.85-1)
# Points: FOXA1 high (green filled) vs remaining (gray open)
# ---------------------------------------------------------------------------
dir.create("data/processed/figure2", showWarnings = FALSE, recursive = TRUE)

# Representative exons for arrow plotting (subsample)
set.seed(42)
reg_sample <- exon_stats %>%
  filter(foxa1_regulated) %>%
  sample_n(min(500, sum(exon_stats$foxa1_regulated)))

# Phase space background regions
p2a <- ggplot() +
  # Shaded regions: exclusion / mixed / inclusion
  annotate("rect", xmin = 0,    xmax = 0.15, ymin = 0, ymax = 0.5,
           fill = "#DEEBF7", alpha = 0.3) +
  annotate("rect", xmin = 0.15, xmax = 0.85, ymin = 0, ymax = 0.5,
           fill = "#FFF5EB", alpha = 0.2) +
  annotate("rect", xmin = 0.85, xmax = 1,    ymin = 0, ymax = 0.5,
           fill = "#E5F5E0", alpha = 0.3) +
  # Dashed boundary lines
  geom_vline(xintercept = c(0.15, 0.85), linetype = "dashed",
             color = "gray60", linewidth = 0.4) +
  # Remaining exons (gray)
  geom_point(data = exon_stats %>% filter(!foxa1_regulated) %>% sample_n(1000),
             aes(x = mu_primary, y = sd_primary),
             color = "gray70", alpha = 0.3, size = 0.5, shape = 16) +
  # FOXA1-regulated exons (green) — show arrows for Δ
  geom_segment(data = reg_sample,
               aes(x = mu_low, y = sd_low,
                   xend = mu_high, yend = sd_high,
                   color = delta_direction),
               arrow = arrow(length = unit(0.08, "cm"), type = "closed"),
               alpha = 0.4, linewidth = 0.3) +
  scale_color_manual(
    values = c(Positive = "#D6604D", Negative = "#4393C3"),
    name = "Δμ(Ψ)",
    labels = c(Positive = ">0 (inclusion)", Negative = "<0 (exclusion)")) +
  # Labels
  annotate("text", x = 0.075, y = 0.49, label = "Exclusion\nisoform",
           size = 2.5, color = "gray40") +
  annotate("text", x = 0.50,  y = 0.49, label = "Mixed\nisoforms",
           size = 2.5, color = "gray40") +
  annotate("text", x = 0.925, y = 0.49, label = "Dominant\nisoform",
           size = 2.5, color = "gray40") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.15, 0.85, 1),
                     labels = c("0", "0.15", "0.85", "1")) +
  scale_y_continuous(limits = c(0, 0.5)) +
  labs(x = expression(mu(Psi)*"_primary PC"),
       y = expression(sigma(Psi)*"_primary PC"),
       title = "Figure 2A: Phase space of AS exon trajectories") +
  theme_cell_reports() +
  theme(legend.position = "top")

save_figure(p2a, "figure2/2A_phase_space", width = 4, height = 3.5)
message("Figure 2A saved.")
