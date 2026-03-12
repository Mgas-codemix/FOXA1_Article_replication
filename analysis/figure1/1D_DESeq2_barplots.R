#!/usr/bin/env Rscript
# =============================================================================
# Figure 1D — Bar plots of fold change for FOXA1-controlled SRGs
# upon FOXA1 depletion in VCaP and PC3 cells
# Color: DESeq2 adjusted p-value (adj p < 10^-20 to 10^-1)
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tibble)
  library(ggplot2); library(scales)
})
source("scripts/utils.R")

# ---------------------------------------------------------------------------
# 1. Load DESeq2 results for VCaP and PC3
# ---------------------------------------------------------------------------
de_cellline <- read_tsv("data/processed/figure1/1C_DE_SRGs_celllines.tsv",
                        show_col_types = FALSE)
foxa1_controlled <- read_lines("data/processed/figure1/FOXA1_controlled_SRGs.txt")

# Load full DESeq2 results (log2FC + padj) for VCaP and PC3
de_full_list <- lapply(c("VCaP", "PC3"), function(cl) {
  f <- sprintf("data/processed/figure1/DESeq2_%s_FOXA1_KD.tsv", cl)
  if (!file.exists(f)) {
    # Recompute from count matrix if not cached
    message("Recomputing DESeq2 for ", cl, "...")
    source("analysis/figure1/1C_DE_SRGs_venn.R", local = TRUE)
  }
  read_tsv(f, show_col_types = FALSE) %>%
    filter(gene %in% foxa1_controlled) %>%
    mutate(cell_line = cl)
})
de_full <- bind_rows(de_full_list)

# ---------------------------------------------------------------------------
# 2. Annotate FOXA1 binding type: Enhancer / Promoter / Both
# ---------------------------------------------------------------------------
enh_srgs  <- read_lines("data/processed/chipseq/beds/FOXA1_SRGs_enhancer_bound.txt")
prom_srgs <- read_lines("data/processed/chipseq/beds/FOXA1_SRGs_promoter_bound.txt")

de_full <- de_full %>%
  mutate(
    binding_type = case_when(
      gene %in% enh_srgs  & gene %in% prom_srgs ~ "Both",
      gene %in% enh_srgs                          ~ "Enhancer",
      gene %in% prom_srgs                         ~ "Promoter",
      TRUE                                         ~ "Unknown"
    )
  )

# ---------------------------------------------------------------------------
# 3. Plot — Figure 1D
# Grouped bar plot: log2FC of FOXA1-controlled SRGs in VCaP (top) and PC3 (bottom)
# Color by adj p-value; hatching for binding type
# ---------------------------------------------------------------------------

# P-value color bins (as in paper: 10^-20, 10^-10, 10^-1)
padj_breaks <- c(0, 1e-20, 1e-10, 1e-1, 1)
padj_labels <- c("<10^-20", "10^-20 to 10^-10",
                 "10^-10 to 10^-1", ">10^-1")
de_full <- de_full %>%
  mutate(
    padj_bin = cut(padj, breaks = padj_breaks,
                   labels = padj_labels,
                   include.lowest = TRUE, right = TRUE)
  )

padj_colors <- c("<10^-20"          = "#67001F",
                 "10^-20 to 10^-10" = "#D6604D",
                 "10^-10 to 10^-1"  = "#F4A582",
                 ">10^-1"           = "#FDDBC7")

# Order genes by mean log2FC across cell lines (descending)
gene_order <- de_full %>%
  group_by(gene) %>%
  summarise(mean_fc = mean(log2FoldChange, na.rm = TRUE)) %>%
  arrange(desc(mean_fc)) %>%
  pull(gene)

de_full$gene <- factor(de_full$gene, levels = gene_order)

# Binding type fill pattern (use alpha: both=1, enhancer=0.8, promoter=0.5)
alpha_map <- c(Both = 1.0, Enhancer = 0.75, Promoter = 0.4, Unknown = 0.3)

p1d <- ggplot(de_full,
              aes(x = gene, y = log2FoldChange,
                  fill = padj_bin,
                  alpha = binding_type)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.2, width = 0.8) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  scale_fill_manual(values = padj_colors,
                    name = "adj p-value",
                    na.value = "gray80") +
  scale_alpha_manual(values = alpha_map,
                     name = "Active FOXA1-bound",
                     labels = c(Enhancer = "Enhancers",
                                Promoter = "Promoters",
                                Both = "Both",
                                Unknown = "Unknown")) +
  facet_wrap(~ cell_line, ncol = 1, scales = "free_y") +
  labs(x = NULL,
       y = expression(log[2]~FC[cumexp]),
       title = "Figure 1D: FOXA1-controlled SRGs upon FOXA1 depletion") +
  theme_cell_reports() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
        legend.text = element_text(size = 7))

save_figure(p1d, "figure1/1D_DESeq2_barplots", width = 8, height = 4)
message("Figure 1D saved.")
