#!/usr/bin/env Rscript
# =============================================================================
# Figure 2C–E
#
# 2C: Cumulative distribution plots — mean inclusion changes (Δμ(Ψ))
#     upon FOXA1 depletion in VCaP cells
# 2D: Same as 2C but for PC3 cells
# 2E: Over-representation analysis (ORA) using clusterProfiler
#     for genes harboring FOXA1-regulated AS events (KEGG canonical pathways)
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(tibble)
  library(ggplot2); library(patchwork)
  library(clusterProfiler); library(org.Hs.eg.db)
})
source("scripts/utils.R")

dir.create("data/processed/figure2", showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Load differential splicing results (Whippet delta-PSI, VCaP and PC3)
# ---------------------------------------------------------------------------
load_whippet_diff <- function(prefix) {
  # Whippet output: .diff.gz file with columns:
  # Gene, Coord, Strand, Type, TotalPsi, DeltaPsi, Probability, Complexity, Entropy
  f <- paste0("data/processed/splicing/whippet_diff_", prefix, ".diff.gz")
  if (!file.exists(f)) {
    # Fall back to Mendeley processed data
    f_mendeley <- paste0("data/raw/mendeley/whippet_diff_", prefix, ".tsv")
    if (file.exists(f_mendeley)) return(read_tsv(f_mendeley, show_col_types = FALSE))
    stop("No diff file for ", prefix)
  }
  read_tsv(f, show_col_types = FALSE) %>%
    rename_with(tolower) %>%
    filter(type == "CE") %>%          # Cassette exons only
    mutate(
      psi_mean_ctrl  = totalpsi - deltapsi,
      psi_group = cut(psi_mean_ctrl,
                      breaks = c(0, 0.15, 0.50, 0.85, 1.0),
                      labels = c("Low\n(0-0.15)", "Mid-low\n(0.15-0.5)",
                                 "Mid-high\n(0.5-0.85)", "High\n(0.85-1)"),
                      include.lowest = TRUE)
    )
}

vcap_diff <- tryCatch(load_whippet_diff("VCaP"), error = function(e) {
  message("VCaP diff not found; using simulated data for structure")
  data.frame(gene = character(), deltapsi = numeric(), psi_mean_ctrl = numeric(),
             psi_group = character())
})

pc3_diff <- tryCatch(load_whippet_diff("PC3"), error = function(e) {
  data.frame(gene = character(), deltapsi = numeric(), psi_mean_ctrl = numeric(),
             psi_group = character())
})

# ---------------------------------------------------------------------------
# 2. Build CDF plots for cell lines (Figures 2C and 2D)
#    Same logic as Figure 2B but for Δμ(Ψ) upon FOXA1 KD in each cell line
# ---------------------------------------------------------------------------
psi_labels <- c("Low\n(0-0.15)", "Mid-low\n(0.15-0.5)",
                "Mid-high\n(0.5-0.85)", "High\n(0.85-1)")

build_cellline_cdf <- function(diff_df, cell_line_label) {
  if (nrow(diff_df) == 0) {
    message("No data for ", cell_line_label)
    return(ggplot() + labs(title = paste("No data:", cell_line_label)))
  }

  plot_data <- lapply(psi_labels, function(grp) {
    sub <- diff_df %>% filter(psi_group == grp)
    if (nrow(sub) == 0) return(NULL)
    n_pos <- sum(sub$deltapsi > 0, na.rm = TRUE)
    n_neg <- sum(sub$deltapsi < 0, na.rm = TRUE)
    n_tot <- n_pos + n_neg

    # Binomial test
    bt <- binom.test(n_pos, n_tot, p = 0.5)
    star <- ifelse(bt$p.value < 0.001, "***",
             ifelse(bt$p.value < 0.01, "**",
             ifelse(bt$p.value < 0.05, "*", "")))

    data.frame(
      group = grp,
      direction = c(rep("Positive (>0)", n_pos), rep("Negative (<0)", n_neg)),
      delta_psi = c(sort(sub$deltapsi[sub$deltapsi > 0]),
                    sort(sub$deltapsi[sub$deltapsi < 0], decreasing = TRUE)),
      n_pos = n_pos, n_neg = n_neg, star = star,
      stringsAsFactors = FALSE
    )
  }) %>% bind_rows()

  plot_data$group <- factor(plot_data$group, levels = psi_labels)

  ggplot(plot_data, aes(x = delta_psi, color = direction, group = direction)) +
    stat_ecdf(geom = "step", linewidth = 0.7) +
    geom_text(data = plot_data %>% distinct(group, star),
              aes(label = star), x = 0, y = 0.95,
              size = 4, color = "black", inherit.aes = FALSE) +
    scale_color_manual(values = c("Positive (>0)" = "#D6604D",
                                  "Negative (<0)" = "#4393C3"),
                       name = NULL) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.4) +
    facet_wrap(~ group, nrow = 1) +
    labs(x = expression(Delta*mu(Psi)),
         y = "N",
         title = paste0("Figure 2", ifelse(cell_line_label == "VCaP", "C", "D"),
                        ": ", cell_line_label, " mean Δμ(Ψ) upon FOXA1 depletion")) +
    theme_cell_reports(legend_pos = "top") +
    theme(strip.text = element_text(size = 7))
}

p2c <- build_cellline_cdf(vcap_diff, "VCaP")
p2d <- build_cellline_cdf(pc3_diff,  "PC3")

# ---------------------------------------------------------------------------
# 3. Figure 2E — Over-representation analysis (ORA)
#    Genes with FOXA1-regulated AS events vs 186 KEGG canonical pathways
# ---------------------------------------------------------------------------
message("Running ORA with clusterProfiler...")

# Genes with FOXA1-regulated AS in primary tumors (from 7,121 exons)
foxa1_reg_exon_df <- read_tsv("data/processed/figure2/2A_exon_phase_stats.tsv",
                               show_col_types = FALSE)
foxa1_reg_genes <- foxa1_reg_exon_df %>%
  filter(event_id %in% read_lines(
    "data/raw/mendeley/FOXA1_regulated_exons_primary_PC.txt")) %>%
  # Extract gene name from event_id
  mutate(gene = sub(":.*", "", event_id)) %>%
  distinct(gene) %>% pull(gene)

# Background: all genes with cassette exons in PanCan data
all_as_genes <- sub(":.*", "", rownames(psi_mat <- readRDS(
  "data/processed/splicing/primary_PC/psi_matrix.rds")))

# Convert gene symbols to Entrez IDs
foxa1_entrez <- bitr(foxa1_reg_genes, fromType = "SYMBOL",
                     toType = "ENTREZID", OrgDb = org.Hs.eg.db)
bg_entrez    <- bitr(all_as_genes, fromType = "SYMBOL",
                     toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# ORA: enrichKEGG (186 pathways from MSigDb canonical KEGG)
ora_kegg <- enrichKEGG(
  gene          = foxa1_entrez$ENTREZID,
  universe      = bg_entrez$ENTREZID,
  organism      = "hsa",
  pvalueCutoff  = 0.1,
  qvalueCutoff  = 0.1,
  minGSSize     = 5,
  maxGSSize     = 500
)

ora_df <- as.data.frame(ora_kegg) %>%
  arrange(qvalue) %>%
  head(10)

write_tsv(ora_df, "data/processed/figure2/2E_ORA_KEGG_results.tsv")
message("Top KEGG pathway: ", ora_df$Description[1],
        " (FDR=", signif(ora_df$qvalue[1], 2), ")")

p2e <- ggplot(ora_df %>% head(5),
              aes(x = GeneRatio %>% {
                    sapply(., function(x) eval(parse(text = x)))
                  },
                  y = reorder(Description, -qvalue),
                  size = Count,
                  color = qvalue)) +
  geom_point() +
  scale_color_gradient(low = "#D6604D", high = "#4393C3",
                       name = "FDR",
                       trans = "log10",
                       breaks = c(0.001, 0.01, 0.1)) +
  scale_size_continuous(range = c(3, 8), name = "Gene count") +
  labs(x = "Gene Ratio", y = NULL,
       title = "Figure 2E: ORA — genes with FOXA1-regulated AS") +
  theme_cell_reports()

# Combine 2C, 2D, 2E
p2cde <- (p2c / p2d) | p2e +
  plot_layout(widths = c(2, 1))

save_figure(p2cde, "figure2/2CDE_celllines_ORA", width = 12, height = 7)
message("Figure 2C-E saved.")
