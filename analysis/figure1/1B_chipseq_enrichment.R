#!/usr/bin/env Rscript
# =============================================================================
# Figure 1B — Enrichment of spliceosome genes with active TF binding sites
# Bar plot: % spliceosome genes with active TF-bound promoters/enhancers
# (VCaP and LNCaP, for FOXA1, AR, ERG, MYC)
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(ggplot2)
  library(GenomicRanges); library(rtracklayer)
})
source("scripts/utils.R")

# ---------------------------------------------------------------------------
# 1. Load SRG gene list and their genomic coordinates
# ---------------------------------------------------------------------------
srg_list <- read_lines("data/raw/mendeley/SRG_list_148genes.txt")

# Gene promoter coordinates (from workflow/04_chipseq_processing.sh)
proms <- rtracklayer::import("data/processed/chipseq/beds/promoters_pc_hg19.bed")
proms <- proms[proms$name %in% srg_list]

# ---------------------------------------------------------------------------
# 2. For each cell line × TF × region type, compute % SRGs with binding
# ---------------------------------------------------------------------------
cell_lines  <- c("VCaP", "LNCaP")
TFs         <- c("FOXA1", "AR", "ERG", "MYC")
region_types <- c("promoters", "enhancers")

enrich_df <- lapply(cell_lines, function(cl) {
  lapply(TFs, function(tf) {
    lapply(region_types, function(rtype) {
      bed_path <- sprintf("data/processed/chipseq/beds/%s_%s_active_%s.bed",
                          cl, tf, rtype)
      if (!file.exists(bed_path)) {
        message("Missing: ", bed_path)
        return(NULL)
      }

      tf_sites <- tryCatch(
        rtracklayer::import(bed_path),
        error = function(e) NULL
      )
      if (is.null(tf_sites) || length(tf_sites) == 0) return(NULL)

      # Intersect TF sites with SRG promoters/enhancers
      # For promoters: overlap with proms (±2kb of TSS of SRGs)
      # For enhancers: use gene-associated enhancer list
      if (rtype == "promoters") {
        hits <- subsetByOverlaps(proms, tf_sites)
        genes_with_binding <- unique(hits$name)
      } else {
        enh_gene_file <- sprintf(
          "data/processed/chipseq/beds/%s_%s_enhancer_gene_assoc.tsv", cl, tf)
        if (!file.exists(enh_gene_file)) return(NULL)
        enh_genes <- read_tsv(enh_gene_file, show_col_types = FALSE)
        genes_with_binding <- intersect(enh_genes$gene_name, srg_list)
      }

      n_total <- length(srg_list)
      n_bound <- length(intersect(genes_with_binding, srg_list))

      data.frame(
        cell_line = cl,
        TF        = tf,
        region    = rtype,
        n_SRG     = n_total,
        n_bound   = n_bound,
        pct_bound = n_bound / n_total * 100,
        stringsAsFactors = FALSE
      )
    }) %>% bind_rows()
  }) %>% bind_rows()
}) %>% bind_rows()

write_tsv(enrich_df, "data/processed/figure1/1B_chipseq_enrichment.tsv")

# ---------------------------------------------------------------------------
# 3. Plot — Figure 1B
# Horizontal bar chart: % spliceosome genes with TF binding
# Diamond shape for FOXA1, hollow shapes for others
# Colors: yellow = promoter, blue = enhancer
# ---------------------------------------------------------------------------
enrich_df$TF        <- factor(enrich_df$TF, levels = rev(TFs))
enrich_df$region    <- factor(enrich_df$region, levels = c("promoters", "enhancers"))
enrich_df$cell_line <- factor(enrich_df$cell_line, levels = c("VCaP", "LNCaP"))

# Shape coding: FOXA1 = filled diamond (18), others = open shapes
shape_map <- c(FOXA1 = 18, AR = 0, ERG = 2, MYC = 6)

p1b <- ggplot(enrich_df, aes(x = pct_bound, y = cell_line,
                              color = region,
                              shape = TF, group = interaction(cell_line, TF))) +
  geom_point(size = 3, stroke = 0.8,
             position = position_dodge(width = 0.5)) +
  scale_shape_manual(values = shape_map) +
  scale_color_manual(values = c(promoters = "#E6C300", enhancers = "#3B82C4"),
                     labels = c(promoters = "Promoters", enhancers = "Enhancers")) +
  scale_x_continuous(limits = c(0, 75), labels = function(x) paste0(x, "%")) +
  labs(x = "Spliceosome genes with active TF-bound regions",
       y = NULL,
       shape = NULL, color = NULL,
       title = "Figure 1B: TF binding at SRG regulatory regions") +
  theme_cell_reports(legend_pos = "right") +
  theme(axis.text.y = element_text(size = 8))

save_figure(p1b, "figure1/1B_chipseq_enrichment", width = 4, height = 2.5)
message("Figure 1B saved.")
