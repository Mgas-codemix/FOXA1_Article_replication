#!/usr/bin/env Rscript
# =============================================================================
# Figure 1C — Venn diagram of differentially expressed SRGs
# Framework: 71 DE SRGs in clinical PC → 64 with active FOXA1 binding →
#            36 with FOXA1 binding AND DE in VCaP/LNCaP cell lines
#            → 18 FOXA1-controlled SRGs
#
# DE analysis: two-tailed KS test + Monte Carlo (10,000 iter) + DESeq2/edgeR
# =============================================================================
suppressPackageStartupMessages({
  library(DESeq2); library(edgeR)
  library(dplyr); library(readr); library(tibble)
  library(ggplot2); library(ggvenn)
})
source("scripts/utils.R")

# ---------------------------------------------------------------------------
# 1. Differential SRG expression in primary PC (FOXA1 high vs remaining)
#    Method: KS test + Monte Carlo (10,000 iterations) empirical p-value
# ---------------------------------------------------------------------------
message("Running DE analysis in primary PC tumors...")

tcga_tpm <- read_csv("data/raw/rnaseq/TCGA_PRAD/TCGA_PRAD_TPM.csv",
                     show_col_types = FALSE) %>%
  column_to_rownames(colnames(.)[1])

srg_list <- read_lines("data/raw/mendeley/SRG_list_148genes.txt")
srg_present <- intersect(srg_list, rownames(tcga_tpm))

# Stratify samples by FOXA1 expression (≥75th percentile = high)
foxa1_tpm   <- as.numeric(tcga_tpm["FOXA1", ])
foxa1_thresh <- quantile(foxa1_tpm, 0.75, na.rm = TRUE)
high_samples <- which(foxa1_tpm >= foxa1_thresh)
low_samples  <- which(foxa1_tpm <  foxa1_thresh)

message("FOXA1 high: ", length(high_samples),
        "  FOXA1 remaining: ", length(low_samples))

# KS test per SRG + Monte Carlo empirical p-value
set.seed(42)
N_ITER <- 10000
ks_results <- lapply(srg_present, function(gene) {
  vals_high <- as.numeric(tcga_tpm[gene, high_samples])
  vals_low  <- as.numeric(tcga_tpm[gene, low_samples])
  obs_stat  <- ks.test(vals_high, vals_low)$statistic

  # Monte Carlo: randomly permute group labels
  emp_pv <- mean(sapply(seq_len(N_ITER), function(i) {
    perm <- sample(c(high_samples, low_samples))
    g1 <- perm[seq_along(high_samples)]
    g2 <- perm[seq_along(low_samples) + length(high_samples)]
    ks.test(as.numeric(tcga_tpm[gene, g1]),
            as.numeric(tcga_tpm[gene, g2]))$statistic >= obs_stat
  }))

  data.frame(gene = gene, ks_stat = obs_stat, emp_pval = emp_pv,
             stringsAsFactors = FALSE)
}) %>% bind_rows()

# BH correction
ks_results$fdr <- p.adjust(ks_results$emp_pval, method = "BH")

# Fold change direction (median high vs low)
ks_results$log2FC <- sapply(ks_results$gene, function(g) {
  log2(median(as.numeric(tcga_tpm[g, high_samples]), na.rm = TRUE) /
       (median(as.numeric(tcga_tpm[g, low_samples]),  na.rm = TRUE) + 1e-6))
})

# Significant: FDR ≤ 0.01, |log2FC| ≥ 0.2 (approximating paper criteria)
de_srg_primary <- ks_results %>%
  filter(fdr <= 0.01, abs(log2FC) >= log2(1.15))

message("DE SRGs in primary PC: ", nrow(de_srg_primary))
write_tsv(de_srg_primary, "data/processed/figure1/1C_DE_SRGs_primary_PC.tsv")

# ---------------------------------------------------------------------------
# 2. DE SRGs in cell lines: DESeq2 + edgeR on FOXA1 KD (VCaP, LNCaP, PC3)
# ---------------------------------------------------------------------------
message("Running DESeq2/edgeR in cell lines...")

count_mat <- read_tsv("data/processed/counts/gene_count_matrix.tsv",
                      show_col_types = FALSE) %>%
  column_to_rownames("gene_id")

# Parse sample metadata from column names
sample_meta <- data.frame(
  sample    = colnames(count_mat),
  cell_line = sub("_.*", "", colnames(count_mat)),
  condition = ifelse(grepl("siFOXA1|siRNA|KD", colnames(count_mat)),
                     "FOXA1_KD", "control"),
  stringsAsFactors = FALSE
)

de_cellline_list <- lapply(unique(sample_meta$cell_line), function(cl) {
  meta_cl <- sample_meta %>% filter(cell_line == cl)
  counts_cl <- count_mat[, meta_cl$sample]

  # Keep genes with read count > 0 in all samples
  counts_cl <- counts_cl[rowSums(counts_cl) > 0, ]

  # DESeq2
  dds <- DESeqDataSetFromMatrix(
    countData = round(counts_cl),
    colData   = meta_cl,
    design    = ~ condition
  )
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("condition", "FOXA1_KD", "control"),
                 alpha = 0.05)
  res_df <- as.data.frame(res) %>%
    rownames_to_column("gene") %>%
    mutate(cell_line = cl, tool = "DESeq2")

  # edgeR
  group  <- factor(meta_cl$condition)
  y      <- DGEList(counts = counts_cl, group = group)
  y      <- calcNormFactors(y)
  design <- model.matrix(~ group)
  y      <- estimateDisp(y, design)
  fit    <- glmQLFit(y, design)
  qlf    <- glmQLFTest(fit, coef = 2)
  edger_df <- as.data.frame(topTags(qlf, n = Inf)) %>%
    rownames_to_column("gene") %>%
    mutate(cell_line = cl, tool = "edgeR")

  list(deseq2 = res_df, edger = edger_df)
})
names(de_cellline_list) <- unique(sample_meta$cell_line)

# Merge: gene is DE if significant (FDR ≤ 0.01, |log2FC| ≥ 0.2) in DESeq2 OR edgeR
de_srg_cellline <- lapply(names(de_cellline_list), function(cl) {
  d <- de_cellline_list[[cl]]
  sig_deseq <- d$deseq2 %>% filter(padj <= 0.01, abs(log2FoldChange) >= 0.2,
                                    gene %in% srg_list) %>% pull(gene)
  sig_edger  <- d$edger  %>% filter(FDR  <= 0.01, abs(logFC) >= 0.2,
                                    gene %in% srg_list) %>% pull(gene)
  data.frame(gene = union(sig_deseq, sig_edger), cell_line = cl)
}) %>% bind_rows()

write_tsv(de_srg_cellline, "data/processed/figure1/1C_DE_SRGs_celllines.tsv")

# ---------------------------------------------------------------------------
# 3. Overlap with FOXA1 active binding sites
# ---------------------------------------------------------------------------
# FOXA1-controlled SRGs: DE in primary PC + active FOXA1 binding
foxa1_bound_genes <- read_lines(
  "data/processed/chipseq/beds/FOXA1_bound_SRGs.txt")  # from ChIP-seq pipeline

de_foxa1_bound <- intersect(de_srg_primary$gene, foxa1_bound_genes)
message("DE SRGs with active FOXA1 binding: ", length(de_foxa1_bound))

# FOXA1-controlled: also DE in cell lines (VCaP or PC3) upon FOXA1 KD
de_vcap <- de_srg_cellline %>% filter(cell_line == "VCaP") %>% pull(gene)
de_pc3  <- de_srg_cellline %>% filter(cell_line == "PC3")  %>% pull(gene)

foxa1_controlled <- intersect(de_foxa1_bound, union(de_vcap, de_pc3))
message("FOXA1-controlled SRGs: ", length(foxa1_controlled))
write_lines(foxa1_controlled, "data/processed/figure1/FOXA1_controlled_SRGs.txt")

# ---------------------------------------------------------------------------
# 4. Venn diagram — Figure 1C
# ---------------------------------------------------------------------------
dir.create("data/processed/figure1", showWarnings = FALSE, recursive = TRUE)

venn_data <- list(
  "DE in\nprimary PC" = de_srg_primary$gene,
  "FOXA1\nbinding"    = foxa1_bound_genes,
  "DE in\ncell lines" = union(de_vcap, de_pc3)
)

p1c <- ggvenn(venn_data,
              fill_color   = c("#F4A582", "#E6C300", "#92C5DE"),
              fill_alpha   = 0.5,
              set_name_size = 3,
              text_size    = 3) +
  labs(title = "Figure 1C: FOXA1-controlled SRGs") +
  theme(plot.title = element_text(hjust = 0.5, size = 9))

save_figure(p1c, "figure1/1C_DE_SRGs_venn", width = 4, height = 3.5)
message("Figure 1C saved.")
