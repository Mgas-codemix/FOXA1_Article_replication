#!/usr/bin/env Rscript
# =============================================================================
# Figure 4A–B — Exon features: length and evolutionary conservation
#
# 4A: Boxplots of exon length and flanking intron length
#     FOXA1-regulated vs -unregulated cassette exons
#     (Wilcoxon rank-sum test; p=0.019 for exon length, p=3.5e-28 for introns)
#
# 4B: Smoothed sequence conservation profiles (PhyloP, 100 vertebrates)
#     across FOXA1-regulated vs -unregulated exons and flanking intronic regions
#     (±25 nt around exon junctions)
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(tibble)
  library(ggplot2); library(ggpubr); library(patchwork)
  library(rtracklayer); library(GenomicRanges)
})
source("scripts/utils.R")

dir.create("data/processed/figure4", showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Load exon coordinates and FOXA1 regulation status
# ---------------------------------------------------------------------------
exon_df <- read_tsv("data/processed/figure3/3_exon_NMD_annotated.tsv",
                    show_col_types = FALSE)
foxa1_reg <- read_lines("data/raw/mendeley/FOXA1_regulated_exons_primary_PC.txt")

# Parse exon coordinates from event_id (e.g., gene:chr:start:end:strand:CE:id)
# Format varies by tool — adjust parsing based on Whippet output
parse_exon_coords <- function(event_id) {
  parts <- strsplit(event_id, ":")[[1]]
  # Expected: gene:chr:start:end:strand[:type[:id]]
  tryCatch({
    data.frame(
      chr    = parts[2],
      start  = as.integer(parts[3]),
      end    = as.integer(parts[4]),
      strand = parts[5],
      stringsAsFactors = FALSE
    )
  }, error = function(e) data.frame(chr=NA, start=NA, end=NA, strand=NA))
}

coords_df <- lapply(exon_df$event_id, parse_exon_coords) %>%
  bind_rows() %>%
  mutate(event_id = exon_df$event_id,
         foxa1_regulated = exon_df$foxa1_regulated)

coords_df <- coords_df %>%
  filter(!is.na(start), !is.na(end)) %>%
  mutate(
    exon_length    = end - start,
    reg_label      = ifelse(foxa1_regulated, "FOXA1-regulated", "FOXA1-unregulated")
  )

# ---------------------------------------------------------------------------
# 2. Add flanking intron lengths
# Requires GTF-based exon coordinates to identify upstream/downstream introns
# ---------------------------------------------------------------------------
message("Computing flanking intron lengths...")
txdb <- suppressMessages(
  GenomicFeatures::makeTxDbFromGFF(
    "data/raw/genome/gencode.v28lift37.annotation.gtf.gz",
    format = "gtf"))
all_exons <- GenomicFeatures::exons(txdb, columns = c("tx_name", "gene_id"))

# For each cassette exon, find flanking constitutive exons → intron lengths
cassette_gr <- GenomicRanges::makeGRangesFromDataFrame(
  coords_df, keep.extra.columns = TRUE,
  seqnames.field = "chr", start.field = "start", end.field = "end",
  strand.field = "strand")

# Simplified: use flanking ±500 nt window to estimate intron length
# (full computation requires the complete transcript structure)
# Approximate flanking intron length as the gap between cassette exon
# and nearest adjacent constitutive exon
get_flanking_intron <- function(ce_gr, all_exon_gr, window = 5000) {
  upstream_hits   <- GenomicRanges::precede(ce_gr, all_exon_gr, ignore.strand = FALSE)
  downstream_hits <- GenomicRanges::follow(ce_gr,  all_exon_gr, ignore.strand = FALSE)

  upstream_dist   <- ifelse(!is.na(upstream_hits),
                             start(ce_gr) - end(all_exon_gr[upstream_hits]), NA)
  downstream_dist <- ifelse(!is.na(downstream_hits),
                             start(all_exon_gr[downstream_hits]) - end(ce_gr), NA)
  data.frame(
    upstream_intron   = upstream_dist,
    downstream_intron = downstream_dist,
    mean_flanking_intron = rowMeans(cbind(upstream_dist, downstream_dist), na.rm = TRUE)
  )
}

intron_df <- get_flanking_intron(cassette_gr, all_exons)
coords_df <- bind_cols(coords_df, intron_df)
write_tsv(coords_df, "data/processed/figure4/4A_exon_length_intron.tsv")

# ---------------------------------------------------------------------------
# 3. Figure 4A — Boxplots: exon length & flanking intron length
# ---------------------------------------------------------------------------
length_plot_df <- coords_df %>%
  filter(!is.na(exon_length)) %>%
  select(reg_label, exon_length, mean_flanking_intron) %>%
  pivot_longer(c(exon_length, mean_flanking_intron),
               names_to = "measure", values_to = "value") %>%
  filter(!is.na(value), value > 0) %>%
  mutate(
    measure = recode(measure,
      "exon_length" = "Exon length (bp)",
      "mean_flanking_intron" = "Flanking intron (bp)")
  )

# Wilcoxon tests
wilcox_results <- length_plot_df %>%
  group_by(measure) %>%
  do({
    wt <- wilcox.test(value ~ reg_label, data = .)
    data.frame(p.value = wt$p.value, statistic = wt$statistic)
  })
message("Wilcoxon results:")
print(wilcox_results)
write_tsv(wilcox_results, "data/processed/figure4/4A_wilcoxon_results.tsv")

p4a <- ggplot(length_plot_df,
              aes(x = reg_label, y = value, fill = reg_label)) +
  geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3,
               linewidth = 0.4, width = 0.5) +
  stat_compare_means(method = "wilcox.test",
                     comparisons = list(c("FOXA1-regulated", "FOXA1-unregulated")),
                     label = "p.format", size = 2.5) +
  scale_fill_manual(values = c("FOXA1-regulated"   = "#4DAF4A",
                               "FOXA1-unregulated" = "white"),
                    guide = "none") +
  scale_y_log10() +
  facet_wrap(~ measure, scales = "free_y") +
  labs(x = NULL, y = "Length (bp)",
       title = "Figure 4A: Exon and flanking intron lengths") +
  theme_cell_reports() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 7))

# ---------------------------------------------------------------------------
# 4. Figure 4B — PhyloP conservation profiles
# ---------------------------------------------------------------------------
message("Computing PhyloP profiles...")

# Download/load PhyloP 100-way conservation bigWig (hg19)
phylop_bw <- "data/raw/genome/hg19.100way.phyloP100way.bw"
if (!file.exists(phylop_bw)) {
  message("Downloading PhyloP bigWig (large file ~9 GB)...")
  download.file(
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/phyloP100way/hg19.100way.phyloP100way.bw",
    phylop_bw, method = "wget", quiet = TRUE)
}

bw <- rtracklayer::BigWigFile(phylop_bw)

# For each exon, extract PhyloP scores in ±25 nt windows around 5'ss and 3'ss
extract_conservation <- function(gr, bw, window = 25, n_sample = 3000) {
  set.seed(42)
  idx <- sample(seq_along(gr), min(n_sample, length(gr)))
  gr_sub <- gr[idx]

  lapply(c(-window:window), function(offset) {
    gr_shifted <- shift(gr_sub, offset)
    scores <- suppressWarnings(
      rtracklayer::summary(bw, gr_shifted, type = "mean")$score
    )
    data.frame(offset = offset, score = mean(scores, na.rm = TRUE))
  }) %>% bind_rows()
}

# Separate regulated and unregulated
reg_gr   <- cassette_gr[cassette_gr$foxa1_regulated == TRUE]
unreg_gr <- cassette_gr[cassette_gr$foxa1_regulated == FALSE]

cons_reg   <- extract_conservation(reg_gr,   bw) %>% mutate(group = "FOXA1-regulated")
cons_unreg <- extract_conservation(unreg_gr, bw) %>% mutate(group = "FOXA1-unregulated")
cons_df    <- bind_rows(cons_reg, cons_unreg)
write_tsv(cons_df, "data/processed/figure4/4B_phyloP_profiles.tsv")

p4b <- ggplot(cons_df, aes(x = offset, y = score,
                             color = group, fill = group)) +
  geom_smooth(method = "loess", span = 0.3, se = TRUE, alpha = 0.2,
              linewidth = 0.8) +
  geom_vline(xintercept = c(-window, window),
             linetype = "dashed", color = "gray60", linewidth = 0.4) +
  scale_color_manual(values = c("FOXA1-regulated"   = "#4DAF4A",
                                "FOXA1-unregulated" = "gray60"),
                     name = NULL) +
  scale_fill_manual(values  = c("FOXA1-regulated"   = "#4DAF4A",
                                "FOXA1-unregulated" = "gray60"),
                    name = NULL) +
  labs(x = "Position relative to exon junction (nt)",
       y = "PhyloP score (sequence conservation)",
       title = "Figure 4B: Conservation at exon/intron junctions") +
  theme_cell_reports(legend_pos = "top") +
  annotate("text", x = 0, y = max(cons_df$score, na.rm = TRUE) * 0.9,
           label = "Exon", size = 2.5) +
  annotate("text", x = -window * 0.7, y = max(cons_df$score, na.rm = TRUE) * 0.9,
           label = "Intron", size = 2.5) +
  annotate("text", x =  window * 0.7, y = max(cons_df$score, na.rm = TRUE) * 0.9,
           label = "Intron", size = 2.5)

p4ab <- p4a | p4b
save_figure(p4ab, "figure4/4AB_exon_features", width = 9, height = 3.5)
message("Figure 4A-B saved.")
