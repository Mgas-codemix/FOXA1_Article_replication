#!/usr/bin/env Rscript
# =============================================================================
# Figure 3B–D — FOXA1 controls NMD-determinant exons
#
# 3B: Bar plots — % of PTC-introducing/preventing CEs among
#     FOXA1-regulated vs -unregulated exons (two-tailed Fisher's exact test)
# 3C: Boxplots — mean inclusion changes (Δμ) for FOXA1-regulated vs unregulated
#     NMD-determinant exons stratified by PTC type
# 3D: Bar plots — % of PTC-introducing/preventing CEs in SRGs among
#     FOXA1-regulated vs -unregulated exons
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(tibble)
  library(ggplot2); library(ggpubr); library(patchwork)
})
source("scripts/utils.R")

dir.create("data/processed/figure3", showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Load data
# ---------------------------------------------------------------------------
# Exon phase stats (from Figure 2A)
exon_stats <- read_tsv("data/processed/figure2/2A_exon_phase_stats.tsv",
                       show_col_types = FALSE)

# FOXA1-regulated exons (7,121 with significant FOXA1-associated inclusion changes)
foxa1_reg  <- read_lines("data/raw/mendeley/FOXA1_regulated_exons_primary_PC.txt")

# NMD-determinant cassette exons (Pervouchine et al. 2019; 15,518 exons)
nmd_exons <- read_tsv(
  "data/raw/splicing/nmd_determinant_cassette_exons_hg19.bed",
  col_names = c("chr","start","end","event_id","score","strand",
                "ptc_type","gene"),
  show_col_types = FALSE)
# PTC types: "PTC-introducing" or "PTC-preventing"

# SRGs
srg_list <- read_lines("data/raw/mendeley/SRG_list_148genes.txt")

# ---------------------------------------------------------------------------
# 2. Annotate exons
# ---------------------------------------------------------------------------
exon_df <- exon_stats %>%
  mutate(
    foxa1_regulated = event_id %in% foxa1_reg,
    reg_label = ifelse(foxa1_regulated, "FOXA1-regulated", "FOXA1-unregulated")
  )

# Merge with NMD annotation
nmd_df <- nmd_exons %>%
  select(event_id, ptc_type, gene)

exon_df <- exon_df %>%
  left_join(nmd_df, by = "event_id") %>%
  mutate(
    is_nmd = !is.na(ptc_type),
    in_srg = gene %in% srg_list,
    # Direction of FOXA1 effect: positive = enhanced, negative = inhibited
    foxa1_effect = case_when(
      !foxa1_regulated ~ "unregulated",
      delta_mu > 0     ~ "FOXA1-enhanced",
      delta_mu < 0     ~ "FOXA1-inhibited",
      TRUE             ~ "unregulated"
    )
  )

write_tsv(exon_df, "data/processed/figure3/3_exon_NMD_annotated.tsv")

# ---------------------------------------------------------------------------
# 3. Figure 3B — Proportion of PTC-introducing/preventing CEs
#    (FOXA1-regulated vs unregulated; Fisher's exact test)
# ---------------------------------------------------------------------------
nmd_sub <- exon_df %>% filter(is_nmd)

# Count table: reg_label × ptc_type
ct <- nmd_sub %>%
  count(reg_label, ptc_type) %>%
  group_by(reg_label) %>%
  mutate(total = sum(n), pct = n / total * 100)

# Fisher's exact tests
for (ptc in c("PTC-introducing", "PTC-preventing")) {
  tab <- table(nmd_sub$reg_label, nmd_sub$ptc_type == ptc)
  ft  <- fisher.test(tab)
  message(sprintf("Fisher %s: p=%.3e, OR=%.2f",
                  ptc, ft$p.value, ft$estimate))
}

p3b <- ggplot(ct, aes(x = reg_label, y = pct, fill = reg_label)) +
  geom_bar(stat = "identity", color = "black", linewidth = 0.3, width = 0.6) +
  geom_text(aes(label = n), vjust = -0.3, size = 2.5) +
  scale_fill_manual(values = c("FOXA1-regulated"   = "#92C5DE",
                               "FOXA1-unregulated" = "white"),
                    guide = "none") +
  facet_wrap(~ ptc_type, scales = "free_y",
             labeller = labeller(ptc_type = c(
               "PTC-introducing" = "PTC-intr.",
               "PTC-preventing"  = "PTC-prev."))) +
  labs(x = NULL, y = "CEs (%)",
       title = "Figure 3B: NMD-determinant exons") +
  theme_cell_reports() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7))

# ---------------------------------------------------------------------------
# 4. Figure 3C — Boxplots of Δμ(Ψ) for FOXA1-reg vs unregulated NMD CEs
# ---------------------------------------------------------------------------
nmd_plot <- exon_df %>%
  filter(is_nmd, reg_label %in% c("FOXA1-regulated", "FOXA1-unregulated")) %>%
  mutate(ptc_type = factor(ptc_type,
                           levels = c("PTC-introducing", "PTC-preventing")))

p3c <- ggplot(nmd_plot,
              aes(x = reg_label, y = delta_mu, fill = reg_label)) +
  geom_boxplot(outlier.size = 0.5, outlier.alpha = 0.4,
               linewidth = 0.4, width = 0.5) +
  stat_compare_means(method = "wilcox.test",
                     comparisons = list(c("FOXA1-regulated", "FOXA1-unregulated")),
                     label = "p.signif", size = 3) +
  scale_fill_manual(values = c("FOXA1-regulated"   = "#92C5DE",
                               "FOXA1-unregulated" = "white"),
                    guide = "none") +
  facet_wrap(~ ptc_type) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.4) +
  labs(x = NULL,
       y = expression(Delta*mu(Psi)),
       title = "Figure 3C: Δμ(Ψ) for NMD-determinant exons") +
  theme_cell_reports() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7))

# ---------------------------------------------------------------------------
# 5. Figure 3D — PTC-type enrichment specifically in SRGs
# ---------------------------------------------------------------------------
srg_nmd <- exon_df %>%
  filter(is_nmd, in_srg)

ct_srg <- srg_nmd %>%
  count(foxa1_effect, ptc_type) %>%
  group_by(foxa1_effect) %>%
  mutate(total = sum(n), pct = n / total * 100) %>%
  filter(foxa1_effect != "unregulated")

# Fisher's test: PTC-introducing in FOXA1-inhibited vs -enhanced SRGs
for (effect in c("FOXA1-inhibited", "FOXA1-enhanced")) {
  for (ptc in c("PTC-introducing", "PTC-preventing")) {
    sub <- srg_nmd %>%
      filter(foxa1_effect %in% c("FOXA1-inhibited", "FOXA1-enhanced"))
    tab <- table(sub$foxa1_effect == effect, sub$ptc_type == ptc)
    if (all(dim(tab) == c(2,2))) {
      ft <- fisher.test(tab)
      message(sprintf("SRG Fisher %s × %s: p=%.3e", effect, ptc, ft$p.value))
    }
  }
}

p3d_colors <- c("PTC-introducing" = "#92C5DE", "PTC-preventing" = "#984EA3")

p3d <- ggplot(ct_srg,
              aes(x = foxa1_effect, y = pct, fill = ptc_type)) +
  geom_bar(stat = "identity", position = "dodge",
           color = "black", linewidth = 0.3, width = 0.6) +
  geom_text(aes(label = n),
            position = position_dodge(width = 0.6),
            vjust = -0.3, size = 2.5) +
  scale_fill_manual(values = p3d_colors,
                    name = "CE type") +
  scale_y_continuous(limits = c(0, 75)) +
  labs(x = NULL, y = "CEs in SRG (%)",
       title = "Figure 3D: PTC-type in FOXA1-regulated SRGs") +
  theme_cell_reports() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1, size = 8))

# Combine
p3 <- (p3b | p3c) / p3d +
  plot_layout(heights = c(1.2, 1))

save_figure(p3, "figure3/3BCD_NMD_exons", width = 8, height = 6)
message("Figure 3B-D saved.")
