#!/usr/bin/env Rscript
# =============================================================================
# Figure 2B — Cumulative distribution plots: Δμ(Ψ) and Δσ(Ψ)
# For primary PC tumors: FOXA1 highly expressing vs remaining
#
# Left panel:  Mean inclusion changes Δμ(Ψ) stratified by μ(Ψ) groups
#              (Low ≤0.15, Mid-low 0.15-0.5, Mid-high 0.5-0.85, High ≥0.85)
# Right panel: SD inclusion changes Δσ(Ψ) — FOXA1 homogenizes splicing
#
# Monte Carlo null distribution: 1,000 simulations assuming equal probability
# Stars: two-tailed exact binomial test (p<0.01 **, p<0.001 ***)
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
  library(ggplot2); library(patchwork)
})
source("scripts/utils.R")

exon_stats <- read_tsv("data/processed/figure2/2A_exon_phase_stats.tsv",
                       show_col_types = FALSE)
foxa1_reg_exons <- read_lines("data/raw/mendeley/FOXA1_regulated_exons_primary_PC.txt")

# ---------------------------------------------------------------------------
# 1. Stratify by μ(Ψ) baseline (in the "remaining" / low-FOXA1 group)
# ---------------------------------------------------------------------------
psi_breaks <- c(0, 0.15, 0.50, 0.85, 1.0)
psi_labels <- c("Low\n(0-0.15)", "Mid-low\n(0.15-0.5)",
                "Mid-high\n(0.5-0.85)", "High\n(0.85-1)")

exon_stats <- exon_stats %>%
  filter(event_id %in% foxa1_reg_exons) %>%
  mutate(
    psi_group = cut(mu_low, breaks = psi_breaks, labels = psi_labels,
                    include.lowest = TRUE, right = TRUE)
  )

# ---------------------------------------------------------------------------
# 2. Monte Carlo: expected distribution under null (equal probability)
# ---------------------------------------------------------------------------
set.seed(42)
N_ITER <- 1000

compute_cdf_plot <- function(delta_vals, variable, group_label) {
  # Compute CDF of positive and negative changes
  pos_vals <- delta_vals[delta_vals > 0]
  neg_vals  <- delta_vals[delta_vals < 0]

  n_total <- length(delta_vals)
  n_pos   <- length(pos_vals)
  n_neg   <- length(neg_vals)

  # Monte Carlo null: at each Ψ position, reshuffle sign
  null_pos_counts <- replicate(N_ITER, {
    null_sign <- sample(c(-1, 1), n_total, replace = TRUE)
    sum(null_sign > 0)
  })
  ci_low  <- quantile(null_pos_counts, 0.05) / n_total
  ci_high <- quantile(null_pos_counts, 0.95) / n_total

  # Empirical CDFs
  df_pos <- data.frame(x = sort(pos_vals),
                        y = seq_along(pos_vals) / n_total,
                        direction = "Positive (>0)")
  df_neg <- data.frame(x = sort(neg_vals, decreasing = TRUE),
                        y = seq_along(neg_vals) / n_total,
                        direction = "Negative (<0)")

  list(df_pos = df_pos, df_neg = df_neg,
       n_pos = n_pos, n_neg = n_neg,
       ci_low = ci_low, ci_high = ci_high,
       group = group_label, variable = variable)
}

# Binomial test: is number of positive changes significantly ≠ 50%?
binom_pval <- function(n_pos, n_total) {
  binom.test(n_pos, n_total, p = 0.5, alternative = "two.sided")$p.value
}

# ---------------------------------------------------------------------------
# 3. Left panel: Δμ(Ψ) CDFs per PSI group
# ---------------------------------------------------------------------------
mu_plots <- lapply(psi_labels, function(grp) {
  sub <- exon_stats %>% filter(psi_group == grp)
  compute_cdf_plot(sub$delta_mu, "delta_mu", grp)
})

# Right panel: Δσ(Ψ) CDFs
sd_plots <- lapply(psi_labels, function(grp) {
  sub <- exon_stats %>% filter(psi_group == grp)
  compute_cdf_plot(sub$delta_sd, "delta_sd", grp)
})

# ---------------------------------------------------------------------------
# 4. Build plots
# ---------------------------------------------------------------------------
build_cdf_panel <- function(plot_data_list, x_lab, title_suffix) {
  # Combine positive and negative CDFs
  combined <- lapply(plot_data_list, function(pd) {
    bind_rows(pd$df_pos %>% mutate(group = pd$group, n = pd$n_pos),
              pd$df_neg %>% mutate(group = pd$group, n = pd$n_neg))
  }) %>% bind_rows()

  # Significance stars
  stars_df <- lapply(plot_data_list, function(pd) {
    pv <- binom_pval(pd$n_pos, pd$n_pos + pd$n_neg)
    star <- ifelse(pv < 0.001, "***",
             ifelse(pv < 0.01, "**",
             ifelse(pv < 0.05, "*", "ns")))
    data.frame(group = pd$group, star = star, pval = pv,
               n_pos = pd$n_pos, n_neg = pd$n_neg)
  }) %>% bind_rows()

  # Confidence ribbon (Monte Carlo null ±CI)
  # Shown as gray band around 0.5 line
  max_x <- max(abs(combined$x), na.rm = TRUE) * 0.9
  ribbon <- data.frame(
    x  = seq(-max_x, max_x, length.out = 200),
    ymin = plot_data_list[[1]]$ci_low,
    ymax = plot_data_list[[1]]$ci_high
  )

  combined$group <- factor(combined$group, levels = psi_labels)

  ggplot(combined, aes(x = x, y = y, color = direction)) +
    geom_ribbon(data = ribbon,
                aes(x = x, ymin = ymin, ymax = ymax),
                fill = "gray80", alpha = 0.4, inherit.aes = FALSE) +
    geom_line(linewidth = 0.7) +
    geom_text(data = stars_df, aes(label = star),
              x = 0, y = 0.95, size = 4, color = "black", inherit.aes = FALSE) +
    geom_text(data = stars_df,
              aes(label = paste0("N=", n_pos + n_neg)),
              x = max_x * 0.7, y = 0.1, size = 2.5, color = "gray40",
              inherit.aes = FALSE) +
    scale_color_manual(values = c("Positive (>0)" = "#D6604D",
                                  "Negative (<0)" = "#4393C3"),
                       name = NULL) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50", linewidth = 0.4) +
    facet_wrap(~ group, nrow = 1) +
    labs(x = x_lab,
         y = "Cumulative N",
         title = paste("Figure 2B:", title_suffix)) +
    theme_cell_reports(legend_pos = "top") +
    theme(strip.text = element_text(size = 7))
}

p2b_mu <- build_cdf_panel(mu_plots, expression(Delta*mu(Psi)*" starting from "*mu(Psi)),
                           "Mean inclusion changes Δμ(Ψ)")
p2b_sd <- build_cdf_panel(sd_plots, expression(Delta*sigma(Psi)*" starting from "*mu(Psi)),
                           "SD inclusion changes Δσ(Ψ)")

p2b <- p2b_mu / p2b_sd
save_figure(p2b, "figure2/2B_cumulative_distributions", width = 9, height = 6)
message("Figure 2B saved.")

# ---------------------------------------------------------------------------
# 5. Export star/significance table
# ---------------------------------------------------------------------------
dir.create("data/processed/figure2", showWarnings = FALSE, recursive = TRUE)
lapply(list(mu = mu_plots, sd = sd_plots), function(pl) {
  lapply(pl, function(pd) {
    pv <- binom_pval(pd$n_pos, pd$n_pos + pd$n_neg)
    data.frame(group = pd$group, variable = pd$variable,
               n_pos = pd$n_pos, n_neg = pd$n_neg, binom_pval = pv)
  }) %>% bind_rows()
}) %>% bind_rows() %>%
  write_tsv("data/processed/figure2/2B_binomial_test_results.tsv")
