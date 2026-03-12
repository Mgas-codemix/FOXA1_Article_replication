#!/usr/bin/env Rscript
# =============================================================================
# Figure 5A & 5C — Kaplan-Meier survival analysis
#
# 5A: KM plots for disease-free survival stratified by cumulative PSI
#     of FOXA1-inhibited and -enhanced NMD-determinant CEs (4 panels)
#     High vs Low cumulative inclusion (25th/75th percentile split)
#
# 5C: Individual KM curves for 6 most prognostic NMD-determinant exons:
#     FLNA ex.30, NDRG1 ex.2, NISCH ex.14, FAM193B ex.7, SNRNP70 ex.8, SRSF11 ex.4
# =============================================================================
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr); library(tibble)
  library(survival); library(survminer); library(ggplot2); library(patchwork)
})
source("scripts/utils.R")

dir.create("data/processed/figure5", showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# 1. Load clinical data and PSI matrix (332 primary PCs with survival data)
# ---------------------------------------------------------------------------
message("Loading clinical data and PSI matrix...")

clinical <- read_csv("data/raw/rnaseq/TCGA_PRAD/TCGA_PRAD_clinical.csv",
                     show_col_types = FALSE)

# Disease-free survival endpoint
# DFS = disease_free_months, DFS_STATUS = 1=event, 0=censored
clinical <- clinical %>%
  mutate(
    DFS_months = as.numeric(disease_free_months),
    DFS_status = as.integer(disease_free_status == "Recurred/Progressed")
  ) %>%
  filter(!is.na(DFS_months), !is.na(DFS_status))

# PSI matrix
psi_mat <- read_tsv(
  "data/processed/splicing/primary_PC/PRAD_CE_PSI_matrix.tsv.gz",
  show_col_types = FALSE) %>%
  column_to_rownames("event_id") %>%
  as.matrix()

# Align samples
common <- intersect(colnames(psi_mat), clinical$submitter_id)
psi_mat  <- psi_mat[, common]
clinical <- clinical %>% filter(submitter_id %in% common)
message("Samples with survival: ", length(common))

# Load NMD-annotated exon list
exon_df <- read_tsv("data/processed/figure3/3_exon_NMD_annotated.tsv",
                    show_col_types = FALSE)

# FOXA1-regulated NMD exons
foxa1_nmd_reg  <- exon_df %>%
  filter(foxa1_regulated, is_nmd) %>%
  pull(event_id)

foxa1_nmd_inh  <- exon_df %>%
  filter(foxa1_effect == "FOXA1-inhibited", is_nmd) %>%
  pull(event_id)

foxa1_nmd_enh  <- exon_df %>%
  filter(foxa1_effect == "FOXA1-enhanced", is_nmd) %>%
  pull(event_id)

# ---------------------------------------------------------------------------
# 2. Figure 5A — Cumulative PSI KM analysis
#    Stratify patients by 25th/75th percentile of SUMMED PSI of FOXA1-NMD exons
# ---------------------------------------------------------------------------
compute_cumulative_psi <- function(exon_ids, psi_mat) {
  exon_ids_present <- intersect(exon_ids, rownames(psi_mat))
  if (length(exon_ids_present) == 0) return(NULL)
  colMeans(psi_mat[exon_ids_present, , drop = FALSE], na.rm = TRUE)
}

survival_km_plot <- function(cum_psi, clinical, title_str,
                              high_color = "black", low_color = "#E6C300") {
  df <- data.frame(
    sample = names(cum_psi),
    cum_psi = cum_psi
  ) %>%
    left_join(clinical %>% select(submitter_id, DFS_months, DFS_status),
              by = c("sample" = "submitter_id")) %>%
    filter(!is.na(DFS_months))

  # Stratify: High (≥75th pct) vs Low (≤25th pct)
  q25 <- quantile(df$cum_psi, 0.25, na.rm = TRUE)
  q75 <- quantile(df$cum_psi, 0.75, na.rm = TRUE)

  df_strat <- df %>%
    mutate(group = case_when(
      cum_psi >= q75 ~ "High",
      cum_psi <= q25 ~ "Low",
      TRUE           ~ NA_character_
    )) %>%
    filter(!is.na(group))

  # Log-rank test
  fit <- survfit(Surv(DFS_months, DFS_status) ~ group, data = df_strat)
  lr  <- survdiff(Surv(DFS_months, DFS_status) ~ group, data = df_strat)
  pv  <- pchisq(lr$chisq, df = length(lr$n) - 1, lower.tail = FALSE)

  # Cox HR
  cox_fit <- coxph(Surv(DFS_months, DFS_status) ~ group, data = df_strat)
  hr      <- exp(coef(cox_fit))["groupLow"]
  hr_ci   <- exp(confint(cox_fit))["groupLow", ]

  p <- ggsurvplot(
    fit, data = df_strat,
    palette = c(High = high_color, Low = low_color),
    pval = FALSE,
    risk.table = TRUE,
    risk.table.y.text = FALSE,
    ggtheme = theme_cell_reports(),
    ylab = "Survival probability",
    xlab = "Months",
    title = title_str,
    legend.title = "Inclusion of FOXA1-\nregulated CEs",
    legend.labs = c("+ High", "+ Low"),
    tables.theme = theme_cleantable(),
    fontsize = 2.5
  )

  # Add p-value and HR annotation
  p$plot <- p$plot +
    annotate("text", x = max(df_strat$DFS_months, na.rm=T) * 0.6, y = 0.85,
             label = sprintf("p=%.2f\nHR=%.1f\n95%% CI: %.1f-%.1f",
                             pv, hr, hr_ci[1], hr_ci[2]),
             size = 2.5, hjust = 0)

  list(plot = p, hr = hr, hr_ci = hr_ci, pval = pv,
       n_high = sum(df_strat$group == "High"),
       n_low  = sum(df_strat$group == "Low"))
}

# 4 panels for Figure 5A:
# (1) FOXA1-inhibited PTC-introducing → poor prognosis if high inclusion
# (2) FOXA1-inhibited PTC-preventing
# (3) FOXA1-enhanced PTC-introducing
# (4) FOXA1-enhanced PTC-preventing → good prognosis if high inclusion

panels_5a <- list(
  list(
    exons = exon_df %>% filter(foxa1_effect=="FOXA1-inhibited",
                               ptc_type=="PTC-introducing", is_nmd) %>% pull(event_id),
    title = "FOXA1-inhibited PTC-introducing", high_col = "#8B0000", low_col = "#E6C300"
  ),
  list(
    exons = exon_df %>% filter(foxa1_effect=="FOXA1-inhibited",
                               ptc_type=="PTC-preventing", is_nmd) %>% pull(event_id),
    title = "FOXA1-inhibited PTC-preventing", high_col = "black", low_col = "#E6C300"
  ),
  list(
    exons = exon_df %>% filter(foxa1_effect=="FOXA1-enhanced",
                               ptc_type=="PTC-introducing", is_nmd) %>% pull(event_id),
    title = "FOXA1-enhanced PTC-introducing", high_col = "black", low_col = "#E6C300"
  ),
  list(
    exons = exon_df %>% filter(foxa1_effect=="FOXA1-enhanced",
                               ptc_type=="PTC-preventing", is_nmd) %>% pull(event_id),
    title = "FOXA1-enhanced PTC-preventing", high_col = "#00688B", low_col = "#E6C300"
  )
)

km_results_5a <- lapply(panels_5a, function(panel) {
  cum_psi <- compute_cumulative_psi(panel$exons, psi_mat)
  if (is.null(cum_psi)) return(NULL)
  survival_km_plot(cum_psi, clinical, panel$title,
                   high_color = panel$high_col, low_color = "#E6C300")
})

# Save figure 5A (2×2 grid)
pdf("results/figures/figure5/5A_KM_NMD_cumulative.pdf", width = 10, height = 10)
for (km in km_results_5a) {
  if (!is.null(km)) print(km$plot)
}
dev.off()

# ---------------------------------------------------------------------------
# 3. Figure 5C — Individual KM plots for 6 prognostic exons
# ---------------------------------------------------------------------------
message("Building KM plots for individual prognostic exons...")

# Key exons from paper (Figure 5C)
# Map gene/exon labels to event_ids (from Mendeley data supplemental)
prognostic_exons <- read_tsv(
  "data/raw/mendeley/prognostic_NMD_exons.tsv",  # from Mendeley
  show_col_types = FALSE)

# If Mendeley file not available, use known exon info:
if (!file.exists("data/raw/mendeley/prognostic_NMD_exons.tsv")) {
  prognostic_exons <- data.frame(
    label    = c("FLNA ex.30", "NDRG1 ex.2", "NISCH ex.14",
                 "FAM193B ex.7", "SNRNP70 ex.8", "SRSF11 ex.4"),
    gene     = c("FLNA", "NDRG1", "NISCH", "FAM193B", "SNRNP70", "SRSF11"),
    exon_num = c(30, 2, 14, 7, 8, 4),
    foxa1_effect = c("FOXA1-enhanced", "FOXA1-enhanced",
                     "FOXA1-inhibited","FOXA1-inhibited",
                     "FOXA1-inhibited","FOXA1-inhibited"),
    stringsAsFactors = FALSE)
  # Actual event_ids need to be matched from PSI matrix rownames
  # Match by gene name (approximate)
  for (i in seq_len(nrow(prognostic_exons))) {
    gene <- prognostic_exons$gene[i]
    candidates <- rownames(psi_mat)[grep(gene, rownames(psi_mat))]
    prognostic_exons$event_id[i] <- candidates[prognostic_exons$exon_num[i] %in%
                                    seq_along(candidates)][1]
  }
}

# Cox PH model per exon
cox_results_5c <- lapply(seq_len(nrow(prognostic_exons)), function(i) {
  row <- prognostic_exons[i, ]
  psi_vals <- psi_mat[row$event_id, common]
  df <- data.frame(psi = psi_vals, sample = common) %>%
    left_join(clinical %>% select(submitter_id, DFS_months, DFS_status),
              by = c("sample" = "submitter_id")) %>%
    filter(!is.na(DFS_months), !is.na(psi))

  # Stratify: ≤25th pct = Low, ≥75th pct = High
  q25 <- quantile(df$psi, 0.25, na.rm = TRUE)
  q75 <- quantile(df$psi, 0.75, na.rm = TRUE)
  df <- df %>%
    mutate(group = case_when(psi >= q75 ~ "High", psi <= q25 ~ "Low",
                             TRUE ~ NA_character_)) %>%
    filter(!is.na(group))

  fit <- survfit(Surv(DFS_months, DFS_status) ~ group, data = df)
  cox <- coxph(Surv(DFS_months, DFS_status) ~ group, data = df)
  hr  <- exp(coef(cox))[1]
  lr  <- survdiff(Surv(DFS_months, DFS_status) ~ group, data = df)
  pv  <- pchisq(lr$chisq, df = 1, lower.tail = FALSE)
  # BH-FDR correction done across all exons
  list(label = row$label, fit = fit, data = df,
       hr = hr, hr_ci = exp(confint(cox)), pval = pv)
})

# BH-FDR correction
pvals <- sapply(cox_results_5c, `[[`, "pval")
fdrs  <- p.adjust(pvals, method = "BH")

# Build KM plots for each prognostic exon
km_plots_5c <- lapply(seq_along(cox_results_5c), function(i) {
  res   <- cox_results_5c[[i]]
  fdr   <- fdrs[i]
  hr    <- res$hr
  ci    <- res$hr_ci

  # Color: FOXA1-enhanced = red label, FOXA1-inhibited = blue
  label_col <- if (grepl("FLNA|NDRG1", res$label)) "#D6604D" else "#4393C3"

  p <- ggsurvplot(
    res$fit, data = res$data,
    palette = c(High = "black", Low = "#E6C300"),
    risk.table = TRUE,
    risk.table.y.text = FALSE,
    ggtheme = theme_cell_reports(),
    ylab = "Survival probability",
    xlab = "Months",
    title = res$label,
    legend.title = NULL,
    legend.labs = c(sprintf("+ Ψ ≥ 75%%"), sprintf("+ Ψ ≤ 25%%")),
    tables.theme = theme_cleantable(),
    fontsize = 2.5
  )

  p$plot <- p$plot +
    theme(plot.title = element_text(color = label_col, face = "bold", size = 8)) +
    annotate("text", x = 90, y = 0.85,
             label = sprintf("FDR=%.3f\nHR=%.1f\n95%% CI: %.1f-%.1f",
                             fdr, hr, ci[1,1], ci[1,2]),
             size = 2, hjust = 0)
  p
})

# Save as multi-page PDF
pdf("results/figures/figure5/5C_KM_individual_exons.pdf", width = 4, height = 5)
for (km in km_plots_5c) print(km)
dev.off()

# Export results table
cox_table <- data.frame(
  exon  = sapply(cox_results_5c, `[[`, "label"),
  HR    = sapply(cox_results_5c, `[[`, "hr"),
  pval  = pvals,
  FDR   = fdrs
)
write_tsv(cox_table, "data/processed/figure5/5C_cox_results.tsv")
message("Figure 5A and 5C saved.")
