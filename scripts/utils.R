# =============================================================================
# utils.R — shared R utility functions
# =============================================================================

library(ggplot2)
library(dplyr)
library(yaml)

# Load project config
load_config <- function(path = "config/config.yaml") {
  yaml::read_yaml(path)
}

# ggplot2 theme matching Cell Reports style
theme_cell_reports <- function(base_size = 9, legend_pos = "right") {
  theme_classic(base_size = base_size) +
    theme(
      axis.line       = element_line(color = "black", linewidth = 0.5),
      axis.text       = element_text(color = "black"),
      axis.title      = element_text(color = "black"),
      legend.position = legend_pos,
      legend.key.size = unit(0.3, "cm"),
      strip.background = element_blank(),
      strip.text      = element_text(face = "bold"),
      plot.title      = element_text(hjust = 0.5, face = "bold")
    )
}

# Save figure to results/figures/
save_figure <- function(plot, name, width = 4, height = 3.5, dpi = 300) {
  cfg <- load_config()
  outdir <- cfg$paths$figures
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  outfile <- file.path(outdir, paste0(name, ".pdf"))
  ggsave(outfile, plot = plot, width = width, height = height,
         units = "in", dpi = dpi, useDingbats = FALSE)
  message("Saved: ", outfile)
  invisible(outfile)
}

# Yeo-Johnson + centering + scaling (as used in relaimpo analysis)
preprocess_relaimpo <- function(mat) {
  require(caret)
  pp <- preProcess(mat, method = c("center", "scale", "YeoJohnson"),
                   na.remove = TRUE)
  predict(pp, mat)
}

# Wrapper: multivariable covariance / relative importance (relaimpo)
run_relaimpo <- function(response, predictors, n_boot = 1000) {
  require(relaimpo)
  require(caret)

  # Normalize predictors
  pred_norm <- preprocess_relaimpo(predictors)
  df <- data.frame(y = response, pred_norm)

  # Fit GLM
  frm <- as.formula(paste("y ~", paste(colnames(pred_norm), collapse = " + ")))
  fit <- glm(frm, data = df, family = gaussian())

  # Compute relative importance with bootstrapping
  ri <- calc.relimp(fit, type = "lmg", rela = FALSE, b = n_boot,
                    booteval = TRUE)
  ri
}

# Compute empirical p-value from bootstrap distribution
empirical_pval <- function(observed, null_dist) {
  mean(abs(null_dist) >= abs(observed))
}

# Discretize continuous variable into percentile groups
percentile_group <- function(x, breaks = c(0, 25, 75, 100)) {
  qs <- quantile(x, probs = breaks / 100, na.rm = TRUE)
  cut(x, breaks = qs, labels = paste0(head(breaks,-1), "-", tail(breaks,-1), "%"),
      include.lowest = TRUE)
}

# Two-sided Fisher's exact test helper
fisher_test_2x2 <- function(n11, n12, n21, n22) {
  m <- matrix(c(n11, n12, n21, n22), 2, 2)
  ft <- fisher.test(m, alternative = "two.sided")
  list(p.value = ft$p.value, OR = ft$estimate, CI = ft$conf.int)
}

# Signed log10 transformation (for volcano plots)
signed_log10 <- function(x) sign(x) * log10(abs(x) + 1e-300)
