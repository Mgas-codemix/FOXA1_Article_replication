#!/usr/bin/env Rscript
# =============================================================================
# install_packages.R
# Install all R packages required for the FOXA1 splicing analysis pipeline
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

# Helper: install if not already present
install_if_missing <- function(pkgs, bioc = FALSE) {
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("Installing: ", pkg)
      if (bioc) {
        BiocManager::install(pkg, update = FALSE, ask = FALSE)
      } else {
        install.packages(pkg, dependencies = TRUE)
      }
    } else {
      message("Already installed: ", pkg)
    }
  }
}

# CRAN packages
cran_packages <- c(
  "dplyr", "tidyr", "readr", "tibble", "stringr", "purrr",
  "ggplot2", "ggpubr", "ggvenn", "patchwork", "scales",
  "survival", "survminer",
  "relaimpo", "caret",
  "yaml", "optparse",
  "BiocManager"
)

install_if_missing(cran_packages, bioc = FALSE)

# Bioconductor packages
bioc_packages <- c(
  "DESeq2", "edgeR",
  "GenomicFeatures", "GenomicRanges", "rtracklayer",
  "clusterProfiler", "org.Hs.eg.db", "msigdbr",
  "ComplexHeatmap",
  "TCGAbiolinks",
  "BiocParallel"
)

install_if_missing(bioc_packages, bioc = TRUE)

# Verify
message("\n=== Package check ===")
all_pkgs <- c(cran_packages[cran_packages != "BiocManager"], bioc_packages)
missing  <- all_pkgs[!sapply(all_pkgs, requireNamespace, quietly = TRUE)]
if (length(missing) > 0) {
  warning("Still missing: ", paste(missing, collapse = ", "))
} else {
  message("All packages installed successfully.")
}
