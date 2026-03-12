#!/usr/bin/env bash
# =============================================================================
# run_all.sh — Master pipeline for Del Giudice et al. 2022 figure replication
# FOXA1 regulates alternative splicing in prostate cancer
# Cell Reports 40, 111404 | DOI: 10.1016/j.celrep.2022.111404
#
# Usage:
#   bash run_all.sh [--skip-download] [--figures 1,2,3]
#
# Requirements:
#   conda activate foxa1_splicing   (see environment.yml)
#   Rscript scripts/install_packages.R
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

# --- Argument parsing -------------------------------------------------------
SKIP_DOWNLOAD=false
FIGURES_TO_RUN="1,2,3,4,5,6"

while [[ $# -gt 0 ]]; do
  case $1 in
    --skip-download) SKIP_DOWNLOAD=true; shift ;;
    --figures)       FIGURES_TO_RUN="$2"; shift 2 ;;
    *) echo "Unknown arg: $1"; exit 1 ;;
  esac
done

IFS=',' read -ra FIG_LIST <<< "$FIGURES_TO_RUN"

# --- Logging ----------------------------------------------------------------
LOG_DIR="$ROOT_DIR/logs"
mkdir -p "$LOG_DIR"
LOG_FILE="$LOG_DIR/run_all_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "$LOG_FILE") 2>&1

echo "======================================================================"
echo "  FOXA1 splicing replication pipeline"
echo "  Started: $(date)"
echo "  Root:    $ROOT_DIR"
echo "  Figures: $FIGURES_TO_RUN"
echo "======================================================================"

# --- Helper -----------------------------------------------------------------
run_step() {
  local name="$1"; shift
  echo ""
  echo "--- [$name] $(date +%H:%M:%S) ---"
  "$@"
  echo "--- [$name] DONE ---"
}

# ===========================================================================
# STEP 0: Install R packages
# ===========================================================================
run_step "Install R packages" Rscript scripts/install_packages.R

# ===========================================================================
# STEP 1: Download data
# ===========================================================================
if [[ "$SKIP_DOWNLOAD" == "false" ]]; then
  run_step "Download data" bash workflow/00_download_data.sh
fi

# ===========================================================================
# STEP 2: Align RNA-seq reads
# ===========================================================================
run_step "Align RNA-seq" bash workflow/01_align_rnaseq.sh

# ===========================================================================
# STEP 3: Quantify gene expression
# ===========================================================================
run_step "Quantify expression" bash workflow/02_quantify_expression.sh

# ===========================================================================
# STEP 4: Alternative splicing quantification
# ===========================================================================
run_step "Alternative splicing" bash workflow/03_alternative_splicing.sh

# ===========================================================================
# STEP 5: Process ChIP-seq
# ===========================================================================
run_step "ChIP-seq processing" bash workflow/04_chipseq_processing.sh

# ===========================================================================
# STEP 6: Process ATAC-seq
# ===========================================================================
run_step "ATAC-seq processing" bash workflow/05_atac_processing.sh

# ===========================================================================
# FIGURE ANALYSIS
# ===========================================================================
run_figure() {
  local fig_num="$1"
  case "$fig_num" in
    1)
      echo "=== Figure 1 ==="
      run_step "Fig 1A: Relaimpo covariance"    Rscript analysis/figure1/1A_relaimpo_covariance.R
      run_step "Fig 1B: ChIP-seq enrichment"    Rscript analysis/figure1/1B_chipseq_enrichment.R
      run_step "Fig 1C: DE SRGs Venn"           Rscript analysis/figure1/1C_DE_SRGs_venn.R
      run_step "Fig 1D: DESeq2 bar plots"       Rscript analysis/figure1/1D_DESeq2_barplots.R
      run_step "Fig 1E: ChIP-seq tracks"        python3 analysis/figure1/1E_chipseq_tracks.py
      ;;
    2)
      echo "=== Figure 2 ==="
      run_step "Fig 2A: Phase space"            Rscript analysis/figure2/2A_phase_space.R
      run_step "Fig 2B: Cumulative CDFs"        Rscript analysis/figure2/2B_cumulative_distributions.R
      run_step "Fig 2C-E: Cell lines + ORA"     Rscript analysis/figure2/2CDE_celllines_ORA.R
      ;;
    3)
      echo "=== Figure 3 ==="
      run_step "Fig 3B-D: NMD exons"            Rscript analysis/figure3/3BC_NMD_exons.R
      ;;
    4)
      echo "=== Figure 4 ==="
      run_step "Fig 4A-B: Exon features"        Rscript analysis/figure4/4AB_exon_features.R
      run_step "Fig 4C: SACS enrichment"        Rscript analysis/figure4/4C_SACS_enrichment.R
      run_step "Fig 4D: Splicing maps"          python3 analysis/figure4/4D_splicing_maps.py
      run_step "Fig 4E: Tetramer heatmap"       Rscript analysis/figure4/4E_tetramer_heatmap.R
      ;;
    5)
      echo "=== Figure 5 ==="
      run_step "Fig 5A+C: Survival KM"          Rscript analysis/figure5/5AC_survival_KM.R
      run_step "Fig 5D-G: FLNA ex.30 survival"  Rscript analysis/figure5/5EFG_FLNA_survival.R
      ;;
    6)
      echo "=== Figure 6 ==="
      run_step "Fig 6A-F: FLNA + SRSF1"        Rscript analysis/figure6/6ABCEF_FLNA_SRSF1.R
      ;;
    *)
      echo "Unknown figure: $fig_num" ;;
  esac
}

for fig in "${FIG_LIST[@]}"; do
  run_figure "$fig"
done

# ===========================================================================
# DONE
# ===========================================================================
echo ""
echo "======================================================================"
echo "  Pipeline complete: $(date)"
echo "  Output figures: results/figures/"
echo "  Log: $LOG_FILE"
echo "======================================================================"
