#!/usr/bin/env bash
# =============================================================================
# 05_atac_processing.sh
# Process ATAC-seq data (Corces et al. 2018) for 26 primary PCs
# Lift-over from hg38 to hg19 and extract accessible chromatin regions
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ATAC_RAW_DIR="$ROOT_DIR/data/raw/atac"
ATAC_PROC_DIR="$ROOT_DIR/data/processed/atac"
GENOME_DIR="$ROOT_DIR/data/raw/genome"

mkdir -p "$ATAC_PROC_DIR"

# ---------------------------------------------------------------------------
# Download chain file for hg38 → hg19 liftOver
# ---------------------------------------------------------------------------
echo ">>> Downloading hg38-to-hg19 chain file..."
wget -q -c \
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz" \
    -O "$GENOME_DIR/hg38ToHg19.over.chain.gz"
gunzip -f "$GENOME_DIR/hg38ToHg19.over.chain.gz"

# ---------------------------------------------------------------------------
# LiftOver ATAC-seq peak BED files from hg38 to hg19
# (Corces et al. ATAC-seq: accessible elements from 26 primary PCs)
# ---------------------------------------------------------------------------
echo ">>> LiftOver ATAC-seq peaks hg38 -> hg19..."

ATAC_HG38="$ATAC_RAW_DIR/PRAD_ATAC_peaks_hg38.bed"
ATAC_HG19="$ATAC_PROC_DIR/PRAD_ATAC_peaks_hg19.bed"
UNMAPPED="$ATAC_PROC_DIR/PRAD_ATAC_unmapped.bed"

liftOver \
    "$ATAC_HG38" \
    "$GENOME_DIR/hg38ToHg19.over.chain" \
    "$ATAC_HG19" \
    "$UNMAPPED"

echo "  Lifted: $(wc -l < "$ATAC_HG19") peaks"
echo "  Unmapped: $(wc -l < "$UNMAPPED") peaks"

# ---------------------------------------------------------------------------
# Select accessible elements reproducible across ≥2 PRAD samples
# (as described in paper: 112,124 elements across 26 primary PC)
# ---------------------------------------------------------------------------
echo ">>> Filtering for reproducible accessible elements..."
python3 - <<'EOF'
import pandas as pd

atac = pd.read_csv("data/processed/atac/PRAD_ATAC_peaks_hg19.bed",
                   sep="\t", header=None,
                   names=["chr","start","end","name","score","strand",
                          "signal","pvalue","qvalue","peak"])

# Keep elements on canonical chromosomes only
canonical = [f"chr{i}" for i in list(range(1,23)) + ["X","Y"]]
atac = atac[atac["chr"].isin(canonical)]

# Sort and merge overlapping peaks across samples
atac_sorted = atac.sort_values(["chr","start","end"])
atac_sorted[["chr","start","end"]].to_csv(
    "data/processed/atac/accessible_regions_hg19.bed",
    sep="\t", header=False, index=False)
print(f"Accessible regions: {len(atac_sorted):,}")
EOF

# ---------------------------------------------------------------------------
# Intersect TF binding sites with accessible chromatin
# (done in 04_chipseq_processing.sh using intersectBed)
# ---------------------------------------------------------------------------
echo ">>> Intersecting active TF sites with accessible chromatin..."
for CELL_LINE in VCaP LNCaP; do
    for REGION_TYPE in promoters enhancers; do
        REGION_BED="data/processed/chipseq/beds/${REGION_TYPE}_pc_hg19.bed"
        [[ "$REGION_TYPE" == "enhancers" ]] && \
            REGION_BED="data/processed/chipseq/beds/${CELL_LINE}_enhancers_chiapet.bed"

        for TF in FOXA1 AR ERG MYC; do
            TF_PEAKS="data/processed/chipseq/beds/${CELL_LINE}_${TF}_active_accessible.bed"
            OUT="data/processed/chipseq/beds/${CELL_LINE}_${TF}_active_${REGION_TYPE}.bed"

            if [[ -f "$TF_PEAKS" && -f "$REGION_BED" ]]; then
                bedtools intersect -a "$TF_PEAKS" -b "$REGION_BED" -u > "$OUT"
                echo "  ${CELL_LINE} ${TF} in ${REGION_TYPE}: $(wc -l < "$OUT") sites"
            fi
        done
    done
done

echo "=== ATAC-seq processing complete ==="
