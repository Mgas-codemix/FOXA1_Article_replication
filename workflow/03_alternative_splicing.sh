#!/usr/bin/env bash
# =============================================================================
# 03_alternative_splicing.sh
# Alternative splicing quantification with Whippet v0.11
# (Sterne-Weiler et al. 2018) — used for cell line AS analysis
#
# For primary tumors: PSI data from PanCanAtlas (Kahles et al. 2018, GDC)
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ALIGN_DIR="$ROOT_DIR/data/processed/alignments"
SPLICING_DIR="$ROOT_DIR/data/processed/splicing"
GENOME_DIR="$ROOT_DIR/data/raw/genome"
GTF="$GENOME_DIR/gencode.v28lift37.annotation.gtf.gz"
GENOME_FA="$GENOME_DIR/hg19.fa"
THREADS=8

mkdir -p "$SPLICING_DIR/whippet_index" "$SPLICING_DIR/whippet_psi"

# ---------------------------------------------------------------------------
# Step 1: Build Whippet graph index from genome + GTF
# ---------------------------------------------------------------------------
echo ">>> Building Whippet graph index..."
julia -e "
using Whippet
build_graph(\"$GENOME_FA\",
            gtf=\"$(zcat $GTF | head -1 && echo $GTF)\",
            out=\"$SPLICING_DIR/whippet_index/graph\",
            suppress_low=true)
"

# ---------------------------------------------------------------------------
# Step 2: Quantify PSI for each sample
# ---------------------------------------------------------------------------
for BAM in "$ALIGN_DIR"/*/Aligned.sortedByCoord.out.bam; do
    SAMPLE="$(basename "$(dirname "$BAM")")"
    echo ">>> Quantifying splicing: $SAMPLE..."

    # Convert BAM to FASTQ for Whippet (or use FASTQ directly)
    FASTQ_OUT="$SPLICING_DIR/fastq_tmp/${SAMPLE}"
    mkdir -p "$FASTQ_OUT"
    samtools collate -@ "$THREADS" -O "$BAM" | \
        samtools fastq -@ "$THREADS" \
            -1 "$FASTQ_OUT/${SAMPLE}_R1.fastq.gz" \
            -2 "$FASTQ_OUT/${SAMPLE}_R2.fastq.gz" \
            -0 /dev/null -s /dev/null

    julia -e "
    using Whippet
    psi_quant(\"$FASTQ_OUT/${SAMPLE}_R1.fastq.gz\",
              \"$FASTQ_OUT/${SAMPLE}_R2.fastq.gz\";
              graph=\"$SPLICING_DIR/whippet_index/graph\",
              out=\"$SPLICING_DIR/whippet_psi/$SAMPLE\",
              threads=$THREADS)
    "
done

# ---------------------------------------------------------------------------
# Step 3: Differential splicing — compare FOXA1 KD vs control
# ---------------------------------------------------------------------------
echo ">>> Running differential splicing analysis..."

# Identify control and FOXA1 KD samples (parse from GSE metadata)
python3 - <<'EOF'
import os, re

psi_dir = "data/processed/splicing/whippet_psi"
psi_files = sorted(os.listdir(psi_dir))

# Group by cell line and condition based on sample names
# Convention: {CellLine}_{condition}_rep{N}
vcap_ctrl = [f for f in psi_files if "VCaP" in f and "ctrl" in f.lower()]
vcap_kd   = [f for f in psi_files if "VCaP" in f and ("siFOXA1" in f or "siRNA" in f)]
pc3_ctrl  = [f for f in psi_files if "PC3"  in f and "ctrl" in f.lower()]
pc3_kd    = [f for f in psi_files if "PC3"  in f and ("siFOXA1" in f or "siRNA" in f)]

for label, ctrl, kd in [("VCaP", vcap_ctrl, vcap_kd), ("PC3", pc3_ctrl, pc3_kd)]:
    ctrl_str = ",".join(os.path.join(psi_dir, f) for f in ctrl)
    kd_str   = ",".join(os.path.join(psi_dir, f) for f in kd)
    print(f"julia -e \"using Whippet; delta_psi([{ctrl_str!r}], [{kd_str!r}], "
          f"out='data/processed/splicing/whippet_diff_{label}')\"")
EOF

# Run differential splicing via Whippet delta-PSI
for CELL_LINE in VCaP PC3; do
    julia -e "
    using Whippet
    ctrl_files = filter(f -> occursin(\"$CELL_LINE\", f) && occursin(\"ctrl\", lowercase(f)),
                        readdir(\"$SPLICING_DIR/whippet_psi\", join=true))
    kd_files   = filter(f -> occursin(\"$CELL_LINE\", f) && occursin(\"sifoxa1\", lowercase(f)),
                        readdir(\"$SPLICING_DIR/whippet_psi\", join=true))
    delta_psi(ctrl_files, kd_files;
              out=\"$SPLICING_DIR/whippet_diff_${CELL_LINE}\",
              min_samples=1,
              pval_cutoff=0.05)
    " && echo "  Differential splicing done: $CELL_LINE"
done

# ---------------------------------------------------------------------------
# Step 4: Parse PanCan Atlas splicing data for primary tumors (PSI matrix)
# ---------------------------------------------------------------------------
echo ">>> Processing PanCanAtlas splicing data for PRAD..."
python3 "$ROOT_DIR/scripts/parse_pancan_splicing.py" \
    --input "data/raw/splicing/TCGA_PanCan_splicing_PRAD.tsv.gz" \
    --event-type "CE" \
    --outdir "data/processed/splicing/primary_PC"

echo "=== Alternative splicing quantification complete ==="
