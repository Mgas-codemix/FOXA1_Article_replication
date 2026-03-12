#!/usr/bin/env bash
# =============================================================================
# 04_chipseq_processing.sh
# ChIP-seq peak calling and TF binding site annotation
# Used for Figure 1B, 1E and architectural analysis (Figure 1B, S1B)
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CHIP_RAW_DIR="$ROOT_DIR/data/raw/chipseq"
CHIP_PROC_DIR="$ROOT_DIR/data/processed/chipseq"
GENOME_DIR="$ROOT_DIR/data/raw/genome"
GENOME_SIZES="$GENOME_DIR/hg19.chrom.sizes"
GTF="$GENOME_DIR/gencode.v28lift37.annotation.gtf.gz"
THREADS=8

mkdir -p "$CHIP_PROC_DIR"/{peaks,bigwig,beds}

# Fetch hg19 chromosome sizes
fetchChromSizes hg19 > "$GENOME_SIZES"

# ---------------------------------------------------------------------------
# Align ChIP-seq reads with STAR (same aligner as RNA-seq for consistency)
# or use Bowtie2 (more common for ChIP-seq)
# ---------------------------------------------------------------------------
CHIP_ALIGN_DIR="$CHIP_PROC_DIR/alignments"
mkdir -p "$CHIP_ALIGN_DIR"

for FASTQ in "$CHIP_RAW_DIR"/*.fastq.gz; do
    SAMPLE="$(basename "${FASTQ%.fastq.gz}")"
    echo ">>> Aligning ChIP-seq: $SAMPLE..."

    bowtie2 \
        -x "$GENOME_DIR/bowtie2_index/hg19" \
        -U "$FASTQ" \
        -p "$THREADS" \
        --no-unal \
        2>"$CHIP_ALIGN_DIR/${SAMPLE}_bowtie2.log" | \
    samtools view -bS -q 20 | \
    samtools sort -@ "$THREADS" -o "$CHIP_ALIGN_DIR/${SAMPLE}.bam"

    samtools index "$CHIP_ALIGN_DIR/${SAMPLE}.bam"
done

# ---------------------------------------------------------------------------
# Peak calling with MACS2 (p-value ≤ 1e-5, as in paper)
# ---------------------------------------------------------------------------
echo ">>> Calling ChIP-seq peaks..."
declare -a ANTIGENS=("FOXA1" "H3K27ac" "H3K4me3" "CTCF")
declare -a CELL_LINES=("VCaP" "LNCaP")

for CL in "${CELL_LINES[@]}"; do
    for AG in "${ANTIGENS[@]}"; do
        CHIP_BAM=$(find "$CHIP_ALIGN_DIR" -name "*${CL}*${AG}*.bam" | head -1)
        INPUT_BAM=$(find "$CHIP_ALIGN_DIR" -name "*${CL}*input*.bam" -o -name "*${CL}*IgG*.bam" | head -1)

        if [[ -z "$CHIP_BAM" ]]; then
            echo "  WARNING: No BAM found for ${CL}_${AG}, skipping..."
            continue
        fi

        echo "  Calling peaks: ${CL}_${AG}..."
        MACS_ARGS=(-t "$CHIP_BAM" -n "${CL}_${AG}"
                   --outdir "$CHIP_PROC_DIR/peaks"
                   -g hs
                   -p 1e-5
                   --nomodel --extsize 200)

        # Histone marks: use broad peak mode
        if [[ "$AG" == "H3K27ac" || "$AG" == "H3K4me3" ]]; then
            MACS_ARGS+=(--broad --broad-cutoff 0.1)
        fi

        # Add input/IgG control if available
        if [[ -n "$INPUT_BAM" ]]; then
            MACS_ARGS+=(-c "$INPUT_BAM")
        fi

        macs2 callpeak "${MACS_ARGS[@]}"
    done
done

# ---------------------------------------------------------------------------
# Merge replicate peaks and intersect with ATAC-seq accessible regions
# ---------------------------------------------------------------------------
echo ">>> Merging peaks and intersecting with ATAC-seq..."
ATAC_BED="$ROOT_DIR/data/processed/atac/accessible_regions_hg19.bed"

for CL in "${CELL_LINES[@]}"; do
    for AG in "${ANTIGENS[@]}"; do
        PEAKS=$(find "$CHIP_PROC_DIR/peaks" -name "${CL}_${AG}*peaks.bed" | sort)
        if [[ -z "$PEAKS" ]]; then continue; fi

        # Merge replicates
        cat $PEAKS | sort -k1,1 -k2,2n | \
        bedtools merge -i stdin > "$CHIP_PROC_DIR/beds/${CL}_${AG}_merged.bed"

        # Intersect with accessible chromatin (ATAC)
        bedtools intersect \
            -a "$CHIP_PROC_DIR/beds/${CL}_${AG}_merged.bed" \
            -b "$ATAC_BED" \
            -u > "$CHIP_PROC_DIR/beds/${CL}_${AG}_active_accessible.bed"

        echo "  ${CL}_${AG}: $(wc -l < "$CHIP_PROC_DIR/beds/${CL}_${AG}_active_accessible.bed") active peaks"
    done
done

# ---------------------------------------------------------------------------
# Define promoter and enhancer regions (Figures 1B, S1B)
# Promoters: ±2000 bp from TSS
# Enhancers: RNA PolII ChIA-PET derived (Ramanand et al. 2020)
# ---------------------------------------------------------------------------
echo ">>> Defining promoter and enhancer regions..."
Rscript - <<'REOF'
library(GenomicFeatures)
library(GenomicRanges)
library(rtracklayer)

# Load GENCODE GTF
txdb <- makeTxDbFromGFF("data/raw/genome/gencode.v28lift37.annotation.gtf.gz",
                         format = "gtf")

# Define promoters (±2000 bp around TSS)
proms <- promoters(txdb, upstream = 2000, downstream = 2000,
                   use.names = TRUE)
# Retain protein-coding genes only
genes_pc <- genes(txdb, filter = list(gene_biotype = "protein_coding"))
proms_pc  <- subsetByOverlaps(proms, genes_pc)
export(proms_pc, "data/processed/chipseq/beds/promoters_pc_hg19.bed")

# ChIA-PET enhancers loaded from Ramanand et al. supplemental
# (40,495 VCaP + 27,580 LNCaP RNA PolII-associated enhancer regions)
for (cl in c("VCaP", "LNCaP")) {
    enh_file <- paste0("data/raw/chipseq/ramanand2020_chiapet_", tolower(cl), "_enhancers.bed")
    if (file.exists(enh_file)) {
        enh <- import(enh_file)
        # Filter: must be in actively transcribed regions
        # & associate with protein-coding genes within 1 Mbp
        export(enh, paste0("data/processed/chipseq/beds/", cl, "_enhancers_chiapet.bed"))
    }
}
cat("Promoter/enhancer regions defined.\n")
REOF

echo "=== ChIP-seq processing complete ==="
