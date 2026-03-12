#!/usr/bin/env bash
# =============================================================================
# 01_align_rnaseq.sh
# Align RNA-seq reads with STAR v2.7.3a (Del Giudice et al. 2022)
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RAW_DIR="$ROOT_DIR/data/raw/rnaseq/GSE193127"
OUT_DIR="$ROOT_DIR/data/processed/alignments"
GENOME_DIR="$ROOT_DIR/data/raw/genome"
STAR_INDEX="$GENOME_DIR/star_index_hg19"
GTF="$GENOME_DIR/gencode.v28lift37.annotation.gtf.gz"
THREADS=8

mkdir -p "$OUT_DIR"

# Sample sheet: sample_name   fastq_R1   fastq_R2
# Auto-detect paired-end FASTQ files from GSE193127 directory
declare -A SAMPLES
while IFS=$'\t' read -r sample r1 r2; do
    SAMPLES["$sample"]="$r1:$r2"
done < <(python3 - <<'EOF'
import os, re
raw = "data/raw/rnaseq/GSE193127"
files = sorted(os.listdir(raw))
r1s = [f for f in files if "_1.fastq.gz" in f or "_R1_" in f]
for r1 in r1s:
    r2 = r1.replace("_1.fastq", "_2.fastq").replace("_R1_", "_R2_")
    sample = re.sub(r"_[12]\.fastq\.gz|_R[12]_.*\.fastq\.gz", "", r1)
    if os.path.exists(os.path.join(raw, r2)):
        print(f"{sample}\t{os.path.join(raw, r1)}\t{os.path.join(raw, r2)}")
    else:
        print(f"{sample}\t{os.path.join(raw, r1)}\t")
EOF
)

# STAR alignment loop
for SAMPLE in "${!SAMPLES[@]}"; do
    IFS=':' read -r R1 R2 <<< "${SAMPLES[$SAMPLE]}"
    SAMPLE_OUT="$OUT_DIR/$SAMPLE"
    mkdir -p "$SAMPLE_OUT"

    echo ">>> Aligning $SAMPLE..."

    STAR_ARGS=(
        --runThreadN "$THREADS"
        --genomeDir "$STAR_INDEX"
        --readFilesIn "$R1"
        --readFilesCommand zcat
        --outSAMtype BAM SortedByCoordinate
        --outSAMstrandField intronMotif
        --outSAMattributes NH HI NM MD
        --outFilterMultimapNmax 1
        --outFilterMismatchNmax 5
        --alignIntronMin 20
        --alignIntronMax 1000000
        --alignMatesGapMax 1000000
        --sjdbGTFfile <(zcat "$GTF")
        --outFileNamePrefix "$SAMPLE_OUT/"
        --outBAMsortingThreadN "$THREADS"
    )

    # Add R2 if paired-end
    if [[ -n "$R2" ]]; then
        STAR_ARGS[5]="$R1 $R2"
    fi

    STAR "${STAR_ARGS[@]}"

    # Index BAM
    samtools index "$SAMPLE_OUT/Aligned.sortedByCoord.out.bam"
    echo "  Done: $SAMPLE_OUT/Aligned.sortedByCoord.out.bam"
done

echo "=== Alignment complete ==="
echo "Next step: run workflow/02_quantify_expression.sh"
