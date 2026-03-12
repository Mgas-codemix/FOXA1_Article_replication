#!/usr/bin/env bash
# =============================================================================
# 02_quantify_expression.sh
# Gene-level read counting with featureCounts (Subread v2.0.0)
# =============================================================================
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ALIGN_DIR="$ROOT_DIR/data/processed/alignments"
OUT_DIR="$ROOT_DIR/data/processed/counts"
GTF="$ROOT_DIR/data/raw/genome/gencode.v28lift37.annotation.gtf.gz"
THREADS=8

mkdir -p "$OUT_DIR"

# Collect all aligned BAM files
BAM_FILES=()
SAMPLE_NAMES=()
for bam in "$ALIGN_DIR"/*/Aligned.sortedByCoord.out.bam; do
    BAM_FILES+=("$bam")
    SAMPLE_NAMES+=("$(basename "$(dirname "$bam")")")
done

echo ">>> Running featureCounts on ${#BAM_FILES[@]} samples..."

featureCounts \
    -T "$THREADS" \
    -a <(zcat "$GTF") \
    -o "$OUT_DIR/gene_counts_all_samples.txt" \
    -s 0 \
    -p \
    --countReadPairs \
    -B \
    -C \
    "${BAM_FILES[@]}"

# Tidy up output: extract count matrix only
python3 - <<'EOF'
import pandas as pd

df = pd.read_csv("data/processed/counts/gene_counts_all_samples.txt",
                 sep="\t", comment="#")
# Rename BAM columns to sample names
bam_cols = [c for c in df.columns if c.endswith(".bam")]
df = df[["Geneid"] + bam_cols]
df.columns = ["gene_id"] + [c.split("/")[-2] for c in bam_cols]
df.to_csv("data/processed/counts/gene_count_matrix.tsv", sep="\t", index=False)
print(f"Count matrix saved: {df.shape[0]} genes x {df.shape[1]-1} samples")
EOF

echo "=== Quantification complete ==="
echo "Output: data/processed/counts/gene_count_matrix.tsv"
echo "Next step: run workflow/03_alternative_splicing.sh"
