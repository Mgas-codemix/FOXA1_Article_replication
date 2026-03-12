#!/usr/bin/env python3
"""
Figure 1E — ChIP-seq / ATAC-seq genome browser tracks at HNRNPK locus
Visualize H3K27ac, H3K4me3, CTCF (2 replicates), FOXA1 (5 overlays),
ATAC-seq accessible regions, active FOXA1 binding sites,
and FOXA1-bound regulatory regions (chr9:86,543,823-86,879,646 in VCaP).

Uses pyGenomeTracks for publication-quality track plots.
"""
import os, subprocess, textwrap

# ---------------------------------------------------------------------------
# Genomic region of interest (from paper Figure 1E)
# ---------------------------------------------------------------------------
REGION = "chr9:86543823-86879646"
GENE   = "HNRNPK"
CELL_LINE = "VCaP"
OUT_DIR = "results/figures/figure1"
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Track configuration file for pyGenomeTracks
# ---------------------------------------------------------------------------
TRACK_CFG = f"{OUT_DIR}/1E_tracks.ini"

# Colors matching the paper
track_colors = {
    "H3K27ac":  "#E6C300",   # yellow
    "H3K4me3":  "#92C5DE",   # light blue
    "CTCF":     "#4DAF4A",   # green
    "FOXA1":    "#D6604D",   # red
    "ATAC":     "#969696",   # gray
    "binding":  "#E84393",   # pink
    "regulatory": "#E84393",
}

def bam_to_bigwig(bam, out_bw, genome_sizes="data/raw/genome/hg19.chrom.sizes"):
    """Convert BAM to normalized BigWig using deeptools bamCoverage."""
    cmd = [
        "bamCoverage",
        "-b", bam,
        "-o", out_bw,
        "--normalizeUsing", "RPKM",
        "--binSize", "10",
        "--smoothLength", "30",
        "--extendReads", "200",
        "--ignoreDuplicates",
        "-p", "4"
    ]
    subprocess.run(cmd, check=True)

# Convert all relevant BAMs to BigWig
data_tracks = {
    "H3K27ac_VCaP":  "data/processed/chipseq/alignments/VCaP_H3K27ac.bam",
    "H3K4me3_VCaP":  "data/processed/chipseq/alignments/VCaP_H3K4me3.bam",
    "CTCF_VCaP_rep1":"data/processed/chipseq/alignments/VCaP_CTCF_rep1.bam",
    "CTCF_VCaP_rep2":"data/processed/chipseq/alignments/VCaP_CTCF_rep2.bam",
    "FOXA1_VCaP_rep1":"data/processed/chipseq/alignments/VCaP_FOXA1_rep1.bam",
    "FOXA1_VCaP_rep2":"data/processed/chipseq/alignments/VCaP_FOXA1_rep2.bam",
    "FOXA1_VCaP_rep3":"data/processed/chipseq/alignments/VCaP_FOXA1_rep3.bam",
    "FOXA1_VCaP_rep4":"data/processed/chipseq/alignments/VCaP_FOXA1_rep4.bam",
    "FOXA1_VCaP_rep5":"data/processed/chipseq/alignments/VCaP_FOXA1_rep5.bam",
}

print("Converting BAMs to BigWig...")
bigwig_files = {}
for name, bam in data_tracks.items():
    if os.path.exists(bam):
        bw_path = bam.replace(".bam", "_RPKM.bw")
        if not os.path.exists(bw_path):
            bam_to_bigwig(bam, bw_path)
        bigwig_files[name] = bw_path
    else:
        print(f"  WARNING: {bam} not found, skipping")

# Build pyGenomeTracks config
cfg_lines = []

def add_bigwig(name, bw_path, color, ymax, label=None):
    label = label or name
    cfg_lines.append(textwrap.dedent(f"""
        [bigwig {name}]
        file = {bw_path}
        title = {label}
        color = {color}
        height = 1.5
        min_value = 0
        max_value = {ymax}
        number_of_bins = 700
        nans_are_zeros = True
        type = fill
    """))

def add_bed(name, bed_path, color, label=None):
    label = label or name
    cfg_lines.append(textwrap.dedent(f"""
        [bed {name}]
        file = {bed_path}
        title = {label}
        color = {color}
        height = 0.5
        display = collapsed
        border_color = none
    """))

def add_spacer():
    cfg_lines.append("[spacer]\nheight = 0.2\n")

# --- Track 1: H3K27ac ---
if "H3K27ac_VCaP" in bigwig_files:
    add_bigwig("H3K27ac", bigwig_files["H3K27ac_VCaP"],
               track_colors["H3K27ac"], ymax=0.6, label="H3K27ac")

# --- Track 2: H3K4me3 ---
if "H3K4me3_VCaP" in bigwig_files:
    add_bigwig("H3K4me3", bigwig_files["H3K4me3_VCaP"],
               track_colors["H3K4me3"], ymax=1.5, label="H3K4me3")

# --- Track 3: CTCF (2 overlaid replicates) ---
for rep in ["rep1", "rep2"]:
    key = f"CTCF_VCaP_{rep}"
    if key in bigwig_files:
        add_bigwig(f"CTCF_{rep}", bigwig_files[key],
                   track_colors["CTCF"], ymax=0.15, label=f"CTCF ({rep})")

# --- Track 4: FOXA1 (5 overlaid replicates) ---
for rep in [f"rep{i}" for i in range(1, 6)]:
    key = f"FOXA1_VCaP_{rep}"
    if key in bigwig_files:
        add_bigwig(f"FOXA1_{rep}", bigwig_files[key],
                   track_colors["FOXA1"], ymax=0.8, label=f"FOXA1 ({rep})")

add_spacer()

# --- Track 5: ATAC-seq accessible regions in primary PC ---
atac_bed = "data/processed/atac/accessible_regions_hg19.bed"
if os.path.exists(atac_bed):
    add_bed("ATAC", atac_bed, track_colors["ATAC"],
            label="Accessible regions in PC")

# --- Track 6: Active FOXA1 binding sites ---
foxa1_active_bed = f"data/processed/chipseq/beds/{CELL_LINE}_FOXA1_active_accessible.bed"
if os.path.exists(foxa1_active_bed):
    add_bed("FOXA1_binding", foxa1_active_bed, track_colors["binding"],
            label="Active FOXA1 binding")

# --- Track 7: FOXA1-bound regulatory regions (enhancers + promoters) ---
cfg_lines.append(textwrap.dedent(f"""
    [bed regulatory]
    file = data/processed/chipseq/beds/{CELL_LINE}_FOXA1_regulatory_regions.bed
    title = FOXA1-bound regulatory regions
    color = {track_colors["regulatory"]}
    color_utr = {track_colors["regulatory"]}
    height = 0.8
    display = collapsed
    labels = false
"""))

# --- Track 8: Gene annotation ---
cfg_lines.append(textwrap.dedent("""
    [genes]
    file = data/raw/genome/gencode.v28lift37.annotation.gtf.gz
    title = Genes
    height = 1.5
    color = black
    merge_transcripts = True
    labels_in_margin = True
    fontsize = 8

    [x-axis]
    fontsize = 8
"""))

# Write config
with open(TRACK_CFG, "w") as fh:
    fh.write("\n".join(cfg_lines))

# Run pyGenomeTracks
out_png = f"{OUT_DIR}/1E_chipseq_tracks_{GENE}.pdf"
cmd = [
    "pyGenomeTracks",
    "--tracks", TRACK_CFG,
    "--region", REGION,
    "--outFileName", out_png,
    "--dpi", "300",
    "--width", "20",
    "--fontSize", "8"
]
print(f"Running pyGenomeTracks for {REGION}...")
subprocess.run(cmd, check=True)
print(f"Track plot saved: {out_png}")
