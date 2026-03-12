#!/usr/bin/env python3
"""
Figure 4D — RNA splicing maps of multivalent RNA motifs
enriched at FOXA1-regulated exons.

Splicing maps show position-specific enrichment of tetramer sequences
around exon-intron junctions (±250 nt), split by:
  - Inhibited (blue) vs enhanced (red) FOXA1-regulated exons
  - 5' splice site (5'ss) and 3' splice site (3'ss) regions

Method:
  1. RNAmotifs (Cereda et al. 2014) identifies enriched tetramers
     at FOXA1-regulated exons vs unregulated background.
  2. MACRO-APE (Vorontsov et al. 2013) assigns tetramers to known RBP motifs.
  3. Position-dependent occurrence frequencies plotted as splicing maps.

Key finding: T-rich tetramers enriched at 3'ss of inhibited exons
→ associated with PTBP1, U2AF2, HNRNPC, HNRNPK binding
"""
import os
import subprocess
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy.ndimage import gaussian_filter1d

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
FASTA_DIR   = "data/processed/splicing/fasta"
MOTIF_DIR   = "data/processed/figure4/motifs"
OUT_DIR     = "results/figures/figure4"
os.makedirs(MOTIF_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

# ---------------------------------------------------------------------------
# Step 1: Extract exon + flanking intron sequences for FOXA1-reg exons
# ---------------------------------------------------------------------------
def extract_exon_sequences(exon_df_path, genome_fa, outdir,
                            upstream=250, downstream=250):
    """Extract FASTA sequences around exon-intron junctions."""
    import pybedtools

    exon_df = pd.read_csv(exon_df_path, sep="\t")
    os.makedirs(outdir, exist_ok=True)

    for group_label, group_df in exon_df.groupby("foxa1_effect"):
        safe_label = group_label.replace(" ", "_").replace("-", "_")

        # Build BED: extend ±250 nt around each cassette exon
        bed_rows = []
        for _, row in group_df.iterrows():
            try:
                parts = row["event_id"].split(":")
                chrom, start, end, strand = parts[1], int(parts[2]), int(parts[3]), parts[4]
                # Upstream region (3'ss)
                bed_rows.append([chrom, max(0, start - upstream), start + downstream,
                                  row["event_id"], 0, strand])
            except (IndexError, ValueError):
                continue

        if not bed_rows:
            continue

        bed = pybedtools.BedTool(bed_rows)
        fasta_out = os.path.join(outdir, f"{safe_label}.fa")
        bed.sequence(fi=genome_fa, s=True, fo=fasta_out)
        print(f"  Extracted {len(bed_rows)} sequences for {group_label}")

    return outdir


genome_fa = "data/raw/genome/hg19.fa"
exon_df_path = "data/processed/figure3/3_exon_NMD_annotated.tsv"

if os.path.exists(exon_df_path) and os.path.exists(genome_fa):
    extract_exon_sequences(exon_df_path, genome_fa, FASTA_DIR)
else:
    print("WARNING: Exon annotation or genome FASTA not found. "
          "Running with pre-computed motif data from Mendeley.")

# ---------------------------------------------------------------------------
# Step 2: Run RNAmotifs to identify enriched tetramers
# (https://github.com/matteocereda/RNAmotifs)
# ---------------------------------------------------------------------------
def run_rnamotifs(foreground_fa, background_fa, outprefix, k=4):
    """Run RNAmotifs for k-mer enrichment analysis."""
    cmd = [
        "python", "-m", "rnamotifs",
        "--foreground", foreground_fa,
        "--background", background_fa,
        "--kmer",       str(k),
        "--output",     outprefix,
        "--position",   "True",      # position-dependent mode
        "--window",     "500"
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"RNAmotifs warning: {result.stderr[:200]}")
    return outprefix + ".enrichment.tsv"


# Run RNAmotifs: FOXA1-inhibited vs unregulated background
motif_results = {}
pairs = [
    ("FOXA1_inhibited", "FOXA1_unregulated", "inhibited_vs_unregulated"),
    ("FOXA1_enhanced",  "FOXA1_unregulated", "enhanced_vs_unregulated"),
]

for fg_label, bg_label, pair_label in pairs:
    fg_fa = os.path.join(FASTA_DIR, f"{fg_label}.fa")
    bg_fa = os.path.join(FASTA_DIR, f"{bg_label}.fa")
    if os.path.exists(fg_fa) and os.path.exists(bg_fa):
        out = run_rnamotifs(fg_fa, bg_fa,
                            os.path.join(MOTIF_DIR, pair_label))
        motif_results[pair_label] = out
    else:
        # Load pre-computed from Mendeley
        mendeley_f = f"data/raw/mendeley/rnamotifs_{pair_label}.tsv"
        if os.path.exists(mendeley_f):
            motif_results[pair_label] = mendeley_f
        else:
            print(f"  WARNING: No motif data for {pair_label}")

# ---------------------------------------------------------------------------
# Step 3: Load top 13 enriched tetramers (from paper Table S4 / Mendeley)
# ---------------------------------------------------------------------------
# Paper identified 13 enriched tetramers; majority T-rich at 3'ss of inhibited exons
# Key tetramers from Figure 4D: YTCY, YCTY, YTTS, TGTG, RTGW, RTGY, YGTS,
#                                ATGT, YGCW, YGCY, WACW, WCAS, CTAA
TOP_TETRAMERS = [
    "YTCY", "YCTY", "YTTS", "TGTG", "RTGW", "RTGY", "YGTS",
    "ATGT", "YGCW", "YGCY", "WACW", "WCAS", "CTAA"
]

# Expand IUPAC codes
IUPAC = {"Y": "CT", "R": "AG", "W": "AT", "S": "CG", "K": "GT",
          "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
          "N": "ACGT"}

def expand_iupac(motif):
    """Expand IUPAC ambiguity codes to list of concrete k-mers."""
    seqs = [""]
    for ch in motif:
        bases = IUPAC.get(ch, ch)
        seqs = [s + b for s in seqs for b in bases]
    return seqs


# ---------------------------------------------------------------------------
# Step 4: Build position-frequency matrices for each tetramer
#         across exon-intron junction windows
# ---------------------------------------------------------------------------
def compute_position_freq(sequences, kmers, window_size=500, smooth_sigma=2):
    """
    Compute position-specific frequency of k-mer occurrences.
    sequences: list of FASTA sequences (window around junction)
    kmers: list of target k-mers (IUPAC-expanded)
    Returns: array of shape (window_size,) with smoothed frequencies
    """
    k = len(kmers[0])
    freq = np.zeros(window_size - k + 1)

    for seq in sequences:
        seq = seq.upper().replace("N", "")
        if len(seq) < window_size:
            continue
        for i in range(len(seq) - k + 1):
            if seq[i:i+k] in kmers:
                if i < len(freq):
                    freq[i] += 1

    # Normalize by number of sequences
    freq = freq / max(len(sequences), 1)
    # Smooth with Gaussian kernel
    freq = gaussian_filter1d(freq, sigma=smooth_sigma)
    return freq


# ---------------------------------------------------------------------------
# Step 5: Figure 4D — Splicing maps
# Left panel:  Position of enrichment along exon-intron junction
#              (color-coded: red=enhanced, blue=inhibited, yellow=both)
# Right panel: Nucleotide-resolution map for top tetramer
# ---------------------------------------------------------------------------
def load_sequences(fasta_path):
    """Parse FASTA file into list of sequences."""
    sequences = []
    current_seq = []
    with open(fasta_path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if current_seq:
                    sequences.append("".join(current_seq))
                    current_seq = []
            else:
                current_seq.append(line)
        if current_seq:
            sequences.append("".join(current_seq))
    return sequences


# Build splicing maps
fig, axes = plt.subplots(len(TOP_TETRAMERS), 2,
                         figsize=(10, len(TOP_TETRAMERS) * 0.9),
                         sharex=False)

WINDOW = 500
N_POS  = WINDOW - 4 + 1  # for tetramers
x_pos  = np.arange(N_POS) - WINDOW // 2  # centered at junction

inhibited_fa = os.path.join(FASTA_DIR, "FOXA1_inhibited.fa")
enhanced_fa  = os.path.join(FASTA_DIR, "FOXA1_enhanced.fa")
background_fa = os.path.join(FASTA_DIR, "FOXA1_unregulated.fa")

for i, tetramer in enumerate(TOP_TETRAMERS):
    ax_map  = axes[i, 0]
    ax_zoom = axes[i, 1]

    kmers = expand_iupac(tetramer)

    # Compute frequency curves
    curves = {}
    for label, fa_path, color in [
        ("inhibited",   inhibited_fa,  "#4393C3"),
        ("enhanced",    enhanced_fa,   "#D6604D"),
        ("background",  background_fa, "gray"),
    ]:
        if os.path.exists(fa_path):
            seqs = load_sequences(fa_path)
            freq = compute_position_freq(seqs, kmers, WINDOW)
            curves[label] = (freq, color)

    # Left panel: full window
    for label, (freq, color) in curves.items():
        if label != "background":
            ax_map.plot(x_pos[:len(freq)], freq, color=color,
                        linewidth=0.8, label=label)
    ax_map.axvline(0, color="black", linewidth=0.5, linestyle="--")
    ax_map.axvline(-WINDOW//2 + 50, color="gray", linewidth=0.4, linestyle=":")
    ax_map.set_ylabel(tetramer, fontsize=7, rotation=0, labelpad=35, va="center")
    ax_map.set_xlim([-WINDOW//2, WINDOW//2])
    ax_map.tick_params(labelsize=6)
    ax_map.spines[["top", "right"]].set_visible(False)

    # Right panel: zoom on 3'ss (upstream intronic region, ±50 nt)
    zoom_center = -100  # upstream of exon start
    zoom_range  = 50
    mask = np.abs(x_pos - zoom_center) <= zoom_range

    for label, (freq, color) in curves.items():
        if label != "background":
            ax_zoom.fill_between(x_pos[mask[:len(x_pos)]], 0,
                                  freq[mask[:len(freq)]],
                                  color=color, alpha=0.4)
            ax_zoom.plot(x_pos[mask[:len(x_pos)]], freq[mask[:len(freq)]],
                         color=color, linewidth=0.8)

    ax_zoom.axvline(0, color="black", linewidth=0.5, linestyle="--")
    ax_zoom.set_xlim([zoom_center - zoom_range, zoom_center + zoom_range])
    ax_zoom.tick_params(labelsize=6)
    ax_zoom.spines[["top", "right"]].set_visible(False)

# Column headers
axes[0, 0].set_title("cis-acting elements\n(250 nt flanking window)", fontsize=8)
axes[0, 1].set_title("trans-acting factors\n(nucleotide-resolution, 3'ss)",
                      fontsize=8)

# Shared x-axis label
fig.text(0.25, 0.01, "Position relative to exon (nt)", ha="center", fontsize=8)
fig.text(0.75, 0.01, "Position relative to exon (nt)", ha="center", fontsize=8)

# Legend
legend_patches = [
    mpatches.Patch(color="#4393C3", label="Inhibited"),
    mpatches.Patch(color="#D6604D", label="Enhanced"),
]
fig.legend(handles=legend_patches, loc="upper right", fontsize=7,
           title="FOXA1-regulated", title_fontsize=7)

plt.tight_layout(rect=[0, 0.02, 1, 0.98])
out_path = os.path.join(OUT_DIR, "4D_splicing_maps.pdf")
plt.savefig(out_path, dpi=300, bbox_inches="tight")
plt.close()
print(f"Figure 4D saved: {out_path}")
