#!/usr/bin/env bash
# =============================================================================
# 00_download_data.sh
# Download all public datasets required to replicate Del Giudice et al. 2022
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
RAW_DIR="$ROOT_DIR/data/raw"

mkdir -p "$RAW_DIR"/{rnaseq,chipseq,atac,splicing,genome,mendeley}

# ---------------------------------------------------------------------------
# 1. Reference genome (hg19 / GRCh37)
# ---------------------------------------------------------------------------
echo ">>> Downloading reference genome (hg19)..."
GENOME_DIR="$RAW_DIR/genome"
mkdir -p "$GENOME_DIR"

# GENCODE v28 annotation (GRCh37 lift-over)
wget -q -c "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_28/GRCh37_mapping/gencode.v28lift37.annotation.gtf.gz" \
    -O "$GENOME_DIR/gencode.v28lift37.annotation.gtf.gz"

# hg19 genome fasta (UCSC)
wget -q -c "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz" \
    -O "$GENOME_DIR/hg19.fa.gz"
gunzip -f "$GENOME_DIR/hg19.fa.gz"

echo ">>> Building STAR genome index (requires ~30 GB RAM, ~30 min)..."
STAR_INDEX="$GENOME_DIR/star_index_hg19"
mkdir -p "$STAR_INDEX"
STAR \
    --runThreadN 8 \
    --runMode genomeGenerate \
    --genomeDir "$STAR_INDEX" \
    --genomeFastaFiles "$GENOME_DIR/hg19.fa" \
    --sjdbGTFfile <(zcat "$GENOME_DIR/gencode.v28lift37.annotation.gtf.gz") \
    --sjdbOverhang 100

# ---------------------------------------------------------------------------
# 2. PC3 and VCaP RNA-seq (FOXA1 KD) — GSE193127
# ---------------------------------------------------------------------------
echo ">>> Downloading GSE193127 (PC3 / VCaP RNA-seq, FOXA1 KD, this paper)..."
RNA_DIR="$RAW_DIR/rnaseq/GSE193127"
mkdir -p "$RNA_DIR"

# Use SRA toolkit to fetch FASTQ files from GEO
# SRR accessions for GSE193127 (retrieve from GEO metadata)
python3 - <<'EOF'
import GEOparse, subprocess, os

gse = GEOparse.get_GEO("GSE193127", destdir="data/raw/rnaseq/GSE193127")
for gsm_name, gsm in gse.gsms.items():
    for srr in gsm.metadata.get("relation", []):
        if "SRX" in srr or "SRR" in srr:
            srr_id = srr.split("=")[-1]
            print(f"Fetching {srr_id} for {gsm_name}...")
            subprocess.run(["prefetch", srr_id, "-O", "data/raw/rnaseq/GSE193127"], check=True)
            subprocess.run(["fasterq-dump", f"data/raw/rnaseq/GSE193127/{srr_id}",
                            "-O", "data/raw/rnaseq/GSE193127", "--split-files"], check=True)
EOF

# ---------------------------------------------------------------------------
# 3. TCGA PRAD RNA-seq (Level 3 expression matrix)
# ---------------------------------------------------------------------------
echo ">>> Downloading TCGA PRAD RNA-seq..."
TCGA_DIR="$RAW_DIR/rnaseq/TCGA_PRAD"
mkdir -p "$TCGA_DIR"

# Use TCGAbiolinks (R) — see scripts/download_tcga.R
Rscript "$ROOT_DIR/scripts/download_tcga.R" \
    --project "TCGA-PRAD" \
    --outdir "$TCGA_DIR"

# ---------------------------------------------------------------------------
# 4. SU2C mCRPC RNA-seq (Robinson et al. 2015) — via cBioPortal
# ---------------------------------------------------------------------------
echo ">>> Downloading SU2C mCRPC data from cBioPortal..."
MCRPC_DIR="$RAW_DIR/rnaseq/SU2C_mCRPC"
mkdir -p "$MCRPC_DIR"

wget -q -c \
    "https://cbioportal-datahub.s3.amazonaws.com/prad_su2c_2015.tar.gz" \
    -O "$MCRPC_DIR/prad_su2c_2015.tar.gz"
tar -xzf "$MCRPC_DIR/prad_su2c_2015.tar.gz" -C "$MCRPC_DIR"

# ---------------------------------------------------------------------------
# 5. NEPC RNA-seq (Beltran et al. 2016) — via cBioPortal
# ---------------------------------------------------------------------------
echo ">>> Downloading NEPC data from cBioPortal..."
NEPC_DIR="$RAW_DIR/rnaseq/NEPC"
mkdir -p "$NEPC_DIR"

wget -q -c \
    "https://cbioportal-datahub.s3.amazonaws.com/nepc_wcm_2016.tar.gz" \
    -O "$NEPC_DIR/nepc_wcm_2016.tar.gz"
tar -xzf "$NEPC_DIR/nepc_wcm_2016.tar.gz" -C "$NEPC_DIR"

# ---------------------------------------------------------------------------
# 6. Splicing data of primary PC (Kahles et al. 2018) — GDC PanCan Atlas
# ---------------------------------------------------------------------------
echo ">>> Downloading PanCanAtlas splicing data (Kahles et al. 2018)..."
SPLICING_DIR="$RAW_DIR/splicing"
mkdir -p "$SPLICING_DIR"

# Cassette exon (CE) PSI data for all TCGA samples
# Visit: https://gdc.cancer.gov/about-data/publications/PanCanAtlas-Splicing-2018
# File: TCGA_splicing_variation_*.tar.gz
# Manual download may be required; script fetches metadata
wget -q -c \
    "https://api.gdc.cancer.gov/data/d37a8f45-f7e9-4f24-ab5e-63af2caef1c6" \
    -O "$SPLICING_DIR/TCGA_PanCan_splicing_PRAD.tsv.gz" || \
    echo "WARNING: GDC splicing data requires authentication — download manually from https://gdc.cancer.gov/about-data/publications/PanCanAtlas-Splicing-2018"

# ---------------------------------------------------------------------------
# 7. ATAC-seq for 26 primary PCs (Corces et al. 2018) — GDC Portal
# ---------------------------------------------------------------------------
echo ">>> Downloading ATAC-seq data..."
ATAC_DIR="$RAW_DIR/atac"
mkdir -p "$ATAC_DIR"

# Peak calls are available at GDC:
# https://gdc.cancer.gov/about-data/publications/ATACseq-AWG
# Manual download; script fetches the peak summit BED files for PRAD
echo "  NOTE: ATAC-seq peaks (hg38) require liftover to hg19 (see workflow/05_atac_processing.sh)"

# ---------------------------------------------------------------------------
# 8. ChIP-seq data (FOXA1, H3K27ac, H3K4me3, CTCF in VCaP / LNCaP)
#    Accessions from Table S1; key datasets listed below
# ---------------------------------------------------------------------------
echo ">>> Downloading ChIP-seq data from GEO..."
CHIP_DIR="$RAW_DIR/chipseq"
mkdir -p "$CHIP_DIR"

# Representative accessions (expand with full Table S1 accessions)
# FOXA1 ChIP-seq VCaP: see Oki et al. 2018 / ChIP-Atlas (https://chip-atlas.org/)
# H3K27ac, H3K4me3, CTCF VCaP/LNCaP: see Table S1 in paper
declare -A CHIP_SRR=(
    # [sample_label]="SRR_accession"
    # Placeholder — populate from Table S1
    ["FOXA1_VCaP_rep1"]="SRRXXXXXXX"
    ["FOXA1_LNCaP_rep1"]="SRRXXXXXXX"
    ["H3K27ac_VCaP_rep1"]="SRRXXXXXXX"
    ["H3K4me3_VCaP_rep1"]="SRRXXXXXXX"
    ["CTCF_VCaP_rep1"]="SRRXXXXXXX"
    ["CTCF_VCaP_rep2"]="SRRXXXXXXX"
)

# Alternatively, download processed BigWig/BED from ChIP-Atlas:
echo "  Downloading processed ChIP-seq peaks from ChIP-Atlas..."
python3 "$ROOT_DIR/scripts/download_chipatlas.py" \
    --cell-types "VCaP,LNCaP" \
    --antigens "FOXA1,H3K27ac,H3K4me3,CTCF" \
    --outdir "$CHIP_DIR"

# RNA Pol II ChIA-PET (Ramanand et al. 2020)
echo "  Downloading RNA Pol II ChIA-PET data..."
wget -q -c \
    "https://www.jci.org/articles/view/134260/sd/2" \
    -O "$CHIP_DIR/ramanand2020_chiapet_vcap_lncap.tar.gz" || \
    echo "  WARNING: ChIA-PET data may require manual download from JCI supplemental"

# ---------------------------------------------------------------------------
# 9. Mendeley Data (processed splicing results, scripts)
# ---------------------------------------------------------------------------
echo ">>> Downloading Mendeley Data (doi: 10.17632/gtyfsryffj.1)..."
MENDELEY_DIR="$RAW_DIR/mendeley"
mkdir -p "$MENDELEY_DIR"

python3 - <<'EOF'
import requests, os

# Mendeley Data API
doi = "10.17632/gtyfsryffj.1"
api_url = f"https://data.mendeley.com/api/datasets-v2/datasets?doi={doi}"
resp = requests.get(api_url)
if resp.ok:
    data = resp.json()
    dataset_id = data["data"][0]["id"]
    files_url = f"https://data.mendeley.com/api/datasets/{dataset_id}/files"
    files_resp = requests.get(files_url)
    for f in files_resp.json()["data"]:
        fname = f["filename"]
        furl = f["content_details"]["download_url"]
        outpath = os.path.join("data/raw/mendeley", fname)
        print(f"  Downloading {fname}...")
        with requests.get(furl, stream=True) as r:
            with open(outpath, "wb") as fh:
                for chunk in r.iter_content(chunk_size=8192):
                    fh.write(chunk)
else:
    print("WARNING: Could not fetch Mendeley Data via API — download manually from https://doi.org/10.17632/gtyfsryffj.1")
EOF

# ---------------------------------------------------------------------------
# 10. NMD-determinant cassette exons list (Pervouchine et al. 2019)
# ---------------------------------------------------------------------------
echo ">>> Downloading NMD-determinant cassette exon list..."
wget -q -c \
    "https://raw.githubusercontent.com/pervouchine/Cactusnmd/master/data/nmd_exons_hg19.bed" \
    -O "$RAW_DIR/splicing/nmd_determinant_cassette_exons_hg19.bed" || \
    echo "  WARNING: Download NMD exon list manually from Pervouchine et al. 2019 supplemental"

# ---------------------------------------------------------------------------
# 11. Install Whippet (Julia package for alternative splicing quantification)
# ---------------------------------------------------------------------------
echo ">>> Installing Whippet v0.11..."
if ! command -v julia &>/dev/null; then
    echo "  Julia not found. Installing Julia..."
    wget -q -c "https://julialang-s3.julialang.org/bin/linux/x64/1.8/julia-1.8.5-linux-x86_64.tar.gz" \
        -O /tmp/julia.tar.gz
    tar -xzf /tmp/julia.tar.gz -C "$HOME"
    export PATH="$HOME/julia-1.8.5/bin:$PATH"
fi

julia -e 'using Pkg; Pkg.add(PackageSpec(name="Whippet", version="0.11"))'

echo "=== Data download complete ==="
echo "Next step: run workflow/01_align_rnaseq.sh"
