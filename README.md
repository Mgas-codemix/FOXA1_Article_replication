# FOXA1 Regulates Alternative Splicing in Prostate Cancer
### Code repository for replicating figures in Del Giudice et al., *Cell Reports* 2022

> **Citation:** Del Giudice M, Foster JG, Peirone S, ..., Rajan P, Cereda M.
> *FOXA1 regulates alternative splicing in prostate cancer.*
> Cell Reports **40**, 111404 (2022). https://doi.org/10.1016/j.celrep.2022.111404

---

## Overview

This repository provides fully documented scripts to replicate all six main figures, covering:

| Figure | Analysis |
|--------|----------|
| **1** | FOXA1 transcriptionally controls splicing-related genes (SRGs) in prostate cancer |
| **2** | FOXA1 calibrates the AS equilibrium toward dominant isoforms |
| **3** | FOXA1 controls NMD-determinant exons |
| **4** | Exon silencing via *trans*-acting factors in an exon-definition mechanism |
| **5** | FOXA1-regulated NMD-determinant exons predict patient prognosis |
| **6** | FLNA exon 30 promotes PC cell growth and is controlled by SRSF1 |

---

## Repository Structure

```
foxa1_splicing_repo/
├── README.md
├── environment.yml            # Conda environment (Python + R)
├── run_all.sh                 # Master pipeline script
├── config/
│   └── config.yaml            # All paths, accessions, parameters
├── workflow/
│   ├── 00_download_data.sh    # Fetch all public datasets
│   ├── 01_align_rnaseq.sh     # STAR v2.7.3a alignment
│   ├── 02_quantify_expression.sh  # featureCounts
│   ├── 03_alternative_splicing.sh # Whippet v0.11 + PanCan Atlas
│   ├── 04_chipseq_processing.sh   # Peak calling (MACS2) + annotation
│   └── 05_atac_processing.sh      # hg38→hg19 liftover, accessible regions
├── scripts/
│   ├── utils.R                # Shared R functions (relaimpo, themes, I/O)
│   ├── utils.py               # Shared Python utilities
│   ├── install_packages.R     # R package installer
│   ├── download_tcga.R        # TCGAbiolinks download helper
│   └── parse_pancan_splicing.py  # Parse PanCanAtlas PSI matrices
├── analysis/
│   ├── figure1/
│   │   ├── 1A_relaimpo_covariance.R    # Multivariable covariance (relaimpo)
│   │   ├── 1B_chipseq_enrichment.R    # TF binding enrichment at SRGs
│   │   ├── 1C_DE_SRGs_venn.R          # DE SRGs + FOXA1 binding Venn
│   │   ├── 1D_DESeq2_barplots.R       # FC bar plots (DESeq2)
│   │   └── 1E_chipseq_tracks.py       # Genome browser tracks (pyGenomeTracks)
│   ├── figure2/
│   │   ├── 2A_phase_space.R           # μ vs σ PSI phase space
│   │   ├── 2B_cumulative_distributions.R  # CDF + Monte Carlo (primary PC)
│   │   └── 2CDE_celllines_ORA.R       # CDFs for cell lines + ORA
│   ├── figure3/
│   │   └── 3BC_NMD_exons.R            # NMD-determinant CE proportions
│   ├── figure4/
│   │   ├── 4AB_exon_features.R        # Length, conservation (PhyloP)
│   │   ├── 4C_SACS_enrichment.R       # Chromatin signature enrichment
│   │   ├── 4D_splicing_maps.py        # RNAmotifs splicing maps
│   │   └── 4E_tetramer_heatmap.R      # Tetramer × SRG matching scores
│   ├── figure5/
│   │   ├── 5AC_survival_KM.R          # KM plots (cumulative + individual)
│   │   └── 5EFG_FLNA_survival.R       # FLNA ex.30 prognosis + ddPCR
│   └── figure6/
│       └── 6ABCEF_FLNA_SRSF1.R       # Cell growth, SRSF1 covariance, KD
├── data/
│   ├── raw/                   # Downloaded datasets (not tracked by git)
│   └── processed/             # Intermediate files
└── results/
    └── figures/               # Output PDFs (one per figure panel)
```

---

## Quick Start

### 0. Clone the repository

```bash
git clone https://github.com/Mgas-codemix/FOXA1_Article_replication.git
cd FOXA1_Article_replication
```

### 1. Set up the environment

```bash
conda env create -f environment.yml
conda activate foxa1_splicing
Rscript scripts/install_packages.R
```

### 2. Download all public data

```bash
bash workflow/00_download_data.sh
```

> **Note:** Some datasets require manual download:
> - TCGA PRAD splicing data from [GDC PanCan Atlas](https://gdc.cancer.gov/about-data/publications/PanCanAtlas-Splicing-2018)
> - ATAC-seq peaks from [GDC ATAC-seq AWG](https://gdc.cancer.gov/about-data/publications/ATACseq-AWG)
> - Processed results and scripts from [Mendeley Data](https://doi.org/10.17632/gtyfsryffj.1)
> - ChIP-seq accessions: see Table S1 in the paper

### 3. Run the full pipeline

```bash
bash run_all.sh
```

Or run individual figures:

```bash
bash run_all.sh --skip-download --figures 1,5
Rscript analysis/figure5/5AC_survival_KM.R
```

---

## Data Sources

| Dataset | Accession | Description |
|---------|-----------|-------------|
| PC3 + VCaP RNA-seq (FOXA1 KD) | [GSE193127](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193127) | This paper |
| TCGA PRAD RNA-seq | [GDC portal](https://tcga-data.nci.nih.gov/tcga/dataAccessMatrix.htm) | 409 primary PCs |
| SU2C mCRPC RNA-seq | [cBioPortal: prad_su2c_2015](https://www.cbioportal.org/study/summary?id=prad_su2c_2015) | Robinson et al. 2015 |
| NEPC RNA-seq | [cBioPortal: nepc_wcm_2016](https://www.cbioportal.org/study/summary?id=nepc_wcm_2016) | Beltran et al. 2016 |
| Splicing data (primary PC) | [GDC PanCan Atlas](https://gdc.cancer.gov/about-data/publications/PanCanAtlas-Splicing-2018) | Kahles et al. 2018 |
| ATAC-seq (26 primary PCs) | [GDC ATAC-seq AWG](https://gdc.cancer.gov/about-data/publications/ATACseq-AWG) | Corces et al. 2018 |
| RNA PolII ChIA-PET | [JCI 134260](https://www.jci.org/articles/view/134260/sd/2) | Ramanand et al. 2020 |
| ChIP-seq (FOXA1/H3K27ac/H3K4me3/CTCF) | GEO (see Table S1) | Various |
| Processed results + scripts | [Mendeley: 10.17632/gtyfsryffj.1](https://doi.org/10.17632/gtyfsryffj.1) | This paper |

---

## Key Software Versions

| Tool | Version | Purpose |
|------|---------|---------|
| STAR | 2.7.3a | RNA-seq alignment |
| featureCounts (Subread) | 2.0.0 | Gene-level quantification |
| Whippet | 0.11 | Alternative splicing quantification |
| BEDTools | 2.29.2 | Genomic interval operations |
| R | 4.2 | Statistical analysis |
| DESeq2 | 1.30.1 | Differential expression |
| edgeR | 3.32.1 | Differential expression |
| relaimpo | 2.2-5 | Relative importance / LMG method |
| clusterProfiler | 3.18.1 | Over-representation analysis |
| survival | 3.2-11 | Cox PH + Kaplan-Meier |
| pyGenomeTracks | — | Genome browser track plots |
| RNAmotifs | — | RNA motif enrichment |
| MACRO-APE | — | Motif matching to RBP consensus |

---

## Analysis Notes

### Figures 1A / 5D / 6B — Multivariable covariance (relaimpo)
- Predictors are Yeo-Johnson transformed, mean-centred, and scaled (using `caret::preProcess`)
- Relative importance computed with `relaimpo::calc.relimp(type = "lmg")`
- Bootstrap CIs use 1,000 iterations (`b = 1000`)

### Figure 2B — Monte Carlo simulations
- 1,000 Monte Carlo iterations generate the null distribution of expected exon counts
- Empirical binomial test: two-tailed exact test (p < 0.01 `**`, p < 0.001 `***`)

### Figure 1C — DE SRGs
- KS test + 10,000 Monte Carlo iterations for empirical p-values
- Parallel DESeq2 + edgeR for cell line data
- Significance: FDR ≤ 0.01, |log₂FC| ≥ 0.2

### Figure 5 — Survival analysis
- Univariate Cox PH (`survival::coxph`); log-rank test for KM plots
- FDR correction: BH method across all tested exons
- Optimal PSI cutpoint via maximally selected rank statistics (`survminer::surv_cutpoint`)

---

## Reproducibility

- All random seeds are set to `42`
- Intermediate files are saved to `data/processed/` at each step
- Pre-computed Mendeley results can be used to skip compute-intensive steps
- Run `bash run_all.sh --skip-download` if data is already downloaded

---

## License

Scripts in this repository are released under the **MIT License**.
All data accessions are publicly available under their respective repository terms.

---

## Contact

For questions about this replication repository, refer to the original paper's
lead contact: **Prof. Matteo Cereda** — matteo.cereda1@unimi.it
