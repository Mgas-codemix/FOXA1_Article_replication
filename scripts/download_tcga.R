#!/usr/bin/env Rscript
# =============================================================================
# download_tcga.R
# Download TCGA-PRAD RNA-seq expression data via TCGAbiolinks
# =============================================================================
suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(SummarizedExperiment)
  library(optparse)
})

option_list <- list(
  make_option("--project", type = "character", default = "TCGA-PRAD"),
  make_option("--outdir",  type = "character", default = "data/raw/rnaseq/TCGA_PRAD")
)
opt <- parse_args(OptionParser(option_list = option_list))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

message(">>> Querying TCGA GDC for ", opt$project, "...")

# Query: HTSeq - FPKM (Level 3, harmonized to hg38; paper uses Level 3 TPM)
query <- GDCquery(
  project      = opt$project,
  data.category = "Transcriptome Profiling",
  data.type    = "Gene Expression Quantification",
  workflow.type = "STAR - Counts"
)

GDCdownload(query, method = "api", files.per.chunk = 10,
            directory = opt$outdir)

se <- GDCprepare(query, directory = opt$outdir)

# Extract count matrix and clinical data
counts <- assay(se, "unstranded")
tpm    <- assay(se, "tpm_unstrand")
clinical <- as.data.frame(colData(se))

write.csv(counts,   file.path(opt$outdir, "TCGA_PRAD_raw_counts.csv"))
write.csv(tpm,      file.path(opt$outdir, "TCGA_PRAD_TPM.csv"))
write.csv(clinical, file.path(opt$outdir, "TCGA_PRAD_clinical.csv"))

message("Downloaded: ", ncol(counts), " samples, ", nrow(counts), " genes")
message("Saved to: ", opt$outdir)
