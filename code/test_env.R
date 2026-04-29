#!/usr/bin/env Rscript
# Simple environment check - caches Docker image

# Install VariantAnnotation if needed
if (!require("VariantAnnotation", quietly = TRUE)) {
  cat("Installing VariantAnnotation...\n")
  if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
  BiocManager::install("VariantAnnotation", ask = FALSE, update = FALSE)
}

suppressPackageStartupMessages({
  library(VariantAnnotation)
  library(arrow)
  library(digest)
  library(jsonlite)
})

cat("✓ All packages loaded\n")
cat("✓ VariantAnnotation version:", as.character(packageVersion("VariantAnnotation")), "\n")
cat("✓ Arrow version:", as.character(packageVersion("arrow")), "\n")

# Quick file checks
snpeff_jar <- "/data/snpeff/snpEff.jar"
if (file.exists(snpeff_jar)) {
  cat("✓ SnpEff jar found\n")
} else {
  stop("✗ SnpEff jar not found")
}

ref_fasta <- list.files("/data/reference", pattern = "\\.fa$|\\.fasta$", full.names = TRUE)[1]
if (!is.na(ref_fasta) && file.exists(ref_fasta)) {
  cat("✓ Reference genome found:", basename(ref_fasta), "\n")
} else {
  stop("✗ Reference genome not found")
}

vcf_file <- Sys.glob("/data/test_vcf/**/*.vcf.gz")[1]
if (!is.na(vcf_file) && file.exists(vcf_file)) {
  cat("✓ Test VCF found:", basename(vcf_file), "\n")
} else {
  stop("✗ Test VCF not found")
}

cat("\n✅ Environment check PASSED\n")
