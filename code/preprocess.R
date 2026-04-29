#!/usr/bin/env Rscript

# Install VariantAnnotation if not present (Bioconductor package)
# if (!require("VariantAnnotation", quietly = TRUE)) {
#   message("Installing VariantAnnotation...")
#   if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
#   BiocManager::install("VariantAnnotation", ask = FALSE, update = FALSE)
# }

cat("[1/6] Loading R packages...\n")
suppressPackageStartupMessages({
  library(VariantAnnotation); library(arrow); library(digest); library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
input_vcf <- args[1]
stopifnot(file.exists(input_vcf))

snpeff_jar  <- "/data/snpeff/snpEff.jar"
snpeff_data <- "/data/snpeff/data"
ref_fasta   <- list.files("/data/reference", pattern = "\\.fa$|\\.fasta$", full.names = TRUE)[1]
stopifnot(file.exists(snpeff_jar), !is.na(ref_fasta), file.exists(paste0(ref_fasta, ".fai")))
dir.create("/results", showWarnings = FALSE)

cat(sprintf("[2/6] Running SnpEff annotation (GRCh38.105) on %s...\n", basename(input_vcf)))
# --- SnpEff ---
annotated <- tempfile(fileext = ".vcf")
snpeff_log <- tempfile()
status <- system2("java",
  c("-Xmx8g", "-jar", snpeff_jar, "-dataDir", snpeff_data, "GRCh38.105", input_vcf),
  stdout = annotated, stderr = snpeff_log)
if (status != 0 || !file.exists(annotated) || file.size(annotated) == 0) {
  cat(readLines(snpeff_log), sep = "\n"); stop("SnpEff failed")
}
cat("      SnpEff complete.\n")

cat("[3/6] Parsing annotated VCF with VariantAnnotation...\n")
# --- Parse ---
vcf <- readVcf(annotated, genome = ref_fasta)
geno_list <- geno(vcf)
n_samples <- if ("GT" %in% names(geno_list)) ncol(geno_list$GT) else 0L
cat(sprintf("      Loaded %d variants, %d samples.\n", nrow(vcf), n_samples))

cat("[4/6] Extracting variant fields and parsing top-impact annotations...\n")

df <- data.frame(
  CHROM = as.character(seqnames(vcf)), POS = start(vcf), ID = names(vcf),
  REF = as.character(ref(vcf)),
  ALT = vapply(alt(vcf), function(x) paste(as.character(x), collapse = ","), character(1)),
  QUAL = qual(vcf), FILTER = sapply(filt(vcf), paste, collapse = ","),
  stringsAsFactors = FALSE
)
info_fields <- info(vcf)
# Convert list-type INFO fields to simple vectors for Parquet compatibility
for (k in c("AF","AC","AN")) {
  if (k %in% names(info_fields)) {
    val <- info_fields[[k]]
    df[[k]] <- if (is(val, "CompressedNumericList") || is.list(val)) {
      vapply(val, function(x) if (length(x) > 0) x[1] else NA_real_, numeric(1))
    } else {
      as.numeric(val)
    }
  }
}
if ("DP" %in% names(geno_list)) df$mean_DP <- rowMeans(geno_list$DP, na.rm = TRUE)
if ("GQ" %in% names(geno_list)) df$mean_GQ <- rowMeans(geno_list$GQ, na.rm = TRUE)

# Most-severe SnpEff annotation per variant
if ("ANN" %in% names(info_fields)) {
  rank <- c(HIGH=4, MODERATE=3, LOW=2, MODIFIER=1)
  pick <- function(s) {
    if (is.null(s) || is.na(s) || s == "") return(rep(NA_character_, 7))
    parts <- lapply(strsplit(s, ",")[[1]], function(a) strsplit(a, "\\|")[[1]])
    impacts <- sapply(parts, function(p) if (length(p) >= 3) p[3] else NA)
    r <- rank[impacts]; r[is.na(r)] <- 0
    top <- parts[[which.max(r)]]
    g <- function(i) if (length(top) >= i) top[i] else NA_character_
    c(Effect=g(2), Impact=g(3), Gene_Name=g(4), Gene_ID=g(5),
      Transcript_ID=g(7), HGVS_c=g(10), HGVS_p=g(11))
  }
  ann_strings <- vapply(info_fields$ANN, function(x) paste(x, collapse = ","), character(1))
  parsed <- t(vapply(ann_strings, pick, character(7)))
  for (col in colnames(parsed)) df[[col]] <- parsed[, col]
}
cat(sprintf("      Parsed %d unique genes.\n", length(unique(na.omit(df$Gene_Name)))))

cat("[5/6] Writing outputs to /results/...\n")
cat("[5/6] Writing outputs to /results/...\n")
# --- Outputs ---
write_parquet(df, "/results/variants.parquet")
cat("      - variants.parquet\n")

saveRDS(sort(unique(na.omit(df$Gene_Name))), "/results/genes.rds")
cat("      - genes.rds\n")

system2("bgzip", c("-c", annotated), stdout = "/results/annotated.vcf.gz")
cat("      - annotated.vcf.gz\n")

system2("tabix", c("-p", "vcf", "/results/annotated.vcf.gz"))
cat("      - annotated.vcf.gz.tbi\n")

write_json(list(
  source_vcf = basename(input_vcf),
  source_sha256 = digest(input_vcf, algo = "sha256", file = TRUE),
  n_variants = nrow(df), n_samples = n_samples,
  snpeff_db = "GRCh38.105",
  reference_fasta = basename(ref_fasta),
  processed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
), "/results/vcf_meta.json", pretty = TRUE, auto_unbox = TRUE)
cat("      - vcf_meta.json\n")

cat(sprintf("[6/6] Complete! Processed %d variants from %d samples.\n", nrow(df), n_samples))
