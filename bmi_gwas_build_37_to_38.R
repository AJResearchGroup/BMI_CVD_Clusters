# Setup
#install.packages("BiocManager")
#BiocManager::install("gwascat")

# BiocManager::install(c(
#   "GenomicRanges",
#   "rtracklayer",
#   "Homo.sapiens",
#   "BiocGenerics",
#   "liftOver",
#   "GenomeInfoDb"
# ))


suppressPackageStartupMessages({
  library(gwascat)
  library(GenomicRanges)
  library(rtracklayer)
  library(Homo.sapiens)
  library(BiocGenerics)
  library(liftOver)
  library(GenomeInfoDb)
  library(writexl)
})
library(data.table)

# Load data
bmi_gwas <- fread("~/Documents/IGP research assistant position/New CVD project/GWASs/GT_FN_lifted_META_Clumped_annotated.rds")
head(bmi_gwas)
str(bmi_gwas)

# Download and import the hg19 → hg38 chain file
if (!file.exists("hg19ToHg38.over.chain")) {
  download.file(
    "http://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz",
    destfile = "hg19ToHg38.over.chain.gz"
  )
  R.utils::gunzip("hg19ToHg38.over.chain.gz", overwrite = TRUE)
}
ch <- import.chain("hg19ToHg38.over.chain")

# Prepare chromosome names
chrom_ucsc <- as.character(bmi_gwas$CHR)
chrom_ucsc[chrom_ucsc == "23"] <- "X"
chrom_ucsc <- paste0("chr", chrom_ucsc)

# Convert to GRanges
gr_bmi <- GRanges(
  seqnames = chrom_ucsc,
  ranges   = IRanges(start = bmi_gwas$BP, end = bmi_gwas$BP)
)

# Attach all original columns as metadata
mcols(gr_bmi) <- bmi_gwas
genome(gr_bmi) <- "hg19"   

# Perform liftover
bmi_gwas_38 <- liftOver(gr_bmi, ch)
bmi_gwas_38 <- unlist(bmi_gwas_38)
genome(bmi_gwas_38) <- "hg38"  

# Convert to dataframe
bmi_gwas_new_df <- as.data.frame(mcols(bmi_gwas_38))
bmi_gwas_new_df$CHR_hg38 <- sub("^chr", "", as.character(seqnames(bmi_gwas_38)))
bmi_gwas_new_df$BP_hg38 <- start(bmi_gwas_38)

# Reorder columns to have new ones first
bmi_gwas_new_df <- bmi_gwas_new_df[, c("CHR_hg38", "BP_hg38", names(bmi_gwas))]

# Save results
write_xlsx(bmi_gwas_new_df, "~/Documents/IGP research assistant position/New CVD project/GWASs/GT_FN_lifted_META_Clumped_hg38.xlsx")

# Compare counts
cat("Original SNPs:", nrow(bmi_gwas), "\n")
cat("Lifted SNPs:  ", nrow(bmi_gwas_new_df), "\n")
cat("Lost SNPs:    ", nrow(bmi_gwas) - nrow(bmi_gwas_new_df), "\n")

# Identify SNPs that were not lifted
lifted_ids  <- mcols(bmi_gwas_38)$SNP  
not_lifted_df <- bmi_gwas[!(bmi_gwas$SNP %in% lifted_ids), ]
cat("Unlifted SNPs:", nrow(not_lifted_df), "\n")