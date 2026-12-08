# BMI to proteins MR - using CAD clusters


# # Part 1: Prepare the necessary packages listed at Synapse (the website where the protein GWASs can be downloaded)
# # Create a virtual environment using Python by running the following lines in the terminal in Pelle
# #module spider Python
# #module load Python/3.10.8-GCCcore-12.2.0
# #python -m venv ~/synapse_env
# #source ~/synapse_env/bin/activate
 

# Then run the following lines in RStudio in Pelle
.libPaths(c(
  "/gorilla/home/tijst09/R/x86_64-pc-linux-gnu-library/4.4",
  "/sw/arch/eb/software/R-bundle-Bioconductor/3.20-foss-2024a-R-4.4.2",
  "/sw/arch/eb/software/arrow-R/17.0.0.1-foss-2024a-R-4.4.2",
  "/sw/arch/eb/software/R-bundle-CRAN/2024.11-foss-2024a", 
  "/sw/arch/eb/software/R/4.4.2-gfbf-2024a/lib64/R/library",           
  .libPaths()
))
Sys.setenv(RETICULATE_PYTHON = "/gorilla/home/tijst09/synapse_env/bin/python")
# reticulate::use_virtualenv("~/synapse_env", required = TRUE) # this line is probably not necessary

# Install an older version of rjson that synapser expects
# install.packages("remotes")
# remotes::install_version("rjson", version = "0.2.21")

# install.packages(
#    c("synapser", "synapserutils"),
#    repos = c("http://ran.synapse.org", "https://cloud.r-project.org")
#  )

# Load the libraries needed for downloading the protein GWAS files
library(synapser)
library(synapserutils)

# List all files in the folder
# protein_gwas <- as.list(synGetChildren("syn51365303"))
# file_df <- do.call(rbind, lapply(protein_gwas, function(x) {
#   data.frame(name = x$name, id = x$id, stringsAsFactors = FALSE)
# }))
#saveRDS(file_df, "/home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/protein_file_manifest.rds")

# Download the protein file 
args <- commandArgs(trailingOnly = TRUE)
synapse_id <- args[1]   # Synapse ID e.g. syn52363617
phenotype  <- args[2]   # protein label e.g. A1BG_P04217_OID30771_v1_Inflammation_II

DOWNLOAD_DIR <- "/home/tijst09/BMI_CVD_project/test_protein/"

# New token
message("Logging in to Synapse...")
synLogin(authToken="token") 

message("Downloading: ", phenotype, " (", synapse_id, ")")
file <- synGet(synapse_id, downloadLocation = DOWNLOAD_DIR, ifcollision = "overwrite.local")
file_path <- file$path
message("Downloaded to: ", file_path)

# Extract the tar archive
message("Extracting tar archive...")
untar(file_path, exdir = DOWNLOAD_DIR)


# Part 2 - Analysing the proteins
library(tidyverse)
library(dplyr)
library(TwoSampleMR)
library(data.table)
library(openxlsx)

# When interactively testing the code in RStudio, run the following commented out lines
# Extract the first file to see its structure and column names
# protein_file <- readRDS("/home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/protein_file_manifest.rds")
# file <- synGet(protein_file$id[1], 
#                downloadLocation = "/home/tijst09/BMI_CVD_project/test_protein/",
#                ifcollision = "overwrite.local")
# file$path


#file_path <- file$path
#phenotype <- "A1BG_P04217"

message("File path: ", file_path)
message("Protein: ", phenotype)

# Load BMI cluster and BMI GWAS data
# The protein data uses genome build 38, while the BMI GWAS and cluster files Pascal sent me use buil 37. Therefore, I lifted over BMI_CVD_mrclust.rds and GT_FN_lifted_META_Clumped.rds to genome build 38
bmi_clusters = readRDS("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/bmi_cad_mrclust_gt_fn_meta.rds")
bmi_clusters <- bmi_clusters$results$best %>%
  rename(SNP = observation) 

bmi_annotated <- read.xlsx("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/GT_FN_lifted_META_Clumped_hg38.xlsx") %>%
  select(-CHR, -BP) %>%                              # drop build-37 cols
  rename(rsID = SNP) %>%                             # rename once
  mutate(
    CHR_hg38 = as.integer(CHR_hg38),
    BP_hg38  = as.integer(BP_hg38),
    SNP      = paste(CHR_hg38, BP_hg38, sep = ":")  # chr:pos key
  )

# Add the CHR_hg38 and BP_hg38, as well as other columns needed for MR, from bmi_annotated to bmi_clusters
bmi_clusters <- bmi_clusters %>%
  rename(rsID = SNP) %>%
  left_join(bmi_annotated, by = "rsID") %>%
  mutate(SNP = paste(CHR_hg38, BP_hg38, sep = ":"))

# # Remove the CHR and BP columns with build 37 from bmi_annotated
# bmi_annotated <- subset(bmi_annotated, select = -c(CHR, BP))
# colnames(bmi_annotated)

# Add the CHR_hg38 and BP_hg38, as well as other columns needed for MR, from bmi_annotated to bmi_clusters
sum(bmi_clusters$SNP %in% bmi_annotated$SNP)
sum(is.na(bmi_clusters$SNP))

#bmi_clusters <- bmi_clusters %>%
#  left_join(bmi_annotated, by = "SNP")

# # Make a new SNP column in bmi_clusters in the format chromosome:base_pair_location, and rename the current SNP column to rsID
# head(bmi_clusters)
# bmi_clusters$chr_pos <- paste(bmi_clusters$CHR_hg38, bmi_clusters$BP_hg38, sep = ":")
# bmi_clusters <- bmi_clusters %>%
#   rename(rsID = SNP,
#          SNP = chr_pos)
# head(bmi_clusters)


# Make bmi_clusters a dataframe
bmi_clusters <- as.data.frame(bmi_clusters)
x_list <- split(bmi_clusters, bmi_clusters$cluster_class)


message("Cluster sizes: ")
print(sapply(x_list, nrow))
message("Sample SNPs in bmi_clusters: ")
print(head(bmi_clusters$SNP))

# Find all chromosome .gz files for this protein - there is one file per chromosome for the protein
protein_folder <- list.files(
  "/home/tijst09/BMI_CVD_project/test_protein/",
  pattern    = paste0("^", phenotype),
  full.names = TRUE
)
protein_folder <- protein_folder[file.info(protein_folder)$isdir][1]
chr_files <- list.files(protein_folder, pattern = "\\.gz$", full.names = TRUE)

message("Found ", length(chr_files), " chromosome files:")
print(chr_files)

sum(is.na(bmi_annotated$SNP))
sum(is.na(bmi_clusters$SNP))
sum(bmi_clusters$SNP %in% bmi_annotated$SNP)

# # After bmi_annotated is built (fix #4 above), extract the key pairs once
bmi_keys <- bmi_annotated %>%
  select(CHR_hg38, BP_hg38)   # two-column key, already integer


# Outside the loop - done once
bmi_keys_dt <- as.data.table(bmi_keys)
setkey(bmi_keys_dt, CHR_hg38, BP_hg38)

# Inside map_dfr
prot_new_2 <- chr_files %>%
  purrr::map_dfr(function(f) {
    vroom::vroom(f, show_col_types = FALSE) %>%
      rename(
        CHR_hg38                = CHROM,
        BP_hg38                 = GENPOS,
        rsid                    = ID,
        other_allele            = ALLELE0,
        effect_allele           = ALLELE1,
        effect_allele_frequency = A1FREQ,
        n                       = N,
        beta                    = BETA,
        standard_error          = SE,
        log10p                  = LOG10P
      ) %>%
      mutate(
        CHR_hg38 = as.integer(CHR_hg38),
        BP_hg38  = as.integer(BP_hg38),
        p_value  = 10^(-log10p)
      ) %>%
      as.data.table() %>%                              # convert to data.table
      setkey(CHR_hg38, BP_hg38) %>%                   # set key, returns the table
      .[bmi_keys_dt, nomatch = 0] %>%                 # filter to BMI SNPs only, those that do not match are dropped instead of being marked as NA
      as_tibble()                                      # convert back for map_dfr to bind cleanly
  })

# Make an SNP column in prot in the format chromosome:base_pair_location
prot_new_2 <- prot_new_2 %>%
  mutate(SNP = paste(CHR_hg38, BP_hg38, sep = ":"))

message("Sample SNPs in prot: ")
print(head(prot_new_2$SNP))

# Check how many SNPs overlap between bmi_annotated and bmi_clusters and prot
sum(bmi_annotated$SNP %in% prot_new_2$SNP)
sum(bmi_clusters$SNP %in% prot_new_2$SNP)


str(bmi_clusters)
sum(is.na(bmi_clusters$effect_allele.exposure))

# Format outcome data 
out_df_format <- tryCatch({
  prot_new_2 %>%
    mutate(phenotype = phenotype) %>%
    TwoSampleMR::format_data(
      type              = "outcome",
      snp_col           = "SNP",
      phenotype_col     = "phenotype",
      beta_col          = "beta",
      se_col            = "standard_error",
      effect_allele_col = "effect_allele",
      other_allele_col  = "other_allele",
      eaf_col           = "effect_allele_frequency",
      pval_col          = "p_value",
      samplesize_col    = "n"
    )
}, error = function(e) {
  message("Error formatting outcome data: ", e$message)
  return(NULL)
})

if (is.null(out_df_format) || nrow(out_df_format) == 0) {
  message("No outcome data formatted — check column names and chr/pos merge.")
  q(save = "no")
}

message("SNPs in formatted outcome data: ", length(unique(out_df_format$SNP)))

# Loop through the clusters
met_mr <- lapply(names(x_list), function(cluster_name) {
  
  message("Running MR for cluster: ", cluster_name)
  cluster_snps <- x_list[[cluster_name]]
  exposure_data <- cluster_snps[cluster_snps$SNP %in% out_df_format$SNP, ]
  
  
  if (is.null(exposure_data)) return(NULL)
  
  if (nrow(exposure_data) == 0) {
    message("No overlapping SNPs for cluster: ", cluster_name)
    return(NULL)
  }
  
  outcome_data <- out_df_format[out_df_format$SNP %in% exposure_data$SNP, ]
  if (nrow(outcome_data) == 0) {
    message("No outcome data for cluster: ", cluster_name)
    return(NULL)
  }
  
  hm_data <- tryCatch({
    result <- TwoSampleMR::harmonise_data(exposure_data, outcome_data)
    if (is.null(result) || nrow(result) == 0) return(NULL)
    result
  }, error = function(e) {
    message("Error in harmonisation for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(hm_data)) return(NULL)
  
  qcdf <- data.frame(
    pre_QC_SNPs  = nrow(outcome_data),
    post_QC_SNPs = nrow(hm_data %>% filter(mr_keep == TRUE))
  )
  
  # Run MR
  mr_res <- tryCatch({
    TwoSampleMR::mr(hm_data,
                    method_list = c("mr_ivw",
                                    "mr_egger_regression",
                                    "mr_weighted_median",
                                    "mr_simple_median")) %>% tibble()
  }, error = function(e) {
    message("Error in MR for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  if (is.null(mr_res) | nrow(mr_res) == 0) {
    message("No MR results available")
    return(NULL)}
  
  
  # Run heterogeneity analyses
  het <- tryCatch({
    TwoSampleMR::mr_heterogeneity(hm_data) %>% tibble()
  }, error = function(e) {
    message("Error in heterogeneity for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  if (is.null(het) | nrow(het) == 0) {
    message("No het results available")
    return(NULL)}
  
  
  # Run pleiotropy analyses
  pleio <- tryCatch({
    TwoSampleMR::mr_pleiotropy_test(hm_data)
  }, error = function(e) {
    message("Error in pleiotropy for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  
  # Collect the results
  return(list(MR          = mr_res,
              hetero      = het,
              pleiotropy  = pleio,
              qcdf        = qcdf,
              hm_data     = hm_data))
})

names(met_mr) <- names(x_list)

################
# Extract short name e.g. "A1BG_P04217" from "A1BG_P04217_OID30771_v1_Inflammation_II"
short_name <- paste(strsplit(phenotype, "_")[[1]][1:2], collapse = "_")
saveRDS(met_mr, paste0("/home/tijst09/BMI_CVD_project/Results/BMI_proteins/", short_name, "_res_cad_prot.rds"))
q()