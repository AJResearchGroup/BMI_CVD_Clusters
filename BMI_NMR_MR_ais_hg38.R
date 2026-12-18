# Running the BMI to metabolites MR, with ischemic stroke clusters
library(tidyverse)
library(dplyr)
#install.packages("remotes")
#remotes::install_github("MRCIEU/TwoSampleMR")
library(TwoSampleMR)
library(openxlsx)
library(data.table)


args <- commandArgs(trailingOnly = TRUE)
url <- args[1]
phenotype <- args[2]
message("URL being used: ", url)
message("Metabolite will be: ", phenotype)
safe_name <- gsub("[^A-Za-z0-9._-]", "_", phenotype)

# Load BMI exposure and SNP annotations
bmi_clusters = readRDS("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/AIS_mr_clust_res_with_gt_fn.rds")

# Extract AIS only
# Split AIS into sub-clusters by cluster_class
ais_clusters <- split(bmi_clusters$results$best, 
                      bmi_clusters$results$best$cluster_class)

# Load BMI annotataded and make sure it's in the correct format
bmi_annotated <- read.xlsx("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/GT_FN_lifted_META_Clumped_hg38.xlsx")
str(bmi_annotated)
bmi_annotated <- bmi_annotated %>%
  mutate(chr_pos = paste(CHR_hg38, sprintf("%.0f", BP_hg38), sep = ":"))
str(bmi_annotated)

# Check if there are duplicates in chr_pos
message("duplicated chr_pos: ", sum(duplicated(bmi_annotated$chr_pos)))

# Adding columns from bmi_annotated to ais_clusters
ais_clusters <- lapply(ais_clusters, function(dt) {
  setnames(dt, "observation", "SNP")
  dt <- merge(dt, bmi_annotated, by = "SNP", all.x = TRUE)
  message("  unmatched SNPs: ", sum(is.na(dt$beta.exposure)), "/", nrow(dt))
  as.data.frame(dt)
})

x_list <- ais_clusters

message("Cluster sizes: ")
print(sapply(x_list, nrow))


# Download and process metabolite file
url <- sub("^ftp://ftp.ebi.ac.uk", "https://ftp.ebi.ac.uk", url)

target_positions <- bmi_annotated %>%
  select(chromosome = CHR_hg38, base_pair_location = BP_hg38) %>%
  distinct()

pos_file <- tempfile()
writeLines(unique(paste(target_positions$chromosome,
                        sprintf("%.0f", target_positions$base_pair_location),
                        sep = ":")), pos_file)

awk_prog <- '
  NR==FNR { keep[$1]; next }
  FNR==1  { for (i=1; i<=NF; i++) { k=$i; gsub(/^[[:space:]]+|[[:space:]]+$/, "", k); h[k]=i }
            c=h["chromosome"]; p=h["base_pair_location"];
            if (c=="" || p=="") { print "ERROR: position columns not found in header" > "/dev/stderr"; exit 2 }
            print; next }
  { cc=$c; pp=$p;
    gsub(/^[[:space:]]+|[[:space:]]+$/, "", cc);
    gsub(/^[[:space:]]+|[[:space:]]+$/, "", pp);
    if ((cc ":" pp) in keep) print }
'

cmd <- sprintf("curl -sSL --retry 3 --retry-delay 5 %s | zcat | awk -F'\\t' %s %s -",
               shQuote(url), shQuote(awk_prog), shQuote(pos_file))

gcs <- tryCatch(data.table::fread(cmd = cmd, showProgress = FALSE),
                error = function(e) { message("stream/read failed: ", e$message); NULL })
file.remove(pos_file)

if (is.null(gcs) || nrow(gcs) == 0) {
  message("No matching rows retrieved for ", phenotype)
  q(save = "no", status = 1)
}

gcs[, SNP := paste(chromosome, sprintf("%.0f", base_pair_location), sep = ":")]
gcs <- as.data.frame(gcs)
message("matched rows: ", nrow(gcs))

message("gcs SNPs: ", paste(head(gcs$SNP), collapse = ", "))
message("chr_pos:  ", paste(head(bmi_annotated$chr_pos), collapse = ", "))


# Format outcome data
out_df_format <- tryCatch({
  gcs %>%
    mutate(phenotype = phenotype,
           p_value = 10^(-neg_log_10_p_value)) %>%
    TwoSampleMR::format_data(type = "outcome",
                             snp_col = "SNP",
                             phenotype_col = "phenotype",
                             beta_col = "beta",
                             se_col = "standard_error",
                             effect_allele_col = "effect_allele",
                             other_allele_col = "other_allele",
                             eaf_col = "effect_allele_frequency",
                             pval_col = "p_value",
                             samplesize_col = "n")
}, error = function(e) {
  message("Error formatting outcome data: ", e$message)
  return(NULL)
})

if (is.null(out_df_format)) {
  message("Stopping: could not format outcome data.")
  q(save = "no", status = 1)
  
}

# Replace chr:pos SNP IDs with rsIDs
pos_to_rsid <- bmi_annotated %>%
  select(chr_pos, rsID = SNP)

out_df_format <- out_df_format %>%
  left_join(pos_to_rsid, by = c("SNP" = "chr_pos")) %>%
  select(-SNP) %>%
  rename(SNP = rsID)

message("sum neg_log_10_p_value > 300: ", sum(gcs$neg_log_10_p_value > 300, na.rm = TRUE))
message("unmatched positions: ", sum(is.na(out_df_format$SNP)))

# Prepare to record the failed cases
fail <- function(reason) {
  message("  cluster failed: ", reason)
  list(status = reason)
}

# Run MR for each cluster
met_mr <- lapply(names(x_list), function(cluster_name) {
  message("Running MR for cluster: ", cluster_name)
  x <- x_list[[cluster_name]]
  
  exposure_data <- tryCatch({
    x[x$SNP %in% out_df_format$SNP, ]
  }, error = function(e) {
    message("Error exposure data: ", e$message)
    return(NULL)
  })
  
  if (is.null(exposure_data) || nrow(exposure_data) == 0) {
    return(fail("no exposure data"))
  }
  
  outcome_data <- tryCatch({
    out_df_format[out_df_format$SNP %in% exposure_data$SNP, ]
  }, error = function(e) {
    message("Error outcome data: ", e$message)
    return(NULL)
  })
  
  if (is.null(outcome_data) || nrow(outcome_data) == 0) {
    return(fail("no outcome data"))
  }
  
  hm_data <- tryCatch({
    result <- TwoSampleMR::harmonise_data(exposure_data, outcome_data)
    if (is.null(result) || nrow(result) == 0) return(NULL)
    result
  }, error = function(e) {
    message("Error harmonization for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  
  if (is.null(hm_data)) {
    return(fail("harmonisation failed"))
  }
  
  qcdf <- tryCatch({
    data.frame(cluster_SNPs = nrow(x),
               pre_QC_SNPs  = nrow(outcome_data),
               post_QC_SNPs = nrow(hm_data %>% filter(mr_keep)))
  }, error = function(e) {
    message("Error qcdf for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  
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
  
  if (is.null(mr_res)) {
    return(fail("MR failed"))
  }
  
  het <- tryCatch({
    TwoSampleMR::mr_heterogeneity(hm_data) %>% tibble()
  }, error = function(e) {
    message("Error in heterogeneity for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  
  pleio <- tryCatch({
    TwoSampleMR::mr_pleiotropy_test(hm_data)
  }, error = function(e) {
    message("Error in pleiotropy for cluster ", cluster_name, ": ", e$message)
    return(NULL)
  })
  
  list(status = "ok",
       MR = mr_res,
       hetero = het,
       pleiotropy = pleio,
       qcdf = qcdf,
       hm_data = hm_data)
})

names(met_mr) <- names(x_list)

status_df <- data.frame(
  metabolite = phenotype,
  cluster    = names(met_mr),
  status     = sapply(met_mr, function(z) z$status %||% "unknown"),
  n_snps     = sapply(met_mr, function(z) if (is.null(z$qcdf)) NA_integer_ else z$qcdf$post_QC_SNPs),
  stringsAsFactors = FALSE
)
print(status_df)

write.table(status_df,
            paste0("/home/tijst09/BMI_CVD_project/Results/status_ais/", safe_name, "_status_ais.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)


saveRDS(met_mr, paste0("/home/tijst09/BMI_CVD_project/Results/", safe_name, "_res_ais_hg38.rds"))


if (all(status_df$status != "ok")) {
  message("All clusters failed for ", phenotype)
  q(save = "no", status = 1)
}
q(save = "no")
