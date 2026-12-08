# Load libraries
library(tidyverse)
library(openxlsx)
library(dplyr)
library(data.table)

# Create list file
lfs <- list.files(path = "/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/", pattern = ".imp.gz", full.names = TRUE)

# Load bmi clusters
bmi_clusters = readRDS("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/bmi_cad_mrclust_gt_fn_meta.rds")

# Extract CAD only
# Split CAD into sub-clusters by cluster_class
cad_clusters <- split(bmi_clusters$results$best, 
                      bmi_clusters$results$best$cluster_class)

################################
# Load snps and chr pos for bmi
chrpos <- readRDS("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/GT_FN_lifted_META_Clumped.rds")

# Check how many SNPs overlap between chrpos and cad_clusters
sum(chrpos$SNP %in% cad_clusters$`1`$SNP)
sum(chrpos$SNP %in% cad_clusters$`2`$SNP)
sum(chrpos$SNP %in% cad_clusters$Null$SNP)

nrow(cad_clusters$`1`)
nrow(cad_clusters$`2`)
nrow(cad_clusters$Null)

# Adding columns from chrpos to cad_clusters
cad_clusters <- lapply(cad_clusters, function(dt) {
  setnames(dt, "observation", "SNP")
  dt <- merge(dt, chrpos, by = "SNP", all.x = TRUE)
  dt
})

# The following lines were commented out on May 4th
# Load snps map data
snp_map <- rio::import("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/snp_map_1kg.txt") %>%
  unite("chrpos", Chr:Pos, sep = ":", remove = TRUE)

# Load the snp map
snp_map <- snp_map %>%
  rename(SNP = rsid)

# Add the chrpos column from the snp map to the chrpos
chrpos <- chrpos %>%
  left_join(snp_map, by = "SNP")

sum(is.na(chrpos$chrpos))
sum(!is.na(chrpos$chrpos))
nrow(chrpos)

################################
x_list <- cad_clusters  # named by cluster number

################################
# Test with only 1 biomarker (first file in lfs)
#lfs_test <- lfs[1]

biomarker_res <- lapply(cad_clusters, function(x){
  met_mr = lapply(lfs, function(m){
    odf <- vroom::vroom(m)
    odf2 <- odf %>% 
      separate(MarkerName, into = c("chrpos", "REF", "ALT"), sep = "_", extra = "drop", remove = TRUE) %>%
      filter(nchar(REF) == 1 & nchar(ALT) == 1) %>% 
      select(chrpos, REF, ALT, Effect, StdErr, `P-value`, MAF) %>% 
      rename(NEA = REF, 
             EA = ALT, 
             Beta = Effect, 
             SE = StdErr, 
             Pval = `P-value`) %>% 
      left_join(chrpos, ., by = "chrpos")

      out_df <- odf2 %>% 
        filter(SNP %in% x$SNP) %>%
        mutate(phenotype = paste0(gsub(".imp.gz", "", m)))
    
    # Early exit if no SNPs found in this outcome file
    if (nrow(out_df) == 0) {
      cat("No matching SNPs in cluster", unique(x$cluster), "for", m, "\n")
      return(NULL)
    }
    
    out_df_format <- withCallingHandlers(
      tryCatch(
        TwoSampleMR::format_data(out_df, type = "outcome",
                                 snp_col = "SNP",
                                 phenotype_col = "phenotype",
                                 beta_col = "Beta",
                                 se_col = "SE",
                                 effect_allele_col = "EA",
                                 other_allele_col = "NEA",
                                 eaf_col = "MAF",
                                 pval_col = "Pval"),
        error = function(e) {
          cat("format_data error in cluster", unique(x$cluster), "for", m, "\n")
          return(NULL)
        }
      ),
      warning = function(w) {
        invokeRestart("muffleWarning")
      }
    )
    
    # Early exit if format_data failed or dropped all SNPs
    if (is.null(out_df_format) || nrow(out_df_format) == 0) {
      cat("No SNPs remaining after formatting in cluster", unique(x$cluster), "for", m, "\n")
      return(NULL)
    }
    
    exposure_data <- x
    
    # Early exit if exposure side is empty
    if (nrow(exposure_data) == 0) {
      cat("No matching SNPs in exposure for cluster", unique(x$cluster), "\n")
      return(NULL)
    }
    
    outcome_data = out_df_format
    hm_data <- tryCatch(
      TwoSampleMR::harmonise_data(exposure_data, out_df_format),
      error = function(e) {
        cat("harmonise_data failed in cluster", unique(x$cluster), "for", m, "\n")
        return(NULL)
      }
    )
    
    # Early exit if harmonise_data failed
    if (is.null(hm_data) || nrow(hm_data) == 0) {
      cat("No SNPs remaining after harmonisation in cluster", unique(x$cluster), "for", m, "\n")
      return(NULL)
    }
    
    
    if (nrow(hm_data) > 0) {
      mr_res <- TwoSampleMR::mr(hm_data,
                                method_list = c("mr_ivw",
                                                "mr_egger_regression",
                                                "mr_weighted_median",
                                                "mr_simple_median")) %>% tibble()
      het = TwoSampleMR::mr_heterogeneity(hm_data) %>% tibble()
      pleio = TwoSampleMR::mr_pleiotropy_test(hm_data)
      myres = list(MR = mr_res,
                   hetero = het,
                   plei_test = pleio)
      return(myres)
    } else {
      cat("Harmonised data has zero rows in cluster", unique(x$cluster), "and", m, "\n")
      return(NULL)
    }
    
  })
  names(met_mr) = gsub(".imp.gz", "", lfs)
  return(met_mr)
})


saveRDS(biomarker_res, "/home/tijst09/BMI_CVD_project/Results/biomarker_35_to_bmi_CAD_clusters.rds")



# MR results
biom_mr <- imap_dfr(biomarker_res, function(cluster, cluster_name){
  imap_dfr(cluster, function(trait, trait_name){
    if (!is.null(trait)) {
      trait$MR %>% mutate(cluster = cluster_name, biomarker = trait_name)
    }
  })
})

# Heterogeneity results
biom_het <- imap_dfr(biomarker_res, function(cluster, cluster_name){
  imap_dfr(cluster, function(trait, trait_name){
    if (!is.null(trait)) {
      trait$hetero %>% mutate(cluster = cluster_name, biomarker = trait_name)
    }
  })
})

# Pleiotropy results
biom_pleio <- imap_dfr(biomarker_res, function(cluster, cluster_name){
  imap_dfr(cluster, function(trait, trait_name){
    if (!is.null(trait)) {
      trait$plei_test %>% mutate(cluster = cluster_name, biomarker = trait_name)
    }
  })
})

# Save to one Excel file with 3 sheets
wb <- createWorkbook()
addWorksheet(wb, "MR_Results");    writeData(wb, "MR_Results",    biom_mr)
addWorksheet(wb, "Heterogeneity"); writeData(wb, "Heterogeneity", biom_het)
addWorksheet(wb, "Pleiotropy");    writeData(wb, "Pleiotropy",    biom_pleio)
saveWorkbook(wb, "/home/tijst09/BMI_CVD_project/Results/bmi_to_biom_35_results_CAD_clusters.xlsx", overwrite = TRUE)

# Bonferroni-corrected significant results
res <- filter(biom_mr, method == "Inverse variance weighted")
sum(res$pval < 0.05 / nrow(res))

sig_results <- biom_mr %>%
  filter(method == "Inverse variance weighted") %>%
  filter(pval < 0.05 / n())

q()
