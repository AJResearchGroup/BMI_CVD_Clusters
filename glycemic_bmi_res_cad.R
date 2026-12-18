# Glycaemic traits to BMI
library(tidyverse)
library(openxlsx)
library(dplyr)
library(data.table)

# Load bmi clusters
bmi_clusters = readRDS("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/bmi_cad_mrclust_gt_fn_meta.rds")

# Split CAD into sub-clusters by cluster_class
bmi_clusters <- split(bmi_clusters$results$best, 
                      bmi_clusters$results$best$cluster_class)

# Load the BMI GWAS
chrpos <- readRDS("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/GT_FN_lifted_META_Clumped.rds")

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

# Adding columns from chrpos to bmi_clusters
bmi_clusters <- lapply(bmi_clusters, function(dt) {
  setnames(dt, "observation", "SNP")
  dt <- merge(dt, chrpos, by = "SNP", all.x = TRUE)
  dt
})

# Check how many SNPs overlap between chrpos and bmi_clusters
sum(chrpos$SNP %in% bmi_clusters$`1`$SNP)
sum(chrpos$SNP %in% bmi_clusters$Null$SNP)

nrow(bmi_clusters$`1`)
nrow(bmi_clusters$Null)

################################
# Glycemic bm files
modified_strumvol_ISI <- vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC_postchallengeIR_ISI_noBMI_EUR.tsv.gz") %>% 
  unite(c(chromosome, base_pair_location),col = "chrpos", sep = ":", remove = TRUE ) %>% 
  left_join(., snp_map, by = "chrpos") %>%    
  # Format
  mutate(phenotype = "Modified_strum_ISI") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "SNP",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") %>% 
  filter(SNP %in% chrpos$SNP)

random_glucose = vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC_RG_MA_EUR_2019May31.txt.gz") %>% 
  mutate(phenotype = "Random_glucose") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "variant_id",
                           phenotype_col = "phenotype",
                           beta_col = "Effect",
                           se_col = "StdErr",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "EAF",
                           pval_col = "p_value") %>% 
  filter(SNP %in% chrpos$SNP)

Insulin_FC <- vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC_postchallengeIR_IFC_noBMI_EUR.tsv.gz") %>% 
  unite(c(chromosome, base_pair_location),col = "chrpos", sep = ":", remove = TRUE ) %>% 
  left_join(., snp_map, by = "chrpos") %>%  
  mutate(phenotype = "Insulin_FC") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "SNP",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value")  %>% 
  filter(SNP %in% chrpos$SNP)


proIns <- vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/PROInoBMI_META_GWAS_CAT_20221113.tsv.gz") %>% 
  unite(c(chromosome, base_pair_location),col = "chrpos", sep = ":", remove = TRUE ) %>% 
  left_join(., snp_map, by = "chrpos") %>% 
  mutate(phenotype = "Proinsulin") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "SNP",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value")  %>% 
  filter(SNP %in% chrpos$SNP)


two_hr_glu <- vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC1000G_2hGlu_EUR.tsv.gz") %>% 
  mutate(phenotype = "Two_hr_glu") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") %>% 
  filter(SNP %in% chrpos$SNP)


FG <-  vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC1000G_FG_EUR.tsv.gz") %>% 
  mutate(phenotype = "Fasting_glu") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") %>% 
  filter(SNP %in% chrpos$SNP)

FI <-  vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC1000G_FI_EUR.tsv.gz") %>% 
  mutate(phenotype = "Fasting_ins") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") %>% 
  filter(SNP %in% chrpos$SNP)

Hba1c <- vroom::vroom("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/MAGIC1000G_HbA1c_EUR.tsv.gz") %>% 
  mutate(phenotype = "Hba1c") %>% 
  TwoSampleMR::format_data(., type = "outcome",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") %>% 
  filter(SNP %in% chrpos$SNP)

# Make list
glyc_traits = list(Two_hr_glu = two_hr_glu,
                   Fasting_glu = FG,
                   Fasting_ins = FI, 
                   Hba1c = Hba1c,
                   RG = random_glucose,
                   ISI = modified_strumvol_ISI, 
                   Insulin_FC = Insulin_FC, 
                   Proinsulin = proIns)

# Loop
glyc_res <- lapply(bmi_clusters, function(x){
  tres = lapply(glyc_traits, function(g){
    exposure_data = x                                  # x is used directly as exposure
    outcome_data = g %>% filter(SNP %in% x$SNP)       # filter outcome to exposure SNPs
    
    # Harmonize
    hm_data <- TwoSampleMR::harmonise_data(exposure_data, outcome_data)
    
    if (nrow(hm_data) > 0) {
      # Run MR
      mr_res <- TwoSampleMR::mr(hm_data,
                                method_list = c("mr_ivw",
                                                "mr_egger_regression",
                                                "mr_weighted_median",
                                                "mr_simple_median")) %>% tibble()
      # Run hetero and pleio
      het = TwoSampleMR::mr_heterogeneity(hm_data) %>% tibble()
      pleio = TwoSampleMR::mr_pleiotropy_test(hm_data)
      # Collect results
      myres = list(MR = mr_res,
                   hetero = het,
                   plei_test = pleio)
      return(myres)
    } else {
      cat("Harmonised data has zero rows for cluster:", 
          unique(x$exposure), "and trait:",            # x$exposure instead of mrclust accessor
          unique(g$outcome), "\n")
      return(NULL)
    }
  })
  names(tres) <- names(glyc_traits)
  return(tres)
})

names(glyc_res) <- names(bmi_clusters)  # preserve cluster names in output


saveRDS(glyc_res, "/home/tijst09/BMI_CVD_project/Results/bmi_glyc_traits_res_cad_clusters.rds")


# MR results
glyc_mr <- imap_dfr(glyc_res, function(cluster, cluster_name){
  imap_dfr(cluster, function(trait, trait_name){
    if (!is.null(trait)) {
      trait$MR %>% mutate(cluster = cluster_name, glyc_trait = trait_name)
    }
  })
})

# Heterogeneity results
glyc_het <- imap_dfr(glyc_res, function(cluster, cluster_name){
  imap_dfr(cluster, function(trait, trait_name){
    if (!is.null(trait)) {
      trait$hetero %>% mutate(cluster = cluster_name, glyc_trait = trait_name)
    }
  })
})

# Pleiotropy results
glyc_pleio <- imap_dfr(glyc_res, function(cluster, cluster_name){
  imap_dfr(cluster, function(trait, trait_name){
    if (!is.null(trait)) {
      trait$plei_test %>% mutate(cluster = cluster_name, glyc_trait = trait_name)
    }
  })
})

wb <- createWorkbook()

addWorksheet(wb, "MR_Results")
writeData(wb, "MR_Results", glyc_mr)

addWorksheet(wb, "Heterogeneity")
writeData(wb, "Heterogeneity", glyc_het)

addWorksheet(wb, "Pleiotropy")
writeData(wb, "Pleiotropy", glyc_pleio)

saveWorkbook(wb, "/home/tijst09/BMI_CVD_project/Results/bmi_to_glyc_trait_results_CAD_clusters.xlsx", overwrite = TRUE)


# Checking the number of significant results below a p-value below 0.05/nrow(res)
res <- filter(glyc_mr, method == "Inverse variance weighted")
sum(res$pval < 0.05/nrow(res))

sig_results <- glyc_mr %>%
  filter(method == "Inverse variance weighted") %>%
  filter(pval < 0.05 / n())
