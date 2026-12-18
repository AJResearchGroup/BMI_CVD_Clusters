#### Glycemic traits to Stroke association 
#load libraries
library(tidyverse)
#install.packages("genetics.binaRies", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
library(genetics.binaRies)
library(openxlsx)


# Run this in the laptop terminal
#curl -O http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz
#tar -xzf 1kg.v3.tgz



# Load snps map data
snp_map <- rio::import("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/snp_map_1kg.txt") %>%
  unite("chrpos", Chr:Pos, sep = ":", remove = TRUE)

# The glycemic bm files: min p-value - 0.00000717, n_total - 123813, number of significant p-values: 0
# Glycemic bm files
modified_strumvol_ISI <- vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC_postchallengeIR_ISI_noBMI_EUR.tsv.gz") %>% 
  unite(c(chromosome, base_pair_location),col = "chrpos", sep = ":", remove = TRUE ) %>% 
  filter(p_value < 5e-8) %>% 
  left_join(., snp_map, by = "chrpos") %>% 
  # Format
  mutate(phenotype = "Modified_strum_ISI") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "rsid",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 

random_glucose = vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC_RG_MA_EUR_2019May31.txt.gz") %>% 
  filter(p_value < 5e-8) %>%
  mutate(phenotype = "Random_glucose") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "variant_id",
                           phenotype_col = "phenotype",
                           beta_col = "Effect",
                           se_col = "StdErr",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "EAF",
                           pval_col = "p_value") 

Insulin_FC <- vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC_postchallengeIR_IFC_noBMI_EUR.tsv.gz") %>% 
  unite(c(chromosome, base_pair_location),col = "chrpos", sep = ":", remove = TRUE ) %>% 
  filter(p_value < 5e-8) %>% 
  left_join(., snp_map, by = "chrpos") %>%  
  mutate(phenotype = "Insulin_FC") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "rsid",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 


proIns <- vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/PROInoBMI_META_GWAS_CAT_20221113.tsv.gz") %>% 
  unite(c(chromosome, base_pair_location),col = "chrpos", sep = ":", remove = TRUE ) %>% 
  filter(p_value < 5e-8) %>% 
  left_join(., snp_map, by = "chrpos") %>% 
  mutate(phenotype = "Proinsulin") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "rsid",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 

two_hr_glu <- vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC1000G_2hGlu_EUR.tsv.gz") %>% 
  filter(p_value < 5e-8) %>% 
  mutate(phenotype = "Two_hr_glu") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 


FG <-  vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC1000G_FG_EUR.tsv.gz") %>% 
  filter(p_value < 5e-8) %>% 
  mutate(phenotype = "Fasting_glu") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 

FI <-  vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC1000G_FI_EUR.tsv.gz") %>% 
  filter(p_value < 5e-8) %>% 
  mutate(phenotype = "Fasting_ins") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 

Hba1c <- vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/MAGIC1000G_HbA1c_EUR.tsv.gz") %>% 
  filter(p_value < 5e-8) %>% 
  mutate(phenotype = "Hba1c") %>% 
  TwoSampleMR::format_data(., type = "exposure",
                           snp_col = "variant",
                           phenotype_col = "phenotype",
                           beta_col = "beta",
                           se_col = "standard_error",
                           effect_allele_col = "effect_allele",
                           other_allele_col = "other_allele",
                           eaf_col = "effect_allele_frequency",
                           pval_col = "p_value") 

# Make list
glyc_traits = list(Two_hr_glu = two_hr_glu,
                   Fasting_glu = FG,
                   Fasting_ins = FI, 
                   Hba1c = Hba1c,
                   RG = random_glucose,
                   #  ISI = modified_strumvol_ISI, 
                   Insulin_FC = Insulin_FC, 
                   Proinsulin = proIns)

# Load files
# Stroke
Strok <- vroom::vroom("/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/Meta_IS_BothMandF_GIGA_EA_allfiles_metaAnalyseSEbased_wogc_2021June11_NeNs3rdDp1e6.gwascatalog.tsv_2")

strok = Strok  %>%
  unite(., c("chromosome", "base_pair_location"), col = "SNP" ,sep = ":")

# Join snp_map to strok to add rsIDs directly
strok_new1 <- strok %>%
  left_join(., snp_map %>% rename(SNP = chrpos), by = "SNP") %>%
  filter(!is.na(rsid)) %>%   # keep only SNPs that have an rsID in snp_map
  distinct()

colnames(strok_new1) <- c("SNP", "EAF", "Beta", "SE", "P", "OR", "ci_lower", "ci_upper", "EA", "NEA", "rsID")

strok_new2 <- strok_new1[, c("SNP", "NEA", "EA", "rsID", "Beta", "SE", "EAF", "P")]

###

# Loop
glyc_to_stroke_res <- lapply(glyc_traits, function(g){
  
  # Separate tryCatch for exposure
  exposure_data <- tryCatch({
    g %>%
      rename(rsid = SNP, pval = pval.exposure) %>% 
      ieugwasr::ld_clump(.,
                         plink_bin = genetics.binaRies::get_plink_binary(),
                         bfile = "/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/EUR",
                         clump_kb = 500) %>%
      rename(SNP = rsid)
  }, error = function(e) {
    message("Error in clumping: ", e$message)
    return(NULL)
  })
  
  if (is.null(exposure_data) | nrow(exposure_data) == 0) {
    message("No exposure data available")
    return(NULL)
  }
  
  # Separate tryCatch for outcome
  outcome_data <- tryCatch({
    strok_new2 %>%
      filter(rsID %in% exposure_data$SNP) %>%
      dplyr::select(-SNP) %>%        # drop the chr:pos SNP column first
      rename(SNP = rsID) %>%                          # rename so format_data works
      dplyr::select(SNP, EA, NEA, Beta, SE, P, EAF) %>%
      mutate(phenotype = "Ischaemic stroke") %>%
      TwoSampleMR::format_data(type = "outcome",
                               phenotype_col = "phenotype",
                               snp_col = "SNP",
                               effect_allele_col = "EA",
                               other_allele_col = "NEA",
                               beta_col = "Beta",
                               se_col = "SE",
                               pval_col = "P",
                               eaf_col = "EAF")
  }, error = function(e) {
    message("Error processing outcome data: ", e$message)
    return(NULL)
  })
  
  if (is.null(outcome_data) || nrow(outcome_data) == 0) {
    message("No outcome data available")
    return(NULL)
  }
  
  
  # Harmonize
  hm_data <- tryCatch({
    TwoSampleMR::harmonise_data(exposure_data, outcome_data)
  }, error = function(e) {
    message("Error harmonizing data: ", e$message)
    return(NULL)
  })
  
  
  if (is.null(hm_data) || nrow(hm_data) == 0) {
    message("No harmonized data available")
    return(NULL)
  }
  
  
  # Run MR
  mr_res <- tryCatch({
    TwoSampleMR::mr(hm_data,
                    method_list = c("mr_ivw",
                                    "mr_egger_regression",
                                    "mr_weighted_median",
                                    "mr_simple_median")) %>% tibble()
  }, error = function(e) {
    message("Error in MR analysis of data: ", e$message)
    return(NULL)
    
  })
  
  if (is.null(mr_res) || nrow(mr_res) == 0) {
    message("No MR results available")
    return(NULL)
  }
  
  
  
  # Run hetero
  het = tryCatch({
    TwoSampleMR::mr_heterogeneity(hm_data) %>% tibble()
  }, error = function(e) {
    message("Error in hetero analysis of data: ", e$message)
    return(NULL)
  })
  
  if (is.null(het) || nrow(het) == 0) {
    message("No het results available")
    return(NULL)
  }
  
  # Run pleio
  pleio = tryCatch({
    TwoSampleMR::mr_pleiotropy_test(hm_data)
  }, error = function(e) {
    message("Error in pleiotropy analysis of data: ", e$message)
    return(NULL)
  })
  
  # Collect results
  myres = list(MR = mr_res,
               hetero = het,
               plei_test = pleio)
  return(myres)
  
})



saveRDS(glyc_to_stroke_res, "glyc_to_stroke.rds")

# MR results
mr_results <- map_dfr(names(glyc_to_stroke_res), function(trait) {
  glyc_to_stroke_res[[trait]]$MR %>%
    mutate(trait = trait)
})

# Heterogeneity results
het_results <- map_dfr(names(glyc_to_stroke_res), function(trait) {
  glyc_to_stroke_res[[trait]]$hetero %>%
    mutate(trait = trait)
})

# Pleiotropy results
pleio_results <- map_dfr(names(glyc_to_stroke_res), function(trait) {
  glyc_to_stroke_res[[trait]]$plei_test %>%
    mutate(trait = trait)
})


wb <- createWorkbook()

addWorksheet(wb, "MR_Results")
writeData(wb, "MR_Results", mr_results)

addWorksheet(wb, "Heterogeneity")
writeData(wb, "Heterogeneity", het_results)

addWorksheet(wb, "Pleiotropy")
writeData(wb, "Pleiotropy", pleio_results)

saveWorkbook(wb, "/home/tijst09/BMI_CVD_project/Results/glyc_stroke_results.xlsx", overwrite = TRUE)

# Checking the number of biomarkers analysed by IVW with a p-value below 0.05/1614
stroke_res <- filter(mr_results, method == "Inverse variance weighted")
sum(stroke_res$pval < 0.05/nrow(stroke_res))

sig_results <- mr_results %>%
  filter(method == "Inverse variance weighted") %>%
  filter(pval < 0.05 / n())

q()
