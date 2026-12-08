# MR-cML for all metabolites for CAD
library(TwoSampleMR)
library(readxl)

# With the new genome build - from 38 to 37
mtb_cs = read_excel("C:/Users/tikas/Documents/IGP research assistant position/Metabolomics and HCs/Coding/mtb_cs_hg19_new_try_3.xlsx")
cad <- vroom::vroom("C:/Users/tikas/Documents/Master's programme/Degree project/Summary statistics for coronary heart disease/CAD/cad.additive.Oct2015.pub/cad.add.160614.website.txt")
head(mtb_cs)


# Cleaning metabolomics data
library(tidyr)
library(dplyr)
library(tidyverse)

# Check if Ref_Allele = ALL0=other allele
# Renaming columns
mtb_cs <- mtb_cs[ , !(names(mtb_cs) %in% c("CHR", "POS"))]
colnames(mtb_cs)
mtb_cs <- mtb_cs[,c(3,1,4,2,5,6,7,8,9,10,14,11,12,13, 15:18)]
colnames(mtb_cs)


# Reordering columns
colnames(mtb_cs)
cpt <- mtb_cs
new_names <- c("Metabolite", "Chromosome", "SNP", "Position", "Ref_Allele", "Alt_Allele", "Beta", "SE", "LOG10P")
colnames(cpt)[1:9] <- new_names


# Retain biallelic pQTLs only
cpt_cln = cpt %>% 
  filter(nchar(Ref_Allele) == 1 & nchar(Alt_Allele) == 1)


####################################################
# Rename variables
wfp = cpt_cln %>% 
  rename(metabolite = Metabolite,
         CHR = Chromosome,
         Pos = Position,
         NEA = Ref_Allele,
         EA = Alt_Allele,
         Beta = 'Beta',
         SE = 'SE',
         'log10P' = 'LOG10P',
         EAF = 'AF_ALL1') %>%
  mutate(P = 10^(`log10P`))

head(wfp)



# In this case, I did not need to use cis/trans variants, so I am instead just selecting the metabolites with at least 3 SNPs in total
useful_mets <- wfp %>%
  group_by(metabolite) %>%
  summarise(n_snps = n_distinct(SNP)) %>%   # count unique SNPs per metabolite
  filter(n_snps >= 3)                       # keep only those with ≥ 3 SNPs

# Get the full rows for these metabolites
metabolites_to_use <- wfp %>%
  filter(metabolite %in% useful_mets$metabolite)

# Nest by metabolite to carry out modelling
nested_prots = metabolites_to_use %>% 
  nest(.by = metabolite)

head(nested_prots)

####################################################
#In df, the previous SNP column also contains effect and other allele names, so I renamed it SNP1 and made another SNP column based on the chromosome and position so that it can be matched with strok
colnames(wfp)[colnames(wfp) == "SNP"] <- "SNP1"
df =  wfp %>%
  unite(., c("CHR", "Pos"), col = "SNP" ,sep = ":")


cad_snp = cad  %>%
  unite(., c("chr", "bp_hg19"), col = "SNP" ,sep = ":")

# Get str data: outcome data also in metabolite file
cad2 <-cad_snp[cad_snp$SNP %in% df$SNP,]

# We had 8 SNPs that were duplicated, so we removed the ones starting with 'chr'
notunique_cad2 <- cad2 %>%
  group_by(SNP) %>%
  filter(n() > 1) %>%
  ungroup()

rm_ch_fromnotunique_cad2 <- notunique_cad2[grepl("^chr", notunique_cad2$markername),]

cad_clean <- anti_join(cad2, rm_ch_fromnotunique_cad2)

cad_new <- distinct(cad_clean)


colnames(cad_new) <- c("rsid", "SNP", "EA", "NEA", "EAF", "median_info", "model", "Beta", "SE", "P", "het_pvalue", "n_studies")

#######################################################################
# MR-cML analysis

library(MRcML)

# Initialize results list
results_list <- list()

# Get unique metabolite names from df
metabolite_names <- unique(df$metabolite)
cat("Total metabolites to analyze:", length(metabolite_names), "\n\n")

# Loop through each metabolite
for (met in metabolite_names) {
  
  cat("Analyzing metabolite:", met, "\n")
  
  tryCatch({
    # Filter exposure data for this specific metabolite from df
    metabolite_data <- df %>%
      filter(metabolite == met)
    
    cat("  SNPs in exposure:", nrow(metabolite_data), "\n")
    
    # Format exposure data
    exposure_dat <- metabolite_data %>%
      mutate(phenotype = met) %>%
      TwoSampleMR::format_data(
        type = "exposure",
        phenotype_col = "phenotype",
        snp_col = "rsid",
        effect_allele_col = "EA",
        other_allele_col = "NEA",
        beta_col = "Beta",
        se_col = "SE",
        pval_col = "P",
        eaf_col = "EAF"
      )
    
    # Filter outcome data for SNPs in this specific metabolite
    outcome_dat <- cad_new %>%
      filter(rsid %in% metabolite_data$rsid) %>%
      dplyr::select(rsid, EA, NEA, Beta, SE, P, EAF) %>%
      mutate(phenotype = "Coronary artery disease") %>%
      TwoSampleMR::format_data(
        type = "outcome",
        phenotype_col = "phenotype",
        snp_col = "rsid",
        effect_allele_col = "EA",
        other_allele_col = "NEA",
        beta_col = "Beta",
        se_col = "SE",
        pval_col = "P",
        eaf_col = "EAF"
      )
    
    cat("  SNPs in outcome:", nrow(outcome_dat), "\n")
    
    # Harmonise
    harm <- TwoSampleMR::harmonise_data(exposure_dat, outcome_dat)
    
    cat("  SNPs after harmonization:", nrow(harm), "\n")
    
    # Check if enough SNPs remain after harmonization
    if (nrow(harm) < 3) {
      cat("  Skipping - fewer than 3 SNPs after harmonization\n\n")
      next
    }
    
    # Run MR-cML using the correct function signature
    cML_result <- mr_cML(
      b_exp = harm$beta.exposure,
      b_out = harm$beta.outcome,
      se_exp = harm$se.exposure,
      se_out = harm$se.outcome,
      n = 619372,  # Sample size for metabolomics GWAS
      random_start = 0,
      random_seed = 1
    )
    
    # Calculate OR and 95% CI using MA_BIC estimates
    or <- exp(cML_result$MA_BIC_theta)
    ci_lower <- exp(cML_result$MA_BIC_theta - 1.96 * cML_result$MA_BIC_se)
    ci_upper <- exp(cML_result$MA_BIC_theta + 1.96 * cML_result$MA_BIC_se)
    
    # Store results
    results_list[[met]] <- data.frame(
      metabolite = met,
      n_snps = nrow(harm),
      beta_cML_MA_BIC = cML_result$MA_BIC_theta,
      se_cML_MA_BIC = cML_result$MA_BIC_se,
      pval_cML_MA_BIC = cML_result$MA_BIC_p,
      beta_cML_BIC = cML_result$BIC_theta,
      se_cML_BIC = cML_result$BIC_se,
      pval_cML_BIC = cML_result$BIC_p,
      OR_MA_BIC = or,
      CI_lower_MA_BIC = ci_lower,
      CI_upper_MA_BIC = ci_upper,
      stringsAsFactors = FALSE
    )
    
    cat("  Success! Beta (MA-BIC):", cML_result$MA_BIC_theta, "P-value:", cML_result$MA_BIC_p, "\n\n")
    
  }, error = function(e) {
    cat("  Error:", e$message, "\n\n")
    results_list[[met]] <- data.frame(
      metabolite = met,
      n_snps = NA,
      beta_cML_MA_BIC = NA,
      se_cML_MA_BIC = NA,
      pval_cML_MA_BIC = NA,
      beta_cML_BIC = NA,
      se_cML_BIC = NA,
      pval_cML_BIC = NA,
      OR_MA_BIC = NA,
      CI_lower_MA_BIC = NA,
      CI_upper_MA_BIC = NA,
      error = e$message,
      stringsAsFactors = FALSE
    )
  })
}

# Combine all results into a single dataframe
final_results <- bind_rows(results_list)

# View results
print(final_results)


# Bonferroni correction
bonferroni_threshold <- 0.05 / 249


# Create dataframe of significant metabolites (using MA-BIC p-value)
significant_metabolites <- final_results %>%
  filter(!is.na(pval_cML_MA_BIC) & pval_cML_MA_BIC < bonferroni_threshold) %>%
  arrange(pval_cML_MA_BIC)
nrow(significant_metabolites)

print(paste("Total metabolites analyzed:", nrow(final_results)))
print(paste("Significant after Bonferroni correction (MA-BIC):", nrow(significant_metabolites)))

# Save results
library(openxlsx)
write.xlsx(final_results, "C:/Users/tikas/Documents/IGP research assistant position/Metabolomics and HCs/Results/MR_cML/CAD/mr_cml_CAD_all_metabolites_results.xlsx", rowNames = FALSE)
