# MR-RAPS for all metabolites for CAD
library(TwoSampleMR)
library(readxl)
library(mr.raps)

# With the new genome build - from 38 to 37 so that it matches with the stroke GWAS
mtb_cs = read_excel("C:/users/tikas/Documents/mtb_cs_hg19_new_try_3.xlsx")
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
# In df, the previous SNP column also contains effect and other allele names, so I renamed it SNP1 and made another SNP column based on the chromosome and position so that it can be matched with strok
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
# MR-RAPS analysis
library(TwoSampleMR)
library(MendelianRandomization)
library(dplyr)

results_list <- list()

# Get unique metabolite names from df
metabolite_names <- unique(df$metabolite)
cat("Total metabolites to analyze:", length(metabolite_names), "\n\n")

for (met in metabolite_names) {
  
  cat("Analyzing metabolite:", met, "\n")
  
  tryCatch({
    
    # Format exposure data
    exposure_dat <- df %>%
      filter(metabolite == met) %>%        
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
    
    
    # Filter outcome data
    outcome_dat <- cad_new %>%
      filter(rsid %in% exposure_dat$SNP) %>%   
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
    
    
    
    # Harmonise 
    harm <- TwoSampleMR::harmonise_data(exposure_dat, outcome_dat)
    
    cat("  SNPs before harmonisation:", nrow(exposure_dat), "\n")
    cat("  SNPs after harmonisation:", nrow(harm), "\n")
    
    # MR-RAPS inputs
    b_exp  <- harm$beta.exposure
    b_out  <- harm$beta.outcome
    se_exp <- harm$se.exposure
    se_out <- harm$se.outcome
    
    # Run MR-RAPS 
    raps_res <- mr_raps(
      b_exp, b_out, se_exp, se_out,
      parameters = default_parameters()
    )
    
    # Store results
    results_list[[met]] <- data.frame(
      metabolite = met,
      beta  = raps_res$b,
      se    = raps_res$se,
      pval  = raps_res$pval,
      nsnp  = raps_res$nsnp,
      OR    = exp(raps_res$b),
      CI_lower = exp(raps_res$b - 1.96 * raps_res$se),
      CI_upper = exp(raps_res$b + 1.96 * raps_res$se),
      stringsAsFactors = FALSE
    )
    
    cat("  Success | nsnp:", raps_res$nsnp,
        "| beta:", round(raps_res$b, 4),
        "| p:", signif(raps_res$pval, 3), "\n\n")
    
  }, error = function(e) {
    
    cat("  Failed:", e$message, "\n\n")
    
    results_list[[met]] <- data.frame(
      metabolite = met,
      beta = NA,
      se = NA,
      pval = NA,
      nsnp = NA,
      OR = NA,
      CI_lower = NA,
      CI_upper = NA,
      stringsAsFactors = FALSE
    )
  })
}

# Combine into single dataframe
final_results <- bind_rows(results_list)

# Remove duplicates - keep first occurrence
final_results_unique <- final_results %>%
  distinct(metabolite, .keep_all = TRUE)

# View results
View(final_results_unique)

# Bonferroni correction
bonferroni_threshold <- 0.05 / 249
final_results_unique <- final_results_unique %>%
  mutate(
    bonferroni_significant = pval < bonferroni_threshold,
    bonferroni_threshold = bonferroni_threshold
  )

print(paste("Total metabolites analyzed:", nrow(final_results_unique)))
print(paste("Bonferroni threshold:", bonferroni_threshold))
print(paste("Significant after Bonferroni correction:", sum(final_results_unique$bonferroni_significant, na.rm = TRUE)))

# Save results
library(openxlsx)
write.xlsx(final_results_unique, "C:/Users/tikas/Documents/IGP research assistant position/Metabolomics and HCs/Results/MR_RAPS/CAD/mr_raps_CAD_metabolites_results.xlsx", rowNames = FALSE)
