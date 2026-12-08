# MR-RAPS analysis for one metabolite for stroke

# Installing MR-RAPS
#library(devtools)
#install_github("qingyuanzhao/mr.raps")

library(mr.raps)
library(readxl)
library(dplyr)
library(tidyr)
library(tidyverse)

# Installing TwoSampleMR
#devtools::install_github("MRCIEU/TwoSampleMR")
library(TwoSampleMR)
library(MendelianRandomization)

###########################################################################
# Preprocessing the stroke and metabolomics GWASs
# With the new genome build - from 38 to 37 so that it matches with the stroke GWAS
mtb_cs = read_excel("C:/users/tikas/Documents/mtb_cs_hg19_new_try_3.xlsx")
Strok <- vroom::vroom("C:/Users/tikas/Documents/Master's programme/Degree project/Summary statistics for coronary heart disease/Stroke/Double checked file from Tayebeh for stroke/Meta_IS_BothMandF_GIGA_EA_allfiles_metaAnalyseSEbased_wogc_2021June11_NeNs3rdDp1e6.gwascatalog.tsv_2")
head(mtb_cs)

#############################################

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

############################################
# In df, the previous SNP column also contains effect and other allele names, so I renamed it SNP1 and made another SNP column based on the chromosome and position so that it can be matched with strok
colnames(wfp)
colnames(wfp)[colnames(wfp) == "SNP"] <- "SNP1"
colnames(wfp)



df =  wfp %>%
  unite(., c("CHR", "Pos"), col = "SNP" ,sep = ":")

strok = Strok  %>%
  unite(., c("chromosome", "base_pair_location"), col = "SNP" ,sep = ":")

# Get str data: outcome data also in metabolite file
Strok2 <-strok[strok$SNP %in% df$SNP,]
# Add snps: for getting rs'ids to outcome file 

dsnps = select(df, rsid, SNP)

# Add rsids and format 
# Match based on SNPs
d2 <- left_join(Strok2, dsnps, by = "SNP")
strok_new1 <- distinct(d2)

colnames(strok_new1) <- c("SNP", "EAF", "Beta", "SE", "P", "OR", "ci_lower", "ci_upper", "EA", "NEA", "rsid")

##############################################
# Running MR-RAPS

strok_new2 <- strok_new1 %>%
  rename(
    Beta.out = Beta,
    SE.out = SE,
    EA.out = EA,
    NEA.out = NEA
  )

metabolite_names <- read_excel("C:/Users/tikas/Documents/IGP research assistant position/Metabolomics and HCs/Manuscript/Metabolite_names.xlsx")

colnames(metabolite_names)

# Extract the column with metabolite names as a vector
metabolite_names <- metabolite_names$trait  

results_list <- list()

for (met in metabolite_names) {
  
  cat("Analyzing metabolite:", met, "\n")
  
  tryCatch({
    
    # Format exposure
    exposure_dat <- df %>%
      filter(metabolite == met) %>%
      rename(SNP = SNP) %>%
      mutate(phenotype = met) %>%
      TwoSampleMR::format_data(
        type = "exposure",
        snp_col = "SNP",
        beta_col = "Beta",
        se_col = "SE",
        effect_allele_col = "EA",
        other_allele_col = "NEA",
        eaf_col = "EAF",
        pval_col = "P",
        phenotype_col = "phenotype"
      )
    
    # Format outcome
    outcome_dat <- strok_new2 %>%
      rename(SNP = SNP) %>%
      mutate(phenotype = "Ischemic Stroke") %>%
      TwoSampleMR::format_data(
        type = "outcome",
        snp_col = "SNP",
        beta_col = "Beta.out",
        se_col = "SE.out",
        effect_allele_col = "EA.out",
        other_allele_col = "NEA.out",
        eaf_col = "EAF",
        pval_col = "P",
        phenotype_col = "phenotype"
      )
    
    # Harmonise
    harm <- TwoSampleMR::harmonise_data(exposure_dat, outcome_dat)
    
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

# Final results dataframe
final_results <- bind_rows(results_list)


# Bonferroni correction
bonferroni_threshold <- 0.05 / 249


# Create dataframe of significant metabolites (using MR_RAPS p-value)
significant_metabolites <- final_results %>%
  filter(!is.na(pval) & pval < bonferroni_threshold) %>%
  arrange(pval)
nrow(significant_metabolites)

print(paste("Total metabolites analyzed:", nrow(final_results)))
print(paste("Significant after Bonferroni correction (MR_RAPS):", nrow(significant_metabolites)))

# Save results
library(openxlsx)
write.xlsx(final_results, "C:/Users/tikas/Documents/IGP research assistant position/Metabolomics and HCs/Results/MR_RAPS/Stroke/mr_raps_stroke_all_metabolites_results.xlsx", rowNames = FALSE)

