# Contamination mixture method for one metabolite from the stroke GWAS
#install.packages("MendelianRandomization")

###########################################################################
# Preprocessing the stroke and metabolomics GWASs
# With the new genome build - from 38 to 37 
library(readxl)
mtb_cs = read_excel("C:/users/tikas/Documents/mtb_cs_hg19_new_try_3.xlsx")
Strok <- vroom::vroom("C:/Users/tikas/Documents/Master's programme/Degree project/Summary statistics for coronary heart disease/Stroke/Double checked file from Tayebeh for stroke/Meta_IS_BothMandF_GIGA_EA_allfiles_metaAnalyseSEbased_wogc_2021June11_NeNs3rdDp1e6.gwascatalog.tsv_2")
head(mtb_cs)


#clean 
library(tidyr)
library(dplyr)
library(tidyverse)
library(TwoSampleMR)
library(MendelianRandomization)

#############################################

#Check if Ref_Allele = ALL0=other allele
#Renaming columns
mtb_cs <- mtb_cs[ , !(names(mtb_cs) %in% c("CHR", "POS"))]
colnames(mtb_cs)
mtb_cs <- mtb_cs[,c(3,1,4,2,5,6,7,8,9,10,14,11,12,13, 15:18)]
colnames(mtb_cs)


# Reordering columns
colnames(mtb_cs)
cpt <- mtb_cs
new_names <- c("Metabolite", "Chromosome", "SNP", "Position", "Ref_Allele", "Alt_Allele", "Beta", "SE", "LOG10P")
colnames(cpt)[1:9] <- new_names


#Retain biallelic pQTLs only
cpt_cln = cpt %>% 
  filter(nchar(Ref_Allele) == 1 & nchar(Alt_Allele) == 1)


####################################################
#Rename variables
wfp = cpt_cln %>% 
  # select(-ProteinID, -vab, -Type, -Version) %>% 
  rename(metabolite = Metabolite,
         CHR = Chromosome,
         Pos = Position,
         NEA = Ref_Allele,
         EA = Alt_Allele,
         Beta = 'Beta',
         SE = 'SE',
         'log10P' = 'LOG10P',
         EAF = 'AF_ALL1') %>%
  # cis_trans = 'Cis/trans') %>% 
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
#In df, the previous SNP column also contains effect and other allele names, so I renamed it SNP1 and made another SNP column based on the chromosome and position so that it can be matched with strok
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

colnames(strok_new1) <- c("SNP", "EAF", "Beta", "SE", "P", "OR", "ci_lower", "ci_upper", "EA", "NEA", "rsID")

##############################################
# Running contamination mixture
# Renaming columns in the stroke dataset
strok_new2 <- strok_new1 %>%
  rename(
    Beta.out = Beta,
    SE.out = SE,
    EA.out = EA,
    NEA.out = NEA
  )

# Format exposure data - Keep the actual metabolite names
exposure_dat <- df %>%
  rename(SNP = SNP) %>%   
  TwoSampleMR::format_data(
    type = "exposure",
    snp_col = "SNP",
    beta_col = "Beta",
    se_col = "SE",
    effect_allele_col = "EA",
    other_allele_col = "NEA",
    eaf_col = "EAF",
    pval_col = "P",
    phenotype_col = "metabolite"  
  )

# Format outcome data (stroke)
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

# Check the metabolites
print(paste("Number of unique metabolites:", length(unique(harm$exposure))))
print(head(unique(harm$exposure)))

# Loop through each metabolite
results_list <- list()

for (met in unique(harm$exposure)) {
  
  # Subset to current metabolite
  harm_met <- harm %>% filter(exposure == met)
  
  # Skip if too few SNPs
  if (nrow(harm_met) < 3) {
    cat("Skipping", met, "- only", nrow(harm_met), "SNPs\n")
    next
  }
  
  cat("Processing", met, "with", nrow(harm_met), "SNPs\n")
  
  # Run Contamination Mixture for this metabolite
  tryCatch({
    mr_conmix_res <- mr_conmix(
      mr_input(
        bx = harm_met$beta.exposure, 
        bxse = harm_met$se.exposure, 
        by = harm_met$beta.outcome,
        byse = harm_met$se.outcome
      ), 
      psi = 0, CIMin = -1, CIMax = 5, CIStep = 0.01
    )
    
    # Calculate OR from beta
    beta <- mr_conmix_res@Estimate
    or <- exp(beta)
    or_lci <- exp(mr_conmix_res@CILower)
    or_uci <- exp(mr_conmix_res@CIUpper)
    
    # Store results
    results_list[[met]] <- data.frame(
      metabolite = met,
      beta = beta,
      se = NA,  # ConMix doesn't provide SE directly
      ci_lower = mr_conmix_res@CILower,
      ci_upper = mr_conmix_res@CIUpper,
      OR = or,
      OR_lci = or_lci,
      OR_uci = or_uci,
      pvalue = mr_conmix_res@Pvalue,
      psi = mr_conmix_res@Psi,
      n_snps = nrow(harm_met),
      stringsAsFactors = FALSE
    )
    
  }, error = function(e) {
    cat("Error processing", met, ":", e$message, "\n")
  })
}

# Combine into single dataframe
final_results <- bind_rows(results_list)

# Remove duplicates - keep first occurrence
final_results_unique <- final_results %>%
  distinct(metabolite, .keep_all = TRUE)

print(paste("Rows after removing duplicates:", nrow(final_results_unique)))

# View results
View(final_results)

# Bonferroni correction
bonferroni_threshold <- 0.05 / 249
final_results_unique <- final_results_unique %>%
  mutate(
    bonferroni_significant = pvalue < bonferroni_threshold,
    bonferroni_threshold = bonferroni_threshold
  )

print(paste("Total metabolites analyzed:", nrow(final_results_unique)))
print(paste("Bonferroni threshold:", bonferroni_threshold))
print(paste("Significant after Bonferroni correction:", sum(final_results_unique$bonferroni_significant, na.rm = TRUE)))


# Save results
library(openxlsx)
write.xlsx(final_results_unique, "C:/Users/tikas/Documents/IGP research assistant position/Metabolomics and HCs/Results/MR_conmix/Stroke/contamination_mixture_stroke_metabolites_results.xlsx", rowNames = FALSE)

