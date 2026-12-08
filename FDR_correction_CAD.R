# Applying FDR to all clusters and molecular traits together

library(readxl)
library(tidyverse)
library(purrr)
library(openxlsx)

# Function for standardising the metabolite names
clean_trait_name <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("[()\\[\\],+]", "") %>%
    str_replace_all("[\u2010\u2011\u2012\u2013\u2014\u2015\u2212]", "-") %>%  # normalize all dash types to a plain hyphen
    str_replace_all("[\u00A0\u2000-\u200A\u202F\u205F]", " ") %>%             # normalize non-breaking/exotic spaces to regular space
    str_squish() %>%
    str_to_lower()
}

# CAD
# Add all the files together (the metabolite and protein files contain teh pleiotropy and heterogeneity results within the tables)
biomarkers_raw <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_biom_35_results_CAD_clusters.xlsx", sheet = 1)
biomarkers_het <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_biom_35_results_CAD_clusters.xlsx", sheet = 2)
biomarkers_plei <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_biom_35_results_CAD_clusters.xlsx", sheet = 3)

glyc_traits_raw <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_glyc_trait_results_CAD_clusters.xlsx", sheet = 1)
glyc_traits_het <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_glyc_trait_results_CAD_clusters.xlsx", sheet = 2)
glyc_traits_plei <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_glyc_trait_results_CAD_clusters.xlsx", sheet = 3)

# Clinical_LDL_cholesterol was duplicated, so I'm making sure the file is processed correctly
metabolites_raw <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_NMR_metabolite_results_cad_clusters_hg38.xlsx") %>%
  distinct()
proteins_raw <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_protein_results_cad_clusters.xlsx")

# Making sure all the column names are the same
colnames(biomarkers_raw)
colnames(glyc_traits_raw)
colnames(metabolites_raw)
colnames(proteins_raw)

# Reorganising the biomarker and glyc trait tables so there's one row per cluster per molecular trait
# Biomarkers
biomarkers_wide <- biomarkers_raw %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted"     = "IVW",
    "MR Egger"                      = "Egger",
    "Weighted median"               = "Weighted_Median",
    "Simple median"                 = "Simple_Median",
    "Inverse variance weighted_het" = "het_IVW_Q",
    "MR Egger_het"                  = "het_Egger_Q"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, cluster, biomarker),
    names_from  = method_short,
    values_from = c(b, se, pval, nsnp),
    names_glue  = "{method_short}_{.value}"
  )

biomarkers_het_wide <- biomarkers_het %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted" = "het_IVW",
    "MR Egger"                  = "het_Egger"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, cluster, biomarker),
    names_from  = method_short,
    values_from = c(Q, Q_df, Q_pval),
    names_glue  = "{method_short}_{.value}"
  )

biomarkers_plei <- biomarkers_plei %>%
  rename(plei_egger_intercept = egger_intercept,
         plei_egger_se = se,
         plei_egger_pval = pval
  )
# Combining the pleiotropy and heterogeneity results with the main tables for the biomarkers and glyc traits
biomarkers_combined <- reduce(
  list(biomarkers_wide, biomarkers_het_wide, biomarkers_plei),
  merge,
  by = c("id.exposure", "id.outcome", "outcome", "exposure", "cluster", "biomarker"),
  all = TRUE
)

# Fixing the 'outcome' and 'biomarker' columns in biomarkers_combined
biomarkers_combined$outcome <- sub(
  "/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files//",
  "",
  biomarkers_combined$outcome,
  fixed = TRUE
)

biomarkers_combined$biomarker <- sub(
  "/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files//",
  "",
  biomarkers_combined$biomarker,
  fixed = TRUE
)

# Glycaemic traits
glyc_traits_wide <- glyc_traits_raw %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted"     = "IVW",
    "MR Egger"                      = "Egger",
    "Weighted median"               = "Weighted_Median",
    "Simple median"                 = "Simple_Median",
    "Inverse variance weighted_het" = "het_IVW_Q",
    "MR Egger_het"                  = "het_Egger_Q"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, cluster, glyc_trait),
    names_from  = method_short,
    values_from = c(b, se, pval, nsnp),
    names_glue  = "{method_short}_{.value}"
  )

glyc_traits_het_wide <- glyc_traits_het %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted" = "het_IVW",
    "MR Egger"                  = "het_Egger"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, cluster, glyc_trait),
    names_from  = method_short,
    values_from = c(Q, Q_df, Q_pval),
    names_glue  = "{method_short}_{.value}"
  )

glyc_traits_plei <- glyc_traits_plei %>%
  rename(plei_egger_intercept = egger_intercept,
         plei_egger_se = se,
         plei_egger_pval = pval
  )

# Combining the pleiotropy and heterogeneity results with the main tables for the biomarkers and glyc traits
glyc_trait_combined <- reduce(
  list(glyc_traits_wide, glyc_traits_het_wide, glyc_traits_plei),
  merge,
  by = c("id.exposure", "id.outcome", "outcome", "exposure", "cluster", "glyc_trait"),
  all = TRUE
)

# Rename 'RG' to 'Random_glu' to make it clearer
glyc_trait_combined <- glyc_trait_combined %>%
  mutate(glyc_trait = ifelse(glyc_trait == "RG", "Random_glu", glyc_trait))


# Only keep the names of the proteins
proteins_raw <- proteins_raw %>%
  mutate(protein = recode(protein,
    "A1BG_P04217_OID30771_v1_Inflammation_II"  = "A1BG",
    "AAMDC_Q9H7C9"                             = "AAMDC",
    "AMY1A_AMY1B"                              = "AMY1A_AMY1B_AMY1C",
    "CCER2_I3L3R5"                             = "CCER2"
  ))

protect <- c("A1BG", "AAMDC", "AMY1A_AMY1B_AMY1C", "CCER2")

proteins_raw$protein <- ifelse(
  proteins_raw$protein %in% protect,
  proteins_raw$protein,
  sub("_(?!L|D|I|F|M|C)(0|P|Q|O|).*", "", proteins_raw$protein, perl = TRUE)
)

# Fixing the metabolite names 
metabolites_raw$metabolite <- sub("_res_cad_hg38.rds*", "", metabolites_raw$metabolite)

metabolites_raw <- metabolites_raw %>%
  mutate(metabolite = clean_trait_name(metabolite))

# Adding a column with the type of molecular trait
biomarkers_combined <- biomarkers_combined %>%
  rename(trait = biomarker) %>%
  mutate(trait_type = "biomarker") %>%
  select(-outcome) # Removing this column as not all molecular traits have it

glyc_trait_combined <- glyc_trait_combined %>%
  rename(trait = glyc_trait) %>%
  mutate(trait_type = "glycaemic trait") %>%
  select(-outcome) # Removing this column as not all molecular traits have it

metabolites_raw <- metabolites_raw %>%
  rename(trait = metabolite) %>%
  mutate(trait_type = "metabolite")

proteins_raw <- proteins_raw %>%
  rename(trait = protein) %>%
  mutate(trait_type = "protein")

# Combining all of the trait tables
all_bmi_trait_cad <- bind_rows(
  proteins_raw, metabolites_raw, glyc_trait_combined, biomarkers_combined
)

# FDR for all molecular traits and clusters together
all_bmi_trait_cad <- all_bmi_trait_cad %>%
  mutate(IVW_FDR = p.adjust(IVW_pval, method = "fdr"))


write.xlsx(
  all_bmi_trait_cad,
  file = "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/FDR_for_all_molecular_traits_step_1_CAD.xlsx"
)

# Total number of FDR significant traits
cat("Total FDR-significant:", sum(all_bmi_trait_cad$IVW_FDR < 0.05, na.rm = TRUE), "\n")

# Per trait_type
cad_trait_type <- all_bmi_trait_cad %>%
  group_by(trait_type) %>%
  summarise(n_sig = sum(IVW_FDR < 0.05, na.rm = TRUE)) %>%
  print()

# Per trait_type and cluster
cad_trait_cluster <- all_bmi_trait_cad %>%
  group_by(trait_type, cluster) %>%
  summarise(n_sig = sum(IVW_FDR < 0.05, na.rm = TRUE), .groups = "drop") %>%
  print()

# Total number of unique molecular traits significant in at least 1 cluster
all_bmi_trait_cad %>%
  filter(IVW_FDR < 0.05) %>%
  distinct(trait_type, trait) %>%
  count(trait_type)


#########
# Adding the Chi-square results
all_bmi_trait_cad <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/FDR_for_all_molecular_traits_step_1_CAD.xlsx")
chi_metabolites <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_metabolites.xlsx")
chi_proteins <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_proteins.xlsx")
chi_glyc_traits <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_glyc_traits.xlsx")
chi_biomarkers <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_biomarkers.xlsx")

# Pivot wider so that every trait is in 1 row, and the clusters are added to the columns
colnames(all_bmi_trait_cad)

all_bmi_trait_wide <- all_bmi_trait_cad %>%
  mutate(cluster_label = case_when(
    cluster == "1"    ~ "C1",
    cluster == "Null" ~ "null",
    cluster == "2" ~ "C2",
    TRUE ~ as.character(cluster)
  )) %>%
  pivot_wider(
    id_cols = c(trait, trait_type, exposure, id.exposure, id.outcome),
    names_from = cluster_label,
    values_from = -c(trait, trait_type, exposure, id.exposure, id.outcome, cluster, cluster_label),
    names_glue = "{.value}_{cluster_label}"
  )

# Add the Chi-square results
chi_metabolites <- chi_metabolites %>%
  rename_with(~ paste0(., "_chi"), .cols = -c(trait, trait_type))

chi_proteins <- chi_proteins %>%
  rename_with(~ paste0(., "_chi"), .cols = -c(trait, trait_type))

chi_glyc_traits <- chi_glyc_traits %>%
  rename_with(~ paste0(., "_chi"), .cols = -c(trait, trait_type))

chi_biomarkers <- chi_biomarkers %>%
  rename_with(~ paste0(., "_chi"), .cols = -c(trait, trait_type))

chi_all <- bind_rows(chi_metabolites, chi_proteins, chi_glyc_traits, chi_biomarkers)

all_bmi_trait_chi_square <- merge(
  all_bmi_trait_wide, chi_all,
  by = c("trait", "trait_type"),
  all.x = TRUE   # keep everything from all_bmi_trait_wide, fill chi columns with NA if missing
)

#########
# Adding step 2 of MR and doing FDR only for molecular traits that passed Chi-square
biomarkers_to_cad <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_CAD_35_biomarkers.xlsx", sheet = 1) 
biomarkers_to_cad_het <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_CAD_35_biomarkers.xlsx", sheet = 2) 
biomarkers_to_cad_plei <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_CAD_35_biomarkers.xlsx", sheet = 3) 

glyc_traits_to_cad <- readRDS("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/glyc_to_CAD.rds")

metabolites_to_cad <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_metabolites_redone.xlsx", sheet = 1) 
metabolites_to_cad_het <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_metabolites_redone.xlsx", sheet = 2) 
metabolites_to_cad_plei <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_metabolites_redone.xlsx", sheet = 3) 


# 4 proteins were duplicated, so I'm making sure the file is processed correctly
proteins_to_cad <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_proteins_redone.xlsx", sheet = 1) %>%
  distinct()
proteins_to_cad_het <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_proteins_redone.xlsx", sheet = 2) 
proteins_to_cad_plei <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_proteins_redone.xlsx", sheet = 3) 

# Putting together the results of all MR methods for CAD and metabolomics
# MR-RAPS results
mr_raps_cad <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_raps_CAD_metabolites_results.xlsx")
# Adding '_raps' to the names of all columns
mr_raps_cad <- mr_raps_cad %>%
  rename_with(~ paste0(.x, "_raps"), -metabolite)

# MR-cML results
mr_cml_cad <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_cml_CAD_all_metabolites_results.xlsx")

# MR-conmix results
mr_conmix_cad <- read_excel("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/contamination_mixture_CAD_metabolites_results.xlsx")
# Adding '_conmix' to the names of all columns
mr_conmix_cad <- mr_conmix_cad %>%
  rename_with(~ paste0(.x, "_conmix"), -metabolite)

# Glycaemic traits
# Column name mapping 
# map_dfr iterates over each named element, extracts $MR, binds them all into one dataframe, and .id = "metabolite_name" adds a column with the biomarker name (e.g. "Two_hr_glu") from the list names.
glyc_traits_to_cad_mr <- map_dfr(glyc_traits_to_cad, function(x) x$MR, .id = "metabolite_name") 
glyc_traits_to_cad_het <- map_dfr(glyc_traits_to_cad, function(x) x$het, .id = "metabolite_name") 
glyc_traits_to_cad_plei <- map_dfr(glyc_traits_to_cad, function(x) x$plei, .id = "metabolite_name") 

# Glycaemic traits
glyc_traits_het_wide <- glyc_traits_to_cad_het %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted" = "het_IVW",
    "MR Egger"                  = "het_Egger"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, metabolite_name),
    names_from  = method_short,
    values_from = c(Q, Q_df, Q_pval),
    names_glue  = "{method_short}_{.value}"
  )

glyc_traits_plei <- glyc_traits_to_cad_plei %>%
  rename(plei_egger_intercept = egger_intercept,
         plei_egger_se = se,
         plei_egger_pval = pval
  )

glyc_traits_to_cad_wide <- glyc_traits_to_cad_mr %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted"     = "IVW",
    "MR Egger"                      = "Egger",
    "Weighted median"               = "Weighted_Median",
    "Simple median"                 = "Simple_Median",
    "Inverse variance weighted_het" = "het_IVW_Q",
    "MR Egger_het"                  = "het_Egger_Q"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, metabolite_name),
    names_from  = method_short,
    values_from = c(b, se, pval, nsnp),
    names_glue  = "{method_short}_{.value}"
  )

# Combining the pleiotropy and heterogeneity results with the main tables for the biomarkers and glyc traits
glyc_cad_trait_combined <- reduce(
  list(glyc_traits_to_cad_wide, glyc_traits_het_wide, glyc_traits_plei),
  merge,
  by = c("id.exposure", "id.outcome", "outcome", "exposure", "metabolite_name"),
  all = TRUE
)

# Rename 'RG' to 'Random_glu' to make it clearer
glyc_cad_trait_combined <- glyc_cad_trait_combined %>%
  mutate(metabolite_name = ifelse(metabolite_name == "RG", "Random_glu", metabolite_name))


# Biomarkers
biomarkers_wide <- biomarkers_to_cad %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted"     = "IVW",
    "MR Egger"                      = "Egger",
    "Weighted median"               = "Weighted_Median",
    "Simple median"                 = "Simple_Median",
    "Inverse variance weighted_het" = "het_IVW_Q",
    "MR Egger_het"                  = "het_Egger_Q"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, metabolite_name),
    names_from  = method_short,
    values_from = c(b, se, pval, nsnp),
    names_glue  = "{method_short}_{.value}"
  )

biomarkers_het_wide <- biomarkers_to_cad_het %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted" = "het_IVW",
    "MR Egger"                  = "het_Egger"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, metabolite_name),
    names_from  = method_short,
    values_from = c(Q, Q_df, Q_pval),
    names_glue  = "{method_short}_{.value}"
  )

biomarkers_plei <- biomarkers_to_cad_plei %>%
  rename(plei_egger_intercept = egger_intercept,
         plei_egger_se = se,
         plei_egger_pval = pval
  )

# Combining the pleiotropy and heterogeneity results with the main tables for the biomarkers and glyc traits
biomarkers_combined <- reduce(
  list(biomarkers_wide, biomarkers_het_wide, biomarkers_plei),
  merge,
  by = c("id.exposure", "id.outcome", "outcome", "exposure", "metabolite_name"),
  all = TRUE
)

# Metabolites
# Fixing the metabolites' names
metabolite_abbreviations <- read_excel("~/Documents/IGP research assistant position/Metabolomics and HCs/Coding/Abbreviated names of metabolites/merged_metabolites.xlsx")
metabolites_to_cad <- metabolites_to_cad %>%
  left_join(
    metabolite_abbreviations %>% select(Biomarker, Description),
    by = c("metabolite" = "Biomarker")
  ) 
metabolites_to_cad <- metabolites_to_cad %>%
  rename(metabolite_name = Description)

metabolites_to_cad <- metabolites_to_cad %>%
  mutate(metabolite_name = clean_trait_name(metabolite_name))



metabolites_to_cad_het <- metabolites_to_cad_het %>%
  left_join(
    metabolite_abbreviations %>% select(Biomarker, Description),
    by = c("metabolite" = "Biomarker")
  ) 
metabolites_to_cad_het <- metabolites_to_cad_het %>%
  rename(metabolite_name = Description)

metabolites_to_cad_het <- metabolites_to_cad_het %>%
  mutate(metabolite_name = clean_trait_name(metabolite_name))



metabolites_to_cad_plei <- metabolites_to_cad_plei %>%
  left_join(
    metabolite_abbreviations %>% select(Biomarker, Description),
    by = c("metabolite" = "Biomarker")
  ) 
metabolites_to_cad_plei <- metabolites_to_cad_plei %>%
  rename(metabolite_name = Description)

metabolites_to_cad_plei <- metabolites_to_cad_plei %>%
  mutate(metabolite_name = clean_trait_name(metabolite_name))


# Combining metabolites' dataframes
metabolites_wide <- metabolites_to_cad %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted"     = "IVW",
    "MR Egger"                      = "Egger",
    "Weighted median"               = "Weighted_Median",
    "Simple median"                 = "Simple_Median",
    "Inverse variance weighted_het" = "het_IVW_Q",
    "MR Egger_het"                  = "het_Egger_Q"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, metabolite_name),
    names_from  = method_short,
    values_from = c(b, se, pval, nsnp),
    names_glue  = "{method_short}_{.value}"
  )

metabolites_het_wide <- metabolites_to_cad_het %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted" = "het_IVW",
    "MR Egger"                  = "het_Egger"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, metabolite_name),
    names_from  = method_short,
    values_from = c(Q, Q_df, Q_pval),
    names_glue  = "{method_short}_{.value}"
  )

metabolites_plei <- metabolites_to_cad_plei %>%
  rename(plei_egger_intercept = egger_intercept,
         plei_egger_se = egger_intercept_se,
         plei_egger_pval = egger_intercept_pval
  )

# Combining the additional MR tests for metabolites (RAPS, cML, conmix)
metabolites_extra_tests <- reduce(
  list(mr_cml_cad, mr_conmix_cad, mr_raps_cad),
  merge,
  by = "metabolite",
  all = TRUE
)

setdiff(metabolites_to_cad$metabolite, metabolites_extra_tests$metabolite)

metabolites_combined <- reduce(
  list(metabolites_wide, metabolites_het_wide, metabolites_plei),
  merge,
  by = c("metabolite_name", "id.exposure", "id.outcome", "exposure", "outcome"),
  all = TRUE
)

metabolites_combined <- merge(metabolites_combined, metabolites_extra_tests, by = "metabolite")

# Proteins
# Combining proteins' dataframes
proteins_wide <- proteins_to_cad %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted"     = "IVW",
    "MR Egger"                      = "Egger",
    "Weighted median"               = "Weighted_Median",
    "Simple median"                 = "Simple_Median",
    "Inverse variance weighted_het" = "het_IVW_Q",
    "MR Egger_het"                  = "het_Egger_Q"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, protein),
    names_from  = method_short,
    values_from = c(b, se, pval, nsnp),
    names_glue  = "{method_short}_{.value}"
  )

proteins_het_wide <- proteins_to_cad_het %>%
  mutate(method_short = recode(method,
    "Inverse variance weighted" = "het_IVW",
    "MR Egger"                  = "het_Egger"
  )) %>%
  select(-method) %>%
  pivot_wider(
    id_cols     = c(id.exposure, id.outcome, outcome, exposure, protein),
    names_from  = method_short,
    values_from = c(Q, Q_df, Q_pval),
    names_glue  = "{method_short}_{.value}"
  )

proteins_plei <- proteins_to_cad_plei %>%
  rename(plei_egger_intercept = egger_intercept,
         plei_egger_se = egger_intercept_se,
         plei_egger_pval = egger_intercept_pval
  )

proteins_combined <- reduce(
  list(proteins_wide, proteins_het_wide, proteins_plei),
  merge,
  by = c("id.exposure", "id.outcome", "outcome", "exposure", "protein"),
  all = TRUE
)

# Adding a column with the type of molecular trait
biomarkers_combined <- biomarkers_combined %>%
  rename(trait = metabolite_name) %>%
  mutate(trait_type = "biomarker")

glyc_trait_combined <- glyc_cad_trait_combined %>%
  rename(trait = metabolite_name) %>%
  mutate(trait_type = "glycaemic trait")

metabolites_combined <- metabolites_combined %>%
  rename(trait = metabolite_name) %>%
  mutate(trait_type = "metabolite")

proteins_combined <- proteins_combined %>%
  rename(trait = protein) %>%
  mutate(trait_type = "protein")

# Calculate odds ratios and confidence intervals for IVW, MR Egger, and Weighted median for biomarkers and glyc traits
glyc_trait_combined <- glyc_trait_combined %>%
  mutate(
    IVW_OR             = exp(IVW_b),
    IVW_CI_lower       = exp(IVW_b - 1.96 * IVW_se),
    IVW_CI_upper       = exp(IVW_b + 1.96 * IVW_se),

    Egger_OR           = exp(Egger_b),
    Egger_CI_lower     = exp(Egger_b - 1.96 * Egger_se),
    Egger_CI_upper     = exp(Egger_b + 1.96 * Egger_se),

    Weighted_Median_OR       = exp(Weighted_Median_b),
    Weighted_Median_CI_lower = exp(Weighted_Median_b - 1.96 * Weighted_Median_se),
    Weighted_Median_CI_upper = exp(Weighted_Median_b + 1.96 * Weighted_Median_se)
  ) %>%
  relocate(IVW_OR, IVW_CI_lower, IVW_CI_upper, .after = IVW_se) %>%
  relocate(Egger_OR, Egger_CI_lower, Egger_CI_upper, .after = Egger_se) %>%
  relocate(Weighted_Median_OR, Weighted_Median_CI_lower, Weighted_Median_CI_upper, .after = Weighted_Median_se)

biomarkers_combined <- biomarkers_combined %>%
  mutate(
    IVW_OR             = exp(IVW_b),
    IVW_CI_lower       = exp(IVW_b - 1.96 * IVW_se),
    IVW_CI_upper       = exp(IVW_b + 1.96 * IVW_se),

    Egger_OR           = exp(Egger_b),
    Egger_CI_lower     = exp(Egger_b - 1.96 * Egger_se),
    Egger_CI_upper     = exp(Egger_b + 1.96 * Egger_se),

    Weighted_Median_OR       = exp(Weighted_Median_b),
    Weighted_Median_CI_lower = exp(Weighted_Median_b - 1.96 * Weighted_Median_se),
    Weighted_Median_CI_upper = exp(Weighted_Median_b + 1.96 * Weighted_Median_se)
  ) %>%
  relocate(IVW_OR, IVW_CI_lower, IVW_CI_upper, .after = IVW_se) %>%
  relocate(Egger_OR, Egger_CI_lower, Egger_CI_upper, .after = Egger_se) %>%
  relocate(Weighted_Median_OR, Weighted_Median_CI_lower, Weighted_Median_CI_upper, .after = Weighted_Median_se)


proteins_combined <- proteins_combined %>%
    mutate(
    IVW_OR             = exp(IVW_b),
    IVW_CI_lower       = exp(IVW_b - 1.96 * IVW_se),
    IVW_CI_upper       = exp(IVW_b + 1.96 * IVW_se),

    Egger_OR           = exp(Egger_b),
    Egger_CI_lower     = exp(Egger_b - 1.96 * Egger_se),
    Egger_CI_upper     = exp(Egger_b + 1.96 * Egger_se),

    Weighted_Median_OR       = exp(Weighted_Median_b),
    Weighted_Median_CI_lower = exp(Weighted_Median_b - 1.96 * Weighted_Median_se),
    Weighted_Median_CI_upper = exp(Weighted_Median_b + 1.96 * Weighted_Median_se)
  ) %>%
  relocate(IVW_OR, IVW_CI_lower, IVW_CI_upper, .after = IVW_se) %>%
  relocate(Egger_OR, Egger_CI_lower, Egger_CI_upper, .after = Egger_se) %>%
  relocate(Weighted_Median_OR, Weighted_Median_CI_lower, Weighted_Median_CI_upper, .after = Weighted_Median_se)


metabolites_combined <- metabolites_combined %>%
    mutate(
    IVW_OR             = exp(IVW_b),
    IVW_CI_lower       = exp(IVW_b - 1.96 * IVW_se),
    IVW_CI_upper       = exp(IVW_b + 1.96 * IVW_se),

    Egger_OR           = exp(Egger_b),
    Egger_CI_lower     = exp(Egger_b - 1.96 * Egger_se),
    Egger_CI_upper     = exp(Egger_b + 1.96 * Egger_se),

    Weighted_Median_OR       = exp(Weighted_Median_b),
    Weighted_Median_CI_lower = exp(Weighted_Median_b - 1.96 * Weighted_Median_se),
    Weighted_Median_CI_upper = exp(Weighted_Median_b + 1.96 * Weighted_Median_se)
  ) %>%
  relocate(IVW_OR, IVW_CI_lower, IVW_CI_upper, .after = IVW_se) %>%
  relocate(Egger_OR, Egger_CI_lower, Egger_CI_upper, .after = Egger_se) %>%
  relocate(Weighted_Median_OR, Weighted_Median_CI_lower, Weighted_Median_CI_upper, .after = Weighted_Median_se)


# Making sure all the column names are the same
colnames(biomarkers_combined)
colnames(glyc_trait_combined)
colnames(metabolites_combined)
colnames(proteins_combined)


# Combining all of the trait tables for the second MR step
all_trait_to_cad <- bind_rows(proteins_combined, metabolites_combined, glyc_trait_combined, biomarkers_combined)

all_trait_to_cad <- all_trait_to_cad %>%
  rename_with(~ paste0(., "_step2"), .cols = -c(trait, trait_type))

# Make sure the metabolite names match between all_bmi_trait_chi_square and all_trait_to_cad
all_trait_to_cad <- all_trait_to_cad %>%
  mutate(
    trait_std = if_else(
      trait_type == "metabolite",
      trait %>%
        sub("^(.+) to total lipids in (.+) percentage$", "\\1 to total lipids ratio in \\2", .) %>%
        sub("^(.+) to total fatty acids percentage$", "ratio of \\1 to total fatty acids", .) %>%
        sub("^(.+) ratio$", "ratio of \\1", .),
      trait
    )
  )
# Check that everything matches (both should be character(0))
setdiff(all_trait_to_cad$trait_std, all_bmi_trait_chi_square$trait)
setdiff(all_bmi_trait_chi_square$trait, all_trait_to_cad$trait_std)

# Organise the columns so each methods' results are all together
all_trait_to_cad <- all_trait_to_cad %>%
  select(
    # identifiers first
    trait, trait_type, any_of("trait_original"),
    any_of(c("exposure", "id.exposure", "id.outcome")),

    matches("^IVW"),              # IVW_b, IVW_OR, IVW_pval, IVW_FDR ...
    matches("^Egger_"),
    matches("^Weighted_Median"),
    matches("^Simple_Median"),
    matches("^het_IVW"),
    matches("^het_Egger"),
    matches("^plei_egger"),
    contains("cML", ignore.case = TRUE),
    contains("conmix", ignore.case = TRUE),
    contains("raps", ignore.case = TRUE),

    everything()                  # anything left over at the end
  )

# Combining step 1, step 2, and Chi-square results
all_cad_res <- merge(
  all_bmi_trait_chi_square,
  all_trait_to_cad %>% rename(trait_original = trait),
  by.x = c("trait", "trait_type"),
  by.y = c("trait_std", "trait_type"),
  all = TRUE
)

# FDR for molecular traits that were significant in the Chi-square test
all_cad_res <- all_cad_res %>%
  mutate(
    IVW_FDR_step2 = ifelse(
      p_value_chi < 0.05,
      NA_real_,   # placeholder, filled in below
      NA_real_
    )
  )


# Calculate FDR only among chi-significant rows
chi_sig_idx <- which(all_cad_res$p_value_chi < 0.05)

all_cad_res$IVW_FDR_step2[chi_sig_idx] <- p.adjust(all_cad_res$IVW_pval_step2[chi_sig_idx], method = "fdr")

# Checking the total number of traits significant in step 2
cat("Total Chi-square-significant:", sum(all_cad_res$p_value_chi < 0.05, na.rm = TRUE), "\n")
cat("Total MR step 2 significant:", sum(all_cad_res$IVW_FDR_step2 < 0.05, na.rm = TRUE), "\n")

# Count per trait_type
all_cad_res %>%
  filter(IVW_FDR_step2 < 0.05) %>%
  count(trait_type)

# Names per trait_type
sig_traits <- all_cad_res %>%
  filter(IVW_FDR_step2 < 0.05) %>%
  select(trait_type, trait) %>%
  arrange(trait_type, trait)

print(sig_traits)

# Save all results for CAD
write.xlsx(
  all_cad_res,
  file = "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/FDR_for_all_molecular_traits_CAD_redone.xlsx"
)

# Additional check of the final FDR calculation with a different method
sig_chi <- all_cad_res %>%
  filter(p_value_chi < 0.05)

nrow(sig_chi)

min(sig_chi$p_value_chi)
max(sig_chi$p_value_chi)

final_sig_res <- sig_chi %>%
  mutate(IVW_FDR_step2 = p.adjust(IVW_pval_step2, method = "fdr"))

View(final_sig_res)

metabolites_fdr_step_2 <- final_sig_res %>%
  filter(trait_type == "metabolite")

min(metabolites_fdr_step_2$IVW_FDR_step2)
max(metabolites_fdr_step_2$IVW_FDR_step2)

sum(metabolites_raw$trait %in% metabolites_to_cad$trait)
sum(metabolites_to_cad$trait %in% metabolites_raw$trait)

nrow(metabolites_to_cad)
nrow(metabolites_raw)