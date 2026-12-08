# Performing the chi-square test and modified chi-square test for each molecular trait to assess between-cluster heterogeneity for CAD

library(readxl)
library(dplyr)
library(openxlsx)

all_bmi_trait_cad <- read_xlsx("~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/FDR_for_all_molecular_traits_step_1_CAD.xlsx", sheet = 1)

# Clinical biomarkers
biomarkers <- all_bmi_trait_cad %>%
  filter(trait_type == "biomarker")

# Double check they all passed FDR
sum(biomarkers$IVW_FDR > 0.05)
sum(biomarkers$IVW_FDR < 0.05)
nrow(biomarkers)

# Get the set of biomarkers that were FDR-significant in cluster 1
sig_biomarkers_either_cluster <- biomarkers %>%
  filter(cluster %in% c("1", "2"), IVW_FDR < 0.05) %>%
  distinct(trait) %>%
  pull(trait)

testable_biomarkers <- biomarkers %>%
  filter(trait %in% sig_biomarkers_either_cluster)

# Check if any biomarkers are missing clusters
single_cluster_biomarkers <- testable_biomarkers %>%
  count(trait) %>%
  filter(n < 2)

single_cluster_biomarkers

# Run heterogeneity test only on biomarkers with >= 2 clusters
het_results_biomarkers <- testable_biomarkers %>%
  group_by(trait) %>%
  summarise(
    n_clusters = n(),
    beta_bar   = sum((1/IVW_se^2) * IVW_b) / sum(1/IVW_se^2),
    T_stat     = sum((1/IVW_se^2) * (IVW_b - beta_bar)^2),
    df         = n() - 1,
    p_value    = pchisq(T_stat, df = df, lower.tail = FALSE),
    .groups = "drop"
  )

het_results_biomarkers

het_results_biomarkers <- het_results_biomarkers %>%
  mutate(trait_type = "biomarker")

cat("Total number of biomarkers significant after Chi-square test:", sum(het_results_biomarkers$p_value < 0.05, na.rm = TRUE), "\n")

write.xlsx(
  het_results_biomarkers,
  file = "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_biomarkers.xlsx"
)

# Glycaemic traits
glyc_traits <- all_bmi_trait_cad %>%
  filter(trait_type == "glycaemic trait")

# Double check they all passed FDR
sum(glyc_traits$IVW_FDR > 0.05)
sum(glyc_traits$IVW_FDR < 0.05)
nrow(glyc_traits)

# Get the set of glyc traits that were FDR-significant in cluster 1
sig_glyc_traits_either_cluster <- glyc_traits %>%
  filter(cluster %in% c("1", "2"), IVW_FDR < 0.05) %>%
  distinct(trait) %>%
  pull(trait)

testable_glyc_traits <- glyc_traits %>%
  filter(trait %in% sig_glyc_traits_either_cluster)

# Check if any glyc traits are missing clusters
single_cluster_glyc_traits <- testable_glyc_traits %>%
  count(trait) %>%
  filter(n < 2)

single_cluster_glyc_traits

# Run heterogeneity test only on glyc traits with >= 2 clusters
het_results_glyc_traits <- testable_glyc_traits %>%
  group_by(trait) %>%
  summarise(
    n_clusters = n(),
    beta_bar   = sum((1/IVW_se^2) * IVW_b) / sum(1/IVW_se^2),
    T_stat     = sum((1/IVW_se^2) * (IVW_b - beta_bar)^2),
    df         = n() - 1,
    p_value    = pchisq(T_stat, df = df, lower.tail = FALSE),
    .groups = "drop"
  )

het_results_glyc_traits


het_results_glyc_traits <- het_results_glyc_traits %>%
  mutate(trait_type = "glycaemic trait")

cat("Total number of glyc traits significant after Chi-square test:", sum(het_results_glyc_traits$p_value < 0.05, na.rm = TRUE), "\n")

write.xlsx(
  het_results_glyc_traits,
  file = "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_glyc_traits.xlsx"
)


# Proteins
proteins <- all_bmi_trait_cad %>%
  filter(trait_type == "protein")

# Double check they all passed FDR
sum(proteins$IVW_FDR > 0.05)
sum(proteins$IVW_FDR < 0.05)
nrow(proteins)

# Get the set of proteins that were FDR-significant in cluster 1
sig_proteins_either_cluster <- proteins %>%
  filter(cluster %in% c("1", "2"), IVW_FDR < 0.05) %>%
  distinct(trait) %>%
  pull(trait)

testable_proteins <- proteins %>%
  filter(trait %in% sig_proteins_either_cluster)

# Check if any proteins are missing clusters
single_cluster_proteins <- testable_proteins %>%
  count(trait) %>%
  filter(n < 2)

single_cluster_proteins

# Run heterogeneity test only on proteins with >= 2 clusters
het_results_proteins <- testable_proteins %>%
  group_by(trait) %>%
  summarise(
    n_clusters = n(),
    beta_bar   = sum((1/IVW_se^2) * IVW_b) / sum(1/IVW_se^2),
    T_stat     = sum((1/IVW_se^2) * (IVW_b - beta_bar)^2),
    df         = n() - 1,
    p_value    = pchisq(T_stat, df = df, lower.tail = FALSE),
    .groups = "drop"
  )

het_results_proteins

het_results_proteins <- het_results_proteins %>%
  mutate(trait_type = "protein")

cat("Total number of proteins significant after Chi-square test:", sum(het_results_proteins$p_value < 0.05, na.rm = TRUE), "\n")

write.xlsx(
  het_results_proteins,
  file = "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_proteins.xlsx"
)

# Metabolites
metabolites <- all_bmi_trait_cad %>%
  filter(trait_type == "metabolite")

# Double check they all passed FDR
sum(metabolites$IVW_FDR > 0.05)
sum(metabolites$IVW_FDR < 0.05)
nrow(metabolites)

# Get the set of metabolites that were FDR-significant in cluster 1
sig_metabolites_either_cluster <- metabolites %>%
  filter(cluster %in% c("1", "2"), IVW_FDR < 0.05) %>%
  distinct(trait) %>%
  pull(trait)

testable_metabolites <- metabolites %>%
  filter(trait %in% sig_metabolites_either_cluster)

# Check if any metabolites are missing clusters
single_cluster_metabolites <- testable_metabolites %>%
  count(trait) %>%
  filter(n < 2)

single_cluster_metabolites

# Run heterogeneity test only on metabolites with >= 2 clusters
het_results_metabolites <- testable_metabolites %>%
  group_by(trait) %>%
  summarise(
    n_clusters = n(),
    beta_bar   = sum((1/IVW_se^2) * IVW_b) / sum(1/IVW_se^2),
    T_stat     = sum((1/IVW_se^2) * (IVW_b - beta_bar)^2),
    df         = n() - 1,
    p_value    = pchisq(T_stat, df = df, lower.tail = FALSE),
    .groups = "drop"
  )

het_results_metabolites

het_results_metabolites <- het_results_metabolites %>%
  mutate(trait_type = "metabolite")

cat("Total number of metabolites significant after Chi-square test:", sum(het_results_metabolites$p_value < 0.05, na.rm = TRUE), "\n")

write.xlsx(
  het_results_metabolites,
  file = "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/chi_square_results_CAD_metabolites.xlsx"
)
