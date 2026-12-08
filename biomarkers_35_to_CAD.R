## Blood and urine biomarkers association with CAD

# Load libraries
library(tidyverse)
library(writexl)

# Function to loop each biomarker and perform tsmr: clusters not needed

# Read in CAD data
cad = rio::import("/home/tijst09/BMI_CVD_project/CAD/cad.add.160614.website.txt")

# Make the SNP column using the chromosome and base pair position, and remove duplicates
# We had 8 SNPs that were duplicated, so we removed the ones starting with 'chr'
cad_new <- cad %>%
  unite(c("chr", "bp_hg19"), col = "SNP", sep = ":") %>%  
  group_by(SNP) %>%
  filter(!(n() > 1 & grepl("^chr", markername))) %>%
  ungroup() %>%
  distinct()

# Rename cad_new and check the structure
colnames(cad_new) <- c("rsID", "SNP", "EA", "NEA", "EAF", "median_info", "model", "Beta", "SE", "P", "het_pvalue", "n_studies")
str(cad_new)

# Model the nested data
# Create list file
lfs <- list.files(path = "/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/", pattern = ".imp.gz", full.names = TRUE)

# Load snps map data
snp_map <- rio::import("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/snp_map_1kg.txt") %>%
  unite("chr_pos", Chr:Pos, sep = ":", remove = TRUE) %>%
  distinct(chr_pos, .keep_all = TRUE)

#lfs_test <- lfs[1]

# First create a nested dataframe from the file list
nested_met <- tibble(file = lfs) %>%
  mutate(metabolite_name = gsub(".imp.gz", "", basename(file)))


# Then run the models
nested_met_mr <- nested_met %>%
  mutate(mr_mods = lapply(file, function(m, cad_new, snp_map) {
    
    # Use tryCatch to return a list 
    result <- tryCatch({
      metabolite <- vroom::vroom(m)
      message("✓ metabolite loaded: ", nrow(metabolite), " rows")
      
      metabolite_2 <- metabolite %>% 
        separate(MarkerName, into = c("chr_pos", "ot"), sep = "_", extra = "drop", remove = TRUE) %>% 
        filter(nchar(REF) == 1 & nchar(ALT) == 1) %>% 
        select(chr_pos, REF, ALT, Effect, StdErr, `P-value`, MAF) %>% 
        rename(NEA = REF, EA = ALT, Beta = Effect, SE = StdErr, Pval = `P-value`) %>% 
        left_join(snp_map, ., by = "chr_pos")
      message("✓ metabolite_2: ", nrow(metabolite_2), " rows")
      
      exp_df <- metabolite_2 %>% 
        filter(Pval < 5e-8) %>% 
        mutate(phenotype = gsub(".imp.gz", "", basename(m)))
      message("✓ exp_df: ", nrow(exp_df), " rows")
      
      exp_df_format <- TwoSampleMR::format_data(
        exp_df, type = "exposure",
        snp_col           = "rsid",
        phenotype_col     = "phenotype",
        beta_col          = "Beta",
        se_col            = "SE",
        effect_allele_col = "EA",
        other_allele_col  = "NEA",
        eaf_col           = "MAF",
        pval_col          = "Pval"
      )
      message("✓ exp_df_format: ", nrow(exp_df_format), " rows")
      
      clumped_exp_df <- ieugwasr::ld_clump(
        exp_df_format %>% rename(rsid = SNP, pval = pval.exposure),
        plink_bin = genetics.binaRies::get_plink_binary(),
        bfile     = "/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/EUR",
        clump_kb  = 500
      ) %>% rename(SNP = rsid)
      message("✓ clumped_exp_df: ", nrow(clumped_exp_df), " rows")
      
      out_data <- cad_new %>%
        filter(rsID %in% clumped_exp_df$SNP) %>%
        filter(!is.na(rsID)) %>%
        mutate(phenotype = "CAD")
      message("✓ out_data: ", nrow(out_data), " rows")
      
      out_data_formatted <- TwoSampleMR::format_data(
        out_data, type = "outcome",
        snp_col           = "rsID",
        phenotype_col     = "phenotype",
        beta_col          = "Beta",
        se_col            = "SE",
        effect_allele_col = "EA",
        other_allele_col  = "NEA",
        eaf_col           = "EAF",
        pval_col          = "P"
      )
      message("✓ out_data_formatted: ", nrow(out_data_formatted), " rows")
      
      # Return as a list 
      list(exposure = clumped_exp_df, outcome = out_data_formatted)
      
    }, error = function(e) {
      message("Error in exposure/outcome data prep: ", e$message)
      return(NULL)
    })
    
    # Check the result
    if (is.null(result)) {
      message("No data available for: ", basename(m))
      return(NULL)
    }
    
    # Assign cleanly in the main function body
    exposure_data <- result$exposure
    outcome_data  <- result$outcome
    
    if (nrow(exposure_data) == 0) {
      message("No exposure data available for: ", basename(m))
      return(NULL)
    }
    
    if (nrow(outcome_data) == 0) {
      message("No outcome data available for: ", basename(m))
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
      message("No harmonized data available for: ", basename(m))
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
      message("Error in MR analysis: ", e$message)
      return(NULL)
    })
    
    if (is.null(mr_res) || nrow(mr_res) == 0) {
      message("No MR results available for: ", basename(m))
      return(NULL)
    }
    
    # Run heterogeneity
    het <- tryCatch({
      TwoSampleMR::mr_heterogeneity(hm_data) %>% tibble()
    }, error = function(e) {
      message("Error in heterogeneity analysis: ", e$message)
      return(NULL)
    })
    
    if (is.null(het) || nrow(het) == 0) {
      message("No heterogeneity results available for: ", basename(m))
      return(NULL)
    }
    
    # Run pleiotropy
    pleio <- tryCatch({
      TwoSampleMR::mr_pleiotropy_test(hm_data)
    }, error = function(e) {
      message("Error in pleiotropy analysis: ", e$message)
      return(NULL)
    })
    
    # Collect results
    myres <- list(MR        = mr_res,
                  hetero    = het,
                  plei_test = pleio)
    return(myres)
    
  }, cad_new = cad_new, snp_map = snp_map))


# Save results
saveRDS(nested_met_mr, "/home/tijst09/BMI_CVD_project/Results/biomarker_35_to_CAD.rds")

# Extract just the MR results
met_mr_results <- nested_met_mr %>%
  select(metabolite_name, mr_mods) %>%
  filter(!sapply(mr_mods, is.null)) %>%   # remove biomarkers that returned NULL
  mutate(MR = lapply(mr_mods, function(x) x$MR)) %>%
  select(metabolite_name, MR) %>%
  unnest(cols = MR)

# Add OR and CIs 
met_mr_results <- met_mr_results %>%
  mutate(
    OR       = exp(b),
    CI_lower = exp(b - 1.96 * se),
    CI_upper = exp(b + 1.96 * se)
  )

# Extract heterogeneity results
met_het_results <- nested_met_mr %>%
  select(metabolite_name, mr_mods) %>%
  filter(!sapply(mr_mods, is.null)) %>%
  mutate(hetero = lapply(mr_mods, function(x) x$hetero)) %>%
  select(metabolite_name, hetero) %>%
  unnest(cols = hetero)

# Extract pleiotropy results
met_pleio_results <- nested_met_mr %>%
  select(metabolite_name, mr_mods) %>%
  filter(!sapply(mr_mods, is.null)) %>%
  mutate(pleio = lapply(mr_mods, function(x) x$plei_test)) %>%
  select(metabolite_name, pleio) %>%
  unnest(cols = pleio)

# Save
write_xlsx(list(MR          = met_mr_results,
                Heterogeneity = met_het_results,
                Pleiotropy    = met_pleio_results),
           "/home/tijst09/BMI_CVD_project/Results/mr_results_CAD_35_biomarkers.xlsx")

# Checking the number of biomarkers analysed by IVW with a p-value below 0.05/1614
cad_res <- filter(newmods, method == "Inverse variance weighted")
sum(cad_res$pval < 0.05/nrow(cad_res))


################
# Test
# Step 1 - read the file
m <- lfs[1]
metabolite <- vroom::vroom(m)
head(metabolite)

# Step 2 - check after filtering for genome-wide significant SNPs
metabolite_2 <- metabolite %>% 
  separate(MarkerName, into = c("chr_pos", "ot"), sep = "_", extra = "drop", remove = TRUE) %>% 
  filter(nchar(REF) == 1 & nchar(ALT) == 1) %>% 
  select(chr_pos, REF, ALT, Effect, StdErr, `P-value`, MAF) %>% 
  rename(NEA  = REF, 
         EA   = ALT, 
         Beta = Effect, 
         SE   = StdErr, 
         Pval = `P-value`) %>% 
  left_join(snp_map, ., by = "chr_pos")

# Step 3 - how many SNPs pass p < 5e-8?
exp_df <- metabolite_2 %>% filter(Pval < 5e-8)
nrow(exp_df)
head(exp_df)


exp_df_format <- TwoSampleMR::format_data(
  exp_df, type = "exposure",
  snp_col           = "rsid",
  phenotype_col     = "phenotype",
  beta_col          = "Beta",
  se_col            = "SE",
  effect_allele_col = "EA",
  other_allele_col  = "NEA",
  eaf_col           = "MAF",
  pval_col          = "Pval"
)

exp_df <- exp_df %>% mutate(phenotype = gsub(".imp.gz", "", basename(m)))

clumped_exp_df <- ieugwasr::ld_clump(
  exp_df_format %>% rename(rsid = SNP, pval = pval.exposure),
  plink_bin = genetics.binaRies::get_plink_binary(),
  bfile     = "/Users/tijst573/Documents/IGP research assistant position/New CVD project/GWASs/EUR",
  clump_kb  = 500
) %>% rename(SNP = rsid)

# Step 5 - how many clumped SNPs match cad_new?
nrow(clumped_exp_df)
head(clumped_exp_df$SNP)

sum(clumped_exp_df$SNP %in% cad_new$rsID)  
head(cad_new$rsID)                          


out_data <- cad_new %>%
  filter(rsID %in% clumped_exp_df$SNP) %>%
  filter(!is.na(rsID)) %>%
  mutate(phenotype = "CAD")

nrow(out_data)
colnames(out_data)

out_data_formatted <- TwoSampleMR::format_data(
  out_data, type = "outcome",
  snp_col           = "rsID",
  phenotype_col     = "phenotype",
  beta_col          = "Beta",
  se_col            = "SE",
  effect_allele_col = "EA",
  other_allele_col  = "NEA",
  eaf_col           = "EAF",
  pval_col          = "P"
)
