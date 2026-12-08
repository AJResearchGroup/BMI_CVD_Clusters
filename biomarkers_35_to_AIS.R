## Blood and urine biomarkers association with ischaemic stroke

# Load libraries
library(tidyverse)
library(writexl)

# Function to loop each biomarker and perform tsmr: clusters not needed

# Load snps map data
snp_map <- rio::import("/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/snp_map_1kg.txt") %>%
  unite("chr_pos", Chr:Pos, sep = ":", remove = TRUE) %>%
  distinct(chr_pos, .keep_all = TRUE) %>%
  select(chr_pos, rsid)  # keep only these 2 columns

# Read in AIS data
Strok <- rio::import("/home/tijst09/BMI_CVD_project/Stroke/Meta_IS_BothMandF_GIGA_EA_allfiles_metaAnalyseSEbased_wogc_2021June11_NeNs3rdDp1e6.gwascatalog.tsv_2", format = "tsv")

strok = Strok  %>%
  unite(., c("chromosome", "base_pair_location"), col = "SNP" ,sep = ":")

strok_new1 <- distinct(strok)

colnames(strok_new1) <- c("SNP", "EAF", "Beta", "SE", "P", "OR", "ci_lower", "ci_uppwe", "EA", "NEA")

# Model the nested data
# Add the rsID column to strok_new1 using the snp_map
strok_new1 <- strok_new1 %>%
  left_join(snp_map %>% select(chr_pos, rsid), by = c("SNP" = "chr_pos")) %>%
  filter(!is.na(rsid))

# Too much memory is used for this session, so remove Strok and strok immediately after making strok_new1
rm(Strok)
rm(strok)
gc()  

# Create list file
lfs <- list.files(path = "/home/tijst09/BMI_CVD_project/Molecular_traits_BMI_GWAS_files/", pattern = ".imp.gz", full.names = TRUE)

lfs_test <- lfs[1]

# First create a nested dataframe from the file list
nested_met <- tibble(file = lfs) %>%
  mutate(metabolite_name = gsub(".imp.gz", "", basename(file)))

# Then run the models
nested_met_mr <- nested_met %>%
  mutate(mr_mods = lapply(file, function(m, strok_new1, snp_map) {
    
    # Use tryCatch to return a list 
    result <- tryCatch({
      metabolite <- vroom::vroom(m)
      message("✓ metabolite loaded: ", nrow(metabolite), " rows")
      
      metabolite_2 <- metabolite %>% 
        separate(MarkerName, into = c("chr_pos", "ot"), sep = "_", extra = "drop", remove = TRUE) %>% 
        filter(nchar(REF) == 1 & nchar(ALT) == 1) %>% 
        select(chr_pos, REF, ALT, Effect, StdErr, `P-value`, MAF) %>% 
        rename(NEA = REF, EA = ALT, Beta = Effect, SE = StdErr, Pval = `P-value`) %>% 
        filter(Pval < 5e-8) %>%   # filter before the join because of the memory
        left_join(snp_map, by = "chr_pos")   # snp_map joins onto the filtered metabolite data
       
      
      message("✓ metabolite_2: ", nrow(metabolite_2), " rows")
      
      exp_df <- metabolite_2 %>% 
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
      
      out_data <- strok_new1 %>%
        filter(rsid %in% clumped_exp_df$SNP) %>%
        filter(!is.na(rsid)) %>%
        mutate(phenotype = "AIS")
      message("✓ out_data: ", nrow(out_data), " rows")
      
      out_data_formatted <- TwoSampleMR::format_data(
        out_data, type = "outcome",
        snp_col           = "rsid",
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
    
  }, strok_new1 = strok_new1, snp_map = snp_map))


# Save results
saveRDS(nested_met_mr, "/home/tijst09/BMI_CVD_project/Results/biomarker_35_to_AIS.rds")


# Extract just the MR results
met_mr_results <- nested_met_mr %>%
  select(metabolite_name, mr_mods) %>%
  filter(!sapply(mr_mods, is.null)) %>%   # remove biomarkers that returned NULL
  mutate(MR = lapply(mr_mods, function(x) x$MR)) %>%
  select(metabolite_name, MR) %>%
  unnest(cols = MR)

# Add OR and CIs (TwoSampleMR uses 'b' and 'se', not 'Beta' and 'SE')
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
           "/home/tijst09/BMI_CVD_project/Results/mr_results_AIS_35_biomarkers.xlsx")


# Checking the number of biomarkers analysed by IVW with a p-value below 0.05/1614
ais_res <- filter(newmods, method == "Inverse variance weighted")
sum(ais_res$pval < 0.05/nrow(ais_res))
