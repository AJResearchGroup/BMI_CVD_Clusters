# TWO SAMPLE MR FOR PQTLS AND CAD

library(TwoSampleMR)
library(tibble)
library(tidyr)
library(dplyr)
library(openxlsx)
library(readxl)
library(writexl)

# Read in the credible set data from sun etal 2023
prt_cs = rio::import("~/Documents/Degree project/Coding/prots_cs_disc_ukbpp.xlsx")
cad <- vroom::vroom("~/Documents/IGP research assistant position/New CVD project/Saving all files from Pelle July 3 2026/BMI_CVD_project/CAD/cad.add.160614.website.txt")
head(prt_cs)


# Clean 
cpt= prt_cs %>% 
  select(1:10) %>% 
  separate('UKBPPP ProteinID', into = c("UKBPPP", "ProteinID", "Version", "vab"), sep = ":") %>% 
  separate(Variant_ID, into = c("Chromosome", "Position", "Ref_Allele", "Alt_Allele", "Type", "Version"), sep = ":")

# Retain biallelic pQTLs only
cpt_cln = cpt %>% 
  filter(nchar(Ref_Allele) == 1 & nchar(Alt_Allele) == 1)

# Rename variables
wfp = cpt_cln %>% 
  select(-ProteinID, -vab, -Type, -Version) %>% 
  rename(protein = UKBPPP,
         CHR = Chromosome,
         Pos = Position,
         NEA = Ref_Allele,
         EA = Alt_Allele,
         Beta = 'Beta(cond)',
         SE = 'SE(cond)',
         '-log10P' = '-log10(P)(cond)',
         EAF = 'ALT freq',
         cis_trans = 'Cis/trans') %>% 
  mutate(P = 10^(-(`-log10P`)))

head(wfp)

# Count the number of trans or cis for each protein
# Gene expression differences between species are driven by both cis and trans effects. Whereas cis effects are caused by genetic variants located on the same DNA molecule as the target gene, trans effects are due to genetic variants that affect diffusible elements. 
prot_xics <-  wfp %>% 
  group_by(protein) %>% 
  count(cis_trans) %>%  
  pivot_wider(names_from = cis_trans, values_from = n) %>% 
  rename(prot_abbrv = protein)

head(prot_xics)

# Select proteins with at least one cis and at least 3 SNPs in total 
useful_prots = prot_xics %>% 
  filter(cis >= 1 & cis + trans >= 3) 

# Get the proteins to use
proteins_to_use = wfp[wfp$protein %in% useful_prots$prot_abbrv,]

# Nest by protein to carry out modelling
nested_prots = proteins_to_use %>% 
  nest(.by = protein)

head(nested_prots)



df =  wfp %>%
  unite(., c("CHR", "Pos"), col = "SNP" ,sep = ":")

cad_snp = cad  %>%
  unite(., c("chr", "bp_hg19"), col = "SNP" ,sep = ":")

# Get str data: outcome data also in protein file
cad2 <-cad_snp[cad_snp$SNP %in% df$SNP,]

# We had 8 SNPs that were duplicated, so we removed the ones starting with 'chr'
notunique_cad2 <- cad2 %>%
  group_by(SNP) %>%
  filter(n() > 1) %>%
  ungroup()

rm_ch_fromnotunique_cad2 <- notunique_cad2[grepl("^chr", notunique_cad2$markername),]

cad_clean <- anti_join(cad2, rm_ch_fromnotunique_cad2)

cad_new <- distinct(cad_clean)


colnames(cad_new) <- c("rsID", "SNP", "EA", "NEA", "EAF", "median_info", "model", "Beta", "SE", "P", "het_pvalue", "n_studies")

# Analysis
nested_models = nested_prots %>%
  mutate(mr_mods = purrr::map2(data, protein, function(df, prot) {
    tryCatch({ 
    
    # Ensure EAF is numeric in both datasets
    df$EAF <- as.numeric(df$EAF)
    cad_new$EAF <- as.numeric(cad_new$EAF)
    
    # Format exposure data
    fmtd = df %>%
      mutate(phenotype = "protein") %>%
      TwoSampleMR::format_data(type = "exposure",
                               phenotype_col = "phenotype",
                               snp_col = "rsID",
                               effect_allele_col = "EA",
                               other_allele_col = "NEA",
                               beta_col = "Beta",
                               se_col = "SE",
                               pval_col = "P",
                               eaf_col = "EAF")
    
    # Ensure formatted exposure data is not empty
    if (nrow(fmtd) == 0) return(NULL)
    
    # Filter outcome data
    cad_prt = cad_new %>%
      filter(rsID %in% df$rsID) %>%
      dplyr::select(rsID, EA, NEA, Beta, SE, P, EAF) %>%
      mutate(phenotype = "Coronary artery disease") %>%
      TwoSampleMR::format_data(type = "outcome",
                               phenotype_col = "phenotype",
                               snp_col = "rsID",
                               effect_allele_col = "EA",
                               other_allele_col = "NEA",
                               beta_col = "Beta",
                               se_col = "SE",
                               pval_col = "P",
                               eaf_col = "EAF")
    
    # Ensure outcome data is not empty
    if (nrow(cad_prt) == 0) return(NULL)
    
    # Harmonize data
    hmz = TwoSampleMR::harmonise_data(fmtd, cad_prt)
    
    # Ensure harmonization contains 'mr_keep' and SNPs were retained    
    if (!"mr_keep" %in% colnames(hmz) || sum(hmz$mr_keep, na.rm = TRUE) <= 3) { message("Too few SNPs: ", prot); return(NULL) }

    # Run MR analysis
    mr_res = TwoSampleMR::mr(hmz, method_list = c("mr_ivw", "mr_egger_regression", "mr_weighted_median", "mr_simple_median")) %>%
      data.frame()
    
    
    # Heterogeneity 
    het <- tryCatch(
      TwoSampleMR::mr_heterogeneity(hmz) %>%
        as_tibble() %>%
        dplyr::select(id.exposure, id.outcome, method, Q, Q_df, Q_pval),
      error = function(e) {
        message("Heterogeneity failed: ", e$message)
        NULL
      }
    )

    # Pleiotropy 
    pleio <- tryCatch(
      TwoSampleMR::mr_pleiotropy_test(hmz) %>%
        as_tibble() %>%
        transmute(id.exposure, id.outcome,
                  method = "MR Egger",   # matches the method name in mr_res
                  egger_intercept,
                  egger_intercept_se   = se,
                  egger_intercept_pval = pval),
      error = function(e) {
        message("Pleiotropy failed: ", e$message)
        NULL
      }
    )

    # Merge the diagnostics onto the MR results
    out <- mr_res
    if (!is.null(het))   out <- left_join(out, het,   by = c("id.exposure", "id.outcome", "method"))
    if (!is.null(pleio)) out <- left_join(out, pleio, by = c("id.exposure", "id.outcome", "method"))

    out
  }, error = function(e) {
    message("Skipped ", prot, ": ", e$message)
    NULL
  })
}))



head(nested_models)

# Unnest results into a dataframe
newmods = nested_models %>% 
  select(1, mr_mods) %>% 
  unnest(., cols = mr_mods)


newmods$OR <- exp(newmods$b)
newmods$CI_lower <- exp(newmods$b - 1.96 * newmods$se)
newmods$CI_upper <- exp(newmods$b + 1.96 * newmods$se)



inverse_cad <- newmods[which(newmods$method == "Inverse variance weighted"),]

# Saving the results
het_cols  <- c("Q", "Q_df", "Q_pval")
plei_cols <- c("egger_intercept", "egger_intercept_se", "egger_intercept_pval")
id_cols   <- c("protein", "id.exposure", "id.outcome", "exposure", "outcome", "method", "nsnp")

# Sheet 1: MR estimates (diagnostic columns removed)
mr_sheet <- newmods %>%
  select(-any_of(c(het_cols, plei_cols)))

# Sheet 2: heterogeneity (IVW and Egger rows only)
het_sheet <- newmods %>%
  filter(!is.na(Q)) %>%
  select(any_of(id_cols), all_of(het_cols))

# Sheet 3: pleiotropy (Egger intercept, one row per protein)
plei_sheet <- newmods %>%
  filter(!is.na(egger_intercept)) %>%
  select(any_of(id_cols), all_of(plei_cols))

write.xlsx(
  list("MR results"    = mr_sheet,
       "Heterogeneity" = het_sheet,
       "Pleiotropy"    = plei_sheet),
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_cad_proteins_redone.xlsx",
  rowNames = FALSE
)