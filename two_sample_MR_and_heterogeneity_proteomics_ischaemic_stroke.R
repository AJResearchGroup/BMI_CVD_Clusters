# TWO SAMPLE MR FOR ISCHEMIC STROKE AND PROTEINS

library(TwoSampleMR)
library(tidyr)
library(dplyr)
library(openxlsx)
library(readxl)
library(tibble)
library(writexl)
library(tidyverse)

# Read in the credible set data from sun etal 2023
prt_cs = rio::import("~/Documents/Degree project/Coding/prots_cs_disc_ukbpp.xlsx")
Strok <- vroom::vroom("~/Documents/IGP research assistant position/New CVD project/Saving all files from Pelle July 3 2026/BMI_CVD_project/Stroke/Meta_IS_BothMandF_GIGA_EA_allfiles_metaAnalyseSEbased_wogc_2021June11_NeNs3rdDp1e6.gwascatalog.tsv_2")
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

strok = Strok  %>%
  unite(., c("chromosome", "base_pair_location"), col = "SNP" ,sep = ":")

# Get str data: outcome data also in protein file
Strok2 <-strok[strok$SNP %in% df$SNP,]
# Add snps: for getting rs'ids to outcome file
dsnps = select(df, rsID, SNP)
# Add rsids and format
d2 <- left_join(Strok2, dsnps, by = "SNP")
strok_new1 <- distinct(d2)

colnames(strok_new1) <- c("SNP", "EAF", "Beta", "SE", "P", "OR", "ci_lower", "ci_uppwe", "EA", "NEA", "rsID")

# Model the nested data
strok_new2 <- strok_new1[,c("SNP", "NEA", "EA", "rsID", "Beta", "SE", "EAF", "P")]

nested_models = nested_prots %>%
  mutate(mr_mods = purrr::map2(data, protein, function(df, prot) {
    tryCatch({ 
    # Ensure EAF is numeric in both datasets
    df$EAF <- as.numeric(df$EAF)
    strok_new2$EAF <- as.numeric(strok_new2$EAF)
    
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
    stroke_prt = strok_new2 %>%
      filter(rsID %in% df$rsID) %>%
      dplyr::select(rsID, EA, NEA, Beta, SE, P, EAF) %>%
      mutate(phenotype = "Ischemic Stroke") %>%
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
    if (nrow(stroke_prt) == 0) return(NULL)
    
    # Harmonize data
    hmz = TwoSampleMR::harmonise_data(fmtd, stroke_prt)
    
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



inverse_stroke <- newmods[which(newmods$method == "Inverse variance weighted"),]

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
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_stroke_proteins_redone.xlsx",
  rowNames = FALSE
)