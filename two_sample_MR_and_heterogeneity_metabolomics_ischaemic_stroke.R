# TWO SAMPLE MR FOR METABOLOMICS AND STROKE

library(TwoSampleMR)
library(readxl)
library(tidyr)
library(dplyr)
library(tidyverse)
library(writexl)
library(openxlsx)
library(tibble)


# With the old genome build
#mtb_cs = rio::import("/proj/sens2017538/nobackup/Tijana/Metabolomics_HC/meta_EUR_all_lead_variants.tsv")

# With the new genome build - from 38 to 37 so that it matches with the stroke GWAS
mtb_cs = read_excel("~/Documents/IGP research assistant position/New CVD project/BMI-CVD codes/mtb_cs_hg19_new_try_3.xlsx")
Strok <- vroom::vroom("~/Documents/IGP research assistant position/New CVD project/Saving all files from Pelle July 3 2026/BMI_CVD_project/Stroke/Meta_IS_BothMandF_GIGA_EA_allfiles_metaAnalyseSEbased_wogc_2021June11_NeNs3rdDp1e6.gwascatalog.tsv_2")
head(mtb_cs)

#############################################
# Clean 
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

colnames(strok_new1) <- c("SNP", "EAF", "Beta", "SE", "P", "OR", "ci_lower", "ci_upper", "EA", "NEA", "rsID")


# Model the nested data
strok_new2 <- strok_new1[,c("SNP", "NEA", "EA", "rsID", "Beta", "SE", "EAF", "P")]
colnames(strok_new2)[colnames(strok_new2) == "rsID"] <- "rsid"

nested_models = nested_prots %>%
  mutate(mr_mods = lapply(data, function(df) {
    
    # Ensure EAF is numeric in both datasets
    df$EAF <- as.numeric(df$EAF)
    strok_new2$EAF <- as.numeric(strok_new2$EAF)
    
    # Format exposure data
    fmtd = df %>%
      mutate(phenotype = "metabolite") %>%
      TwoSampleMR::format_data(type = "exposure",
                               phenotype_col = "phenotype",
                               snp_col = "rsid",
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
      filter(rsid %in% df$rsid) %>%
      dplyr::select(rsid, EA, NEA, Beta, SE, P, EAF) %>%
      mutate(phenotype = "Ischemic Stroke") %>%
      TwoSampleMR::format_data(type = "outcome",
                               phenotype_col = "phenotype",
                               snp_col = "rsid",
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
    if (!"mr_keep" %in% colnames(hmz) || sum(hmz$mr_keep, na.rm = TRUE) <= 3) return(NULL)
    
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
id_cols   <- c("metabolite", "id.exposure", "id.outcome", "exposure", "outcome", "method", "nsnp")

# Sheet 1: MR estimates (diagnostic columns removed)
mr_sheet <- newmods %>%
  select(-any_of(c(het_cols, plei_cols)))

# Sheet 2: heterogeneity (IVW and Egger rows only)
het_sheet <- newmods %>%
  filter(!is.na(Q)) %>%
  select(any_of(id_cols), all_of(het_cols))

# Sheet 3: pleiotropy (Egger intercept, one row per metabolite)
plei_sheet <- newmods %>%
  filter(!is.na(egger_intercept)) %>%
  select(any_of(id_cols), all_of(plei_cols))

write.xlsx(
  list("MR results"    = mr_sheet,
       "Heterogeneity" = het_sheet,
       "Pleiotropy"    = plei_sheet),
  "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/mr_results_stroke_metabolites_redone.xlsx",
  rowNames = FALSE
)