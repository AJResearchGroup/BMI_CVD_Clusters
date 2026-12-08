# Combining the BMI --> protein results into an excel file

library(dplyr)
library(purrr)
library(writexl)


# AIS clusters
rds_files <- list.files("/home/tijst09/BMI_CVD_project/Results/BMI_proteins/",
                        pattern = "_res_ais_prot\\.rds$",
                        full.names = TRUE, recursive = TRUE)

extract_protein <- function(filepath) {
  protein_name <- sub("_res_ais_prot\\.rds$", "", basename(filepath))
  res <- tryCatch(readRDS(filepath), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  
  # Iterate over named cluster elements directly
  imap_dfr(res, function(sl, cluster_name) {
    mr   <- sl$MR
    het  <- sl$hetero
    plei <- sl$pleiotropy
    qc   <- sl$qcdf
    
    if (is.null(mr) || nrow(mr) == 0) return(NULL)
    
    n_pre_qc  <- if (!is.null(qc)) qc$pre_QC_SNPs[1]  else NA
    n_post_qc <- if (!is.null(qc)) qc$post_QC_SNPs[1] else NA
    
    id_exposure <- mr$id.exposure[1]
    id_outcome  <- mr$id.outcome[1]
    
    # MR methods 
    methods <- list(
      IVW             = "Inverse variance weighted",
      Egger           = "MR Egger",
      Weighted_Median = "Weighted median",
      Simple_Median = "Simple median"
    )
    
    mr_cols <- map_dfc(names(methods), function(prefix) {
      row <- mr[mr$method == methods[[prefix]], ]
      tibble(
        "{prefix}_b"    := if (nrow(row) > 0) row$b[1]    else NA_real_,
        "{prefix}_se"   := if (nrow(row) > 0) row$se[1]   else NA_real_,
        "{prefix}_pval" := if (nrow(row) > 0) row$pval[1] else NA_real_,
        "{prefix}_nsnp" := if (nrow(row) > 0) row$nsnp[1] else NA_real_
      )
    })
    
    # Heterogeneity 
    het_methods <- list(IVW = "Inverse variance weighted", Egger = "MR Egger")
    
    het_cols <- map_dfc(names(het_methods), function(prefix) {
      row <- if (!is.null(het) && nrow(het) > 0) het[het$method == het_methods[[prefix]], ] else data.frame()
      tibble(
        "het_{prefix}_Q"      := if (nrow(row) > 0) row$Q[1]      else NA_real_,
        "het_{prefix}_Q_df"   := if (nrow(row) > 0) row$Q_df[1]   else NA_real_,
        "het_{prefix}_Q_pval" := if (nrow(row) > 0) row$Q_pval[1] else NA_real_
      )
    })
    
    # Pleiotropy 
    plei_cols <- tibble(
      plei_egger_intercept = if (!is.null(plei) && nrow(plei) > 0 && !all(is.na(plei$egger_intercept))) plei$egger_intercept[1] else NA_real_,
      plei_egger_se        = if (!is.null(plei) && nrow(plei) > 0 && !all(is.na(plei$se)))             plei$se[1]             else NA_real_,
      plei_egger_pval      = if (!is.null(plei) && nrow(plei) > 0 && !all(is.na(plei$pval)))           plei$pval[1]           else NA_real_
    )
    
    bind_cols(
      tibble(protein      = protein_name,
             cluster      = cluster_name,        # cluster identity from imap
             exposure     = "BMI",
             id.exposure  = id_exposure,
             id.outcome   = id_outcome,
             n_pre_qc     = n_pre_qc,
             n_post_qc    = n_post_qc),
      mr_cols,
      het_cols,
      plei_cols
    )
  })
}

results_df_ais <- map_dfr(rds_files, extract_protein)

glimpse(results_df_ais)

file_path <- "/home/tijst09/BMI_CVD_project/Results/bmi_to_protein_results_ais_clusters.xlsx"
write_xlsx(results_df_ais, path = file_path)


###################
# Combining the BMI --> protein results into an excel file

# CAD clusters
rds_files <- list.files("/home/tijst09/BMI_CVD_project/Results/BMI_proteins/",
                        pattern = "_res_cad_prot\\.rds$",
                        full.names = TRUE, recursive = TRUE)

extract_protein <- function(filepath) {
  protein_name <- sub("_res_cad_prot\\.rds$", "", basename(filepath))
  res <- tryCatch(readRDS(filepath), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  
  # Iterate over named cluster elements directly
  imap_dfr(res, function(sl, cluster_name) {
    mr   <- sl$MR
    het  <- sl$hetero
    plei <- sl$pleiotropy
    qc   <- sl$qcdf
    
    if (is.null(mr) || nrow(mr) == 0) return(NULL)
    
    n_pre_qc  <- if (!is.null(qc)) qc$pre_QC_SNPs[1]  else NA
    n_post_qc <- if (!is.null(qc)) qc$post_QC_SNPs[1] else NA
    
    id_exposure <- mr$id.exposure[1]
    id_outcome  <- mr$id.outcome[1]
    
    # MR methods 
    methods <- list(
      IVW             = "Inverse variance weighted",
      Egger           = "MR Egger",
      Weighted_Median = "Weighted median",
      Simple_Median = "Simple median"
    )
    
    mr_cols <- map_dfc(names(methods), function(prefix) {
      row <- mr[mr$method == methods[[prefix]], ]
      tibble(
        "{prefix}_b"    := if (nrow(row) > 0) row$b[1]    else NA_real_,
        "{prefix}_se"   := if (nrow(row) > 0) row$se[1]   else NA_real_,
        "{prefix}_pval" := if (nrow(row) > 0) row$pval[1] else NA_real_,
        "{prefix}_nsnp" := if (nrow(row) > 0) row$nsnp[1] else NA_real_
      )
    })
    
    # Heterogeneity 
    het_methods <- list(IVW = "Inverse variance weighted", Egger = "MR Egger")
    
    het_cols <- map_dfc(names(het_methods), function(prefix) {
      row <- if (!is.null(het) && nrow(het) > 0) het[het$method == het_methods[[prefix]], ] else data.frame()
      tibble(
        "het_{prefix}_Q"      := if (nrow(row) > 0) row$Q[1]      else NA_real_,
        "het_{prefix}_Q_df"   := if (nrow(row) > 0) row$Q_df[1]   else NA_real_,
        "het_{prefix}_Q_pval" := if (nrow(row) > 0) row$Q_pval[1] else NA_real_
      )
    })
    
    # Pleiotropy 
    plei_cols <- tibble(
      plei_egger_intercept = if (!is.null(plei) && nrow(plei) > 0 && !all(is.na(plei$egger_intercept))) plei$egger_intercept[1] else NA_real_,
      plei_egger_se        = if (!is.null(plei) && nrow(plei) > 0 && !all(is.na(plei$se)))             plei$se[1]             else NA_real_,
      plei_egger_pval      = if (!is.null(plei) && nrow(plei) > 0 && !all(is.na(plei$pval)))           plei$pval[1]           else NA_real_
    )
    
    bind_cols(
      tibble(protein      = protein_name,
             cluster      = cluster_name,        # cluster identity from imap
             exposure     = "BMI",
             id.exposure  = id_exposure,
             id.outcome   = id_outcome,
             n_pre_qc     = n_pre_qc,
             n_post_qc    = n_post_qc),
      mr_cols,
      het_cols,
      plei_cols
    )
  })
}

results_df_cad <- map_dfr(rds_files, extract_protein)

glimpse(results_df_cad)

file_path <- "/home/tijst09/BMI_CVD_project/Results/bmi_to_protein_results_cad_clusters.xlsx"
write_xlsx(results_df_cad, path = file_path)
