# Combining the BMI --> NMR metabolite results into an excel file

# AIS clusters
library(dplyr)
library(purrr)
library(writexl)

# Select the files ending with _res_ais.rds
rds_files <- list.files("~/Documents/IGP research assistant position/New CVD project/Results/", pattern = "_res_ais_hg38\\.rds$",
                        full.names = TRUE, recursive = TRUE)

extract_metabolite <- function(filepath) {
  metabolite_name <- sub("_res_ais_hg38\\.rds$", "", basename(filepath))
  res <- tryCatch(readRDS(filepath), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  
  if (!is.null(res$MR)) {
    sub_lists <- list(res)
  } else {
    sub_lists <- Filter(function(x) is.list(x) && !is.null(x$MR), res)
  }
  
  # Extract IDs once for the whole metabolite 
  first_mr    <- Filter(function(x) !is.null(x$MR) && nrow(x$MR) > 0, sub_lists)[[1]]$MR
  id_exposure <- first_mr$id.exposure[1]
  id_outcome  <- first_mr$id.outcome[1]
  
  # Use imap_dfr so each sub-list's name is available as `cluster_label`
  imap_dfr(sub_lists, function(sl, cluster_label) {
    mr   <- sl$MR
    het  <- sl$hetero
    plei <- sl$pleiotropy
    qc   <- sl$qcdf
    
    n_pre_qc  <- if (!is.null(qc)) qc$pre_QC_SNPs[1]  else NA
    n_post_qc <- if (!is.null(qc)) qc$post_QC_SNPs[1] else NA
    
    
    # MR methods 
    methods <- list(
      IVW             = "Inverse variance weighted",
      Egger           = "MR Egger",
      Weighted_Median = "Weighted median",
      Simple_Median = "Simple median"
    )
    
    mr_cols <- map_dfc(names(methods), function(prefix) {
      row <- if (!is.null(mr)) mr[mr$method == methods[[prefix]], ] else data.frame()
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
      tibble(metabolite = metabolite_name, cluster = cluster_label, exposure = "BMI",
             id.exposure = id_exposure, id.outcome = id_outcome,
             n_pre_qc = n_pre_qc, n_post_qc = n_post_qc),
      mr_cols,
      het_cols,
      plei_cols
    )
  })
}


results_df_ais <- map_dfr(rds_files, extract_metabolite)

glimpse(results_df_ais)

# Save the excel file
file_path <- "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_NMR_metabolite_results_ais_clusters_hg38.xlsx"
write_xlsx(results_df_ais, path = file_path)


####################################################
# CAD clusters

# Select the files ending with _res_ais.rds
rds_files <- list.files("~/Documents/IGP research assistant position/New CVD project/Results/", pattern = "_res_cad_hg38\\.rds$",
                        full.names = TRUE, recursive = TRUE)

extract_metabolite <- function(filepath) {
  metabolite_name <- sub("_res_cad\\.rds$", "", basename(filepath))
  res <- tryCatch(readRDS(filepath), error = function(e) NULL)
  if (is.null(res)) return(NULL)
  
  if (!is.null(res$MR)) {
    sub_lists <- list(res)
  } else {
    sub_lists <- Filter(function(x) is.list(x) && !is.null(x$MR), res)
  }
  
  # Extract IDs once for the whole metabolite 
  first_mr    <- Filter(function(x) !is.null(x$MR) && nrow(x$MR) > 0, sub_lists)[[1]]$MR
  id_exposure <- first_mr$id.exposure[1]
  id_outcome  <- first_mr$id.outcome[1]
  
  imap_dfr(sub_lists, function(sl, cluster_label) {
    mr   <- sl$MR
    het  <- sl$hetero
    plei <- sl$pleiotropy
    qc   <- sl$qcdf
    
    n_pre_qc  <- if (!is.null(qc)) qc$pre_QC_SNPs[1]  else NA
    n_post_qc <- if (!is.null(qc)) qc$post_QC_SNPs[1] else NA
    
    
    # MR methods 
    methods <- list(
      IVW             = "Inverse variance weighted",
      Egger           = "MR Egger",
      Weighted_Median = "Weighted median",
      Simple_Median = "Simple median"
    )
    
    mr_cols <- map_dfc(names(methods), function(prefix) {
      row <- if (!is.null(mr)) mr[mr$method == methods[[prefix]], ] else data.frame()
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
      tibble(metabolite = metabolite_name, cluster = cluster_label, exposure = "BMI",
             id.exposure = id_exposure, id.outcome = id_outcome,
             n_pre_qc = n_pre_qc, n_post_qc = n_post_qc),
      mr_cols,
      het_cols,
      plei_cols
    )
  })
}


results_df_cad <- map_dfr(rds_files, extract_metabolite)

glimpse(results_df_cad)

# Save the excel file
file_path <- "~/Documents/IGP research assistant position/New CVD project/Final results for SharePoint/bmi_to_NMR_metabolite_results_cad_clusters_hg38.xlsx"
write_xlsx(results_df_cad, path = file_path)
