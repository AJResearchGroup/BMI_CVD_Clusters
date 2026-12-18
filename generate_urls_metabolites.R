# Generate all accession numbers
accessions <- 90449363:90451603

# Function to calculate the range folder
get_range_folder <- function(acc) {
  lower <- floor((acc - 1) / 1000) * 1000 + 1
  upper <- lower + 999
  paste0("GCST", lower, "-GCST", upper)
}

# Generate URLs
urls <- sapply(accessions, function(acc) {
  range_folder <- get_range_folder(acc)
  paste0(
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/",
    range_folder, "/GCST", acc, "/harmonised/GCST", acc, ".h.tsv.gz"
  )
})

writeLines(urls, "url_list.txt")
cat("Generated", length(urls), "URLs\n")


# Then in bash, go to the folder (BMI_CVD_project > BMI_to_molecular_traits) and run:
module load R
R
install.packages("tidyverse", repos = "https://cloud.r-project.org")
install.packages(c("tidyverse", "dplyr", "vroom", "rio", "remotes"), repos = "https://cloud.r-project.org")
install.packages("openxlsx")
remotes::install_github("MRCIEU/TwoSampleMR")
devtools::install_github("explodecomputer/genetics.binaRies")
q()
