protein_file <- readRDS("/home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/protein_file_manifest.rds")

# Check the structure first
str(protein_file)
head(protein_file)
colnames(protein_file)


manifest_tsv <- data.frame(
  synapse_id = protein_file$id,
  phenotype  = sub("\\.tar$", "", protein_file$name)  # strip .tar extension
)

write.table(manifest_tsv,
            "/home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/protein_manifest.tsv",
            sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)

# Sanity check
head(manifest_tsv)
