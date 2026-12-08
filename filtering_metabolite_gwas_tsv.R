library(vroom)

# Read the file
df <- vroom("~/Documents/IGP research assistant position/New CVD project/BMI-CVD codes/Tambets_sumstats_paths_all.tsv")

# Filter rows containing 'meta_EUR'
filtered <- df[grepl("meta_EUR", apply(df, 1, paste, collapse = "\t")), ]

# Save as new TSV
vroom_write(filtered, "~/Documents/IGP research assistant position/New CVD project/BMI-CVD codes/Tambets_sumstats_paths.tsv", delim = "\t")