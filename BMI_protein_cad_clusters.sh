#!/bin/bash
#SBATCH -A uppmax2026-1-148
#SBATCH --array=5-2940%5      # 5 concurrent — adjust based on quota
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00        # more buffer for large proteins
#SBATCH --output=logs/mr_protein_%A_%a.out

module load R/4.4.2-gfbf-2024a
source ~/synapse_env/bin/activate

DOWNLOAD_DIR="/home/tijst09/BMI_CVD_project/test_protein"

ROW=$(sed -n "${SLURM_ARRAY_TASK_ID}p" /home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/protein_manifest.tsv)
SYNAPSE_ID=$(echo "$ROW" | awk -F'\t' '{print $1}')
PHENOTYPE=$(echo "$ROW"  | awk -F'\t' '{print $2}')

echo "Submitting: $PHENOTYPE ($SYNAPSE_ID)"

#Success: falls through to the bottom rm lines after the if block.
#Failure: the rm lines inside the if block delete the files, then an rds file is made with the protein name, then it exits.
# Always clean up temp download files regardless of success or failure

Rscript /home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/BMI_proteins_cad_clusters.R "$SYNAPSE_ID" "$PHENOTYPE"
RSCRIPT_EXIT=$?
  
  # Always clean up — whether success or failure
  echo "Cleaning up files for $PHENOTYPE"
rm -rf "${DOWNLOAD_DIR}/${PHENOTYPE}"
rm -rf "${DOWNLOAD_DIR}/${PHENOTYPE}"*        # catches .tar, .tar.gz, any suffix
  rm -f "${DOWNLOAD_DIR}/${PHENOTYPE}"*.synapse_download_*
  
  if [ $RSCRIPT_EXIT -ne 0 ]; then
echo "R script failed for $PHENOTYPE — logging to redo list"
Rscript -e "
    redo_dir <- '/home/tijst09/BMI_CVD_project/test_protein/redo_list'
    dir.create(redo_dir, showWarnings = FALSE)
    saveRDS('$PHENOTYPE', file.path(redo_dir, paste0('$PHENOTYPE', '.rds')))
  "
exit 1
fi

echo "Done: $PHENOTYPE"