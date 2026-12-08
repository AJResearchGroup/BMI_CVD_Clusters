#!/bin/bash
#SBATCH -A uppmax2026-1-148
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=2:00:00
#SBATCH --output=/home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/biomarkers/logs/glycemic_bmi_ais_clusters_%j.out
#SBATCH --error=/home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/biomarkers/logs/glycemic_bmi_ais_clusters_%j.err


echo "Job ID: $SLURM_JOB_ID"
echo "Start time: $(date)"

Rscript /home/tijst09/BMI_CVD_project/BMI_to_molecular_traits/glycemic_bmi_res_ais.R

echo "----------------------------------------"
echo "End time: $(date)"
