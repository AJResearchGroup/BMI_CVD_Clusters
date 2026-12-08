#!/bin/bash
#SBATCH -A uppmax2026-1-148
#SBATCH --array=2-250%5
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=logs/mr_%A_%a.out


FAIL_DIR=/home/tijst09/BMI_CVD_project/Results/failures
mkdir -p "$FAIL_DIR"

# Per-task scratch dir. R's tempfile() writes here because TMPDIR points at it,
# so the trap below removes the metabolite file no matter how the job ends.
WORKDIR=/home/tijst09/BMI_CVD_project/tmp_metabolites/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir -p "$WORKDIR"
export TMPDIR="$WORKDIR"
trap 'rm -rf "$WORKDIR"' EXIT TERM

ROW=$(sed -n "${SLURM_ARRAY_TASK_ID}p" Tambets_sumstats_paths.tsv)
URL=$(echo "$ROW" | awk -F'\t' '{print $9}')
TRAIT=$(echo "$ROW" | awk -F'\t' '{print $3}')

echo "Running MR for: $TRAIT"
Rscript BMI_NMR_MR_cad_clusters_hg38.R "$URL" "$TRAIT"
EXIT=$?

# If R died before it could log anything itself, record that here
if [ $EXIT -ne 0 ]; then
  SAFE=$(echo "$TRAIT" | tr -c 'A-Za-z0-9._-' '_')
  FAIL_FILE="$FAIL_DIR/${SAFE}_failures.tsv"
  if [ ! -s "$FAIL_FILE" ]; then
    printf 'phenotype\tcluster\tstage\treason\ttime\n' > "$FAIL_FILE"
  fi
  printf '%s\tNA\trscript_exit\tR exited with status %s (see logs/mr_%s_%s.out)\t%s\n' \
    "$TRAIT" "$EXIT" "$SLURM_ARRAY_JOB_ID" "$SLURM_ARRAY_TASK_ID" \
    "$(date '+%Y-%m-%d %H:%M:%S')" >> "$FAIL_FILE"
fi

echo "Done: $TRAIT (exit $EXIT)"
exit $EXIT