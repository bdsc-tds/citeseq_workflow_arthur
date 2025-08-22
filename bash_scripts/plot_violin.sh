#!/bin/bash

#SBATCH --chdir=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/
#SBATCH --account rgottar1_citeseq
#SBATCH --time 00-6:00:00
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 64gb
#SBATCH -o /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-output_%j.out
#SBATCH -e /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-errors_%j.err


DATA_DIR="results"
OUTPUT_DIR="plots/violin_plots"

mkdir -p "$OUTPUT_DIR"

module load singularityce

for dataset_path in "$DATA_DIR"/*; do
  dataset_name=$(basename "$dataset_path")
  for stage in raw filtered; do
    rds_file="$dataset_path/RNA/$stage/RNA_${stage}.rds"
    label="${dataset_name}_${stage}"
    singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/plot_violin.R "$rds_file" "$OUTPUT_DIR" "$label"
  done
done
