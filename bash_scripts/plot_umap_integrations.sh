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

OUTPUT_DIR="plots/umap_plots"
DATA_DIR="results"

mkdir -p "$OUTPUT_DIR"

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/plot_umap_compare_integrations.R "$DATA_DIR" "$OUTPUT_DIR"
