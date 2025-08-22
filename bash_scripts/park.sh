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


# === Park_2025 ===
# NOT FINISHED

DATA_DIR="data/Park_2025"
RESULTS_DIR="results/Park_2025"

mkdir -p "$DATA_DIR"
mkdir -p "$RESULTS_DIR"

wget -O "$DATA_DIR/all_cell.h5ad" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277117/suppl/GSE277117%5FAll%5Fcell.h5ad"
