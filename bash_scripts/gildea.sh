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


# === Gildea_2024 ===


DATA_DIR="data/Gildea_2024"
RESULTS_DIR="results/Gildea_2024"

mkdir -p "$DATA_DIR"
mkdir -p "$RESULTS_DIR"

if [ ! -f "data/Gildea_2024.tar" ]; then
  wget -O data/Gildea_2024.tar "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE246317&format=file"

  tar -xf data/Gildea_2024.tar -C "$DATA_DIR"

  mkdir -p "$DATA_DIR/4h" "$DATA_DIR/24h"

  mv "$DATA_DIR"/GSM7866650_4h_* "$DATA_DIR/4h/"
  mv "$DATA_DIR"/GSM7866653_24h_* "$DATA_DIR/24h/"

  mv "$DATA_DIR/4h/"*barcodes.tsv.gz "$DATA_DIR/4h/barcodes.tsv.gz"
  mv "$DATA_DIR/4h/"*features.tsv.gz "$DATA_DIR/4h/features.tsv.gz"
  mv "$DATA_DIR/4h/"*matrix.mtx.gz "$DATA_DIR/4h/matrix.mtx.gz"

  mv "$DATA_DIR/24h/"*barcodes.tsv.gz "$DATA_DIR/24h/barcodes.tsv.gz"
  mv "$DATA_DIR/24h/"*features.tsv.gz "$DATA_DIR/24h/features.tsv.gz"
  mv "$DATA_DIR/24h/"*matrix.mtx.gz "$DATA_DIR/24h/matrix.mtx.gz"

fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/gildea2024.R "$DATA_DIR" "$RESULTS_DIR"
