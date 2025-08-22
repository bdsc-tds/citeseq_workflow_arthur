#!/bin/bash

#SBATCH --chdir=/work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/
#SBATCH --account rgottar1_citeseq
#SBATCH --time 00-8:00:00
#SBATCH --nodes 1
#SBATCH --ntasks 1
#SBATCH --cpus-per-task 1
#SBATCH --mem 128gb
#SBATCH -o /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-output_%j.out
#SBATCH -e /work/PRTNR/CHUV/DIR/rgottar1/citeseq/arthur/cite-errors_%j.err


# === Virazels_2025 ===


DATA_DIR="data/Virazels_2025"
RESULTS_DIR="results/Virazels_2025"

mkdir -p "$DATA_DIR/rna"
mkdir -p "$DATA_DIR/adt"
mkdir -p "$RESULTS_DIR"

if [ ! -f "$DATA_DIR/adt/matrix.tsv" ]; then
  wget -O "$DATA_DIR/rna/barcodes.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Fbarcodes.tsv.gz"
  gunzip "$DATA_DIR/rna/barcodes.tsv.gz"
  cp "$DATA_DIR/rna/barcodes.tsv" "$DATA_DIR/adt/barcodes.tsv"

  wget -O "$DATA_DIR/rna/features.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Ffeatures.tsv.gz"
  gunzip "$DATA_DIR/rna/features.tsv.gz"

  wget -O "$DATA_DIR/adt/features.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Ffeatures%5Fadt.tsv.gz"
  gunzip "$DATA_DIR/adt/features.tsv.gz"

  wget -O "$DATA_DIR/rna/matrix.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Fmatrix.tsv.gz"
  gunzip "$DATA_DIR/rna/matrix.tsv.gz"

  wget -O "$DATA_DIR/adt/matrix.tsv.gz" "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE289nnn/GSE289084/suppl/GSE289084%5Fpbmc%5Fmatrix%5Fadt.tsv.gz"
  gunzip "$DATA_DIR/adt/matrix.tsv.gz"
fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/virazels2025.R "$DATA_DIR" "$RESULTS_DIR"
