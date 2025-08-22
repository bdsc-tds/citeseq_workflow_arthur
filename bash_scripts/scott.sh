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


# === Scott_2021 ===


DATA_DIR="data/Scott_2021"
RESULTS_DIR="results/Scott_2021"

mkdir -p "$DATA_DIR"
mkdir -p "$RESULTS_DIR"

if [ ! -f "$DATA_DIR/barcodes.tsv" ]; then
  wget -O "$DATA_DIR/barcodes.tsv.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Fbarcodes%5Fv2.tsv.gz
  gunzip "$DATA_DIR/barcodes.tsv.gz"
fi

if [ ! -f "$DATA_DIR/matrix.mtx" ]; then
  wget -O "$DATA_DIR/matrix.mtx.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Fcountsmatrix%5Fv2.mtx.gz
  gunzip "$DATA_DIR/matrix.mtx.gz"
fi

if [ ! -f "$DATA_DIR/features.tsv" ]; then
  wget -O "$DATA_DIR/features.tsv.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Ffeats%5Fv2.tsv.gz
  gunzip "$DATA_DIR/features.tsv.gz"
fi

if [ ! -f "$DATA_DIR/pheno.csv" ]; then
  wget -O "$DATA_DIR/pheno.csv.gz" https://ftp.ncbi.nlm.nih.gov/geo/series/GSE171nnn/GSE171964/suppl/GSE171964%5Fgeo%5Fpheno%5Fv2.csv.gz
  gunzip "$DATA_DIR/pheno.csv.gz"
fi

module load singularityce

singularity exec arthur_patch_4.4.2.sif Rscript r_scripts/scott2021.R "$DATA_DIR" "$RESULTS_DIR"
